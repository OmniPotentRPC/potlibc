/* SPDX-FileCopyrightText: 2026 Rohit Goswami
 * SPDX-License-Identifier: BSD-3-Clause
 */
#define _GNU_SOURCE
#include "aligned.h"
#include "collinear.h"
#include "potlibc.h"

#include <dlfcn.h>
#include <fcntl.h>
#include <limits.h>
#include <math.h>
#include <pthread.h>
#include <setjmp.h>
#include <sys/mman.h>
#include <unistd.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef POTLIBC_PLUGIN_DIR
#error "POTLIBC_PLUGIN_DIR must name the installed plugin directory"
#endif

/*
 * Required generated-plugin ABI:
 *   void potlib_plugin_initialize(void);
 *   int potlib_plugin_atom_count(void);  (positive=fixed, zero=variable)
 *   int potlib_plugin_metadata(int atom_count, int *derivatives,
 *       int atomic_numbers[atom_count], double reference[3 * atom_count]);
 *   void potlib_plugin_evaluate(int count, const double *x, double *energy,
 *       double *force);
 * Optional: potlib_plugin_energy_directional, potlib_plugin_hvp, and
 *   void potlib_plugin_gradient_jet(int count, int order, const double *x,
 *       const double *direction, double *jet[order][count][3 * atom_count],
 *       int64_t *operations, double *scale);
 * Optional, both or none:
 *   int potlib_plugin_diabatic_state_count(void);  (N, at least 2)
 *   void potlib_plugin_diabatic_states(int count, const double *x,
 *       double *states[count][N], double *coupling[count][N * (N - 1) / 2],
 *       double *states_gradient[count][N][3 * atom_count],
 *       double *coupling_gradient[count][N * (N - 1) / 2][3 * atom_count]);
 *   Each gradient may be NULL.
 * Metadata returns zero on success and nonzero when atom_count is invalid.
 * Optional: const potlibc_atom potlib_plugin_pseudo_atoms[atom_count]; the
 * entries of atoms that are elements have no label.
 * Optional: const potlibc_electronic_state potlib_plugin_electronic_state, and
 *   const potlibc_reference_geometry potlib_plugin_reference_geometry, whose
 *   3 * atom_count coordinates replace those of potlib_plugin_metadata.
 *
 * src/plugin_state.c adds potlibc_state_on_stop(handler, data). A STOP in the
 * deposited source calls handler(data, false), and a geometry at which the
 * energy jumps calls handler(data, true). The handler returns control to the
 * setjmp around the plugin call that ran it.
 *
 * src/kink.c adds potlibc_kink_energy_only(flag). At a kink of the energy a
 * plugin returns NaN for each derivative. While *flag is nonzero it returns
 * zeros there, for a call that asks only for the energy.
 */
typedef void (*initialize_fn)(void);
typedef int (*atom_count_fn)(void);
typedef int (*metadata_fn)(int, int *, int *, double *);
typedef void (*evaluate_fn)(int, const double *, double *, double *);
typedef void (*directional_fn)(int, const double *, const double *, double *);
typedef void (*hvp_fn)(int, const double *, const double *, double *);
typedef void (*gradient_jet_fn)(int, int, const double *, const double *,
                                double *, int64_t *, double *);
typedef int (*state_count_fn)(void);
typedef void (*diabatic_states_fn)(int, const double *, double *, double *,
                                   double *, double *);
typedef void (*release_fn)(void);
typedef void (*on_stop_fn)(void (*)(void *, bool), void *);
typedef void (*energy_only_fn)(const int *);

struct potlibc_handle {
    void *image;
    int image_fd;
    char *surface_id;
    int *atomic_numbers;
    const potlibc_atom *pseudo_atoms;
    potlibc_electronic_state electronic_state;
    potlibc_reference_geometry geometry;
    char *atom_ordering;
    double *reference_geometry;
    size_t atom_count;
    uint32_t capabilities;
    evaluate_fn evaluate;
    directional_fn directional;
    hvp_fn hvp;
    gradient_jet_fn gradient_jet;
    diabatic_states_fn diabatic_states;
    size_t state_count;
    release_fn release;
    int energy_only;
    jmp_buf stop_target;
    potlibc_status stop_status;
};

static void leave_stopped_surface(void *data, bool discontinuous)
{
    potlibc_handle *handle = data;
    handle->stop_status = discontinuous ? POTLIBC_ERROR_DISCONTINUOUS
                                        : POTLIBC_ERROR_SURFACE_STOPPED;
    longjmp(handle->stop_target, 1);
}

static void read_deposit_facts(potlibc_handle *handle)
{
    const potlibc_electronic_state *state = dlsym(
        handle->image, "potlib_plugin_electronic_state");
    const potlibc_reference_geometry *geometry = dlsym(
        handle->image, "potlib_plugin_reference_geometry");
    handle->electronic_state = state != NULL ? *state
        : (potlibc_electronic_state){
              .charge = POTLIBC_UNKNOWN_CHARGE,
              .charge_reference = "",
              .multiplicity_reference = "",
          };
    handle->geometry = (potlibc_reference_geometry){
        .description = "",
        .reference = "",
    };
    if (geometry != NULL) {
        handle->geometry = *geometry;
        memcpy(handle->reference_geometry, geometry->coordinates,
               3 * handle->atom_count * sizeof(*handle->reference_geometry));
        handle->geometry.coordinates = handle->reference_geometry;
    }
}

static bool read_diabatic_states(potlibc_handle *handle)
{
    const state_count_fn count = (state_count_fn)dlsym(
        handle->image, "potlib_plugin_diabatic_state_count");
    int states;
    handle->diabatic_states = (diabatic_states_fn)dlsym(
        handle->image, "potlib_plugin_diabatic_states");
    if (count == NULL || handle->diabatic_states == NULL) {
        return count == NULL && handle->diabatic_states == NULL;
    }
    states = count();
    if (states < 2) {
        return false;
    }
    handle->state_count = (size_t)states;
    return true;
}

static bool valid_id(const char *id)
{
    if (*id == '\0') {
        return false;
    }
    for (const unsigned char *p = (const unsigned char *)id; *p != '\0'; ++p) {
        if (!( (*p >= 'a' && *p <= 'z') || (*p >= '0' && *p <= '9') ||
               *p == '-')) {
            return false;
        }
    }
    return true;
}

static const char *element_symbol(int atomic_number)
{
    static const char *const symbols[] = {
        "", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg",
        "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr",
        "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr",
        "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
        "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
        "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf",
        "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po",
        "At", "Rn"
    };
    const int count = (int)(sizeof(symbols) / sizeof(symbols[0]));
    return atomic_number > 0 && atomic_number < count ? symbols[atomic_number]
                                                      : NULL;
}

static const potlibc_atom *pseudo_atom(const potlibc_handle *handle,
                                       size_t index)
{
    if (handle->pseudo_atoms == NULL ||
        handle->pseudo_atoms[index].label == NULL) {
        return NULL;
    }
    return &handle->pseudo_atoms[index];
}

static char *describe_ordering(const potlibc_handle *handle)
{
    char *text = NULL;
    size_t length = 0;
    FILE *stream;
    if (handle->pseudo_atoms == NULL) {
        return strdup("POTLIB developer order (atomic numbers array)");
    }
    stream = open_memstream(&text, &length);
    if (stream == NULL) {
        return NULL;
    }
    fputs("POTLIB developer order: ", stream);
    for (size_t i = 0; i < handle->atom_count; ++i) {
        const potlibc_atom *pseudo = pseudo_atom(handle, i);
        const char *separator = i == 0 ? "" : ", ";
        if (pseudo == NULL) {
            const char *symbol = element_symbol(handle->atomic_numbers[i]);
            fprintf(stream, "%s%s", separator, symbol == NULL ? "?" : symbol);
        } else if (pseudo->mass_source == POTLIBC_MASS_NOT_STATED) {
            fprintf(stream, "%s%s (pseudo-atom: %s, mass not stated)",
                    separator, pseudo->label, pseudo->description);
        } else {
            fprintf(stream, "%s%s (pseudo-atom: %s, mass %g u%s)", separator,
                    pseudo->label, pseudo->description, pseudo->mass,
                    pseudo->mass_source == POTLIBC_MASS_INFERRED ? ", inferred"
                                                                 : "");
        }
    }
    if (fclose(stream) != 0) {
        free(text);
        return NULL;
    }
    return text;
}

static bool finite_values(size_t n, const double *values)
{
    for (size_t i = 0; i < n; ++i) {
        if (!isfinite(values[i])) {
            return false;
        }
    }
    return true;
}

static potlibc_status checked_size(const potlibc_handle *handle, size_t count,
                                   size_t *coordinates)
{
    if (count == 0) {
        return POTLIBC_ERROR_INVALID_COUNT;
    }
    if (count > (size_t)INT_MAX ||
        handle->atom_count > SIZE_MAX / 3 ||
        count > SIZE_MAX / (3 * handle->atom_count) ||
        count * 3 * handle->atom_count > SIZE_MAX / sizeof(double)) {
        return POTLIBC_ERROR_COUNT_RANGE;
    }
    *coordinates = count * 3 * handle->atom_count;
    return POTLIBC_SUCCESS;
}

static void *load_private_image(const char *path, int *retained_fd)
{
    char private_path[64];
    unsigned char buffer[65536];
    int input = -1;
    int image = -1;
    void *handle = NULL;

    input = open(path, O_RDONLY | O_CLOEXEC);
    if (input < 0) {
        return NULL;
    }
    image = memfd_create("potlibc-surface", MFD_CLOEXEC);
    if (image < 0) {
        close(input);
        return NULL;
    }
    for (;;) {
        ssize_t count = read(input, buffer, sizeof(buffer));
        if (count < 0) {
            goto done;
        }
        if (count == 0) {
            break;
        }
        size_t offset = 0;
        while (offset < (size_t)count) {
            ssize_t written =
                write(image, buffer + offset, (size_t)count - offset);
            if (written <= 0) {
                goto done;
            }
            offset += (size_t)written;
        }
    }
    if (snprintf(private_path, sizeof(private_path), "/proc/self/fd/%d",
                 image) < 0) {
        goto done;
    }
    handle = dlopen(private_path, RTLD_NOW | RTLD_LOCAL);
    if (handle != NULL) {
        *retained_fd = image;
        image = -1;
    }
done:
    if (image >= 0) {
        close(image);
    }
    close(input);
    return handle;
}

enum create_mode {
    CREATE_FIXED,
    CREATE_SIZED
};

static potlibc_status create_handle(const char *surface_id,
                                    enum create_mode mode,
                                    size_t requested_atom_count,
                                    potlibc_handle **result)
{
    char path[PATH_MAX];
    const char *directory;
    potlibc_handle *handle;
    initialize_fn initialize;
    atom_count_fn get_atom_count;
    metadata_fn metadata;
    on_stop_fn on_stop;
    energy_only_fn set_energy_only;
    int fixed_atom_count;
    int selected_atom_count;
    int derivatives;
    int length;
    size_t reference_count;

    if (surface_id == NULL || result == NULL) {
        return POTLIBC_ERROR_NULL_POINTER;
    }
    *result = NULL;
    if (!valid_id(surface_id)) {
        return POTLIBC_ERROR_INVALID_SURFACE_ID;
    }
    if (mode == CREATE_SIZED) {
        if (requested_atom_count == 0) {
            return POTLIBC_ERROR_INVALID_ATOM_COUNT;
        }
        if (requested_atom_count > (size_t)INT_MAX) {
            return POTLIBC_ERROR_COUNT_RANGE;
        }
    }
    directory = getenv("POTLIBC_PLUGIN_DIR");
    if (directory == NULL) {
        directory = POTLIBC_PLUGIN_DIR;
    }
    length = snprintf(path, sizeof(path), "%s/libpotlibc-%s.so", directory,
                      surface_id);
    if (length < 0 || (size_t)length >= sizeof(path)) {
        return POTLIBC_ERROR_INVALID_SURFACE_ID;
    }
    handle = calloc(1, sizeof(*handle));
    if (handle == NULL) {
        return POTLIBC_ERROR_ALLOCATION;
    }
    handle->image_fd = -1;
    handle->surface_id = strdup(surface_id);
    if (handle->surface_id == NULL) {
        free(handle);
        return POTLIBC_ERROR_ALLOCATION;
    }
    handle->image = load_private_image(path, &handle->image_fd);
    if (handle->image == NULL) {
        free(handle->surface_id);
        free(handle);
        return POTLIBC_ERROR_SURFACE_UNAVAILABLE;
    }
    initialize = (initialize_fn)dlsym(handle->image, "potlib_plugin_initialize");
    get_atom_count =
        (atom_count_fn)dlsym(handle->image, "potlib_plugin_atom_count");
    metadata = (metadata_fn)dlsym(handle->image, "potlib_plugin_metadata");
    handle->evaluate =
        (evaluate_fn)dlsym(handle->image, "potlib_plugin_evaluate");
    handle->directional =
        (directional_fn)dlsym(handle->image,
                              "potlib_plugin_energy_directional");
    handle->hvp = (hvp_fn)dlsym(handle->image, "potlib_plugin_hvp");
    handle->gradient_jet = (gradient_jet_fn)dlsym(
        handle->image, "potlib_plugin_gradient_jet");
    handle->release =
        (release_fn)dlsym(handle->image, "potlibc_state_release");
    on_stop = (on_stop_fn)dlsym(handle->image, "potlibc_state_on_stop");
    set_energy_only =
        (energy_only_fn)dlsym(handle->image, "potlibc_kink_energy_only");
    if (initialize == NULL || get_atom_count == NULL || metadata == NULL ||
        on_stop == NULL || set_energy_only == NULL ||
        handle->evaluate == NULL || !read_diabatic_states(handle)) {
        potlibc_destroy(handle);
        return POTLIBC_ERROR_PLUGIN_ABI;
    }
    on_stop(leave_stopped_surface, handle);
    set_energy_only(&handle->energy_only);
    if (setjmp(handle->stop_target) != 0) {
        potlibc_destroy(handle);
        return POTLIBC_ERROR_SURFACE_STOPPED;
    }
    initialize();
    fixed_atom_count = get_atom_count();
    if (fixed_atom_count < 0) {
        potlibc_destroy(handle);
        return POTLIBC_ERROR_PLUGIN_ABI;
    }
    if (fixed_atom_count == 0) {
        if (mode != CREATE_SIZED) {
            potlibc_destroy(handle);
            return POTLIBC_ERROR_ATOM_COUNT_REQUIRED;
        }
        selected_atom_count = (int)requested_atom_count;
    } else {
        if (mode != CREATE_FIXED) {
            potlibc_destroy(handle);
            return POTLIBC_ERROR_ATOM_COUNT_UNEXPECTED;
        }
        selected_atom_count = fixed_atom_count;
    }
    handle->atom_count = (size_t)selected_atom_count;
    if (handle->atom_count > SIZE_MAX / sizeof(*handle->atomic_numbers) ||
        handle->atom_count > SIZE_MAX / 3) {
        potlibc_destroy(handle);
        return POTLIBC_ERROR_COUNT_RANGE;
    }
    reference_count = 3 * handle->atom_count;
    if (reference_count > SIZE_MAX / sizeof(*handle->reference_geometry)) {
        potlibc_destroy(handle);
        return POTLIBC_ERROR_COUNT_RANGE;
    }
    handle->atomic_numbers =
        malloc(handle->atom_count * sizeof(*handle->atomic_numbers));
    handle->reference_geometry =
        malloc(reference_count * sizeof(*handle->reference_geometry));
    if (handle->atomic_numbers == NULL ||
        handle->reference_geometry == NULL) {
        potlibc_destroy(handle);
        return POTLIBC_ERROR_ALLOCATION;
    }
    if (metadata(selected_atom_count, &derivatives, handle->atomic_numbers,
                 handle->reference_geometry) != 0) {
        potlibc_destroy(handle);
        return fixed_atom_count == 0
                   ? POTLIBC_ERROR_INVALID_ATOM_COUNT
                   : POTLIBC_ERROR_PLUGIN_ABI;
    }
    handle->pseudo_atoms = (const potlibc_atom *)dlsym(
        handle->image, "potlib_plugin_pseudo_atoms");
    read_deposit_facts(handle);
    handle->atom_ordering = describe_ordering(handle);
    if (handle->atom_ordering == NULL) {
        potlibc_destroy(handle);
        return POTLIBC_ERROR_ALLOCATION;
    }
    if (derivatives < 0) {
        potlibc_destroy(handle);
        return POTLIBC_ERROR_PLUGIN_ABI;
    }
    handle->capabilities = POTLIBC_CAP_ENERGY;
    if (derivatives > 0 || handle->directional != NULL) {
        handle->capabilities |= POTLIBC_CAP_FORCES;
    }
    if (handle->hvp != NULL) {
        handle->capabilities |= POTLIBC_CAP_HVP;
    }
    if (handle->gradient_jet != NULL) {
        handle->capabilities |= POTLIBC_CAP_GRADIENT_JET;
    }
    if (handle->diabatic_states != NULL) {
        handle->capabilities |= POTLIBC_CAP_DIABATIC_STATES;
    }
    *result = handle;
    return POTLIBC_SUCCESS;
}

/*
 * Deposited sources read their parameters through Fortran unit numbers. All
 * plugins share those, so only one handle at a time may initialize.
 */
static pthread_mutex_t create_lock = PTHREAD_MUTEX_INITIALIZER;

static potlibc_status create_locked(const char *surface_id,
                                    enum create_mode mode, size_t atom_count,
                                    potlibc_handle **result)
{
    potlibc_status status;
    pthread_mutex_lock(&create_lock);
    status = create_handle(surface_id, mode, atom_count, result);
    pthread_mutex_unlock(&create_lock);
    return status;
}

potlibc_status potlibc_create(const char *surface_id, potlibc_handle **result)
{
    return create_locked(surface_id, CREATE_FIXED, 0, result);
}

potlibc_status potlibc_create_sized(const char *surface_id, size_t atom_count,
                                    potlibc_handle **result)
{
    return create_locked(surface_id, CREATE_SIZED, atom_count, result);
}

void potlibc_destroy(potlibc_handle *handle)
{
    if (handle != NULL) {
        if (handle->image != NULL) {
            if (handle->release != NULL) {
                handle->release();
            }
            dlclose(handle->image);
        }
        if (handle->image_fd >= 0) {
            close(handle->image_fd);
        }
        free(handle->reference_geometry);
        free(handle->atomic_numbers);
        free(handle->atom_ordering);
        free(handle->surface_id);
        free(handle);
    }
}

potlibc_status potlibc_get_metadata(const potlibc_handle *handle,
                                    potlibc_metadata *metadata)
{
    if (handle == NULL || metadata == NULL) {
        return POTLIBC_ERROR_NULL_POINTER;
    }
    metadata->surface_id = handle->surface_id;
    metadata->atom_count = handle->atom_count;
    metadata->atomic_numbers = handle->atomic_numbers;
    metadata->reference_geometry = handle->reference_geometry;
    metadata->atom_ordering = handle->atom_ordering;
    metadata->length_unit = "bohr";
    metadata->energy_unit = "hartree";
    metadata->force_unit = "hartree/bohr";
    metadata->capabilities = handle->capabilities;
    return POTLIBC_SUCCESS;
}

potlibc_status potlibc_get_atom(const potlibc_handle *handle, size_t index,
                                potlibc_atom *atom)
{
    const potlibc_atom *pseudo;
    const char *symbol;
    if (handle == NULL || atom == NULL) {
        return POTLIBC_ERROR_NULL_POINTER;
    }
    if (index >= handle->atom_count) {
        return POTLIBC_ERROR_ATOM_INDEX;
    }
    pseudo = pseudo_atom(handle, index);
    if (pseudo != NULL) {
        *atom = *pseudo;
        return POTLIBC_SUCCESS;
    }
    symbol = element_symbol(handle->atomic_numbers[index]);
    if (symbol == NULL) {
        return POTLIBC_ERROR_UNSUPPORTED;
    }
    *atom = (potlibc_atom){
        .label = symbol,
        .description = "",
        .atomic_number = handle->atomic_numbers[index],
        .kind = POTLIBC_ATOM_ELEMENT,
        .mass = NAN,
        .mass_source = POTLIBC_MASS_ELEMENT,
        .mass_reference = "",
    };
    return POTLIBC_SUCCESS;
}

potlibc_status potlibc_get_electronic_state(const potlibc_handle *handle,
                                            potlibc_electronic_state *state)
{
    if (handle == NULL || state == NULL) {
        return POTLIBC_ERROR_NULL_POINTER;
    }
    *state = handle->electronic_state;
    return POTLIBC_SUCCESS;
}

potlibc_status potlibc_get_reference_geometry(
    const potlibc_handle *handle, potlibc_reference_geometry *geometry)
{
    if (handle == NULL || geometry == NULL) {
        return POTLIBC_ERROR_NULL_POINTER;
    }
    *geometry = handle->geometry;
    return POTLIBC_SUCCESS;
}

potlibc_status potlibc_evaluate(potlibc_handle *handle, size_t count,
                                const double *x, double *energy, double *force)
{
    size_t coordinates;
    potlibc_status status;
    double *discarded_force = NULL;

    if (handle == NULL || x == NULL || energy == NULL) {
        return POTLIBC_ERROR_NULL_POINTER;
    }
    if (force != NULL && !(handle->capabilities & POTLIBC_CAP_FORCES)) {
        return POTLIBC_ERROR_UNSUPPORTED;
    }
    status = checked_size(handle, count, &coordinates);
    if (status != POTLIBC_SUCCESS) {
        return status;
    }
    if (!finite_values(coordinates, x)) {
        return POTLIBC_ERROR_NONFINITE_INPUT;
    }
    if (force == NULL) {
        discarded_force = malloc(coordinates * sizeof(*discarded_force));
        if (discarded_force == NULL) {
            return POTLIBC_ERROR_ALLOCATION;
        }
        force = discarded_force;
    }
    handle->energy_only = discarded_force != NULL;
    if (setjmp(handle->stop_target) != 0) {
        handle->energy_only = 0;
        free(discarded_force);
        return handle->stop_status;
    }
    handle->evaluate((int)count, x, energy, force);
    handle->energy_only = 0;
    if (!finite_values(count, energy) ||
        (!finite_values(coordinates, force) &&
         (handle->capabilities & POTLIBC_CAP_FORCES))) {
        free(discarded_force);
        return POTLIBC_ERROR_NONFINITE_RESULT;
    }
    free(discarded_force);
    return POTLIBC_SUCCESS;
}

potlibc_status potlibc_energy_directional_derivative(
    potlibc_handle *handle, size_t count, const double *x,
    const double *direction, double *derivative)
{
    size_t coordinates;
    potlibc_status status;
    if (handle == NULL || x == NULL || direction == NULL ||
        derivative == NULL) {
        return POTLIBC_ERROR_NULL_POINTER;
    }
    if (handle->directional == NULL) {
        return POTLIBC_ERROR_UNSUPPORTED;
    }
    status = checked_size(handle, count, &coordinates);
    if (status != POTLIBC_SUCCESS) {
        return status;
    }
    if (!finite_values(coordinates, x) ||
        !finite_values(coordinates, direction)) {
        return POTLIBC_ERROR_NONFINITE_INPUT;
    }
    if (setjmp(handle->stop_target) != 0) {
        return handle->stop_status;
    }
    handle->directional((int)count, x, direction, derivative);
    return finite_values(count, derivative)
               ? POTLIBC_SUCCESS
               : POTLIBC_ERROR_NONFINITE_RESULT;
}

static bool any_alignment(const potlibc_handle *handle, size_t count,
                          const double *x)
{
    if (handle->atom_count <= 3 || handle->directional == NULL ||
        !(handle->capabilities & POTLIBC_CAP_FORCES)) {
        return false;
    }
    for (size_t i = 0; i < count; ++i) {
        if (potlibc_find_alignment(x + 3 * handle->atom_count * i,
                                   handle->atom_count)
                .found) {
            return true;
        }
    }
    return false;
}

/* The product from the mixed derivative, checked where atoms are aligned. */
static potlibc_status checked_product(potlibc_handle *handle, size_t count,
                                      const double *x, const double *direction,
                                      double *product, double *work)
{
    const size_t size = 3 * handle->atom_count;
    handle->hvp((int)count, x, direction, product);
    for (size_t i = 0; i < count; ++i) {
        const size_t offset = size * i;
        potlibc_collinear_result result = POTLIBC_COLLINEAR_KEPT;
        if (work != NULL) {
            const potlibc_alignment shape = potlibc_find_alignment(
                x + offset, handle->atom_count);
            if (shape.found) {
                result = potlibc_check_aligned(
                    handle->directional, handle->evaluate, handle->atom_count,
                    shape, x + offset, direction + offset, product + offset,
                    work);
            }
        }
        if (result == POTLIBC_COLLINEAR_KEPT &&
            !finite_values(size, product + offset)) {
            return POTLIBC_ERROR_NONFINITE_RESULT;
        }
        if (handle->atom_count == 3 && handle->directional != NULL) {
            result = potlibc_repair_collinear(handle->directional, handle->hvp,
                                              x + offset, direction + offset,
                                              product + offset);
        }
        if (result == POTLIBC_COLLINEAR_NO_CURVATURE) {
            return POTLIBC_ERROR_NO_CURVATURE;
        }
        if (result == POTLIBC_COLLINEAR_NOT_FINITE ||
            !finite_values(size, product + offset)) {
            return POTLIBC_ERROR_NONFINITE_RESULT;
        }
    }
    return POTLIBC_SUCCESS;
}

potlibc_status potlibc_hessian_vector_product(
    potlibc_handle *handle, size_t count, const double *x,
    const double *direction, double *product)
{
    size_t coordinates;
    potlibc_status status;
    double *work = NULL;
    if (handle == NULL || x == NULL || direction == NULL || product == NULL) {
        return POTLIBC_ERROR_NULL_POINTER;
    }
    if (handle->hvp == NULL) {
        return POTLIBC_ERROR_UNSUPPORTED;
    }
    status = checked_size(handle, count, &coordinates);
    if (status != POTLIBC_SUCCESS) {
        return status;
    }
    if (!finite_values(coordinates, x) ||
        !finite_values(coordinates, direction)) {
        return POTLIBC_ERROR_NONFINITE_INPUT;
    }
    if (any_alignment(handle, count, x)) {
        work = malloc(potlibc_aligned_work_size(handle->atom_count) *
                      sizeof(*work));
        if (work == NULL) {
            return POTLIBC_ERROR_ALLOCATION;
        }
    }
    if (setjmp(handle->stop_target) != 0) {
        free(work);
        return handle->stop_status;
    }
    status = checked_product(handle, count, x, direction, product, work);
    free(work);
    return status;
}

potlibc_status potlibc_gradient_jet(
    potlibc_handle *handle, size_t count, size_t order, const double *x,
    const double *direction, double *jet, potlibc_jet_report *report)
{
    size_t coordinates;
    potlibc_status status;
    potlibc_jet_report result;
    if (handle == NULL || x == NULL || direction == NULL || jet == NULL) {
        return POTLIBC_ERROR_NULL_POINTER;
    }
    if (handle->gradient_jet == NULL) {
        return POTLIBC_ERROR_UNSUPPORTED;
    }
    if (order < 1 || order > POTLIBC_JET_MAX_ORDER) {
        return POTLIBC_ERROR_JET_ORDER;
    }
    status = checked_size(handle, count, &coordinates);
    if (status != POTLIBC_SUCCESS) {
        return status;
    }
    if (coordinates > SIZE_MAX / (order * sizeof(double))) {
        return POTLIBC_ERROR_COUNT_RANGE;
    }
    if (!finite_values(coordinates, x) ||
        !finite_values(coordinates, direction)) {
        return POTLIBC_ERROR_NONFINITE_INPUT;
    }
    if (setjmp(handle->stop_target) != 0) {
        return handle->stop_status;
    }
    handle->gradient_jet((int)count, (int)order, x, direction, jet,
                         &result.operations, &result.scale);
    if (!finite_values(order * coordinates, jet) || !isfinite(result.scale)) {
        return POTLIBC_ERROR_NONFINITE_RESULT;
    }
    if (report != NULL) {
        *report = result;
    }
    return POTLIBC_SUCCESS;
}

potlibc_status potlibc_get_diabatic_state_count(const potlibc_handle *handle,
                                                size_t *states)
{
    if (handle == NULL || states == NULL) {
        return POTLIBC_ERROR_NULL_POINTER;
    }
    *states = handle->state_count;
    return POTLIBC_SUCCESS;
}

potlibc_status potlibc_evaluate_diabatic_states(
    potlibc_handle *handle, size_t count, const double *x, double *states,
    double *coupling, double *states_gradient, double *coupling_gradient)
{
    size_t coordinates;
    size_t pairs;
    potlibc_status status;
    if (handle == NULL || x == NULL || states == NULL || coupling == NULL) {
        return POTLIBC_ERROR_NULL_POINTER;
    }
    if (handle->diabatic_states == NULL) {
        return POTLIBC_ERROR_UNSUPPORTED;
    }
    status = checked_size(handle, count, &coordinates);
    if (status != POTLIBC_SUCCESS) {
        return status;
    }
    pairs = handle->state_count * (handle->state_count - 1) / 2;
    /* A plugin counts the elements of its output with a Fortran integer. */
    if (coordinates >
        (size_t)INT_MAX / (handle->state_count * handle->state_count)) {
        return POTLIBC_ERROR_COUNT_RANGE;
    }
    if (!finite_values(coordinates, x)) {
        return POTLIBC_ERROR_NONFINITE_INPUT;
    }
    if (setjmp(handle->stop_target) != 0) {
        return handle->stop_status;
    }
    handle->diabatic_states((int)count, x, states, coupling, states_gradient,
                            coupling_gradient);
    if (!finite_values(count * handle->state_count, states) ||
        !finite_values(count * pairs, coupling) ||
        (states_gradient != NULL &&
         !finite_values(coordinates * handle->state_count, states_gradient)) ||
        (coupling_gradient != NULL &&
         !finite_values(coordinates * pairs, coupling_gradient))) {
        return POTLIBC_ERROR_NONFINITE_RESULT;
    }
    return POTLIBC_SUCCESS;
}

const char *potlibc_status_string(potlibc_status status)
{
    static const char *const messages[] = {
        "success", "null pointer", "invalid surface id", "surface unavailable",
        "plugin ABI mismatch", "allocation failed", "count must be positive",
        "count exceeds implementation range", "non-finite input",
        "no finite energy or derivative exists at this geometry",
        "operation unsupported by surface",
        "atom count required for variable-size surface",
        "atom count is only valid for variable-size surfaces",
        "invalid atom count", "jet order outside 1..3",
        "atom index outside the surface",
        "surface source refused the input with STOP",
        "surface has a kink at this geometry, so it has no second derivative",
        "the energy of the surface jumps at this geometry"
    };
    size_t index = (size_t)status;
    return index < sizeof(messages) / sizeof(messages[0])
               ? messages[index]
               : "unknown potlibc status";
}
