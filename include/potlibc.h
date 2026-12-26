/* SPDX-FileCopyrightText: 2026 Rohit Goswami
 * SPDX-License-Identifier: BSD-3-Clause
 */
#ifndef POTLIBC_H
#define POTLIBC_H

#include <limits.h>
#include <stddef.h>
#include <stdint.h>

/**
 * @file potlibc.h
 * @brief Stable C ABI for the PotLib 2023 surface catalog.
 *
 * Coordinates are in Bohr, energies are in Hartree, forces are in
 * Hartree/Bohr, and Hessian-vector products are in Hartree/Bohr^2.
 * Arrays are contiguous and row-major. Unless a function says otherwise,
 * pointers must remain valid only for the duration of the call.
 */

#ifdef __cplusplus
extern "C" {
#endif

/**
 * \def POTLIBC_API
 * Marks a function as part of the exported potlibc API: dllexport while
 * building the library and dllimport for its users on Windows, default
 * symbol visibility with GCC-compatible compilers, and empty elsewhere.
 */
#if defined(_WIN32)
# if defined(POTLIBC_BUILDING_LIBRARY)
#  define POTLIBC_API __declspec(dllexport)
# else
#  define POTLIBC_API __declspec(dllimport)
# endif
#elif defined(__GNUC__)
# define POTLIBC_API __attribute__((visibility("default")))
#else
# define POTLIBC_API
#endif

/** Opaque, independently isolated surface instance. */
typedef struct potlibc_handle potlibc_handle;

/** Status returned by every fallible operation. */
typedef enum potlibc_status {
    /** The operation completed successfully. */
    POTLIBC_SUCCESS = 0,
    /** A required pointer argument was NULL. */
    POTLIBC_ERROR_NULL_POINTER,
    /** The identifier is empty, contains a character other than a
     *  lowercase letter, digit, or hyphen, or does not fit in the plugin
     *  path. A well formed identifier with no loadable plugin returns
     *  POTLIBC_ERROR_SURFACE_UNAVAILABLE. */
    POTLIBC_ERROR_INVALID_SURFACE_ID,
    /** The surface plugin could not be opened. */
    POTLIBC_ERROR_SURFACE_UNAVAILABLE,
    /** The loaded plugin does not implement the expected internal ABI. */
    POTLIBC_ERROR_PLUGIN_ABI,
    /** Memory allocation failed. */
    POTLIBC_ERROR_ALLOCATION,
    /** A batch count is zero. */
    POTLIBC_ERROR_INVALID_COUNT,
    /** A count or buffer size exceeds the supported integer range. */
    POTLIBC_ERROR_COUNT_RANGE,
    /** At least one coordinate or direction component is not finite. */
    POTLIBC_ERROR_NONFINITE_INPUT,
    /** No finite energy, or no finite derivative of the requested kind, exists
     *  at a geometry. The energy may have a kink there, so that no force
     *  exists, or the surface may not be defined. At a kink a call without
     *  forces still returns the energy. */
    POTLIBC_ERROR_NONFINITE_RESULT,
    /** The requested operation is not advertised by this surface. */
    POTLIBC_ERROR_UNSUPPORTED,
    /** A variable-size surface was created without an atom count. */
    POTLIBC_ERROR_ATOM_COUNT_REQUIRED,
    /** A fixed-size surface was created with an atom count. */
    POTLIBC_ERROR_ATOM_COUNT_UNEXPECTED,
    /** The requested atom count is not valid for the surface. */
    POTLIBC_ERROR_INVALID_ATOM_COUNT,
    /** The requested jet order is outside 1..POTLIBC_JET_MAX_ORDER. */
    POTLIBC_ERROR_JET_ORDER,
    /** The atom index is not less than the atom count of the surface. */
    POTLIBC_ERROR_ATOM_INDEX,
    /** The deposited source executed STOP: it refuses this input. The handle
     *  stays usable for other geometries. */
    POTLIBC_ERROR_SURFACE_STOPPED,
    /** The surface has a kink at a geometry, so no second derivative exists
     *  there. Energies and forces are still available. */
    POTLIBC_ERROR_NO_CURVATURE,
    /** The energy of the surface jumps at this geometry: it has different
     *  limits on the two sides, so no value is right. The handle stays
     *  usable for other geometries. */
    POTLIBC_ERROR_DISCONTINUOUS
} potlibc_status;

/** Surface capability bits reported by potlibc_metadata.capabilities. */
typedef enum potlibc_capability {
    /** Energy evaluation is available. */
    POTLIBC_CAP_ENERGY = UINT32_C(1) << 0,
    /** Analytic forces are available. */
    POTLIBC_CAP_FORCES = UINT32_C(1) << 1,
    /** Analytic Hessian-vector products are available. */
    POTLIBC_CAP_HVP = UINT32_C(1) << 2,
    /** Directional derivatives of the gradient through third order with a
     *  roundoff report are available (potlibc_gradient_jet). */
    POTLIBC_CAP_GRADIENT_JET = UINT32_C(1) << 3,
    /** The energies of the diabatic states, their couplings and the gradients
     *  of both are available (potlibc_evaluate_diabatic_states). */
    POTLIBC_CAP_DIABATIC_STATES = UINT32_C(1) << 4
} potlibc_capability;

/** Highest derivative order of potlibc_gradient_jet. */
#define POTLIBC_JET_MAX_ORDER 3

/**
 * Roundoff report of a gradient jet.
 *
 * @c operations counts the forward-mode operations of the whole batch and
 * @c scale is the largest magnitude among the gradient and the returned
 * derivative orders. Their product with DBL_EPSILON is a first-order estimate
 * of the roundoff of the derivatives from an operation count; it is not a
 * rigorous bound.
 */
typedef struct potlibc_jet_report {
    /** Forward-mode operations counted for the whole batch. */
    int64_t operations;
    /** Largest magnitude among the gradient and the returned derivative orders. */
    double scale;
} potlibc_jet_report;

/**
 * Immutable metadata owned by a potlibc_handle.
 *
 * String and array pointers remain valid until the associated handle is
 * destroyed. Callers must not free or modify them.
 */
typedef struct potlibc_metadata {
    /** Canonical catalog identifier accepted by the creation functions. */
    const char *surface_id;
    /** Number of atoms expected in each geometry. */
    size_t atom_count;
    /**
     * Atomic numbers in the deposited atom ordering; length atom_count.
     *
     * Zero marks a pseudo-atom, which is not one element.
     * potlibc_get_atom() gives its label, kind and mass.
     */
    const int *atomic_numbers;
    /**
     * Cartesian reference geometry; length 3 * atom_count.
     *
     * All values are zero when the deposit gives no geometry.
     * potlibc_get_reference_geometry() says so, and says what a geometry is
     * and which file of the deposit gives it.
     */
    const double *reference_geometry;
    /** Human-readable description of the deposited atom ordering. It names
     *  each pseudo-atom. */
    const char *atom_ordering;
    /** Coordinate unit, currently "bohr". */
    const char *length_unit;
    /** Energy unit, currently "hartree". */
    const char *energy_unit;
    /** Force unit, currently "hartree/bohr". */
    const char *force_unit;
    /** Bitwise OR of POTLIBC_CAP_* values. */
    uint32_t capabilities;
} potlibc_metadata;

/** What one atom of a surface stands for. */
typedef enum potlibc_atom_kind {
    /** An element, given by its atomic number. */
    POTLIBC_ATOM_ELEMENT = 0,
    /** A pseudo-atom: a group of atoms merged into one mass point. */
    POTLIBC_ATOM_GROUP,
    /** A pseudo-atom: a model atom that stands for no particular element. */
    POTLIBC_ATOM_MODEL
} potlibc_atom_kind;

/** Where potlibc_atom.mass comes from. */
typedef enum potlibc_mass_source {
    /** The atom is an element. The caller chooses the isotope, and mass is NaN. */
    POTLIBC_MASS_ELEMENT = 0,
    /** The publication of the surface states the mass. */
    POTLIBC_MASS_STATED,
    /** The mass is that of the published surfaces of the same family. */
    POTLIBC_MASS_INFERRED,
    /** No source states the mass, and mass is NaN. */
    POTLIBC_MASS_NOT_STATED
} potlibc_mass_source;

/**
 * One atom of a surface, as potlibc_get_atom() describes it.
 *
 * String pointers remain valid until the associated handle is destroyed.
 */
typedef struct potlibc_atom {
    /** Element symbol, or the letter of a pseudo-atom followed by a star. */
    const char *label;
    /** What a pseudo-atom stands for; empty for an element. */
    const char *description;
    /** Atomic number; zero for a pseudo-atom and only for a pseudo-atom. */
    int atomic_number;
    /** Element, merged group or model atom. */
    potlibc_atom_kind kind;
    /** Mass of a pseudo-atom in unified atomic mass units, or NaN. */
    double mass;
    /** Where the mass comes from, or why there is none. */
    potlibc_mass_source mass_source;
    /** Publication that gives the mass; empty when there is none. */
    const char *mass_reference;
} potlibc_atom;

/** Where potlibc_electronic_state.charge comes from. */
typedef enum potlibc_charge_source {
    /** The deposit does not settle the charge, and charge is
     *  POTLIBC_UNKNOWN_CHARGE. */
    POTLIBC_CHARGE_UNKNOWN = 0,
    /** The source names the ion. */
    POTLIBC_CHARGE_STATED,
    /** The source gives the formula of the system without a sign, and the
     *  charge is zero. The deposit writes an ion into the formula, as in
     *  "H3plus". */
    POTLIBC_CHARGE_FORMULA
} potlibc_charge_source;

/** Value of potlibc_electronic_state.charge when the charge is not known. */
#define POTLIBC_UNKNOWN_CHARGE INT_MIN

/**
 * Charge and spin of a surface, as potlibc_get_electronic_state() gives them.
 *
 * String pointers remain valid until the associated handle is destroyed.
 */
typedef struct potlibc_electronic_state {
    /** Total charge in units of the elementary charge, or
     *  POTLIBC_UNKNOWN_CHARGE. */
    int charge;
    /** Where the charge comes from, or that it is not known. */
    potlibc_charge_source charge_source;
    /** File of the deposit and its words that give the charge, or the reason
     *  why it is not known. */
    const char *charge_reference;
    /** Spin multiplicity 2S + 1, or zero when the deposit does not state it. */
    int multiplicity;
    /** File of the deposit and its words that state the multiplicity; empty
     *  when none does. */
    const char *multiplicity_reference;
} potlibc_electronic_state;

/** Where potlibc_reference_geometry.coordinates come from. */
typedef enum potlibc_geometry_source {
    /** The deposit gives no geometry of the system, and coordinates is
     *  NULL. */
    POTLIBC_GEOMETRY_NONE = 0,
    /** The deposit gives the geometry for this surface. */
    POTLIBC_GEOMETRY_SURFACE,
    /** The deposit gives the geometry for another surface of the same system.
     *  It need not be a stationary point of this one. */
    POTLIBC_GEOMETRY_SYSTEM
} potlibc_geometry_source;

/**
 * Reference geometry of a surface, as potlibc_get_reference_geometry() gives
 * it.
 *
 * Pointers remain valid until the associated handle is destroyed.
 */
typedef struct potlibc_reference_geometry {
    /** Where the geometry comes from, or that there is none. */
    potlibc_geometry_source source;
    /** Cartesian coordinates in Bohr in the deposited atom ordering; length
     *  3 * atom_count. NULL when there is no geometry. */
    const double *coordinates;
    /** What the geometry is, such as a minimum or a test input; empty when
     *  there is none. */
    const char *description;
    /** File of the deposit and the place in it that give the geometry; empty
     *  when there is none. */
    const char *reference;
} potlibc_reference_geometry;

/**
 * Create an isolated handle for a fixed-size surface.
 *
 * @param surface_id NUL-terminated canonical catalog identifier.
 * @param handle Receives the new handle on success and NULL on failure.
 * @return POTLIBC_SUCCESS or a diagnostic status.
 *
 * Variable-size surfaces return POTLIBC_ERROR_ATOM_COUNT_REQUIRED.
 * The returned handle may be used concurrently with other handles, but calls
 * on the same handle must not overlap.
 */
POTLIBC_API potlibc_status potlibc_create(const char *surface_id,
                                          potlibc_handle **handle);

/**
 * Create an isolated handle for a variable-size surface.
 *
 * @param surface_id NUL-terminated canonical catalog identifier.
 * @param atom_count Number of atoms in every geometry evaluated by the handle.
 * @param handle Receives the new handle on success and NULL on failure.
 * @return POTLIBC_SUCCESS or a diagnostic status.
 *
 * A zero atom count returns POTLIBC_ERROR_INVALID_ATOM_COUNT.
 * Fixed-size surfaces return POTLIBC_ERROR_ATOM_COUNT_UNEXPECTED.
 * A variable-size surface whose metadata rejects the count returns
 * POTLIBC_ERROR_INVALID_ATOM_COUNT.
 */
POTLIBC_API potlibc_status potlibc_create_sized(const char *surface_id,
                                                size_t atom_count,
                                                potlibc_handle **handle);

/**
 * Destroy a handle. Passing NULL is permitted.
 *
 * The caller must ensure no operation on @p handle is in progress.
 */
POTLIBC_API void potlibc_destroy(potlibc_handle *handle);

/**
 * Read immutable metadata for a handle.
 *
 * @param handle Live surface handle.
 * @param metadata Receives borrowed metadata pointers.
 * @return POTLIBC_SUCCESS or POTLIBC_ERROR_NULL_POINTER.
 */
POTLIBC_API potlibc_status potlibc_get_metadata(
    const potlibc_handle *handle, potlibc_metadata *metadata);

/**
 * Describe one atom of a surface.
 *
 * @param handle Live surface handle.
 * @param index Position of the atom in the deposited ordering, from zero.
 * @param atom Receives the description.
 * @return POTLIBC_SUCCESS, POTLIBC_ERROR_NULL_POINTER,
 * POTLIBC_ERROR_ATOM_INDEX, or POTLIBC_ERROR_UNSUPPORTED when the catalog does
 * not know the element.
 *
 * Some surfaces replace a group of atoms by one mass point, or use model
 * atoms. Their kind is not POTLIBC_ATOM_ELEMENT and their atomic number is
 * zero.
 */
POTLIBC_API potlibc_status potlibc_get_atom(
    const potlibc_handle *handle, size_t index, potlibc_atom *atom);

/**
 * Give the charge of a surface, and its spin where the deposit states it.
 *
 * @param handle Live surface handle.
 * @param state Receives the charge, the spin and their sources.
 * @return POTLIBC_SUCCESS or POTLIBC_ERROR_NULL_POINTER.
 *
 * A value that is not known is POTLIBC_UNKNOWN_CHARGE or a zero multiplicity,
 * and never a guess.
 */
POTLIBC_API potlibc_status potlibc_get_electronic_state(
    const potlibc_handle *handle, potlibc_electronic_state *state);

/**
 * Give the reference geometry of a surface and its source.
 *
 * @param handle Live surface handle.
 * @param geometry Receives the coordinates and their source.
 * @return POTLIBC_SUCCESS or POTLIBC_ERROR_NULL_POINTER.
 *
 * A surface without a geometry in the deposit returns POTLIBC_SUCCESS with
 * the source POTLIBC_GEOMETRY_NONE.
 */
POTLIBC_API potlibc_status potlibc_get_reference_geometry(
    const potlibc_handle *handle, potlibc_reference_geometry *geometry);

/**
 * Evaluate a batch of geometries.
 *
 * @param handle Live surface handle.
 * @param count Number of geometries; must be greater than zero.
 * @param x Row-major coordinates with shape [count][3 * atom_count], in Bohr.
 * @param energy Output array of length count, in Hartree.
 * @param force Optional row-major output with the same shape as @p x,
 * containing -dE/dx in Hartree/Bohr.
 * @return POTLIBC_SUCCESS or a diagnostic status.
 */
POTLIBC_API potlibc_status potlibc_evaluate(
    potlibc_handle *handle, size_t count, const double *x, double *energy,
    double *force);

/**
 * Evaluate the forward-mode directional derivative of the energy.
 *
 * @param handle Live surface handle.
 * @param count Number of geometries.
 * @param x Row-major coordinates with shape [count][3 * atom_count].
 * @param direction Row-major direction vectors with the same shape as @p x.
 * @param derivative Output array of length count containing grad(E) dot
 * direction in Hartree/Bohr.
 * @return POTLIBC_SUCCESS or a diagnostic status.
 *
 * This independent dual-number path is also the oracle used to verify each
 * generated analytic force adapter.
 */
POTLIBC_API potlibc_status potlibc_energy_directional_derivative(
    potlibc_handle *handle, size_t count, const double *x,
    const double *direction, double *derivative);

/**
 * Evaluate an analytic Hessian-vector product without forming a Hessian.
 *
 * @param handle Live surface handle.
 * @param count Number of geometries.
 * @param x Row-major coordinates with shape [count][3 * atom_count].
 * @param direction Row-major direction vectors with the same shape as @p x.
 * @param product Row-major output with the same shape as @p x, in
 * Hartree/Bohr^2.
 * @return POTLIBC_SUCCESS, POTLIBC_ERROR_UNSUPPORTED, or another diagnostic
 * status.
 *
 * The operation is available when POTLIBC_CAP_HVP is set. It propagates a
 * mixed forward-dual seed through the generated surface and never allocates a
 * full Hessian.
 *
 * Where three atoms lie on a line, or four in a plane, the product also includes
 * the curvature of terms that the source skips there. If the surface has a kink
 * at such a shape, the call returns POTLIBC_ERROR_NO_CURVATURE.
 */
POTLIBC_API potlibc_status potlibc_hessian_vector_product(
    potlibc_handle *handle, size_t count, const double *x,
    const double *direction, double *product);

/**
 * Evaluate directional derivatives of the analytic gradient through a given
 * order.
 *
 * @param handle Live surface handle.
 * @param count Number of geometries.
 * @param order Highest derivative order, in 1..POTLIBC_JET_MAX_ORDER.
 * @param x Row-major coordinates with shape [count][3 * atom_count], in Bohr.
 * @param direction Row-major direction vectors with the same shape as @p x.
 * @param jet Row-major output with shape [order][count][3 * atom_count].
 * @param report Optional roundoff report, written only on success.
 * @return POTLIBC_SUCCESS, POTLIBC_ERROR_UNSUPPORTED,
 * POTLIBC_ERROR_JET_ORDER, or another diagnostic status.
 *
 * jet[k - 1] is the k-th derivative with respect to t of the gradient of
 * E(x + t direction) at t = 0, in Hartree/Bohr^(k + 1) times the direction
 * to the power k. Order 1 is the Hessian-vector product, order 2 contracts the
 * third derivative tensor with the direction twice and order 3 contracts the
 * fourth derivative tensor with it three times. They are exact forward-mode
 * values, not Taylor coefficients, and no differencing step is used.
 *
 * The operation is available when POTLIBC_CAP_GRADIENT_JET is set.
 */
POTLIBC_API potlibc_status potlibc_gradient_jet(
    potlibc_handle *handle, size_t count, size_t order, const double *x,
    const double *direction, double *jet, potlibc_jet_report *report);

/**
 * Give the number of diabatic states of a surface.
 *
 * @param handle Live surface handle.
 * @param states Receives the number of states, or zero when the deposited
 * source has no diabatic matrix.
 * @return POTLIBC_SUCCESS or POTLIBC_ERROR_NULL_POINTER.
 */
POTLIBC_API potlibc_status potlibc_get_diabatic_state_count(
    const potlibc_handle *handle, size_t *states);

/**
 * Evaluate the diabatic energies and the couplings between the states.
 *
 * They are the elements of the matrix in the deposited source: the energies are
 * its diagonal, and the couplings are the elements above it. With N states from
 * potlibc_get_diabatic_state_count() there are P = N (N - 1) / 2 couplings, by
 * rows: 12, 13, ..., 1N, 23, and so on. The states keep the order of the source.
 * For all surfaces with states, the energy of potlibc_evaluate() is the lowest
 * eigenvalue of this matrix.
 *
 * @param handle Live surface handle.
 * @param count Number of geometries; must be greater than zero.
 * @param x Row-major coordinates with shape [count][3 * atom_count], in Bohr.
 * @param states Output with shape [count][N], in Hartree.
 * @param coupling Output with shape [count][P], in Hartree. The sign is that of
 * the source.
 * @param states_gradient Optional output with shape [count][N][3 * atom_count],
 * containing the gradient of each diabatic energy in Hartree/Bohr. This is the
 * derivative itself and not a force, which has the opposite sign.
 * @param coupling_gradient Optional output with shape
 * [count][P][3 * atom_count], containing the gradient of each coupling in
 * Hartree/Bohr.
 * @return POTLIBC_SUCCESS, POTLIBC_ERROR_UNSUPPORTED when the surface has no
 * diabatic matrix, or another diagnostic status.
 *
 * The operation is available when POTLIBC_CAP_DIABATIC_STATES is set.
 */
POTLIBC_API potlibc_status potlibc_evaluate_diabatic_states(
    potlibc_handle *handle, size_t count, const double *x, double *states,
    double *coupling, double *states_gradient, double *coupling_gradient);

/**
 * Return a static English description of a status value.
 *
 * The returned pointer is never NULL and must not be freed.
 */
POTLIBC_API const char *potlibc_status_string(potlibc_status status);

#ifdef __cplusplus
}
#endif
#endif
