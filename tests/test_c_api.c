/* SPDX-FileCopyrightText: 2026 Rohit Goswami
 * SPDX-License-Identifier: BSD-3-Clause
 */
#include "potlibc.h"
#include "ch52008_unit.h"

#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static const double x[18] = {
    2.5448986937601746, 3.0319878740728727, 2.603957609783651,
    1.1100980488026544, 1.3613545004038685, 1.1486133528262976,
    0.013880929393421192, 0.2086334261632169, 2.457516169583444,
    2.4611712350631576, 0.21486419033998002, 0.07550700261319757,
    -0.09665148160819977, 2.4937031206965017, -0.0782634154328256,
    3.3853544918540113, 4.100244654765713, 3.5175358525837166,
};
static const double direction[18] = {
    -0.31, 0.29, -0.23, 0.19, -0.17, 0.13, -0.11, 0.07, -0.05,
    0.03, -0.02, 0.01, 0.04, -0.06, 0.08, -0.12, 0.16, -0.18,
};
static const double expected_energy = 0x1.885b2451b0c60p-6;
/* The force and the product are those of the reference kernel. */
static const double reference_force[18] = {
    -0x1.8316b6e1e082bp-12, 0x1.1201ad10d0427p-10,
    0x1.2df60c85d1378p-11, 0x1.28b85073adbadp-9,
    -0x1.04481763e2e94p-8, -0x1.4069c0e61ceccp-9,
    -0x1.4cc897c6a6f6dp-13, 0x1.8312a8eb50d7cp-12,
    0x1.977fd446af83dp-12, -0x1.49438572248c4p-9,
    0x1.41bb2fdbe7984p-9, 0x1.7defd11a38807p-10,
    0x1.9220ac0c86087p-12, 0x1.9eec4f2507d27p-13,
    0x1.a0e04b091d913p-19, 0x1.9bb3feac645efp-12,
    -0x1.8f9e358890dfcp-14, 0x1.4e114dfa1455fp-16,
};
static const double reference_hvp[18] = {
    -0x1.7ddbef4065ddcp-11, 0x1.997d00896570cp-6,
    0x1.95c8d5837a79cp-9, 0x1.1e7f15301e18dp-4,
    -0x1.9c2884f59d46fp-4, 0x1.67ba3cb02433dp-5,
    -0x1.8c6d9a9cfce27p-10, 0x1.b8cfc35517323p-6,
    -0x1.86658c96a6ee4p-6, -0x1.bdfab35359e1ap-6,
    0x1.c4470493f4e69p-6, 0x1.215ed7e63d170p-7,
    -0x1.2aa7d2c4dfedfp-5, 0x1.09a47ff7e4a43p-5,
    -0x1.aaec0d1de68f5p-6, -0x1.07f10afe2ea37p-8,
    -0x1.727569178b6b1p-7, -0x1.862d993d23134p-8,
};

static int check(double actual, double expected)
{
    return actual == expected;
}

static int check_atoms(const potlibc_handle *element_handle)
{
    potlibc_handle *handle;
    potlibc_metadata metadata;
    potlibc_atom atom;
    if (potlibc_get_atom(element_handle, 1, &atom) != POTLIBC_SUCCESS ||
        atom.kind != POTLIBC_ATOM_ELEMENT || atom.atomic_number != 6 ||
        strcmp(atom.label, "C") != 0 || !isnan(atom.mass) ||
        atom.mass_source != POTLIBC_MASS_ELEMENT)
        return 1;
    if (potlibc_get_atom(NULL, 0, &atom) != POTLIBC_ERROR_NULL_POINTER ||
        potlibc_get_atom(element_handle, 0, NULL) !=
            POTLIBC_ERROR_NULL_POINTER ||
        potlibc_get_atom(element_handle, 6, &atom) !=
            POTLIBC_ERROR_ATOM_INDEX)
        return 1;
    if (potlibc_create("chc7m0", &handle) != POTLIBC_SUCCESS) return 1;
    if (potlibc_get_metadata(handle, &metadata) != POTLIBC_SUCCESS ||
        potlibc_get_atom(handle, 2, &atom) != POTLIBC_SUCCESS)
        return 1;
    if (metadata.atomic_numbers[2] != 0 || atom.atomic_number != 0 ||
        atom.kind != POTLIBC_ATOM_GROUP || strcmp(atom.label, "C*") != 0 ||
        atom.mass != 15.0 || atom.mass_source != POTLIBC_MASS_STATED ||
        strstr(metadata.atom_ordering, "C* (pseudo-atom") == NULL)
        return 1;
    potlibc_destroy(handle);
    return 0;
}

static int check_states(const potlibc_handle *cbe)
{
    potlibc_handle *handle;
    potlibc_electronic_state state;
    if (potlibc_get_electronic_state(NULL, &state) !=
            POTLIBC_ERROR_NULL_POINTER ||
        potlibc_get_electronic_state(cbe, NULL) != POTLIBC_ERROR_NULL_POINTER)
        return 1;
    if (potlibc_get_electronic_state(cbe, &state) != POTLIBC_SUCCESS ||
        state.charge != 0 || state.charge_source != POTLIBC_CHARGE_FORMULA ||
        state.multiplicity != 0 || state.multiplicity_reference[0] != '\0')
        return 1;
    if (potlibc_create("h3pluskbnn", &handle) != POTLIBC_SUCCESS) return 1;
    if (potlibc_get_electronic_state(handle, &state) != POTLIBC_SUCCESS ||
        state.charge != 1 || state.charge_source != POTLIBC_CHARGE_STATED ||
        strstr(state.charge_reference, "H3plus") == NULL)
        return 1;
    potlibc_destroy(handle);
    if (potlibc_create("chc7m0", &handle) != POTLIBC_SUCCESS) return 1;
    if (potlibc_get_electronic_state(handle, &state) != POTLIBC_SUCCESS ||
        state.charge != POTLIBC_UNKNOWN_CHARGE ||
        state.charge_source != POTLIBC_CHARGE_UNKNOWN ||
        state.charge_reference[0] == '\0')
        return 1;
    potlibc_destroy(handle);
    if (potlibc_create("o4-triplet-v2", &handle) != POTLIBC_SUCCESS) return 1;
    if (potlibc_get_electronic_state(handle, &state) != POTLIBC_SUCCESS ||
        state.multiplicity != 3 || state.multiplicity_reference[0] == '\0')
        return 1;
    potlibc_destroy(handle);
    return 0;
}

static int check_geometries(potlibc_handle *cbe)
{
    potlibc_handle *handle;
    potlibc_metadata metadata;
    potlibc_reference_geometry geometry;
    double energy;
    if (potlibc_get_reference_geometry(NULL, &geometry) !=
            POTLIBC_ERROR_NULL_POINTER ||
        potlibc_get_reference_geometry(cbe, NULL) !=
            POTLIBC_ERROR_NULL_POINTER)
        return 1;
    if (potlibc_get_reference_geometry(cbe, &geometry) != POTLIBC_SUCCESS ||
        potlibc_get_metadata(cbe, &metadata) != POTLIBC_SUCCESS ||
        geometry.source != POTLIBC_GEOMETRY_SYSTEM ||
        geometry.coordinates != metadata.reference_geometry ||
        geometry.coordinates[0] != 2.23029900 ||
        potlibc_evaluate(cbe, 1, geometry.coordinates, &energy, NULL) !=
            POTLIBC_SUCCESS ||
        !isfinite(energy))
        return 1;
    if (potlibc_create("ch4oh2014", &handle) != POTLIBC_SUCCESS) return 1;
    if (potlibc_get_reference_geometry(handle, &geometry) != POTLIBC_SUCCESS ||
        potlibc_get_metadata(handle, &metadata) != POTLIBC_SUCCESS ||
        geometry.source != POTLIBC_GEOMETRY_NONE ||
        geometry.coordinates != NULL || geometry.description[0] != '\0' ||
        metadata.reference_geometry[0] != 0.0)
        return 1;
    potlibc_destroy(handle);
    return 0;
}

static int check_diabatic_states(potlibc_handle *cbe)
{
    static const double shape[9] = {0.0, 0.0, 0.0, 3.19, 0.0, 0.0, 3.04, 1.9, 0.0};
    potlibc_handle *handle;
    potlibc_metadata metadata;
    size_t count = 9;
    double states[2], coupling[1], slope[18], coupling_slope[9], energy;
    if (potlibc_get_diabatic_state_count(NULL, &count) !=
            POTLIBC_ERROR_NULL_POINTER ||
        potlibc_get_diabatic_state_count(cbe, NULL) !=
            POTLIBC_ERROR_NULL_POINTER ||
        potlibc_get_diabatic_state_count(cbe, &count) != POTLIBC_SUCCESS ||
        count != 0 || potlibc_get_metadata(cbe, &metadata) != POTLIBC_SUCCESS ||
        (metadata.capabilities & POTLIBC_CAP_DIABATIC_STATES) != 0 ||
        potlibc_evaluate_diabatic_states(cbe, 1, x, states, coupling, NULL,
                                         NULL) != POTLIBC_ERROR_UNSUPPORTED)
        return 1;
    if (potlibc_create("nafh2d", &handle) != POTLIBC_SUCCESS) return 1;
    if (potlibc_get_diabatic_state_count(handle, &count) != POTLIBC_SUCCESS ||
        count != 2 ||
        potlibc_get_metadata(handle, &metadata) != POTLIBC_SUCCESS ||
        (metadata.capabilities & POTLIBC_CAP_DIABATIC_STATES) == 0)
        return 1;
    if (potlibc_evaluate_diabatic_states(handle, 1, shape, NULL, coupling,
                                         NULL, NULL) !=
            POTLIBC_ERROR_NULL_POINTER ||
        potlibc_evaluate_diabatic_states(handle, 1, shape, states, NULL, NULL,
                                         NULL) != POTLIBC_ERROR_NULL_POINTER ||
        potlibc_evaluate_diabatic_states(handle, 0, shape, states, coupling,
                                         NULL, NULL) !=
            POTLIBC_ERROR_INVALID_COUNT ||
        potlibc_evaluate_diabatic_states(handle, INT_MAX, shape, states,
                                         coupling, NULL, NULL) !=
            POTLIBC_ERROR_COUNT_RANGE ||
        potlibc_evaluate_diabatic_states(
            handle, 1, (double[9]){NAN}, states, coupling, NULL, NULL) !=
            POTLIBC_ERROR_NONFINITE_INPUT)
        return 1;
    if (potlibc_evaluate_diabatic_states(handle, 1, shape, states, coupling,
                                         slope, coupling_slope) !=
            POTLIBC_SUCCESS ||
        potlibc_evaluate(handle, 1, shape, &energy, NULL) != POTLIBC_SUCCESS)
        return 1;
    if (fabs(states[0] - 0.07133055764822) > 1e-12 ||
        fabs(coupling[0] - 0.03520979426618) > 1e-12 ||
        fabs(states[1] - 0.07099259391866) > 1e-12 ||
        fabs(0.5 * (states[0] + states[1]) -
             hypot(0.5 * (states[0] - states[1]), coupling[0]) - energy) > 1e-14)
        return 1;
    for (size_t i = 0; i < 9; ++i)
        if (!isfinite(slope[i]) || !isfinite(slope[9 + i]) ||
            !isfinite(coupling_slope[i]))
            return 1;
    potlibc_destroy(handle);
    return 0;
}

int main(void)
{
    potlibc_handle *handle;
    potlibc_metadata metadata;
    double energy, force[18], product[18];
    double force_error = 0.0, hvp_error = 0.0;
    if (potlibc_create("ch52008", &handle) != POTLIBC_SUCCESS) return 1;
    if (potlibc_get_metadata(handle, &metadata) != POTLIBC_SUCCESS) return 2;
    if (metadata.atom_count != 6 ||
        (metadata.capabilities & (POTLIBC_CAP_ENERGY | POTLIBC_CAP_FORCES |
                                  POTLIBC_CAP_HVP)) !=
            (POTLIBC_CAP_ENERGY | POTLIBC_CAP_FORCES | POTLIBC_CAP_HVP))
        return 3;
    if (potlibc_evaluate(handle, 1, x, &energy, force) != POTLIBC_SUCCESS)
        return 4;
    if (!check(energy, expected_energy)) {
        fprintf(stderr, "CBE energy got %a expected %a\n", energy,
                expected_energy);
        return 5;
    }
    for (size_t i = 0; i < 18; ++i) {
        const double expected = reference_force[i] * ch52008_unit;
        force_error = fmax(force_error, fabs(force[i] - expected));
        if (!check(force[i], expected)) {
            fprintf(stderr, "CBE force[%zu] got %a expected %a\n", i,
                    force[i], expected);
            return 6;
        }
    }
    if (potlibc_hessian_vector_product(handle, 1, x, direction, product) !=
        POTLIBC_SUCCESS) return 7;
    for (size_t i = 0; i < 18; ++i) {
        const double expected = reference_hvp[i] * ch52008_unit;
        hvp_error = fmax(hvp_error, fabs(product[i] - expected));
        if (!check(product[i], expected)) {
            fprintf(stderr, "CBE HVP[%zu] got %a expected %a\n", i,
                    product[i], expected);
            return 8;
        }
    }
    if (check_atoms(handle)) {
        fprintf(stderr, "potlibc_get_atom gives a wrong description\n");
        return 9;
    }
    if (check_states(handle)) {
        fprintf(stderr, "potlibc_get_electronic_state gives a wrong state\n");
        return 10;
    }
    if (check_geometries(handle)) {
        fprintf(stderr,
                "potlibc_get_reference_geometry gives a wrong geometry\n");
        return 11;
    }
    if (check_diabatic_states(handle)) {
        fprintf(stderr,
                "potlibc_evaluate_diabatic_states gives a wrong matrix\n");
        return 12;
    }
    printf("CBE energy=%a energy_abs_error=%a force_max_abs_error=%a "
           "hvp_max_abs_error=%a\n",
           energy, fabs(energy - expected_energy), force_error, hvp_error);
    potlibc_destroy(handle);
    return 0;
}
