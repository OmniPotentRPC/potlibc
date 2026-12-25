/* SPDX-FileCopyrightText: 2026 Rohit Goswami
 * SPDX-License-Identifier: BSD-3-Clause
 */
#include "potlibc.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* CH3 with H at 3 bohr from carbon in the plane of the top nickel layer. One
 * hydrogen of CH3 is above it. The atoms are H, H, H, H, C. */
static const double level[15] = {
    5.7, 1.692, 0.0,
    3.0, 5.0673, 0.2,
    1.209666, 1.96635, 0.0,
    4.790334, 1.96635, 0.0,
    3.0, 3.0, 0.0,
};
/* CH4 in the metal: two hydrogens are in an electron density above 0.5. */
static const double inside[15] = {
    27.08939, 27.01796, 1.2036,
    27.08939, 24.63076, -1.1836,
    24.70219, 27.01796, -1.1836,
    24.70219, 24.63076, 1.2036,
    25.89579, 25.82436, 0.01,
};
static const double direction[15] = {
    0.3, -0.1, 0.2, 0.1, 0.4, -0.3, -0.2, 0.1, 0.5, 0.2, -0.4, 0.1, 0.3, 0.2, -0.1,
};

/* CH4 with carbon at z = 0; one hydrogen points up. */
static const double methane[15] = {
    25.89063, 25.82544, 2.06512,
    24.21066, 26.80046, -0.69384,
    27.58478, 26.79587, -0.68426,
    25.89579, 23.8749, -0.68809,
    25.89579, 25.82436, 0.0,
};
/* Energies of the deposited methane.f, compiled with -finit-local-zero. */
static const double level_below = 1.714651954752;
static const double level_above = 1.714577687595;
static const double inside_energy = 6.359852002819;
/* The hand of the bend term, which potlibc corrects, moves inside_energy by
 * less than this. The unset arrays moved it by thousands of hartree. */
static const double inside_bound = 5.0e-5;

static void check(int condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "%s\n", message);
        exit(1);
    }
}

static void shift(const double *from, double z, double *to)
{
    memcpy(to, from, 15 * sizeof(*to));
    for (int atom = 0; atom < 5; ++atom) to[3 * atom + 2] += z;
}

/* Move methane from 21 to 15 bohr above the nickel, with one bond stretched.
 * Its atoms come into the range of the nickel between 20 and 16 bohr. */
static void check_approach(potlibc_handle *handle, double stretch)
{
    double x[15], energy, last = 0.0;

    for (int step = 0; step <= 12; ++step) {
        shift(methane, 21.0 - 0.5 * step, x);
        for (int axis = 0; axis < 3; ++axis)
            x[3 + axis] += (stretch - 1.0) *
                           (methane[3 + axis] - methane[12 + axis]);
        check(potlibc_evaluate(handle, 1, x, &energy, NULL) == POTLIBC_SUCCESS,
              "energy above the metal");
        /* 0.01 kcal/mol */
        check(step == 0 || fabs(energy - last) < 1.6e-5,
              "the energy has a step far above the metal");
        last = energy;
    }
}

int main(void)
{
    potlibc_handle *handle = NULL;
    double x[15], force[15], first_force[15], product[15];
    double energy, first, derivative;

    check(potlibc_create("nich4", &handle) == POTLIBC_SUCCESS, "creation");

    check(potlibc_evaluate(handle, 1, level, &energy, NULL) ==
              POTLIBC_ERROR_DISCONTINUOUS, "energy status");
    check(potlibc_evaluate(handle, 1, level, &energy, force) ==
              POTLIBC_ERROR_DISCONTINUOUS, "force status");
    check(potlibc_energy_directional_derivative(
              handle, 1, level, direction, &derivative) ==
              POTLIBC_ERROR_DISCONTINUOUS, "directional derivative status");
    check(potlibc_hessian_vector_product(
              handle, 1, level, direction, product) ==
              POTLIBC_ERROR_DISCONTINUOUS, "Hessian-vector product status");
    check(strstr(potlibc_status_string(POTLIBC_ERROR_DISCONTINUOUS), "jumps") !=
              NULL, "status string");

    shift(level, -1.0e-6, x);
    check(potlibc_evaluate(handle, 1, x, &energy, NULL) == POTLIBC_SUCCESS &&
              fabs(energy - level_below) < 1.0e-6, "energy below z = 0");
    shift(level, 1.0e-6, x);
    check(potlibc_evaluate(handle, 1, x, &energy, NULL) == POTLIBC_SUCCESS &&
              fabs(energy - level_above) < 1.0e-6, "energy above z = 0");

    check(potlibc_evaluate(handle, 1, inside, &first, first_force) ==
              POTLIBC_SUCCESS, "energy in the metal");
    check(fabs(first - inside_energy) < inside_bound,
          "wrong energy in the metal");
    for (int call = 0; call < 3; ++call) {
        check(potlibc_evaluate(handle, 1, inside, &energy, force) ==
                  POTLIBC_SUCCESS, "repeated energy in the metal");
        check(memcmp(&energy, &first, sizeof(energy)) == 0 &&
                  memcmp(force, first_force, sizeof(force)) == 0,
              "a repeated call gave another energy or force");
    }

    /* No combination with the surface point in the bend has weight in compact
     * CH4, so carbon may be at z = 0. */
    shift(inside, -0.01, x);
    for (int atom = 0; atom < 5; ++atom) {
        x[3 * atom] -= 65.89579;
        x[3 * atom + 1] -= 65.82436;
    }
    check(potlibc_evaluate(handle, 1, x, &energy, force) == POTLIBC_SUCCESS &&
              fabs(energy) < 5.0e-5, "compact CH4 away from the metal");

    check_approach(handle, 1.0);
    check_approach(handle, 1.5);
    potlibc_destroy(handle);

    puts("nich4: the jump at z = 0, and the energy in the metal and far above it");
    return 0;
}
