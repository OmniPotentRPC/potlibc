/* SPDX-FileCopyrightText: 2026 Rohit Goswami
 * SPDX-License-Identifier: BSD-3-Clause
 */
#include "potlibc.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* nah25f executes STOP when all of its atoms coincide. */
static const double coincident[9];
static const double triangle[9] = {
    0.0, 0.0, 0.0, 3.6, 0.0, 0.0, 1.8, 3.1, 0.0,
};
static const double direction[9] = {
    0.3, -0.1, 0.2, 0.1, 0.4, -0.3, -0.2, 0.1, 0.5,
};

static int finished;

static void fail_unfinished_test(void)
{
    if (!finished) {
        fputs("a STOP ended the calling program\n", stderr);
        _Exit(1);
    }
}

static void check(int condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "%s\n", message);
        finished = 1;
        exit(1);
    }
}

int main(void)
{
    potlibc_handle *handle = NULL;
    double energy, derivative, repeated;
    double force[9], repeated_force[9], product[9];

    if (atexit(fail_unfinished_test) != 0) return 1;
    check(potlibc_create("nah25f", &handle) == POTLIBC_SUCCESS, "creation");
    check(potlibc_evaluate(handle, 1, triangle, &energy, force) ==
              POTLIBC_SUCCESS, "energy before the STOP");

    check(potlibc_evaluate(handle, 1, coincident, &repeated, NULL) ==
              POTLIBC_ERROR_SURFACE_STOPPED, "energy status");
    check(potlibc_evaluate(handle, 1, coincident, &repeated, repeated_force) ==
              POTLIBC_ERROR_SURFACE_STOPPED, "force status");
    check(potlibc_energy_directional_derivative(
              handle, 1, coincident, direction, &derivative) ==
              POTLIBC_ERROR_SURFACE_STOPPED, "directional derivative status");
    check(potlibc_hessian_vector_product(
              handle, 1, coincident, direction, product) ==
              POTLIBC_ERROR_SURFACE_STOPPED, "Hessian-vector product status");
    check(strstr(potlibc_status_string(POTLIBC_ERROR_SURFACE_STOPPED),
                 "STOP") != NULL, "status string");

    check(potlibc_evaluate(handle, 1, triangle, &repeated, repeated_force) ==
              POTLIBC_SUCCESS, "energy after the STOP");
    check(memcmp(&energy, &repeated, sizeof(energy)) == 0 &&
              memcmp(force, repeated_force, sizeof(force)) == 0,
          "a STOP changed later results");
    potlibc_destroy(handle);

    puts("STOP: four calls return a status and leave the handle usable");
    finished = 1;
    return 0;
}
