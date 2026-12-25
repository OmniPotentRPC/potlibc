/* SPDX-FileCopyrightText: 2026 Rohit Goswami
 * SPDX-License-Identifier: BSD-3-Clause
 */
#ifndef POTLIBC_ALIGNED_H
#define POTLIBC_ALIGNED_H

#include "collinear.h"

#include <stdbool.h>
#include <stddef.h>

typedef void (*potlibc_forces_fn)(int, const double *, double *, double *);

/*
 * Three atoms on a line or four atoms in a plane. `length` is the smallest of the
 * longest distances in each such group.
 */
typedef struct potlibc_alignment {
    double length;
    bool found;
    /* One group is exactly aligned, up to rounding. */
    bool exact;
} potlibc_alignment;

potlibc_alignment potlibc_find_alignment(const double *x, size_t atoms);

/* Number of doubles that potlibc_check_aligned() needs in `work`. */
size_t potlibc_aligned_work_size(size_t atoms);

/*
 * Check one Hessian-vector product of a surface with more than three atoms
 * against the slope of the forces, and replace it where they differ. Call it
 * only where potlibc_find_alignment() finds a group. `product` may hold values
 * that are not finite.
 */
potlibc_collinear_result potlibc_check_aligned(
    potlibc_directional_fn directional, potlibc_forces_fn forces, size_t atoms,
    potlibc_alignment shape, const double *x, const double *direction,
    double *product, double *work);

#endif
