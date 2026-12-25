/* SPDX-FileCopyrightText: 2026 Rohit Goswami
 * SPDX-License-Identifier: BSD-3-Clause
 */
#ifndef POTLIBC_COLLINEAR_H
#define POTLIBC_COLLINEAR_H

typedef void (*potlibc_directional_fn)(int, const double *, const double *,
                                       double *);
typedef void (*potlibc_hvp_fn)(int, const double *, const double *, double *);

typedef enum potlibc_collinear_result {
    POTLIBC_COLLINEAR_KEPT,
    POTLIBC_COLLINEAR_REPAIRED,
    POTLIBC_COLLINEAR_NO_CURVATURE,
    POTLIBC_COLLINEAR_NOT_FINITE
} potlibc_collinear_result;

/*
 * Check one Hessian-vector product of a three-atom surface against the slope
 * of the analytic gradient, and correct it where the three atoms lie on a
 * line. Does nothing at any other shape.
 */
potlibc_collinear_result potlibc_repair_collinear(
    potlibc_directional_fn directional, potlibc_hvp_fn hvp, const double x[9],
    const double direction[9], double product[9]);

#endif
