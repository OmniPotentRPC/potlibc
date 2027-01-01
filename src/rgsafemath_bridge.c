/* SPDX-FileCopyrightText: 2026 Rohit Goswami
 * SPDX-License-Identifier: BSD-3-Clause
 *
 * Shared rgsafemath C ABI bridge loaded once by libpotlibc and every surface
 * plugin. Linking plugins dynamically against this library keeps each plugin
 * small and prevents plugin_state.c from snapshotting rgsafemath's read-only
 * or runtime state on every surface evaluation.
 */
#include <rgsafemath.h>

struct potlibc_rgsafemath_abi {
    double (*dot2)(const double *, const double *, size_t);
    double (*blue_norm2)(const double *, size_t);
    double (*hypot_certified)(double, double);
    double (*exp_certified)(double);
    double (*ln_certified)(double);
    double (*log10_certified)(double);
    double (*pow_certified)(double, double);
    double (*sin_certified)(double);
    double (*cos_certified)(double);
    double (*tan_certified)(double);
    double (*sinh_certified)(double);
    double (*cosh_certified)(double);
    double (*tanh_certified)(double);
    double (*asin_certified)(double);
    double (*acos_certified)(double);
    double (*atan_certified)(double);
    double (*atan2_certified)(double, double);
    double (*erf_certified)(double);
    double (*erfc_certified)(double);
};

extern const struct potlibc_rgsafemath_abi potlibc_rgsafemath_abi_table;

const struct potlibc_rgsafemath_abi potlibc_rgsafemath_abi_table = {
    rgsafemath_dot2,
    rgsafemath_blue_norm2,
    rgsafemath_hypot_certified,
    rgsafemath_exp_certified,
    rgsafemath_ln_certified,
    rgsafemath_log10_certified,
    rgsafemath_pow_certified,
    rgsafemath_sin_certified,
    rgsafemath_cos_certified,
    rgsafemath_tan_certified,
    rgsafemath_sinh_certified,
    rgsafemath_cosh_certified,
    rgsafemath_tanh_certified,
    rgsafemath_asin_certified,
    rgsafemath_acos_certified,
    rgsafemath_atan_certified,
    rgsafemath_atan2_certified,
    rgsafemath_erf_certified,
    rgsafemath_erfc_certified,
};
