/* SPDX-FileCopyrightText: 2026 Rohit Goswami
 * SPDX-License-Identifier: BSD-3-Clause
 */
#include "potlibc.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

enum { atoms = 7, coordinates = 3 * atoms, oxygen = 5, hydrogen = 6 };

/* The eclipsed OH + CH4 saddle of ch4oh2014 in bohr, in the order H C H H H O H.
 * O is at the origin and OH lies on z, so the OH length is exactly the 0.97060
 * angstrom equilibrium length of the deposit, which converts with 0.52918. The
 * Morse term (1 - exp(-a*(r - re)))**2.d0 then has a base of exactly zero. */
static const double saddle[coordinates] = {
    2.493710270526085,  0.0,                -0.656920983817159,
    4.870158951041407,  0.0,                -1.289377499767246,
    5.979064097740677,  0.0,                 0.451648295855575,
    5.206873752668684,  1.706900984028550,  -2.400389642597012,
    5.206873752668684, -1.706900984028550,  -2.400389642597012,
    0.0,                0.0,                 0.0,
    0.0,                0.0,                 0.97060 / 0.52918
};

static int check_stretch(const char *surface)
{
    const double step = 1.0e-5;
    const double component = sqrt(0.5);
    potlibc_handle *handle = NULL;
    double direction[coordinates] = {0.0};
    double product[coordinates];
    double plus[coordinates];
    double minus[coordinates];
    double force_plus[coordinates];
    double force_minus[coordinates];
    double energy;
    double curvature = 0.0;
    double reference = 0.0;
    double max_error = 0.0;

    direction[3 * oxygen + 2] = -component;
    direction[3 * hydrogen + 2] = component;
    for (int index = 0; index < coordinates; ++index) {
        plus[index] = saddle[index] + step * direction[index];
        minus[index] = saddle[index] - step * direction[index];
    }
    if (potlibc_create(surface, &handle) != POTLIBC_SUCCESS ||
        potlibc_hessian_vector_product(
            handle, 1, saddle, direction, product) != POTLIBC_SUCCESS ||
        potlibc_evaluate(
            handle, 1, plus, &energy, force_plus) != POTLIBC_SUCCESS ||
        potlibc_evaluate(
            handle, 1, minus, &energy, force_minus) != POTLIBC_SUCCESS) {
        fprintf(stderr, "%s: evaluation failed\n", surface);
        potlibc_destroy(handle);
        return 0;
    }
    potlibc_destroy(handle);
    for (int index = 0; index < coordinates; ++index) {
        const double finite_difference =
            -(force_plus[index] - force_minus[index]) / (2.0 * step);

        curvature += direction[index] * product[index];
        reference += direction[index] * finite_difference;
        max_error = fmax(max_error, fabs(product[index] - finite_difference));
    }
    printf("%s: OH stretch curvature %.12f, finite difference %.12f, "
           "maximum error %.3e\n", surface, curvature, reference, max_error);
    if (!(max_error < 1.0e-7) || !(reference > 0.5)) {
        fprintf(stderr, "%s: OH stretch HVP disagrees with gradient FD\n",
                surface);
        return 0;
    }
    return 1;
}

int main(void)
{
    int passed = check_stretch("ch4oh2014");

    passed = check_stretch("ch4oh2001") && passed;
    passed = check_stretch("geh4oh-2014") && passed;
    return passed ? 0 : 1;
}
