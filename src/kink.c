/* SPDX-FileCopyrightText: 2026 Rohit Goswami
 * SPDX-License-Identifier: BSD-3-Clause
 *
 * Decide what the derivative of a bend term is where three atoms are in line,
 * and what the energy is where a source picks one of two equally near atoms.
 *
 * An angle taken from an inverse cosine has a turning point at 0 and 180
 * degrees. A bend energy whose slope is not zero there has a kink: its force
 * points in opposite directions on the two sides, so no force exists at it.
 * An angle taken from the size of a cosine has the same turning point at 90
 * degrees.
 */
#include <float.h>
#include <math.h>
#include <stddef.h>

/* Rounding leaves the cosine of atoms in line up to three epsilons from 1 or
 * -1. Four of them are an angle of 4e-8 rad. */
static const double KINK_WIDTH = 4.0 * DBL_EPSILON;
/* The cosine of a bond in a plane also takes up the rounding of the
 * coordinates. This is an angle of 1.4e-14 rad. */
static const double FOLD_WIDTH = 64.0 * DBL_EPSILON;
/* A slope that is lost in the rounding of the energy makes no kink. This holds
 * for atoms too far apart to have a bend term. */
static const double KINK_SLOPE = 1e-16;
/* A step of the energy below this, in hartree, is lost in its rounding. */
static const double JUMP_SIZE = 1e-14;
/* Equal distances differ by up to 12 epsilons with a molecule 10 bohr from the
 * origin. This leaves room for 50 bohr. */
static const double TIE_WIDTH = 64.0 * DBL_EPSILON;

enum { NO_KINK = 0, FLAT = 1, KINK = 2, JUMP = 3 };

/* The host sets this before it initializes the plugin, so the state snapshot
 * always holds it. */
static const int *energy_only;

void potlibc_kink_energy_only(const int *flag)
{
    energy_only = flag;
}

static int kind_of_slope(double slope)
{
    if (fabs(slope) <= KINK_SLOPE || (energy_only != NULL && *energy_only)) {
        return FLAT;
    }
    return KINK;
}

/*
 * `factor` times (angle - `rest`) is the slope of the energy in the angle.
 * FLAT asks for derivatives of zero: the term has none that count, or the
 * caller wants only the energy, which exists at a kink.
 */
int potlibc_kink_kind(double cosine, double rest, double factor)
{
    double beyond = fabs(cosine) - 1.0;
    if (!(beyond >= -KINK_WIDTH)) {
        return NO_KINK;
    }
    if (beyond > KINK_WIDTH) {
        /* Not rounding: distances that no three points have. The angle stays
         * at 0 or 180 degrees in this whole region. */
        return FLAT;
    }
    return kind_of_slope(factor *
                         ((cosine > 0.0 ? 0.0 : acos(-1.0)) - rest));
}

/* The same for the angle whose cosine is -fabs(`cosine`), at 90 degrees. */
int potlibc_fold_kind(double cosine, double rest, double factor)
{
    if (!(fabs(cosine) <= FOLD_WIDTH)) {
        return NO_KINK;
    }
    return kind_of_slope(factor * (acos(0.0) - rest));
}

int potlibc_equally_near(double first, double second)
{
    return fabs(first - second) <= TIE_WIDTH * fmax(fabs(first), fabs(second));
}

/*
 * A source that uses only the nearest of several atoms changes its term where
 * two are equally near. `step` is the difference of the two terms in hartree,
 * and `slope` the size of their derivative. The terms belong to other atoms, so
 * their forces differ unless the term is flat.
 */
int potlibc_choice_kind(double step, double slope)
{
    if (fabs(step) > JUMP_SIZE) {
        return JUMP;
    }
    return kind_of_slope(slope);
}
