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
 * degrees. A surface that treats the nearest atom in its own way can have a
 * kink where two atoms are equally near.
 *
 * Three atoms in line also have no plane, and a torsion about a bond has no
 * value when an atom lies on that bond's line. Where the energy depends on such
 * a plane or torsion it has a different limit from each side. Some sources are
 * evaluated for several ways off the line to find that out.
 *
 * A torsion of 180 degrees is also one of -180. A source that uses the number
 * itself, and not a cosine or a sine of it, can have another energy for each.
 *
 * A surface that picks an atom by its distance has one branch for each choice.
 * Where two choices tie, the branches meet in a jump, in a kink, or smoothly.
 */
#include <rgsafemath.h>

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>

/* Rounding leaves the cosine of atoms in line up to three epsilons from 1 or
 * -1. Four of them are an angle of 4e-8 rad. */
static const double KINK_WIDTH = 4.0 * DBL_EPSILON;
/* The cosine of a bond in a plane, and the sine of an angle in line, also take
 * up the rounding of the coordinates. This is an angle of 1.4e-14 rad. */
static const double FOLD_WIDTH = 64.0 * DBL_EPSILON;
/* A slope that is lost in the rounding of the energy makes no kink. This holds
 * for atoms too far apart to have a bend term. */
static const double KINK_SLOPE = 1e-16;
/* A jump of the energy by less than this, in hartree, is lost in its rounding. */
static const double JUMP_SIZE = 1e-14;
/* Equal distances differ by up to 12 epsilons with a molecule 10 bohr from the
 * origin. This leaves room for 50 bohr. */
static const double TIE_WIDTH = 64.0 * DBL_EPSILON;

/* Two branches with energies or derivatives closer than this are one. Rounding
 * stays far below it. */
static const double SAME_BRANCH = 1e-10;
/* Two evaluations of one shape agree within this, in hartree. Some sources
 * subtract energies near -670 hartree, whose rounding is 1e-13. */
static const double SAME_ENERGY = 1e-11;
/* The same for their derivatives, relative to 1 plus the size of these. */
static const double SAME_SLOPE = 1e-9;

enum { NO_KINK = 0, FLAT = 1, KINK = 2, JUMP = 3 };

/* The host sets this before it initializes the plugin, so the state snapshot
 * always holds it. */
static const int *energy_only;

void potlibc_kink_energy_only(const int *flag)
{
    energy_only = flag;
}

/* Whether the caller wants no derivatives. */
int potlibc_only_energy(void)
{
    return energy_only != NULL && *energy_only;
}

static int kind_of_slope(double slope)
{
    if (fabs(slope) <= KINK_SLOPE || potlibc_only_energy()) {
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
                         ((cosine > 0.0 ? 0.0 : rgsafemath_acos_certified(-1.0)) - rest));
}

/* The same for the angle whose cosine is -fabs(`cosine`), at 90 degrees. FLAT
 * asks for the derivatives of one side there, which are those of both. */
int potlibc_fold_kind(double cosine, double rest, double factor)
{
    if (!(fabs(cosine) <= FOLD_WIDTH)) {
        return NO_KINK;
    }
    double slope = factor * (rgsafemath_acos_certified(0.0) - rest);
    return fabs(slope) <= SAME_BRANCH ? FLAT : kind_of_slope(slope);
}

static double length(const double v[3])
{
    return rgsafemath_blue_norm2(v, 3);
}

static double dot(const double a[3], const double b[3])
{
    return rgsafemath_dot2(a, b, 3);
}

static void cross(const double a[3], const double b[3], double product[3])
{
    product[0] = a[1] * b[2] - a[2] * b[1];
    product[1] = a[2] * b[0] - a[0] * b[2];
    product[2] = a[0] * b[1] - a[1] * b[0];
}

static bool in_line(const double a[3], const double b[3])
{
    double normal[3];
    cross(a, b, normal);
    return length(normal) <= FOLD_WIDTH * length(a) * length(b);
}

/*
 * For the plane of three atoms, one at the origin and two at `a` and `b`, in an
 * energy term that takes the cosines between the plane's normal and the bonds
 * of a central atom. `bond` is one of these bonds. The term has the size
 * `strength`, whose derivative is `slope`. The units of the surfaces make both
 * at least as large as in hartree.
 *
 * NO_KINK: the three atoms have a plane. JUMP: they are in line and the energy
 * has no limit. In the other cases the cosines are zero. With the central atom
 * on the same line every normal is perpendicular to its bonds, so the energy
 * has a limit, but no derivative.
 */
int potlibc_plane_kind(const double a[3], const double b[3],
                       const double bond[3], double strength, double slope)
{
    if (!in_line(a, b)) {
        return NO_KINK;
    }
    if (fabs(strength) <= JUMP_SIZE) {
        return fabs(slope) <= JUMP_SIZE ? FLAT : kind_of_slope(slope);
    }
    if (!in_line(length(a) > length(b) ? a : b, bond)) {
        return JUMP;
    }
    return kind_of_slope(strength);
}

/* For the torsion about the bond `axis` between the bonds `first` and `last`.
 * FLAT: it has no value, and the term has no strength. */
int potlibc_torsion_kind(const double first[3], const double axis[3],
                         const double last[3], double strength)
{
    if (!in_line(first, axis) && !in_line(last, axis)) {
        return NO_KINK;
    }
    return fabs(strength) <= JUMP_SIZE ? FLAT : JUMP;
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

/*
 * Two branches of the energy meet at a geometry. `step` is the difference of
 * their energies, and `turn_a` and `turn_b` are those of their derivatives.
 */
int potlibc_meeting_kind(double step, double turn_a, double turn_b)
{
    if (fabs(step) > SAME_BRANCH) {
        return JUMP;
    }
    if (fabs(turn_a) <= SAME_BRANCH && fabs(turn_b) <= SAME_BRANCH) {
        return NO_KINK;
    }
    return potlibc_only_energy() ? FLAT : KINK;
}

/* Two branches of a surface meet here. Their energies differ by `step` in the
 * unit `hartree`, and their derivatives by up to `gap`. The branches count as one
 * where that is within `width`. */
int potlibc_branch_kind(double step, double hartree, double gap, double width)
{
    if (fabs(step) > SAME_ENERGY * hartree) {
        return JUMP;
    }
    if (fabs(gap) <= width) {
        return NO_KINK;
    }
    return potlibc_only_energy() ? FLAT : KINK;
}

/* Whether the directions of `a` and `b` differ only by rounding. The directions
 * may be opposite. */
int potlibc_in_line(const double a[3], const double b[3])
{
    return in_line(a, b);
}

/* Whether four atoms with the bonds `first`, `axis` and `last` lie in one plane,
 * with the outer two on opposite sides of the axis. Their torsion is 180 and -180
 * degrees. */
int potlibc_half_turn(const double first[3], const double axis[3],
                      const double last[3])
{
    double one[3], other[3];
    if (in_line(first, axis) || in_line(last, axis)) {
        return false;
    }
    cross(first, axis, one);
    cross(axis, last, other);
    return dot(one, other) < 0.0 &&
           fabs(dot(one, last)) <=
               FOLD_WIDTH * length(first) * length(axis) * length(last);
}

/*
 * For a shape whose source needs a plane or torsion that is not there, or has
 * two values. It was evaluated for two ways off the line or out of the plane.
 * `step` is the difference of the energies in hartree, `change` the largest
 * difference of a derivative of size `size`.
 */
int potlibc_limit_kind(double step, double change, double size)
{
    if (fabs(step) > SAME_ENERGY) {
        return JUMP;
    }
    if (potlibc_only_energy()) {
        return FLAT;
    }
    return fabs(change) > SAME_SLOPE * (1.0 + fabs(size)) ? KINK : FLAT;
}
