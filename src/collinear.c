/* SPDX-FileCopyrightText: 2026 Rohit Goswami
 * SPDX-License-Identifier: BSD-3-Clause
 *
 * Curvature of a three-atom surface on a line.
 *
 * A surface of three distances has its edge at the line r1 + r2 = r3. Many
 * deposited sources treat the edge as a special case: they skip a term whose
 * value and slope vanish there, clip a cosine, or take the square root of a
 * zero. Forward-mode arithmetic follows the special case, so the energy and
 * the forces are right and the curvature of the skipped term is lost.
 *
 * The lost part is known. At the edge the only combination of distances with
 * a zero slope is r1 + r2 - r3, and its second derivative acts on the bend
 * alone. A middle atom that sits halfway also meets the point where its
 * distance to the center of the other two is zero, which adds its motion along
 * the line. The curvature along these motions is the limit of the slope of the
 * analytic gradient, taken from shapes outside the special case.
 */
#include "collinear.h"

#include <math.h>
#include <stdbool.h>
#include <string.h>

/* Largest offset of the middle atom, as a share of the length of the line. The
 * special cases of the deposited sources end below it. */
static const double NEAR_LINE = 1e-4;
/* Below this offset the shape counts as exactly collinear. */
static const double ON_LINE = 1e-9;
/* A smaller difference between the two bond lengths counts as halfway. */
static const double HALFWAY = 1e-6;
static const double FIRST_STEP = 8e-3;
/* A step of the size that force differences usually have. */
static const double USUAL_STEP = 2e-4;
static const double AGREEMENT = 1e-6;
/* The same for the diagonal of two motions, relative to each curvature. */
static const double DIAGONAL = 1e-5;
static const double CONVERGED = 1e-9;
static const double CURVATURE_FLOOR = 1e-10;
enum { MAX_LEVELS = 10 };

typedef struct probe {
    potlibc_directional_fn directional;
    const double *x;
    double first_step;
} probe;

typedef struct limit {
    double value;
    double error;
    bool finite;
    bool exists;
} limit;

static double dot(const double *left, const double *right, int n)
{
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
        sum += left[i] * right[i];
    }
    return sum;
}

static double tolerance(double left, double right)
{
    return AGREEMENT * (fabs(left) + fabs(right)) + CURVATURE_FLOOR;
}

/*
 * Slope at x of the gradient component `along` when x moves on `ray`.
 *
 * Three Richardson stages remove the errors that are linear, quadratic and
 * quartic in the step. The linear one comes from terms such as |r1 - r2|**3,
 * which have a second derivative but no third. The step halves until the value
 * settles.
 * It stops before a step that enters a special case, where the value jumps.
 * `odd` marks a component that is zero at x and changes sign with the step.
 * `expected` ends the search early when it agrees.
 */
static limit gradient_slope(const probe *at, const double ray[9],
                            const double along[9], bool odd, double expected)
{
    double previous[4] = {0.0, 0.0, 0.0, 0.0};
    limit best = {NAN, INFINITY, true, false};
    double step = at->first_step;
    for (int level = 0; level < MAX_LEVELS; ++level, step *= 0.5) {
        double shapes[18];
        double directions[18];
        double component[2] = {0.0, 0.0};
        double row[4];
        double error;
        for (int i = 0; i < 9; ++i) {
            shapes[i] = at->x[i] + step * ray[i];
            shapes[9 + i] = at->x[i] - step * ray[i];
            directions[i] = along[i];
            directions[9 + i] = along[i];
        }
        at->directional(odd ? 1 : 2, shapes, directions, component);
        row[0] = odd ? component[0] / step
                     : (component[0] - component[1]) / (2.0 * step);
        if (!isfinite(row[0])) {
            best.finite = isfinite(best.error);
            break;
        }
        row[1] = 2.0 * row[0] - previous[0];
        row[2] = (4.0 * row[1] - previous[1]) / 3.0;
        row[3] = (16.0 * row[2] - previous[2]) / 15.0;
        memcpy(previous, row, sizeof(previous));
        if (level < 3) {
            continue;
        }
        error = fabs(row[3] - row[2]);
        if (error > 4.0 * best.error) {
            break;
        }
        if (error < best.error) {
            best.value = row[3];
            best.error = error;
        }
        if (error <= CONVERGED * fabs(row[3]) + CURVATURE_FLOOR ||
            (error <= tolerance(row[3], expected) &&
             fabs(row[3] - expected) <= tolerance(row[3], expected))) {
            break;
        }
    }
    best.exists = best.error <= 1e2 * tolerance(best.value, 0.0);
    return best;
}

static bool agrees(limit slope, double curvature)
{
    return fabs(slope.value - curvature) <=
           tolerance(slope.value, curvature) + 8.0 * slope.error;
}

static double curvature_along(potlibc_hvp_fn hvp, const double x[9],
                              const double unit[9])
{
    double product[9];
    hvp(1, x, unit, product);
    return dot(unit, product, 9);
}

/* Whether differences of the forces at a usual step already give `curvature`.
 * Most geometries end here, after six gradients. */
static bool usual_steps_agree(const probe *at, const double unit[9],
                              double curvature)
{
    double shapes[54];
    double directions[54];
    double component[6];
    double slope[3];
    double step = at->first_step * (USUAL_STEP / FIRST_STEP);
    double once[2];
    double twice;
    for (int level = 0; level < 3; ++level, step *= 0.5) {
        for (int i = 0; i < 9; ++i) {
            shapes[18 * level + i] = at->x[i] + step * unit[i];
            shapes[18 * level + 9 + i] = at->x[i] - step * unit[i];
            directions[18 * level + i] = unit[i];
            directions[18 * level + 9 + i] = unit[i];
        }
    }
    at->directional(6, shapes, directions, component);
    step = at->first_step * (USUAL_STEP / FIRST_STEP);
    for (int level = 0; level < 3; ++level, step *= 0.5) {
        slope[level] =
            (component[2 * level] - component[2 * level + 1]) / (2.0 * step);
    }
    once[0] = 2.0 * slope[1] - slope[0];
    once[1] = 2.0 * slope[2] - slope[1];
    twice = (4.0 * once[1] - once[0]) / 3.0;
    return fabs(twice - curvature) <= tolerance(twice, curvature);
}

/*
 * Whether the slopes on two motions belong to one second derivative. The
 * gradient at x then continues the gradient around it, and the slopes on the
 * diagonal of the two motions follow from the slopes on each. The two
 * motions mix a little when the middle atom is off the line by the share
 * `offset` of its length.
 */
static bool one_curvature(const probe *at, const double bend[9],
                          double bend_value, const double slide[9],
                          double slide_value, double offset)
{
    const double size = fabs(bend_value) + fabs(slide_value);
    const double step = at->first_step / 512.0;
    double shapes[27];
    double directions[27];
    double component[3];
    double diagonal[9];
    limit slope;
    for (int i = 0; i < 9; ++i) {
        shapes[i] = at->x[i];
        shapes[9 + i] = at->x[i] + step * slide[i];
        shapes[18 + i] = at->x[i] - step * slide[i];
        directions[i] = directions[9 + i] = directions[18 + i] = slide[i];
        diagonal[i] = bend[i] + slide[i];
    }
    at->directional(3, shapes, directions, component);
    if (!(fabs(component[0] - 0.5 * (component[1] + component[2])) <=
          0.1 * step * size)) {
        return false;
    }
    slope = gradient_slope(at, diagonal, bend, false, bend_value);
    slope.error += DIAGONAL * fabs(bend_value) + offset * size;
    if (!slope.exists || !agrees(slope, bend_value)) {
        return false;
    }
    slope = gradient_slope(at, diagonal, slide, false, slide_value);
    slope.error += DIAGONAL * fabs(slide_value) + offset * size;
    return slope.exists && agrees(slope, slide_value);
}

/* Three atoms on a line, or close to one. */
typedef struct line {
    int first;
    int last;
    int middle;
    double axis[3];
    double length;
    double left;
    double right;
    double offset;
} line;

static bool find_line(const double x[9], line *found)
{
    double arm[3];
    found->length = 0.0;
    for (int i = 0; i < 2; ++i) {
        for (int j = i + 1; j < 3; ++j) {
            double separation[3];
            double r;
            for (int k = 0; k < 3; ++k) {
                separation[k] = x[3 * j + k] - x[3 * i + k];
            }
            r = sqrt(dot(separation, separation, 3));
            if (r > found->length) {
                found->length = r;
                found->first = i;
                found->last = j;
                memcpy(found->axis, separation, sizeof(separation));
            }
        }
    }
    if (found->length == 0.0) {
        return false;
    }
    found->middle = 3 - found->first - found->last;
    for (int k = 0; k < 3; ++k) {
        found->axis[k] /= found->length;
        arm[k] = x[3 * found->middle + k] - x[3 * found->first + k];
    }
    found->left = dot(arm, found->axis, 3);
    found->right = found->length - found->left;
    for (int k = 0; k < 3; ++k) {
        arm[k] -= found->left * found->axis[k];
    }
    found->offset = sqrt(dot(arm, arm, 3));
    return found->left > 0.0 && found->right > 0.0 &&
           found->offset <= NEAR_LINE * found->length;
}

/*
 * Unit vectors of the two motions that a special case on the line can affect.
 * `bend` is the part of the direction that moves the atoms across the line
 * without shifting or turning the molecule, and the return value is its
 * amount. `slide` moves the middle atom along the line. The returned scale is
 * the length of a bend that moves the middle atom off the line by one unit.
 */
static double find_motions(const line *at, const double direction[9],
                           double bend[9], double slide[9], double *scale)
{
    double normal[2][3];
    double weight[3];
    double share[2] = {0.0, 0.0};
    double amount;
    double norm;
    int least = 0;
    for (int k = 1; k < 3; ++k) {
        if (fabs(at->axis[k]) < fabs(at->axis[least])) {
            least = k;
        }
    }
    norm = sqrt(1.0 - at->axis[least] * at->axis[least]);
    for (int k = 0; k < 3; ++k) {
        normal[0][k] =
            ((k == least) - at->axis[least] * at->axis[k]) / norm;
    }
    for (int k = 0; k < 3; ++k) {
        int n = (k + 1) % 3;
        int o = (k + 2) % 3;
        normal[1][k] = at->axis[n] * normal[0][o] - at->axis[o] * normal[0][n];
    }

    weight[at->first] = at->right;
    weight[at->last] = at->left;
    weight[at->middle] = -at->length;
    norm = sqrt(dot(weight, weight, 3));
    *scale = norm / at->length;
    for (int atom = 0; atom < 3; ++atom) {
        weight[atom] /= norm;
        for (int n = 0; n < 2; ++n) {
            share[n] += weight[atom] * dot(direction + 3 * atom, normal[n], 3);
        }
    }
    amount = hypot(share[0], share[1]);
    if (amount <= 1e-12 * sqrt(dot(direction, direction, 9))) {
        amount = 0.0;
        share[0] = 1.0;
        share[1] = 0.0;
    } else {
        share[0] /= amount;
        share[1] /= amount;
    }
    for (int atom = 0; atom < 3; ++atom) {
        for (int k = 0; k < 3; ++k) {
            bend[3 * atom + k] = weight[atom] * (share[0] * normal[0][k] +
                                                 share[1] * normal[1][k]);
            slide[3 * atom + k] =
                (atom == at->middle ? 2.0 : -1.0) * at->axis[k] / sqrt(6.0);
        }
    }
    return amount;
}

static void replace_curvature(double product[9], const double unit[9],
                              double amount, double change)
{
    for (int i = 0; i < 9; ++i) {
        product[i] += amount * change * unit[i];
    }
}

/* The middle atom is exactly halfway, where its distance to the center of the
 * other two is zero. The slide can then lose curvature as well. */
static potlibc_collinear_result repair_halfway(
    const probe *at, potlibc_hvp_fn hvp, double offset,
    const double direction[9], const double bend[9], double bend_amount,
    const double slide[9], double product[9])
{
    const bool on_line = offset <= ON_LINE;
    const double bend_curvature = curvature_along(hvp, at->x, bend);
    const double slide_curvature = curvature_along(hvp, at->x, slide);
    limit bend_slope = {bend_curvature, 0.0, true, true};
    limit slide_slope = {slide_curvature, 0.0, true, true};
    /* Usual steps can stay inside a special case that the first steps leave. */
    const probe near = {at->directional, at->x,
                        at->first_step * (USUAL_STEP / FIRST_STEP)};
    if (!usual_steps_agree(at, bend, bend_curvature)) {
        bend_slope = gradient_slope(at, bend, bend, on_line, bend_curvature);
    }
    if (!usual_steps_agree(at, slide, slide_curvature)) {
        slide_slope = gradient_slope(at, slide, slide, false, slide_curvature);
    }
    if (!bend_slope.exists || !slide_slope.exists ||
        (!one_curvature(at, bend, bend_slope.value, slide, slide_slope.value,
                        offset) &&
         !one_curvature(&near, bend, bend_slope.value, slide,
                        slide_slope.value, offset))) {
        if (!on_line) {
            return POTLIBC_COLLINEAR_KEPT;
        }
        return bend_slope.finite && slide_slope.finite
                   ? POTLIBC_COLLINEAR_NO_CURVATURE
                   : POTLIBC_COLLINEAR_NOT_FINITE;
    }
    if (agrees(bend_slope, bend_curvature) &&
        agrees(slide_slope, slide_curvature)) {
        return POTLIBC_COLLINEAR_KEPT;
    }
    replace_curvature(product, bend, bend_amount,
                      bend_slope.value - bend_curvature);
    replace_curvature(product, slide, dot(direction, slide, 9),
                      slide_slope.value - slide_curvature);
    return POTLIBC_COLLINEAR_REPAIRED;
}

potlibc_collinear_result potlibc_repair_collinear(
    potlibc_directional_fn directional, potlibc_hvp_fn hvp, const double x[9],
    const double direction[9], double product[9])
{
    line shape;
    double bend[9];
    double slide[9];
    double scale;
    double amount;
    double curvature;
    double imbalance;
    bool on_line;
    limit slope;
    probe at = {directional, x, 0.0};

    if (!find_line(x, &shape)) {
        return POTLIBC_COLLINEAR_KEPT;
    }
    amount = find_motions(&shape, direction, bend, slide, &scale);
    at.first_step = FIRST_STEP * shape.length * scale;
    on_line = shape.offset <= ON_LINE * shape.length;
    imbalance = fabs(shape.left - shape.right);
    if (imbalance <= HALFWAY * shape.length) {
        return repair_halfway(&at, hvp, shape.offset / shape.length, direction,
                              bend, amount, slide, product);
    }
    if (amount == 0.0) {
        return POTLIBC_COLLINEAR_KEPT;
    }

    curvature = curvature_along(hvp, x, bend);
    if (usual_steps_agree(&at, bend, curvature)) {
        return POTLIBC_COLLINEAR_KEPT;
    }
    slope = gradient_slope(&at, bend, bend, on_line, curvature);
    if (slope.exists && agrees(slope, curvature)) {
        return POTLIBC_COLLINEAR_KEPT;
    }
    if (imbalance < 8.0 * at.first_step &&
        !(slope.exists &&
          one_curvature(&at, bend, slope.value, slide,
                        curvature_along(hvp, x, slide),
                        shape.offset / shape.length))) {
        /* These steps reach around a kink at the halfway point, so take
         * smaller ones that stay on this side of it. Off the line they must
         * still be larger than the offset. */
        if (!on_line && imbalance < 512.0 * shape.offset) {
            return POTLIBC_COLLINEAR_KEPT;
        }
        at.first_step = 0.125 * imbalance;
        slope = gradient_slope(&at, bend, bend, on_line, curvature);
        if (slope.exists && agrees(slope, curvature)) {
            return POTLIBC_COLLINEAR_KEPT;
        }
    }
    if (!slope.exists) {
        /* Close to halfway some surfaces have detail that is finer than any
         * usable step, so a slope that does not settle is no proof of a kink.
         * The product stays the derivative that the source gives. */
        return on_line && !slope.finite ? POTLIBC_COLLINEAR_NOT_FINITE
                                        : POTLIBC_COLLINEAR_KEPT;
    }
    replace_curvature(product, bend, amount, slope.value - curvature);
    return POTLIBC_COLLINEAR_REPAIRED;
}
