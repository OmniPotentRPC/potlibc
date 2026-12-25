/* SPDX-FileCopyrightText: 2026 Rohit Goswami
 * SPDX-License-Identifier: BSD-3-Clause
 *
 * Hessian-vector products of larger surfaces with three atoms on a line or four
 * atoms in a plane.
 *
 * At such a shape a source can skip a term whose value and slope vanish, clip a
 * cosine, or divide by a sine that is zero up to rounding. The forces can still be
 * right, but the product then lacks curvature, or holds rounding errors divided
 * by that sine. The angles and torsions of a larger molecule mix, so there is no
 * short list of motions that lose curvature, as there is for three atoms. The
 * whole product is compared with the slope of the forces along the direction
 * instead.
 */
#include "aligned.h"

#include <float.h>
#include <math.h>
#include <string.h>

/* Largest offsets of an atom from the line or the plane of the others, as a
 * share of the longest distance. The cosine of an angle at 180 degrees loses
 * digits over a wider range than the terms that a flat shape affects. */
static const double NEAR_LINE = 1e-4;
static const double NEAR_PLANE = 1e-7;
/* Below this offset the atoms count as exactly aligned. */
static const double ALIGNED = 1e-9;
/* Steps of the atom that moves the most, as a share of the length. */
static const double FIRST_STEP = 8e-3;
static const double USUAL_STEP = 1e-4;
static const double AGREEMENT = 1e-6;
static const double CONVERGED = 1e-9;
static const double CURVATURE_FLOOR = 1e-10;
/* A slope with a larger error than this share of the product has no limit. */
static const double NO_LIMIT = 1e-3;
/* The same for slopes along two motions that have to add up. Each slope is
 * already right along its own motion, so this only finds a kink. */
static const double NOT_LINEAR = 5e-3;
/* Forces at the shape that differ more from those around it are arbitrary. */
static const double SAME_FORCE = 1e-2;
static const double FORCE_FLOOR = 1e-4;
enum { FORCE_LEVELS = 3, MAX_LEVELS = 14, STAGES = 4 };

typedef struct probe {
    potlibc_directional_fn directional;
    potlibc_forces_fn forces;
    const double *x;
    size_t size;
    double *shapes;
    double *results;
} probe;

typedef struct slope {
    double error;
    bool finite;
} slope;

static double dot(const double *left, const double *right, size_t size)
{
    double sum = 0.0;
    for (size_t i = 0; i < size; ++i) {
        sum += left[i] * right[i];
    }
    return sum;
}

static void subtract(double *result, const double *x, size_t i, size_t j)
{
    for (size_t k = 0; k < 3; ++k) {
        result[k] = x[3 * i + k] - x[3 * j + k];
    }
}

static double cross(double *result, const double *left, const double *right)
{
    double square = 0.0;
    for (size_t k = 0; k < 3; ++k) {
        const size_t n = (k + 1) % 3;
        const size_t o = (k + 2) % 3;
        result[k] = left[n] * right[o] - left[o] * right[n];
        square += result[k] * result[k];
    }
    return sqrt(square);
}

static void add_shape(potlibc_alignment *shape, double offset, double length)
{
    shape->found = true;
    shape->exact = shape->exact || offset <= ALIGNED * length;
    shape->length = fmin(shape->length, length);
}

potlibc_alignment potlibc_find_alignment(const double *x, size_t atoms)
{
    potlibc_alignment shape = {INFINITY, false, false};
    for (size_t i = 0; i < atoms; ++i) {
        for (size_t j = i + 1; j < atoms; ++j) {
            double first[3];
            double size;
            subtract(first, x, j, i);
            size = dot(first, first, 3);
            for (size_t k = j + 1; k < atoms; ++k) {
                double second[3];
                double third[3];
                double normal[3];
                double area;
                double length;
                subtract(second, x, k, i);
                subtract(third, x, k, j);
                area = cross(normal, first, second);
                length = sqrt(fmax(size, fmax(dot(second, second, 3),
                                              dot(third, third, 3))));
                if (area <= NEAR_LINE * length * length) {
                    add_shape(&shape, area / length, length);
                    continue;
                }
                for (size_t l = k + 1; l < atoms; ++l) {
                    double fourth[3];
                    double offset;
                    subtract(fourth, x, l, i);
                    offset = fabs(dot(fourth, normal, 3)) / area;
                    if (offset <= NEAR_PLANE * length) {
                        add_shape(&shape, offset, length);
                    }
                }
            }
        }
    }
    return shape;
}

static double largest(const double *values, size_t size)
{
    double result = 0.0;
    for (size_t i = 0; i < size; ++i) {
        const double value = fabs(values[i]);
        if (!(value <= DBL_MAX)) {
            return INFINITY;
        }
        result = fmax(result, value);
    }
    return result;
}

/* A direction with a part along every coordinate and no symmetry. A product
 * that is wrong in any element is wrong along it as well. */
static void fill_generic(double *values, size_t size)
{
    double place = 0.0;
    for (size_t i = 0; i < size; ++i) {
        place += 0.6180339887498949;
        place -= floor(place);
        values[i] = (i % 2 == 0 ? 1.0 : -1.0) * (0.5 + 0.5 * place);
    }
}

/*
 * Whether the gradient around x continues the one at x and has the slope
 * `expected`, both along `generic`. This needs seven evaluations of one
 * derivative, where a product needs one for each coordinate.
 */
static bool generic_slope_agrees(const probe *at, const double *ray,
                                 double step, const double *generic,
                                 double expected, double scale)
{
    double component[2];
    double center;
    double slopes[3];
    double bends[3];
    double h = step;
    const double enough = AGREEMENT * scale + CURVATURE_FLOOR;
    at->directional(1, at->x, generic, &center);
    for (int level = 0; level < 3; ++level, h *= 0.5) {
        for (int side = 0; side < 2; ++side) {
            for (size_t i = 0; i < at->size; ++i) {
                at->shapes[i] = at->x[i] + (side ? -h : h) * ray[i];
            }
            at->directional(1, at->shapes, generic, component + side);
        }
        slopes[level] = (component[0] - component[1]) / (2.0 * h);
        bends[level] =
            (component[0] + component[1] - 2.0 * center) / (2.0 * h);
    }
    slopes[0] = (4.0 * slopes[1] - slopes[0]) / 3.0;
    slopes[1] = (4.0 * slopes[2] - slopes[1]) / 3.0;
    return fabs(slopes[1] - expected) <= enough &&
           fabs(slopes[1] - slopes[0]) <= enough &&
           fabs(2.0 * bends[2] - bends[1]) <= enough;
}

/*
 * Whether the forces at x continue those around it. Where an angle has no value,
 * a source can divide by a rounding error. The force at x is then arbitrary, and
 * so is the product. Both can still agree along a motion that keeps the atoms
 * aligned, so this looks along `generic`, which does not. A steep force also
 * changes over the step, but unlike an arbitrary one it settles as the step falls.
 */
static bool forces_continue(const probe *at, const double *generic, double step)
{
    const size_t size = at->size;
    double *mean = at->results + 2 * size;
    double energy;
    double center;
    double offset = 0.0;
    at->directional(1, at->x, generic, &center);
    for (int level = 0; level < FORCE_LEVELS; ++level) {
        double around = 0.0;
        step *= level == 0 ? 1.0 : 0.1;
        for (size_t side = 0; side < 2; ++side) {
            double component;
            for (size_t i = 0; i < size; ++i) {
                at->shapes[i] = at->x[i] + (side ? -step : step) * generic[i];
            }
            at->directional(1, at->shapes, generic, &component);
            around += 0.5 * component;
        }
        if (fabs(center - around) <= SAME_FORCE * fabs(around) + FORCE_FLOOR) {
            return true;
        }
    }
    for (size_t side = 0; side < 2; ++side) {
        for (size_t i = 0; i < size; ++i) {
            at->shapes[i] = at->x[i] + (side ? -step : step) * generic[i];
        }
        at->forces(1, at->shapes, &energy, at->results + side * size);
    }
    for (size_t i = 0; i < size; ++i) {
        mean[i] = 0.5 * (at->results[i] + at->results[size + i]);
    }
    at->forces(1, at->x, &energy, at->results);
    for (size_t i = 0; i < size; ++i) {
        offset = fmax(offset, fabs(at->results[i] - mean[i]));
    }
    /* Forces that are not finite belong to another status. */
    return !isfinite(offset) ||
           offset <= SAME_FORCE * largest(mean, size) + FORCE_FLOOR;
}

/*
 * Slope of the gradient at x when x moves on `ray`. The step halves until the
 * values settle. The Richardson stages remove the errors that are linear,
 * quadratic and quartic in the step; the linear one comes from terms such as
 * |r1 - r2|**3, which have a second derivative but no third.
 *
 * A kink adds a part that grows with every halving. It can also hide in the mean
 * of both sides, so the slope of that mean has to vanish. The forces at x itself
 * are not used, because they can hold the same rounding errors as the product.
 */
static slope gradient_slope(const probe *at, const double *ray, double step,
                            double *best, double *rows)
{
    const size_t size = at->size;
    slope result = {INFINITY, true};
    double *previous = rows;
    double *current = rows + STAGES * size;
    double *mean = at->results + 2 * size;
    double *drift = at->results + 3 * size;
    for (int level = 0; level < MAX_LEVELS; ++level, step *= 0.5) {
        double error = 0.0;
        double energy;
        double *swap;
        for (size_t side = 0; side < 2; ++side) {
            for (size_t i = 0; i < size; ++i) {
                at->shapes[i] = at->x[i] + (side ? -step : step) * ray[i];
            }
            at->forces(1, at->shapes, &energy, at->results + side * size);
        }
        if (!isfinite(largest(at->results, 2 * size))) {
            result.finite = isfinite(result.error);
            break;
        }
        for (size_t i = 0; i < size; ++i) {
            const double ahead = at->results[i];
            const double behind = at->results[size + i];
            const double mean_here = 0.5 * (ahead + behind);
            const double drift_here = (mean[i] - mean_here) / step;
            double *now = current + STAGES * i;
            const double *old = previous + STAGES * i;
            now[0] = (behind - ahead) / (2.0 * step);
            now[1] = level < 1 ? 0.0 : 2.0 * now[0] - old[0];
            now[2] = level < 2 ? 0.0 : (4.0 * now[1] - old[1]) / 3.0;
            now[3] = level < 3 ? 0.0 : (16.0 * now[2] - old[2]) / 15.0;
            if (level >= 3) {
                error = fmax(error, fabs(now[3] - now[2]));
                error = fmax(error, fabs(2.0 * drift_here - drift[i]));
            }
            mean[i] = mean_here;
            drift[i] = level < 1 ? 0.0 : drift_here;
        }
        swap = previous;
        previous = current;
        current = swap;
        if (level < 3) {
            continue;
        }
        if (error < result.error) {
            result.error = error;
            for (size_t i = 0; i < size; ++i) {
                best[i] = previous[STAGES * i + 3];
            }
        }
        if (error <= CONVERGED * largest(best, size) + CURVATURE_FLOOR) {
            break;
        }
    }
    return result;
}

static bool has_limit(slope found, const double *value, size_t size)
{
    return found.error <= NO_LIMIT * largest(value, size) + CURVATURE_FLOOR;
}

size_t potlibc_aligned_work_size(size_t atoms)
{
    return 3 * atoms * (10 + 2 * STAGES);
}

potlibc_collinear_result potlibc_check_aligned(
    potlibc_directional_fn directional, potlibc_forces_fn forces, size_t atoms,
    potlibc_alignment shape, const double *x, const double *direction,
    double *product, double *work)
{
    const size_t size = 3 * atoms;
    const probe at = {directional, forces, x, size, work, work + size};
    double *rows = work + 5 * size;
    double *generic = rows + 2 * STAGES * size;
    double *along = generic + size;
    double *along_other = along + size;
    double *along_sum = along_other + size;
    double *other = along_sum + size;
    const double reach = largest(direction, size);
    const double given = largest(product, size);
    const potlibc_collinear_result refused =
        shape.exact ? POTLIBC_COLLINEAR_NO_CURVATURE : POTLIBC_COLLINEAR_KEPT;
    double step;
    double error;
    double distance = INFINITY;
    double energy;
    slope found;
    slope found_other;
    slope found_sum;

    if (reach == 0.0) {
        if (!isfinite(given)) {
            memset(product, 0, size * sizeof(double));
        }
        return POTLIBC_COLLINEAR_KEPT;
    }
    fill_generic(generic, size);
    if (shape.exact &&
        !forces_continue(&at, generic, USUAL_STEP * shape.length)) {
        return POTLIBC_COLLINEAR_NO_CURVATURE;
    }
    if (isfinite(given) &&
        generic_slope_agrees(&at, direction, USUAL_STEP * shape.length / reach,
                             generic, dot(generic, product, size), given)) {
        return POTLIBC_COLLINEAR_KEPT;
    }

    /* No second derivative exists where the surface has no force. */
    forces(1, x, &energy, at.results);
    if (!isfinite(largest(at.results, size))) {
        return POTLIBC_COLLINEAR_NOT_FINITE;
    }
    step = FIRST_STEP * shape.length;
    found = gradient_slope(&at, direction, step / reach, along, rows);
    if (!found.finite) {
        return shape.exact || !isfinite(given) ? POTLIBC_COLLINEAR_NOT_FINITE
                                              : POTLIBC_COLLINEAR_KEPT;
    }
    if (!has_limit(found, along, size)) {
        return isfinite(given) ? refused : POTLIBC_COLLINEAR_NO_CURVATURE;
    }
    if (isfinite(given)) {
        error = 0.0;
        for (size_t i = 0; i < size; ++i) {
            error = fmax(error, fabs(product[i] - along[i]));
        }
        if (error <= AGREEMENT * given + CURVATURE_FLOOR + 8.0 * found.error) {
            return POTLIBC_COLLINEAR_KEPT;
        }
        distance = error;
    }

    /* The slopes belong to one second derivative only when they add up. */
    for (size_t i = 0; i < size; ++i) {
        other[i] = reach * generic[i];
    }
    found_other = gradient_slope(&at, other, step / reach, along_other, rows);
    for (size_t i = 0; i < size; ++i) {
        other[i] = direction[i] + reach * generic[i];
    }
    found_sum = gradient_slope(&at, other, step / largest(other, size),
                               along_sum, rows);
    if (!found_other.finite || !found_sum.finite ||
        !has_limit(found_other, along_other, size) ||
        !has_limit(found_sum, along_sum, size)) {
        return isfinite(given) ? refused : POTLIBC_COLLINEAR_NO_CURVATURE;
    }
    error = 0.0;
    for (size_t i = 0; i < size; ++i) {
        error = fmax(error, fabs(along_sum[i] - along[i] - along_other[i]));
    }
    if (error > NOT_LINEAR * largest(along_sum, size) + CURVATURE_FLOOR +
                    8.0 * (found.error + found_other.error + found_sum.error)) {
        return isfinite(given) ? refused : POTLIBC_COLLINEAR_NO_CURVATURE;
    }
    /* Slopes that nearly add up belong to a kink too small to matter. The given
     * product is then as good as they are, and it is linear in the direction. */
    if (distance <= 8.0 * error) {
        return POTLIBC_COLLINEAR_KEPT;
    }
    memcpy(product, along, size * sizeof(double));
    return POTLIBC_COLLINEAR_REPAIRED;
}
