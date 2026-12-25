#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check the Hessian-vector products of three atoms that lie on a line.

Deposited sources treat the line as a special case, and the mixed derivative
then loses curvature of the bend. When the middle atom is exactly halfway, its
motion along the line is affected as well. This test puts each atom of every
three-atom surface in the middle and compares the products along these motions
with differences of the forces. Where the surface has a kink, the product must
be refused with ``POTLIBC_ERROR_NO_CURVATURE``.
"""

from __future__ import annotations

import ctypes
import math
import os
import re
import sys

from test_atom_order import ROOT, PotlibcMetadata, _load_api


Vector = list[float]

AXES = ((1.0, 0.0, 0.0), (2.0 / 7.0, -3.0 / 7.0, 6.0 / 7.0))
# Bond lengths in bohr. The last four have the middle atom halfway or close.
SHAPES = (
    (1.8, 2.1), (2.6, 1.7), (3.4, 3.0), (2.9769, 1.6062),
    (2.0, 2.0), (1.757, 1.757), (2.0, 2.00001), (2.0, 2.001),
)
# The middle atom is this far off the line, in bohr.
OFFSETS = (0.0, 1.0e-7, 1.0e-5)
STEPS = (1.0e-3, 5.0e-4, 4.0e-3, 2.0e-3)
TOLERANCE = 1.0e-5
# The spline of this source has rounded coefficients and a knot at 2 bohr, so
# its forces jump by 1e-8 there.
LOOSE_TOLERANCES = {"h3lsth": 1.0e-4}
SMALLEST_CURVATURE = 1.0e-2

# The angle between the bond of the last two atoms and the line to the first
# one has no value when the first atom is in the middle of that bond.
KINK_WHEN_HALFWAY = re.compile(
    r"(fh2n[2345][abz]?|fh25av|brh2sec|brh2secd|brh2so|oh2m3[an])(-?2001)?"
)
# These sources stop, or lose their derivatives, at some shapes on a line.
MAY_FAIL = re.compile(r"(clh2g3v?|clh2gqq?|fh26sec|nah25[fg])(-?2001)?")


def _dot(left: Vector, right: Vector) -> float:
    return sum(a * b for a, b in zip(left, right))


def _shape(
    middle: int, lengths: tuple[float, float], offset: float, axis: Vector
) -> tuple[Vector, Vector, Vector]:
    """Coordinates, and unit vectors of the bend and of the middle atom's slide."""
    first, last = (atom for atom in range(3) if atom != middle)
    normal = [-axis[1], axis[0], 0.0] if axis[1] else [0.0, 1.0, 0.0]
    size = math.sqrt(_dot(normal, normal))
    normal = [value / size for value in normal]
    left, right = lengths
    norm = math.sqrt(left**2 + right**2 + (left + right) ** 2)
    along = {first: -left, last: right, middle: 0.0}
    across = {first: right / norm, last: left / norm,
              middle: -(left + right) / norm}
    x = [
        along[atom] * axis[k] + (offset * normal[k] if atom == middle else 0.0)
        for atom in range(3) for k in range(3)
    ]
    bend = [across[atom] * normal[k] for atom in range(3) for k in range(3)]
    slide = [
        (2.0 if atom == middle else -1.0) / math.sqrt(6.0) * axis[k]
        for atom in range(3) for k in range(3)
    ]
    return x, bend, slide


class Surface:
    def __init__(self, api: ctypes.CDLL, surface_id: str) -> None:
        self.api = api
        self.handle = ctypes.c_void_p()
        metadata = PotlibcMetadata()
        self.atoms = 0
        if api.potlibc_create(surface_id.encode(), ctypes.byref(self.handle)):
            return
        if not api.potlibc_get_metadata(self.handle, ctypes.byref(metadata)):
            self.atoms = metadata.atom_count

    def close(self) -> None:
        self.api.potlibc_destroy(self.handle)

    def forces(self, x: Vector) -> Vector | None:
        energy = ctypes.c_double()
        force = (ctypes.c_double * 9)()
        status = self.api.potlibc_evaluate(
            self.handle, 1, (ctypes.c_double * 9)(*x), ctypes.byref(energy), force
        )
        return None if status else list(force)

    def product(self, x: Vector, direction: Vector) -> tuple[str, Vector]:
        result = (ctypes.c_double * 9)()
        status = self.api.potlibc_hessian_vector_product(
            self.handle, 1, (ctypes.c_double * 9)(*x),
            (ctypes.c_double * 9)(*direction), result,
        )
        return self.api.potlibc_status_string(status).decode(), list(result)

    def differences(self, x: Vector, motion: Vector, step: float) -> Vector | None:
        """Hessian times ``motion`` from the forces at four shapes around x."""
        total = [0.0] * 9
        for place, weight in ((1, 8.0), (-1, -8.0), (2, -1.0), (-2, 1.0)):
            force = self.forces(
                [a + place * step * b for a, b in zip(x, motion)]
            )
            if force is None:
                return None
            total = [t - weight * f / (12.0 * step) for t, f in zip(total, force)]
        return total


def _error(
    surface: Surface, x: Vector, motion: Vector, product: Vector, enough: float
) -> float:
    """Relative error of the product at the first step below ``enough``, or the
    smallest one.

    A term such as |r1 - r2|**3 leaves an error that is linear in the step, so a
    step and its half also give an extrapolated reference.
    """
    value = _dot(motion, product)
    best = math.inf
    curvatures = {}
    for step in STEPS:
        reference = surface.differences(x, motion, step)
        if reference is None:
            continue
        curvatures[step] = _dot(motion, reference)
        references = [curvatures[step]]
        if 2.0 * step in curvatures:
            references.append(2.0 * curvatures[step] - curvatures[2.0 * step])
        for curvature in references:
            size = max(abs(curvature), SMALLEST_CURVATURE)
            best = min(best, abs(curvature - value) / size)
        if best < enough:
            break
    return best


def _check(surface: Surface, surface_id: str, counts: dict[str, int]) -> list[str]:
    failures = []
    tolerance = LOOSE_TOLERANCES.get(surface_id, TOLERANCE)
    for middle in range(3):
        for lengths in SHAPES:
            halfway = lengths[0] == lengths[1]
            kink = bool(
                middle == 0 and KINK_WHEN_HALFWAY.fullmatch(surface_id)
            )
            near = middle == 0 and abs(lengths[0] - lengths[1]) < 0.01
            for offset in OFFSETS:
                for axis in AXES:
                    x, bend, slide = _shape(middle, lengths, offset, list(axis))
                    label = (
                        f"{surface_id}, atom {middle + 1} in the middle, "
                        f"{lengths[0]} and {lengths[1]} bohr, {offset:g} off"
                    )
                    if surface.forces(x) is None:
                        if not MAY_FAIL.fullmatch(surface_id):
                            failures.append(f"{label}: no forces")
                        continue
                    for name, motion in (("bend", bend), ("slide", slide)):
                        if name == "slide" and not halfway:
                            continue
                        status, product = surface.product(x, motion)
                        if kink and halfway and offset == 0.0:
                            if "kink" not in status:
                                failures.append(f"{label}, {name}: {status}")
                            counts["kinks"] += 1
                            continue
                        if (kink or MAY_FAIL.fullmatch(surface_id)) and near:
                            continue
                        if status != "success":
                            if not MAY_FAIL.fullmatch(surface_id):
                                failures.append(f"{label}, {name}: {status}")
                            continue
                        error = _error(surface, x, motion, product, tolerance)
                        counts["products"] += 1
                        if not error < tolerance:
                            failures.append(f"{label}, {name}: error {error:.1e}")
    return failures


def main() -> int:
    api = _load_api()
    api.potlibc_status_string.restype = ctypes.c_char_p
    counts = {"surfaces": 0, "products": 0, "kinks": 0}
    failures = []
    for surface_id in (case.rsplit("=", 1)[0] for case in sys.argv[1:]):
        surface = Surface(api, surface_id)
        if surface.atoms == 3:
            counts["surfaces"] += 1
            failures += _check(surface, surface_id, counts)
        surface.close()
    for failure in failures:
        print(failure)
    print(
        f"{counts['products']} products and {counts['kinks']} kinks on "
        f"{counts['surfaces']} surfaces, {len(failures)} failures"
    )
    return 1 if failures or not counts["surfaces"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
