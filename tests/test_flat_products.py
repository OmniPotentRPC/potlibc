#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check Hessian-vector products of flat molecules and straight H-C-N.

The energy of these surfaces has the square of a distance or an angle that is
zero at such a shape. The sources take it from an absolute value or an inverse
cosine, which have no derivative there. The products must equal differences of
the forces.
"""

from __future__ import annotations

import ctypes
import math
import random

from test_atom_order import _load_api
from test_torsions import BOHR, Surface, _displaced, _phenol, _thioanisole


STEP = 1.0e-3  # bohr, for the atom that moves the most
TOLERANCE = 2.0e-6  # hartree/bohr**2
THIOPHENOL = _phenol(1.77, 96.0, 1.34)
THIOANISOLES = ("aprp", "ia", "ii", "iii", "s-1-8", "s-2-0", "s-2-2", "s-2-5")


def _pyramid(length: float, height: float) -> list[tuple[float, float, float]]:
    across = length * math.sqrt(1.0 - height * height)
    return [(across * math.cos(2 * k * math.pi / 3),
             across * math.sin(2 * k * math.pi / 3), length * height)
            for k in range(3)]


def _along(point, distance: float):
    return tuple(value * distance for value in point)


def _ammonia_cyanide() -> list[tuple[float, float, float]]:
    hydrogens = _pyramid(1.0, 0.35)
    line = hydrogens[0]
    return [_along(line, 1.0142), (0.0, 0.0, 0.0),
            *(_along(h, 1.0142) for h in hydrogens[1:]),
            _along(line, 2.3142), _along(line, 3.4742)]


def _methane_cyanide() -> list[tuple[float, float, float]]:
    return [(0.0, 0.0, 1.09), (0.0, 0.0, 0.0), *_pyramid(1.09, -1.0 / 3.0),
            (0.0, 0.0, 2.39), (0.0, 0.0, 3.55)]


def _ethyl_hydrogen() -> list[tuple[float, float, float]]:
    """C2H5 with a flat CH2 group, and H2 above it."""
    methyl = [(-1.5 - z, x, y) for x, y, z in _pyramid(1.09, 1.0 / 3.0)]
    return [(-1.5, 0.0, 0.0), *methyl, (0.0, 0.0, 0.0),
            (0.54, 0.935, 0.0), (0.54, -0.935, 0.0),
            (0.0, 0.0, 4.0), (0.0, 0.0, 4.742)]


def _rotated(atoms, seed: int):
    if seed == 0:
        return atoms
    turn = random.Random(seed)
    for first, second in ((0, 1), (1, 2), (0, 2)):
        angle = turn.uniform(0.5, 2.5)
        cosine, sine = math.cos(angle), math.sin(angle)
        result = []
        for atom in atoms:
            atom = list(atom)
            a, b = atom[first], atom[second]
            atom[first], atom[second] = cosine * a - sine * b, sine * a + cosine * b
            result.append(tuple(atom))
        atoms = result
    return atoms


def _largest_error(surface: Surface, x: list[float], v: list[float]) -> float:
    """Compare a product with the slope of f(-h) - f(h) at h > 0.

    A cusp adds a constant to that difference, so the slope is the mean
    curvature of the two sides.
    """
    differences = []
    for count in (1, 2, 3, 4):
        low, high = (surface.evaluate(_displaced(x, v, sign * count * STEP))[1]
                     for sign in (-1, 1))
        differences.append([a - b for a, b in zip(low, high)])
    product = surface.hessian_product(x, v)
    # The slope at h = 0 of the cubic through the four differences.
    return max(
        abs((-26 * one + 57 * two - 42 * three + 11 * four) / (6 * 2 * STEP)
            - value)
        for one, two, three, four, value in zip(*differences, product)
    )


def main() -> int:
    api = _load_api()
    api.potlibc_hessian_vector_product.argtypes = [
        ctypes.c_void_p, ctypes.c_size_t, *3 * [ctypes.POINTER(ctypes.c_double)]
    ]
    cases = [
        *((f"phsch3-{name}", _thioanisole(0.0), 0) for name in THIOANISOLES),
        ("phsh-aprp", THIOPHENOL(0.4), 0),
        *((name, _ethyl_hydrogen(), 0) for name in ("c2h7", "c2h7pot5")),
        *((name, molecule, seed) for seed in range(4) for name, molecule in (
            ("nh3cn", _ammonia_cyanide()), ("ch4cn-2016", _methane_cyanide()))),
    ]
    failures = 0

    def check(name: str, label: str, x: list[float], v: list[float]) -> None:
        nonlocal failures
        largest = max(map(abs, v))
        error = _largest_error(Surface(api, name), x, [c / largest for c in v])
        if error > TOLERANCE:
            print(f"{name}, {label}: the product is off by {error:.1e}")
            failures += 1

    for name, molecule, seed in cases:
        x = [c / BOHR for atom in _rotated(molecule, seed) for c in atom]
        generator = random.Random(name)
        check(name, f"orientation {seed}", x,
              [generator.uniform(-1.0, 1.0) for _ in x])
    # The energy uses the mean size of two torsions. At the flat molecule it has
    # a second derivative only for motions that change them by opposite amounts,
    # such as a turn of the S-H bond.
    turns = [(side, seed) for side in (0.0, math.pi) for seed in range(6)]
    for side, seed in turns:
        low, x, high = (
            [c / BOHR for atom in _rotated(THIOPHENOL(side + twist), seed)
             for c in atom]
            for twist in (-1.0e-4, 0.0, 1.0e-4)
        )
        check("phsh-aprp", f"turn of S-H from {side:.1f} rad, orientation {seed}",
              x, [b - a for a, b in zip(low, high)])
    print(f"{len(cases) + len(turns)} products, {failures} failures")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
