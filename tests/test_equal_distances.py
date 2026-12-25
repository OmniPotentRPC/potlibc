#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check ch5j1 and ch5j2 where two hydrogens are equally far from carbon.

These surfaces take the hydrogen farthest from carbon as the incoming one. The
energy has a value for each choice, so it jumps where two hydrogens are equally
far. The call must then report the jump, and shapes on both sides must work. In
a shape with a mirror plane between the two hydrogens both values are the same,
so the energy must be returned. The forces of the two choices differ.
"""

from __future__ import annotations

import ctypes
import math
import random

from test_atom_order import _load_api
from test_bend_kinks import Pointer, Surface, _dot, _frame, _refused


DISCONTINUOUS = 18
CLOSE = 1.0e-9
CARBON = 4
Points = dict[int, list[float]]


def _methyl(atoms: list[int], turn: float) -> Points:
    points = {CARBON: [0.0, 0.0, 0.0]}
    for place, atom in enumerate(atoms):
        angle = turn + 2.0 * math.pi * place / 3.0
        points[atom] = [2.02 * math.cos(angle), 2.02 * math.sin(angle), -0.35]
    return points


def _turned(points: Points, draw: random.Random) -> list[float]:
    frame = _frame([draw.gauss(0.0, 1.0) for _ in range(3)])
    return [
        _dot(points[atom], [axis[k] for axis in frame])
        for atom in range(6) for k in range(3)
    ]


def _tied(first: int, distance: float, longer: float) -> Points:
    """CH3 with atom `first` and the last atom at one distance from carbon."""
    points = _methyl([atom for atom in range(4) if atom != first], 0.2)
    for atom, tilt, length in (
        (first, 0.2, distance), (5, 0.2 + 1.4 / distance, distance + longer),
    ):
        points[atom] = [
            length * math.sin(tilt) * math.cos(0.4),
            length * math.sin(tilt) * math.sin(0.4), length * math.cos(tilt),
        ]
    return points


def main() -> int:
    api = _load_api()
    vector = [ctypes.c_void_p, ctypes.c_size_t, Pointer, Pointer, Pointer]
    api.potlibc_energy_directional_derivative.argtypes = vector
    api.potlibc_hessian_vector_product.argtypes = vector
    direction = [math.cos(1.0 + k) for k in range(18)]
    failures = []
    jumps = 0
    for surface_id in ("ch5j1", "ch5j2"):
        surface = Surface(api, surface_id)
        draw = random.Random(surface_id)
        for first in range(4):
            for distance in (2.6, 3.2, 4.0, 5.0, 7.0):
                label = f"{surface_id}, H{first + 1} and H6 at {distance} bohr"
                for _ in range(5):
                    x = _turned(_tied(first, distance, 0.0), draw)
                    statuses = (
                        surface.energy(x)[0], surface.forces(x)[0],
                        surface.slope(x, direction)[0],
                        surface.product(x, direction)[0],
                    )
                    if set(statuses) != {DISCONTINUOUS}:
                        failures.append(f"{label}: statuses {statuses}")
                sides = []
                for longer in (CLOSE, -CLOSE):
                    x = _turned(_tied(first, distance, longer), draw)
                    status, energy = surface.energy(x)
                    if status or surface.forces(x)[0]:
                        failures.append(f"{label}, {longer:g} bohr off: refused")
                    sides.append(energy)
                if abs(sides[0] - sides[1]) < 1.0e-6:
                    failures.append(f"{label}: the energy has no jump")
                jumps += 1

        for height in (3.5, 5.0):
            points = _methyl([1, 2, 3], 0.0)
            points[0] = [0.3, 0.7, height]
            points[5] = [0.3, -0.7, height]
            for _ in range(5):
                x = _turned(points, draw)
                label = f"{surface_id}, mirror plane, {height} bohr"
                if surface.energy(x)[0]:
                    failures.append(f"{label}: no energy")
                failures += [
                    f"{label}: {text}" for text in _refused(surface, x, direction)
                ]
        surface.close()
    for failure in failures:
        print(failure)
    print(f"{jumps} jumps, {len(failures)} failures")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
