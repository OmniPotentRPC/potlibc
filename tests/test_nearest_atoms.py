#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check c2h6f-rev2019 where fluorine is equally far from two atoms.

Its C-H-F bend uses only the nearest carbon and the nearest hydrogen. Where two
atoms are equally near, the energy jumps unless the bends of both are the same,
and then the force jumps. The energies on all sides of each shape decide here
which of the two it is.
"""

from __future__ import annotations

import math
import random

from test_atom_order import _load_api
from test_bend_kinks import Surface, Vector, _dot


NOT_FINITE = 9
DISCONTINUOUS = 18
FLUORINE = 8
NEAR = 1.0e-7
# Moves of 1e-7 bohr change a smooth energy by less than this.
JUMP = 1.0e-6
SHAPES = 40
# Distances from the origin, in bohr. Rounding grows with them.
SHIFTS = (0.0, 10.0)


def _turn(rng: random.Random) -> list[Vector]:
    """A random rotation as three orthonormal rows."""
    rows: list[Vector] = []
    while len(rows) < 2:
        row = [rng.gauss(0.0, 1.0) for _ in range(3)]
        for other in rows:
            part = _dot(row, other)
            row = [a - part * b for a, b in zip(row, other)]
        size = math.sqrt(_dot(row, row))
        rows.append([a / size for a in row])
    (a, b, c), (d, e, f) = rows
    return [*rows, [b * f - c * e, c * d - a * f, a * e - b * d]]


def _place(atoms: list[Vector], rng: random.Random, shift: float) -> Vector:
    rows = _turn(rng)
    return [
        _dot(row, atom) + shift for atom in atoms for row in rows
    ]


def _ethane(rng: random.Random, stretch: float) -> list[Vector]:
    """Staggered C2H6 with one C-H bond of the first carbon stretched."""
    length = rng.uniform(2.7, 3.2)
    bond = rng.uniform(1.95, 2.3)
    tilt = rng.uniform(1.1, 1.3)
    atoms = [[0.0, 0.0, 0.0], [length, 0.0, 0.0]]
    for side, start, turn in ((-1.0, 0.0, 0.0), (1.0, length, math.pi / 3)):
        for hydrogen in range(3):
            size = bond + (stretch if len(atoms) == 2 else 0.0)
            angle = turn + 2.0 * math.pi * hydrogen / 3
            atoms.append([
                start + side * size * math.cos(tilt),
                size * math.sin(tilt) * math.cos(angle),
                size * math.sin(tilt) * math.sin(angle),
            ])
    return atoms


def _between(point: Vector, first: Vector, second: Vector) -> Vector:
    """The nearest point that is equally far from the two atoms."""
    normal = [b - a for a, b in zip(first, second)]
    middle = [(a + b) / 2.0 for a, b in zip(first, second)]
    part = _dot([p - m for p, m in zip(point, middle)], normal)
    part /= _dot(normal, normal)
    return [p - part * n for p, n in zip(point, normal)]


def _near_carbons(rng: random.Random, stretch: float) -> list[Vector]:
    atoms = _ethane(rng, stretch)
    distance = rng.uniform(2.8, 4.0)
    angle = rng.uniform(0.0, 2.0 * math.pi)
    fluorine = [0.0, distance * math.cos(angle), distance * math.sin(angle)]
    return [*atoms, _between(fluorine, atoms[0], atoms[1])]


def _near_hydrogens(rng: random.Random, stretch: float) -> list[Vector]:
    atoms = _ethane(rng, stretch)
    distance = rng.uniform(2.5, 4.0)
    fluorine = [
        rng.uniform(-3.0, -1.0), distance * 0.5, distance * math.sqrt(0.75)
    ]
    return [*atoms, _between(fluorine, atoms[2], atoms[3])]


def _spread(surface: Surface, x: Vector, first: int, second: int) -> float:
    """The largest change of the energy when fluorine moves by 1e-7 bohr."""
    energies = []
    for near in (first, second):
        moved = list(x)
        for axis in range(3):
            moved[3 * FLUORINE + axis] += NEAR * (
                x[3 * near + axis] - x[3 * FLUORINE + axis]
            )
        status, energy = surface.energy(moved)
        if status:
            raise RuntimeError(f"status {status} next to equal distances")
        if surface.forces(moved)[0]:
            raise RuntimeError("no force next to equal distances")
        energies.append(energy)
    return abs(energies[0] - energies[1])


def _check(
    surface: Surface, name: str, x: Vector, pair: tuple[int, int], jumps: bool
) -> list[str]:
    spread = _spread(surface, x, *pair)
    if (spread > JUMP) != jumps:
        return [f"{name}: the energies of the two sides differ by {spread:.1e}"]
    expected = DISCONTINUOUS if jumps else NOT_FINITE
    direction = [0.0] * len(x)
    direction[3 * FLUORINE] = 1.0
    statuses = {
        "energy": (surface.energy(x)[0], DISCONTINUOUS if jumps else 0),
        "force": (surface.forces(x)[0], expected),
        "slope": (surface.slope(x, direction)[0], expected),
        "product": (surface.product(x, direction)[0], expected),
    }
    return [
        f"{name}: {call} has status {status}, not {wanted}"
        for call, (status, wanted) in statuses.items() if status != wanted
    ]


def main() -> None:
    surface = Surface(_load_api(), "c2h6f-rev2019")
    rng = random.Random(2019)
    failures: list[str] = []
    checked = 0
    # A jump needs C-H bonds or C-H-F angles that differ.
    cases = (
        ("equally far from both carbons", _near_carbons, 0.0, (0, 1), True),
        ("equally far from two hydrogens", _near_hydrogens, 0.0, (2, 3), False),
        ("two hydrogens, one stretched", _near_hydrogens, 0.2, (2, 3), True),
    )
    for label, make, stretch, pair, jumps in cases:
        for number in range(SHAPES):
            atoms = make(rng, stretch)
            for shift in SHIFTS:
                x = _place(atoms, rng, shift)
                name = f"{label}, shape {number}, {shift} bohr away"
                failures += _check(surface, name, x, pair, jumps)
                checked += 1
    # The bend is off with fluorine far away, and nothing is refused.
    for number in range(SHAPES):
        atoms = _ethane(rng, 0.0)
        atoms.append(_between([0.0, 40.0, 9.0], atoms[0], atoms[1]))
        status, _ = surface.forces(_place(atoms, rng, 0.0))
        if status:
            failures.append(f"far away, shape {number}: status {status}")
        checked += 1
    surface.close()
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"{checked} shapes with fluorine equally far from two atoms")


if __name__ == "__main__":
    main()
