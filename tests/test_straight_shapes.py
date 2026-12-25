#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Evaluate shapes with three atoms exactly in line.

Rounding decides on which side of a clip or a triangle check such a shape falls,
so each one is turned in several ways. Where the formula has a limit, every
orientation must return it. Where the energy depends on the direction from which
the shape is approached, every orientation must return the status of a jump.
"""

from __future__ import annotations

import ctypes
import math
import random

from test_atom_order import _load_api
from test_energy_jumps import DISCONTINUOUS
from test_torsions import BOHR, _attach, _phenol, _ring, _thioanisole


ORIENTATIONS = 12
NEARBY = 1.0e-4  # bohr
BOUND = 1.0e-5  # hartree
Atoms = list[tuple[float, ...]]


def _line(first: float, second: float) -> Atoms:
    return [(0.0, 0.0, 0.0), (0.0, 0.0, first), (0.0, 0.0, first + second)]


def _angstrom(atoms: Atoms) -> Atoms:
    return [tuple(value / BOHR for value in atom) for atom in atoms]


def _bent_thiophenol() -> Atoms:
    """C-S-H is straight, and S and H lie outside the plane of the ring."""
    carbon, sulfur = _ring(1.395), (3.16, 0.05, 0.1)
    return _angstrom(carbon + [sulfur] + _ring(2.48)[1:] + [
        _attach(carbon[1], carbon[0], sulfur, 1.34, 180.0, 0.0)
    ])


def _straight_methyl() -> Atoms:
    atoms = _thioanisole(0.3)
    atoms[14] = tuple(2 * c - h for c, h in zip(atoms[12], atoms[13]))
    return _angstrom(atoms)


def _straight_sulfide() -> Atoms:
    atoms = _thioanisole(0.3)
    methyl = _attach(atoms[1], atoms[2], atoms[11], 1.80, 180.0, 0.0)
    shift = [new - old for new, old in zip(methyl, atoms[12])]
    return _angstrom(atoms[:12] + [
        tuple(value + s for value, s in zip(atom, shift)) for atom in atoms[12:]
    ])


def _straight_ring_hydrogen(atoms: Atoms) -> Atoms:
    """Put atom 8, which is bonded to atom 2, in line with atoms 1 and 2."""
    atoms = list(atoms)
    atoms[7] = tuple(1.8 * b - 0.8 * a for a, b in zip(atoms[0], atoms[1]))
    return _angstrom(atoms)


THIOANISOLES = tuple(f"phsch3-{name}" for name in (
    "aprp", "ia", "ii", "iii", "s-1-8", "s-2-0", "s-2-2", "s-2-5"))
THIOPHENOL, PHENOL = _phenol(1.77, 180.0, 1.34), _phenol(1.37, 180.0, 0.963)
WITH_LIMIT = [
    *((name, _line(first, second))
      for name in ("fh26sec", "fh26sec2001")
      for first, second in ((2.0, 2.0), (2.7, 1.5), (3.1, 2.3))),
    ("phsh-aprp", _bent_thiophenol()),
    *((name, _straight_methyl()) for name in THIOANISOLES),
]
WITHOUT_LIMIT = [
    *((name, [(0.0, 0.0, 0.0), (0.0, 0.0, -1.8), (0.0, 0.0, 1.8)])
      for name in ("nah25f", "nah25f2001", "nah25g", "nah25g2001")),
    ("phsh-aprp", _angstrom(THIOPHENOL(0.0))),
    ("phsh-aprp",
     _straight_ring_hydrogen(_phenol(1.77, 96.0, 1.34)(0.3))),
    ("phoh-aprp", _angstrom(PHENOL(0.0))),
    ("phoh-aprp", _straight_ring_hydrogen(_phenol(1.37, 109.0, 0.963)(0.3))),
    *((name, _straight_sulfide()) for name in THIOANISOLES),
]


def _turned(atoms: Atoms, generator: random.Random) -> list[float]:
    """Turn about a random axis."""
    w, x, y, z = (generator.gauss(0.0, 1.0) for _ in range(4))
    n = w * w + x * x + y * y + z * z
    rows = (
        (n - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)),
        (2 * (x * y + z * w), n - 2 * (x * x + z * z), 2 * (y * z - x * w)),
        (2 * (x * z - y * w), 2 * (y * z + x * w), n - 2 * (x * x + y * y)),
    )
    return [
        sum(row[axis] * atom[axis] for axis in range(3)) / n
        for atom in atoms for row in rows
    ]


class Surface:
    def __init__(self, api: ctypes.CDLL, name: str) -> None:
        self.api = api
        self.handle = ctypes.c_void_p()
        if api.potlibc_create(name.encode(), ctypes.byref(self.handle)):
            raise ValueError(f"{name}: creation failed")

    def __del__(self) -> None:
        self.api.potlibc_destroy(self.handle)

    def evaluate(self, x: list[float]) -> tuple[int, float]:
        array = ctypes.c_double * len(x)
        energy = ctypes.c_double()
        status = self.api.potlibc_evaluate(
            self.handle, 1, array(*x), ctypes.byref(energy), array()
        )
        return status, energy.value


def _check_limit(surface: Surface, atoms: Atoms) -> str | None:
    generator = random.Random(7)
    for turn in range(ORIENTATIONS):
        x = _turned(atoms, generator)
        status, energy = surface.evaluate(x)
        if status:
            return f"status {status} in orientation {turn}"
        step = [generator.gauss(0.0, 1.0) for _ in x]
        scale = NEARBY / math.hypot(*step)
        near = [
            surface.evaluate([v + sign * scale * s for v, s in zip(x, step)])
            for sign in (1, -1)
        ]
        reference = sum(value for _, value in near) / 2
        if any(code for code, _ in near):
            return f"an error near orientation {turn}"
        if not abs(energy - reference) <= BOUND:
            return f"energy {energy}, but {reference} on both sides"
    return None


def _check_refusal(surface: Surface, atoms: Atoms) -> str | None:
    generator = random.Random(7)
    for turn in range(ORIENTATIONS // 2):
        x = _turned(atoms, generator)
        status, energy = surface.evaluate(x)
        if status != DISCONTINUOUS:
            return f"status {status}, energy {energy} in orientation {turn}"
    return None


def main() -> int:
    api = _load_api()
    failures = []
    for check, cases in ((_check_limit, WITH_LIMIT),
                         (_check_refusal, WITHOUT_LIMIT)):
        for name, atoms in cases:
            failure = check(Surface(api, name), atoms)
            if failure:
                failures.append(f"{name}: {failure}")
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"{len(WITH_LIMIT)} straight shapes return an energy and "
          f"{len(WITHOUT_LIMIT)} without a limit return the status of a jump")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
