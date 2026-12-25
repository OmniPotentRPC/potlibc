#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Compare forces and Hessian products with differences of the energy alone.

The energy, its derivative and the product all come from one dual number, so a
conversion that drops the derivative leaves them in agreement with each other.
The geometries are the ones where a deposited source converts a value.
"""

from __future__ import annotations

import ctypes
import math
import os
from pathlib import Path


STEP = 2.0e-3
FORCE_TOLERANCE = 1.0e-9
PRODUCT_TOLERANCE = 1.0e-6
ENERGY_TOLERANCE = 1.0e-8
# Fourth-order centered differences.
WEIGHTS = {-2: 1.0 / 12.0, -1: -2.0 / 3.0, 1: 2.0 / 3.0, 2: -1.0 / 12.0}


def triangle(first: float, second: float, third: float) -> list[float]:
    """Place three atoms from the distances 1-2, 2-3 and 1-3 in bohr."""
    along = (first**2 + third**2 - second**2) / (2.0 * first)
    across = math.sqrt(max(third**2 - along**2, 0.0))
    return [0.0, 0.0, 0.0, first, 0.0, 0.0, along, across, 0.0]


NAFH = [
    (triangle(3.6, 3.0, 5.5), None),
    (triangle(3.9, 2.2, 4.5), None),
    (triangle(20.0, 1.9, 21.0), None),
]
# Energies of the deposited oh2sl.f, which cuts the last digits.
OH2SL = [
    (triangle(1.8, 2.6, 3.2), 0.0239869824),
    (triangle(1.6, 40.0, 40.0), 0.0299008800),
    (triangle(40.0, 41.0, 1.8), 0.0055998600),
    (triangle(40.0, 1.6, 40.0), 0.0042114849),
]
# C C H H H H H H, the attacking atom and its hydrogen, in angstrom. The third
# hydrogen is leaving.
ETHANE = [
    (1.22, -1.85, 2.78), (0.79, -1.78, 4.63), (1.69, -2.42, 2.79),
    (0.95, -0.95, 2.56), (0.45, -3.62, 2.32), (1.72, -0.94, 4.48),
    (0.23, -1.89, 5.12), (1.47, -2.88, 4.70), (0.23, -3.97, 1.92),
    (0.54, -4.06, 3.22),
]
# The same shape with each hydrogen in turn as the leaving one.
ETHANE_ORDERS = [
    [*carbons, *(methyls[(k + turn) % 3 + 3 * (k // 3)] for k in range(6))]
    for carbons, methyls in (
        ((0, 1), (2, 3, 4, 5, 6, 7)), ((1, 0), (5, 6, 7, 2, 3, 4))
    )
    for turn in range(3)
]


def ethane(atoms: int) -> list[tuple[list[float], None]]:
    return [
        ([value / 0.529177210903 for atom in [*order, 8, 9][:atoms]
          for value in ETHANE[atom]], None)
        for order in ETHANE_ORDERS
    ]


# Geometries in bohr, each with the energy of the deposited Fortran in hartree
# where one is known.
CASES = {
    "nafh2d": NAFH,
    "nafh2v": NAFH,
    "oh2sl": OH2SL,
    "oh2sl2001": OH2SL,
    "c2h6f-rev2019": ethane(9),
    "c2h6h-rev2019": ethane(9),
    "c2h6cl-rev2019": ethane(9),
    "c2h6o-v2020": ethane(9),
    "c2h6oh-v2020": ethane(10),
}


class Surface:
    def __init__(self, api: ctypes.CDLL, name: str) -> None:
        self.api = api
        self.name = name
        self.handle = ctypes.c_void_p()
        if api.potlibc_create(name.encode(), ctypes.byref(self.handle)):
            raise SystemExit(f"{name}: cannot create a handle")

    def evaluate(self, x: list[float]) -> tuple[float, list[float]]:
        energy = ctypes.c_double()
        vector = ctypes.c_double * len(x)
        force = vector()
        if self.api.potlibc_evaluate(
            self.handle, 1, vector(*x), ctypes.byref(energy), force
        ):
            raise SystemExit(f"{self.name}: evaluation failed at {x}")
        return energy.value, list(force)

    def product(self, x: list[float], direction: list[float]) -> list[float]:
        vector = ctypes.c_double * len(x)
        result = vector()
        if self.api.potlibc_hessian_vector_product(
            self.handle, 1, vector(*x), vector(*direction), result
        ):
            raise SystemExit(f"{self.name}: product failed at {x}")
        return list(result)

    def slope(self, x: list[float], axis: int) -> float:
        total = 0.0
        for steps, weight in WEIGHTS.items():
            moved = list(x)
            moved[axis] += steps * STEP
            total += weight * self.evaluate(moved)[0]
        return total / STEP


def largest_error(left: list[float], right: list[float]) -> float:
    return max(abs(a - b) for a, b in zip(left, right))


def check(surface: Surface, x: list[float], deposited: float | None) -> float:
    axes = range(len(x))
    direction = [math.cos(1.0 + axis) for axis in axes]
    label = f"{surface.name} at {x}"
    energy, force = surface.evaluate(x)
    if deposited is not None and abs(energy - deposited) > ENERGY_TOLERANCE:
        raise SystemExit(f"{label}: energy is {energy!r}, not {deposited!r}")
    error = largest_error(force, [-surface.slope(x, axis) for axis in axes])
    if error > FORCE_TOLERANCE:
        raise SystemExit(f"{label}: forces differ from the energy by {error:.3e}")
    expected = [0.0] * len(x)
    for steps, weight in WEIGHTS.items():
        moved = [a + steps * STEP * b for a, b in zip(x, direction)]
        for axis in axes:
            expected[axis] += weight * surface.slope(moved, axis) / STEP
    error = largest_error(surface.product(x, direction), expected)
    if error > PRODUCT_TOLERANCE:
        raise SystemExit(f"{label}: product differs from the energy by {error:.3e}")
    return energy


def main() -> None:
    root = Path(os.environ["POTLIBC_PLUGIN_DIR"])
    libraries = [p for p in sorted(root.glob("libpotlibc.so*")) if p.is_file()]
    if not libraries:
        raise SystemExit("cannot locate the potlibc library in the build tree")
    api = ctypes.CDLL(str(libraries[0]))
    doubles = ctypes.POINTER(ctypes.c_double)
    api.potlibc_evaluate.argtypes = [
        ctypes.c_void_p, ctypes.c_size_t, doubles, doubles, doubles
    ]
    api.potlibc_hessian_vector_product.argtypes = api.potlibc_evaluate.argtypes
    api.potlibc_destroy.argtypes = [ctypes.c_void_p]
    for name, geometries in CASES.items():
        surface = Surface(api, name)
        energies = [check(surface, x, deposited) for x, deposited in geometries]
        if name.startswith("c2h6") and max(energies) - min(energies) > 1.0e-10:
            raise SystemExit(f"{name}: equivalent hydrogens differ: {energies}")
        api.potlibc_destroy(surface.handle)
    print(f"energy differences: {len(CASES)} surfaces agree")


if __name__ == "__main__":
    main()
