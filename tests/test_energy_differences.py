#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Compare forces and Hessian products with differences of the energy alone.

The energy, its derivative and the product all come from one dual number, so a
conversion that drops the derivative leaves them in agreement with each other.
The geometries are the ones where a deposited source converts a value, leaves
its arrays, uses a value before it sets it, takes a shortcut that skips a
derivative, puts equivalent hydrogens in a fixed order, or fails because its
atoms are on a line.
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


# H C H H H O near the saddle point of CH4 + O, in bohr, and the energy of the
# deposited code for this right-handed order of the hydrogens. For a left-handed
# order it gives 3.57 kcal/mol more.
METHANE_AND_OXYGEN = [
    (1.975448572, 0.000286707, -0.285696966),
    (0.003865526, 0.001546265, 0.342167760),
    (-0.986625051, 1.710469317, -0.274164804),
    (-0.986607635, -1.709865442, -0.267248592),
    (0.016773232, 0.006704541, 2.892714253),
    (0.027145356, 0.010858612, 4.942228350),
]
METHANE_AND_OXYGEN_ENERGY = -0.69556822062840
# H C H H H F on the product side of CH4 + F, also right-handed. A left-handed
# order gives 0.12 kcal/mol more in the deposited code.
METHYL_AND_HF = [
    (0.0, 0.0, 3.513),
    (0.0, 0.0, 0.0),
    (2.0394, 0.0, -0.318),
    (-1.0197, -1.7661, -0.318),
    (-1.0197, 1.7661, -0.318),
    (0.0, 0.0, 5.276),
]
METHYL_AND_HF_ENERGY = {
    "ch4f-noso": -0.75490191923783,
    "ch4f-so": -0.75418304863491,
}


def both_hands(
    shape: list[tuple[float, float, float]], energy: float
) -> list[tuple[list[float], float]]:
    """Give H C H H H X as it is and with two hydrogens of methane swapped."""
    return [
        ([value for atom in order for value in shape[atom]], energy)
        for order in ((0, 1, 2, 3, 4, 5), (0, 1, 3, 2, 4, 5))
    ]


CH4O = both_hands(METHANE_AND_OXYGEN, METHANE_AND_OXYGEN_ENERGY)


def on_a_line(*positions: float) -> list[float]:
    """Place atoms on a line that is not a coordinate axis."""
    return [p * c for p in positions for c in (0.48, 0.6, 0.64)]


# Atoms Cl H H on a line, with each atom in the middle.
CLH2 = [
    (triangle(2.8, 1.8, 4.6), None),
    (on_a_line(0.0, 2.8, 4.6), None),
    (on_a_line(0.0, 4.1, 2.7), None),
    (on_a_line(0.0, 3.0, -2.5), None),
]
# Atoms H H H Cl: a line in each orientation of HCl, H2 along the line between
# the centers, and a planar shape.
H3CL = [
    (on_a_line(0.0, 1.4, 9.0, 11.4), None),
    (on_a_line(0.0, 1.4, 11.4, 9.0), None),
    ([0.0, 0.0, 0.0, 0.0, 0.0, 1.4, 2.3, 0.0, 9.0, 0.0, 0.0, 9.0], None),
    ([0.0, 0.0, 0.0, 0.0, 0.8, 1.2, 0.0, 1.0, 9.0, 0.0, -0.4, 7.0], None),
]


def stretched_methane(*lengths: float) -> list[float]:
    """Place H H H H C H: an H atom and tetrahedral C-H bonds of these lengths."""
    corners = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
    first, second, third, fourth = (
        [length * sign / math.sqrt(3.0) for sign in corner]
        for length, corner in zip(lengths, corners)
    )
    return [6.0, 1.0, 0.5, *first, *second, *third, 0.0, 0.0, 0.0, *fourth]


# Mean C-H distances from 3.019 to 3.119 bohr, where one quintic ends the switch
# of the methane angle.
CH5_SWITCH = [
    (stretched_methane(3.04, 3.04, 3.04, 3.04), None),
    (stretched_methane(3.08, 3.08, 3.08, 3.08), None),
    (stretched_methane(2.6, 3.0, 3.2, 3.44), None),
]
# H H H H C H: the incoming hydrogen, 6 bohr away, takes each place in turn, and
# hydrogens 2 and 3 trade places. No two C-H distances are equal.
CH5_ORDERS = [
    (sum(([*hydrogens[:4], [0.0, 0.0, 0.0], hydrogens[4]]), []), None)
    for hydrogens in (
        [[[1.3, 1.2, 1.1], [1.2, -1.3, -1.1], [-1.1, 1.2, -1.2],
          [-1.2, -1.0, 1.3], [5.8, 1.0, 0.5]][atom] for atom in order]
        for order in ((0, 1, 2, 3, 4), (0, 2, 1, 3, 4), (4, 1, 2, 3, 0),
                      (0, 4, 2, 3, 1), (0, 1, 4, 3, 2), (0, 1, 2, 4, 3))
    )
]
# Atoms O H H with equal O-H distances. oh2m3n has no single slope on the line,
# with the oxygen halfway between the hydrogens.
EQUAL_BONDS = [
    (triangle(1.9, 2.8, 1.9), None),
    (triangle(2.4, 3.1, 2.4), None),
]
EQUAL_BONDS_ON_A_LINE = [
    (on_a_line(0.0, 2.1, -2.1), None),
    (on_a_line(0.0, 1.8, -1.8), None),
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
    **{
        name: both_hands(METHYL_AND_HF, energy)
        for name, energy in METHYL_AND_HF_ENERGY.items()
    },
    "ch4o95-2001": CH4O,
    "ch4o98": CH4O,
    "clh2g3": CLH2,
    "clh2g3v": CLH2,
    "clh2gq": CLH2,
    "clh2gqq": CLH2,
    "pes-h3cl": H3CL,
    "ch5j1": CH5_SWITCH + CH5_ORDERS,
    "ch5j2": CH5_SWITCH + CH5_ORDERS,
    "oh2m3a": EQUAL_BONDS + EQUAL_BONDS_ON_A_LINE,
    "oh2m3a2001": EQUAL_BONDS + EQUAL_BONDS_ON_A_LINE,
    "oh2m3n": EQUAL_BONDS,
    "oh2m3n2001": EQUAL_BONDS,
}
# pes-h3cl joins energies that are tabulated to eight decimals with splines, so
# its third derivatives jump.
TOLERANCES = {"pes-h3cl": (1.0e-5, 1.0e-2)}
# The ground state of nafh2d bends where its two states come close, and the error
# of the differences at the usual step is 1.3e-9. It falls 16 times for half of
# the step.
STEPS = {"nafh2d": 1.0e-3}


class Surface:
    def __init__(self, api: ctypes.CDLL, name: str) -> None:
        self.api = api
        self.name = name
        self.step = STEPS.get(name, STEP)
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
            moved[axis] += steps * self.step
            total += weight * self.evaluate(moved)[0]
        return total / self.step


def largest_error(left: list[float], right: list[float]) -> float:
    return max(abs(a - b) for a, b in zip(left, right))


def check(surface: Surface, x: list[float], deposited: float | None) -> float:
    axes = range(len(x))
    direction = [math.cos(1.0 + axis) for axis in axes]
    label = f"{surface.name} at {x}"
    force_tolerance, product_tolerance = TOLERANCES.get(
        surface.name, (FORCE_TOLERANCE, PRODUCT_TOLERANCE)
    )
    energy, force = surface.evaluate(x)
    if deposited is not None and abs(energy - deposited) > ENERGY_TOLERANCE:
        raise SystemExit(f"{label}: energy is {energy!r}, not {deposited!r}")
    error = largest_error(force, [-surface.slope(x, axis) for axis in axes])
    if error > force_tolerance:
        raise SystemExit(f"{label}: forces differ from the energy by {error:.3e}")
    expected = [0.0] * len(x)
    for steps, weight in WEIGHTS.items():
        moved = [a + steps * surface.step * b for a, b in zip(x, direction)]
        for axis in axes:
            expected[axis] += weight * surface.slope(moved, axis) / surface.step
    error = largest_error(surface.product(x, direction), expected)
    if error > product_tolerance:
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
