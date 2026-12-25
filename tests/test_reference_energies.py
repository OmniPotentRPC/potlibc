#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Compare repaired surfaces with energies from outside their own adapter.

The consistency checks compare a surface with its own derivatives, so they
pass for an adapter that converts its constants twice. The references here are
the output files that the deposit ships for its nickel surfaces, the POTLIB 2001
edition of the same surface, the published barrier of H + C2H6, the original
Fortran for an order of the hydrogens that it treats right, and the same molecule
with its hydrogens in another order.
"""

from __future__ import annotations

import ctypes
import itertools
import math
import re
import sys
import tarfile
from pathlib import Path

from test_atom_order import _load_api
from test_energy_differences import (
    METHANE_AND_OXYGEN, METHANE_AND_OXYGEN_ENERGY, METHYL_AND_HF,
    METHYL_AND_HF_ENERGY,
)
from test_nonzero_energy import BOHR, SPACINGS, _cluster


KCAL_PER_HARTREE = 627.5094740631

# Surface: the geometries whose energies its archive in src/NinR ships
NICKEL = {
    "niheam5": (6, 7),
    "niheam6": (6, 7),
    "niheam7": (6, 7),
}

# The archived runs of nich4 depend on the order of the hydrogens. potlibc
# corrects the hand of the bend term, which moves intact CH4, far from the metal
# (geom0) and adsorbed (geom3), by these energies in kcal/mol.
NICKEL_METHANE_SHIFT = {0: -0.01107, 3: -0.03610}
# What the average over the hydrogens leaves, in kcal/mol, with any order
NICKEL_METHANE_BOUND = 2.0e-3

# Surface: its atom count and the POTLIB 2001 edition with the same constants
EDITIONS_2001 = {
    "ch4cl": (6, "ch4cl2001"),
    "ch4o00": (6, "ch4o01-2001"),
    "ch4o98": (6, "ch4o95-2001"),
    "ch4oh": (7, "ch4oh2001"),
    "ch5jg2": (6, "ch5jg2001"),
    "ch5jg2x": (6, "ch5jg2001x"),
    "ch5jgx": (6, "ch5jg2001x"),
    "ch5jj": (6, "ch5jj2001"),
    "ch5jj2": (6, "ch5jj2001"),
    "geh5": (6, "geh5-2001"),
    "nh4": (5, "nh42001"),
    "sih5-2": (6, "sih5-2-2001"),
}

# Stationary points of c2h7 in Angstrom, ordered C H H H C H H H H. Each has a
# gradient below 2e-7 hartree/bohr. Chakraborty, Zhao, Lin and Truhlar, J.
# Chem. Phys. 124, 044315 (2006), Table I: a barrier of 11.45 kcal/mol.
ETHANE_AND_HYDROGEN = [
    -0.051014104, 0.020093927, 0.010145724,
    0.927965889, 0.034808949, -0.460813292,
    -0.583624220, 0.899998115, -0.339876949,
    -0.577763014, -0.845354206, -0.382226380,
    0.048684668, -0.016088755, 1.515137684,
    0.577137231, 0.854719264, 1.890457504,
    -0.937110964, -0.030423779, 1.969489051,
    0.583031554, -0.900508064, 1.847868384,
    7.496324129, -13.018877618, 7.275238315,
]
SADDLE_POINT = [
    -0.029928539, -0.031137741, 0.002717957,
    0.963033039, -0.062544328, -0.436891767,
    -0.533739740, 0.815728845, -0.455140520,
    -0.543388101, -0.917199443, -0.359887247,
    0.002004767, 0.047566045, 1.497544471,
    0.556217124, 0.886642062, 1.894897079,
    -0.970969058, 0.020764543, 1.968568686,
    0.640268421, -1.034134722, 2.010104866,
    1.076059446, -1.773700279, 2.348337536,
]
C2H7_BARRIER = 11.45

# A distorted H + CH4 saddle point in bohr, ordered C and then the four
# hydrogens of methane, and the attacking hydrogen. ch5jg2008 numbers carbon
# first and ch5jg2001 puts the fourth hydrogen before it.
METHANE_CARBON = [-0.278, 0.166, -0.077]
METHANE_HYDROGENS = [
    [-0.897, 1.202, 1.551], [-0.997, 1.000, -1.764],
    [-0.847, -1.906, 0.132], [2.230, 0.016, -0.127],
]
ATTACKING_HYDROGEN = [3.961, 0.166, 0.073]

# Surfaces with atoms H C H H H X that have one energy for all orders of the
# hydrogens: a geometry, and the energy of the deposited code for its order.
ANY_HYDROGEN_ORDER = {
    **{
        surface_id: (METHYL_AND_HF, energy)
        for surface_id, energy in METHYL_AND_HF_ENERGY.items()
    },
    "ch4o95-2001": (METHANE_AND_OXYGEN, METHANE_AND_OXYGEN_ENERGY),
    "ch4o98": (METHANE_AND_OXYGEN, METHANE_AND_OXYGEN_ENERGY),
}


def _energies(
    api: ctypes.CDLL, surface_id: str, geometries: list[list[float]]
) -> list[float]:
    """Energies in hartree; every geometry must also have finite forces."""
    handle = ctypes.c_void_p()
    status = api.potlibc_create(surface_id.encode(), ctypes.byref(handle))
    if status:
        raise SystemExit(f"{surface_id}: creation returned status {status}")
    energies = []
    for geometry in geometries:
        x = (ctypes.c_double * len(geometry))(*geometry)
        force = (ctypes.c_double * len(geometry))()
        energy = ctypes.c_double()
        status = api.potlibc_evaluate(handle, 1, x, ctypes.byref(energy), force)
        if status:
            raise SystemExit(f"{surface_id}: evaluation returned status {status}")
        energies.append(energy.value)
    api.potlibc_destroy(handle)
    return energies


def _nickel_reference(
    vendor: Path, surface_id: str, number: int
) -> tuple[list[float], float]:
    """The geometry and the energy in kcal/mol of one run in the deposit."""
    with tarfile.open(vendor / "src" / "NinR" / f"{surface_id}.tar") as package:
        files = {Path(member.name).name: member for member in package.getmembers()}
        fields = package.extractfile(files[f"geom{number}"]).read().split()
        output = package.extractfile(files["test.out"]).read().decode("latin-1")
    energy = re.search(rf"geom{number}:.*?Energy =\s*(\S+)", output, re.S)
    return [float(value) for value in fields[1:]], float(energy.group(1))


def main() -> int:
    vendor = Path(sys.argv[1])
    api = _load_api()
    failures = []
    checks = 0

    def expect(name: str, actual: float, expected: float, bound: float) -> None:
        nonlocal checks
        checks += 1
        if not abs(actual - expected) <= bound:
            failures.append(f"{name}: {actual:.9g} instead of {expected:.9g}")

    for number in range(6):
        geometry, reference = _nickel_reference(vendor, "nich4", number)
        reference += NICKEL_METHANE_SHIFT.get(number, 0.0)
        hydrogens = [geometry[3 * atom:3 * atom + 3] for atom in range(4)]
        orders = [sum(order, []) + geometry[12:]
                  for order in itertools.permutations(hydrogens)]
        # nich4 is slow. All 24 orders run at the along-surface saddle point,
        # and two orders of opposite hand at the other geometries.
        if number != 4:
            orders = orders[:2]
        for order, energy in enumerate(_energies(api, "nich4", orders)):
            expect(f"nich4 geom{number} with hydrogen order {order}",
                   energy * KCAL_PER_HARTREE, reference, NICKEL_METHANE_BOUND)

    for surface_id, numbers in NICKEL.items():
        runs = [_nickel_reference(vendor, surface_id, n) for n in numbers]
        energies = _energies(api, surface_id, [geometry for geometry, _ in runs])
        for number, energy, (_, reference) in zip(numbers, energies, runs):
            # The archive prints six decimals.
            expect(f"{surface_id} geom{number}", energy * KCAL_PER_HARTREE,
                   reference, 1.0e-5)

    for surface_id, (atoms, edition) in EDITIONS_2001.items():
        clusters = [_cluster(atoms, spacing) for spacing in SPACINGS]
        for spacing, energy, reference in zip(
            SPACINGS, _energies(api, surface_id, clusters),
            _energies(api, edition, clusters),
        ):
            expect(f"{surface_id} at spacing {spacing}", energy, reference,
                   1.0e-12 * abs(reference))

    for surface_id in ("c2h7", "c2h7pot5"):
        reactants, saddle_point = _energies(api, surface_id, [
            [value / BOHR for value in geometry]
            for geometry in (ETHANE_AND_HYDROGEN, SADDLE_POINT)
        ])
        expect(f"{surface_id} barrier",
               (saddle_point - reactants) * KCAL_PER_HARTREE, C2H7_BARRIER, 5.0e-3)

    orders = list(itertools.permutations(METHANE_HYDROGENS))
    corrected = _energies(api, "ch5jg2008", [
        sum([METHANE_CARBON, *order, ATTACKING_HYDROGEN], []) for order in orders
    ])
    editions = _energies(api, "ch5jg2001", [
        sum([order[3], METHANE_CARBON, *order[:3], ATTACKING_HYDROGEN], [])
        for order in orders
    ])
    for number, (energy, edition) in enumerate(zip(corrected, editions)):
        expect(f"ch5jg2008 with hydrogen order {number}", energy, edition, 1.0e-12)
        expect(f"ch5jg2008 with hydrogen order {number}, against the first",
               energy, corrected[0], 1.0e-12)

    for surface_id, (shape, reference) in ANY_HYDROGEN_ORDER.items():
        energies = _energies(api, surface_id, [
            [value for atom in (first, 1, *others, 5) for value in shape[atom]]
            for first, *others in itertools.permutations((0, 2, 3, 4))
        ])
        for number, energy in enumerate(energies):
            expect(f"{surface_id} with hydrogen order {number}", energy,
                   reference, 1.0e-12)

    methane = [[1.194 * value for value in corner] for corner in
               ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]
    shapes = {
        "saddle point": (METHANE_CARBON,
                         [METHANE_HYDROGENS[3], *METHANE_HYDROGENS[:3]],
                         ATTACKING_HYDROGEN),
        "reactants": ([0.0, 0.0, 0.0], methane, [9.0, 1.0, 0.5]),
    }
    for surface_id in ("ch5j1", "ch5j2"):
        for shape, (carbon, hydrogens, incoming) in shapes.items():
            orders = [
                [hydrogens[0], *order, incoming]
                for order in itertools.permutations(hydrogens[1:])
            ]
            for place in range(4):
                traded = [*hydrogens, incoming]
                traded[place], traded[4] = traded[4], traded[place]
                orders.append(traded)
            energies = _energies(api, surface_id, [
                sum([*order[:4], carbon, order[4]], []) for order in orders
            ])
            for number, energy in enumerate(energies):
                expect(f"{surface_id} {shape} with hydrogen order {number}",
                       energy, energies[0], 1.0e-12)
        # H2 beside a bent CH3, just above and just below the plane of its
        # hydrogens: a hand taken from atom 1 changes there.
        bent = [[2.0 * math.cos(angle), 2.0 * math.sin(angle), -0.3]
                for angle in (0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0)]
        above, below = _energies(api, surface_id, [
            sum([[2.2, 3.9, height], *bent, [0.0, 0.0, 0.0], [2.9, 5.1, height]], [])
            for height in (-0.3 + 1.0e-6, -0.3 - 1.0e-6)
        ])
        expect(f"{surface_id} with H2 in the plane of CH3", above, below, 1.0e-7)

    # Carbon just before and just past the plane of three hydrogens, for a flat
    # CH3 below H2 and for methane with a straight H-C-H angle.
    flat = [[2.04 * math.cos(angle), 2.04 * math.sin(angle), 0.0]
            for angle in (0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0)]
    straight = [[2.0, 0.0, 0.0], [-2.1, 0.0, 0.0], [0.3, 1.9, 0.6]]
    for surface_id in ("ch5jg2", "ch5jg2001", "ch5jg2008"):
        for shape, plane, first, last in (
            ("flat CH3", flat, [0.0, 0.0, 2.6], [0.0, 0.0, 4.0]),
            ("straight H-C-H", straight, [0.2, -0.7, 1.9], [4.0, 5.0, 6.0]),
        ):
            geometries = []
            for step in (1.0e-6, -1.0e-6):
                carbon = [0.0, 0.3 * step, step]
                atoms = [carbon, *plane, first] if surface_id == "ch5jg2008" else [
                    first, carbon, *plane]
                geometries.append(sum([*atoms, last], []))
            before, past = _energies(api, surface_id, geometries)
            expect(f"{surface_id} {shape} on both sides of the plane",
                   before, past, 1.0e-6)

    if failures:
        raise SystemExit("\n".join(failures))
    print(f"{checks} energies match their references")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
