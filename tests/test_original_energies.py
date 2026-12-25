#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Compare surfaces with parameters set at start-up with the original Fortran.

A parameter that never reaches a surface leaves its forces consistent with its
energy, so only an energy from outside the library shows the loss. The energies
come from the unedited deposit, compiled with gfortran. The exceptions are
oh2dim, whose deposit loses its energy zero to a misplaced date stamp that was
removed for this, h3dmbev, which compiles only with its IMPLICIT statement moved
from column 6 to 7, and the N4 surface, whose authors ship them with the source.
"""

from __future__ import annotations

import ctypes
import math

from test_atom_order import _load_api


BOHR = 0.529177210903  # Angstrom
EV_PER_HARTREE = 27.211386245988

# The distances of atoms 1-2, 2-3 and 1-3 in bohr
FAR, NEAR = (20.0, 2.0, 22.0), (1.7, 2.1, 2.9)
TRIATOMIC = {
    "oh2m2ap": {FAR: 0.03112210820662, NEAR: 0.07997056365172},
    "oh2m2adp": {FAR: 0.03112210820662, NEAR: 0.07009607592474},
    "oh2m3a": {FAR: 0.03112210820662, NEAR: 0.07081440198838},
    "oh2m3n": {FAR: 0.03112210820662, NEAR: 0.07309188932292},
    "oh2pol": {FAR: 0.03176879470385, NEAR: 0.04642220456301},
    "oh2dim": {FAR: 0.03677881182153, NEAR: 0.05355840750542},
    "clh2dims": {
        (20.0, 1.4, 21.4): 0.00000039838721,
        (2.6, 1.9, 4.4): 0.01083535244020,
        (2.7, 2.2, 3.6): 0.02973716551280,
    },
    "h3dmbev": {
        (1.4, 2.1, 2.6): 0.03727770362116,
        (1.6, 2.0, 3.5): 0.01595770740673,
        (1.757, 1.757, 3.514): 0.01537761546788,
    },
}
# Coordinates in bohr, in the order H C H H H F, and energies in hartree. The
# two surfaces read files of the same name from two archives. The hydrogens are in
# a right-handed order, because potlibc corrects the deposit for the other one.
FLUORINE_ATTACK = [
    0.15, -0.10, 2.55, 0.0, 0.0, 0.0, -1.02, 1.70, -0.60,
    1.95, 0.12, -0.65, -0.95, -1.62, -0.80, 0.30, -0.20, 4.45,
]
CH4F = {"ch4f-so": -0.73292685839817, "ch4f-noso": -0.73393637557550}
# Coordinates in Angstrom, in the order H H H Cl, and energies in eV
H3CL = [
    ([0, 0, 0, 0.9, 0, 0.1, 2.2, 0.3, 0, 3.6, 0.5, 0.4], 0.954136308845),
    ([0, 0, 0, 0.75, 0, 0, 3.6, 0.4, 0, 4.8, 0.9, 0.2], 0.026973636453),
    ([0, 0.1, 0, 1.2, 0, 0.5, -0.6, 1.3, 0, 0.7, 1.5, 1.1], 4.538490365344),
]
# Coordinates in bohr, in the order C H H H H, and energies in hartree
METHANE = [
    ([0, 0, 0, 1.19, 1.19, 1.19, 1.19, -1.19, -1.19,
      -1.19, 1.19, -1.19, -1.19, -1.19, 1.19], 0.00000729466208),
    ([0.1, 0, 0, 1.3, 1.1, 1.2, 1.1, -1.3, -1.1,
      -1.2, 1.25, -1.0, -1.3, -1.1, 1.4], 0.00907072674355),
]
# Test geometries 1 and 15 of the authors' example, in bohr and hartree
N4 = [
    ([0.0, 0.0, 0.3798349510, 0.0, 0.0, 2.4547542358,
      1.0393493685, 0.0, -1.4172945934, -1.0393493685, 0.0, -1.4172945934],
     -217.7597010808),
    ([1.0374596424, 0.0, 1.4172945934, -1.0374596424, 0.0, 1.4172945934,
      0.0, 1.8897261246, -1.4172945934, 0.0, -1.8897261246, -1.4172945934],
     -217.8806982187),
]


def _triatomic(first: float, second: float, third: float) -> list[float]:
    along = (first**2 + third**2 - second**2) / (2 * first)
    across = math.sqrt(max(third**2 - along**2, 0.0))
    return [0.0, 0.0, 0.0, first, 0.0, 0.0, along, across, 0.0]


def main() -> int:
    api = _load_api()
    cases = {
        surface_id: [(_triatomic(*r), energy, 1.0e-12)
                     for r, energy in energies.items()]
        for surface_id, energies in TRIATOMIC.items()
    }
    for surface_id, energy in CH4F.items():
        cases[surface_id] = [(FLUORINE_ATTACK, energy, 1.0e-12)]
    cases["ch4t8"] = [(x, energy, 1.0e-12) for x, energy in METHANE]
    cases["pes-h3cl"] = [
        ([value / BOHR for value in x], energy / EV_PER_HARTREE, 1.0e-12)
        for x, energy in H3CL
    ]
    cases["n4pes-l-imls-g2-v1"] = [(x, energy, 1.0e-9) for x, energy in N4]

    failures = []
    for surface_id, references in cases.items():
        handle = ctypes.c_void_p()
        status = api.potlibc_create(surface_id.encode(), ctypes.byref(handle))
        if status:
            failures.append(f"{surface_id}: creation returned status {status}")
            continue
        for x, reference, bound in references:
            array = ctypes.c_double * len(x)
            energy = ctypes.c_double()
            status = api.potlibc_evaluate(
                handle, 1, array(*x), ctypes.byref(energy), array()
            )
            if status or not abs(energy.value - reference) <= bound:
                failures.append(
                    f"{surface_id}: status {status}, energy {energy.value:.14g} "
                    f"instead of {reference:.14g}"
                )
        api.potlibc_destroy(handle)
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"{len(cases)} surfaces return the energies of the original Fortran")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
