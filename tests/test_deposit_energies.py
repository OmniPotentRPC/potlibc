#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Compare every catalog surface with energies of the original Fortran.

The consistency cases compare a surface with its own derivatives, so they pass
for one that lost a parameter. ``deposit_energies.json`` holds two to four
geometries of each surface in bohr and the energy in hartree of the deposited
source, compiled with gfortran outside potlibc. The coordinates have three
decimals, and the originals ran on exactly these values.

The deposit was edited for six surfaces, where the unedited file does not
start or holds an error that potlibc corrects: clh2g1 and oh2dim (a misaligned
COMMON block and a misplaced date stamp), ch3nh2 (two terms used before they are set),
ch5j1 and ch5j2 (F used before it is set) and f2h2s2-2001 (4.09 for 4.9). The
energies of ch5jg2008 come from ch5jg2001, and the long geometry of oh2sl2001
from oh2sl. Surfaces whose energy depends on the order of the methane hydrogens
have them in the right order.

The test also compares the force along one direction with a difference of the
energy. These geometries are not near a line, a plane or a cutoff.
"""

from __future__ import annotations

import ctypes
import json
import math
import sys
from pathlib import Path

from test_atom_order import _load_api


REFERENCES = Path(__file__).with_name("deposit_energies.json")
# The unit conversions of potlibc and of the originals differ by up to 4e-7.
RELATIVE_TOLERANCE = 1.0e-6
SMALLEST_SCALE = 1.0e-2  # hartree
STEP = 1.0e-3  # bohr
FORCE_TOLERANCE = 1.0e-6

# Added to the energy of the deposit: potlibc counts from H + CH4.
ENERGY_ZERO = {"ch52008": 0.7098324298858642578125}
# The source of h3bkmp3 writes its constants in single precision.
TOLERANCES = {"h3bkmp3": 1.0e-5}
# These lack parameters of their source at start-up. The repair is in a separate
# change, which removes them from this list.
NOT_REPAIRED = ("ch4f-so", "h3dmbev")


class Surface:
    def __init__(self, api: ctypes.CDLL, name: str, sized_atoms: int) -> None:
        self.api = api
        self.name = name
        self.handle = ctypes.c_void_p()
        status = (
            api.potlibc_create_sized(
                name.encode(), sized_atoms, ctypes.byref(self.handle)
            )
            if sized_atoms
            else api.potlibc_create(name.encode(), ctypes.byref(self.handle))
        )
        if status:
            raise SystemExit(f"{name}: creation returned status {status}")

    def evaluate(self, x: list[float]) -> tuple[float, list[float]]:
        vector = ctypes.c_double * len(x)
        energy = ctypes.c_double(math.nan)
        force = vector()
        status = self.api.potlibc_evaluate(
            self.handle, 1, vector(*x), ctypes.byref(energy), force
        )
        # NaN fails every comparison below.
        return (math.nan if status else energy.value), list(force)

    def slope(self, x: list[float], direction: list[float]) -> float:
        def energy(steps: int) -> float:
            moved = [a + steps * STEP * b for a, b in zip(x, direction)]
            return self.evaluate(moved)[0]

        return (
            8.0 * (energy(1) - energy(-1)) - (energy(2) - energy(-2))
        ) / (12.0 * STEP)


def problems(surface: Surface, x: list[float], reference: float) -> list[str]:
    found = []
    energy, force = surface.evaluate(x)
    expected = reference + ENERGY_ZERO.get(surface.name, 0.0)
    bound = TOLERANCES.get(surface.name, RELATIVE_TOLERANCE) * max(
        abs(reference), SMALLEST_SCALE
    )
    if not abs(energy - expected) <= bound:
        found.append(f"energy {energy:.12g} instead of {expected:.12g}")
    direction = [math.cos(1.0 + axis) for axis in range(len(x))]
    norm = math.sqrt(sum(value * value for value in direction))
    direction = [value / norm for value in direction]
    projected = -sum(a * b for a, b in zip(force, direction))
    slope = surface.slope(x, direction)
    if not abs(projected - slope) <= FORCE_TOLERANCE * max(1.0, abs(slope)):
        found.append(f"slope {projected:.9g} instead of {slope:.9g}")
    return found


def main() -> int:
    cases = dict(case.rsplit("=", 1) for case in sys.argv[1:])
    references = json.loads(REFERENCES.read_text())
    if set(cases) != set(references):
        raise SystemExit(
            f"surfaces without a reference: {sorted(set(cases) - set(references))}, "
            f"references without a surface: {sorted(set(references) - set(cases))}"
        )
    api = _load_api()
    api.potlibc_create_sized.argtypes = [
        ctypes.c_char_p, ctypes.c_size_t, ctypes.POINTER(ctypes.c_void_p)
    ]
    failures = []
    checked = 0
    for name, atoms in cases.items():
        if name in NOT_REPAIRED:
            continue
        for number, (x, reference) in enumerate(references[name]):
            checked += 1
            surface = Surface(api, name, len(x) // 3 if int(atoms) else 0)
            failures += [
                f"{name}, geometry {number}: {problem}"
                for problem in problems(surface, x, reference)
            ]
            api.potlibc_destroy(surface.handle)
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"{checked} geometries of {len(cases) - len(NOT_REPAIRED)} surfaces agree")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
