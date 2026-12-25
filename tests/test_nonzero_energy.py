#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check that every surface in the catalog computes an energy.

An adapter that passes the geometry in the wrong common block, or reads the
result from the wrong one, returns zero with a success status. Its forces and
Hessian-vector products are then zero as well, so the consistency checks agree
with each other and pass. This test asks each surface for the energy of several
clusters and fails when no energy differs from zero, or when none differs from
the others. Each surface runs in its own process, so that one that crashes or
ends the process fails alone.
"""

from __future__ import annotations

import ctypes
import json
import math
import os
import sys

from test_atom_order import ROOT, PotlibcMetadata, _load_api


BOHR = 0.529177210903  # Angstrom
SPACINGS = (1.5, 1.9, 2.4, 3.0, 4.0, 5.5)
SMALLEST_ENERGY = 1.0e-8


def _cluster(atoms: int, spacing: float) -> list[float]:
    """Atoms on the corners of stacked cubes, moved slightly off symmetry."""
    coordinates = []
    for atom in range(atoms):
        corner = (atom & 1, atom >> 1 & 1, (atom >> 2 & 1) + 2 * (atom // 8))
        coordinates += [
            spacing * (corner[axis] + 0.07 * math.sin(5.0 * atom + axis + 1.0))
            for axis in range(3)
        ]
    return coordinates


def _water_and_fluorine(distance: float) -> list[float]:
    """H, H, F and O with the fluorine this many Angstrom below the water."""
    atoms = [
        (0.757, 0.586, 0.0), (-0.757, 0.586, 0.0),
        (0.1, -0.9 * distance, -0.4 * distance), (0.0, 0.0, 0.0),
    ]
    return [value / BOHR for atom in atoms for value in atom]


def _geometries(surface_id: str, atoms: int) -> list[list[float]]:
    if surface_id in {"fh2o-pipnn", "soc-fh2o-nn"}:
        # The fit returns a constant for anything but a water-like molecule.
        return [_water_and_fluorine(spacing) for spacing in SPACINGS]
    return [_cluster(atoms, spacing) for spacing in SPACINGS]


def _energies(api: ctypes.CDLL, surface_id: str, sized_atoms: int, output) -> None:
    handle = ctypes.c_void_p()
    if sized_atoms:
        status = api.potlibc_create_sized(
            surface_id.encode(), sized_atoms, ctypes.byref(handle)
        )
    else:
        status = api.potlibc_create(surface_id.encode(), ctypes.byref(handle))
    metadata = PotlibcMetadata()
    if status != 0 or api.potlibc_get_metadata(handle, ctypes.byref(metadata)):
        return
    size = 3 * metadata.atom_count
    for geometry in _geometries(surface_id, metadata.atom_count):
        x = (ctypes.c_double * size)(*geometry)
        energy = ctypes.c_double()
        force = (ctypes.c_double * size)()
        status = api.potlibc_evaluate(handle, 1, x, ctypes.byref(energy), force)
        if status == 0 and math.isfinite(energy.value):
            print(repr(energy.value), file=output, flush=True)


def _isolated_energies(
    api: ctypes.CDLL, surface_id: str, sized_atoms: int
) -> list[float]:
    """Energies of the clusters that ran before the surface ended, if it did."""
    reader, writer = os.pipe()
    child = os.fork()
    if child == 0:
        os.close(reader)
        with os.fdopen(writer, "w") as output:
            _energies(api, surface_id, sized_atoms, output)
        os._exit(0)
    os.close(writer)
    with os.fdopen(reader) as results:
        energies = [float(line) for line in results]
    os.waitpid(child, 0)
    return energies


def _problem(energies: list[float]) -> str | None:
    if len(energies) < 2:
        return f"only {len(energies)} of {len(SPACINGS)} clusters have an energy"
    if max(abs(energy) for energy in energies) < SMALLEST_ENERGY:
        return "the energy is zero at every geometry"
    if max(energies) - min(energies) < SMALLEST_ENERGY:
        return f"the energy is {energies[0]:g} at every geometry"
    return None


def main() -> int:
    cases = dict(case.rsplit("=", 1) for case in sys.argv[1:])
    records = json.loads((ROOT / "data" / "surfaces.json").read_text())
    missing = {record["id"] for record in records["surfaces"]} - set(cases)
    if missing:
        raise SystemExit(f"surfaces without a test case: {sorted(missing)}")
    api = _load_api()
    api.potlibc_create_sized.argtypes = [
        ctypes.c_char_p, ctypes.c_size_t, ctypes.POINTER(ctypes.c_void_p)
    ]
    failures = []
    for surface_id, atoms in cases.items():
        # Named before it runs, so that a hang shows its surface.
        print(surface_id, end=": ", flush=True)
        energies = _isolated_energies(api, surface_id, int(atoms))
        print(*(f"{energy:.6g}" for energy in energies), flush=True)
        problem = _problem(energies)
        if problem is not None:
            failures.append(f"{surface_id}: {problem}")
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"{len(cases)} surfaces return an energy that follows the geometry")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
