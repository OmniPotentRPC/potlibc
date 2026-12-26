#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check phenol, thiophenol and thioanisole where a torsion of the ring is 180 degrees.

The coupling of the electronic states takes the torsions of the ring as numbers,
and 180 degrees is also -180. Where the two give different energies, every call
must be refused, however the molecule is turned. Where they give one energy, as
in a flat molecule, it must be returned with its forces.
"""

from __future__ import annotations

import ctypes
import math
import random

from test_atom_order import _load_api
from test_bend_kinks import Pointer, Surface, Vector
from test_energy_jumps import DISCONTINUOUS, _moved, _statuses, _turned
from test_torsions import BOHR, _attach, _phenol, _thioanisole

# One call of these surfaces takes up to a second.
ORIENTATIONS = 2
# Displacements in bohr, and energies in hartree.
STEP = 1.0e-9
BESIDE = 1.0e-5
JUMP = 2.0e-8
SAME_FORCE = 1.0e-3
SURFACES = {
    "phsh-aprp": _phenol(1.77, 96.0, 1.34),
    # The two energies differ by less than 1e-8 at the bond length of 0.963.
    "phoh-aprp": _phenol(1.37, 109.0, 1.3),
    **{f"phsch3-{name}": _thioanisole for name in (
        "aprp", "ia", "ii", "iii", "s-1-8", "s-2-0", "s-2-2", "s-2-5")},
}
TWIST = 0.6


def _half_turns(atoms: list[Vector], first: int, count: int) -> list[Vector]:
    """Turn `count` torsions of the ring, from atom `first` on, to 180 degrees."""
    atoms = list(atoms)
    for torsion in range(count):
        a, b, c, d = ((first + torsion + k) % 6 for k in range(4))
        side, length = math.dist(atoms[b], atoms[d]), math.dist(atoms[c], atoms[d])
        bond = math.dist(atoms[b], atoms[c])
        cosine = (bond**2 + length**2 - side**2) / (2.0 * bond * length)
        atoms[d] = _attach(
            atoms[a], atoms[b], atoms[c], length, math.degrees(math.acos(cosine)),
            math.pi)
    return atoms


def _sides(atoms: list[Vector], last: int) -> list[Vector]:
    """Move atom `last` off the plane of the three before it, to both sides."""
    a, b, c, d = (atoms[(last - k) % 6] for k in (3, 2, 1, 0))
    u, v = ([q - p for p, q in zip(b, end)] for end in (a, c))
    normal = [u[k - 2] * v[k - 1] - u[k - 1] * v[k - 2] for k in range(3)]
    scale = STEP * BOHR / math.hypot(*normal)
    return [
        _bohr([
            tuple(p + sign * scale * n for p, n in zip(atom, normal))
            if index == last else atom for index, atom in enumerate(atoms)
        ], None)
        for sign in (-1.0, 1.0)
    ]


def _bohr(atoms: list[Vector], draw: random.Random | None) -> Vector:
    points = {k: [value / BOHR for value in atom] for k, atom in enumerate(atoms)}
    return _turned(points, draw)


def _check_jump(surface: Surface, name: str, atoms: list[Vector],
                last: int, draw: random.Random) -> list[str]:
    beside = [surface.energy(x) for x in _sides(atoms, last)]
    if any(status for status, _ in beside):
        return [f"{name}: no energy {STEP:g} bohr off"]
    spread = abs(beside[0][1] - beside[1][1])
    if spread < JUMP:
        return [f"{name}: the energy changes by only {spread:.1e}"]
    failures = []
    for turn in range(ORIENTATIONS):
        x = _bohr(atoms, draw if turn else None)
        failures += [
            f"{name}, turn {turn}: {call} has status {status}, "
            f"the energy jumps by {spread:.1e}"
            for call, status in _statuses(surface, x, [1.0] * len(x)).items()
            if status != DISCONTINUOUS
        ]
    return failures


def _check_flat(surface: Surface, name: str, atoms: list[Vector],
                draw: random.Random) -> list[str]:
    energies = []
    for turn in range(ORIENTATIONS):
        x = _bohr(atoms, draw if turn else None)
        status, energy = surface.energy(x)
        force_status, forces = surface.forces(x)
        next_status, expected = surface.forces(_moved(x, BESIDE, draw))
        if status or force_status or next_status:
            return [f"{name}: status {status}, {force_status}, {next_status}"]
        error = max(abs(a - b) for a, b in zip(forces, expected))
        if error > SAME_FORCE:
            return [f"{name}: a force is off by {error:.1e}"]
        energies.append(energy)
    spread = max(energies) - min(energies)
    return [f"{name}: a turn changes the energy by {spread}"] if spread > 1e-11 else []


def main() -> int:
    api = _load_api()
    vector = [ctypes.c_void_p, ctypes.c_size_t, Pointer, Pointer, Pointer]
    api.potlibc_energy_directional_derivative.argtypes = vector
    api.potlibc_hessian_vector_product.argtypes = vector
    failures = []
    for index, (surface_id, molecule) in enumerate(SURFACES.items()):
        surface = Surface(api, surface_id)
        draw = random.Random(surface_id)
        failures += _check_flat(surface, f"{surface_id}, flat", molecule(0.0), draw)
        # Two turns in one shape have more than two sides.
        for count in (1, 2) if index < 2 else (1 + index % 2,):
            first = (index + 3 * count) % 6
            atoms = [
                tuple(value + draw.gauss(0.0, 0.05) for value in atom)
                for atom in molecule(TWIST)
            ]
            name = f"{surface_id}, {count} half turns from ring atom {first + 1}"
            failures += _check_jump(
                surface, name, _half_turns(atoms, first, count),
                (first + 3) % 6, draw)
        surface.close()
    for failure in failures:
        print(failure)
    print(f"{len(SURFACES)} surfaces, {len(failures)} failures")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
