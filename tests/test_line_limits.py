#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check shapes with atoms in line whose source needs a normal or a torsion.

These sources take a torsion, a normal or an axis from three atoms that can be in
line. The energy then has another limit from each side at some of these shapes,
and one limit at others. The first ones must be refused by every call. The
others must return the limit.
"""

from __future__ import annotations

import ctypes
import itertools
import math
import random

from test_atom_order import _load_api
from test_bend_kinks import NOT_FINITE, Pointer, Surface, Vector
from test_energy_jumps import DISCONTINUOUS, Shape, _moved, _statuses, _turned

# Displacements in bohr, and energies in hartree. Close to a line, rounding of the
# angles moves the energy by up to 3e-9.
STEP = 2.0e-7
SMOOTH = 1.0e-11
JUMP = 1.0e-8
ENERGY_ERROR = 1.0e-10
FAR_STEP = 1.0e-5
FORCE_ERROR = 1.0e-2
RADII = {1: 0.6, 6: 1.4, 7: 1.35, 8: 1.3, 9: 1.2, 16: 1.95, 17: 1.9}

# Atoms in line, the middle one second. The energy jumps at some of them.
ETHANES = "c2h6cl-rev2019 c2h6f-rev2019 c2h6h-rev2019 c2h6o-v2020 c2h6oh-v2020"
CASES = (
    (ETHANES, ((0, 3, 1), (0, 1, 5), (1, 0, 2), (2, 0, 3), (2, 3, 4), (0, 8, 2))),
    ("h2o2", ((0, 1, 2), (0, 2, 1), (1, 3, 2), (0, 1, 3), (1, 0, 3), (0, 3, 2))),
    ("ch3nh2", ((4, 2, 3), (0, 3, 2), (2, 1, 3), (0, 2, 1), (4, 5, 6), (2, 0, 1))),
    ("phoh-aprp", ((0, 6, 12), (0, 1, 7), (1, 0, 6), (1, 2, 3), (7, 0, 9), (8, 5, 12))),
    ("nh3code1 nh3code2", ((0, 1, 2), (0, 3, 1), (1, 2, 3), (1, 0, 2))),
)
# Nitrogen, here at the origin, far from three hydrogens and in line with two. The
# energy can differ in a few degrees around the line only.
FAR_NITROGEN = (
    ("nh3code2", (-14.0, 0.0), (-4.0452, 0.0), (-15.1703, 1.0007)),
    ("nh3code1", (-13.9458, 1.2309), (-16.2939, 0.0), (-12.9356, 0.0)),
    ("nh3code1", (-14.0, 0.0), (-17.6917, 0.0), (-12.8855, 1.1374)),
)
ORIENTATIONS = 12


def _shape(numbers: list[int], triple: tuple[int, ...], draw: random.Random) -> Shape:
    """The atoms of `triple` in line along z, and the others bonded around them."""
    def length(first: int, second: int) -> float:
        return (RADII[numbers[first]] + RADII[numbers[second]]) * draw.uniform(1.0, 1.3)

    first, middle, last = triple
    points = {
        middle: [0.0, 0.0, 0.0],
        first: [0.0, 0.0, length(first, middle)],
        last: [0.0, 0.0, -length(middle, last)],
    }
    while len(points) < len(numbers):
        atom = next(k for k in range(len(numbers)) if k not in points)
        near = draw.choice(list(points))
        side = [draw.gauss(0.0, 1.0) for _ in range(3)]
        scale = length(atom, near) / math.hypot(*side)
        point = [a + scale * b for a, b in zip(points[near], side)]
        if all(
            math.dist(point, other) > 0.95 * (RADII[numbers[atom]] + RADII[numbers[k]])
            for k, other in points.items()
        ):
            points[atom] = point
    return points


def _refused(surface: Surface, x: Vector, spread: float) -> bool:
    """Whether a jump that these energies hardly resolve is refused."""
    return spread > SMOOTH and surface.energy(x)[0] == DISCONTINUOUS


def _check(
    surface: Surface, name: str, x: Vector, draw: random.Random,
) -> tuple[list[str], str]:
    """Compare the results at `x` with those on its sides."""
    limits = []
    for _ in range(4):
        near = _moved(x, STEP, draw)
        far = [2.0 * b - a for a, b in zip(x, near)]
        (status, energy), (far_status, far_energy) = map(surface.energy, (near, far))
        if status or far_status:
            return [f"{name}: no energy {STEP:g} bohr off"], "unclear"
        limits.append(2.0 * energy - far_energy)
    spread = max(limits) - min(limits)
    beside = _moved(x, FAR_STEP, draw)
    status, forces = surface.forces(beside)
    if status:
        return [f"{name}: no force {FAR_STEP:g} bohr off"], "unclear"
    failures = []
    kind = "unclear"
    if spread > JUMP:
        kind = "jumps"
        failures += [
            f"{name}: {call} has status {value}, the energy jumps by {spread:.1e}"
            for call, value in _statuses(surface, x, [1.0] * len(x)).items()
            if value != DISCONTINUOUS
        ]
    elif spread < ENERGY_ERROR and not _refused(surface, x, spread):
        kind = "limits"
        status, energy = surface.energy(x)
        if status or abs(energy - limits[0]) > JUMP:
            failures.append(f"{name}: status {status}, {energy} and not {limits[0]}")
        status, limit_forces = surface.forces(x)
        error = max(abs(a - b) for a, b in zip(forces, limit_forces))
        if status not in (0, NOT_FINITE) or status == 0 and error > FORCE_ERROR:
            failures.append(f"{name}: status {status}, force off by {error:.1e}")
    # The refused calls must leave nothing behind.
    if surface.forces(beside) != (0, forces):
        failures.append(f"{name}: another force after a refused call")
    return failures, kind


def _check_far_nitrogen(api: ctypes.CDLL) -> list[str]:
    """Each orientation of these shapes must be refused."""
    failures = []
    for index, (surface_id, *hydrogens) in enumerate(FAR_NITROGEN):
        surface = Surface(api, surface_id)
        draw = random.Random(index)
        points = {0: [0.0, 0.0, 0.0]}
        points.update({k: [*xy, 0.0] for k, xy in enumerate(hydrogens, 1)})
        refused = sum(
            surface.energy(_turned(points, draw if turn else None))[0] == DISCONTINUOUS
            for turn in range(ORIENTATIONS)
        )
        surface.close()
        if refused < ORIENTATIONS:
            failures.append(
                f"{surface_id}, far shape {index}: refused in {refused} of "
                f"{ORIENTATIONS} orientations")
    return failures


def main() -> int:
    api = _load_api()
    vector = [ctypes.c_void_p, ctypes.c_size_t, Pointer, Pointer, Pointer]
    api.potlibc_energy_directional_derivative.argtypes = vector
    api.potlibc_hessian_vector_product.argtypes = vector
    totals = {"jumps": 0, "limits": 0, "unclear": 0}
    failures = _check_far_nitrogen(api)
    for names, triples in CASES:
        for surface_id in names.split():
            surface = Surface(api, surface_id)
            counts = dict.fromkeys(totals, 0)
            for triple, turn in itertools.product(triples, range(4)):
                draw = random.Random(f"{surface_id}{triple}{turn}")
                points = _shape(surface.numbers, triple, draw)
                x = _turned(points, draw if turn else None)
                name = f"{surface_id}, atoms {triple} in line, shape {turn}"
                found, kind = _check(surface, name, x, draw)
                failures += found
                counts[kind] += 1
            surface.close()
            if min(counts["jumps"], counts["limits"]) < 4:
                failures.append(f"{surface_id}: only {counts}")
            for kind, count in counts.items():
                totals[kind] += count
    for failure in failures:
        print(failure)
    print(
        f"{totals['jumps']} jumps, {totals['limits']} limits and "
        f"{totals['unclear']} unclear shapes, {len(failures)} failures"
    )
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
