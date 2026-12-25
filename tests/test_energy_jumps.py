#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check the shapes where a plane or a torsion that sets the energy is missing.

The out-of-plane bend of methane needs the plane of three hydrogens. C2H7 has a
point on its C-C bond in place of one of them, and also needs the torsion about
that bond. With the three points of a plane in line, or with a hydrogen in line
with both carbons, there is none, and the energy has another limit from each
side. Every call must then be refused. Where the energies of all
sides agree, the energy must be returned.
"""

from __future__ import annotations

import ctypes
import itertools
import math
import random

from test_atom_order import _load_api
from test_bend_kinks import BOND_LENGTHS, NOT_FINITE, Pointer, Surface

Vector = list[float]
Shape = dict[int, Vector]

METHANES = """
ch4br ch4cl ch4cl2001 ch4cl2005 ch4cn-2016 ch4f-noso ch4f-so ch4f2006 ch4o-2014
ch4o00 ch4o01-2001 ch4o95-2001 ch4o98 ch4o98-2001 ch4oh ch4oh2001 ch4oh2014
ch52008 ch5j1 ch5j2 ch5jg2 ch5jg2001 ch5jg2001x ch5jg2008 ch5jg2008x ch5jg2x
ch5jgx ch5jj ch5jj2 ch5jj2001 geh4oh-2014 geh5 geh5-2001 nh4 nh42001 nich4
sih4cl sih5-1-2001 sih5-2 sih5-2-2001
""".split()
ETHYLS = ("c2h7", "c2h7pot5")
# These swap two hydrogens by the hand of three C-H bonds. Where these lie in one
# plane, as with carbon in line with two of them, that alone changes the energy.
HANDED = ("ch5jg2", "ch5jg2001", "ch5jg2008")
# The bend of C2H7 is that of the methyl group of atoms 5 to 8. The third point of
# its planes is on the C-C bond, at this part of the way to the other carbon.
BOND_POINT = 0.717183061
DISCONTINUOUS = 18
# Displacements that show the limits of the energy. They are outside the refused
# range and too short to change the energy otherwise.
NEAR = 1.0e-9
JUMP = 1.0e-6
SMOOTH = 1.0e-7
# These distances from the line must work. The first is still inside the refused
# range of a kink, where a straight bend has an energy but no force.
BESIDE = (1.0e-8, 1.0e-5, 1.0e-3)
KINK_WIDTH = 1.0e-7


def _turned(points: Shape, draw: random.Random | None) -> Vector:
    """The coordinates, turned at random unless `draw` is None."""
    count = len(points)
    if draw is None:
        return [value for atom in range(count) for value in points[atom]]
    w, x, y, z = (draw.gauss(0.0, 1.0) for _ in range(4))
    scale = 2.0 / (w * w + x * x + y * y + z * z)
    rows = (
        (1 - scale * (y * y + z * z), scale * (x * y - z * w), scale * (x * z + y * w)),
        (scale * (x * y + z * w), 1 - scale * (x * x + z * z), scale * (y * z - x * w)),
        (scale * (x * z - y * w), scale * (y * z + x * w), 1 - scale * (x * x + y * y)),
    )
    return [
        sum(a * b for a, b in zip(row, points[atom]))
        for atom in range(count) for row in rows
    ]


def _fill(points: Shape, count: int, draw: random.Random) -> Shape:
    """Place the other atoms around those of `points`."""
    box = 4.0
    while len(points) < count:
        atom = next(k for k in range(count) if k not in points)
        point = [draw.uniform(-box, box) for _ in range(3)]
        if all(math.dist(point, other) > 1.6 for other in points.values()):
            points[atom] = point
        box += 0.01
    return points


def _beside(numbers: list[int], triple: tuple[int, ...], draw: random.Random) -> Shape:
    """Three hydrogens in line along z, with the central atom beside them."""
    center = next(k for k, z in enumerate(numbers) if z in BOND_LENGTHS)
    bond = BOND_LENGTHS[numbers[center]]
    first, middle, last = triple
    return _fill({
        middle: [0.0, 0.0, 0.0],
        first: [0.0, 0.0, draw.uniform(1.6, 2.4)],
        last: [0.0, 0.0, -draw.uniform(1.6, 2.4)],
        center: [bond * draw.uniform(0.7, 1.0), 0.0, 0.2],
    }, len(numbers), draw)


def _through(numbers: list[int], triple: tuple[int, ...], draw: random.Random) -> Shape:
    """Three hydrogens in line along z, and the central atom between them."""
    center = next(k for k, z in enumerate(numbers) if z in BOND_LENGTHS)
    bond = BOND_LENGTHS[numbers[center]]
    first, middle, last = triple
    return _fill({
        center: [0.0, 0.0, 0.0],
        middle: [0.0, 0.0, bond],
        first: [0.0, 0.0, 2.0 * bond],
        last: [0.0, 0.0, -1.03 * bond],
    }, len(numbers), draw)


def _ethyl(numbers: list[int], triple: tuple[int, ...], draw: random.Random) -> Shape:
    """A hydrogen and both carbons in line along z, in the order of `triple`."""
    first, middle, last = triple
    lengths = [
        2.06 if 1 in (numbers[k], numbers[middle]) else 2.9 for k in (first, last)
    ]
    return _fill({
        middle: [0.0, 0.0, 0.0],
        first: [0.0, 0.0, lengths[0]],
        last: [0.0, 0.0, -lengths[1]],
    }, len(numbers), draw)


def _bond_point(count: int, pair: tuple[int, ...], draw: random.Random) -> Shape:
    """Two hydrogens of atom 4 in line with the point on the C-C bond."""
    carbon = [draw.uniform(1.0, 1.8), 0.0, 0.2]
    return _fill({
        pair[0]: [0.0, 0.0, draw.uniform(1.6, 2.4)],
        pair[1]: [0.0, 0.0, -draw.uniform(1.6, 2.4)],
        4: carbon,
        0: [value * (BOND_POINT - 1.0) / BOND_POINT for value in carbon],
    }, count, draw)


def _moved(x: Vector, step: float, draw: random.Random) -> Vector:
    """Move each atom by `step` in a random direction."""
    moved = []
    for atom in range(len(x) // 3):
        side = [draw.gauss(0.0, 1.0) for _ in range(3)]
        norm = math.sqrt(sum(value * value for value in side))
        moved += [
            a + step * b / norm for a, b in zip(x[3 * atom : 3 * atom + 3], side)
        ]
    return moved


def _statuses(surface: Surface, x: Vector, direction: Vector) -> dict[str, int]:
    statuses = {
        "energy": surface.energy(x)[0],
        "force": surface.forces(x)[0],
        "slope": surface.slope(x, direction)[0],
        "Hessian product": surface.product(x, direction)[0],
    }
    return statuses


def _check(
    surface: Surface, name: str, x: Vector, draw: random.Random,
    counts: dict[str, int],
) -> tuple[list[str], bool]:
    """Compare the statuses at `x` with the energies on its sides."""
    around = [surface.energy(_moved(x, NEAR, draw)) for _ in range(4)]
    if any(status for status, _ in around):
        return [f"{name}: no energy {NEAR:g} bohr off"], False
    energies = [energy for _, energy in around]
    spread = max(energies) - min(energies)
    direction = [draw.gauss(0.0, 1.0) for _ in x]
    status, energy = surface.energy(x)
    failures = []
    if spread > JUMP:
        counts["jumps"] += 1
        statuses = _statuses(surface, x, direction)
        if name.startswith("ch52008"):
            statuses["jet"] = surface.jet_status(x, direction)
        failures += [
            f"{name}: {call} has status {value}, the energy jumps by {spread:.1e}"
            for call, value in statuses.items() if value != DISCONTINUOUS
        ]
    elif spread < SMOOTH and status != DISCONTINUOUS:
        # A term of a distant hydrogen can jump by less than SMOOTH.
        counts["limits"] += 1
        if status or not abs(energy - energies[0]) < SMOOTH:
            failures.append(
                f"{name}: status {status}, energy {energy} and not {energies[0]}"
            )
    for step in BESIDE:
        beside = _moved(x, step, draw)
        # The refused call must leave nothing behind.
        first = surface.energy(beside)
        surface.energy(x)
        if first[0] or surface.energy(beside) != first:
            failures.append(f"{name}: no energy {step:g} bohr off")
        if step > KINK_WIDTH and surface.forces(beside)[0]:
            failures.append(f"{name}: no force {step:g} bohr off")
    return failures, spread > JUMP


def _check_methane(
    surface: Surface, surface_id: str, counts: dict[str, int]
) -> list[str]:
    failures = []
    hydrogens = [k for k, z in enumerate(surface.numbers) if z == 1]
    triples = list(itertools.combinations(hydrogens, 3))
    # One call of nich4 sums over the nickel atoms and takes 0.1 s.
    shapes = 1 if surface_id == "nich4" else 3
    jumps = 0
    for triple, turn in itertools.product(triples, range(shapes)):
        draw = random.Random(f"{surface_id}{triple}{turn}")
        order = tuple(draw.sample(triple, 3))
        turned = None if turn == 0 and surface_id != "nich4" else draw
        x = _turned(_beside(surface.numbers, order, draw), turned)
        name = f"{surface_id}, atoms {order} in line, shape {turn}"
        found, jump = _check(surface, name, x, draw, counts)
        failures += found
        jumps += jump
        if surface_id == "nich4" or surface_id in HANDED:
            continue
        x = _turned(_through(surface.numbers, order, draw), turned)
        name += ", through the center"
        found, jump = _check(surface, name, x, draw, counts)
        failures += found
        if jump or surface.energy(x)[0]:
            failures.append(f"{name}: no energy")
        elif surface.forces(x)[0] not in (0, NOT_FINITE):
            failures.append(f"{name}: force has status {surface.forces(x)[0]}")
    if not jumps:
        failures.append(f"{surface_id}: no energy jumps")
    return failures


def _check_ethyl(
    surface: Surface, surface_id: str, counts: dict[str, int]
) -> list[str]:
    failures = []
    carbons = [k for k, z in enumerate(surface.numbers) if z == 6]
    hydrogens = [k for k, z in enumerate(surface.numbers) if z == 1]
    triples = [
        order for hydrogen in hydrogens[:-1]
        for order in (
            (hydrogen, *carbons), (*carbons, hydrogen),
            (carbons[0], hydrogen, carbons[1]),
        )
    ]
    jumps = 0
    for triple, turn in itertools.product(triples, range(3)):
        draw = random.Random(f"{surface_id}{triple}{turn}")
        turned = None if turn == 0 else draw
        x = _turned(_ethyl(surface.numbers, triple, draw), turned)
        name = f"{surface_id}, atoms {triple} in line, shape {turn}"
        found, jump = _check(surface, name, x, draw, counts)
        failures += found
        jumps += jump
    if jumps < len(triples):
        failures.append(f"{surface_id}: only {jumps} jumps")
    jumps = 0
    for pair, turn in itertools.product(itertools.combinations((5, 6, 7), 2), range(3)):
        draw = random.Random(f"{surface_id}{pair}{turn}")
        x = _turned(
            _bond_point(len(surface.numbers), pair, draw), draw if turn else None
        )
        name = f"{surface_id}, atoms {pair} in line with the C-C bond, shape {turn}"
        found, jump = _check(surface, name, x, draw, counts)
        failures += found
        jumps += jump
    if jumps < 9:
        failures.append(f"{surface_id}: only {jumps} jumps at the C-C bond")
    return failures


def main() -> int:
    api = _load_api()
    vector = [ctypes.c_void_p, ctypes.c_size_t, Pointer, Pointer, Pointer]
    api.potlibc_energy_directional_derivative.argtypes = vector
    api.potlibc_hessian_vector_product.argtypes = vector
    api.potlibc_gradient_jet.argtypes = [
        ctypes.c_void_p, ctypes.c_size_t, ctypes.c_size_t, Pointer, Pointer,
        Pointer, ctypes.c_void_p,
    ]
    counts = {"jumps": 0, "limits": 0}
    failures = []
    for surface_id in (*METHANES, *ETHYLS):
        surface = Surface(api, surface_id)
        check = _check_ethyl if surface_id in ETHYLS else _check_methane
        failures += check(surface, surface_id, counts)
        surface.close()
    for failure in failures:
        print(failure)
    print(
        f"{counts['jumps']} jumps and {counts['limits']} limits on "
        f"{len(METHANES) + len(ETHYLS)} surfaces, {len(failures)} failures"
    )
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
