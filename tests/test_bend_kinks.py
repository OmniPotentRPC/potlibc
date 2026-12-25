#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check the derivatives of bend energies where three atoms are in line.

These surfaces take an angle from an inverse cosine. Where the slope of the
bend energy is not zero at a straight angle, the energy has a kink and no force
exists. The force, the products, and the jet must then be refused, the energy
must still be returned, and shapes next to the kink must work. The tilt of a
bond from a plane has such a kink where the bond lies in the plane, unless the
bond rests there.
"""

from __future__ import annotations

import ctypes
import itertools
import math
import random

from test_atom_order import PotlibcMetadata, _load_api


Vector = list[float]
Pointer = ctypes.POINTER(ctypes.c_double)

SURFACES = """
c2h6cl-rev2019 c2h6f-rev2019 c2h6h-rev2019 c2h6o-v2020 c2h6oh-v2020 c2h7
c2h7pot5 ch4br ch4cl ch4cl2001 ch4cl2005 ch4cn-2016 ch4f-noso ch4f-so ch4f2006
ch4o-2014 ch4o00 ch4o01-2001 ch4o95-2001 ch4o98 ch4o98-2001 ch4oh ch4oh2001
ch4oh2014 ch52008 ch5j1 ch5j2 ch5jg2 ch5jg2001 ch5jg2001x ch5jg2008 ch5jg2008x
ch5jg2x ch5jgx ch5jj ch5jj2 ch5jj2001 clnh3-2012 geh4oh-2014 geh5 geh5-2001
nh3cn nh3oh-2013 nh4 nh42001 nh42009 nich4 sih4cl sih5-1-2001 sih5-2
sih5-2-2001
""".split()
BOND_LENGTHS = {6: 2.06, 7: 1.91, 14: 2.8, 32: 2.88}
AXES = ((0.0, 0.0, 1.0), (1.0, 2.0, 3.0), (-3.0, 1.0, 0.5))
NOT_FINITE = 9
STEP = 1.0e-3
# The kinks of the bends are 0.2 to 0.4 hartree/rad where the bonds are short.
CLEAR_KINK = 1.0e-2
# An energy shows no kink below this.
NO_KINK = 1.0e-9
# The largest turn is a small part of the width of any reaction path.
SMALL_TURNS = (1.0e-7, -1.0e-7, 1.0e-6, 1.0e-4)

# Atoms in line, the middle one second. The other bends of these surfaces, and
# in the last two rows a carbon that lies in the plane of three other atoms.
TRIPLES = (
    (("ch4oh", "ch4oh2001", "ch4oh2014", "geh4oh-2014"),
     ((5, 0, 6), (5, 4, 6), (2, 5, 6), (0, 5, 6))),
    (("nh3oh-2013",), ((4, 3, 5), (4, 0, 5), (0, 4, 5), (2, 4, 5))),
    (("c2h6cl-rev2019", "c2h6o-v2020", "c2h6oh-v2020"),
     ((0, 2, 4), (2, 0, 3), (6, 1, 7))),
    (("c2h7",), ((0, 6, 5), (0, 1, 2))),
    (("c2h7pot5",), ((0, 7, 6), (5, 0, 6))),
)
# The plane of the three hydrogens of XH3 is such a plane too. The atoms are X,
# those hydrogens, then the others from the nearest to the farthest.
FLAT_GROUPS = {
    **{surface_id: (1, 0, 2, 3, 4, 5) for surface_id in """
    ch4br ch4cl ch4cl2001 ch4cl2005 ch4f-noso ch4f-so ch4f2006 ch4o-2014 ch4o00
    ch4o01-2001 ch4o95-2001 ch4o98 ch4o98-2001 ch52008 ch5jj ch5jj2 ch5jj2001
    geh5 geh5-2001 sih4cl sih5-1-2001 sih5-2 sih5-2-2001
    """.split()},
    **{surface_id: (1, 0, 2, 3, 4, 5, 6) for surface_id in
       ("ch4cn-2016", "ch4oh", "ch4oh2001", "ch4oh2014", "geh4oh-2014")},
    "nh4": (1, 0, 2, 3, 4), "nh42001": (1, 0, 2, 3, 4),
    "ch5j1": (4, 1, 2, 3, 0, 5), "ch5j2": (4, 1, 2, 3, 0, 5),
    "ch5jg2": (1, 2, 3, 4, 0, 5), "ch5jg2001": (1, 2, 3, 4, 0, 5),
    "ch5jg2008": (0, 1, 2, 3, 4, 5),
}
# These have no kink there: the bond rests in the plane while the other atoms
# are far away, or for NH3 always.
SMOOTH_GROUPS = {
    "ch5j1": (4, 1, 2, 3, 0, 5), "ch5j2": (4, 1, 2, 3, 0, 5),
    "nh3cn": (1, 0, 2, 3, 4, 5), "nh3oh-2013": (1, 0, 2, 3, 4, 5),
    "nh42009": (1, 0, 2, 3, 4), "clnh3-2012": (1, 0, 2, 3, 4),
}
RADII = {1: 0.6, 6: 1.45, 7: 1.35, 8: 1.3, 17: 1.9, 32: 2.3}

# H, H, H, H, C with hydrogens at the height of the top nickel layer. The
# surface point below carbon is in the plane of three points, and the bond to
# it is normal to that plane. The energies come from the deposited methane.f,
# compiled with -finit-local-zero, with the hand of its bend term corrected. With
# two hydrogens at that height the cosines at the surface point are beyond 1,
# where the surface is smooth.
NICKEL = {
    "all hydrogens": (
        [5.7, 1.692, 0.0, 3.0, 5.0673, 0.0, 1.209666, 1.96635, 0.0,
         4.790334, 1.96635, 0.0, 3.0, 3.0, 0.01], 1.713300958071434, True,
    ),
    "two hydrogens": (
        [5.7, 1.692, 0.0, 3.0, 5.0673, 0.0, 1.209666, 1.96635, 0.7,
         4.790334, 1.96635, -0.5, 3.0, 3.0, 0.3], 1.131992607311190, False,
    ),
    "two hydrogens above carbon": (
        [5.7, 1.692, 0.0, 3.0, 5.0673, 0.0, 1.209666, 1.96635, 0.7,
         4.790334, 1.96635, -0.5, 3.0, 3.0, -0.3], 1.421057313818280, False,
    ),
}


def _dot(left: Vector, right: Vector) -> float:
    return sum(a * b for a, b in zip(left, right))


class Surface:
    def __init__(self, api: ctypes.CDLL, surface_id: str) -> None:
        self.api = api
        self.handle = ctypes.c_void_p()
        metadata = PotlibcMetadata()
        if api.potlibc_create(surface_id.encode(), ctypes.byref(self.handle)):
            raise RuntimeError(f"{surface_id} was not created")
        api.potlibc_get_metadata(self.handle, ctypes.byref(metadata))
        self.numbers = [
            metadata.atomic_numbers[atom] for atom in range(metadata.atom_count)
        ]
        self.array = ctypes.c_double * (3 * metadata.atom_count)

    def close(self) -> None:
        self.api.potlibc_destroy(self.handle)

    def energy(self, x: Vector) -> tuple[int, float]:
        energy = ctypes.c_double()
        status = self.api.potlibc_evaluate(
            self.handle, 1, self.array(*x), ctypes.byref(energy), None
        )
        return status, energy.value

    def forces(self, x: Vector) -> tuple[int, Vector]:
        energy = ctypes.c_double()
        force = self.array()
        status = self.api.potlibc_evaluate(
            self.handle, 1, self.array(*x), ctypes.byref(energy),
            ctypes.cast(force, Pointer),
        )
        return status, list(force)

    def slope(self, x: Vector, direction: Vector) -> tuple[int, float]:
        slope = ctypes.c_double()
        status = self.api.potlibc_energy_directional_derivative(
            self.handle, 1, self.array(*x), self.array(*direction),
            ctypes.byref(slope),
        )
        return status, slope.value

    def product(self, x: Vector, direction: Vector) -> tuple[int, Vector]:
        product = self.array()
        status = self.api.potlibc_hessian_vector_product(
            self.handle, 1, self.array(*x), self.array(*direction), product
        )
        return status, list(product)

    def jet_status(self, x: Vector, direction: Vector) -> int:
        jet = (ctypes.c_double * (4 * len(x)))()
        info = (ctypes.c_double * 8)()
        return self.api.potlibc_gradient_jet(
            self.handle, 1, 3, self.array(*x), self.array(*direction), jet, info
        )


def _frame(axis: Vector) -> tuple[Vector, Vector, Vector]:
    norm = math.sqrt(_dot(axis, axis))
    along = [value / norm for value in axis]
    side = [0.1, 1.0, 0.3] if abs(along[0]) > 0.9 else [1.0, 0.2, 0.1]
    part = _dot(side, along)
    side = [a - part * b for a, b in zip(side, along)]
    norm = math.sqrt(_dot(side, side))
    side = [value / norm for value in side]
    third = [
        along[(k + 1) % 3] * side[(k + 2) % 3]
        - along[(k + 2) % 3] * side[(k + 1) % 3]
        for k in range(3)
    ]
    return side, third, along


def _straight(
    numbers: list[int], axis: Vector
) -> list[tuple[str, Vector, int, Vector]]:
    """Each pair of hydrogens on opposite sides of the first heavy atom.

    Up to two other hydrogens are bonded to it, and all other atoms are far
    away. Returns a name, the shape, the atom that bends it, and the side.
    """
    frame = _frame(axis)
    center = next(k for k, z in enumerate(numbers) if z in BOND_LENGTHS)
    bond = BOND_LENGTHS[numbers[center]]
    hydrogens = [k for k, z in enumerate(numbers) if z == 1]
    heavy = [k for k, z in enumerate(numbers) if z != 1 and k != center]

    def place(a: float, b: float, c: float) -> Vector:
        return [
            bond * (a * frame[0][k] + b * frame[1][k] + c * frame[2][k])
            for k in range(3)
        ]

    near = (place(0.8, 0.6, 0.15), place(-0.5, 0.85, -0.1))
    far = (
        place(0.4, -1.9, 2.1), place(1.9, -1.2, -1.9), place(-0.3, -2.4, 0.4),
        place(-0.9, -3.0, 1.1), place(1.2, -3.1, -0.8),
    )
    shapes = []
    for first, last in itertools.combinations(hydrogens, 2):
        others = [k for k in hydrogens if k not in (first, last)]
        for bonded in itertools.combinations(others, min(2, len(others))):
            points = {center: [0.0, 0.0, 0.0]}
            points[first] = place(0.0, 0.0, 1.03)
            points[last] = place(0.0, 0.0, -0.98)
            points.update(zip(bonded, near))
            rest = heavy + [k for k in others if k not in bonded]
            points.update(zip(rest, far))
            shapes.append((
                f"H{first + 1}-{center + 1}-H{last + 1}, "
                f"H{'+H'.join(str(k + 1) for k in bonded)} bonded",
                [value for k in range(len(numbers)) for value in points[k]],
                last, frame[0],
            ))
    return shapes


def _bent(x: Vector, atom: int, side: Vector, turn: float) -> Vector:
    """Turn a bond of the atom at the origin towards the side."""
    bond = x[3 * atom : 3 * atom + 3]
    length = math.sqrt(_dot(bond, bond))
    bent = list(x)
    bent[3 * atom : 3 * atom + 3] = [
        a * math.cos(turn) + length * b * math.sin(turn)
        for a, b in zip(bond, side)
    ]
    return bent


def _refused(surface: Surface, x: Vector, direction: Vector) -> list[str]:
    """The derivatives that the surface gives although none exists."""
    statuses = {
        "force": surface.forces(x)[0],
        "slope": surface.slope(x, direction)[0],
        "Hessian product": surface.product(x, direction)[0],
    }
    return [
        f"{name} has status {status}"
        for name, status in statuses.items() if status != NOT_FINITE
    ]


def _check_straight(
    surface: Surface, surface_id: str, counts: dict[str, int]
) -> list[str]:
    failures = []
    clear = 0
    # One call of nich4 sums over the nickel atoms and takes 0.1 s.
    slow = surface_id == "nich4"
    axes = AXES[1:2] if slow else AXES
    for turn, axis in enumerate(axes):
        shapes = _straight(surface.numbers, list(axis))
        step = max(3, len(shapes) // 4)
        for name, x, atom, side in shapes[-3:] if slow else shapes[turn::step]:
            label = f"{surface_id}, {name}, axis {axis}"
            direction = [0.0] * len(x)
            direction[3 * atom : 3 * atom + 3] = side
            status, energy = surface.energy(x)
            if status:
                failures.append(f"{label}: energy has status {status}")
                continue
            around = [
                surface.energy(_bent(x, atom, side, turn))[1]
                for turn in (STEP, -STEP)
            ]
            kink = abs(sum(around) - 2.0 * energy) / STEP
            if kink > CLEAR_KINK:
                clear += 1
                wrong = _refused(surface, x, direction)
                failures += [f"{label}: {text}" for text in wrong]
                if surface_id == "ch52008":
                    status = surface.jet_status(x, direction)
                    if status != NOT_FINITE:
                        failures.append(f"{label}: jet has status {status}")
            elif kink < NO_KINK and surface.forces(x)[0]:
                failures.append(f"{label}: refused without a kink")
            for turn in SMALL_TURNS:
                bent = _bent(x, atom, side, turn)
                statuses = (
                    surface.energy(bent)[0], surface.forces(bent)[0],
                    surface.product(bent, direction)[0],
                )
                if any(statuses):
                    failures.append(f"{label}, {turn:g} rad off: {statuses}")
    counts["kinks"] += clear
    if clear < len(axes):
        failures.append(f"{surface_id}: no straight angle has a kink")
    return failures


def _check_straight_cyanide(surface: Surface, surface_id: str) -> list[str]:
    """H-C-N rests at 180 degrees, so its bend is smooth there."""
    failures = []
    numbers = surface.numbers
    hydrogens = [k for k, z in enumerate(numbers) if z == 1]
    donor, *cyanide = (k for k, z in enumerate(numbers) if z != 1)
    for axis in AXES:
        side, third, along = _frame(list(axis))
        points = {donor: (0.0, 0.0, 0.0), hydrogens[0]: (0.0, 0.0, 2.4)}
        for place, atom in enumerate(cyanide):
            points[atom] = (0.0, 0.0, 5.0 + 2.2 * place)
        for place, atom in enumerate(hydrogens[1:]):
            turn = 2.0 * math.pi * place / 3.0 + 0.3
            points[atom] = (1.95 * math.cos(turn), 1.95 * math.sin(turn), -0.6)
        x = [
            _dot(list(points[atom]), [side[k], third[k], along[k]])
            for atom in range(len(numbers)) for k in range(3)
        ]
        for atom in (hydrogens[0], cyanide[-1]):
            direction = [0.0] * len(x)
            direction[3 * atom : 3 * atom + 3] = side
            status, product = surface.product(x, direction)
            curvatures = []
            for step in (2.0e-3, 1.0e-3):
                ends = [
                    surface.forces(
                        [a + sign * step * b for a, b in zip(x, direction)]
                    )[1]
                    for sign in (1.0, -1.0)
                ]
                curvatures.append(
                    (_dot(ends[1], direction) - _dot(ends[0], direction))
                    / (2.0 * step)
                )
            reference = (4.0 * curvatures[1] - curvatures[0]) / 3.0
            value = _dot(product, direction)
            if status or not abs(value - reference) < 1.0e-6:
                failures.append(
                    f"{surface_id}, atom {atom + 1} of a straight H-C-N, axis "
                    f"{axis}: status {status}, {value} and not {reference}"
                )
    return failures


def _line_shape(
    numbers: list[int], triple: tuple[int, int, int], seed: str
) -> tuple[Vector, Vector]:
    """Three atoms in line in a random direction, the others around them.

    Returns the shape and the direction that moves the last atom sideways.
    """
    draw = random.Random(seed)
    side, _, along = _frame([draw.gauss(0.0, 1.0) for _ in range(3)])
    first, middle, last = triple
    points = {middle: [0.31, 0.22, -0.41]}
    for atom, sign in ((first, 1.0), (last, -1.0)):
        bond = sign * 1.15 * (RADII[numbers[atom]] + RADII[numbers[middle]])
        points[atom] = [a + bond * b for a, b in zip(points[middle], along)]
    box = 3.0
    while len(points) < len(numbers):
        atom = next(k for k in range(len(numbers)) if k not in points)
        point = [draw.uniform(-box, box) for _ in range(3)]
        if all(
            math.dist(point, other)
            > 0.95 * (RADII[numbers[atom]] + RADII[numbers[k]])
            for k, other in points.items()
        ):
            points[atom] = point
        box += 0.01
    direction = [0.0] * (3 * len(numbers))
    direction[3 * last : 3 * last + 3] = side
    return [v for k in range(len(numbers)) for v in points[k]], direction


def _check_triples(
    surface: Surface, surface_id: str,
    triples: tuple[tuple[int, int, int], ...], counts: dict[str, int],
) -> list[str]:
    failures = []
    for triple in triples:
        clear = 0
        for draw in range(4):
            x, direction = _line_shape(
                surface.numbers, triple, f"{surface_id}{triple}{draw}"
            )
            label = f"{surface_id}, atoms {triple} in line, shape {draw}"
            sides = [
                surface.forces([a + h * b for a, b in zip(x, direction)])
                for h in (1.0e-6, -1.0e-6)
            ]
            if surface.energy(x)[0] or any(status for status, _ in sides):
                failures.append(f"{label}: no energy, or no force next to it")
                continue
            # The forces on the two sides differ by the kink.
            slopes = [_dot(force, direction) for _, force in sides]
            if abs(slopes[0] - slopes[1]) > 2.0e-4:
                clear += 1
                failures += [
                    f"{label}: {text}"
                    for text in _refused(surface, x, direction)
                ]
        counts["kinks"] += clear
        if not clear:
            failures.append(f"{surface_id}: no kink with {triple} in line")
    return failures


def _flat_shape(
    surface: Surface, order: tuple[int, ...], axis: Vector, height: float
) -> tuple[Vector, Vector]:
    """XH3 with X in the plane of the hydrogens, and the normal as a step of X."""
    side, third, along = _frame(axis)
    length = BOND_LENGTHS[surface.numbers[order[0]]]
    points = [(0.0, 0.0, 0.0)]
    for turn in (0.1, 0.1 + 2.0 * math.pi / 3.0, 0.1 + 4.0 * math.pi / 3.0):
        points.append((length * math.cos(turn), length * math.sin(turn), 0.0))
    for step in range(len(order) - 4):
        points.append(
            (0.2 + 0.5 * (step % 2), 0.1 + 0.1 * step, height + length + 1.6 * step)
        )
    x = [0.0] * (3 * len(order))
    for atom, point in zip(order, points):
        for k in range(3):
            x[3 * atom + k] = _dot(list(point), [side[k], third[k], along[k]])
    direction = [0.0] * len(x)
    direction[3 * order[0] : 3 * order[0] + 3] = along
    return x, direction


def _check_flat_group(
    surface: Surface, surface_id: str, counts: dict[str, int]
) -> list[str]:
    failures = []
    for axis in AXES:
        x, direction = _flat_shape(
            surface, FLAT_GROUPS[surface_id], list(axis), 0.8
        )
        label = f"{surface_id}, flat group, axis {axis}"
        status, energy = surface.energy(x)
        slopes = []
        for lift in (1.0e-6, -1.0e-6):
            lifted = [a + lift * b for a, b in zip(x, direction)]
            lifted_status, force = surface.forces(lifted)
            status = status or lifted_status
            slopes.append(_dot(force, direction))
            if not abs(surface.energy(lifted)[1] - energy) < 1.0e-6:
                failures.append(f"{label}: the energy jumps")
        if status:
            failures.append(f"{label}: no energy, or no force next to it")
        if not abs(slopes[0] - slopes[1]) > 1.0e-4:
            failures.append(f"{label}: no kink")
        counts["kinks"] += 1
        failures += [f"{label}: {text}" for text in _refused(surface, x, direction)]
    return failures


def _check_smooth_group(surface: Surface, surface_id: str) -> list[str]:
    """Without a kink, the product has the curvature of the bend in the plane."""
    failures = []
    for axis in AXES:
        x, direction = _flat_shape(
            surface, SMOOTH_GROUPS[surface_id], list(axis), 30.0
        )
        status, product = surface.product(x, direction)
        ahead, behind = (
            surface.forces([a + lift * b for a, b in zip(x, direction)])[1]
            for lift in (STEP, -STEP)
        )
        gap = max(
            abs(value + (a - b) / (2.0 * STEP))
            for value, a, b in zip(product, ahead, behind)
        )
        if surface.forces(x)[0] or status or not gap < 1.0e-5:
            failures.append(
                f"{surface_id}, free flat group, axis {axis}: status {status}, "
                f"product off by {gap}"
            )
    return failures


def _check_nickel(surface: Surface) -> list[str]:
    failures = []
    for name, (x, reference, kink) in NICKEL.items():
        # Different heights, so that no two hydrogens stay level.
        direction = [0.0] * 15
        direction[2::3] = [0.3, 1.0, -0.6, 0.5, 0.2]
        status, energy = surface.energy(x)
        if status or not abs(energy - reference) < 1.0e-6:
            failures.append(
                f"nich4, {name}: status {status}, energy {energy} and not "
                f"{reference}"
            )
        around = {}
        for lift in (1.0e-6, -1.0e-6, 1.0e-3, -1.0e-3):
            lifted = [a + lift * b for a, b in zip(x, direction)]
            around[lift] = surface.energy(lifted)
            statuses = (around[lift][0], surface.forces(lifted)[0])
            if any(statuses):
                failures.append(f"nich4, {name}, {lift:g} bohr off: {statuses}")
        if kink:
            wrong = _refused(surface, x, direction)
            failures += [f"nich4, {name}: {text}" for text in wrong]
            continue
        status, force = surface.forces(x)
        slope = -_dot(force, direction)
        change = (around[1.0e-3][1] - around[-1.0e-3][1]) / 2.0e-3
        if status or not abs(slope - change) < 1.0e-5:
            failures.append(
                f"nich4, {name}: status {status}, slope {slope} "
                f"and not {change}"
            )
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
    counts = {"kinks": 0}
    failures = []
    for surface_id in SURFACES:
        surface = Surface(api, surface_id)
        failures += _check_straight(surface, surface_id, counts)
        if surface_id in ("ch4cn-2016", "nh3cn"):
            failures += _check_straight_cyanide(surface, surface_id)
        if surface_id == "nich4":
            failures += _check_nickel(surface)
        if surface_id in FLAT_GROUPS:
            failures += _check_flat_group(surface, surface_id, counts)
        if surface_id in SMOOTH_GROUPS:
            failures += _check_smooth_group(surface, surface_id)
        for names, triples in TRIPLES:
            if surface_id in names:
                failures += _check_triples(surface, surface_id, triples, counts)
        surface.close()
    for failure in failures:
        print(failure)
    print(
        f"{counts['kinks']} kinks on {len(SURFACES)} surfaces, "
        f"{len(failures)} failures"
    )
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
