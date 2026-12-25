#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check Hessian-vector products of larger surfaces at aligned atoms.

With three atoms on a line or four atoms in a plane, a source can skip a term,
clip a cosine or divide by a sine that is zero. This test builds such shapes for
every surface with more than three atoms. A product must equal the slope of the
forces. Where the forces of the two sides do not meet, the surface has a kink
and the product must be refused.
"""

from __future__ import annotations

import ctypes
import math
import random
import sys

from test_atom_order import BOHR_TO_ANGSTROM, CASES, FAR, _load_api


Vector = list[float]
NO_CURVATURE = "surface has a kink at this geometry, so it has no second derivative"
# Bonded neighbours, and atoms that are too close for any surface, in bohr.
NEIGHBOUR = 4.5
TOO_CLOSE = 1.1
# From the last atom of the molecule to an atom that approaches it, in angstrom.
APPROACH = 1.6
STEPS = tuple(1.6e-2 * 0.5**level for level in range(8))
# All relative to the largest element of the product, or to 1.
TOLERANCE = 1.0e-4
CLEAR_KINK = 1.0e-2
CLEAR_SLOPE = 1.0e-5
# Forces at the shape that differ more from those around it are arbitrary.
CLEAR_FORCE = 0.05
FORCE_STEPS = (1.0e-3, 1.0e-4, 1.0e-5)
SHAPES = 6
SHAPES_OF_LARGE_MOLECULES = 1
LARGE = 10

# Shapes that had lost curvature or returned rounding errors: atoms in line, the
# middle one second.
LINES = {
    "c2h6oh-v2020": ((8, 9, 7), (8, 9, 2)),
    "nh3cn": ((5, 4, 0), (5, 4, 2)),
    "ch52008": ((5, 0, 1), (0, 1, 2), (5, 2, 1)),
    "ch5jg2x": ((5, 0, 1), (0, 1, 2)),
    "ch5jg2008": ((5, 1, 0), (1, 0, 2)),
    "clnh3-2012": ((0, 1, 2), (4, 0, 1)),
    "pes-h3cl": ((0, 3, 2), (1, 0, 3)),
    "nh4": ((0, 1, 2), (4, 0, 1)),
}
# Atoms in a plane, where the last one turns around the bond of the middle two.
PLANES = {
    "ch3nh2": ((0, 2, 3, 1), (2, 0, 1, 3), (0, 2, 3, 4)),
    "nh4": ((1, 2, 3, 0), (2, 1, 3, 0)),
}


def _minus(left: Vector, right: Vector) -> Vector:
    return [a - b for a, b in zip(left, right)]


def _dot(left: Vector, right: Vector) -> float:
    return sum(a * b for a, b in zip(left, right))


def _along(point: Vector, vector: Vector, factor: float) -> Vector:
    return [a + factor * b for a, b in zip(point, vector)]


def _unit(vector: Vector) -> Vector:
    return [value / math.hypot(*vector) for value in vector]


def _molecule(order: str, atoms) -> list[Vector]:
    """Atoms in bohr, with the approaching atoms in line with a bond."""
    far = [n for n, (_, point) in enumerate(atoms) if point[0] >= FAR - 1.0]
    near = [n for n in range(len(atoms)) if n not in far]
    points = [list(point) for _, point in atoms]
    if far:
        last = max(near, key=lambda n: _dot(points[n], [1.0, 0.7, 0.4]))
        bond = min((n for n in near if n != last),
                   key=lambda n: math.dist(points[n], points[last]))
        axis = _unit(_minus(points[last], points[bond]))
        shift = _minus(_along(points[last], axis, APPROACH), points[far[0]])
        for n in far:
            points[n] = _along(points[n], shift, 1.0)
    pools: dict[str, list[Vector]] = {}
    for (symbol, _), point in zip(atoms, points):
        pools.setdefault(symbol, []).append(point)
    generator = random.Random(4)
    return [
        [(value + generator.uniform(-0.02, 0.02)) / BOHR_TO_ANGSTROM
         for value in pools[symbol].pop(0)]
        for symbol in order.split()
    ]


def _on_line(points: list[Vector], group: tuple[int, ...]) -> list[Vector]:
    first, middle, last = group
    points = [list(point) for point in points]
    axis = _unit(_minus(points[middle], points[first]))
    points[last] = _along(
        points[middle], axis, math.dist(points[middle], points[last])
    )
    return points


def _in_plane(points: list[Vector], group: tuple[int, ...]) -> list[Vector]:
    first, second, third, last = group
    points = [list(point) for point in points]
    axis = _unit(_minus(points[third], points[second]))
    side = _minus(points[first], points[second])
    side = _unit(_along(side, axis, -_dot(side, axis)))
    bond = _minus(points[last], points[third])
    height = _dot(bond, axis)
    width = math.sqrt(max(0.0, _dot(bond, bond) - height * height))
    points[last] = _along(_along(points[third], axis, height), side, width)
    return points


def _turned(points: list[Vector], generator: random.Random) -> Vector:
    """Coordinates in a random orientation."""
    axes: list[Vector] = []
    while len(axes) < 3:
        axis = [generator.gauss(0.0, 1.0) for _ in range(3)]
        for other in axes:
            axis = _along(axis, other, -_dot(axis, other))
        axes.append(_unit(axis))
    return [_dot(point, axis) for point in points for axis in axes]


def _groups(points: list[Vector], generator: random.Random, count: int):
    atoms = range(len(points))
    near = [[a != b and math.dist(points[a], points[b]) < NEIGHBOUR
             for b in atoms] for a in atoms]
    lines = [(a, b, c) for b in atoms for a in atoms for c in atoms
             if a != c and near[a][b] and near[b][c]]
    planes = [(a, *line) for line in lines for a in atoms
              if a not in line and near[a][line[0]]]
    return (generator.sample(lines, min(count, len(lines))),
            generator.sample(planes, min(count, len(planes))))


class Surface:
    def __init__(self, api: ctypes.CDLL, surface_id: str, atoms: int) -> None:
        self.api = api
        self.handle = ctypes.c_void_p()
        self.array = ctypes.c_double * (3 * atoms)
        if api.potlibc_create(surface_id.encode(), ctypes.byref(self.handle)):
            raise SystemExit(f"{surface_id} was not created")

    def close(self) -> None:
        self.api.potlibc_destroy(self.handle)

    def forces(self, x: Vector) -> Vector | None:
        energy = ctypes.c_double()
        force = self.array()
        status = self.api.potlibc_evaluate(
            self.handle, 1, self.array(*x), ctypes.byref(energy), force
        )
        return None if status else list(force)

    def product(self, x: Vector, direction: Vector) -> tuple[str, Vector]:
        product = self.array()
        status = self.api.potlibc_hessian_vector_product(
            self.handle, 1, self.array(*x), self.array(*direction), product
        )
        return self.api.potlibc_status_string(status).decode(), list(product)

    def slopes(self, x: Vector, v: Vector) -> list[tuple[float, Vector]] | None:
        """Extrapolated slopes of the forces, each with its change from the step
        before. The second kind also removes an error that is linear in the step.
        """
        raw = []
        for step in STEPS:
            low = self.forces(_along(x, v, -step))
            high = self.forces(_along(x, v, step))
            if low is None or high is None:
                return None
            raw.append([(a - b) / (2.0 * step) for a, b in zip(low, high)])

        def extrapolate(rows: list[Vector], weight: float) -> list[Vector]:
            return [[(weight * b - a) / (weight - 1.0) for a, b in zip(*pair)]
                    for pair in zip(rows, rows[1:])]

        return [
            (max(abs(a - b) for a, b in zip(*pair)), pair[1])
            for rows in (extrapolate(raw, 4.0),
                         extrapolate(extrapolate(raw, 2.0), 4.0))
            for pair in zip(rows, rows[1:])
        ]


def _force_is_arbitrary(surface: Surface, x: Vector) -> bool:
    """Whether the forces at a shape stay far from those ever closer to it."""
    generator = random.Random(5)
    v = [generator.uniform(-1.0, 1.0) for _ in x]
    here = surface.forces(x)
    if here is None:
        return False
    for step in FORCE_STEPS:
        low, high = (surface.forces(_along(x, v, s)) for s in (-step, step))
        if low is None or high is None:
            return False
        largest = max(1.0e-2, *map(abs, low), *map(abs, high))
        if max(abs(a - (b + c) / 2.0)
               for a, b, c in zip(here, low, high)) <= CLEAR_FORCE * largest:
            return False
    return True


def _problem(surface: Surface, x: Vector, v: Vector) -> str | None:
    """What is wrong with the product, "" for nothing, or None for no answer."""
    if surface.forces(x) is None:
        return None
    slopes = surface.slopes(x, v)
    if slopes is None:
        return None
    spread, slope = min(slopes, key=lambda item: item[0])
    size = max(1.0, *map(abs, slope))
    status, product = surface.product(x, v)
    if _force_is_arbitrary(surface, x):
        return "" if status != "success" else "returned a product without a force"
    if status == NO_CURVATURE:
        # The error of a kink grows with every smaller step.
        settled = max(spread, 0.01 * slopes[len(STEPS) - 3][0])
        return "refused a slope that exists" if settled < CLEAR_SLOPE * size else ""
    if status != "success":
        return status
    if spread > CLEAR_KINK * size:
        return "returned a product at a kink"
    error = min(max(abs(a - b) for a, b in zip(product, found))
                for _, found in slopes)
    if error > TOLERANCE * size + 3.0 * spread:
        return f"product off by {error:.1e}"
    return ""


def main() -> int:
    api = _load_api()
    api.potlibc_status_string.restype = ctypes.c_char_p
    api.potlibc_hessian_vector_product.argtypes = [
        ctypes.c_void_p, ctypes.c_size_t, *3 * [ctypes.POINTER(ctypes.c_double)]
    ]
    chosen = set(sys.argv[1:])
    failures = checked = surfaces = 0
    for order, _, molecule, names in CASES:
        atoms = len(order.split())
        if atoms <= 3:
            continue
        points = _molecule(order, molecule)
        for name in names:
            if chosen and name not in chosen:
                continue
            generator = random.Random(name)
            lines, planes = _groups(
                points, generator,
                SHAPES if atoms <= LARGE else SHAPES_OF_LARGE_MOLECULES,
            )
            groups = {*LINES.get(name, ()), *PLANES.get(name, ()), *lines, *planes}
            surface = Surface(api, name, atoms)
            surfaces += 1
            for group in sorted(groups):
                build = _on_line if len(group) == 3 else _in_plane
                shape = build(points, group)
                if min(math.dist(a, b) for n, a in enumerate(shape)
                       for b in shape[:n]) < TOO_CLOSE:
                    continue
                x = _turned(shape, generator)
                v = [generator.uniform(-1.0, 1.0) for _ in x]
                problem = _problem(surface, x, v)
                checked += problem is not None
                if problem:
                    failures += 1
                    print(f"{name}, atoms {group}: {problem}")
            surface.close()
    print(f"{checked} shapes of {surfaces} surfaces, {failures} failures")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
