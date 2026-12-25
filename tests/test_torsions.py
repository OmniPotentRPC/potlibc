#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check the forces of molecules whose torsions are 0, 90 or 180 degrees.

An inverse cosine has no derivative at 0 and 180 degrees and loses digits close
by, and an inverse tangent of a quotient has none at 90 degrees. Planar and
staggered molecules sit exactly there. The forces must be finite, must go over
smoothly to those of twisted molecules, and must match the energy.
"""

from __future__ import annotations

import ctypes
import math

from test_atom_order import _load_api


BOHR = 0.529177210903  # Angstrom
TWISTS = (0.0, 1.0e-10, 1.0e-9, 1.0e-8, 1.0e-7, 1.0e-6, 1.0e-5, 1.0e-4)
WIDE_TWIST = 1.0e-3  # radians; the forces are linear in the twist up to here
STEP = 1.0e-3
Vector = tuple[float, float, float]


def _sum(*terms: tuple[float, Vector]) -> Vector:
    return tuple(sum(f * v[axis] for f, v in terms) for axis in range(3))


def _cross(a: Vector, b: Vector) -> Vector:
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def _unit(a: Vector) -> Vector:
    return _sum((1.0 / math.hypot(*a), a))


def _attach(a: Vector, b: Vector, c: Vector, length: float, angle: float,
            torsion: float) -> Vector:
    """A point bonded to c with the bond angle at c and the torsion a-b-c."""
    axis = _unit(_sum((1.0, c), (-1.0, b)))
    normal = _unit(_cross(_sum((1.0, b), (-1.0, a)), axis))
    across = _cross(normal, axis)
    angle = math.radians(angle)
    return _sum(
        (1.0, c), (-length * math.cos(angle), axis),
        (length * math.sin(angle) * math.cos(torsion), across),
        (length * math.sin(angle) * math.sin(torsion), normal),
    )


def _ring(radius: float) -> list[Vector]:
    return [(radius * math.cos(math.radians(60 * k)),
             radius * math.sin(math.radians(60 * k)), 0.0) for k in range(6)]


def _thioanisole(twist: float) -> list[Vector]:
    carbon, hydrogen = _ring(1.395), _ring(2.48)
    sulfur = _ring(3.165)[2]
    methyl = _attach(carbon[1], carbon[2], sulfur, 1.80, 103.0, math.pi + twist)
    return carbon + [hydrogen[k] for k in (0, 1, 3, 4, 5)] + [sulfur, methyl] + [
        _attach(carbon[2], sulfur, methyl, 1.09, 109.0, torsion)
        for torsion in (math.pi, math.pi / 3, -math.pi / 3)
    ]


def _phenol(bond: float, angle: float, length: float):
    def molecule(twist: float) -> list[Vector]:
        carbon = _ring(1.395)
        chalcogen = _ring(1.395 + bond)[0]
        return carbon + [chalcogen] + _ring(2.48)[1:] + [
            _attach(carbon[1], carbon[0], chalcogen, length, angle,
                    math.pi + twist)
        ]
    return molecule


def _peroxide(torsion: float):
    def molecule(twist: float) -> list[Vector]:
        first, second = (0.0, 0.0, 0.0), (0.0, 0.0, 1.46)
        hydrogen = (0.95, 0.0, -0.17)
        return [hydrogen, first, second,
                _attach(hydrogen, first, second, 0.965, 100.0, torsion + twist)]
    return molecule


def _ethane(torsion: float, twist: float) -> tuple[list[Vector], list[Vector]]:
    halves = []
    for side, turn in ((1.0, 0.0), (-1.0, torsion + twist)):
        halves.append([(0.0, 0.0, side * 0.7625)] + [
            (1.02 * math.cos(turn + 2 * k * math.pi / 3),
             1.02 * math.sin(turn + 2 * k * math.pi / 3), side * 1.159)
            for k in range(3)
        ])
    return halves[0], halves[1]


def _ethane_by_methyl(torsion: float):
    def molecule(twist: float) -> list[Vector]:
        first, second = _ethane(torsion, twist)
        return first + second + [(8.0, 9.0, 4.0)]
    return molecule


def _ethane_carbons_first(torsion: float, attacker: list[Vector]):
    def molecule(twist: float) -> list[Vector]:
        first, second = _ethane(torsion, twist)
        return [first[0], second[0]] + first[1:] + second[1:] + attacker
    return molecule


ATOM = [(5.0, 5.0, 3.0)]
HYDROXYL = [(5.0, 5.0, 3.0), (5.0, 5.0, 3.97)]
HALF_TURN, QUARTER_TURN = math.pi, math.pi / 2
CASES = [
    *((name, _ethane_by_methyl(HALF_TURN)) for name in ("c2h7", "c2h7pot5")),
    *((name, _ethane_carbons_first(torsion, attacker))
      for torsion in (0.0, QUARTER_TURN, HALF_TURN)
      for name, attacker in (
          ("c2h6cl-rev2019", ATOM), ("c2h6f-rev2019", ATOM),
          ("c2h6h-rev2019", ATOM), ("c2h6o-v2020", ATOM),
          ("c2h6oh-v2020", HYDROXYL))),
    *((f"phsch3-{name}", _thioanisole) for name in (
        "aprp", "ia", "ii", "iii", "s-1-8", "s-2-0", "s-2-2", "s-2-5")),
    ("phsh-aprp", _phenol(1.77, 96.0, 1.34)),
    ("phoh-aprp", _phenol(1.37, 109.0, 0.963)),
    *(("h2o2", _peroxide(torsion)) for torsion in (0.0, HALF_TURN)),
]


class Surface:
    def __init__(self, api: ctypes.CDLL, name: str) -> None:
        self.api = api
        self.handle = ctypes.c_void_p()
        if api.potlibc_create(name.encode(), ctypes.byref(self.handle)):
            raise ValueError("creation failed")

    def __del__(self) -> None:
        self.api.potlibc_destroy(self.handle)

    def evaluate(self, x: list[float]) -> tuple[float, list[float]]:
        energy = ctypes.c_double()
        force = (ctypes.c_double * len(x))()
        status = self.api.potlibc_evaluate(
            self.handle, 1, (ctypes.c_double * len(x))(*x),
            ctypes.byref(energy), force,
        )
        if status:
            raise ValueError(f"evaluation returned status {status}")
        return energy.value, list(force)

    def hessian_product(self, x: list[float], v: list[float]) -> list[float]:
        product = (ctypes.c_double * len(x))()
        array = ctypes.c_double * len(x)
        status = self.api.potlibc_hessian_vector_product(
            self.handle, 1, array(*x), array(*v), product
        )
        if status:
            raise ValueError(f"the Hessian product returned status {status}")
        return list(product)


def _distance(a: list[float], b: list[float]) -> float:
    return max(abs(x - y) for x, y in zip(a, b))


def _displaced(x: list[float], v: list[float], step: float) -> list[float]:
    return [a + step * b for a, b in zip(x, v)]


def _check(api: ctypes.CDLL, name: str, molecule) -> None:
    surface = Surface(api, name)

    def at(twist: float) -> list[float]:
        return [value / BOHR for atom in molecule(twist) for value in atom]

    left, right = (surface.evaluate(at(t))[1] for t in (-WIDE_TWIST, WIDE_TWIST))
    for twist in [sign * t for t in TWISTS for sign in (1, -1)]:
        share = 0.5 * (1.0 + twist / WIDE_TWIST)
        line = [(1.0 - share) * a + share * b for a, b in zip(left, right)]
        difference = _distance(surface.evaluate(at(twist))[1], line)
        if difference > 2.0e-7:
            raise ValueError(f"force jumps by {difference:.1e} at twist {twist}")

    x = at(0.0)
    v = [math.sin(3.0 * index + 1.0) for index in range(len(x))]
    if name.startswith("phs"):
        # These fits average the sizes of two torsions, so a planar ring has a
        # second derivative only for motions that turn both the same way.
        v = [(b - a) / (2 * WIDE_TWIST)
             for a, b in zip(at(-WIDE_TWIST), at(WIDE_TWIST))]
    energies = [surface.evaluate(_displaced(x, v, s * STEP)) for s in (-1, 1)]
    half = [surface.evaluate(_displaced(x, v, s * STEP / 2)) for s in (-1, 1)]

    def slope(wide: list[float], narrow: list[float]) -> float:
        return (4 * (narrow[1] - narrow[0]) / STEP
                - (wide[1] - wide[0]) / (2 * STEP)) / 3

    expected = -sum(f * d for f, d in zip(surface.evaluate(x)[1], v))
    found = slope([e for e, _ in energies], [e for e, _ in half])
    if abs(found - expected) > 1.0e-7 * (1.0 + abs(expected)):
        raise ValueError(f"slope {found}, but the force gives {expected}")
    differences = [
        -slope([f[i] for _, f in energies], [f[i] for _, f in half])
        for i in range(len(x))
    ]
    product = surface.hessian_product(x, v)
    error = _distance(product, differences)
    if error > 1.0e-6 * (1.0 + max(map(abs, product))):
        raise ValueError(f"the Hessian product is off by {error:.1e}")


def main() -> int:
    api = _load_api()
    api.potlibc_hessian_vector_product.argtypes = [
        ctypes.c_void_p, ctypes.c_size_t,
        *[ctypes.POINTER(ctypes.c_double)] * 3,
    ]
    failures = []
    for name, molecule in CASES:
        try:
            _check(api, name, molecule)
        except ValueError as error:
            failures.append(f"{name}: {error}")
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"{len(CASES)} molecules have smooth forces at symmetric torsions")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
