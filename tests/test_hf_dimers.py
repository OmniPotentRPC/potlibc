#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check the HF dimer surfaces against their sources.

The sources take the separation of the two centers of mass and the angles
between the F-H vectors and the line that joins those centers. The geometries
include flat and collinear dimers, where an angle has no derivative.
"""

from __future__ import annotations

import ctypes
import math
import os
import random
from pathlib import Path


HARTREE_TO_WAVENUMBER = 219474.63067
# The masses in f2h2s2.f, in electron masses.
HYDROGEN, FLUORINE = 1837.152756, 34631.9678
SHARE = HYDROGEN / (HYDROGEN + FLUORINE)
# r1, r2 and the separation in bohr, then theta1, theta2 and tau in degrees.
SOURCE_MINIMUM = (1.7445, 1.7404, 5.1440, 9.0007, 64.1361, 180.0)
FLAT_AND_COLLINEAR = [
    SOURCE_MINIMUM,
    (1.75, 1.74, 5.2, 30.0, 64.0, 0.0),
    (1.75, 1.74, 5.2, 0.0, 64.0, 0.0),
    (1.75, 1.74, 5.2, 120.0, 180.0, 0.0),
    (1.75, 1.74, 5.2, 0.0, 0.0, 0.0),
]
HYDROGEN_FIRST = {"f2h2s2-2001", "f2h2sqsbde2001"}
SURFACES = ["f2h2s2", "f2h2sqsbde", "f2h2s2-2001", "f2h2sqsbde2001", "bjkkl"]
# The deposited vcalc coefficients summed with the expansion that vcalc keeps in
# comments, evaluated with the original Fortran.
BJKKL_REFERENCES = [
    ((1.744, 1.744, 5.2, math.degrees(0.13), math.degrees(1.08), 180.0),
     -1521.2361915),
    ((1.744, 1.744, 5.2, math.degrees(1.0), math.degrees(2.0),
      math.degrees(0.5)), 1720.0956278),
]
STEP = 1.0e-4
TURN = [[0.36, 0.48, -0.8], [-0.8, 0.6, 0.0], [0.48, 0.64, 0.6]]


class Surface:
    def __init__(self, api: ctypes.CDLL, surface_id: str) -> None:
        self.api = api
        self.name = surface_id
        self.handle = ctypes.c_void_p()
        if api.potlibc_create(surface_id.encode(), ctypes.byref(self.handle)):
            raise SystemExit(f"{surface_id}: cannot create a handle")

    def close(self) -> None:
        self.api.potlibc_destroy(self.handle)

    def geometry(self, internal: tuple[float, ...]) -> list[float]:
        """Atom positions, turned so that no bond lies along an axis."""
        r1, r2, separation = internal[:3]
        theta1, theta2, tau = (math.radians(value) for value in internal[3:])
        bonds = (
            (r1, 0.0, (math.cos(theta1), math.sin(theta1), 0.0)),
            (r2, separation, (
                math.cos(theta2), math.sin(theta2) * math.cos(tau),
                math.sin(theta2) * math.sin(tau),
            )),
        )
        x: list[float] = []
        for length, center, axis in bonds:
            atoms = [
                [distance * value for value in axis]
                for distance in (-length * SHARE, length * (1.0 - SHARE))
            ]
            for atom in atoms:
                atom[0] += center
            if self.name in HYDROGEN_FIRST:
                atoms.reverse()
            for atom in atoms:
                x += [sum(a * b for a, b in zip(row, atom)) for row in TURN]
        return x

    def evaluate(self, x: list[float]) -> tuple[float, list[float]]:
        energy = ctypes.c_double()
        force = (ctypes.c_double * 12)()
        status = self.api.potlibc_evaluate(
            self.handle, 1, (ctypes.c_double * 12)(*x),
            ctypes.byref(energy), force,
        )
        if status:
            raise SystemExit(f"{self.name}: evaluation gives status {status}")
        return energy.value, [-value for value in force]

    def wavenumbers(self, internal: tuple[float, ...]) -> float:
        energy, _ = self.evaluate(self.geometry(internal))
        return energy * HARTREE_TO_WAVENUMBER

    def product(self, x: list[float], direction: list[float]) -> list[float]:
        result = (ctypes.c_double * 12)()
        status = self.api.potlibc_hessian_vector_product(
            self.handle, 1, (ctypes.c_double * 12)(*x),
            (ctypes.c_double * 12)(*direction), result,
        )
        if status:
            raise SystemExit(f"{self.name}: product gives status {status}")
        return list(result)


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise SystemExit(message)


def _shift(x: list[float], direction: list[float], step: float) -> list[float]:
    return [value + step * change for value, change in zip(x, direction)]


def _check_derivatives(surface: Surface, internal: tuple[float, ...]) -> None:
    x = surface.geometry(internal)
    _, gradient = surface.evaluate(x)
    for index in range(12):
        unit = [float(k == index) for k in range(12)]
        above, _ = surface.evaluate(_shift(x, unit, STEP))
        below, _ = surface.evaluate(_shift(x, unit, -STEP))
        difference = (above - below) / (2.0 * STEP)
        _require(
            abs(gradient[index] - difference) < 1.0e-8,
            f"{surface.name}: gradient {gradient[index]} and energy difference "
            f"{difference} disagree at {internal}",
        )
    direction = [math.sin(3.0 * k + 1.0) for k in range(12)]
    product = surface.product(x, direction)
    _, above_gradient = surface.evaluate(_shift(x, direction, STEP))
    _, below_gradient = surface.evaluate(_shift(x, direction, -STEP))
    for value, above, below in zip(product, above_gradient, below_gradient):
        difference = (above - below) / (2.0 * STEP)
        _require(
            abs(value - difference) < 1.0e-6,
            f"{surface.name}: Hessian-vector product {value} and gradient "
            f"difference {difference} disagree at {internal}",
        )


def _monomer(length: float) -> float:
    """PTNTL in f2h2s2.f, which the source subtracts from the energy."""
    return 0.21704 * (1.0 - math.exp(-1.1953 * (length - 1.7374))) ** 2


def _check_source_minimum(surface: Surface) -> None:
    """The source gives -1.307 cm-1 before it drops 1558 cm-1 and PTNTL."""
    monomers = sum(_monomer(length) for length in SOURCE_MINIMUM[:2])
    energy = (
        surface.wavenumbers(SOURCE_MINIMUM)
        + monomers * HARTREE_TO_WAVENUMBER + 1558.0
    )
    _require(
        abs(energy + 1.307) < 1.0e-3,
        f"{surface.name}: the source minimum is {energy} cm-1, not -1.307",
    )


def _check_same_surface(first: Surface, second: Surface) -> None:
    generator = random.Random(2)
    for _ in range(200):
        internal = (
            generator.uniform(1.5, 2.1), generator.uniform(1.5, 2.1),
            generator.uniform(4.0, 12.0), generator.uniform(0.0, 180.0),
            generator.uniform(0.0, 180.0), generator.uniform(0.0, 360.0),
        )
        left, right = (item.wavenumbers(internal) for item in (first, second))
        # The two files have slightly different masses.
        _require(
            abs(left - right) < 0.01,
            f"{first.name} gives {left} cm-1 and {second.name} {right} cm-1 "
            f"at {internal}",
        )


def main() -> None:
    build_root = Path(os.environ["POTLIBC_PLUGIN_DIR"])
    libraries = [
        path
        for pattern in ("libpotlibc.so*", "libpotlibc*.dylib")
        for path in sorted(build_root.glob(pattern)) if path.is_file()
    ]
    _require(bool(libraries), "cannot locate the potlibc library")
    api = ctypes.CDLL(str(libraries[0]))
    doubles = ctypes.POINTER(ctypes.c_double)
    api.potlibc_create.argtypes = [
        ctypes.c_char_p, ctypes.POINTER(ctypes.c_void_p)
    ]
    api.potlibc_destroy.argtypes = [ctypes.c_void_p]
    api.potlibc_destroy.restype = None
    for function in (api.potlibc_evaluate, api.potlibc_hessian_vector_product):
        function.argtypes = [
            ctypes.c_void_p, ctypes.c_size_t, doubles, doubles, doubles
        ]

    surfaces = {name: Surface(api, name) for name in SURFACES}
    failures = []
    checks = [
        (_check_derivatives, surface, internal)
        for surface in surfaces.values() for internal in FLAT_AND_COLLINEAR
    ] + [
        (_check_source_minimum, surfaces["f2h2sqsbde"]),
        (_check_source_minimum, surfaces["f2h2sqsbde2001"]),
        (_check_same_surface, surfaces["f2h2sqsbde"],
         surfaces["f2h2sqsbde2001"]),
        (_check_same_surface, surfaces["f2h2s2"], surfaces["f2h2s2-2001"]),
    ]
    for check, *arguments in checks:
        try:
            check(*arguments)
        except SystemExit as problem:
            failures.append(str(problem))
    for internal, reference in BJKKL_REFERENCES:
        energy = surfaces["bjkkl"].wavenumbers(internal)
        if abs(energy - reference) > 1.0e-4:
            failures.append(
                f"bjkkl: {energy} cm-1 at {internal}, not {reference}"
            )
    for surface in surfaces.values():
        surface.close()
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"{len(surfaces)} HF dimer surfaces agree with their sources")


if __name__ == "__main__":
    main()
