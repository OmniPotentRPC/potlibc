#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check the FH2O surfaces against the deposited Fortran.

``soc-fh2o-nn`` adds a spin-orbit correction to ``fh2o-pipnn``. The planar
geometries are the ones where an inverse cosine has no derivative.

The correction takes a torsion. Where that is undefined the energy jumps, and
the call must say so. The correction also has one form for each hydrogen that F
can be closer to. Where F is equally far from both and the two forms give
different energies, every call must be refused too. Where they give one energy it
must be the deposited one, and the force must be refused if the two forms give
different ones.
"""

from __future__ import annotations

import ctypes
import math
import os
from pathlib import Path


BOHR_TO_ANGSTROM = 0.529177210903
KCAL_PER_HARTREE = 627.5094740631
EV_PER_HARTREE = 27.211386245988
# The source converts eV to kcal/mol with this factor.
SOURCE_KCAL_PER_EV = 23.0605
SOURCE_LIMIT = 100.0
ENERGY_TOLERANCE = 1.0e-9
STEP = 1.0e-4
DERIVATIVE_TOLERANCE = 1.0e-6
WATER = [0.7572, 0.5865, 0.0, -0.7572, 0.5865, 0.0]
OXYGEN = [0.0, 0.0, 0.0]
# Atoms in the order H H F O in Angstrom, then the energies vg and vgsoc in
# kcal/mol from the deposited Fortran, without and with the correction.
REFERENCES = {
    "F far from water": (
        WATER + [3.0, 7.0, 2.0] + OXYGEN,
        0.004673662139339734, -0.36561753755727516,
    ),
    "F close to water": (
        WATER + [1.2, 2.6, 0.3] + OXYGEN,
        -0.1676237442906359, -0.38662294095160105,
    ),
    "planar": (
        WATER + [1.2, 2.6, 0.0] + OXYGEN,
        -0.07869723506729302, -0.2948559717447743,
    ),
    "planar, F beside O": (
        WATER + [0.0, -2.3, 0.0] + OXYGEN,
        -1.57288412977313, -1.6144482051549882,
    ),
    "planar, F near one H": (
        [0.9252, -0.2158, 0.0, 0.0, 1.03, 0.0, 0.5, 2.35, 0.0] + OXYGEN,
        5.983148839644492, 5.866805986490116,
    ),
    "OH and HF at right angles": (
        [0.0, 0.97, 0.0, 0.0, 0.917, 3.0, 0.0, 0.0, 3.0] + OXYGEN,
        -14.3159315717623, -14.341970550787101,
    ),
    "second H nearest to O": (
        [1.05, 0.2, 0.1, -0.3, 0.9, 0.0, 2.6, 0.9, 0.4] + OXYGEN,
        7.665947868255216, 7.438505839888787,
    ),
    "first H nearest to O": (
        [-0.3, 0.9, 0.0, 1.05, 0.2, 0.1, 2.6, 0.9, 0.4] + OXYGEN,
        7.665947868255216, 7.391751311407858,
    ),
    # Only the last two of the six distances are short enough for the fit.
    "first H stretched": (
        [1.62, 0.3, 0.0, -0.3, 0.92, 0.0, 0.5, 3.1, 0.4] + OXYGEN,
        77.569817205988556, 77.281604476060224,
    ),
    "second H stretched": (
        [-0.3, 0.92, 0.0, 1.62, 0.3, 0.0, 0.5, 3.1, 0.4] + OXYGEN,
        77.569817205988556, 77.310182795820538,
    ),
}
# The energy of fh2o-pipnn alone. The correction has no value here.
COLLINEAR = (
    [0.0, 0.0, -0.97, 0.0, 0.0, 2.1, 0.0, 0.0, 3.0] + OXYGEN,
    -19.591341603754543,
)
# A straight H-O-H close to the reactants, and H-F in line with the centre of
# mass of O-H close to the products.
JUMPS = {
    "all atoms in line": COLLINEAR[0],
    "straight H-O-H": [0.0, 0.0, -0.96, 0.0, 0.0, 0.96, 1.9, 1.4, 0.6] + OXYGEN,
    "H-F in line with O-H": [
        0.97, 0.0, 0.0, 1.188483309188, 1.44, 0.0, 1.740483309188, 2.176, 0.0
    ] + OXYGEN,
}
# H-O-H is straight, but the reactant part of the correction has no weight.
STRETCHED = (
    [0.0, 0.0, -0.97, 0.0, 0.0, 2.1, 0.3, 0.0, 2.95] + OXYGEN,
    -19.426730319286,
)
# F equally far from both hydrogens: the deposited energy, and whether a force
# exists. Both forms of the correction give the same force to 1e-8 hartree/bohr
# unless an O-H bond is long.
EQUAL = {
    "short O-H": (
        [0.8668, 0.6772, 0.0, -0.8668, 0.6772, 0.0, 0.0, 2.15, 1.0] + OXYGEN,
        15.726971578420262, True,
    ),
    "long O-H": (
        [1.1032, 0.8619, 0.0, -1.1032, 0.8619, 0.0, 0.0, 2.3, 1.0] + OXYGEN,
        90.91272175033974, False,
    ),
}
# F is equally far from both hydrogens, but the O-H bonds differ. In the first two
# shapes all atoms lie in a plane.
HALF, HEIGHT = 0.5, math.sqrt(0.75)
UNEQUAL = {
    "flat trans": [
        0.0, 0.0, 0.0, 1.2125 * (1.0 + HALF), 1.2125 * HEIGHT, 0.0, 1.2125, 0.0, 0.0,
        1.2125 * (1.0 + HALF) + 1.2625, 1.2125 * HEIGHT, 0.0,
    ],
    "flat cis": [
        0.0, 0.0, 0.0, 1.2125 * (1.0 + HALF), 1.2125 * HEIGHT, 0.0, 1.2125, 0.0, 0.0,
        1.2125 * (1.0 + HALF) - 1.2625 * HALF, (1.2125 + 1.2625) * HEIGHT, 0.0,
    ],
    "not flat": [
        1.1, 0.7, 0.0, 1.1, -0.7, 0.0, 1.7, 0.0, 0.9, 0.0, 0.25, 0.0,
    ],
}
ROTATIONS = (
    ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)),
    ((2 / 3, -1 / 3, 2 / 3), (2 / 3, 2 / 3, -1 / 3), (-1 / 3, 2 / 3, 2 / 3)),
    ((0.36, 0.48, -0.8), (-0.8, 0.6, 0.0), (0.48, 0.64, 0.6)),
)
NOT_FINITE = 9
DISCONTINUOUS = 18
# The source returns a constant energy outside the range of its fit.
OUTSIDE = [0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 2.0]


class Surface:
    def __init__(self, api: ctypes.CDLL, surface_id: str) -> None:
        self.api = api
        self.name = surface_id
        self.handle = ctypes.c_void_p()
        if api.potlibc_create(surface_id.encode(), ctypes.byref(self.handle)):
            raise SystemExit(f"{surface_id}: cannot create a handle")

    def statuses(self, x: list[float]) -> list[int]:
        """Status of the energy, force, slope and product."""
        doubles = ctypes.c_double * 12
        geometry, value, result = doubles(*x), ctypes.c_double(), doubles()
        direction = doubles(*(math.sin(3.0 * i + 1.0) for i in range(12)))
        return [
            self.api.potlibc_evaluate(
                self.handle, 1, geometry, ctypes.byref(value), None),
            self.api.potlibc_evaluate(
                self.handle, 1, geometry, ctypes.byref(value), result),
            self.api.potlibc_energy_directional_derivative(
                self.handle, 1, geometry, direction, ctypes.byref(value)),
            self.api.potlibc_hessian_vector_product(
                self.handle, 1, geometry, direction, result),
        ]

    def energy(self, x: list[float]) -> float:
        value = ctypes.c_double()
        status = self.api.potlibc_evaluate(
            self.handle, 1, (ctypes.c_double * 12)(*x), ctypes.byref(value), None
        )
        if status:
            raise SystemExit(f"{self.name}: energy failed ({status}) at {x}")
        return value.value

    def evaluate(self, x: list[float]) -> tuple[float, list[float]]:
        energy = ctypes.c_double()
        force = (ctypes.c_double * 12)()
        status = self.api.potlibc_evaluate(
            self.handle, 1, (ctypes.c_double * 12)(*x), ctypes.byref(energy), force
        )
        if status:
            raise SystemExit(f"{self.name}: evaluation failed ({status}) at {x}")
        return energy.value, list(force)

    def product(self, x: list[float], direction: list[float]) -> list[float]:
        result = (ctypes.c_double * 12)()
        status = self.api.potlibc_hessian_vector_product(
            self.handle, 1, (ctypes.c_double * 12)(*x),
            (ctypes.c_double * 12)(*direction), result,
        )
        if status:
            raise SystemExit(f"{self.name}: product failed ({status}) at {x}")
        return list(result)


def _load_api() -> ctypes.CDLL:
    root = Path(os.environ["POTLIBC_PLUGIN_DIR"])
    libraries = [p for p in sorted(root.glob("libpotlibc.so*")) if p.is_file()]
    if not libraries:
        raise SystemExit("cannot locate the potlibc library in the build tree")
    api = ctypes.CDLL(str(libraries[0]))
    doubles = ctypes.POINTER(ctypes.c_double)
    api.potlibc_evaluate.argtypes = [
        ctypes.c_void_p, ctypes.c_size_t, doubles, doubles, doubles
    ]
    api.potlibc_energy_directional_derivative.argtypes = [
        ctypes.c_void_p, ctypes.c_size_t, doubles, doubles, doubles
    ]
    api.potlibc_hessian_vector_product.argtypes = [
        ctypes.c_void_p, ctypes.c_size_t, doubles, doubles, doubles
    ]
    return api


def _bohr(angstrom: list[float]) -> list[float]:
    return [value / BOHR_TO_ANGSTROM for value in angstrom]


def _turned(x: list[float], rotation: tuple, shift: float) -> list[float]:
    return [
        shift + sum(a * b for a, b in zip(row, x[atom : atom + 3]))
        for atom in range(0, 12, 3) for row in rotation
    ]


def _check_torsion(corrected: Surface, compare) -> None:
    for label, geometry in JUMPS.items():
        for turn, rotation in enumerate(ROTATIONS):
            x = _turned(_bohr(geometry), rotation, 0.7 * turn)
            for status in corrected.statuses(x):
                compare(f"status, {label}, turn {turn}", status, DISCONTINUOUS, 0.5)
        # The energy exists next to such a shape, but depends on the side.
        sides = [
            corrected.evaluate([
                value + 1.0e-5 * math.sin((side + 1.0) * (3.0 * index + 1.0))
                for index, value in enumerate(_bohr(geometry))
            ])[0] * KCAL_PER_HARTREE
            for side in range(8)
        ]
        if not 0.003 < max(sides) - min(sides) < 0.25:
            raise SystemExit(f"no energy step next to {label}: {sides}")
    geometry, energy = STRETCHED
    for turn, rotation in enumerate(ROTATIONS):
        x = _turned(_bohr(geometry), rotation, 0.7 * turn)
        compare("straight H-O-H with a long bond",
                corrected.evaluate(x)[0] * KCAL_PER_HARTREE, energy,
                1.0e-8)


def _check_equal_distances(corrected: Surface, compare) -> None:
    for label, (geometry, energy, smooth) in EQUAL.items():
        expected = [0] + 3 * [0 if smooth else NOT_FINITE]
        for turn, rotation in enumerate(ROTATIONS):
            x = _turned(_bohr(geometry), rotation, 0.7 * turn)
            compare(f"energy, F equally far, {label}",
                    corrected.energy(x) * KCAL_PER_HARTREE, energy, 1.0e-8)
            for status, wanted in zip(corrected.statuses(x), expected):
                compare(f"status, F equally far, {label}, turn {turn}", status,
                        wanted, 0.5)
            x[6] += 1.0e-6
            for status in corrected.statuses(x):
                compare(f"status next to it, {label}", status, 0, 0.5)
        if smooth:
            gradient, _ = _derivative_errors(corrected, _bohr(geometry))
            compare(f"gradient, F equally far, {label}", gradient, 0.0,
                    DERIVATIVE_TOLERANCE)
    for label, geometry in UNEQUAL.items():
        x = _bohr(geometry)
        sides = [
            corrected.energy(x[:6] + [x[6], x[7] + shift] + x[8:])
            for shift in (1.0e-10, -1.0e-10)
        ]
        if abs(sides[0] - sides[1]) < 1.0e-8:
            raise SystemExit(f"no energy step at {label}: {sides}")
        for turn, rotation in enumerate(ROTATIONS):
            for status in corrected.statuses(_turned(x, rotation, 0.7 * turn)):
                compare(f"status, F equally far, {label}, turn {turn}", status,
                        DISCONTINUOUS, 0.5)


def _derivative_errors(surface: Surface, x: list[float]) -> tuple[float, float]:
    direction = [math.sin(3.0 * index + 1.0) for index in range(12)]
    ahead = surface.evaluate([a + STEP * d for a, d in zip(x, direction)])
    behind = surface.evaluate([a - STEP * d for a, d in zip(x, direction)])
    force = surface.evaluate(x)[1]
    slope = -sum(f * d for f, d in zip(force, direction))
    product = surface.product(x, direction)
    return (
        abs(slope - (ahead[0] - behind[0]) / (2.0 * STEP)),
        max(
            abs(value + (a - b) / (2.0 * STEP))
            for value, a, b in zip(product, ahead[1], behind[1])
        ),
    )


def main() -> int:
    api = _load_api()
    plain, corrected = Surface(api, "fh2o-pipnn"), Surface(api, "soc-fh2o-nn")
    ev = SOURCE_KCAL_PER_EV * EV_PER_HARTREE
    failures = []

    def compare(label: str, actual: float, expected: float, limit: float) -> None:
        if not abs(actual - expected) < limit:
            failures.append(f"{label}: {actual!r}, not {expected!r}")

    compare("fh2o-pipnn, all atoms in line",
            plain.evaluate(_bohr(COLLINEAR[0]))[0] * ev, COLLINEAR[1],
            ENERGY_TOLERANCE)
    _check_torsion(corrected, compare)
    _check_equal_distances(corrected, compare)
    for label, (geometry, energy, corrected_energy) in REFERENCES.items():
        x = _bohr(geometry)
        compare(f"fh2o-pipnn, {label}", plain.evaluate(x)[0] * ev, energy,
                ENERGY_TOLERANCE)
        compare(f"soc-fh2o-nn, {label}",
                corrected.evaluate(x)[0] * KCAL_PER_HARTREE, corrected_energy,
                ENERGY_TOLERANCE)
        for surface in (plain, corrected):
            gradient, curvature = _derivative_errors(surface, x)
            compare(f"{surface.name}, gradient, {label}", gradient, 0.0,
                    DERIVATIVE_TOLERANCE)
            compare(f"{surface.name}, curvature, {label}", curvature, 0.0,
                    DERIVATIVE_TOLERANCE)
    compare("soc-fh2o-nn, outside the fit",
            corrected.evaluate(_bohr(OUTSIDE))[0] * KCAL_PER_HARTREE,
            SOURCE_LIMIT, ENERGY_TOLERANCE)
    for surface in (plain, corrected):
        api.potlibc_destroy(surface.handle)
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"{len(REFERENCES) + 5} geometries match the deposited Fortran")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
