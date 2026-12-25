#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check that the H3+ surfaces return the ground state of their matrix.

The deposits give the elements of a diabatic matrix. One element depends on the
order of the three equal atoms, and its forces still agree with it, so the
consistency checks pass for it. The references are the elements that the
unedited deposit returns, compiled with gfortran, and their lowest eigenvalue
from LAPACK.
"""

from __future__ import annotations

import ctypes
import itertools
import json
import math
import os
import subprocess
import sys
from pathlib import Path

from test_atom_order import _load_api


NONFINITE_RESULT = 9
BENT = [[0.0, 0.0, 0.0], [1.7, 0.1, 0.0], [2.2, 1.6, 0.3]]
SCALENE = [[0.0, 0.0, 0.0], [1.5, 0.2, -0.1], [1.9, 3.1, 0.4]]
DIRECTION = [0.3, -0.5, 0.2, 0.7, 0.1, -0.4, -0.6, 0.8, 0.5]

# Surfaces, and for each shape the lowest eigenvalue and the elements U11, U12,
# U22, U13, U23 and U33 in hartree
KBNN = [
    (BENT, -0.12636413965827,
     [0.13330494841458, -0.13226156711702, 0.10253506597084,
      -0.18166401090333, -0.16853939967323, 0.42266949628338]),
    (SCALENE, -0.06028161035827,
     [-0.00281969018774, -0.07125816195421, 0.30684347445033,
      -0.06684408911569, -0.23399766426498, 0.37771567947860]),
]
UNO = [
    (BENT, -0.12873143653809,
     [0.29652528449763, -0.08650967071553, 0.27743139621199,
      -0.28548093273456, -0.26473891927597, 0.33110575507598]),
    (SCALENE, -0.05909916692420,
     [0.08853119901128, -0.06160752352914, 0.35106543690834,
      -0.10041514808788, -0.30872095277819, 0.32897307430282]),
]
REFERENCES = {
    "h3pluskbnn": KBNN, "h3pluskbnnd": KBNN, "h3plusuno": UNO, "h3plusunod": UNO,
}


def _evaluate(api, handle, x: list[float]) -> tuple[int, float, list[float]]:
    energy, force = ctypes.c_double(), (ctypes.c_double * 9)()
    status = api.potlibc_evaluate(
        handle, 1, (ctypes.c_double * 9)(*x), ctypes.byref(energy), force
    )
    return status, energy.value, list(force)


def _product(api, handle, x: list[float]) -> tuple[int, list[float]]:
    array = ctypes.c_double * 9
    product = array()
    status = api.potlibc_hessian_vector_product(
        handle, ctypes.c_size_t(1), array(*x), array(*DIRECTION), product
    )
    return status, list(product)


def _slope(function, x: list[float], direction: list[float]) -> float:
    step = 1.0e-3
    value = [
        function([a + scale * step * b for a, b in zip(x, direction)])
        for scale in (1, -1, 2, -2)
    ]
    return (8 * (value[0] - value[1]) - (value[2] - value[3])) / (12 * step)


def _print_elements(surface_id: str, x: list[float], states: int) -> None:
    """Print the upper triangle of a plugin's matrix by columns.

    It goes to stderr because some deposits write to stdout.
    """
    plugin = ctypes.CDLL(
        str(next(Path(os.environ["POTLIBC_PLUGIN_DIR"]).glob(
            f"libpotlibc-{surface_id}.*[!p]")))
    )
    # Each number has a value and three derivatives, in the order of Fortran.
    coordinates = (ctypes.c_double * 36)()
    for atom, axis in itertools.product(range(3), range(3)):
        coordinates[4 * (atom + 3 * axis)] = x[3 * atom + axis]
    matrix, atoms = (ctypes.c_double * (4 * states**2))(), ctypes.c_int(3)
    plugin.potlib_plugin_initialize()
    plugin.potlibc_generated_diabats_(coordinates, matrix, ctypes.byref(atoms))
    print(json.dumps([
        matrix[4 * (row + states * column)]
        for column in range(states) for row in range(column + 1)
    ]), file=sys.stderr)


def _elements(surface_id: str, x: list[float], states: int = 3) -> list[float]:
    # The library loads its own copy of a plugin, so this one has its process.
    command = [sys.executable, __file__, surface_id, json.dumps(x), str(states)]
    return json.loads(subprocess.run(command, check=True, capture_output=True).stderr)


def _failures(api, handle, surface_id: str) -> list[str]:
    failures = []
    for shape, lowest, elements in REFERENCES[surface_id]:
        flat = [value for atom in shape for value in atom]
        found = _elements(surface_id, flat)
        if max(abs(a - b) for a, b in zip(found, elements)) > 1.0e-13:
            failures.append(f"the matrix is {found}, not {elements}")
        for order in itertools.permutations(range(3)):
            x = [value for atom in order for value in shape[atom]]
            status, energy, force = _evaluate(api, handle, x)
            if status or not abs(energy - lowest) <= 1.0e-13:
                failures.append(
                    f"order {order}: status {status}, energy {energy:.14g} "
                    f"instead of {lowest:.14g}"
                )
                continue
            for index in range(9):
                unit = [float(index == other) for other in range(9)]
                slope = _slope(lambda y: _evaluate(api, handle, y)[1], x, unit)
                if not abs(force[index] + slope) <= 1.0e-9:
                    failures.append(f"order {order}: force {index} is wrong")
            status, product = _product(api, handle, x)
            for index in range(9):
                slope = _slope(
                    lambda y: _evaluate(api, handle, y)[2][index], x, DIRECTION
                )
                if status or not abs(product[index] + slope) <= 1.0e-8:
                    failures.append(f"order {order}: product {index} is wrong")
    return failures


def _equilateral(side: float) -> list[float]:
    return [0.0, 0.0, 0.0, side, 0.0, 0.0, side / 2, side * math.sqrt(0.75), 0.0]


def _crossing_failures(api, handle, surface_id: str) -> list[str]:
    failures = []
    # The two lowest states of KBNN meet at small equilateral shapes.
    x = _equilateral(0.5)
    kink = NONFINITE_RESULT if surface_id.startswith("h3pluskbnn") else 0
    status = _evaluate(api, handle, x)[0], _product(api, handle, x)[0]
    if status != (kink, kink):
        failures.append(f"status {status} at the crossing, not {kink}")
    x[3] += 1.0e-6
    if _evaluate(api, handle, x)[0]:
        failures.append("no force next to the crossing")
    # Far apart the states also become equal, but the surface is smooth.
    for side in range(2, 61):
        x = _equilateral(float(side))
        if _evaluate(api, handle, x)[0] or _product(api, handle, x)[0]:
            failures.append(f"no force or product at a side of {side} bohr")
    return failures


def main() -> int:
    if len(sys.argv) == 4:
        _print_elements(sys.argv[1], json.loads(sys.argv[2]), int(sys.argv[3]))
        return 0
    api = _load_api()
    api.potlibc_hessian_vector_product.argtypes = [
        ctypes.c_void_p, ctypes.c_size_t, *[ctypes.POINTER(ctypes.c_double)] * 3
    ]
    failures = []
    for surface_id in REFERENCES:
        handle = ctypes.c_void_p()
        status = api.potlibc_create(surface_id.encode(), ctypes.byref(handle))
        if status:
            failures.append(f"{surface_id}: creation returned status {status}")
            continue
        failures += [
            f"{surface_id}: {failure}"
            for failure in _failures(api, handle, surface_id)
            + _crossing_failures(api, handle, surface_id)
        ]
        api.potlibc_destroy(handle)
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"{len(REFERENCES)} H3+ surfaces return the ground state")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
