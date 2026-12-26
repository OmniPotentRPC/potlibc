#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check the diabatic energies, the couplings and their gradients.

``diabatic_elements.json`` holds the upper triangle by rows, in hartree, of the
matrix that a source also diagonalizes, at the first shape of
``deposit_energies.json``. The deposit was compiled with gfortran outside potlibc.
The O3 sources return eigenvalues and eigenvectors, and these give the matrix.
The other surfaces have their references in test_h3plus.py and test_two_states.py.

For every surface the lowest eigenvalue has to be the energy, the gradients have to
give its force, and differences of the elements have to give the gradients.
"""

from __future__ import annotations

import ctypes
import itertools
import json
import math
from pathlib import Path

from test_atom_order import ROOT, _load_api


TESTS = Path(__file__).parent
# In hartree. The deposits of the sulfides round their force-field constants to
# single precision and potlibc does not. That moves the energies of their states by
# up to 4e-8.
ELEMENT_ERROR = 1.0e-9
SULFIDE_ERROR = 1.0e-7
STEP = 1.0e-4
Pointer = ctypes.POINTER(ctypes.c_double)
Matrix = list[list[float]]


def _call(api, handle, x: list[float], states: int, derivatives: bool = True):
    """Return the matrix at one shape and its derivative by each coordinate."""
    pairs = list(itertools.combinations(range(states), 2))
    size = len(x)
    values = (ctypes.c_double * states)(), (ctypes.c_double * len(pairs))()
    slopes = (
        (ctypes.c_double * (states * size))(),
        (ctypes.c_double * (len(pairs) * size))(),
    ) if derivatives else (None, None)
    status = api.potlibc_evaluate_diabatic_states(
        handle, 1, (ctypes.c_double * size)(*x), *values, *slopes
    )
    if status:
        raise SystemExit(f"status {status} at {x}")

    def matrix(energies, couplings) -> Matrix:
        full = [[0.0] * states for _ in range(states)]
        for state in range(states):
            full[state][state] = energies[state]
        for (row, column), coupling in zip(pairs, couplings):
            full[row][column] = full[column][row] = coupling
        return full

    if not derivatives:
        return matrix(*values), []
    return matrix(*values), [
        matrix(slopes[0][index::size], slopes[1][index::size])
        for index in range(size)
    ]


def _lowest(matrix: Matrix) -> tuple[float, list[float]]:
    """Return the lowest eigenvalue and its vector by Jacobi rotations."""
    size = len(matrix)
    a = [row[:] for row in matrix]
    v = [[float(row == column) for column in range(size)] for row in range(size)]
    for _ in range(30):
        for p, q in itertools.combinations(range(size), 2):
            if a[p][q] == 0.0:
                continue
            angle = 0.5 * math.atan2(2.0 * a[p][q], a[q][q] - a[p][p])
            c, s = math.cos(angle), math.sin(angle)
            for row in (*a, *v):
                row[p], row[q] = c * row[p] - s * row[q], s * row[p] + c * row[q]
            a[p], a[q] = (
                [c * x - s * y for x, y in zip(a[p], a[q])],
                [s * x + c * y for x, y in zip(a[p], a[q])],
            )
    state = min(range(size), key=lambda index: a[index][index])
    return a[state][state], [row[state] for row in v]


def _largest(first: Matrix, second: Matrix) -> float:
    return max(
        abs(a - b) for left, right in zip(first, second) for a, b in zip(left, right)
    )


def _failures(
    api, handle, x: list[float], states: int, reference: list[float] | None,
    sulfide: bool,
) -> list[str]:
    failures = []
    matrix, slopes = _call(api, handle, x, states)
    if reference is not None:
        places = [(i, j) for i in range(states) for j in range(i, states)]
        for (i, j), value in zip(places, reference, strict=True):
            error = abs(matrix[i][j] - value)
            if error > (SULFIDE_ERROR if sulfide and i == j else ELEMENT_ERROR):
                failures.append(
                    f"element {i}, {j} differs from the deposit by {error:.1e}"
                )
    if _call(api, handle, x, states, derivatives=False)[0] != matrix:
        failures.append("the elements change when no gradient is asked for")

    energy, force = ctypes.c_double(), (ctypes.c_double * len(x))()
    status = api.potlibc_evaluate(
        handle, 1, (ctypes.c_double * len(x))(*x), ctypes.byref(energy), force
    )
    lowest, vector = _lowest(matrix)
    if status or abs(energy.value - lowest) > 1.0e-13:
        failures.append(
            f"status {status}, energy {energy.value} and lowest state {lowest}"
        )
    for index, slope in enumerate(slopes):
        change = sum(
            vector[i] * slope[i][j] * vector[j]
            for i in range(states) for j in range(states)
        )
        if abs(change + force[index]) > 1.0e-12:
            failures.append(f"force {index} is {force[index]}, not {-change}")

    direction = [math.cos(1.0 + 2.0 * index) for index in range(len(x))]
    sides = [
        _call(
            api, handle, [a + scale * STEP * b for a, b in zip(x, direction)],
            states, derivatives=False,
        )[0]
        for scale in (1, -1, 2, -2)
    ]
    difference = [
        [
            (8.0 * (sides[0][i][j] - sides[1][i][j]) - sides[2][i][j] + sides[3][i][j])
            / (12.0 * STEP)
            for j in range(states)
        ]
        for i in range(states)
    ]
    slope = [
        [sum(d * s[i][j] for d, s in zip(direction, slopes)) for j in range(states)]
        for i in range(states)
    ]
    scale = max(abs(value) for row in slope for value in row)
    error = _largest(difference, slope)
    if error > 1.0e-7 + 1.0e-6 * scale:
        failures.append(f"a gradient is off by {error:.1e} of {scale:.1e}")
    return failures


def _batch_failures(api, handle, shapes: list[list[float]], states: int) -> list[str]:
    """Compare a call for all shapes, with one gradient left out, to single calls."""
    size, pairs = len(shapes[0]), states * (states - 1) // 2
    count = len(shapes)
    flat = [value for x in shapes for value in x]
    energies = (ctypes.c_double * (count * states))()
    couplings = (ctypes.c_double * (count * pairs))()
    slopes = (ctypes.c_double * (count * pairs * size))()
    status = api.potlibc_evaluate_diabatic_states(
        handle, count, (ctypes.c_double * len(flat))(*flat), energies, couplings,
        None, slopes,
    )
    found = status, list(energies), list(couplings), list(slopes)
    singles = [_call(api, handle, x, states) for x in shapes]
    order = list(itertools.combinations(range(states), 2))
    expected = (
        0,
        [matrix[i][i] for matrix, _ in singles for i in range(states)],
        [matrix[i][j] for matrix, _ in singles for i, j in order],
        [slope[i][j] for _, all_ in singles for i, j in order for slope in all_],
    )
    return [] if found == expected else ["a batch differs from single calls"]


def main() -> int:
    api = _load_api()
    api.potlibc_evaluate_diabatic_states.argtypes = [
        ctypes.c_void_p, ctypes.c_size_t, *[Pointer] * 5
    ]
    catalog = json.loads((ROOT / "data" / "surfaces.json").read_text())["surfaces"]
    shapes = json.loads((TESTS / "deposit_energies.json").read_text())
    elements = json.loads((TESTS / "diabatic_elements.json").read_text())
    counts = {surface["id"]: surface["diabatic_states"] for surface in catalog}
    failures = []
    checked = 0
    for surface_id, states in counts.items():
        # h3dmbe has two adiabatic surfaces, and no matrix.
        if not states and surface_id != "h3dmbe":
            continue
        handle, found = ctypes.c_void_p(), ctypes.c_size_t(99)
        if api.potlibc_create(surface_id.encode(), ctypes.byref(handle)):
            raise SystemExit(f"{surface_id}: no handle")
        api.potlibc_get_diabatic_state_count(handle, ctypes.byref(found))
        if found.value != states:
            failures.append(f"{surface_id}: {found.value} states, not {states}")
        elif states:
            points = [x for x, _ in shapes[surface_id]][:2]
            for index, x in enumerate(points):
                reference = None if index else elements.get(surface_id)
                failures += [
                    f"{surface_id}, shape {index}: {failure}"
                    for failure in _failures(
                        api, handle, x, states, reference,
                        sulfide=surface_id.startswith("phs"),
                    )
                ]
            failures += [
                f"{surface_id}: {failure}"
                for failure in _batch_failures(api, handle, points, states)
            ]
            checked += 1
        api.potlibc_destroy(handle)
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"{checked} surfaces return their diabatic matrix and its gradients")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
