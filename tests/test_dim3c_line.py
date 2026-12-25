#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check that the DIM-3C surfaces are smooth where they pass through a line.

Their deposits set three matrix elements to zero up to about 0.003 bohr from the
line. The energy then has a step there, and depends on which hydrogen comes first.
"""

from __future__ import annotations

import ctypes

from test_atom_order import _load_api


SURFACES = ("brh2dim3c", "brh2dim3c2001", "clh2dim3c")
# The atom in the middle, with the distances to the others in bohr.
LINES = ((0, 2.67, 2.9), (0, 2.0, 2.0), (1, 3.2, 1.5), (1, 3.0, 1.8),
         (2, 3.2, 1.5), (2, 3.0, 1.8))
OFFSETS = (3.0e-4, 6.0e-4, 1.0e-3, 1.5e-3, 2.0e-3, 3.0e-3)
VECTOR = ctypes.c_double * 9


def _bent(middle: int, left: float, right: float, offset: float) -> list[float]:
    first, last = (atom for atom in range(3) if atom != middle)
    x = [0.0] * 9
    x[3 * first + 2] = -left
    x[3 * last + 2] = right
    x[3 * middle] = offset
    return x


def main() -> int:
    api = _load_api()
    pointer = ctypes.POINTER(ctypes.c_double)
    api.potlibc_hessian_vector_product.argtypes = [
        ctypes.c_void_p, ctypes.c_size_t, pointer, pointer, pointer
    ]
    failures = 0
    for name in SURFACES:
        handle = ctypes.c_void_p()
        if api.potlibc_create(name.encode(), ctypes.byref(handle)):
            raise SystemExit(f"{name} was not created")

        def energy(x: list[float]) -> float:
            value = ctypes.c_double()
            if api.potlibc_evaluate(
                handle, 1, VECTOR(*x), ctypes.byref(value), None
            ):
                raise SystemExit(f"{name} has no energy")
            return value.value

        for line in LINES:
            straight = energy(_bent(*line, 0.0))
            v = [float(k == 3 * line[0]) for k in range(9)]
            product = VECTOR()
            status = api.potlibc_hessian_vector_product(
                handle, 1, VECTOR(*_bent(*line, 0.0)), VECTOR(*v), product
            )
            curvature = product[3 * line[0]]
            for offset in OFFSETS:
                x = _bent(*line, offset)
                value = energy(x)
                swapped = energy(x[:3] + x[6:] + x[3:6])
                expected = straight + 0.5 * curvature * offset**2
                problem = None
                if status:
                    problem = f"no product, status {status}"
                elif abs(value - swapped) > 1.0e-12:
                    problem = f"the hydrogens differ by {value - swapped:.1e}"
                elif abs(value - expected) > 1.0e-3 * offset**2:
                    problem = f"the energy is off by {value - expected:.1e}"
                if problem:
                    failures += 1
                    print(f"{name}, line {line}, {offset} bohr off: {problem}")
        api.potlibc_destroy(handle)
    print(f"{len(SURFACES) * len(LINES)} lines, {failures} failures")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
