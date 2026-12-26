#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check the forces of two ClH2 surfaces with one part about 37 bohr away.

Some elements of their matrix are close to 1e-15 there. The eigenvalue routine of
the source and the coupling of the two H-Cl states then lost the digits of their
derivatives, and forces were wrong by up to 0.5 hartree/bohr.
"""

from __future__ import annotations

import ctypes

from test_atom_order import _load_api


VECTOR = ctypes.c_double * 9
# Cl, H and H in bohr. Cl is at the origin.
SHAPES = (
    (-11.658, -24.076, -26.556, -12.13, -23.227, -25.903),
    (-34.854, 8.223, 11.72, -34.968, 8.22, 10.715),
    (-36.912, 9.067, -8.543, -36.286, 7.039, -5.06),
    (13.115, -34.696, -5.366, 11.16, -34.683, -8.64),
    (22.937, -27.254, -11.003, 23.368, -26.157, -8.832),
    (4.979, -3.451, 37.528, 4.99, 2.266, 36.883),
    (30.168, -0.958, -21.873, 31.602, -2.759, -21.613),
    (2.1, 0.8, -0.4, 20.1, 24.3, -17.2),
)
STEP = 1.0e-3
FORCE_ERROR = 1.0e-9
PRODUCT_ERROR = 1.0e-6


def main() -> int:
    api = _load_api()
    pointer = ctypes.POINTER(ctypes.c_double)
    api.potlibc_hessian_vector_product.argtypes = [
        ctypes.c_void_p, ctypes.c_size_t, pointer, pointer, pointer
    ]
    failures = 0
    for name in ("clh2dima", "clh2dims"):
        handle = ctypes.c_void_p()
        if api.potlibc_create(name.encode(), ctypes.byref(handle)):
            raise SystemExit(f"{name} was not created")

        def evaluate(x: list[float]) -> list[float]:
            """The energy and the nine forces."""
            energy, force = ctypes.c_double(), VECTOR()
            if api.potlibc_evaluate(
                handle, 1, VECTOR(*x), ctypes.byref(energy), force
            ):
                raise SystemExit(f"{name} has no force at {x}")
            return [energy.value, *force]

        for shape in SHAPES:
            x = [0.0, 0.0, 0.0, *shape]
            force = evaluate(x)[1:]
            for k in range(9):
                near, far = (
                    [
                        (p - m) / (2.0 * step)
                        for p, m in zip(
                            *(
                                evaluate([c + s * (j == k) for j, c in enumerate(x)])
                                for s in (step, -step)
                            )
                        )
                    ]
                    for step in (STEP, 2.0 * STEP)
                )
                slope, *column = ((4.0 * a - b) / 3.0 for a, b in zip(near, far))
                product = VECTOR()
                direction = VECTOR(*(float(j == k) for j in range(9)))
                if api.potlibc_hessian_vector_product(
                    handle, 1, VECTOR(*x), direction, product
                ):
                    raise SystemExit(f"{name} has no product at {x}")
                error = abs(slope + force[k])
                curvature = max(abs(a + b) for a, b in zip(column, product))
                if error > FORCE_ERROR or curvature > PRODUCT_ERROR:
                    print(f"{name} {shape}, coordinate {k + 1}: the force is off by "
                          f"{error:.1e} and the product by {curvature:.1e}")
                    failures += 1
        api.potlibc_destroy(handle)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
