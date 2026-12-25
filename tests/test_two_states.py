#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check that the surfaces with two states return their ground state.

The deposits give the elements of a diabatic matrix. U11 describes the
reactants, and its forces agree with it, so the consistency checks pass for it.
The references are the elements that the deposit returns, compiled with gfortran
at a shape where both states mix, and their lowest eigenvalue from LAPACK. The
ground states that nah26-der, lifhd and the nah2-7 files offer are the same to
all digits given here.

gfortran compiles five deposits only after a change to a line that computes
nothing: lifhjs declares three variables twice, a header line of nah2-7ld,
nah2-7s and nah2-7sd lacks its comment mark, and brh2so declares RR(N,3) before
the ENTRY that brings N. lifhj has a debug line and needs -fd-lines-as-comments.
"""

from __future__ import annotations

import ctypes

from test_atom_order import _load_api
from test_h3plus import (
    DIRECTION, NONFINITE_RESULT, _elements, _evaluate, _product, _slope,
)


# Surfaces, a shape in bohr, the lowest eigenvalue and the elements U11, U12
# and U22 in hartree
REFERENCES = [
    (["lifhj"],
     [[0.0, 0.0, 0.0], [3.51, 0.0, 0.0], [2.92, 1.72, 0.0]], -0.00356592305737,
     [0.02559514395635, 0.02922198955988, 0.02571711632647]),
    (["lifhjs"],
     [[0.0, 0.0, 0.0], [3.51, 0.0, 0.0], [2.92, 1.72, 0.0]], -0.00350493917748,
     [0.02565056119182, 0.02922198955988, 0.02578369120173]),
    (["lifhd"],
     [[0.0, 0.0, 0.0], [2.97, 0.0, 0.0], [2.72, 1.85, 0.0]], 0.00459894312473,
     [0.03848025864402, 0.03319619468390, 0.03712387093824]),
    (["mch-sb"],
     [[0.0, 0.0, 0.0], [4.19, 0.0, 0.0], [4.21, 1.77, 0.0]], -0.00004690908722,
     [0.00174486650672, 0.00682855359204, 0.02597707757554]),
    (["mch-sl"],
     [[0.0, 0.0, 0.0], [3.67, 0.0, 0.0], [3.05, 1.88, 0.0]], 0.01852431842644,
     [0.02016900963847, 0.00272109173294, 0.02302628217802]),
    (["mch-tl"],
     [[0.0, 0.0, 0.0], [3.18, 0.0, 0.0], [3.62, 2.25, 0.0]], 0.05000876175976,
     [0.06684457721069, 0.01689737458794, 0.06696792057195]),
    (["mch-wb"],
     [[0.0, 0.0, 0.0], [4.69, 0.0, 0.0], [2.61, 1.5, 0.0]], 0.01832771772106,
     [0.09693273476292, -0.00134467290792, 0.01835072064501]),
    (["mch-wl"],
     [[0.0, 0.0, 0.0], [5.21, 0.0, 0.0], [2.82, 1.01, 0.0]], 0.01857219662685,
     [0.10056754465073, -0.00126274488748, 0.01859164315265]),
    (["mxh-sbd"],
     [[0.0, 0.0, 0.0], [3.88, 0.0, 0.0], [2.9, 1.71, 0.0]], 0.00873820223933,
     [0.01899520028679, 0.00993818263038, 0.01836747910354]),
    (["mxh-sld"],
     [[0.0, 0.0, 0.0], [3.88, 0.0, 0.0], [2.9, 1.71, 0.0]], 0.01139267215621,
     [0.01899520028679, 0.00728190675733, 0.01836747910354]),
    (["mxh-wld"],
     [[0.0, 0.0, 0.0], [3.96, 0.0, 0.0], [2.78, 1.61, 0.0]], 0.01606933097087,
     [0.02340762119612, 0.00242998152577, 0.01687398846388]),
    (["nafh1v", "nafh1v2001"],
     [[0.0, 0.0, 0.0], [2.49, 0.0, 0.0], [1.67, 1.92, 0.0]], 0.02492704253146,
     [0.03784258814193, 0.01472023889068, 0.04170414506620]),
    (["nafh2d"],
     [[0.0, 0.0, 0.0], [3.19, 0.0, 0.0], [3.04, 1.9, 0.0]], 0.03595137602347,
     [0.07133055764822, 0.03520979426618, 0.07099259391866]),
    (["nafh2v"],
     [[0.0, 0.0, 0.0], [3.51, 0.0, 0.0], [3.23, 2.05, 0.0]], 0.02888826371333,
     [0.06283490896621, 0.03314396250970, 0.06124852325183]),
    (["nah25f", "nah25f2001"],
     [[0.0, 0.0, 0.0], [5.01, 0.0, 0.0], [2.98, 0.88, 0.0]], 0.07169363132857,
     [0.08490916750677, 0.01369729488127, 0.08589024692816]),
    (["nah25g", "nah25g2001"],
     [[0.0, 0.0, 0.0], [5.01, 0.0, 0.0], [2.98, 0.88, 0.0]], 0.07091367656674,
     [0.08472555977959, 0.01369819911617, 0.08449912730756]),
    (["nah26-der"],
     [[0.0, 0.0, 0.0], [2.82, 0.0, 0.0], [7.55, 3.14, 0.0]], 0.12338372514936,
     [0.19507849286929, 0.05187544795450, 0.16091871111921]),
    (["nah2-7l", "nah2-7ld", "nah2-7l2001"],
     [[0.0, 0.0, 0.0], [3.52, 0.0, 0.0], [5.55, 1.83, 0.0]], 0.09273066651002,
     [0.11665057715258, 0.02446157393196, 0.11774616962667]),
    (["nah2-7s", "nah2-7sd", "nah2-7s2001"],
     [[0.0, 0.0, 0.0], [3.52, 0.0, 0.0], [5.55, 1.83, 0.0]], 0.09280990677620,
     [0.11674518450183, 0.02446157393196, 0.11780934927642]),
    (["yrh-der"],
     [[0.0, 0.0, 0.0], [4.72, 0.0, 0.0], [3.8, 1.91, 0.0]], 0.01443350874071,
     [0.01745710729772, 0.00728303638123, 0.03197638618634]),
    (["brh2so", "brh2secd", "brh2so2001"],
     [[0.0, 0.0, 0.0], [5.73, 0.0, 0.0], [6.91, 1.09, 0.0]], 0.00835649022007,
     [0.01159050550849, -0.00791344522053, 0.02772022529034]),
]

# Shapes where the coupling is zero and both states have the same energy. The
# hydrogen atoms of NaH2 lie at (d, h) and (d, -h).
SYMMETRIC_CROSSINGS = [
    (["nah25f", "nah25f2001"], 3.6669151359805787, 1.0),
    (["nah25g", "nah25g2001"], 3.7269864035209586, 1.0),
    (["nah26-der"], 3.6619817658916736, 1.1),
    (["nah2-7l", "nah2-7ld", "nah2-7l2001"], 3.6217366038909202, 1.1),
    (["nah2-7s", "nah2-7sd", "nah2-7s2001"], 3.6212093621040915, 1.1),
]
CROSSINGS = [
    (surface, [0.0, 0.0, 0.0, d, h, 0.0, d, -h, 0.0])
    for surfaces, d, h in SYMMETRIC_CROSSINGS for surface in surfaces
] + [
    (surface, [0.0, 0.0, 0.0, 3.6, 0.0, 0.0, *third, 0.0])
    for surface, third in (
        ("mch-sb", (2.5136733022057034, 1.5512440338104339)),
        ("mch-sl", (2.5136733022057043, 1.5512440338104334)),
        ("mch-tl", (2.6574409868796653, 1.6416908390040432)),
        ("mch-wb", (2.5136733022057003, 1.5512440338104350)),
        ("mch-wl", (2.5136733022057034, 1.5512440338104336)),
    )
]


def _failures(
    api, handle, surface_id: str, x: list[float], lowest: float,
    elements: list[float],
) -> list[str]:
    failures = []
    found = _elements(surface_id, x, states=2)
    if max(abs(a - b) for a, b in zip(found, elements)) > 1.0e-12:
        failures.append(f"the matrix is {found}, not {elements}")
    status, energy, force = _evaluate(api, handle, x)
    if status or not abs(energy - lowest) <= 1.0e-12:
        failures.append(
            f"status {status}, energy {energy:.14g} instead of {lowest:.14g}"
        )
    status, product = _product(api, handle, x)
    for index in range(9):
        unit = [float(index == other) for other in range(9)]
        slope = _slope(lambda y: _evaluate(api, handle, y)[1], x, unit)
        if not abs(force[index] + slope) <= 1.0e-8:
            failures.append(f"force {index} is {force[index]}, not {-slope}")
        slope = _slope(lambda y: _evaluate(api, handle, y)[2][index], x, DIRECTION)
        if status or not abs(product[index] + slope) <= 1.0e-6:
            failures.append(f"product {index} is {product[index]}, not {-slope}")
    return failures


def _crossing_failures(api, handle, x: list[float]) -> list[str]:
    failures = []
    status = _evaluate(api, handle, x)[0], _product(api, handle, x)[0]
    if status != (NONFINITE_RESULT, NONFINITE_RESULT):
        failures.append(f"status {status} at the crossing")
    x = [*x[:3], x[3] + 1.0e-6, *x[4:]]
    if _evaluate(api, handle, x)[0]:
        failures.append("no force next to the crossing")
    return failures


def _open(api, surface_id: str) -> ctypes.c_void_p:
    handle = ctypes.c_void_p()
    status = api.potlibc_create(surface_id.encode(), ctypes.byref(handle))
    if status:
        raise SystemExit(f"{surface_id}: creation returned status {status}")
    return handle


def main() -> int:
    api = _load_api()
    api.potlibc_hessian_vector_product.argtypes = [
        ctypes.c_void_p, ctypes.c_size_t, *[ctypes.POINTER(ctypes.c_double)] * 3
    ]
    failures = []
    count = 0
    for surfaces, shape, lowest, elements in REFERENCES:
        x = [value for atom in shape for value in atom]
        for surface_id in surfaces:
            handle = _open(api, surface_id)
            failures += [
                f"{surface_id}: {failure}"
                for failure in _failures(
                    api, handle, surface_id, x, lowest, elements
                )
            ]
            # The coupling of some surfaces falls below 1e-100 hartree.
            for side in range(3, 31):
                far = [0.0, 0.0, 0.0, 1.5 * side, 0.0, 0.0, 0.4, side, 0.0]
                if _evaluate(api, handle, far)[0] or _product(api, handle, far)[0]:
                    failures.append(f"{surface_id}: no product at {far}")
            api.potlibc_destroy(handle)
            count += 1
    for surface_id, x in CROSSINGS:
        handle = _open(api, surface_id)
        failures += [
            f"{surface_id}: {failure}"
            for failure in _crossing_failures(api, handle, x)
        ]
        api.potlibc_destroy(handle)
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"{count} surfaces with two states return the ground state")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
