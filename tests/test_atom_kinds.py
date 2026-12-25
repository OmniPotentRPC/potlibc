#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check that an atomic number of zero always comes with a pseudo-atom mark."""

from __future__ import annotations

import ctypes
import json
import math
import os
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
KINDS = {"element": 0, "group": 1, "model": 2}
MASS_SOURCES = {"stated": 1, "inferred": 2, "not stated": 3}
MASS_OF_ELEMENT = 0
ATOM_INDEX_ERROR = 15
UNSUPPORTED = 10
# Surfaces that stop the program. Their atoms are still unknown here.
UNKNOWN = {"nich4", "niheam5", "niheam6", "niheam7"}
CLUSTER_SIZE = 6

# Labels and masses that the sources and publications give.
ALC = [("A*", "group", 15.0), ("H", "element", None), ("C*", "group", 15.0)]
MXH = [("M*", "model", 6.04695), ("H", "element", None), ("X*", "model", 2.01565)]
MCH = [("M*", "model", None), ("H", "element", None), ("X*", "model", None)]
YRH = [("Y*", "model", 10.0), ("R*", "model", 6.0), ("H", "element", None)]
INFERRED = {"chc", "chc5m0", "chc6m0", "chc7m10"}
PSEUDO = {
    **{
        name: ALC
        for name in (
            "chc", "chc5m0", "chc6m0", "chc7m0", "chc7m1", "chc7m10",
            "chc7m4", "chc7m5", "chc7m7", "chc7p2", "chc7p3", "chc7p5",
        )
    },
    **{f"mxh-{name}": MXH for name in ("sbd", "sld", "wld")},
    **{f"mch-{name}": MCH for name in ("sb", "sl", "tl", "wb", "wl")},
    "yrh-der": YRH,
}


class Metadata(ctypes.Structure):
    _fields_ = [
        ("surface_id", ctypes.c_char_p),
        ("atom_count", ctypes.c_size_t),
        ("atomic_numbers", ctypes.POINTER(ctypes.c_int)),
        ("reference_geometry", ctypes.POINTER(ctypes.c_double)),
        ("atom_ordering", ctypes.c_char_p),
        ("length_unit", ctypes.c_char_p),
        ("energy_unit", ctypes.c_char_p),
        ("force_unit", ctypes.c_char_p),
        ("capabilities", ctypes.c_uint32),
    ]


class Atom(ctypes.Structure):
    _fields_ = [
        ("label", ctypes.c_char_p),
        ("description", ctypes.c_char_p),
        ("atomic_number", ctypes.c_int),
        ("kind", ctypes.c_int),
        ("mass", ctypes.c_double),
        ("mass_source", ctypes.c_int),
        ("mass_reference", ctypes.c_char_p),
    ]


def _load_api() -> ctypes.CDLL:
    root = Path(os.environ["POTLIBC_PLUGIN_DIR"])
    libraries = [p for p in sorted(root.glob("libpotlibc.so*")) if p.is_file()]
    if not libraries:
        raise SystemExit("cannot locate the potlibc library in the build tree")
    api = ctypes.CDLL(str(libraries[0]))
    api.potlibc_destroy.argtypes = [ctypes.c_void_p]
    api.potlibc_destroy.restype = None
    api.potlibc_create_sized.argtypes = [
        ctypes.c_char_p, ctypes.c_size_t, ctypes.POINTER(ctypes.c_void_p)
    ]
    api.potlibc_get_atom.argtypes = [
        ctypes.c_void_p, ctypes.c_size_t, ctypes.POINTER(Atom)
    ]
    return api


def _same_mass(actual: float, expected: float | None) -> bool:
    return math.isnan(actual) if expected is None else actual == expected


def _expected_numbers(record: dict, count: int) -> list[int]:
    metadata = record["atomic_metadata"]
    if metadata["kind"] == "homonuclear-variable":
        return [metadata["number"]] * count
    numbers = metadata["numbers"]
    return [numbers[index % len(numbers)] for index in range(count)]


def _check_atom(
    name: str, atom: Atom, number: int, expected: tuple | None, ordering: str
) -> None:
    if atom.atomic_number != number:
        raise ValueError(f"atomic number {atom.atomic_number}, not {number}")
    if (atom.atomic_number == 0) != (atom.kind != KINDS["element"]):
        raise ValueError("an atomic number of zero has no pseudo-atom mark")
    if expected is None:
        if atom.mass_source != MASS_OF_ELEMENT or not math.isnan(atom.mass):
            raise ValueError("an element carries a mass")
        return
    label, kind, mass = expected
    if (atom.label.decode(), atom.kind) != (label, KINDS[kind]):
        raise ValueError(f"published as {atom.label!r}, kind {atom.kind}")
    if kind == "element":
        return
    source = "inferred" if name in INFERRED else "stated"
    if mass is None:
        source = "not stated"
    if atom.mass_source != MASS_SOURCES[source]:
        raise ValueError(f"mass source {atom.mass_source}, not {source}")
    if not _same_mass(atom.mass, mass):
        raise ValueError(f"mass {atom.mass}, not {mass}")
    if bool(atom.mass_reference) != (mass is not None):
        raise ValueError("the mass and its publication do not go together")
    note = "mass not stated" if mass is None else f"mass {mass:g} u"
    text = f"{label} (pseudo-atom: {atom.description.decode()}, {note}"
    if text not in ordering:
        raise ValueError(f"the atom order does not contain {text!r}")


def _check_surface(api: ctypes.CDLL, record: dict) -> int:
    name = record["id"]
    handle = ctypes.c_void_p()
    if record["atom_count"]["kind"] == "fixed":
        status = api.potlibc_create(name.encode(), ctypes.byref(handle))
    else:
        status = api.potlibc_create_sized(
            name.encode(), CLUSTER_SIZE, ctypes.byref(handle)
        )
    if status:
        raise ValueError(f"cannot create a handle ({status})")
    try:
        metadata = Metadata()
        api.potlibc_get_metadata(handle, ctypes.byref(metadata))
        count = metadata.atom_count
        atom = Atom()
        if api.potlibc_get_atom(handle, count, ctypes.byref(atom)) != (
            ATOM_INDEX_ERROR
        ):
            raise ValueError("an atom index past the end is accepted")
        if name in UNKNOWN:
            if api.potlibc_get_atom(handle, 0, ctypes.byref(atom)) != UNSUPPORTED:
                raise ValueError("an unknown atom is described")
            return 0
        numbers = _expected_numbers(record, count)
        pseudo = PSEUDO.get(name)
        for index, number in enumerate(numbers):
            if metadata.atomic_numbers[index] != number:
                raise ValueError(f"atom {index + 1} is not {number}")
            if api.potlibc_get_atom(handle, index, ctypes.byref(atom)):
                raise ValueError(f"atom {index + 1} has no description")
            _check_atom(
                name, atom, number, pseudo and pseudo[index],
                metadata.atom_ordering.decode(),
            )
        return numbers.count(0)
    finally:
        api.potlibc_destroy(handle)


def main() -> int:
    api = _load_api()
    records = json.loads((ROOT / "data" / "surfaces.json").read_text())["surfaces"]
    failures = []
    pseudo_atoms = 0
    for record in records:
        try:
            pseudo_atoms += _check_surface(api, record)
        except ValueError as error:
            failures.append(f"{record['id']}: {error}")
    if failures:
        raise SystemExit("\n".join(failures))
    if pseudo_atoms != 2 * len(PSEUDO):
        raise SystemExit(f"{pseudo_atoms} pseudo-atoms, not {2 * len(PSEUDO)}")
    print(f"{len(records)} surfaces checked, {pseudo_atoms} pseudo-atoms marked")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
