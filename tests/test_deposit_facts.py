#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check the charge, spin and reference geometry of every surface.

The library must publish what data/surfaces.json records, or say "unknown" and
"none". Each geometry must have a finite energy, and the energy that the
deposit prints for it where it prints one.
"""

from __future__ import annotations

import ctypes
import json
import math
import zipfile
from pathlib import Path

from test_atom_order import ROOT, PotlibcMetadata, _load_api


VENDOR = ROOT / "upstream" / "potlib2023"
UNKNOWN_CHARGE = -(2**31)
CHARGE_SOURCES = {"unknown": 0, "stated": 1, "formula": 2}
GEOMETRY_SOURCES = {"surface": 1, "system": 2}
CLUSTER_SIZE = 6
EV = 27.2114
SHORTEST_BOND = 1.3

IONS = {"h3pluskbnn", "h3pluskbnnd", "h3plusuno", "h3plusunod"}
UNKNOWN_FAMILIES = ("chc", "mch-", "mxh-", "yrh-", "sioh")

# Energies in hartree that the deposit prints for the published geometry:
# n4pes.out, n4pes-gpip-v2/test.out, geom.out of pes-shell, test.out of
# pes-h3cl and test.dat of ho3-pes, with the last printed digit.
PRINTED_ENERGIES = {
    "n4pes-gpip-v2-package": (-217.9263560254, 1.0e-9),
    "pes-shell": (-248.37253842, 1.0e-8),
    "pes-h3cl": (-0.02689397 / EV, 1.0e-7),
    "ho3-pes": (-0.00043998 / EV, 1.0e-8),
}
# Surfaces of the same system and author agree at the saddle point only when
# every hydrogen is in its place: the fit depends on the handedness.
SAME_ENERGY = [
    ["ch5jg2", "ch5jg2001", "ch5jg2001x", "ch5jg2x", "ch5jgx", "ch5jg2008",
     "ch5jg2008x"],
    ["ih2rmc1d", "ih2rmc3d", "ih2rmc1d2001", "ih2rmc3d2001"],
    ["f2h2s2", "f2h2s2-2001"],
    ["f2h2sqsbde", "f2h2sqsbde2001"],
]
# Largest force in hartree/bohr at a point that is stationary on the surface.
STATIONARY = {
    "ch5jg2001": 2.0e-5,
    "ch5jg2008": 2.0e-5,
    "ch5jg2008x": 2.0e-5,
    "ih2rmc3d": 1.0e-6,
    "h2o2": 1.0e-5,
    "ho3-pes": 1.0e-5,
}


class State(ctypes.Structure):
    _fields_ = [
        ("charge", ctypes.c_int),
        ("charge_source", ctypes.c_int),
        ("charge_reference", ctypes.c_char_p),
        ("multiplicity", ctypes.c_int),
        ("multiplicity_reference", ctypes.c_char_p),
    ]


class Geometry(ctypes.Structure):
    _fields_ = [
        ("source", ctypes.c_int),
        ("coordinates", ctypes.POINTER(ctypes.c_double)),
        ("description", ctypes.c_char_p),
        ("reference", ctypes.c_char_p),
    ]


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def _check_state(name: str, state: State, record: dict) -> None:
    charge, spin = record["charge"], record["multiplicity"]
    expected = UNKNOWN_CHARGE if charge["value"] is None else charge["value"]
    _require(state.charge == expected, f"charge {state.charge}, not {expected}")
    _require(
        state.charge_source == CHARGE_SOURCES[charge["source"]],
        f"charge source {state.charge_source}, not {charge['source']}",
    )
    _require(
        state.charge_reference.decode() == charge["reference"] != "",
        "the charge has no reference",
    )
    _require((name in IONS) == (state.charge == 1), "an ion has another charge")
    _require(
        name.startswith(UNKNOWN_FAMILIES) == (state.charge == UNKNOWN_CHARGE),
        "a surface of model atoms has a charge",
    )
    _require(
        state.multiplicity == (spin["value"] or 0),
        f"multiplicity {state.multiplicity}, not {spin['value']}",
    )
    _require(
        state.multiplicity_reference.decode() == spin["reference"]
        and bool(spin["reference"]) == (state.multiplicity > 0),
        "the multiplicity and its reference do not go together",
    )


def _check_geometry(
    api: ctypes.CDLL,
    handle: ctypes.c_void_p,
    metadata: PotlibcMetadata,
    geometry: Geometry,
    record: dict | None,
) -> tuple[float, float] | None:
    """Check one geometry and return its energy and largest force."""
    size = 3 * metadata.atom_count
    published = metadata.reference_geometry[:size]
    if record is None:
        _require(
            geometry.source == 0 and not geometry.coordinates
            and not geometry.description and not geometry.reference,
            "a surface without a geometry describes one",
        )
        _require(not any(published), "an undocumented geometry is published")
        return None
    _require(
        geometry.source == GEOMETRY_SOURCES[record["source"]]
        and geometry.description.decode() == record["description"]
        and geometry.reference.decode() == record["reference"],
        "the geometry has another source than the catalogue says",
    )
    _require(
        geometry.coordinates[:size] == record["coordinates_bohr"] == published,
        "the coordinates differ from the catalogue",
    )
    atoms = [published[index:index + 3] for index in range(0, size, 3)]
    shortest = min(
        math.dist(atoms[i], atoms[j]) for i in range(len(atoms)) for j in range(i)
    )
    _require(shortest > SHORTEST_BOND, f"two atoms are {shortest} bohr apart")
    energy, force = ctypes.c_double(), (ctypes.c_double * size)()
    status = api.potlibc_evaluate(
        handle, 1, geometry.coordinates, ctypes.byref(energy), force
    )
    _require(status == 0, f"the surface has no energy there ({status})")
    return energy.value, max(map(abs, force))


def _printed_energy(name: str, reference: str) -> tuple[float, float] | None:
    """Read the energy that the deposit prints for the published geometry."""
    if name in PRINTED_ENERGIES:
        return PRINTED_ENERGIES[name]
    file, _, member = reference.partition(" (")
    if not file.endswith("_test.zip"):
        return None
    output = member.split(")", 1)[0].removesuffix(".data") + ".out"
    with zipfile.ZipFile(VENDOR / file) as package:
        lines = package.read(output).decode("latin-1").splitlines()
    first = next(line.split() for line in lines if line.split()[:1] == ["1"])
    return float(first[1]) / EV, 1.0e-7


def _check_surface(api: ctypes.CDLL, record: dict) -> tuple[float, float] | None:
    name, handle = record["id"], ctypes.c_void_p()
    if record["atom_count"]["kind"] == "fixed":
        status = api.potlibc_create(name.encode(), ctypes.byref(handle))
    else:
        status = api.potlibc_create_sized(
            name.encode(), ctypes.c_size_t(CLUSTER_SIZE), ctypes.byref(handle)
        )
    _require(status == 0, f"cannot create a handle ({status})")
    try:
        metadata, state, geometry = PotlibcMetadata(), State(), Geometry()
        _require(
            api.potlibc_get_metadata(handle, ctypes.byref(metadata)) == 0
            and api.potlibc_get_electronic_state(handle, ctypes.byref(state)) == 0
            and api.potlibc_get_reference_geometry(
                handle, ctypes.byref(geometry)) == 0,
            "a getter fails",
        )
        _check_state(name, state, record["electronic_state"])
        result = _check_geometry(
            api, handle, metadata, geometry, record["reference_geometry"]
        )
    finally:
        api.potlibc_destroy(handle)
    if result is None or record["reference_geometry"]["source"] != "surface":
        return result
    printed = _printed_energy(name, record["reference_geometry"]["reference"])
    if printed is not None:
        _require(
            abs(result[0] - printed[0]) <= printed[1],
            f"energy {result[0]}, but the deposit prints {printed[0]}",
        )
    return result


def main() -> int:
    api = _load_api()
    api.potlibc_get_electronic_state.argtypes = [
        ctypes.c_void_p, ctypes.POINTER(State)
    ]
    api.potlibc_get_reference_geometry.argtypes = [
        ctypes.c_void_p, ctypes.POINTER(Geometry)
    ]
    records = json.loads((ROOT / "data" / "surfaces.json").read_text())["surfaces"]
    failures, results = [], {}
    for record in records:
        try:
            result = _check_surface(api, record)
        except ValueError as error:
            failures.append(f"{record['id']}: {error}")
            continue
        if result is not None:
            results[record["id"]] = result
    if failures:
        raise SystemExit("\n".join(failures))
    for group in SAME_ENERGY:
        energies = [results[name][0] for name in group]
        if max(energies) - min(energies) > 1.0e-8:
            failures.append(f"{group} disagree: {energies}")
    for name, bound in STATIONARY.items():
        if results[name][1] > bound:
            failures.append(f"{name}: force {results[name][1]} at its own minimum "
                            "or saddle point")
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"{len(records)} surfaces checked, {len(results)} reference geometries")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
