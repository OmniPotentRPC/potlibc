#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check that surfaces accept the atom order that their metadata publishes.

Each molecule is built near its equilibrium geometry, and its atoms are handed
to the surface in the order that ``potlibc_get_metadata`` reports. Handing the
same molecule over in the rejected order must give a clearly worse energy or
force, which holds only when the deposited source uses the published order.
"""

from __future__ import annotations

import ctypes
import json
import math
import os
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
BOHR_TO_ANGSTROM = 0.529177210903
SYMBOLS = {
    1: "H", 6: "C", 7: "N", 8: "O", 9: "F", 14: "SI", 16: "S", 17: "CL",
    32: "GE", 35: "BR", 53: "I",
}
FORCE_LIMIT = 0.1
ENERGY_GAP = 0.04
FORCE_RATIO = 5.0
FAR = 12.0
ORIGIN = (0.0, 0.0, 0.0)

Vector = tuple[float, float, float]
Atoms = list[tuple[str, Vector]]


class PotlibcMetadata(ctypes.Structure):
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


def _move(point: Vector, unit: Vector, length: float) -> Vector:
    return (
        point[0] + length * unit[0],
        point[1] + length * unit[1],
        point[2] + length * unit[2],
    )


def _turn(degrees: float) -> Vector:
    angle = math.radians(degrees)
    return (math.cos(angle), math.sin(angle), 0.0)


def _hydrogens(
    center: Vector, side: float, length: float, tilt: float, *turns: float
) -> Atoms:
    """Hydrogens on a cone around x, ``tilt`` degrees from the ``side`` half."""
    along = side * math.cos(math.radians(tilt))
    across = math.sin(math.radians(tilt))
    return [
        ("H", _move(center, (along, across * _turn(turn)[0],
                             across * _turn(turn)[1]), length))
        for turn in turns
    ]


def _tetrahedral(center: str, length: float) -> Atoms:
    unit = 1.0 / math.sqrt(3.0)
    corners = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    return [(center, ORIGIN)] + [
        ("H", _move(ORIGIN, (unit * x, unit * y, unit * z), length))
        for x, y, z in corners
    ]


def _ammonia() -> Atoms:
    return [("N", ORIGIN)] + _hydrogens(ORIGIN, 1.0, 1.012, 67.9, 0, 120, 240)


def _far(first: str, second: str | None = None, length: float = 0.0) -> Atoms:
    atoms: Atoms = [(first, (FAR, 1.0, 0.0))]
    if second is not None:
        atoms.append((second, (FAR, 1.0, length)))
    return atoms


def _ethane() -> Atoms:
    right = (1.53, 0.0, 0.0)
    return [
        ("C", ORIGIN), *_hydrogens(ORIGIN, -1.0, 1.09, 70.5, 0, 120, 240),
        ("C", right), *_hydrogens(right, 1.0, 1.09, 70.5, 180, 300, 60),
    ]


def _methylamine() -> Atoms:
    nitrogen = (1.47, 0.0, 0.0)
    return [
        *_hydrogens(nitrogen, 1.0, 1.01, 69.0, 60, -60), ("N", nitrogen),
        ("C", ORIGIN), *_hydrogens(ORIGIN, -1.0, 1.09, 70.5, 0, 120, 240),
    ]


def _phenol(hetero: str, bond: float, hydrogen_bond: float, angle: float) -> Atoms:
    """C1-C6, the atom on C1, H on C2-C6, and the H on the hetero atom."""
    site = (1.395 + bond, 0.0, 0.0)
    return [
        *(("C", _move(ORIGIN, _turn(-60.0 * k), 1.395)) for k in range(6)),
        (hetero, site),
        *(("H", _move(ORIGIN, _turn(-60.0 * k), 2.480)) for k in range(1, 6)),
        ("H", _move(site, _turn(angle - 180.0), hydrogen_bond)),
    ]


def _thioanisole() -> Atoms:
    """C1-C6, H on C1, C2, C4, C5 and C6, S on C3, methyl C, methyl H."""
    turns = [120.0 - 60.0 * k for k in range(6)]
    sulfur = (1.395 + 1.77, 0.0, 0.0)
    axis = _turn(-77.0)
    side = _turn(-167.0)
    methyl = _move(sulfur, axis, 1.80)
    hydrogens = []
    for turn in (60.0, -60.0, 180.0):
        cosine, sine, _ = _turn(turn)
        along, across = _turn(70.5)[:2]
        hydrogens.append(("H", _move(methyl, (
            along * axis[0] + across * cosine * side[0],
            along * axis[1] + across * cosine * side[1],
            across * sine,
        ), 1.09)))
    return [
        *(("C", _move(ORIGIN, _turn(turn), 1.395)) for turn in turns),
        *(("H", _move(ORIGIN, _turn(turn), 2.480))
          for k, turn in enumerate(turns) if k != 2),
        ("S", sulfur), ("C", methyl), *hydrogens,
    ]


def _hydrogen_fluoride_dimer(first: str, second: str) -> Atoms:
    """The dimer minimum that both deposits quote."""
    light, heavy = 1.007825, 18.9984
    atoms: Atoms = []
    for center, length, axis in (
        (ORIGIN, 0.9232, _turn(9.0)),
        ((2.7221, 0.0, 0.0), 0.9210, _turn(-64.1)),
    ):
        ends = {
            "F": _move(center, axis, -length * light / (light + heavy)),
            "H": _move(center, axis, length * heavy / (light + heavy)),
        }
        atoms += [(first, ends[first]), (second, ends[second])]
    return atoms


def _hydroxyl() -> Atoms:
    return [("O", (FAR, 0.0, 0.0)), ("H", (FAR, 0.97, 0.0))]


WATER: Atoms = [
    ("O", ORIGIN), ("H", (0.7572, 0.5865, 0.0)), ("H", (-0.7572, 0.5865, 0.0)),
]
# The molecule in geom.xyz beside the N-methylacetamide source.
METHYLACETAMIDE: Atoms = [
    ("H", (-2.717766, -0.642915, 0.249237)),
    ("H", (-2.158979, 0.404982, -1.087668)),
    ("H", (-2.023781, 0.956513, 0.607155)),
    ("C", (-1.947102, 0.083172, -0.051805)),
    ("N", (-0.685041, -0.605758, 0.043229)),
    ("H", (-0.696114, -1.620318, 0.083625)),
    ("O", (1.595667, -0.752872, -0.070528)),
    ("C", (0.583822, -0.109080, 0.116263)),
    ("C", (0.536103, 1.369356, -0.003712)),
    ("H", (-0.057028, 1.731956, -0.858927)),
    ("H", (0.123763, 1.833791, 0.904641)),
    ("H", (1.573406, 1.702974, -0.101658)),
]
METHANE = _tetrahedral("C", 1.09)
SILANE = _tetrahedral("SI", 1.48)
GERMANE = _tetrahedral("GE", 1.525)
OXYGEN: Atoms = [("O", ORIGIN), ("O", (0.0, 0.0, 1.2075))]
NITROGEN: Atoms = [("N", ORIGIN), ("N", (0.0, 0.0, 1.0977))]
PEROXIDE: Atoms = [
    ("H", (-0.17, 0.95, 0.0)), ("O", ORIGIN), ("O", (1.45, 0.0, 0.0)),
    ("H", (1.62, -0.36, 0.88)),
]

# (published order, rejected order, molecule, surfaces)
CASES: list[tuple[str, str, Atoms, list[str]]] = [
    ("H C H H H O H", "C H H H H O H",
     METHANE + _far("O", "H", 0.97),
     ["ch4oh2014", "ch4oh2001"]),
    ("H GE H H H O H", "GE H H H H O H",
     GERMANE + _far("O", "H", 0.97), ["geh4oh-2014"]),
    ("H C H H H C N", "C H H H H C N",
     METHANE + _far("C", "N", 1.17), ["ch4cn-2016"]),
    ("H C H H H CL", "C H H H H CL",
     METHANE + _far("CL"), ["ch4cl2001", "ch4cl2005"]),
    ("H C H H H BR", "C H H H H BR",
     METHANE + _far("BR"), ["ch4br"]),
    ("H C H H H F", "C H H H H F",
     METHANE + _far("F"), ["ch4f-noso", "ch4f-so", "ch4f2006"]),
    ("H C H H H O", "C H H H H O",
     METHANE + _far("O"),
     ["ch4o-2014", "ch4o01-2001", "ch4o95-2001", "ch4o98-2001"]),
    ("H C H H H H", "C H H H H H",
     METHANE + _far("H"),
     ["ch52008", "ch5jg2", "ch5jg2001", "ch5jg2001x", "ch5jg2x", "ch5jj2",
      "ch5jj2001"]),
    ("C H H H H H", "H C H H H H",
     METHANE + _far("H"), ["ch5jg2008", "ch5jg2008x"]),
    ("H SI H H H CL", "SI H H H H CL",
     SILANE + _far("CL"), ["sih4cl"]),
    ("H SI H H H H", "SI H H H H H",
     SILANE + _far("H"), ["sih5-1-2001", "sih5-2-2001"]),
    ("H GE H H H H", "GE H H H H H",
     GERMANE + _far("H"), ["geh5-2001"]),
    ("H N H H H", "N H H H H",
     _ammonia() + _far("H"), ["nh42001", "nh42009"]),
    ("H N H H CL", "CL N H H H",
     _ammonia() + _far("CL"), ["clnh3-2012"]),
    ("H N H H C N", "N H H H C N",
     _ammonia() + _far("C", "N", 1.17), ["nh3cn"]),
    ("H N H H O H", "N H H H O H",
     _ammonia() + _far("O", "H", 0.97), ["nh3oh-2013"]),
    ("C H H H C H H H H", "C C H H H H H H H",
     _ethane() + _far("H"), ["c2h7", "c2h7pot5"]),
    ("H H N C H H H", "C H H H N H H",
     _methylamine(), ["ch3nh2"]),
    ("H F H F", "F F H H",
     _hydrogen_fluoride_dimer("H", "F"),
     ["f2h2s2-2001", "f2h2sqsbde2001"]),
    ("F H F H", "F F H H",
     _hydrogen_fluoride_dimer("F", "H"),
     ["f2h2s2", "f2h2sqsbde", "bjkkl"]),
    ("O O N N", "N N O O",
     OXYGEN + _far("N", "N", 1.0977),
     ["n2o2-3a-mb-pip-meg2", "pes-n2o2-triplet-umn-v1"]),
    ("O N N", "N N O",
     NITROGEN + _far("O"),
     [f"n2o-{state}-{fit}" for state in ("3ap", "3app")
      for fit in ("mb-pip-meg2", "gpip")]
     + ["pes-n2o-3ap-umn-v1", "pes-n2o-3app-umn-v1"]),
    ("O O N", "N O O",
     OXYGEN + _far("N"),
     [f"no2-{state}ap-{fit}" for state in "246"
      for fit in ("mb-pip-meg", "pip-nn")]),
    ("H H F O", "O H H F", WATER + _far("F"), ["fh2o-pipnn", "soc-fh2o-nn"]),
    ("H O O O", "O O O H", OXYGEN + _hydroxyl(), ["ho3-pes"]),
    ("H H H O O", "O O H H H", WATER + _hydroxyl(), ["h3o2-pipnn"]),
    ("H H H CL", "CL H H H",
     # The source takes the first two hydrogens as the H2 molecule.
     [("H", (FAR, 0.0, 0.0)), ("H", (FAR, 0.742, 0.0)),
      ("CL", ORIGIN), ("H", (1.275, 0.0, 0.0))], ["pes-h3cl"]),
    ("H H H C N H O C C H H H", "C C C N O H H H H H H H",
     METHYLACETAMIDE, ["pes-shell"]),
    ("H O O H", "H H O O", PEROXIDE, ["h2o2"]),
    ("H CL CL", "CL CL H",
     [("CL", ORIGIN), ("CL", (0.0, 0.0, 1.988))] + _far("H"),
     ["hcl2lep", "hcl2lep2001"]),
    ("H F F", "F F H",
     [("F", ORIGIN), ("F", (0.0, 0.0, 1.418))] + _far("H"),
     ["hf2eleps", "hf2eleps2001"]),
    ("I H I", "I I H",
     [("H", ORIGIN), ("I", (0.0, 0.0, 1.609))] + _far("I"),
     ["ihielepsa", "ihielepsa2001", "ihielepsb", "ihielepsb2001"]),
    ("C C H H H H H H F", "H H H H H H C C F",
     _ethane() + _far("F"), ["c2h6f-rev2019"]),
    ("C C H H H H H H CL", "H H H H H H C C CL",
     _ethane() + _far("CL"), ["c2h6cl-rev2019"]),
    ("C C H H H H H H H", "H H H H H H C C H",
     _ethane() + _far("H"), ["c2h6h-rev2019"]),
    ("C C H H H H H H O", "H H H H H H C C O",
     _ethane() + _far("O"), ["c2h6o-v2020"]),
    ("C C H H H H H H O H", "H H H H H H C C O H",
     _ethane() + _far("O", "H", 0.97), ["c2h6oh-v2020"]),
    ("C C C C C C O H H H H H H", "C C C C C C H H H H H H O",
     _phenol("O", 1.36, 0.96, 109.0),
     ["phoh-aprp"]),
    ("C C C C C C S H H H H H H", "C C C C C C H H H H H S H",
     _phenol("S", 1.77, 1.34, 96.0),
     ["phsh-aprp"]),
    ("C C C C C C H H H H H S C H H H", "C C C C C C C H H H H H H H H S",
     _thioanisole(),
     [f"phsch3-{name}" for name in
      ("aprp", "ia", "ii", "iii", "s-1-8", "s-2-0", "s-2-2", "s-2-5")]),
]
# The generated adapters of these surfaces give a zero energy at every geometry,
# so only the published order can be checked.
ORDER_ONLY = {
    "H C H H H CL": ["ch4cl"],
    "H C H H H O": ["ch4o00", "ch4o98"],
    "H C H H H O H": ["ch4oh"],
    "H C H H H H": ["ch5jgx", "ch5jj"],
    "H H H H C H": ["ch5j1", "ch5j2"],
    "H GE H H H H": ["geh5"],
    "H N H H H": ["nh4"],
    "H SI H H H H": ["sih5-2"],
}


def _load_api() -> ctypes.CDLL:
    build_root = Path(os.environ["POTLIBC_PLUGIN_DIR"])
    libraries = sorted(build_root.glob("libpotlibc.so*")) + sorted(
        build_root.glob("libpotlibc*.dylib")
    )
    libraries = [path for path in libraries if path.is_file()]
    if not libraries:
        raise SystemExit("cannot locate the potlibc library in the build tree")
    api = ctypes.CDLL(str(libraries[0]))
    doubles = ctypes.POINTER(ctypes.c_double)
    api.potlibc_create.argtypes = [
        ctypes.c_char_p, ctypes.POINTER(ctypes.c_void_p)
    ]
    api.potlibc_destroy.argtypes = [ctypes.c_void_p]
    api.potlibc_destroy.restype = None
    api.potlibc_get_metadata.argtypes = [
        ctypes.c_void_p, ctypes.POINTER(PotlibcMetadata)
    ]
    api.potlibc_evaluate.argtypes = [
        ctypes.c_void_p, ctypes.c_size_t, doubles, doubles, doubles
    ]
    return api


def _published_order(api: ctypes.CDLL, handle: ctypes.c_void_p) -> list[str]:
    metadata = PotlibcMetadata()
    if api.potlibc_get_metadata(handle, ctypes.byref(metadata)) != 0:
        return []
    return [
        SYMBOLS.get(metadata.atomic_numbers[index], "?")
        for index in range(metadata.atom_count)
    ]


def _coordinates(order: list[str], molecule: Atoms) -> list[float]:
    """Hand out the atoms of each element in turn, slightly off symmetry."""
    pools: dict[str, list[Vector]] = {}
    for symbol, position in molecule:
        pools.setdefault(symbol, []).append(position)
    coordinates = [value for symbol in order for value in pools[symbol].pop(0)]
    return [
        (value + 0.001 * math.sin(7.0 * index + 1.0)) / BOHR_TO_ANGSTROM
        for index, value in enumerate(coordinates)
    ]


def _evaluate(
    api: ctypes.CDLL, handle: ctypes.c_void_p, order: list[str], molecule: Atoms
) -> tuple[float, float]:
    size = 3 * len(order)
    x = (ctypes.c_double * size)(*_coordinates(order, molecule))
    energy = ctypes.c_double()
    force = (ctypes.c_double * size)()
    if api.potlibc_evaluate(handle, 1, x, ctypes.byref(energy), force) != 0:
        raise SystemExit("potlibc_evaluate failed")
    return energy.value, max(abs(value) for value in force)


def _check(
    api: ctypes.CDLL,
    catalog: dict[str, list[str]],
    surface_id: str,
    expected: str,
    rejected: str,
    molecule: Atoms | None,
) -> str | None:
    listed = catalog[surface_id]
    if listed != expected.split():
        return f"catalog lists {' '.join(listed)}, not {expected}"
    handle = ctypes.c_void_p()
    if api.potlibc_create(surface_id.encode(), ctypes.byref(handle)) != 0:
        return "cannot create a handle"
    try:
        order = _published_order(api, handle)
        if order != expected.split():
            return f"metadata reports {' '.join(order)}, not {expected}"
        if molecule is None:
            return None
        energy, force = _evaluate(api, handle, order, molecule)
        wrong_energy, wrong_force = _evaluate(
            api, handle, rejected.split(), molecule
        )
    finally:
        api.potlibc_destroy(handle)
    result = (
        f"{expected} gives energy {energy:.4f} and force {force:.4f}, "
        f"{rejected} gives {wrong_energy:.4f} and {wrong_force:.4f}"
    )
    print(f"{surface_id}: {result}")
    if force < FORCE_LIMIT and (
        wrong_energy - energy > ENERGY_GAP or wrong_force > FORCE_RATIO * force
    ):
        return None
    return f"does not prefer its published order: {result}"


def main() -> int:
    api = _load_api()
    records = json.loads((ROOT / "data" / "surfaces.json").read_text())
    catalog = {
        record["id"]: record["atomic_metadata"].get("symbols", [])
        for record in records["surfaces"]
    }
    checks = [
        (surface_id, order, rejected, molecule)
        for order, rejected, molecule, surfaces in CASES
        for surface_id in surfaces
    ] + [
        (surface_id, order, "", None)
        for order, surfaces in ORDER_ONLY.items()
        for surface_id in surfaces
    ]
    failures = []
    for surface_id, order, rejected, molecule in checks:
        problem = _check(api, catalog, surface_id, order, rejected, molecule)
        if problem is not None:
            failures.append(f"{surface_id}: {problem}")
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"{len(checks)} surfaces publish the order that they accept")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
