#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Find the deposited gradients that are the derivative of their energy.

Two builds are compared: one that takes each gradient from its source
(``-Dderivatives=deposited``) and one that differentiates each energy
(``-Dderivatives=lanes``). ``data/gradients.json`` keeps the result, and the
default build reads it. A surface takes its deposited gradient when

* the energies and the forces agree at every probe shape,
* its Hessian products are finite wherever a finite difference of the forces
  confirms the product of the energy, and
* where the two products differ, that finite difference is not more often nearer
  to the product of the energy. At a straight angle both can be wrong, because the
  rule for ``sqrt(0)`` drops a curvature and the energy can have a kink, and
* at many random shapes the forces along a random direction agree with the slope
  of the energy. This finds a gradient that lacks a term with a short range. A
  difference counts only where it is larger than what rounding the coordinates
  changes in one of the two.

Each surface runs in its own process, so one that crashes fails alone.

A source can read a variable that it did not set or save. Its gradient can then be
right at ``-O0`` or ``-O1`` and wrong in a release build, so the record needs builds
with ``--buildtype=release``.
"""

from __future__ import annotations

import argparse
import ctypes
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from random import Random

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from generate_surface import surfaces_with_gradient  # noqa: E402
from probe_shapes import Shape, probe_shapes, random_shapes  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
VENDOR = ROOT / "upstream" / "potlib2023"
RECORD = ROOT / "data" / "gradients.json"
CLUSTER_ATOMS = 6
# Differences are relative to the largest component, or to FLOOR where that is
# smaller. A total energy of 200 hartree leaves 1e-12 hartree/bohr of rounding.
FLOOR = 1.0e-2
ENERGY_TOLERANCE = 1.0e-10
FORCE_TOLERANCE = 1.0e-9
HESSIAN_TOLERANCE = 1.0e-7
# A finite difference decides only when one of the products comes this near.
CONFIRMED = 1.0e-3
RANDOM_SHAPES = 20000
RANDOM_TOLERANCE = 1.0e-8


class Metadata(ctypes.Structure):
    _fields_ = [
        ("surface_id", ctypes.c_char_p),
        ("atom_count", ctypes.c_size_t),
        ("atomic_numbers", ctypes.POINTER(ctypes.c_int)),
        ("reference_geometry", ctypes.POINTER(ctypes.c_double)),
    ] + [(name, ctypes.c_char_p) for name in ("order", "length", "energy", "force")] + [
        ("capabilities", ctypes.c_uint32)
    ]


class Surface:
    """A handle of one surface from the plugins of one build."""

    def __init__(self, build: Path, surface_id: str, atoms: int) -> None:
        library = next(
            path
            for path in sorted(build.glob("libpotlibc.so*"))
            if path.is_file()
        )
        self.api = ctypes.CDLL(str(library))
        os.environ["POTLIBC_PLUGIN_DIR"] = str(build)
        self.handle = ctypes.c_void_p()
        arguments = [surface_id.encode()]
        create = self.api.potlibc_create
        if atoms:
            create = self.api.potlibc_create_sized
            arguments.append(ctypes.c_size_t(atoms))
        if create(*arguments, ctypes.byref(self.handle)):
            raise RuntimeError(f"cannot create {surface_id} from {build}")
        metadata = Metadata()
        self.api.potlibc_get_metadata(self.handle, ctypes.byref(metadata))
        self.size = 3 * metadata.atom_count
        self.numbers = metadata.atomic_numbers[: metadata.atom_count]
        reference = metadata.reference_geometry[: self.size]
        self.reference = [reference[i : i + 3] for i in range(0, self.size, 3)]

    def _array(self, values: list[float] | None = None) -> ctypes.Array:
        return (ctypes.c_double * self.size)(*(values or []))

    def evaluate(self, x: list[float]) -> tuple[float, list[float]] | None:
        """Return the energy and forces, or None where there are none."""
        energy = ctypes.c_double()
        force = self._array()
        if self.api.potlibc_evaluate(
            self.handle, ctypes.c_size_t(1), self._array(x),
            ctypes.byref(energy), force,
        ):
            return None
        return energy.value, list(force)

    def hessian_product(
        self, x: list[float], direction: list[float]
    ) -> list[float] | None:
        product = self._array()
        if self.api.potlibc_hessian_vector_product(
            self.handle, ctypes.c_size_t(1), self._array(x),
            self._array(direction), product,
        ):
            return None
        return list(product)

    def slope(self, x: list[float], direction: list[float]) -> float | None:
        """Differentiate the energy itself along one direction."""
        derivative = ctypes.c_double()
        if self.api.potlibc_energy_directional_derivative(
            self.handle, ctypes.c_size_t(1), self._array(x),
            self._array(direction), ctypes.byref(derivative),
        ):
            return None
        return derivative.value

    def differenced_product(
        self, x: list[float], direction: list[float], step: float = 1.0e-3
    ) -> list[float] | None:
        forces = []
        for multiple in (-2, -1, 1, 2):
            state = self.evaluate(
                [a + multiple * step * b for a, b in zip(x, direction)]
            )
            if state is None:
                return None
            forces.append(state[1])
        return [
            -(8.0 * (c - b) - (d - a)) / (12.0 * step)
            for a, b, c, d in zip(*forces)
        ]

    def shapes(self, scale: float, seed: int = 0) -> dict[str, list[Shape]]:
        def forces(shape: Shape) -> tuple[float, Shape] | None:
            state = self.evaluate([value for atom in shape for value in atom])
            if state is None:
                return None
            energy, force = state
            return energy, [force[i : i + 3] for i in range(0, self.size, 3)]

        return probe_shapes(
            self.numbers, self.reference, forces, scale=scale, seed=seed
        )


def difference(left: list[float], right: list[float]) -> float:
    """Return the largest difference relative to the size of ``right``."""
    scale = max(FLOOR, *map(abs, right))
    return max(abs(a - b) for a, b in zip(left, right)) / scale


def compare(
    deposited: Surface, lanes: Surface, scale: float
) -> dict[str, object]:
    """Measure the largest differences, and count the shapes that disagree."""
    random = Random(1)
    largest = {"energy": 0.0, "force": 0.0, "hessian": 0.0}
    wrong = {"energy": 0, "force": 0, "hessian_missing": 0}
    nearer = {"deposited": 0, "energy": 0, "undecided": 0}
    total = 0
    for shape in (s for kind in lanes.shapes(scale).values() for s in kind):
        x = [value for atom in shape for value in atom]
        direction = [random.gauss(0.0, 1.0) for _ in x]
        expected, actual = lanes.evaluate(x), deposited.evaluate(x)
        if expected is None:
            # The energy or its slope is infinite, or the source stopped.
            continue
        total += 1
        if actual is None:
            wrong["force"] += 1
            continue
        product = lanes.hessian_product(x, direction)
        # What rounding the coordinates changes in the forces.
        rounding = 0.0
        if product is not None:
            rounding = 8.0 * sys.float_info.epsilon * max(map(abs, x)) * max(
                map(abs, product)
            ) / max(FLOOR, *map(abs, expected[1]))
        error = abs(actual[0] - expected[0]) / max(FLOOR, abs(expected[0]))
        largest["energy"] = max(largest["energy"], error)
        wrong["energy"] += error > ENERGY_TOLERANCE
        error = difference(actual[1], expected[1])
        largest["force"] = max(largest["force"], error)
        wrong["force"] += error > FORCE_TOLERANCE + rounding
        if product is None:
            continue
        other = deposited.hessian_product(x, direction)
        if other is not None and difference(other, product) <= HESSIAN_TOLERANCE:
            largest["hessian"] = max(largest["hessian"], difference(other, product))
            continue
        truth = lanes.differenced_product(x, direction)
        if truth is None:
            nearer["undecided"] += 1
            continue
        energy_error = difference(product, truth)
        if other is None:
            wrong["hessian_missing"] += energy_error < CONFIRMED
            continue
        error = difference(other, truth)
        if min(error, energy_error) > CONFIRMED:
            nearer["undecided"] += 1
        elif error > 10.0 * energy_error:
            nearer["energy"] += 1
        elif energy_error > 10.0 * error:
            nearer["deposited"] += 1
    return {
        "shapes": total, "largest": largest, "wrong": wrong, "nearer": nearer
    }


def disagreements(surface: Surface, count: int) -> int:
    """Count the random shapes where the forces are not the slope of the energy."""
    random = Random(2)

    def both(x: list[float], direction: list[float]) -> tuple[float, float, float] | None:
        slope, state = surface.slope(x, direction), surface.evaluate(x)
        if slope is None or state is None:
            return None
        force = -sum(f * v for f, v in zip(state[1], direction))
        return force, slope, max(FLOOR, *map(abs, state[1]))

    found = 0
    bound = surface.shapes(1.0)["bound"]
    for shape in random_shapes(surface.numbers, bound, count, seed=1):
        x = [value for atom in shape for value in atom]
        direction = [random.gauss(0.0, 1.0) for _ in x]
        values = both(x, direction)
        if values is None:
            continue
        force, slope, scale = values
        if abs(force - slope) <= RANDOM_TOLERANCE * scale:
            continue
        rounding = 0.0
        for _ in range(4):
            moved = both(
                [
                    value * (1.0 + random.choice((-2, 2)) * sys.float_info.epsilon)
                    for value in x
                ],
                direction,
            )
            if moved is not None:
                rounding = max(rounding, abs(moved[0] - force), abs(moved[1] - slope))
        found += abs(force - slope) > 100.0 * rounding
    return found


def optimization(build: Path) -> str:
    """Return the optimization level that Meson used for a build."""
    options = json.loads((build / "meson-info" / "intro-buildoptions.json").read_text())
    return next(row["value"] for row in options if row["name"] == "optimization")


def _record(result: dict[str, object]) -> dict[str, object]:
    wrong = {name: count for name, count in result["wrong"].items() if count}
    nearer = {name: count for name, count in result["nearer"].items() if count}
    rejected = wrong or nearer.get("energy", 0) > nearer.get("deposited", 0)
    record: dict[str, object] = {
        "gradient": "lanes" if rejected else "deposited",
        "shapes": result["shapes"],
        "largest_difference": {
            name: float(f"{value:.0e}") for name, value in result["largest"].items()
        },
    }
    if wrong:
        record["disagreements"] = wrong
    if nearer:
        record["nearer_hessian"] = nearer
    return record


def _work(surface_id: str, args: argparse.Namespace) -> dict[str, object]:
    process = subprocess.run(
        [
            sys.executable, __file__, str(args.deposited), str(args.lanes),
            surface_id, "--scale", str(args.scale),
            "--random-shapes", str(args.random_shapes), "--worker",
        ],
        text=True, capture_output=True, check=False,
    )
    lines = [line for line in process.stdout.splitlines() if line.startswith("{")]
    if process.returncode or not lines:
        return {"gradient": "lanes", "failure": process.stderr.strip()[-300:]}
    return _record(json.loads(lines[-1]))


def probe_atoms(surface_id: str) -> int:
    """Return the atom count to ask for, or 0 where the surface fixes it."""
    catalog = json.loads((ROOT / "data" / "surfaces.json").read_text())
    entry = next(row for row in catalog["surfaces"] if row.get("id") == surface_id)
    return CLUSTER_ATOMS if entry["atom_count"]["kind"] == "variable" else 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("deposited", type=Path)
    parser.add_argument("lanes", type=Path)
    parser.add_argument(
        "surfaces", nargs="*", help="default: every surface with a deposited gradient"
    )
    parser.add_argument("--scale", type=float, default=1.0)
    parser.add_argument("--random-shapes", type=int, default=RANDOM_SHAPES)
    parser.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    parser.add_argument("--write", action="store_true", help=f"update {RECORD.name}")
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        surface_id = args.surfaces[0]
        atoms = probe_atoms(surface_id)
        lanes = Surface(args.lanes, surface_id, atoms)
        deposited = Surface(args.deposited, surface_id, atoms)
        result = compare(deposited, lanes, args.scale)
        result["wrong"]["random_shapes"] = disagreements(deposited, args.random_shapes)
        print(json.dumps(result))
        return 0
    if args.write:
        for build in (args.deposited, args.lanes):
            if (level := optimization(build)) not in {"2", "3"}:
                parser.error(
                    f"{build} has optimization={level}. The record needs a build "
                    "with --buildtype=release."
                )
    available = surfaces_with_gradient(VENDOR)
    # A build with deposited gradients differentiates the energy of the others.
    if missing := sorted(set(args.surfaces) - set(available)):
        parser.error("no deposited gradient: " + ", ".join(missing))
    surfaces = args.surfaces or available
    with ThreadPoolExecutor(args.jobs) as pool:
        results = {}
        for surface_id, result in zip(
            surfaces, pool.map(lambda name: _work(name, args), surfaces)
        ):
            print(surface_id, json.dumps(result), flush=True)
            results[surface_id] = result
    if args.write:
        record = json.loads(RECORD.read_text()) if RECORD.exists() else {}
        merged = record.get("surfaces", {}) | results
        RECORD.write_text(
            json.dumps({"surfaces": dict(sorted(merged.items()))}, indent=2) + "\n"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
