#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check each gradient that potlibc takes from its source.

``data/gradients.json`` lists the surfaces whose deposited gradient replaces the
derivative of the energy, except ch52008, which always takes its own. At ordinary,
bound, distant, straight and flat shapes the forces have to equal the slope of the
energy along every coordinate. Each surface runs in its own process, so one that
crashes fails alone.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "tools"))
from audit_gradients import (  # noqa: E402
    FORCE_TOLERANCE,
    RECORD,
    Surface,
    difference,
    probe_atoms,
)

SCALE = 0.2
# Close to a straight angle the rounding of the coordinates alone moves the
# forces by more than the tolerance of the audit.
TOLERANCE = 1.0e2 * FORCE_TOLERANCE


def _check(surface_id: str) -> int:
    surface = Surface(
        Path(os.environ["POTLIBC_PLUGIN_DIR"]), surface_id, probe_atoms(surface_id)
    )
    checked = failures = 0
    for kind, shapes in surface.shapes(SCALE, seed=2).items():
        for shape in shapes:
            x = [value for atom in shape for value in atom]
            state = surface.evaluate(x)
            slopes = [
                surface.slope(x, [float(other == index) for other in range(surface.size)])
                for index in range(surface.size)
            ]
            if None in slopes:
                continue
            checked += 1
            if state is None:
                print(f"{surface_id}: no forces at the {kind} shape {x}")
                failures += 1
                continue
            error = difference(state[1], [-slope for slope in slopes])
            if error > TOLERANCE:
                print(f"{surface_id}: forces off by {error:.1e} at the {kind} shape {x}")
                failures += 1
    if checked < 10:
        print(f"{surface_id}: only {checked} shapes have an energy")
    return 1 if failures or checked < 10 else 0


def main() -> int:
    if len(sys.argv) > 1:
        return _check(sys.argv[1])
    record = json.loads(RECORD.read_text())["surfaces"]
    surfaces = ["ch52008"] + [
        name for name, entry in record.items() if entry["gradient"] == "deposited"
    ]

    def run(surface_id: str) -> int:
        process = subprocess.run(
            [sys.executable, __file__, surface_id],
            text=True, capture_output=True, check=False,
        )
        if process.returncode:
            print(surface_id, process.returncode, process.stdout, process.stderr[-500:])
        return process.returncode

    with ThreadPoolExecutor(os.cpu_count()) as pool:
        failures = sum(map(bool, pool.map(run, surfaces)))
    print(f"{len(surfaces) - failures} of {len(surfaces)} deposited gradients agree")
    return 1 if failures or not surfaces else 0


if __name__ == "__main__":
    raise SystemExit(main())
