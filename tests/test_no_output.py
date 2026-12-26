#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check that no surface writes to the output of the calling program.

Many sources report their parameters when they start, and warn about distant
shapes in each evaluation.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "tools"))
from audit_gradients import VENDOR, Surface, probe_atoms  # noqa: E402
from surface_inventory import inventory  # noqa: E402


def _visit(surface_ids: list[str]) -> int:
    build = Path(os.environ["POTLIBC_PLUGIN_DIR"])
    for surface_id in surface_ids:
        surface = Surface(build, surface_id, probe_atoms(surface_id))
        for spacing in (2.0, 40.0):
            x = [
                spacing * (index // 3) * (0.8, 0.5, 0.3)[index % 3]
                + (index * index % 7) / 7.0
                for index in range(surface.size)
            ]
            surface.evaluate(x)
    return 0


def _output(surface_ids: list[str]) -> str:
    # Fortran units keep their text until the process ends.
    process = subprocess.run(
        [sys.executable, __file__, *surface_ids],
        text=True, capture_output=True, check=True,
    )
    return process.stdout + process.stderr


def main() -> int:
    if len(sys.argv) > 1:
        return _visit(sys.argv[1:])
    surface_ids = [record["id"] for record in inventory(VENDOR)["surfaces"]]
    if not _output(surface_ids):
        print(f"{len(surface_ids)} surfaces write nothing")
        return 0
    for surface_id in surface_ids:
        text = _output([surface_id])
        if text:
            print(f"{surface_id} writes {text!r}")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
