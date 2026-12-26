#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Check that the two copies of a surface in one plugin share no storage.

A plugin without a deposited gradient holds its surface twice, with first-order
arithmetic for the forces and with second-order arithmetic for Hessian products.
The linker merges common blocks of one name silently, so a block that kept its
name would mix numbers of two different sizes.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
# The entry points and the adapter serve both copies.
SHARED = re.compile(r"potlib_plugin_\w+|potlibc_\w+|_\w+")


def _unpaired(plugin: Path) -> list[str]:
    output = subprocess.run(
        ["nm", "--defined-only", "--extern-only", str(plugin)],
        check=True, capture_output=True, text=True,
    ).stdout
    symbols = {line.split()[-1] for line in output.splitlines() if line.split()}
    return sorted(
        name
        for name in symbols
        if not SHARED.fullmatch(name)
        and not name.endswith("_second_")
        and f"{name}second_" not in symbols
    )


def main() -> int:
    build = Path(os.environ["POTLIBC_PLUGIN_DIR"])
    record = json.loads((ROOT / "data" / "gradients.json").read_text())["surfaces"]
    failures = checked = 0
    for plugin in sorted(build.glob("libpotlibc-*.so")):
        surface_id = plugin.stem.removeprefix("libpotlibc-")
        if surface_id == "ch52008" or (
            record.get(surface_id, {}).get("gradient") == "deposited"
        ):
            continue
        checked += 1
        if unpaired := _unpaired(plugin):
            print(f"{surface_id}: only one copy of {', '.join(unpaired)}")
            failures += 1
    print(f"{checked - failures} of {checked} plugins keep their copies apart")
    return 1 if failures or not checked else 0


if __name__ == "__main__":
    raise SystemExit(main())
