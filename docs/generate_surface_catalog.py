#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Generate the exhaustive Sphinx surface catalog from surfaces.json."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any


def rst(value: str) -> str:
    """Escape deposited text for a single reStructuredText paragraph."""
    return (
        " ".join(value.split())
        .replace("\\", "\\\\")
        .replace("*", "\\*")
        .replace("`", "\\`")
        .replace("|", "\\|")
    )


def atom_count(value: dict[str, Any]) -> str:
    if value["kind"] == "fixed":
        return str(value["value"])
    if value["kind"] == "variable":
        return f"variable ({value['symbol']})"
    return "not determined"


def missing(label: str) -> str:
    return f"Not recorded in the deposited {label}."


def charge(state: dict[str, Any]) -> str:
    value, reference = state["charge"]["value"], state["charge"]["reference"]
    if value is None:
        return f"unknown; {rst(reference)}"
    return f"{value:+d}" if value else "0"


def multiplicity(state: dict[str, Any]) -> str:
    value = state["multiplicity"]["value"]
    return "not stated in the deposit" if value is None else str(value)


def geometry(value: dict[str, Any] | None) -> str:
    if value is None:
        return "none in the deposit"
    return f"{rst(value['description'])}; {rst(value['reference'])}"


def render(catalog: dict[str, Any]) -> str:
    lines = [
        *"""\
.. SPDX-FileCopyrightText: 2026 Rohit Goswami
.. SPDX-License-Identifier: BSD-3-Clause
""".splitlines(),
        "",
        "Surface catalog",
        "===============",
        "",
        "This page is generated from ``data/surfaces.json``. Descriptive text is",
        "copied from each deposited source header; an explicit ``Not recorded``",
        "means that the vendor header contains no corresponding field. A",
        "``Note`` comes from potlibc and tells what a user of that surface should",
        "know beyond its header.",
        "",
        f"The catalog contains **{len(catalog['surfaces'])}** callable surfaces.",
        "",
    ]
    for surface in catalog["surfaces"]:
        documentation = surface["documentation"]
        identifier = surface["id"]
        title = f"{identifier} - {surface['name']}"
        source_url = (
            "https://github.com/OmniPotentRPC/potlibc/blob/main/"
            f"upstream/potlib2023/{surface['path']}"
        )
        lines.extend(
            [
                f".. _surface-{identifier}:",
                "",
                title,
                "-" * len(title),
                "",
                f":Formula / system: {rst(documentation['formula']) or missing('System field')}",
                f":Atoms: {atom_count(surface['atom_count'])}",
                f":Charge: {charge(surface['electronic_state'])}",
                f":Spin multiplicity: {multiplicity(surface['electronic_state'])}",
                f":Diabatic states: {surface['diabatic_states'] or 'none'}",
                f":Reference geometry: {geometry(surface['reference_geometry'])}",
                f":Interface: ``{surface['interface_family']}``",
                f":Coordinates: {rst(documentation['coordinates']) or missing('Coordinates field')}",
                f":Original reference: {rst(documentation['reference']) or missing('Reference field')}",
            ]
        )
        if documentation["dois"]:
            links = ", ".join(
                f"`{rst(doi)} <https://doi.org/{doi}>`_"
                for doi in documentation["dois"]
            )
            lines.append(f":DOI: {links}")
        else:
            lines.append(":DOI: Not recorded in the deposited source header.")
        if "note" in documentation:
            lines.append(f":Note: {rst(documentation['note'])}")
        lines.extend(
            [
                f":Source: `{surface['path']} <{source_url}>`_",
                f":SHA-256: ``{surface['sha256']}``",
                "",
            ]
        )
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("catalog", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    catalog = json.loads(args.catalog.read_text(encoding="utf-8"))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(render(catalog), encoding="utf-8", newline="\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
