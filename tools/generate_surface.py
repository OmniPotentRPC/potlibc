#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Generate a dual2 POTLIB source, utility, and plugin adapter."""

from __future__ import annotations

import argparse
import json
import re
import struct
import sys
import tarfile
import textwrap
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

try:
    from .catalog import (
        adapted_source,
        fixed_to_free,
        harvest,
        join_free_continuations,
        normalize,
        to_dual2,
        to_jet3,
    )
    from .deposited_gradient import exact_conversions, gradient_bridge
    from .evaluation import (
        DEPOSITED,
        LANES,
        assemble,
        diabatic_routines,
        evaluation_routines,
    )
    from .surface_facts import DIABATIC_STATES, c_tables, diabatic_states
    from .surface_inventory import inventory
except ImportError:
    from catalog import (  # type: ignore[no-redef]
        adapted_source,
        fixed_to_free,
        harvest,
        join_free_continuations,
        normalize,
        to_dual2,
        to_jet3,
    )
    from deposited_gradient import (  # type: ignore[no-redef]
        exact_conversions,
        gradient_bridge,
    )
    from evaluation import (  # type: ignore[no-redef]
        DEPOSITED,
        LANES,
        assemble,
        diabatic_routines,
        evaluation_routines,
    )
    from surface_facts import (  # type: ignore[no-redef]
        DIABATIC_STATES,
        c_tables,
        diabatic_states,
    )
    from surface_inventory import inventory  # type: ignore[no-redef]


GRADIENTS = Path(__file__).resolve().parents[1] / "data" / "gradients.json"
RECORDED = "recorded"
PAIR_FAMILIES = {"3-XS", "3-1S"}
DISTANCE_FAMILIES = {"3-1V", "3-2V"}
# The matrix of a POTLIB-2001 surface with two states. NASURF asks for both
# diagonal elements and the coupling, and one call returns all three.
COMMON_BLOCK_MATRIX = """\
  type(dual2) :: cart(25,3),zero,distances(75),ground,excited(5),coupling(15)
  integer :: nulbl(25),nflag(20),nasurf(6,6)
  common /zusricm/ cart,zero,nulbl,nflag,nasurf
  common /zpt1cm/ distances,ground
  common /zpt4cm/ excited
  common /zpt5cm/ coupling
  cart(1:natoms,:)=coords
  nasurf(1:2,1:2)=1
  call zpot()
  matrix(1,1)=ground
  matrix(1,2)=coupling(1)
  matrix(2,1)=coupling(1)
  matrix(2,2)=excited(1)
"""
POTLIB_FAMILY = "POTLIB-2001"
FIXED_SUFFIXES = {".f", ".F"}
ACTIVE_CALL = r"(?im)^(?![c*!])([ \t]*call\s+{}\s*(?:\([^)]*\))?[^\n]*)$"


@dataclass(frozen=True)
class SurfacePlan:
    record: dict[str, Any]
    source: Path
    atoms: int | None
    variable_atoms: bool
    strategy: str
    entry_name: str
    entry_arguments: tuple[str, ...]
    module_name: str | None
    common_name: str | None = None


def _active_call_count(text: str, name: str) -> int:
    return len(re.findall(ACTIVE_CALL.format(re.escape(name)), text))


def _source_text(path: Path) -> str:
    return path.read_text(encoding="latin-1")


def _free_source(text: str, suffix: str, *, normalize_source: bool = True) -> str:
    normalized = normalize(text) if normalize_source else text
    # catalog.normalize() splits this identifier in brh2secd.f.
    normalized = re.sub(r"(?i)\bdo4\s+z(?=\s*\()", "do4z", normalized)
    normalized = re.sub(
        r"(?i)(?<![a-z0-9_])(\d+\.\d*|\.\d+)\s*e\s*([+-]?\d+)",
        r"\1D\2",
        normalized,
    )
    if suffix in FIXED_SUFFIXES:
        normalized = fixed_to_free(normalized)
    return join_free_continuations(normalized)


def _module_name(text: str) -> str | None:
    match = re.search(
        r"(?im)^\s*module\s+(?!procedure\b)([a-z][a-z0-9_]*)\s*$", text
    )
    return match.group(1) if match else None


def _entry_module(text: str, entry_name: str) -> str | None:
    current: str | None = None
    for line in text.splitlines():
        start = re.match(
            r"(?i)^\s*module\s+(?!procedure\b)([a-z][a-z0-9_]*)\s*$", line
        )
        if start:
            current = start.group(1)
            continue
        if re.match(r"(?i)^\s*end\s+module\b", line):
            current = None
            continue
        if current and re.match(
            rf"(?i)^\s*(?:(?:double\s+precision|real\*8)\s+)?"
            rf"(?:subroutine|function)\s+{re.escape(entry_name)}\b",
            line,
        ):
            return current
    return None


def _implementation_text(record: dict[str, Any], vendor: Path) -> str:
    archive = record.get("archive_source")
    if archive is None:
        return _source_text(vendor / record["path"])
    with tarfile.open(vendor / archive["path"]) as package:
        member = package.extractfile(archive["member"])
        if member is None:
            raise ValueError(
                f"{record['id']}: {archive['path']} has no {archive['member']}"
            )
        text = member.read().decode("latin-1")
    first_routine = re.search(r"(?im)^\s*subroutine\s+", text)
    if first_routine is None:
        raise ValueError(f"{record['id']}: archived implementation has no subroutine")
    return text[first_routine.start():]


def _embed_parameter_files(
    text: str, record: dict[str, Any], vendor: Path
) -> str:
    helpers: list[str] = []
    for number, reference in enumerate(record["external_data_files"], 1):
        if not reference.get("literal"):
            continue
        name = reference["name"]
        pattern = re.compile(
            rf"(?im)^(\s*)open\s*\(([^)\n]*\bfile\s*=\s*"
            rf"(['\"]){re.escape(name)}\3[^)\n]*)\)\s*$"
        )
        matches = list(pattern.finditer(text))
        if not matches:
            continue
        contents: list[str] | None = None
        if reference["resolved_paths"]:
            data_path = vendor / reference["resolved_paths"][0]
            if not tarfile.is_tarfile(data_path):
                contents = data_path.read_text(encoding="latin-1").splitlines()
        else:
            source_directory = (vendor / record["path"]).parent
            alternatives = sorted(source_directory.glob(name + ".*"))
            if alternatives:
                chosen = next(
                    (
                        path for path in alternatives
                        if record["id"].split("-")[-1] in path.name.lower()
                    ),
                    alternatives[0],
                )
                contents = chosen.read_text(encoding="latin-1").splitlines()
            if contents is None:
                # The header names the archive that belongs to this source.
                declared = {
                    path
                    for item in record["external_data_files"]
                    for path in item["resolved_paths"]
                }
                for archive in sorted(
                    source_directory.glob("*.tar"),
                    key=lambda path: (
                        path.relative_to(vendor).as_posix() not in declared, path
                    ),
                ):
                    with tarfile.open(archive) as package:
                        members = [
                            member for member in package.getmembers()
                            if Path(member.name).name.lower().startswith(name.lower())
                        ]
                        if members:
                            extracted = package.extractfile(members[0])
                            if extracted is not None:
                                contents = extracted.read().decode(
                                    "latin-1"
                                ).splitlines()
                                break
            if contents is None:
                for archive in sorted(source_directory.glob("*.zip")):
                    with zipfile.ZipFile(archive) as package:
                        members = [
                            member
                            for member in package.namelist()
                            if Path(member).name.lower().startswith(name.lower())
                        ]
                        if members:
                            contents = package.read(members[0]).decode(
                                "latin-1"
                            ).splitlines()
                            break
        if contents is None:
            continue
        helper = f"potlibc_embedded_data_{number}"

        def replace(match: re.Match[str]) -> str:
            arguments = match.group(2)
            unit = re.search(r"(?i)\bunit\s*=\s*([^,]+)", arguments)
            unit_expression = (
                unit.group(1).strip() if unit else arguments.split(",", 1)[0].strip()
            )
            indent = match.group(1)
            return (
                f"{indent}close(unit={unit_expression},status='delete')\n"
                f"{indent}open(unit={unit_expression},status='scratch',"
                "action='readwrite')\n"
                f"{indent}call {helper}({unit_expression})\n"
                f"{indent}rewind({unit_expression})"
            )

        text = pattern.sub(replace, text)
        writes = "\n".join(
            f"  write(unit,'(a)') '{line.replace(chr(39), chr(39) * 2)}'"
            for line in contents
        )
        helpers.append(
            f"\nsubroutine {helper}(unit)\n"
            "  implicit none\n"
            "  integer, intent(in) :: unit\n"
            f"{writes}\n"
            f"end subroutine {helper}\n"
        )
    return text + "".join(helpers)


def _standalone_program_module(text: str, entry_name: str) -> str:
    program = re.search(r"(?im)^\s*program\s+\w+\s*$", text)
    contains = re.search(r"(?im)^\s*contains\s*$", text)
    if not program or not contains:
        return text
    prefix = text[:program.start()]
    body = text[program.end():contains.start()]
    lines = body.splitlines()
    executable = next(
        (
            index
            for index, line in enumerate(lines)
            if re.match(
                r"(?i)^\s*(?:open|read|write|print|call|do\b|"
                r"[a-z_]\w*(?:\([^=]*\))?\s*=)",
                line,
            )
        ),
        None,
    )
    if executable is None:
        raise ValueError(f"{entry_name}: standalone driver has no initializer")
    declarations = "\n".join(lines[:executable])
    def initialize_real_declaration(match: re.Match[str]) -> str:
        values = re.split(r",(?![^()]*\))", match.group(2))
        return match.group(1) + ",".join(
            f"{value.strip()}=0.0d0" for value in values
        )

    declarations = re.sub(
        r"(?im)^(\s*double\s+precision\s*::\s*)([^\n=]+?)\s*$",
        initialize_real_declaration,
        declarations,
    )
    initialization = "\n".join(
        line for line in lines[executable:]
        if not re.match(r"(?i)^\s*print\s*", line)
    )
    procedures = text[contains.end():]
    procedures = re.sub(
        r"(?im)^\s*end\s*(?:program(?:\s+\w+)?)?\s*$",
        "end module potlibc_standalone_pes",
        procedures,
        count=1,
    )
    return (
        prefix
        + "module potlibc_standalone_pes\n"
        + declarations
        + "\ncontains\n"
        + "subroutine potlibc_standalone_init()\n"
        + initialization
        + "\nend subroutine potlibc_standalone_init\n"
        + procedures
    )


def _save_entry_locals(text: str) -> str:
    """Ensure program units with ENTRY statements retain initialized locals."""
    unit_pattern = re.compile(
        r"(?ims)(^\s*(?:(?:recursive|pure|elemental|impure|module)\s+)*"
        r"(?:(?:double\s+precision|real(?:\s*\*\s*\d+|\s*\([^)\n]*\))?|"
        r"integer(?:\s*\*\s*\d+|\s*\([^)\n]*\))?|"
        r"logical(?:\s*\*\s*\d+|\s*\([^)\n]*\))?|"
        r"character(?:\s*\*\s*(?:\d+|\([^)\n]*\))|\s*\([^)\n]*\))?|"
        r"complex(?:\s*\*\s*\d+|\s*\([^)\n]*\))?|"
        r"type\s*\(\s*dual2\s*\))\s+)?(?:subroutine|function)\b.*?"
        r"^\s*end(?:\s+(?:subroutine|function)(?:\s+\w+)?)?\s*$)"
    )

    def replace(match: re.Match[str]) -> str:
        unit = match.group(1)
        if not re.search(r"(?im)^\s*entry\b", unit):
            return unit
        lines = unit.splitlines()
        if any(re.match(r"(?i)^\s*save\s*$", line) for line in lines):
            return unit
        cleaned = [
            line for line in lines if not re.match(r"(?i)^\s*save\b", line)
        ]
        header = next(
            index
            for index, line in enumerate(cleaned)
            if re.search(r"(?i)\b(?:subroutine|function)\b", line)
        )
        insert_at = header + 1
        for index, line in enumerate(cleaned[insert_at:], insert_at):
            if re.match(r"(?i)^\s*(?:use\s+\w+|implicit\b)", line):
                insert_at = index + 1
            elif line.strip() and not line.lstrip().startswith("!"):
                break
        cleaned.insert(insert_at, "save")
        return "\n".join(cleaned)

    return unit_pattern.sub(replace, text)


def _read_constants_once(text: str, surface_id: str) -> str:
    """Read and convert the constants of SURF in its first call only."""
    block = re.compile(
        r"(?ims)^close\(unit=7,status='delete'\)$.*?^\s*close\(unit=7\)\s*?$"
    )
    text, count = block.subn(
        lambda match: (
            "if (.not.constants_read) then\n"
            f"{match.group(0)}\nconstants_read=.true.\nend if"
        ),
        text,
    )
    text, declared = re.subn(
        r"(?im)^\s*implicit double precision.*$",
        lambda match: (
            f"{match.group(0)}\nlogical, save :: constants_read=.false."
        ),
        text,
        count=1,
    )
    if (count, declared) != (1, 1):
        raise ValueError(f"{surface_id}: the parameter reader changed")
    return text


def _nickel_source(text: str, surface_id: str, lattice: list[str]) -> str:
    """Prepare an embedded-atom source for the lattice in its unit 4."""
    counts = [
        int(value)
        for line in lattice[: 2 if surface_id == "nich4" else 1]
        for value in line.split("!", 1)[0].split()
    ]
    atoms = counts[0] + counts[-2] + counts[-1]
    # Every evaluation restores the static arrays, and most of them hold
    # NATMX**2 values, so size them for this lattice.
    text = re.sub(r"(?i)\bnatmx=1601\b", f"NATMX={atoms}", text)
    if surface_id in {"niheam6", "niheam7"}:
        # SURF passes these to SUREAM as arrays but never declares them.
        text, count = re.subn(
            r"(?im)^dimension x\(ncrdm\), dx\(ncrdm\)[ \t]*$",
            "DIMENSION X(NCRDM), DX(NCRDM), HRHOC(NATMX), HRHOD(NATMX)\n"
            "DIMENSION DHRHOC(NATMX,NATMX), DHRHOD(NATMX,NATMX)\n"
            "SAVE HRHOC, HRHOD, DHRHOC, DHRHOD",
            text,
        )
        if count != 1:
            raise ValueError(f"{surface_id}: SURF declarations changed")

    # The deposit compiled these literals in single precision and fitted its
    # energy zero to the result: the sums over the lattice exceed 100 hartree.
    def single(number: re.Match[str]) -> str:
        value = float(number.group(0).lower().replace("d", "e"))
        return f"{struct.unpack('f', struct.pack('f', value))[0]!r}".replace(
            "e", "d"
        )

    return re.sub(
        r"(?im)^[ \t]*data\b.*$",
        lambda line: re.sub(
            r"(?<!\w)(?:\d+\.\d*|\.\d+)(?:[ed][+-]?\d+)?",
            single,
            line.group(0),
            flags=re.I,
        ),
        text,
    )


def _inline_unit(text: str, unit: str, values: list[str]) -> str:
    """Replace the READs of a unit that holds one real number per record."""
    remaining = iter(values)
    text = re.sub(
        rf"(?im)^[ \t]*(?:rewind|close)[ \t]*\(?[ \t]*{unit}[ \t]*\)?[ \t]*$",
        "continue",
        text,
    )
    text = re.sub(
        rf"(?im)^([ \t]*)read[ \t]*\([ \t]*{unit}[ \t]*,[ \t]*\*[ \t]*\)"
        r"[ \t]*(.+)$",
        lambda match: (
            f"{match.group(1)}{match.group(2)} = {next(remaining).strip()}d0"
        ),
        text,
    )
    if next(remaining, None) is not None:
        raise ValueError(f"unit {unit} has more records than READ statements")
    return text


# An inverse cosine has no derivative at 0 and 180 degrees, where planar and
# staggered molecules have their torsions, and it loses the digits of a torsion
# close by. Each source below has the pieces for atan2, which gives the same
# angle smoothly. The entries are the regular expressions of the replaced
# statements and their replacements.
_THIOL_TORSIONS = (
    (
        r"^([ \t]*)if[ \t]*\(cosTO>1\) then\n(?:.*\n){4}.*acos\(cosTO\)\n.*end if$",
        r"\1evalTO = atan2(dot_product(cross3, ejk), dot_product(cross1, cross2))",
    ),
    (
        r"^([ \t]*)if[ \t]*\(cosSP1>1\) then\n(?:.*\n){4}.*acos\(cosSP1\)\n.*end if$",
        r"\1evalSP1 = atan2(dot_product(etmp, eX), cosSP1)",
    ),
)
_HYDROGEN_TRANSFER_TORSION = (
    (
        r"^([ \t]*)if \(d?abs\(arg1\)\.lt\.1\.d-6\) then\n(?:.*\n)*?"
        r"[ \t]*dihed = -180(?:.*\n)*?[ \t]*end ?if$",
        r"\1dihed = 0.d0\n"
        r"\1if (arg1.eq.0.d0 .and. arg2.eq.0.d0) return\n"
        r"\1dihed = atan2(arg2,arg1)*180.d0/pi",
    ),
)
_ETHANE_TORSION = (
    (
        r"^([ \t]*)phi = dacos\(z\)$",
        r"\1phi = atan2(s*dsqrt(rcb(1)**2+rcb(2)**2+rcb(3)**2), dpuv)",
    ),
    (r"^([ \t]*)xtorsion = s \* phi$", r"\1xtorsion = phi"),
)
_PHENOL_TORSION = (
    (r"^([ \t]*)dihedr[ \t]*=[ \t]*dacos\(a\)[ \t]*$", r"\1continue"),
    (
        r"^([ \t]*)a=max\(a,-1\.0d0\)\n[ \t]*a=min\(a,1\.0d0\)$"
        r"(?=\n[ \t]*continue$)",
        r"\1continue",
    ),
    (
        r"^([ \t]*)if \(wejk \.lt\. 0\.0d0\) then\n[ \t]*dihedr=-dihedr\n"
        r"[ \t]*end ?if$",
        r"\1dihedr=atan2(wejk/(dsin(aijk)*dsin(ajkl)),a)",
    ),
)
_PEROXIDE_TORSION = (
    (
        r"^([ \t]*)THOOH = ACOS\(N/D\)$",
        r"\1THOOH = ATAN2("
        r"((Y_NORMAL1*Z_NORMAL2-Z_NORMAL1*Y_NORMAL2)*XCOMP3"
        r"+(Z_NORMAL1*X_NORMAL2-X_NORMAL1*Z_NORMAL2)*YCOMP3"
        r"+(X_NORMAL1*Y_NORMAL2-Y_NORMAL1*X_NORMAL2)*ZCOMP3)"
        r"/SQRT(XCOMP3**2+YCOMP3**2+ZCOMP3**2),N)",
    ),
    # The deposit then computes the energy again beside its own first and second
    # derivatives, with the inverse cosine. The dual numbers replace those.
    (
        r"^([ \t]*)CALL POT\(V,X\)[ \t]*$",
        r"\g<0>\n\1DX = 0.0D0\n\1DXX = 0.0D0\n\1RETURN",
    ),
)
TORSIONS = {
    **dict.fromkeys(("c2h7", "c2h7pot5"), _ETHANE_TORSION),
    **dict.fromkeys(
        (
            "c2h6cl-rev2019", "c2h6f-rev2019", "c2h6h-rev2019", "c2h6o-v2020",
            "c2h6oh-v2020",
        ),
        _HYDROGEN_TRANSFER_TORSION,
    ),
    **dict.fromkeys(
        (
            "phsh-aprp", "phsch3-aprp", "phsch3-ia", "phsch3-ii", "phsch3-iii",
            "phsch3-s-1-8", "phsch3-s-2-0", "phsch3-s-2-2", "phsch3-s-2-5",
        ),
        _THIOL_TORSIONS,
    ),
    "phoh-aprp": _PHENOL_TORSION,
    "h2o2": _PEROXIDE_TORSION,
}


# A straight shape has a cosine of exactly 1 or -1, where the inverse cosine has
# no derivative, or fails a triangle check by rounding. These entries keep the
# energy where the formula has a limit. _mark_line_limits handles the torsions and
# out-of-plane angles around three atoms in line.
_THIOL_STRAIGHT_ANGLES = (
    (r"\bif[ \t]*\(cosBA>1\)", "if(cosBA>=1)"),
    (r"\bif[ \t]*\(cosBA<-1\)", "if(cosBA<=-1)"),
)
_TRIANGLE_CHECK = (
    (r"\bIF\(R\(I1\) \.GT\. T\)", "IF(R(I1) .GT. T*(1.0D0+1.0D-12))"),
)
STRAIGHT_SHAPES = {
    **dict.fromkeys(
        (name for name, edits in TORSIONS.items() if edits is _THIOL_TORSIONS),
        _THIOL_STRAIGHT_ANGLES,
    ),
    **dict.fromkeys(("fh26sec", "fh26sec2001"), _TRIANGLE_CHECK),
}


def _edit_angles(text: str, surface_id: str) -> str:
    for pattern, replacement in (
        *TORSIONS.get(surface_id, ()), *STRAIGHT_SHAPES.get(surface_id, ()),
    ):
        text, count = re.subn(pattern, replacement, text, flags=re.I | re.M)
        if count != 1:
            raise ValueError(
                f"{surface_id} has {count} matches for the angle {pattern!r}"
            )
    return text


PROGRAM_UNIT = re.compile(
    r"(?im)^[ \t]*(?:recursive[ \t]+)?(?:program|subroutine|block[ \t]*data|"
    r"(?!end\b)(?:[\w*() \t,]+[ \t])?function)\b"
)
NUMERIC_DECLARATION = re.compile(
    r"(?i)^[ \t]*(type[ \t]*\([ \t]*dual2[ \t]*\)|dimension|common|"
    r"real(?:\s*\([^)\n]*\)|\s*\*\s*\d+)?|double[ \t]+precision|integer|"
    r"logical|character(?:\s*\([^)\n]*\)|\s*\*\s*\d+)?)(?![\w%=])(.*)$"
)


def _split_list(text: str) -> list[str]:
    """Split a Fortran list at the commas outside parentheses."""
    items = [""]
    depth = 0
    for character in text:
        depth += {"(": 1, ")": -1}.get(character, 0)
        if character == "," and depth == 0:
            items.append("")
        else:
            items[-1] += character
    return [item.strip() for item in items]


def _declared_names(unit: str) -> tuple[set[str], set[str], set[str]]:
    """Names that one program unit declares dual, not dual, and as arrays."""
    dual: set[str] = set()
    nondual: set[str] = set()
    arrays: set[str] = set()
    for line in unit.splitlines():
        declaration = NUMERIC_DECLARATION.match(line.split("!", 1)[0])
        if declaration is None:
            continue
        kind = declaration.group(1).lower()
        attributes, separator, variables = declaration.group(2).rpartition("::")
        dimensioned = "dimension" in attributes.lower() and separator
        for item in _split_list(re.sub(r"/[ \t]*\w*[ \t]*/", ",", variables)):
            name = re.match(r"(?i)([a-z]\w*)[ \t]*(\()?", item)
            if name is None:
                continue
            if name.group(2) or dimensioned:
                arrays.add(name.group(1).lower())
            if kind.startswith("type"):
                dual.add(name.group(1).lower())
            elif kind not in {"dimension", "common"}:
                nondual.add(name.group(1).lower())
    return dual, nondual, arrays


def _read_real_components(text: str) -> str:
    """Read numeric records into the real lane of transformed dual variables."""
    starts = [0] + [unit.start() for unit in PROGRAM_UNIT.finditer(text)]
    units = [
        (start, _declared_names(text[start:end]))
        for start, end in zip(starts, starts[1:] + [len(text)])
    ]
    file_nondual = set().union(*(names[1] for _, names in units))
    pattern = re.compile(
        r"(?im)^([ \t]*read[ \t]*\([^)\n]+\))[ \t]*([^ \t\n].*)$"
    )

    def replace(match: re.Match[str]) -> str:
        dual, nondual, arrays = next(
            names for start, names in reversed(units) if start <= match.start()
        )
        indent = re.match(r"\s*", match.group(1)).group(0)
        declarations: list[str] = []
        stores: list[str] = []
        scalars: list[str] = []

        def convert(item: str, loops: list[tuple[str, str, str]]) -> str:
            implied = (
                _split_list(item[1:-1])
                if item.startswith("(") and item.endswith(")")
                else []
            )
            control = next(
                (
                    position for position, part in enumerate(implied)
                    if re.match(r"(?i)[a-z]\w*\s*=", part)
                ),
                None,
            )
            if control is not None:
                index, lower = (
                    part.strip() for part in implied[control].split("=", 1)
                )
                bounds = implied[control + 1:]
                if len(bounds) != 1:
                    raise ValueError(f"unsupported READ loop: {item}")
                scalars.append(index)
                inner = loops + [(index, lower, bounds[0])]
                parts = [convert(part, inner) for part in implied[:control]]
                return f"({','.join(parts)},{index}={lower},{bounds[0]})"
            target = re.fullmatch(r"(?i)([a-z]\w*)\s*(\(.*\))?", item)
            if target is None:
                return item
            name = target.group(1)
            key = name.lower()
            if target.group(2) is None and key not in arrays:
                scalars.append(name)
            if key not in dual and (
                key in nondual | file_nondual or key[0] in "ijklmn"
            ):
                return item
            temporary = f"potlibc_read_value_{len(declarations) + 1}"
            if loops:
                extents = ",".join(f"{low}:{high}" for _, low, high in loops)
                element = f"{temporary}({','.join(loop[0] for loop in loops)})"
                declarations.append(f"{temporary}({extents})")
                stores.extend(f"do {i}={low},{high}" for i, low, high in loops)
                stores.append(f"{item}={element}")
                stores.extend("end do" for _ in loops)
                return element
            if target.group(2) is None and key in arrays:
                declarations.append(f"{temporary}(size({name}))")
                stores.append(f"{name}=reshape({temporary},shape({name}))")
            else:
                declarations.append(temporary)
                stores.append(f"{item}={temporary}")
            return temporary

        converted = ",".join(
            convert(item, []) for item in _split_list(match.group(2))
        )
        if not declarations:
            return match.group(0)
        # gfortran keeps an undeclared name that first appears inside a BLOCK
        # local to it, so mention every scalar in the enclosing scope first.
        lines = [f"if (.false.) {name}={name}" for name in dict.fromkeys(scalars)]
        lines += ["block", f"  real*8 {','.join(declarations)}"]
        lines += [f"  {match.group(1).strip()} {converted}"]
        lines += [f"  {store}" for store in stores] + ["end block"]
        return "\n".join(indent + line for line in lines)

    return pattern.sub(replace, text)


def _suppress_formatted_output(text: str) -> str:
    character_names: set[str] = set()
    input_units = {
        match.group(1).lower()
        for match in re.finditer(
            r"(?i)\bread\s*\(\s*([a-z]\w*|\d+)", text
        )
    }
    declarations = re.finditer(
        r"(?im)^\s*character(?:\s*\*\s*(?:\(\s*\*\s*\)|\d+)|"
        r"\s*\([^)]*\))?\s*(?:::\s*)?([^!\n]+)",
        text,
    )
    for declaration in declarations:
        for item in declaration.group(1).split(","):
            name = re.match(r"\s*([a-z]\w*)", item, re.I)
            if name:
                character_names.add(name.group(1).lower())

    statement = re.compile(
        r"(?im)^([ \t]*(?:\d+[ \t]+)?)(?:if[ \t]*\([^\n]*\)[ \t]*)?(?:"
        r"write\s*\(\s*([a-z]\w*|\d+|\*)[^\n]*|print\s+[^\n]*)$"
    )

    def replace(match: re.Match[str]) -> str:
        target = match.group(2)
        if target is not None and (
            target.lower() in character_names or target.lower() in input_units
        ):
            return match.group(0)
        return match.group(1) + "continue"

    return statement.sub(replace, text)


def _callable(record: dict[str, Any]) -> tuple[str, tuple[str, ...]]:
    declarations = [
        item
        for item in record["declarations"]
        if item["kind"] in {"subroutine", "function", "entry"}
        and not item["signature"].lower().startswith("end ")
    ]
    by_name = {item["name"].lower(): item for item in declarations}
    preferred = {
        "bjkkl": "trbunk",
        "c2h7pot5": "c2h7pot",
    }.get(record["id"])
    if record["id"] == "oh2dim":
        # Sequence text in columns 73-80 hides ENTRY POT from the inventory.
        return "pot", ()
    if record["id"] == "brh2so":
        # The same text hides PREPOT and its ENTRY POT.
        return "pot", ("r", "e", "nt", "nsurf")
    if record["path"].endswith("/no2-pipnn.f"):
        preferred = "evvdvdx"
    item = by_name.get(preferred) if preferred else record.get("entry")
    if item is None:
        raise ValueError(f"{record['id']}: inventory has no callable entry")
    return (
        str(item["name"]).lower(),
        tuple(str(arg).lower().replace(" ", "") for arg in item["arguments"]),
    )


def _plan(record: dict[str, Any], vendor: Path) -> SurfacePlan:
    atom_count = record["atom_count"]
    variable_atoms = atom_count["kind"] == "variable"
    source_directory = (vendor / record["path"]).parent
    package_members: set[str] = set()
    for archive in source_directory.glob("*.tar"):
        with tarfile.open(archive) as package:
            package_members.update(
                Path(member.name).name.lower() for member in package.getmembers()
            )
    for archive in source_directory.glob("*.zip"):
        with zipfile.ZipFile(archive) as package:
            package_members.update(
                Path(member).name.lower() for member in package.namelist()
            )
    missing_parameters = [
        reference["name"]
        for reference in record["external_data_files"]
        if reference.get("literal")
        and not reference["resolved_paths"]
        and not any(source_directory.glob(reference["name"] + ".*"))
        and not any(
            member.startswith(reference["name"].lower())
            for member in package_members
        )
    ]
    if missing_parameters:
        raise ValueError(
            f"{record['id']}: required parameter data is absent from the vendor "
            f"archive: {', '.join(missing_parameters)}"
        )
    atoms = None if variable_atoms else int(atom_count["value"])
    if atoms is not None and atoms < 1:
        raise ValueError(f"{record['id']}: invalid fixed atom count {atoms}")

    entry_name, arguments = _callable(record)
    family = str(record["interface_family"]).upper()
    source = vendor / record["path"]
    text = _implementation_text(record, vendor)
    module_name = _entry_module(text, entry_name)
    common_name = None

    commons = {str(name).lower() for name in record["common_blocks"]}
    if (
        entry_name == "pot"
        and not arguments
        and "usrocm" in commons
    ):
        # These sources read CART and overwrite PT1CM, whatever interface their
        # header names: some 4-XS and 5-1S to 7-1S sources do it too.
        strategy = "potlib-common"
    elif (
        (
            family in PAIR_FAMILIES | {"4-XS", "5-1S", "6-1S", "7-1S"}
            or family == POTLIB_FAMILY
        )
        and entry_name == "pot"
        and not arguments
    ):
        if "pt1cm" in commons:
            common_name = "pt1cm"
        elif "potcm" in commons:
            common_name = "potcm"
        else:
            raise ValueError(
                f"{record['id']}: scalar {family} has neither PT1CM nor POTCM"
            )
        strategy = "pair-common"
    elif family in DISTANCE_FAMILIES and entry_name == "pot":
        if not (3 <= len(arguments) <= 5):
            raise ValueError(
                f"{record['id']}: unresolved {family} signature "
                f"{entry_name}{arguments!r}"
            )
        strategy = "distance-batch"
    elif entry_name == "surf" and len(arguments) == 4:
        strategy = "section2-surf"
    elif entry_name == "pot" and _is_cartesian_signature(arguments):
        strategy = "cartesian-pot"
    elif family.startswith("HO-MM-"):
        strategy = "ho-mm"
    elif entry_name in {"c2h7pot", "c2h7poth", "f"}:
        strategy = "flat-cartesian"
    elif entry_name in {"pesh3cl", "ho3_pes_interface", "h3o2pipnn"}:
        strategy = "matrix-cartesian"
    elif entry_name == "fh2onn":
        strategy = "fh2o-nn"
    elif entry_name == "fh2o_soc_nn":
        strategy = "fh2o-soc"
    elif entry_name in {"n3pes", "o3pes"}:
        strategy = "triatomic-function"
    elif entry_name == "o4pes":
        strategy = "distance-function"
    elif entry_name == "n4pipnn":
        strategy = "n4-cartesian"
    elif entry_name == "vibpot":
        strategy = "methane-radau"
    elif entry_name == "energy_gradient":
        strategy = "energy-gradient"
    elif entry_name == "evvdvdx":
        strategy = "no2-nn"
    elif entry_name == "trbunk":
        strategy = "four-body-trbunk"
    elif entry_name == "pot" and len(arguments) == 9:
        strategy = "multistate-cartesian"
    elif entry_name == "pot" and len(arguments) == 11:
        strategy = "nh3-cartesian"
    elif family == "4-1S" and entry_name == "pot":
        strategy = "four-body-diatom"
    elif entry_name == "pot" and not arguments:
        common_name = next(
            (name for name in ("pt1cm", "potcm") if name in commons), None
        )
        if common_name is None:
            raise ValueError(
                f"{record['id']}: scalar {family} has neither PT1CM nor POTCM"
            )
        strategy = "pair-common"
    else:
        raise ValueError(
            f"{record['id']}: unresolved {family} signature "
            f"{entry_name}{arguments!r}"
        )
    return SurfacePlan(
        record, source, atoms, variable_atoms, strategy, entry_name, arguments,
        module_name, common_name
    )


def _is_cartesian_signature(arguments: tuple[str, ...]) -> bool:
    if len(arguments) != 7:
        return False
    compact = tuple(re.sub(r"_$", "", arg) for arg in arguments)
    return (
        compact[:4] == ("x", "y", "z", "e")
        and compact[4:] in {
            ("dedx", "dedy", "dedz"),
            ("dvdx", "dvdy", "dvdz"),
        }
    )


def _smooth_dimer_orientation(text: str) -> str:
    """Give an HF dimer source its orientation without inverse cosines.

    The energy depends on the angles only through the cosines ``th1`` and
    ``th2`` and the products ``sin(th1)**m*sin(th2)**m*cos(m*tau)``. An inverse
    cosine has no derivative at a flat or a collinear dimer, so these variables
    hold the cosines and ``tau`` holds the scalar product of the two bond
    directions. A Chebyshev recurrence then gives the products as polynomials.
    """
    separation = "rcm" if re.search(r"(?im)^\s*rcm=r\(1\)", text) else "r"
    share = "fac2" if separation == "rcm" else "fac"

    def replace(pattern: str, replacement: str, count: int) -> None:
        nonlocal text
        text, found = re.subn(pattern, replacement, text, flags=re.I | re.M)
        if found != count:
            raise ValueError(
                f"HF dimer source has {found} matches for {pattern!r}"
            )

    replace(r"^ +[xyz]\([1-4]\)=.*\n", "", 12)
    replace(
        r"^ +r12=sqrt.*\n +r23=sqrt.*\n +r14=sqrt.*\n +r34=sqrt.*\n",
        f"""\
      hs1=r1*(1.0d0-{share})
      fs1=-r1*{share}
      hs2=r2*(1.0d0-{share})
      fs2=-r2*{share}
"""
        + "".join(
            f"""\
      {name}=sqrt({separation}**2+{first}**2+{second}**2
     * +2.0d0*{separation}*({second}*th2-{first}*th1)
     * -2.0d0*{first}*{second}*tau)
"""
            for name, first, second in (
                ("r12", "hs1", "hs2"), ("r23", "fs1", "hs2"),
                ("r14", "hs1", "fs2"), ("r34", "fs1", "fs2"),
            )
        ),
        1,
    )
    replace(
        r"^ +do 101 j=1,4 *\n +cs\(j\)=cos\(j\*tau\) *\n +101 continue *\n",
        """\
      cs(1)=tau-th1*th2
      sp=(1.0d0-th1**2)*(1.0d0-th2**2)
      cs(2)=2.0d0*cs(1)*cs(1)-sp
      cs(3)=2.0d0*cs(1)*cs(2)-sp*cs(1)
      cs(4)=2.0d0*cs(1)*cs(3)-sp*cs(2)
""",
        1,
    )
    replace(r"^( +)s=sin\(th[12]\)", r"\1s=1.0d0", 2)
    replace(r"(?<=[=(])cos\((th[12])\)", r"\1", 6)
    if separation == "rcm":
        # The shared utility places the centers of mass with these masses.
        # Atoms 1 and 3 are hydrogen.
        replace(
            r"^ +th1=r\(4\) *\n +th2=r\(5\) *\n +tau=r\(6\) *\n",
            """\
      hshare=1.007825d0/(1.007825d0+18.99840d0)
      th1=0.0d0
      th2=0.0d0
      tau=0.0d0
      do 100 j=1,3
      x(j)=(CARTNU(1,j)-CARTNU(2,j))/r1
      y(j)=(CARTNU(3,j)-CARTNU(4,j))/r2
      z(j)=(CARTNU(4,j)+hshare*(CARTNU(3,j)-CARTNU(4,j))
     * -CARTNU(2,j)-hshare*(CARTNU(1,j)-CARTNU(2,j)))/rcm
      th1=th1+x(j)*z(j)
      th2=th2+y(j)*z(j)
      tau=tau+x(j)*y(j)
  100 continue
""",
            1,
        )
    return text


# The spin-orbit fit depends on its angles through cosines and one sine only.
# An inverse cosine has no derivative at a planar shape, so the angle variables
# hold cosines. In the reactant frame, which does not use its first angle, that
# slot holds the sine of the second one.
#
# Neither frame has a torsion where one of its angles is 0 or 180 degrees. The
# deposited code then takes a fixed torsion, but the energy next to such a shape
# depends on the direction, so no value is right. The energy call reports that,
# unless the switch between the frames leaves the term less than a millionth of
# its size, 3e-10 hartree.
#
# The term also has two branches, one for each hydrogen that F can be closer to.
# Where both H-F distances are equal the energy is the deposited one, and the
# derivatives exist only if both branches give the same.
_SOC_REPAIRS = {
    "jcb3_xyz.f": (
        ("      subroutine xyzTOjcb3(ct,rt)\n",
         "      subroutine xyzTOjcb3(ct,rt,notorsion)\n"),
        ("      real*8 xvec(3,6),crop1(3),crop2(3)\n",
         "      real*8 xvec(3,6),crop1(3),crop2(3)\n      logical notorsion\n"),
        (
            """\
      rt(4)=dacos(max(-1.0d0,min(1.0d0,rt(4))))
      rt(5)=dacos(max(-1.0d0,min(1.0d0,rt(5))))
""",
            "",
        ),
        (
            """\
      rt(6)=dot_product(crop1,crop2)/dsqrt(dot_product(crop1,crop1))/
     $dsqrt(dot_product(crop2,crop2))
      
      rt(6)=dacos(max(-1.0d0,min(1.0d0,rt(6))))

      rt(6)=dacos(-1.d0)-rt(6) 
""",
            """\
      rt(4)=dsqrt(dot_product(crop2,crop2))/rt(2)/rt(3)
      notorsion=rt(4).le.1.0d-8.or.
     $ dsqrt(dot_product(crop1,crop1)).le.1.0d-8*rt(1)*rt(2)
      rt(6)=-1.0d0
      if(.not.notorsion)then
      rt(6)=-dot_product(crop1,crop2)/dsqrt(dot_product(crop1,crop1))/
     $dsqrt(dot_product(crop2,crop2))
      endif
""",
        ),
        (
            """\
      r(4) = dacos( max(-1.0d0,min(1.0d0,costh1))) ! in radians
      r(5) = dacos( max(-1.0d0,min(1.0d0,costh2))) ! in radians
""",
            """\
      r(4) = costh1
      r(5) = costh2
""",
        ),
        ("      if (dabs(dcos(r(4))*dcos(r(5))).lt.1.0d-16)then\n",
         "      if (.false.)then\n"),
        ("      subroutine cart_diJacobi(c1,r)\n",
         "      subroutine cart_diJacobi(c1,r,notorsion)\n"),
        ("      real*8 crop1(1:3),crop2(1:3)\n",
         "      real*8 crop1(1:3),crop2(1:3)\n      logical notorsion\n"),
        (
            """\
       if(dsqrt( sum(crop1(:)**2))*dsqrt(sum(crop2(:)**2)).lt.1.0d-10)
     &  then
        r(6) = 0.0d0
""",
            """\
       notorsion=
     &  dsqrt(sum(crop1(:)**2)).le.1.0d-8*dotpp(1)*dotpp(5).or.
     &  dsqrt(sum(crop2(:)**2)).le.1.0d-8*dotpp(3)*dotpp(5)
       if(notorsion)then
        r(6) = 1.0d0
""",
        ),
        ("       r(6) = dacos( max(-1.0d0,min(1.0d0,costh3)))\n",
         "       r(6) = costh3\n"),
    ),
    "soc-fh2o-nn.f": (
        (
            "      call orderxnt(xt2,xn) !xn 1st H closer to F\n",
            """\
      call orderxnt(xt2,xn) !xn 1st H closer to F
      call soc_term(xt,xn,socg)
      vgsoc=vg+socg/349.75d0
      rt(1)=dsqrt(dot_product(xn(:,1)-xn(:,3),xn(:,1)-xn(:,3)))
      rt(2)=dsqrt(dot_product(xn(:,2)-xn(:,3),xn(:,2)-xn(:,3)))
      if(dabs(rt(1)-rt(2)).le.1.0d-12)then
        xt2(:,1)=xn(:,2)
        xt2(:,2)=xn(:,1)
        xt2(:,3)=xn(:,3)
        xt2(:,4)=xn(:,4)
        call soc_term(xt,xt2,socrg)
C       The unit here is kcal/mol. 1e-8 hartree/bohr is 6.3e-6 of it.
        vgsoc=between_branches(min(100.0d0,vgsoc),
     $   min(100.0d0,vg+socrg/349.75d0),627.5d0,6.3d-6)
      endif
      vgsoc=min(100.0d0,vgsoc)
      return
      end subroutine fh2o_soc_nn

      subroutine soc_term(xt,xn,socg)
      implicit none
      real*8 xt(3,4),xt2(3,4),xn(3,4),xvec(3,6),rint(6),rt(6)
      real*8 rcom,the1,the2,phi,socg,socrg,socpg,switch
      logical noreact,noproduct
""",
        ),
        (
            "       call xyzTOjcb3(xt2,rint) !-->xt2 in HOHF order,angstrom,"
            " rt in angstrom and radians\n",
            "       call xyzTOjcb3(xt2,rint,noreact)\n",
        ),
        (
            "       call cart_diJacobi(xt2,rint) !xt2 in HOHF order,angstrom,"
            " rt in angstrom and radians\n",
            "       call cart_diJacobi(xt2,rint,noproduct)\n",
        ),
        (
            """\
      vgsoc=vg+socg/349.75d0

      vgsoc=min(100.0d0,vgsoc)

      return
      end subroutine fh2o_soc_nn
""",
            """\
      if((noreact.and.switch.gt.1.0d-6).or.
     $ (noproduct.and.1.0d0-switch.gt.1.0d-6))
     $ CALL POTLIBC_DISCONTINUOUS()
      return
      end subroutine soc_term
""",
        ),
        ("       call soc_react_ground(rcom,the2,phi,socrg)\n",
         "       call soc_react_ground(rcom,the2,rint(4),phi,socrg)\n"),
        (
            """\
      subroutine soc_react_ground(rcom,t2,phi,socrg)
      use nnparam
      implicit none
      real*8 rcom,t2,phi,socrg,r1function
""",
            """\
      subroutine soc_react_ground(rcom,t2,s2,phi,socrg)
      use nnparam
      implicit none
      real*8 rcom,t2,s2,phi,socrg,r1function
      real*8 ck(0:3),cl(0:3),sl(0:3)
""",
        ),
        (
            "      tr1basis=0.0d0\n",
            """\
      call soc_cosines(phi,ck)
      call soc_cosines(t2,cl)
      sl(0)=0.0d0
      sl(1)=s2
      sl(2)=2.0d0*t2*sl(1)
      sl(3)=2.0d0*t2*sl(2)-sl(1)
      tr1basis=0.0d0
""",
        ),
        (
            """\
          tr1basis(j)=r1function(rcom,nrcom)*dcos(dble(k)*phi)*
     $                dcos(dble(l)*t2)
""",
            "          tr1basis(j)=r1function(rcom,nrcom)*ck(k)*cl(l)\n",
        ),
        (
            """\
          tr1basis(j)=r1function(rcom,nrcom)*dcos(dble(k)*phi)*
     $                 dsin(dble(l-3)*t2)
""",
            "          tr1basis(j)=r1function(rcom,nrcom)*ck(k)*sl(l-3)\n",
        ),
        (
            "      real*8 rcom,t1,t2,phi,socpg,socps,p2function\n",
            """\
      real*8 rcom,t1,t2,phi,socpg,socps,p2function
      real*8 ck(0:3),cl(0:3),cm(0:3)
""",
        ),
        (
            "      tp2basis=0.0d0\n",
            """\
      call soc_cosines(phi,ck)
      call soc_cosines(t1,cl)
      call soc_cosines(t2,cm)
      tp2basis=0.0d0
""",
        ),
        (
            """\
          tp2basis(j)=p2function(rcom,nrcom)*dcos(dble(k)*phi)*
     $ dcos(dble(l)*t1)*dcos(dble(m)*t2)
""",
            "          tp2basis(j)=p2function(rcom,nrcom)*ck(k)*cl(l)*cm(m)\n",
        ),
        (
            "      end subroutine soc_product_ground\n",
            """\
      end subroutine soc_product_ground

      subroutine soc_cosines(c,multiple)
      implicit none
      real*8 c,multiple(0:3)
      multiple(0)=1.0d0
      multiple(1)=c
      multiple(2)=2.0d0*c*c-1.0d0
      multiple(3)=2.0d0*c*multiple(2)-c
      return
      end subroutine soc_cosines
""",
        ),
    ),
}


def _repair_spin_orbit_term(text: str, name: str) -> str:
    text = "\n".join(line.rstrip() for line in text.splitlines()) + "\n"
    # The network source, the third file of this surface, has no angles.
    for pattern, replacement in _SOC_REPAIRS.get(name, ()):
        pattern = re.sub(r"[ \t]+\n", "\n", pattern)
        if text.count(pattern) != 1:
            raise ValueError(
                f"{name} has {text.count(pattern)} matches for {pattern!r}"
            )
        text = text.replace(pattern, replacement)
    return text


def _drop_inverse_cosines(text: str, surface_id: str) -> str:
    """Use cosines where a source takes an angle only for its sine and cosine.

    An inverse cosine has no derivative when the atoms are on a line. A cosine
    clipped to 1 or -1 loses its derivatives, so the clipping goes as well.
    """

    def replace(pattern: str, replacement: str, count: int) -> None:
        nonlocal text
        text, found = re.subn(pattern, replacement, text, flags=re.I | re.M)
        if found != count:
            raise ValueError(
                f"{surface_id} has {found} matches for {pattern!r}"
            )

    if surface_id in {"clh2g3", "clh2g3v"}:
        replace(
            r"^ +if \(ctheta \.lt\. -1\.d0\) then *\n(?:.*\n){3} +end if *\n", "", 1
        )
        square = "(1.d0-ctheta)*(1.d0+ctheta)"
        if surface_id == "clh2g3":
            replace(r"^( +)stheta=dsin\(dacos\(ctheta\)\) *\n", "", 1)
            replace(r"^( +)st2=stheta\*stheta *$", rf"\1st2={square}", 1)
        else:
            replace(
                r"^( +)stheta=dsin\(dacos\(ctheta\)\) *$", rf"\1st2={square}", 1
            )
            replace(r"stheta\*stheta", "st2", 2)
        return text
    if surface_id in {"clh2gq", "clh2gqq"}:
        replace(
            r"^( +)IF \(CTHETA \.LT\. -1\.0D0\)THEN *\n(?:.*\n){5} +END IF *\n"
            r" +STHETA = SIN\(THETA\) *$",
            r"\1ST2 = (1.0D0-CTHETA)*(1.0D0+CTHETA)",
            1,
        )
        replace(r"\(STHETA\*\*2\)", "ST2", 1)
        replace(r"\(STHETA\*\*4\)", "ST2**2", 1)
        return text

    # pes-h3cl: every term of FUNCS has the sines of both angles and the cosine
    # of the dihedral in the same power. th1 and th2 hold the cosines, and phi
    # holds the product of these three.
    replace(r"dsin\(th[12]\)", "1d0", 22)
    replace(r"\bd?cos\((th[12]|phi)\)", r"\1", 52)
    replace(
        r"^ +ra4=distance\(A(?:.*\n)*?.*call dihedral\(.*\n(?:.*\n){3} +endif *\n",
        """\
      theta1=0d0
      theta2=0d0
      phi=0d0
      do i=1,3
      theta1=theta1+(x(i,1)-x(i,2))*(B(i)-A(i))/(r1*r3)
      theta2=theta2-(x(i,4)-x(i,3))*(B(i)-A(i))/(r2*r3)
      phi=phi-(x(i,1)-x(i,2))*(x(i,4)-x(i,3))/(r1*r2)
      enddo
      phi=phi-theta1*theta2
""",
        1,
    )
    return text


def _repair_nickel_methane(text: str) -> str:
    """Repair four faults of ``nich4``.

    ``SURF2`` averages over the ways to pick partners A and B from the four
    hydrogens and a surface point, and ``OOPB`` bends the other three points
    against carbon. The surface point lies at z = 0 below or above carbon, so
    its angle changes from t to pi - t when carbon crosses z = 0. At z = 0 the
    angle does not exist and the energy jumps.

    ``OOPB`` takes the normal of those three points from their order and needs
    the partner on its positive side. ``DISTA`` lists them in ascending order,
    which gives the other side in about half of the combinations, so the energy
    depended on the order of the hydrogens. The partner is A, or B when A is
    the surface point.

    ``DISTA`` turns the electron density at an atom into its distance from the
    surface: 20 bohr below 1e-6, but 200 bohr at zero. The atoms of a molecule
    pass the nickel cutoff one after the other, and while some are at 20 and
    others at 200 bohr the weights of the combinations are wrong. Zero density
    gives 20 bohr as well.

    ``SUREAM`` leaves ``F2`` and ``F3`` unset for a hydrogen in a density of
    0.5 or more. ``niheam7``, by the same authors, starts them at zero.
    """
    for pattern, replacement in (
        (
            r"^( +)HRHOD\(J\) = 0\.0 *\n(?=33 )",
            r"\g<0>\1F2(J) = 0.0\n\1F2P(J) = 0.0\n\1F3(J) = 0.0\n\1F3P(J) = 0.0\n",
        ),
        (
            r"^ +V = V - VE\(KD\)\*F\(KD\) *\n +ENDIF *\n(?=310 )",
            r"\g<0>"
            "C      The surface point is A or B in combinations 4, 8, 12 and 16\n"
            "C      to 20. OOPB uses it in all others. IFLAG9 is 1 when SURF\n"
            "C      leaves out the energy of SURF2.\n"
            "       IF (INCL(KD) .EQ. 1 .AND. KD .LT. 16 .AND.\n"
            "     +   MOD(KD,4) .NE. 0 .AND. IFLAG9 .NE. 1 .AND.\n"
            "     +   COORD(15) .EQ. 0.0D0) CALL POTLIBC_DISCONTINUOUS()\n",
        ),
        (
            r"^ +CALL OOPB \(VOOP,DVOOP,V,COORD,DXX,N3TM,DR1DX,IM\) *\n",
            "C      OOPB needs the partner on the positive side of the other three.\n"
            "      IQ = IM(1)\n"
            "      IF (IQ .EQ. 6) IQ = IM(6)\n"
            "      IH2 = IM(2)\n"
            "      IH3 = IM(3)\n"
            "      IH4 = IM(4)\n"
            "      HAND = (X(IQ)-X(IH2))*((Y(IH3)-Y(IH2))*(Z(IH4)-Z(IH2))\n"
            "     *   -(Z(IH3)-Z(IH2))*(Y(IH4)-Y(IH2)))\n"
            "      HAND = HAND+(Y(IQ)-Y(IH2))*((Z(IH3)-Z(IH2))*(X(IH4)-X(IH2))\n"
            "     *   -(X(IH3)-X(IH2))*(Z(IH4)-Z(IH2)))\n"
            "      HAND = HAND+(Z(IQ)-Z(IH2))*((X(IH3)-X(IH2))*(Y(IH4)-Y(IH2))\n"
            "     *   -(Y(IH3)-Y(IH2))*(X(IH4)-X(IH2)))\n"
            "      IF (HAND .LT. 0.0D0) THEN\n"
            "         IM(2) = IH3\n"
            "         IM(3) = IH2\n"
            "      ENDIF\n"
            r"\g<0>"
            "      IM(2) = IH2\n"
            "      IM(3) = IH3\n",
        ),
    ):
        text, found = re.subn(pattern, replacement, text, flags=re.I | re.M)
        if found != 1:
            raise ValueError(f"nich4 has {found} matches for {pattern!r}")
    pattern = r"^( +R\(MAPB2\(KC,[1-5]\)\) = )200\.0\b"
    text, found = re.subn(pattern, r"\g<1>20.0", text, flags=re.I | re.M)
    if found != 6:
        raise ValueError(f"nich4 has {found} matches for {pattern!r}")
    return text


# The energy has the square of a distance that is zero at a flat shape. ABS has no
# derivative there, so the dual numbers would lose the curvature of the square.
# Each entry is a pattern, its replacement and its number of matches.
_OUT_OF_PLANE_DISTANCES = (
    (
        r"^([ \t]*)evalod = abs\((dot_product\(ril, eijxeik\)/sinjik)\)$",
        r"\1evalod = \2", 1,
    ),
    (
        r"^([ \t]*)ee = 0\.5d0\*k\*\(q-q0\)\*\*2\n[ \t]*gg = k\*\(q-q0\)$",
        r"\1ee = 0.5d0*k*square_of_shifted_abs(q, -q0)\n\1gg = k*(abs(q)-q0)", 1,
    ),
)
_THIOPHENOL_TORSION = (
    (
        r"^([ \t]*)qps\(2\) = 0\.5\*\(abs\((evalSP1\([^()]*\))\)\+[ \t]*"
        r"(?:&[ \t]*\n)?[ \t]*abs\((evalSP1\([^()]*\))\)\)$",
        r"\1qps(2) = mean_size_of_torsions(\2, &\n\1  \3)", 1,
    ),
)
FLAT_SHAPES = {
    **dict.fromkeys(
        (
            "phsch3-aprp", "phsch3-ia", "phsch3-ii", "phsch3-iii",
            "phsch3-s-1-8", "phsch3-s-2-0", "phsch3-s-2-2", "phsch3-s-2-5",
        ),
        _OUT_OF_PLANE_DISTANCES,
    ),
    "phsh-aprp": _OUT_OF_PLANE_DISTANCES + _THIOPHENOL_TORSION,
}


def _keep_curvature_of_squares(text: str, surface_id: str) -> str:
    for pattern, replacement, expected in FLAT_SHAPES.get(surface_id, ()):
        text, count = re.subn(pattern, replacement, text, flags=re.I | re.M)
        if count != expected:
            raise ValueError(
                f"{surface_id} has {count} matches for the square {pattern!r}"
            )
    return text


def _mark_bend_kinks(text: str, surface_id: str) -> str:
    """Tell the arithmetic which angles set the energy of a bend.

    A bend energy has a kink where the atoms are in line, unless its slope in
    the angle is zero there. An inverse cosine has no derivative at that point,
    and a clipped one is a constant, so a force came back that does not exist.
    ``angle_at_kink`` takes the cosine, the rest angle and three factors of that
    slope, and ``src/kink.c`` decides.
    """
    if not re.search(r"(?im)^ +theta\(i,j\)=acos\(costh\(i,j\)\)", text):
        return text

    def replace(pattern: str, replacement: str, *counts: int) -> None:
        nonlocal text
        text, found = re.subn(pattern, replacement, text, flags=re.I | re.M)
        if found not in counts:
            raise ValueError(
                f"{surface_id} has {found} matches for {pattern!r}"
            )

    ethane = surface_id.startswith("c2h6")
    replace(
        r"^( +)theta\((i(?:\+4)?),(j(?:\+4)?)\)=acos\(costh\(\2,\3\)\) *$",
        r"\1theta(\2,\3)=angle_at_kink(costh(\2,\3),theta0(\2,\3)," "\n"
        r"     *       fk0(\2,\3),f1(\2),f1(\3))",
        4 if ethane else 1,
    )
    replace(
        r"^( +)delta\(in\(ii\)\)=acos\(argd\(in\(ii\)\)\)"
        r"-((?:op)?theta0)\(i,in\(ii\)\) *$",
        r"\1delta(in(ii))=angle_at_kink(argd(in(ii))," "\n"
        r"     *       \2(i,in(ii)),fdelta(i),1.0d0,1.0d0)" "\n"
        r"     *       -\2(i,in(ii))",
        2 if ethane else 1,
    )
    # Many surfaces test the hand of three hydrogens and trade two of them, so
    # the cosine always has one sign. It is that of -abs(cosine), or of
    # abs(cosine) for NH3, and the angle turns where the center is in the plane.
    hand = re.search(r"(?i)if *\(argd\(in\(ii\)\)\.([gl]t)\.0\.d0\) then", text)
    # HORDER trades two hydrogens when one group of three has the wrong hand,
    # which turns the normals of all four groups, so the energy jumps where
    # carbon is in the plane of that group. ch4o98-2001 by the same authors
    # tests each group.
    groups = surface_id in {"ch5jg2", "ch5jg2001", "ch5jg2008"}
    if hand or groups:
        bend = (
            r"angle_at_kink\((argd\(in\(ii\)\)),\n"
            r"( +\* +)((?:op)?theta0\(i,in\(ii\)\)),fdelta\(i\),1\.0d0,1\.0d0\)"
        )
        tilt = r"tilt_at_kink(\1," "\n" r"\2\3,fdelta(i))"
        if hand and hand[1].lower() == "lt":
            tilt = (
                r"acos(-1.0d0)-tilt_at_kink(\1," "\n"
                r"\2acos(-1.0d0)-\3,fdelta(i))"
            )
        replace(bend, tilt, 1)
    if re.search(r"(?im)^ +termth=-1\.0d0/sqrt\(", text):
        # The deposit computes these forces itself. Where the cosine keeps its
        # sign, its angle is that of -abs(cosine), which turns the slope.
        turn = "sign(1.0d0,-argd(in(ii)))*" "\n     *       " if groups else ""
        plane_rest = re.search(r"(?im)-((?:op)?theta0)\(i,in\(ii\)\) *$", text)[1]
        replace(
            r"^( +)termth=(-1\.0d0/sqrt\(1\.0d0-costh\(i,j\)\*costh\(i,j\)\)) *$",
            r"\1termth=slope_at_kink(\2," "\n"
            r"     *       costh(i,j),theta0(i,j),fk0(i,j),f1(i),f1(j))",
            1,
        )
        replace(
            r"^( +)deldot=(-?1\.0d0/sqrt\(1\.0d0-argd\(in\(ii\)\)\*\*2\))\*",
            (
                rf"\1deldot={turn}slope_at_fold(\2," "\n"
                rf"     *       argd(in(ii)),{plane_rest}(i,in(ii)),fdelta(i))*"
            )
            if hand or groups
            else (
                r"\1deldot=slope_at_kink(\2," "\n"
                rf"     *       argd(in(ii)),{plane_rest}(i,in(ii)),fdelta(i),"
                "\n     *       1.0d0,1.0d0)*"
            ),
            2,
        )
    if "angh2o(i) = acos(cosine)" in text:
        rest = re.search(r"(?im)^ +dang = \(angh2o\(i\) - (\w+)\)", text)[1]
        stiffness = "fkh2oeq*(1-tanh(alph2o*(rbh(i)-r0hh))),1.0d0,1.0d0)"
        replace(r"^ +cosine = min\(1\.d0, max\(-1\.d0, cosine\)\) *\n", "", 1)
        if surface_id in {"ch4cn-2016", "nh3cn"}:
            # H-C-N rests at 180 degrees, where the energy has no kink.
            replace(
                r"^( +)angh2o\(i\) = acos\(cosine\) *$",
                r"\1angh2o(i) = straight_bend(cosine," "\n"
                rf"     *       {stiffness}",
                1,
            )
            replace(rf"^ +dang = \(angh2o\(i\) - {rest}\) *\n", "", 1)
            replace(
                r"^( +)vip=vip\+0\.5d0\* fkh2o\(i\) \* dang \* dang *$",
                r"\1vip=vip+0.5d0* fkh2o(i) * angh2o(i)",
                1,
            )
        else:
            replace(
                r"^( +)angh2o\(i\) = acos\(cosine\) *$",
                rf"\1angh2o(i) = angle_at_kink(cosine,{rest}," "\n"
                rf"     *       {stiffness}",
                1,
            )
    if surface_id == "c2h6f-rev2019":
        replace(r"^     -   ACos\(\(\(xb", "     -   angle_at_kink(((xb", 1)
        replace(
            r"(\(zc - zh\)\*\*2\)\))\)\)\*\*4\*",
            r"\1,0.75d0*Pi," "\n" r"     -         FK0CHF,1.0d0,1.0d0))**4*",
            1,
        )
    if surface_id in {"c2h7", "c2h7pot5"}:
        replace(
            r"^( +)FUNCTION xangle\(a,b,c\) *$",
            r"\1FUNCTION xangle(a,b,c,rest,factor)",
            1,
        )
        replace(
            r"^( +)double precision xangle *\n( +double precision xdist)",
            r"\1double precision xangle,rest,factor" "\n" r"\2",
            1,
        )
        replace(
            r"^( +)xangle = dabs\(dacos\(sum\)\) *$",
            r"\1xangle = angle_at_kink(sum,rest,factor,1.0d0,1.0d0)",
            1,
        )
        for name, bond in (("hch", "H"), ("cch", "C")):
            replace(
                rf"^( +t{name}\(\d\) = xangle\(\w+,\w+,{bond}\d)\)",
                rf"\1,t0{name}*PI/180.0d0,kt{name})",
                6,
            )
        # The bends and tilts with H5 leave the energy again.
        replace(
            r"^( +theta(\d\d)=xangle\(H(\d),C1,H([34]))\) *$",
            r"\1,theta0\2," "\n" r"     1   xk0\2*xk\3*xk\4)",
            3,
        )
        replace(
            r"^( +theta(\d\d)=xangle\(H\d,C1,H5)\) *$",
            r"\1,theta0\2,0.0d0*xk0\2)",
            3,
        )
        # The tilt of a bond from the normal of three hydrogens takes the size
        # of its cosine, so it turns where the bond lies in their plane.
        replace(r"^ +doti=-dabs\(doti\) *\n", "", 1)
        replace(
            r"^( +)deltai=dacos\(doti/\(ri\*rn\)\) *$",
            r"\1deltai=doti/(ri*rn)",
            1,
        )
        strengths = "".join(re.findall(r"(?im)^ +call calcfh\(.*\n", text))
        replace(r"^ +call calcfh\(.*\n", "", 4)
        replace(r"^( +call steckdel\(.*,d23\))", strengths + r"\1", 1)
        replace(
            r"^( +delta([234])(\d)=)d\2\3-(theta0\2\3) *$",
            r"\1tilt_at_kink(d\2\3,\4,fd\2)-\4",
            9,
        )
        replace(
            r"^( +delta(5\d)=)d\2-(theta0\2) *$",
            r"\1tilt_at_kink(d\2,\3,0.0d0)-\3",
            3,
        )
    return text


def _mark_methane_kinks(text: str, surface_id: str) -> str:
    """Do for the methane of ``ch5j1``, ``ch5j2`` and ``nich4`` what
    ``_mark_bend_kinks`` does for the other bends.

    These hold six H-C-H angles, and three angles between a C-H bond and the
    normal of the plane of three hydrogens. ``nich4`` also puts a surface point
    in that plane, straight below carbon. With two hydrogens at the same height
    as that point, the bond to it is the normal itself.

    ``nich4`` maps the distances to the surface point, so the cosine of an angle
    at that point can lie far beyond 1. The source then sets it to 0.999999999,
    which is 1 in single precision. That would look like a kink, so the cosine
    is kept and ``src/kink.c`` holds the angle at 0 or 180 degrees.
    """
    if surface_id not in {"ch5j1", "ch5j2", "nich4"}:
        return text

    def replace(pattern: str, replacement: str, count: int) -> None:
        nonlocal text
        text, found = re.subn(pattern, replacement, text, flags=re.I | re.M)
        if found != count:
            raise ValueError(
                f"{surface_id} has {found} matches for {pattern!r}"
            )

    for target, rest in ((r"O", "ASF"), (r"Y1\(I\)", "ASB")):
        replace(
            rf"^( +)({target}) = AG\(I\)-{rest} *$",
            r"\1\2 = angle_at_kink(ACS(I)," "\n"
            rf"     *       {rest},DK(I),1.0D0,1.0D0)-{rest}",
            1,
        )
    delta = r"^( +)DELTA\(I\) = ACOS\(GAMMA\(I\)\)-PHINOT *$"
    strength = r"     *       TANH(A3*(RSTAR-RNOT)*(RSTAR-B3)**2)"
    if surface_id in {"ch5j1", "ch5j2"}:
        # GAMMA is positive for one hand of methane, which the source does not
        # test. The angle of the other hand comes from the size of GAMMA.
        replace(
            delta,
            r"\1DELTA(I) = tilt_at_kink(GAMMA(I),PHINOT," "\n"
            + strength + ")-PHINOT",
            1,
        )
    else:
        replace(
            delta,
            r"\1DELTA(I) = angle_at_kink(GAMMA(I),PHINOT," "\n"
            + strength + "," "\n"
            r"     *       1.0D0,1.0D0)-PHINOT",
            1,
        )
    if surface_id == "nich4":
        replace(
            r"^ +IF \(X \.(?:GE\. |LE\. -)1\.0\) THEN *\n"
            r" +X = -?0\.999999999 *\n +ENDIF *\n",
            "",
            6,
        )
    return text


def _mark_missing_planes(text: str, surface_id: str) -> str:
    """Tell the arithmetic where a term needs a plane or a torsion.

    The out-of-plane bend of a methane takes angles from the normal of the plane
    of three hydrogens. With these in line there is no normal, and the source
    divides rounding errors by each other. The energy has another limit from
    each side. ``c2h7`` and ``c2h7pot5`` have a point on the C-C bond in place of one
    hydrogen. They also use the torsion about that bond, which has no value with
    a hydrogen on the line of both carbons.
    ``src/kink.c`` tells whether the term counts, and the call then ends as at
    other jumps of an energy.
    """
    def replace(pattern: str, replacement: str, count: int) -> None:
        nonlocal text
        text, found = re.subn(pattern, replacement, text, flags=re.I | re.M)
        if found != count:
            raise ValueError(
                f"{surface_id} has {found} matches for {pattern!r}"
            )

    if surface_id in {"c2h7", "c2h7pot5"}:
        replace(
            r"^( +)SUBROUTINE steckdel\(v1,v2,v3,vi,deltai\) *$",
            r"\1SUBROUTINE steckdel(v1,v2,v3,vi,deltai,fdi,hdi)",
            1,
        )
        replace(
            r"^( +)double precision deltai *$",
            r"\g<0>\n\1double precision fdi,hdi",
            1,
        )
        replace(
            r"^( +call steckdel\(.*),(d([234])\d)\) *$",
            r"\1,\2," "\n" r"     1     fd\3,hd\3)",
            9,
        )
        # The tilts with H5 in the center leave the energy again.
        replace(
            r"^( +call steckdel\(.*),(d5\d)\) *$",
            r"\1,\2," "\n" r"     1     0.0d0*fd5,0.0d0*hd5)",
            3,
        )
        replace(
            r"^( +)rn  =dsqrt\(rn\) *$",
            r"\g<0>\n"
            r"\1call plane_at_line(pn(1),pn(2),pn(3),rn," "\n"
            r"     1     v21(1),v21(2),v21(3),v31(1),v31(2),v31(3)," "\n"
            r"     1     v1(1),v1(2),v1(3),fdi,hdi)" "\n"
            r"\1doti=(pn(1)*vi(1))+(pn(2)*vi(2))+(pn(3)*vi(3))",
            1,
        )
        replace(
            r"^( +)FUNCTION xtorsion\(a,b,c,d\) *$",
            r"\1FUNCTION xtorsion(a,b,c,d,strength)",
            1,
        )
        replace(
            r"^( +)double precision xtorsion *\n(?=C)",
            r"\1double precision xtorsion,strength" "\n",
            1,
        )
        replace(
            r"^( +phcch\(\d\)=xtorsion\(H([234]),C1,C5,H\d)\) *$",
            r"\1," "\n" r"     1     v3hcch*swt1(\2-1))",
            9,
        )
        replace(
            r"^( +)call crossprod\(rab,rcb,u\) *$",
            r"\1if(no_torsion(rab,rcb,rcd,strength)) then" "\n"
            r"\1  xtorsion=0.0d0" "\n"
            r"\1  return" "\n"
            r"\1end if" "\n"
            r"\g<0>",
            1,
        )
        return text
    if surface_id in {"ch5j1", "ch5j2", "nich4"}:
        nickel = surface_id == "nich4"
        replace(
            r"^( +)GCROSS = SQRT\(CROSSX\*\*2\+CROSSY\*\*2\+CROSSZ\*\*2\) *$",
            r"\g<0>\n"
            r"\1CALL plane_at_line(CROSSX,CROSSY,CROSSZ,GCROSS," "\n"
            r"     *   XDIF(1),YDIF(1),ZDIF(1),XDIF(2),YDIF(2),ZDIF(2)," "\n"
            r"     *   RV(1,1),RV(1,2),RV(1,3)," "\n"
            r"     *   FCH3*TANH(A3*(RSTAR-RNOT)*(RSTAR-B3)**2)," "\n"
            r"     *   HCH3*TANH(A3*(RSTAR-RNOT)*(RSTAR-B3)**2)"
            + (",\n     *   JUMP=NOPLAN)" if nickel else ")"),
            1,
        )
        if nickel:
            # Only the combinations that SURF2 keeps have a part in the energy.
            replace(
                r"^ +DIMENSION DVOOP\(18\),XDIF\(2\).*$",
                r"\g<0>\n      COMMON /NOPLCM/ NOPLAN,NOPLNS(20)",
                1,
            )
            replace(
                r"^ +DIMENSION COORD\(N3TM\),DX\(N3TM\),VDX\(20,N3TM\).*$",
                r"      COMMON /NOPLCM/ NOPLAN,NOPLNS(20)\n\g<0>",
                1,
            )
            replace(
                r"^( +)VE\(K\) = ENERGY *$",
                r"\g<0>\n\1NOPLNS(K) = NOPLAN",
                1,
            )
            replace(
                r"^( +)IF \(INCL\(KD\) \.EQ\. 1 \.AND\. KD \.LT\. 16",
                r"\1IF (INCL(KD) .EQ. 1 .AND. NOPLNS(KD) .EQ. 1 .AND." "\n"
                r"     +   IFLAG9 .NE. 1) CALL POTLIBC_DISCONTINUOUS()" "\n"
                r"\g<0>",
                1,
            )
        return text
    if not re.search(r"(?im)^ +call opbend\(vop\) *$", text):
        return text
    unit = re.search(
        r"(?ims)^ +subroutine calcdelta\(.*?^ +end *$", text
    )
    marked, found = re.subn(
        r"(?im)^( +)norma=sqrt\(norma\) *$",
        r"\g<0>\n"
        r"\1call plane_at_line(axb(1),axb(2),axb(3),norma," "\n"
        r"     *       a(1),a(2),a(3),b(1),b(2),b(3)," "\n"
        r"     *       tch(in(1),1),tch(in(1),2),tch(in(1),3)," "\n"
        r"     *       fdelta(i),hdelta(i),dfdelta(i,i))",
        unit[0],
    )
    if found != 1:
        raise ValueError(f"{surface_id} has another out-of-plane bend")
    return text[: unit.start()] + marked + text[unit.end() :]


def _mark_equally_near_atoms(text: str) -> str:
    """Compare the C-H-F bends of all equally near atoms in the C2H6F source.

    ``chfbend`` uses the carbon and the hydrogen that are nearest to fluorine.
    The bend changes when another atom becomes the nearest, and with it the
    energy or the force. The loops run over the nearest atoms, so elsewhere they
    evaluate the bend of the source once. ``src/kink.c`` decides on the others.
    """
    for pattern, replacement in (
        (
            r"^ +i = ihchf *\n(?=c *\n +if \(jchf\.eq\.1\) then *\n)",
            "       nties = 0\n"
            "       do jchf = 1, 2\n"
            "       if (jchf.eq.1.and..not.equally_near(rc1b,rcb)) cycle\n"
            "       if (jchf.eq.2.and..not.equally_near(rc2b,rcb)) cycle\n"
            "       do i = 1, 6\n"
            "       if (.not.equally_near(rbh(i),rbh(ihchf))) cycle\n",
        ),
        (
            r"^ +vchf = FK0CHF\*\((0\.75d0\*Pi - *\n(?:     -.*\n){4}?"
            r"     - +FK0CHF,1\.0d0,1\.0d0\))\)\*\*4\* *\n"
            r"     -  \((1 - Tanh\(.*\n     -.*\*\*2)\) *\n",
            r"       bend = \1" "\n"
            r"       fade = \2" "\n"
            "       vtie = FK0CHF*bend**4*fade\n"
            "       if (nties.eq.0) then\n"
            "       vchf = vtie\n"
            "       else\n"
            "       if (jumps_at_tie(vchf,vtie,0.03812d0))\n"
            "     *       call potlibc_discontinuous()\n"
            "       vchf = term_at_tie(vchf,FK0CHF*bend**3*fade,0.03812d0)\n"
            "       endif\n"
            "       nties = nties+1\n"
            "       enddo\n"
            "       enddo\n",
        ),
    ):
        text, found = re.subn(pattern, replacement, text, flags=re.I | re.M)
        if found != 1:
            raise ValueError(f"C2H6F source has {found} matches for {pattern!r}")
    return text


_APRP_SULFIDES = {
    "phsch3-aprp", "phsch3-ia", "phsch3-ii", "phsch3-iii", "phsch3-s-1-8",
    "phsch3-s-2-0", "phsch3-s-2-2", "phsch3-s-2-5", "phsh-aprp",
}
_ETHANES = {
    "c2h6cl-rev2019", "c2h6f-rev2019", "c2h6h-rev2019", "c2h6o-v2020",
    "c2h6oh-v2020",
}
# These sources take a normal, a torsion or an axis from atoms in line.
_LINE_LIMITS = _APRP_SULFIDES | _ETHANES | {
    "ch3nh2", "h2o2", "nh3code1", "nh3code2", "phoh-aprp",
}
# These sources take the angle between H-H and the line from its center to Na.
_MIDPOINT_AXES = {"nah25f", "nah25f2001", "nah25g", "nah25g2001"}


def _mark_line_limits(text: str, surface_id: str) -> str:
    """Give the source a limit where atoms in line leave no normal or torsion.

    ``normal_at_line``, ``torsion_at_line``, ``no_perpendicular_part`` and
    ``trisector_at_line`` do nothing at other shapes. In line they set the result
    for one way off the line. The adapter compares several ways, see
    ``_line_limit_bridge``. This finds out whether the energy depends on the
    missing plane, however the source uses it.
    """
    if surface_id not in _LINE_LIMITS | _MIDPOINT_AXES:
        return text

    def replace(pattern: str, replacement: str, count: int) -> None:
        nonlocal text
        text, found = re.subn(pattern, replacement, text, flags=re.I | re.M)
        if found != count:
            raise ValueError(
                f"{surface_id} has {found} matches for {pattern!r}"
            )

    if surface_id in _MIDPOINT_AXES:
        # The square of RNAG is a difference of squared distances, so rounding
        # leaves up to 1e-14 of these. The angle has no value then. The source
        # still stops where all atoms coincide.
        replace(
            r"^( +)if \(rnag\.lt\.1\.d-10\) stop 'RNAG < 1\.D-10' *$",
            r"\1if (rnag*rnag.lt.1.d-14*r2s)" "\n"
            r"     &  call potlibc_discontinuous()" "\n" r"\g<0>",
            2,
        )
    elif surface_id in _APRP_SULFIDES:
        replace(
            r"^end function evalTO *$",
            "  if (torsion_at_line(evalTO, &\n"
            "    (/x(:,i),x(:,j),x(:,k),x(:,l)/), (/i,j,k,l/))) continue\n"
            r"\g<0>",
            1,
        )
        # The coupling of the states takes the torsions of the ring in degrees.
        replace(
            r"^ +qr\(iterm\) = evalTO\(x, ii, jj, kk, ll\) *$",
            r"\g<0>\n"
            "        if (torsion_at_half_turn(qr(iterm), &\n"
            "          (/x(:,ii),x(:,jj),x(:,kk),x(:,ll)/))) continue",
            1,
        )
        replace(
            r"^ +call xprod\(cross1, elj, elk\) *$",
            r"\g<0>\n"
            "  if (normal_at_line(x(:,j),x(:,l),x(:,k), &\n"
            "    (/j,l,k/),cross1)) sinjlk = 1d0",
            1,
        )
        replace(
            r"^ +sinjik = sin\(evalBA\(x, j, i, k\)\) *$",
            r"\g<0>\n"
            "  if (normal_at_line(x(:,j),x(:,i),x(:,k), &\n"
            "    (/j,i,k/),eijxeik)) sinjik = 1d0",
            1,
        )
        replace(
            r"^ +eZ\(:\) = etmp\(:\)/sqrt\(dot_product\(etmp, etmp\)\) *$",
            r"\g<0>\n"
            "  if (normal_at_line(x(:,k),x(:,j),x(:,i), &\n"
            "    (/k,j,i/),eZ)) continue",
            1,
        )
        replace(
            r"^ +ep\(:\) = etmp\(:\)/sqrt\(dot_product\(etmp, etmp\)\) *$",
            r"\g<0>\n"
            "  if (no_perpendicular_part(e45,eX,(/l,m/),ep)) continue",
            1,
        )
    elif surface_id in _ETHANES:
        calls = re.compile(
            r"^( +)call dihedro\((\d),(\d),(\d),(\d),dihed\) *\n"
            r" +(thetahcch\(\d\))=dihed\*pi/180\.0d0 *$",
            flags=re.I | re.M,
        )

        def mark(match: re.Match[str]) -> str:
            atoms = [int(atom) for atom in match.group(2, 3, 4, 5)]
            slices = ",".join(f"q({3*atom-2}:{3*atom})" for atom in atoms)
            return (
                f"{match[0]}\n{match[1]}if (torsion_at_line({match[6]},\n"
                f"     *   (/{slices}/),\n"
                f"     *   (/{','.join(map(str, atoms))}/))) continue"
            )

        text, found = calls.subn(mark, text)
        if found != 9:
            raise ValueError(f"{surface_id} has {found} torsions")
    elif surface_id == "ch3nh2":
        replace(
            r"^( +)dihedr2=ra *$",
            r"\g<0>\n"
            r"\1if (torsion_at_line(dihedr2," "\n"
            r"     *   (/X(i),Y(i),Z(i),X(j),Y(j),Z(j)," "\n"
            r"     *   X(k),Y(k),Z(k),X(l),Y(l),Z(l)/)," "\n"
            r"     *   (/i,j,k,l/))) dihedr2=cos(dihedr2)",
            1,
        )
    elif surface_id == "phoh-aprp":
        replace(
            r"^(?=C Setting the range of dihedral angle)",
            "      if (torsion_at_line(dihedr,\n"
            "     $   (/X(i),Y(i),Z(i),X(j),Y(j),Z(j),\n"
            "     $   X(k),Y(k),Z(k),X(l),Y(l),Z(l)/),\n"
            "     $   (/i,j,k,l/))) continue\n",
            1,
        )
        # The source stops the program at a normal of length zero.
        replace(
            r"^(?=C Check if whether ai = 180)",
            "      if (normal_at_line((/X(k),Y(k),Z(k)/),\n"
            "     $   (/X(j),Y(j),Z(j)/),(/X(l),Y(l),Z(l)/),\n"
            "     $   (/k,j,l/),u)) si=1.0d0\n",
            1,
        )
        # The coupling of the states takes the torsions of the ring as numbers.
        replace(
            r"^(?=C Test\nC +do i=1,nqtc *$)",
            "      do i=1,ntot\n"
            "        if (torsion_at_half_turn(qtc(i),(/\n"
            "     $     X(itot(1,i)),Y(itot(1,i)),Z(itot(1,i)),\n"
            "     $     X(itot(2,i)),Y(itot(2,i)),Z(itot(2,i)),\n"
            "     $     X(itot(3,i)),Y(itot(3,i)),Z(itot(3,i)),\n"
            "     $     X(itot(4,i)),Y(itot(4,i)),Z(itot(4,i))/))) continue\n"
            "      enddo\n",
            1,
        )
    elif surface_id == "h2o2":
        replace(
            r"^( +)THOOH = ACOS\(N/D\).*$",
            r"\g<0>\n"
            r"\1IF (torsion_at_line(THOOH,X(1:12),(/1,2,3,4/))) CONTINUE",
            1,
        )
    else:
        replace(
            r"^(?=C *\nC Get the value of  beta)",
            "        if (trisector_at_line(ut,x(1:12))) continue\n",
            1,
        )
    return text


def _drop_unused_ethane_angles(text: str) -> str:
    """Drop angles that a C2H6X surface computes outside its arrays.

    ``switchf`` sets s3(4) and s3(8) to 1, and ``opbend`` multiplies its
    angles by 1-s3(4) and 1-s3(8), so its term is always zero. ``calcdelta2``
    counts the hydrogens of the second methyl group from 5 to 7 where the
    arrays hold them at 4 to 6, and reads outside ``q``, ``tc2h`` and ``rc2h``.
    ``chfbend`` in the C2H6F source fills three arrays that nothing reads, with
    an index up to 6 where they hold 4 values.
    """
    text, found = re.subn(
        r"^( +)call opbend\(vop\) *$", r"\1vop=0d0", text, flags=re.I | re.M
    )
    constant = re.findall(r"^ +s3\([48]\)=1\.0d0 *$", text, flags=re.I | re.M)
    if found != 1 or len(constant) != 2:
        raise ValueError("C2H6X source has another out-of-plane term")
    text, found = re.subn(
        r"^ +coschb\(i\)=tc[12]h\(i,1\).*?^ +dthchb\(i\)=pi-thetachb\(i\) *\n",
        "", text, flags=re.I | re.M | re.S,
    )
    if found != (2 if "chfbend" in text else 0):
        raise ValueError("C2H6F source has other unused angles")
    return text


def _keep_distant_energy(text: str) -> str:
    """Evaluate an OH2 surface once at every distance and keep its derivatives.

    Beyond 30 bohr the deposited code evaluates the energy four times for a
    numerical derivative. ``oh2sl2001`` converts the distances from bohr to
    angstrom again each time, so its deposited energies are wrong there, and
    this departs from them. Without these passes the surface agrees with
    ``oh2sl``. The deposit then cuts the energy to eight decimals with ``INT``,
    which has no derivative.
    """
    for pattern, expected in (
        (r"^ +if *\(r\(?[12]\)?\.gt\.30\.d0\) *ic=1 *\n", 2),
        (r"^ +v\(4\)=int\(v\(4\)\) *\n", 1),
    ):
        text, found = re.subn(pattern, "", text, flags=re.I | re.M)
        if found != expected:
            raise ValueError(
                f"OH2 source has {found} matches for {pattern!r}"
            )
    return text


def _set_quintic_end(text: str) -> str:
    """Set F before the last piece of the CH5 angle switch uses it.

    THETA joins two lines with a quintic between DIJ-DELTA and DIJ. The deposit
    computes its coefficients from F, and sets F to PI/2 three lines later. The
    energies there depart from the deposit, as SURFACE_NOTES tells.
    """
    text, found = re.subn(
        r"^( +FK1 = \(TAU-4\.0D0\*CP\*\(DIJ-DELTA-RE\(1\)\)-F\)/\(DELTA\*\*3\) *\n"
        r"(?:.*\n){4})( +F = PI/2\.0D0 *\n)",
        r"\2\1", text, flags=re.M,
    )
    if found != 1:
        raise ValueError("CH5 source has another angle switch")
    return text


def _trade_incoming_hydrogen(text: str) -> str:
    """Give the out-of-plane term of a CH5 surface the hydrogens that it expects.

    The surface treats the hydrogen farthest from carbon as the incoming one.
    SWITCH trades its distances with those of atom 6, but OOPB gets the
    coordinates in the order of the caller. The derivatives of the dual numbers
    follow the trade, so the forces need no trade back.
    """
    text, found = re.subn(
        r"^( +CALL OOPB \(VOOP,DVOOP,V,COORD,DXX\) *\n)",
        """\
      IF (KMAX.LT.5) THEN
         DO I = 1, 3
            STORE = COORD(3*KMAX-3+I)
            COORD(3*KMAX-3+I) = COORD(15+I)
            COORD(15+I) = STORE
         ENDDO
      ENDIF
\\1""", text, flags=re.M,
    )
    if found != 1:
        raise ValueError("CH5 source has another out-of-plane term")
    return text


def _find_tied_hydrogens(text: str) -> str:
    """List the hydrogens that a CH5 surface could take as the incoming one.

    That is the hydrogen farthest from carbon. Where two of them are equally far,
    the energy has a value for each choice. LTIED marks the choices that the
    source did not take, and KTAKE makes it take one. The energy bridge compares
    the values.
    """
    for pattern, replacement in (
        (
            r"^( +DATA EVCON .*\nC *\n +CALL CARTOU)",
            r"      COMMON /TIEDCM/ KTAKE,LTIED(5)" "\n" r"\1",
        ),
        (
            r"^   40 (CALL SWITCH \(KMAX,1,)",
            """\
   40 IF (KTAKE.GT.0) THEN
         KMAX = KTAKE
      ELSE
         DO I = 1, 5
            LTIED(I) = 0
            IF (I.NE.KMAX.AND.AR(I).GE.RHMAX*(1.0D0-1.4D-14)) LTIED(I)=1
         ENDDO
      ENDIF
      \\1""",
        ),
    ):
        text, found = re.subn(pattern, replacement, text, flags=re.M)
        if found != 1:
            raise ValueError(f"CH5 source has {found} matches for {pattern!r}")
    return text


def _always_interchange_bonds(text: str) -> str:
    """Evaluate the second orientation of an OH2 surface at equal bonds too.

    The source mixes the energy of (R1, R2, R3) with that of (R3, R2, R1). At
    R1 = R3 it copies the first for the second. The values are equal there, but
    the derivatives along R1 and R3 are exchanged.
    """
    text, found = re.subn(
        r"^ +IF \(ABS\(F-0\.5D0\) \.LT\. 1\.D-10\) THEN *\n"
        r"(?:.*\n){6,7}? +ELSE (IF \(OMF \.GT\. 1\.D-10\) THEN) *$",
        r"      \1", text, flags=re.M,
    )
    if found != 1:
        raise ValueError("OH2 source has another shortcut for equal bonds")
    return text


# potlibc takes the lowest state of these sources from ``lowest_eigenvalue``, which
# leaves the vectors unset. Only the gradient of the source uses them.
_LOWEST_STATE = {"brh2dim3c", "brh2dim3c2001", "clh2dim3c", "clh2dima", "clh2dims"}
# A motion out of the plane changes no distance to first order, so the size of the
# seeds also comes from the second derivatives of the distances.
_DISTANCE_SEEDS = (
    "     3   MAX(MAXVAL(ABS(R(1:3)%A)),\n"
    "     4   MAXVAL(R(1:3)%RE)*MAXVAL(ABS(R(1:3)%AB))),\n"
    "     5   MAX(1.D0,MAXVAL(ABS(R(1:3)%B))))"
)

# Their gradient takes the slope of a spline from the function that evaluates it.
_SPLINE_SLOPES = {
    f"oh2m{name}{year}" for name in ("2ap", "2adp", "3n", "3a") for year in ("", "2001")
}


def _repair_spline_slope(text: str, surface_id: str) -> str:
    """Keep the slope of an OH2 spline until the call that returns it.

    The spline function computes ``DERIV`` with the value, and its next call returns
    it, but the source does not save it, so an optimized build loses it between the
    calls. A handle has the static storage of its plugin to itself, so the saved
    value is not shared.

    ``PREM22`` of ``oh2m3a`` leaves ``NSURF`` out of ``/PT2CM/``, so it reads the zero
    of ``NSURF`` as ``NDER`` and computes no derivative of the collinear energy.
    """
    text, found = re.subn(
        r"^      N = NN *$", r"      SAVE DERIV\n\g<0>", text, flags=re.M
    )
    if found != 1:
        raise ValueError(f"{surface_id} has {found} spline functions")
    if surface_id == "oh2m3a":
        text, found = re.subn(
            r"^( +COMMON /PT2CM/ )NDER, NDUM\(21\) *$",
            r"\1NSURF, NDER, NDUM(21)", text, flags=re.M,
        )
        if found != 1:
            raise ValueError("oh2m3a has another common block for its flags")
    return text


def _keep_small_bends(text: str) -> str:
    """Keep the bend terms of a DIM-3C source close to the line.

    ``LCOL`` drops three matrix elements where the square of a sine is below
    1e-6. The energy then has a step at the edge of that range, depends on the
    order of the two hydrogens near it, and has another curvature inside. The
    elements vanish with the sines, so only the root of zero needs a guard. The
    derivatives of the EISPACK iteration lose their digits near the line, those
    of ``lowest_eigenvalue`` do not.
    """
    def replace(pattern: str, replacement: str, count: int) -> None:
        nonlocal text
        text, found = re.subn(pattern, replacement, text, flags=re.M)
        if found != count:
            raise ValueError(
                f"DIM-3C source has {found} matches for {pattern!r}"
            )

    replace(r"^ +LCOL = SNA2 \.LT\. EPS *\n", "", 1)
    replace(
        r"^ +(SN[AB]) = SQRT\((SN[AB]2)\) *$",
        r"      LCOL = \2 .LE. 0.D0\n"
        r"      \1 = 0.D0\n"
        r"      IF(.NOT.LCOL) \1 = SQRT(\2)", 2,
    )
    replace(r"^ +IF\(\.NOT\.LCOL\) (H\([259]\) = )", r"      \1", 3)
    replace(
        r"^ +CALL RSP\(4,4,10,H,E,1,U,SCR1,SCR2,IERR\) *$",
        "      IERR = 0\n"
        "      E(1) = lowest_eigenvalue(RESHAPE((/H(1),H(2),H(4),H(7),\n"
        "     1   H(2),H(3),H(5),H(8), H(4),H(5),H(6),H(9),\n"
        "     2   H(7),H(8),H(9),H(10)/),(/4,4/)),\n" + _DISTANCE_SEEDS, 1,
    )
    return text


def _keep_small_attractions(text: str) -> str:
    """Keep the digits of the H-Cl states of ``clh2dima`` at large distances.

    Their coupling is the root of ``(H(1,1)-E1)*(E2-H(1,1))``. Both ``H(1,1)`` and
    ``E1`` are Morse curves, written as ``D*(1-EX)**2-D``. Near 35 bohr the
    result is smaller than the rounding of ``D``, so the root had no digits and its
    slope was far too large. The same formulas without the differences keep them.
    """
    for pattern, replacement in (
        (r"^( +)E1=DX\*OMEX\*OMEX-DX *$", r"\1E1=DX*EX*(EX-TWO)"),
        (r"^( +)H\(1,1\)=D0\*OMEX\*OMEX-D0 *$", r"\1H(1,1)=D0*EX*(EX-TWO)"),
        (
            r"^( +)FAC1=E12\*H\(1,1\)-E1\*E2-H\(1,1\)\*H\(1,1\) *$",
            r"\1FAC1=(H(1,1)-E1)*(E2-H(1,1))",
        ),
    ):
        text, found = re.subn(pattern, replacement, text, flags=re.M)
        if found != 1:
            raise ValueError(f"clh2dima has {found} matches for {pattern!r}")
    return text


def _use_lapack_states(text: str) -> str:
    """Take the lowest state of a six-state ClH2 source from LAPACK.

    Its own ``EIGN`` turns the matrix with angles that come from elements near
    1e-15 when one atom is far away. The derivatives of these angles are large and
    have to cancel, so the slope of the energy lost up to all its digits there.
    ``lowest_eigenvalue`` takes the slopes from the state itself.
    """
    text, found = re.subn(
        r"^ +CALL EIGN\(NDIM,TH,VEC,EN,W,NDIM\) *$",
        "      EN(1) = lowest_eigenvalue(TH,\n" + _DISTANCE_SEEDS,
        text, flags=re.M,
    )
    if found != 1:
        raise ValueError("ClH2 source has another call of EIGN")
    return text


def _transform(plan: SurfacePlan, vendor: Path) -> tuple[str, str]:
    original = _implementation_text(plan.record, vendor)
    if plan.record["id"] in {"brh2dim3c", "brh2dim3c2001", "clh2dim3c"}:
        original = _keep_small_bends(original)
    if plan.record["id"] in {"clh2dima", "clh2dims"}:
        original = _use_lapack_states(original)
    if plan.record["id"] == "clh2dima":
        original = _keep_small_attractions(original)
    if plan.record["id"] in {"ch5j1", "ch5j2"}:
        original = _set_quintic_end(original)
        original = _trade_incoming_hydrogen(original)
        original = _find_tied_hydrogens(original)
    if plan.record["id"] in {"oh2m3a", "oh2m3a2001", "oh2m3n", "oh2m3n2001"}:
        original = _always_interchange_bonds(original)
    if plan.record["id"] in _SPLINE_SLOPES:
        original = _repair_spline_slope(original, plan.record["id"])
    if plan.record["id"] in {"clh2g3", "clh2g3v", "clh2gq", "clh2gqq", "pes-h3cl"}:
        original = _drop_inverse_cosines(original, plan.record["id"])
    if plan.record["id"] == "nich4":
        original = _repair_nickel_methane(original)
    if plan.record["id"].startswith("c2h6"):
        original = _drop_unused_ethane_angles(original)
    original = _mark_bend_kinks(original, plan.record["id"])
    original = _mark_methane_kinks(original, plan.record["id"])
    original = _mark_missing_planes(original, plan.record["id"])
    if plan.record["id"] == "c2h6f-rev2019":
        original = _mark_equally_near_atoms(original)
    original = _mark_line_limits(original, plan.record["id"])
    if plan.strategy == "energy-gradient":
        original = _keep_oxygen_matrix(original, diabatic_states(plan.record))
    # For oh2sl2001 this changes the deposited energies, which are wrong when a
    # distance is longer than 30 bohr. SURFACE_NOTES in surface_inventory.py tells it.
    if plan.record["id"] in {"oh2sl", "oh2sl2001"}:
        original = _keep_distant_energy(original)
    if plan.record["path"] in {
        "src/F2H2/f2h2s2.f",
        "src/F2H2/f2h2sqsbde.f",
        "src/F2H2/f2h2s2-2001.f",
        "src/F2H2/f2h2sqsbde2001.f",
    }:
        original = _smooth_dimer_orientation(original)
    if plan.record["id"] == "soc-fh2o-nn":
        original = _repair_spin_orbit_term(original, plan.source.name)
    if plan.record["id"] == "n4pes-l-imls-g2-v1":
        package_path = plan.source.with_suffix(".tar")
        prepot_member = f"{package_path.stem}/prepot.f"
        with tarfile.open(package_path) as package:
            extracted = package.extractfile(prepot_member)
            if extracted is None:
                raise ValueError(
                    f"{plan.record['id']}: archive has no {prepot_member}"
                )
            prepot = extracted.read().decode("latin-1")
        prepot = re.sub(
            r"(?im)^(\s*subroutine\s+readpes\s*)$",
            r"\1\n      use potlibc_n4_data_state",
            prepot,
        )
        prepot = re.sub(
            r"(?i)(\b(?:file|inquire\s*\(\s*file)\s*=\s*)['\"]pes\.dat['\"]",
            r"\1potlibc_n4_path",
            prepot,
        )
        original = """\
      module potlibc_n4_data_state
      use iso_c_binding, only: c_int
      implicit none
      character(128) :: potlibc_n4_path
      interface
      integer(c_int) function potlibc_n4_data_fd() bind(c)
      import c_int
      end function
      end interface
      contains
      subroutine potlibc_n4_prepare()
      integer(c_int) :: fd
      fd=potlibc_n4_data_fd()
      write(potlibc_n4_path,'("/proc/self/fd/",i0)') fd
      end subroutine
      end module potlibc_n4_data_state
""" + original + "\n" + prepot
    original = re.sub(
        r"(?im)^(\s*read\s*\([^)\n]+\))\s*comlin\s*$",
        r"\1",
        original,
    )
    if plan.record["id"] == "bjkkl":
        original = re.sub(
            r"(?ims)^\s*program\s+dummy\b.*?^\s*end\s*$",
            "",
            original,
            count=1,
        )
        original = re.sub(
            r"(?i)zthreej\(([^)\n]*),\s*0(?:\.0*)?d0\s*\)",
            r"zthreej(\1,dual2(0d0,0d0,0d0,0d0))",
            original,
        )
    if plan.strategy in {"triatomic-function", "distance-function"}:
        original = _standalone_program_module(original, plan.entry_name)
    fixed_unit_init = (
        _active_call_count(original, "potinfo") == 1
        and _active_call_count(original, "ancvrt") == 1
    )
    cbe = plan.record["path"] == "src/CH5/ch52008.f"
    real_source = adapted_source(original, fixed_unit_init, cbe)
    real_source = re.sub(
        r"(?im)^(\s*)real\s+function\b",
        r"\1double precision function",
        real_source,
    )
    real_source = re.sub(r"(?i)\bidnint\b", "nint", real_source)
    # DATAN2D returns degrees.
    real_source = re.sub(
        r"(?i)\bdatan2d\(([^()]*)\)",
        r"(atan2(\1)*57.295779513082321d0)",
        real_source,
    )
    real_source = re.sub(
        r"(?i)\bisnan\s*\(\s*([a-z_][a-z0-9_]*)\s*\)",
        r"(\1.ne.\1)",
        real_source,
    )
    real_source = re.sub(
        r"(?im)^(\s*)deep\s+neural\s+network\s*$",
        r"\1! deep neural network",
        real_source,
    )
    real_source = re.sub(
        r"(?i)maxval\s*\(\s*([^,()]+)\s*,\s*nbonds\s*\)",
        r"maxval(\1)",
        real_source,
    )
    real_source = re.sub(
        r"(?i)minval\s*\(\s*rb\s*(?:\(\s*:\s*\))?\s*\)",
        "min(min(min(rb(1),rb(2)),min(rb(3),rb(4))),min(rb(5),rb(6)))",
        real_source,
    )
    real_source = re.sub(
        r"(?i)sum\s*\(\s*(vec\s*\(\s*:\s*,\s*\d+\s*\)|"
        r"crop[12]\s*\(\s*:\s*\))\s*\*\*\s*2\s*\)",
        lambda match: "+".join(
            f"{match.group(1).replace(':', str(index))}**2"
            for index in range(1, 4)
        ),
        real_source,
    )
    for include in re.findall(r"(?im)^\s*include\s*['\"]([^'\"]+)['\"]", real_source):
        candidates = sorted(plan.source.parent.rglob(Path(include).name))
        if not candidates:
            contents = ""
            for archive in sorted(plan.source.parent.glob("*.tar")):
                with tarfile.open(archive) as package:
                    member = next(
                        (
                            item for item in package.getmembers()
                            if Path(item.name).name == Path(include).name
                        ),
                        None,
                    )
                    extracted = package.extractfile(member) if member else None
                    if extracted is not None:
                        contents = extracted.read().decode("latin-1")
                        break
            if not contents:
                first_common = re.search(r"(?im)^\s*common\s*/", real_source)
                first_executable = (
                    re.search(
                        r"(?im)^\s*(?:do|if|call|open|read|[a-z]\w*\s*=)\b",
                        real_source[first_common.start():],
                    )
                    if first_common
                    else None
                )
                if first_common and first_executable:
                    declaration_end = first_common.start() + first_executable.start()
                    contents = real_source[first_common.start():declaration_end]
                else:
                    raise ValueError(
                        f"{plan.record['id']}: include {include!r} is absent and "
                        "no declaration preamble can replace it"
                    )
        elif len(candidates) == 1:
            contents = _source_text(candidates[0])
        else:
            raise ValueError(
                f"{plan.record['id']}: include {include!r} resolves to "
                f"{len(candidates)} files"
            )
        real_source = re.sub(
            rf"(?im)^\s*include\s*['\"]{re.escape(include)}['\"]\s*$",
            contents,
            real_source,
        )
    dependencies: list[str] = []
    if plan.record["id"] in {"pes-shell", "soc-fh2o-nn"}:
        for dependency in plan.record["source_dependencies"]:
            dependency_path = vendor / dependency["path"]
            dependency_text = _source_text(dependency_path)
            if plan.record["id"] == "soc-fh2o-nn":
                dependency_text = _repair_spin_orbit_term(
                    dependency_text, dependency_path.name
                )
            dependencies.append(
                _free_source(dependency_text, dependency_path.suffix)
            )
    real_source = "\n".join(dependencies) + _free_source(
        real_source, plan.source.suffix, normalize_source=False
    )
    real_source = _suppress_formatted_output(real_source)
    real_source = re.sub(
        r"(?i)minval\s*\(\s*rb\s*(?:\(\s*:\s*\))?\s*\)",
        "min(min(min(rb(1),rb(2)),min(rb(3),rb(4))),min(rb(5),rb(6)))",
        real_source,
    )
    real_source = re.sub(
        r"(?i)sum\s*\(\s*(vec\s*\(\s*:\s*,\s*\d+\s*\)|"
        r"crop[12]\s*\(\s*:\s*\))\s*\*\*\s*2\s*\)",
        lambda match: "+".join(
            f"{match.group(1).replace(':', str(index))}**2"
            for index in range(1, 4)
        ),
        real_source,
    )
    if plan.strategy in {
        "flat-cartesian", "matrix-cartesian", "fh2o-nn", "fh2o-soc"
    }:
        real_source = re.sub(
            r"(?im)^(\s*)real(?=\s*(?:::|,))", r"\1REAL*8", real_source
        )
    real_source = re.sub(r"(?i)\breal\*8\s*::", "REAL*8 ", real_source)
    real_source = re.sub(
        r"(?i)min\s*\(([^,()\n]+),([^,()\n]+),([^,()\n]+)\)",
        r"min(min(\1,\2),\3)",
        real_source,
    )
    real_source = re.sub(
        r"(?im)^(\s*data\s+tiny\s*/\s*)([-+]?(?:\d+\.\d*|\.\d+)"
        r"(?:[dD][+-]?\d+)?)(\s*/)",
        r"\1dual2(\2,0d0,0d0,0d0)\3",
        real_source,
    )
    if plan.record["id"] == "clh2g1":
        # The deposit fills PT2CM as (NDER, flags), but POT reads it as
        # (NSURF, NDER, flags), so NDER=1 arrives as an excited state.
        real_source, count = re.subn(
            r"(?i)(/pt2cm/\s*)nder,\s*(nflag|ndum)\(21\)",
            r"\1nsurf, nder, \2(20)",
            real_source,
        )
        real_source, data_count = re.subn(
            r"(?i)data nder /1/\s+data ndum /21\*0/",
            "data nsurf /0/\ndata nder /1/\ndata ndum /20*0/",
            real_source,
        )
        if (count, data_count) != (2, 1):
            raise ValueError("clh2g1: PT2CM declarations changed")
    if plan.record["id"] in {"nich4", "niheam5", "niheam6", "niheam7"}:
        archive = plan.record["archive_source"]
        package_path = vendor / archive["path"]
        with tarfile.open(package_path) as package:
            archive_directory = Path(archive["member"]).parent
            parameter_members = sorted(
                [
                member
                for member in package.getmembers()
                if Path(member.name).parent == archive_directory
                and re.fullmatch(r"fort\.(4|7|9[3-6])", Path(member.name).name)
                ],
                key=lambda member: member.name,
            )
            helpers: list[str] = []
            for member in parameter_members:
                extracted = package.extractfile(member)
                if extracted is None:
                    raise ValueError(
                        f"{plan.record['id']}: cannot extract {member.name}"
                    )
                parameter_lines = (
                    extracted.read().decode("latin-1").splitlines()
                )
                writes = "\n".join(
                    f"  write(unit,'(a)') "
                    f"'{line.replace(chr(39), chr(39) * 2)}'"
                    for line in parameter_lines
                )
                unit_number = Path(member.name).suffix[1:]
                if unit_number == "4":
                    real_source = _nickel_source(
                        real_source, plan.record["id"], parameter_lines
                    )
                if int(unit_number) >= 93:
                    # nich4 reads and closes these on every evaluation, which
                    # the state snapshot cannot repeat: units are process-wide.
                    real_source = _inline_unit(
                        real_source, unit_number, parameter_lines
                    )
                    continue
                helpers.append(
                    f"\nsubroutine potlibc_archived_unit{unit_number}(unit)\n"
                    "  implicit none\n"
                    "  integer, intent(in) :: unit\n"
                    f"{writes}\n"
                    f"end subroutine potlibc_archived_unit{unit_number}\n"
                )
        real_source = re.sub(
            r"(?im)^(\s*)read\s*\(\s*4\s*,",
            r"\1rewind(4)\n\1read(4,",
            real_source,
            count=1,
        )
        real_source += "".join(helpers)
    real_source = _embed_parameter_files(real_source, plan.record, vendor)
    if plan.record["id"] in {"ch4br", "ch4f-noso", "ch4f-so"}:
        real_source = _read_constants_once(real_source, plan.record["id"])
    if plan.record["id"] in {"nafh2d", "nafh2v"}:
        # The cosine of coincident atoms is NaN and indexes a table of angles.
        real_source, count = re.subn(
            r"(?i)l1\s*=\s*idint\(csb\)\s*\+\s*1",
            "l1 = max(1,min(4,idint(csb)+1))",
            real_source,
        )
        if count == 0:
            raise ValueError(f"{plan.record['id']}: the angle index changed")
    real_source = _edit_angles(real_source, plan.record["id"])
    if plan.record["id"] in {"niheam6", "niheam7"}:
        # SUREAM leaves these at the previous contents of the memory where the
        # electron density is low. The deposit's own output has them at zero.
        real_source, count = re.subn(
            r"(?im)^([ \t]*)hrhod\(j\) = 0\.0[ \t]*$",
            r"\g<0>\n\1f2(j) = 0.0\n\1f2p(j) = 0.0"
            r"\n\1f3(j) = 0.0\n\1f3p(j) = 0.0",
            real_source,
        )
        if count != 1:
            raise ValueError(f"{plan.record['id']}: SUREAM changed")
    if plan.record["id"] == "nah2-7l2001":
        # POT11 subtracts S2A, which it never sets. The other editions of this
        # surface keep it in static memory, where it is zero.
        real_source, count = re.subn(
            r"(?im)^([ \t]*)h2ie=", r"\1s2a=0.0d0\n\g<0>", real_source, count=1
        )
        if count != 1:
            raise ValueError("nah2-7l2001: POT11 changed")
    real_source = _keep_curvature_of_squares(real_source, plan.record["id"])
    if plan.record["id"] == "nah26-der":
        # U22 of the deposit has these constants in single precision. That
        # shifts it by up to 4e-9 hartree.
        for name, value in (("una2p", "2.1037"), ("t20c6", "2.032")):
            single = struct.unpack("f", struct.pack("f", float(value)))[0]
            real_source, count = re.subn(
                rf"(?i)\b{name}\s*/{re.escape(value)}/",
                f"{name} /{single!r}d0/",
                real_source,
            )
            if count != 1:
                raise ValueError(f"nah26-der: the constant {name} changed")
    # The linear combinations of these surfaces read all entries of tables that
    # are set only in part, so the unset indexes point outside the array.
    real_source = re.sub(
        r"(?im)^([ \t]*)nqnr[ \t]*=[ \t]*\d+[ \t]*$",
        r"\g<0>\n\1lcindex = 1\n\1lccoef = 0d0",
        real_source,
    )
    if plan.record["id"] == "soc-fh2o-nn":
        dependency_directory = vendor / "src/done/FH2O"
        dependency_record = {
            "id": plan.record["id"],
            "path": "src/done/FH2O/fh2o-pipnn.f",
            "external_data_files": [
                {
                    "name": name,
                    "literal": True,
                    "resolved_paths": [
                        (dependency_directory / name).relative_to(vendor).as_posix()
                    ],
                }
                for name in ("biases.txt", "weights.txt")
            ],
        }
        real_source = _embed_parameter_files(
            real_source, dependency_record, vendor
        )

    if plan.strategy in {"potlib-common", "pair-common"}:
        utility_path = vendor / "utilities" / "utility.f"
        real_utility = _free_source(_source_text(utility_path), utility_path.suffix)
    else:
        real_utility = (
            "subroutine potlibc_generated_empty_utility()\n"
            "  implicit none\n"
            "end subroutine potlibc_generated_empty_utility\n"
        )

    source_ids, source_commons = harvest(real_source)
    utility_ids, utility_commons = harvest(real_utility)
    source_ids |= set(
        re.findall(
            r"(?im)^\s*entry\s+([a-z_][a-z0-9_]*)", real_source
        )
    )
    identifiers = source_ids | utility_ids
    external_names = {
        "to", "dsyev", "dgemm", "dgemv", "dgesv", "dgetrf", "dgetri",
        "exit", "stop", "potlibc_discontinuous", "plane_at_line",
    }
    identifiers = {
        identifier for identifier in identifiers
        if identifier.lower() not in external_names
    }
    commons = source_commons | utility_commons
    transformed_source = to_dual2(real_source, identifiers, commons)
    transformed_source = re.sub(
        r"(?i)\bdsyev\b", "potlibc_dsyev", transformed_source
    )
    transformed_source = _read_real_components(transformed_source)
    transformed_source = _save_entry_locals(transformed_source)
    if plan.record["id"] == "bjkkl":
        transformed_source = re.sub(
            r"(?i)zthreej\(([^)\n]*),\s*0(?:\.0*)?d0\s*\)",
            r"zthreej(\1,dual2(0d0,0d0,0d0,0d0))",
            transformed_source,
        )
    if plan.record["id"] == "h3-bh":
        transformed_source = re.sub(
            r"(?i)call\s+zgolden\s*\(\s*1\.3d0\s*,\s*1\.4d0\s*,"
            r"\s*1\.5d0\s*,\s*1\.d-14\s*,",
            "call zgolden(dual2(1.3d0,0d0,0d0,0d0),"
            "dual2(1.4d0,0d0,0d0,0d0),"
            "dual2(1.5d0,0d0,0d0,0d0),"
            "dual2(1.d-14,0d0,0d0,0d0),",
            transformed_source,
        )
    transformed_source = re.sub(
        r"dual2\(dual2\(([^,()\n]+),0d0,0d0,0d0\),0d0,0d0,0d0\)",
        r"dual2(\1,0d0,0d0,0d0)",
        transformed_source,
        flags=re.I,
    )
    if (
        plan.module_name
        and re.search(
        r"(?im)^\s*subroutine\s+zprepot\b", transformed_source
        )
        and not re.search(
            r"(?im)^\s*public\s*::[^\n]*\bzprepot\b", transformed_source
        )
    ):
        transformed_source, count = re.subn(
            r"(?im)^(\s*public\s*::[^\n]*\bzpot\b[^\n]*)$",
            r"\1, zprepot",
            transformed_source,
            count=1,
        )
        if count != 1:
            raise ValueError(
                f"{plan.record['id']}: module PREPOT cannot be made public"
            )
    transformed_source = re.sub(
        r"(,\s*zprepot)(?:,\s*zprepot)+",
        r"\1",
        transformed_source,
        flags=re.I,
    )
    transformed_utility = to_dual2(real_utility, identifiers, commons)
    transformed_utility = re.sub(
        r"(?i)\bdsyev\b", "potlibc_dsyev", transformed_utility
    )
    transformed_utility = _read_real_components(transformed_utility)
    if cbe:
        jet_source = to_jet3(transformed_source, identifiers, commons)
        jet_utility = to_jet3(transformed_utility, identifiers, commons)
        transformed_source = "\n".join(
            (real_source, _CBE_KINKS, transformed_source, jet_source)
        )
        transformed_utility = (
            real_utility + "\n" + transformed_utility + "\n" + jet_utility
        )
    return transformed_source, transformed_utility


def _distance_call(plan: SurfacePlan, nsurf: str = "1") -> str:
    arguments = plan.entry_arguments
    triatomic_order = _internal_distance_order(plan)
    if triatomic_order is None:
        raise ValueError(
            f"{plan.record['id']}: cannot derive triatomic coordinate order"
        )
    pair_value = {
        (1, 2): "distance3(coords(1,:),coords(2,:))",
        (2, 3): "distance3(coords(2,:),coords(3,:))",
        (1, 3): "distance3(coords(1,:),coords(3,:))",
    }
    declarations = [
        "  type(dual2) :: r(1,3), energies(1), derivatives(3,1)",
        *(
            f"  r(1,{index})={pair_value[pair]}"
            for index, pair in enumerate(triatomic_order, 1)
        ),
    ]
    actual: list[str] = []
    for index, argument in enumerate(arguments):
        if index == 0:
            actual.append("r")
        elif index == 1:
            actual.append("energies")
        elif argument in {"de", "der", "dedr", "derivatives"}:
            actual.append("derivatives")
        elif argument in {"nt", "n", "ni", "nvals"}:
            actual.append("1")
        elif argument in {"nsurf", "ndum"}:
            actual.append(nsurf)
        else:
            raise ValueError(
                f"{plan.record['id']}: unresolved distance argument {argument!r}"
            )
    declarations += [f"  call zpot({','.join(actual)})", "  value=energies(1)"]
    return "\n".join(declarations)


def _keep_oxygen_matrix(text: str, states: int) -> str:
    """Let the plugin read the diabatic matrix that an O3 source diagonalizes."""
    for pattern, replacement in (
        (
            r"^( +)real\*8 :: dpem\(ns,ns\), dvdu\(ns,\d+\) *$",
            rf"\g<0>\n\1real*8 :: matrix({states},{states})\n"
            r"\1common /dpemcm/ matrix",
        ),
        (r"^( +)! diagonalize dpem *$", r"\1matrix = dpem"),
    ):
        text, found = re.subn(pattern, replacement, text, flags=re.M)
        if found != 1:
            raise ValueError(f"O3 source has {found} matches for {pattern!r}")
    return text


# The matrix of a source that also diagonalizes it, by the interface of the source.
# An O3 source has its matrix in eV. The factor is its own for the energies.
_MATRIX_OF_SOURCE = {
    "multistate-cartesian": """\
  type(dual2) :: xx(3,natoms),guu(3,natoms,{states},{states}),vv({states})
  type(dual2) :: gvv(3,natoms,{states}),dvec(3,natoms,{states},{states})
  type(dual2) :: cc({states},{states})
  xx={xx}
  call zpot(0,xx,matrix,guu,vv,gvv,dvec,cc,0)
""",
    "nh3-cartesian": """\
  type(dual2) :: flat(3*natoms),v1,v2,gu11(3*natoms),gu22(3*natoms)
  type(dual2) :: gu12(3*natoms),gv1(3*natoms),gv2(3*natoms)
  flat=reshape(transpose(coords),[3*natoms])
  call zpot(flat,matrix(1,1),matrix(2,2),matrix(1,2),v1,v2, &
    gu11,gu22,gu12,gv1,gv2)
  matrix(2,1)=matrix(1,2)
""",
    "energy-gradient": """\
  type(dual2) :: energies({states}),gradient(3,natoms,{states})
  type(dual2) :: coupling({states},{states},natoms,3)
  type(dual2) :: transform({states},{states}),kept({states},{states})
  common /zdpemcm/ kept
  call zenergy_gradient(coords,energies,gradient,coupling,transform,natoms,{states})
  matrix=kept*0.0367502d0
""",
}


def _diabats_at_line(plan: SurfacePlan, states: int) -> str:
    """Compare the limits of each element where atoms in line lack a plane.

    The elements need the same shapes as the energy, so this is the routine of
    ``_line_limit_bridge`` for a matrix.
    """
    bridge = _line_limit_bridge(plan)
    text = bridge[bridge.index("\nsubroutine potlibc_generated_energy(") :]
    size = f"({states},{states})"
    for old, new in (
        ("potlibc_generated_energy", "potlibc_generated_diabats"),
        ("potlibc_source_energy", "potlibc_source_diabats"),
        (" :: value\n", f" :: matrix{size}\n"),
        (" :: other\n", f" :: other{size}\n  integer :: row,column\n"),
        ("(coords,value,natoms)", "(coords,matrix,natoms)"),
        (
            "    call same_limit(value,other)\n",
            f"""\
    do column=1,{states}
      do row=1,{states}
        call same_limit(matrix(row,column),other(row,column))
      end do
    end do
""",
        ),
    ):
        if old not in text:
            raise ValueError(f"the routine for atoms in line lacks {old!r}")
        text = text.replace(old, new)
    return text


def _state_coordinates(plan: SurfacePlan) -> str:
    """Give the coordinates of an APRP source in its own unit."""
    if plan.record["id"] == "ch3nh2":
        return f"transpose(coords)*{BOHR_TO_ANGSTROM}"
    return "transpose(coords)"


def _diabatic_matrix(plan: SurfacePlan) -> str:
    """Give the subroutine that fills the diabatic matrix of the source."""
    states = diabatic_states(plan.record)
    if not states:
        return ""
    checked = plan.record["id"] in _LINE_LIMITS
    name = "potlibc_source_diabats" if checked else "potlibc_generated_diabats"
    heading = f"""\

subroutine {name}(coords,matrix,natoms)
  use dual2_mod
  implicit none
  integer, intent(in) :: natoms
  type(dual2), intent(in) :: coords(natoms,3)
  type(dual2), intent(out) :: matrix({states},{states})
"""
    if plan.strategy == "potlib-common":
        return f"""\
{heading}{COMMON_BLOCK_MATRIX}end subroutine {name}
"""
    if plan.record["id"] not in DIABATIC_STATES:
        body = _MATRIX_OF_SOURCE[plan.strategy].format(
            states=states, xx=_state_coordinates(plan)
        )
        return f"""\
{heading}{body}end subroutine {name}
""" + (_diabats_at_line(plan, states) if checked else "")
    return f"""\
{heading}  integer :: row,column,nsurf
  interface
    function distance3(left,right) result(distance)
      use dual2_mod
      type(dual2), intent(in) :: left(3),right(3)
      type(dual2) :: distance
    end function distance3
  end interface
  nsurf=0
  do column=1,{states}
    do row=1,column
      nsurf=nsurf+1
      call element(matrix(row,column))
      matrix(column,row)=matrix(row,column)
    end do
  end do
contains
  subroutine element(value)
    type(dual2), intent(out) :: value
{textwrap.indent(_distance_call(plan, "nsurf"), "  ")}
  end subroutine element
end subroutine potlibc_generated_diabats
"""


def _initialization_name(plan: SurfacePlan) -> str | None:
    if plan.record["id"] in {"n4pes-l-imls-g2-v1", "brh2so"}:
        return "prepot"
    if plan.record["id"] in {"h3pluskbnnd", "h3plusunod"}:
        return None
    if plan.record["id"] == "soc-fh2o-nn":
        # The network that this surface calls comes from a second source file.
        return "pes_init"
    declarations = {
        item["name"].lower()
        for item in plan.record["declarations"]
        if item["kind"] in {"subroutine", "entry"}
    }
    if plan.strategy in {"triatomic-function", "distance-function"}:
        return "potlibc_standalone_init"
    name = next(
        (
            name
            for name in ("prepot", "pes_init", "bjinit")
            if name in declarations
        ),
        None,
    )
    if name == "prepot":
        source = _source_text(plan.source)
        entry = re.search(r"(?im)^[ \t]*entry\b", source)
        if entry is not None and not re.search(
            r"(?im)^[ \t]*(?:\d+[ \t]+)?return\b", source[: entry.start()]
        ):
            return None
        # PREPOT converts its constants in place, so a second call would
        # convert them twice.
        if re.search(r"(?im)^[ \t]+call[ \t]+prepot\b", source):
            return None
    return name


def _normalize_label(raw: str) -> str:
    label = raw.strip().lower()
    label = label.replace("first", "1").replace("second", "2").replace(
        "third", "3"
    )
    label = label.replace("'", "p")
    label = re.sub(r"[^a-z0-9]+", "", label)
    return label


def _metadata_symbols(plan: SurfacePlan) -> list[str] | None:
    metadata = plan.record.get("atomic_metadata", {})
    if metadata.get("kind") != "fixed":
        return None
    symbols = metadata.get("symbols")
    if isinstance(symbols, list) and len(symbols) == 3:
        return [str(symbol).lower() for symbol in symbols]
    numbers = metadata.get("numbers")
    if isinstance(numbers, list) and len(numbers) == 3:
        return [f"z{int(number)}" for number in numbers]
    return None


def _label_symbol(label: str, symbols: list[str]) -> str | None:
    unqualified = re.sub(r"^[123]", "", label)
    unqualified = re.sub(r"p$", "", unqualified)
    matches = [
        symbol for symbol in set(symbols)
        if unqualified == symbol
    ]
    return matches[0] if len(matches) == 1 else None


def _label_rank(label: str) -> tuple[int, str]:
    if label.startswith(("1",)):
        return (0, label)
    if label.startswith(("2",)) or label.endswith("p"):
        return (1, label)
    if label.startswith(("3",)):
        return (2, label)
    return (0, label)


def _internal_distance_order(plan: SurfacePlan) -> tuple[tuple[int, int], ...] | None:
    """Parse header R(1..3) definitions for triatomic internal coordinates."""
    atom_count = plan.record.get("atom_count", {})
    if atom_count.get("kind") != "fixed" or int(atom_count.get("value", 0)) != 3:
        return None
    symbols = _metadata_symbols(plan)
    source = _source_text(plan.source)
    coordinates = str(plan.record.get("documentation", {}).get("coordinates", ""))
    text = source[:14000] + "\n" + coordinates
    definitions: dict[int, tuple[str, str]] = {}
    for match in re.finditer(
        r"(?i)\br\s*\(\s*([123])\s*\)\s*=\s*r\s*\(\s*([^)]+)\s*\)",
        text,
    ):
        index = int(match.group(1))
        if index in definitions:
            continue
        descriptor = match.group(2)
        if "-" not in descriptor:
            continue
        left, right = (part.strip() for part in descriptor.split("-", 1))
        definitions[index] = (_normalize_label(left), _normalize_label(right))
    if len(definitions) != 3:
        if symbols is not None:
            raise ValueError(
                f"{plan.record['id']}: fixed triatomic metadata requires "
                "three internal-coordinate bond definitions"
            )
        if plan.strategy in {
            "pair-common",
            "distance-batch",
        }:
            return ((1, 2), (2, 3), (1, 3))
        return None

    by_index = [definitions[1], definitions[2], definitions[3]]
    if symbols is not None:
        labels = {label for pair in by_index for label in pair if label}
        positions: dict[str, list[int]] = {}
        for index, symbol in enumerate(symbols, 1):
            positions.setdefault(symbol, []).append(index)
        label_groups: dict[str, list[str]] = {}
        for label in labels:
            symbol = _label_symbol(label, symbols)
            if symbol is None:
                break
            label_groups.setdefault(symbol, []).append(label)
        else:
            if all(
                len(label_groups.get(symbol, [])) == len(indexes)
                for symbol, indexes in positions.items()
            ):
                order: dict[str, int] = {}
                for symbol, indexes in positions.items():
                    ordered_labels = sorted(label_groups[symbol], key=_label_rank)
                    order.update(zip(ordered_labels, indexes))
                return tuple(
                    tuple(sorted((order[left], order[right])))
                    for left, right in by_index
                )

    sets = [set(pair) for pair in by_index]
    tokens = sorted({label for pair in by_index for label in pair if label})
    if len(tokens) == 3 and all(len(item) == 2 for item in sets):
        first_atom = sets[0] & sets[2]
        second_atom = sets[0] & sets[1]
        third_atom = sets[1] & sets[2]
        if (
            len(first_atom) == 1
            and len(second_atom) == 1
            and len(third_atom) == 1
        ):
            order = {
                next(iter(first_atom)): 1,
                next(iter(second_atom)): 2,
                next(iter(third_atom)): 3,
            }
            return tuple(
                tuple(sorted((order[left], order[right])))
                for left, right in by_index
            )
    if len(tokens) >= 3:
        order = {token: index + 1 for index, token in enumerate(tokens[:3])}
        pairs: list[tuple[int, int]] = []
        for left, right in by_index:
            if left not in order or right not in order or left == right:
                return None
            pair = tuple(sorted((order[left], order[right])))
            if pair not in {(1, 2), (2, 3), (1, 3)}:
                return None
            pairs.append(pair)
        if len(set(pairs)) == 3:
            return tuple(pairs)
        return None

    if len(tokens) == 2:
        repeated = next((pair for pair in by_index if pair[0] == pair[1]), None)
        if repeated is None:
            return None
        mixed_indexes = [index for index, pair in enumerate(by_index) if pair[0] != pair[1]]
        if len(mixed_indexes) != 2:
            return None
        if symbols is not None and symbols[0] == symbols[2]:
            repeated_pair = (1, 3)
            mapping_by_position = {
                mixed_indexes[0]: (1, 2),
                mixed_indexes[1]: (2, 3),
            }
        else:
            repeated_pair = (2, 3)
            mapping_by_position = {
                mixed_indexes[0]: (1, 2),
                mixed_indexes[1]: (1, 3),
            }
        pairs: list[tuple[int, int]] = []
        for index, pair in enumerate(by_index):
            if pair[0] == pair[1]:
                pairs.append(repeated_pair)
            else:
                pairs.append(mapping_by_position[index])
        return tuple(pairs)
    return None


# The atoms are F H F H. The angles are between the F-H vectors and the line that
# joins the two centers of mass. The masses are those in f2h2s2.f, which
# rebuilds the atom positions from the internal coordinates.
HF_DIMER_COORDINATES = """\
  type(dual2) :: r1,r2,separation,cos1,cos2,align
  type(dual2) :: a(3),b(3),c(3)
  real(kind(1.0d0)), parameter :: hydrogen=1837.152756d0
  real(kind(1.0d0)), parameter :: fluorine=34631.9678d0
  real(kind(1.0d0)), parameter :: share=hydrogen/(hydrogen+fluorine)
"""
HF_DIMER_VECTORS = """\
  a=coords(2,:)-coords(1,:)
  b=coords(4,:)-coords(3,:)
  c=coords(3,:)+share*b-coords(1,:)-share*a
  r1=norm3(a)
  r2=norm3(b)
  separation=norm3(c)
  cos1=dot_product(a,c)/(r1*separation)
  cos2=dot_product(b,c)/(r2*separation)
  align=dot_product(a,b)/(r1*r2)
"""
# CODATA 2018. The c2h6 adapters already use the Bohr factor below.
BOHR_TO_ANGSTROM = "0.529177210903d0"
KCAL_PER_HARTREE = "627.5094740631d0"
EV_PER_HARTREE = "27.211386245988d0"


_POTLIB_COMMONS = """\
  integer, parameter :: maxatom=25,isurf=5,jsurf=15
  type(dual2) :: pengygs,pengyes(isurf),pengyij(jsurf)
  type(dual2) :: dgscart(maxatom,3),descart(maxatom,3,isurf)
  type(dual2) :: dijcart(maxatom,3,jsurf),cart(maxatom,3),anuzero
  integer :: nullbl(maxatom),nflag(20),nasurf(isurf+1,isurf+1),nder
  common /zusrocm/ pengygs,pengyes,pengyij,dgscart,descart,dijcart
  common /zusricm/ cart,anuzero,nullbl,nflag,nasurf,nder
"""


def _energy_bridge(plan: SurfacePlan) -> str:
    entry = "z" + plan.entry_name
    if plan.strategy in {"triatomic-function", "distance-function"}:
        module_use = f"  use potlibc_standalone_pes, only: {entry}\n"
    else:
        module_use = (
            f"  use {plan.module_name}, only: {entry}\n"
            if plan.module_name
            else ""
        )
    common = plan.common_name or "pt1cm"
    if plan.record["id"].startswith("c2h6"):
        common_coordinates = 3 * int(plan.atoms)
        body = f"""\
  integer, parameter :: maxatom=25,isurf=5,jsurf=15
  type(dual2) :: pengygs,pengyes(isurf),pengyij(jsurf)
  type(dual2) :: dgscart(maxatom,3),descart(maxatom,3,isurf)
  type(dual2) :: dijcart(maxatom,3,jsurf),cart(maxatom,3),anuzero
  type(dual2) :: q({common_coordinates}),pdot({common_coordinates})
  integer :: nullbl(maxatom),nflag(20),nasurf(isurf+1,isurf+1),nder
  integer :: atom,axis,k
  common /zusrocm/ pengygs,pengyes,pengyij,dgscart,descart,dijcart
  common /zusricm/ cart,anuzero,nullbl,nflag,nasurf,nder
  common /zqpdot/ q,pdot
  do atom=1,natoms
    do axis=1,3
      k=3*(atom-1)+axis
      q(k)=coords(atom,axis)*{BOHR_TO_ANGSTROM}
    end do
  end do
  nder=0
  call zpot()
  value=pengygs"""
    elif plan.record["id"] in {"ch5j1", "ch5j2"}:
        # An energy for each choice of the incoming hydrogen. See
        # _find_tied_hydrogens.
        module_use = (
            "  use iso_c_binding, only: c_int\n"
            "  use ieee_arithmetic, only: ieee_quiet_nan,ieee_value\n"
        )
        body = _POTLIB_COMMONS + """\
  integer :: ktake,ltied(5),hydrogen
  common /ztiedcm/ ktake,ltied
  interface
    pure integer(c_int) function potlibc_meeting_kind(step,turn_a,turn_b) &
      bind(c)
      use iso_c_binding, only: c_double,c_int
      real(c_double), value :: step,turn_a,turn_b
    end function
  end interface
  ktake=0
  cart(1:natoms,:)=coords
  call zpot()
  value=pengygs
  do hydrogen=1,5
    if (ltied(hydrogen)==0) cycle
    ktake=hydrogen
    cart(1:natoms,:)=coords
    call zpot()
    select case (potlibc_meeting_kind(value%re-pengygs%re, &
      value%a-pengygs%a,value%b-pengygs%b))
    case (2)
      value%a=ieee_value(0d0,ieee_quiet_nan)
      value%b=value%a
      value%ab=value%a
    case (3)
      call potlibc_discontinuous()
    end select
  end do
  ktake=0"""
    elif plan.record["id"] in DIABATIC_STATES:
        states = DIABATIC_STATES[plan.record["id"]]
        body = f"""\
  type(dual2) :: matrix({states},{states})
  call potlibc_generated_diabats(coords,matrix,natoms)
  value=lowest_eigenvalue(matrix,maxval(abs(coords%a)),maxval(abs(coords%b)))"""
    elif plan.strategy == "potlib-common":
        body = _POTLIB_COMMONS + """\
  integer :: atom,axis
  do atom=1,natoms
    do axis=1,3
      cart(atom,axis)=coords(atom,axis)
    end do
  end do
  call zpot()
  value=pengygs"""
    elif plan.strategy == "pair-common":
        pair_count = int(plan.atoms) * (int(plan.atoms) - 1) // 2
        triatomic_order = _internal_distance_order(plan)
        if pair_count == 3 and triatomic_order is not None:
            pair_value = {
                (1, 2): "distance3(coords(1,:),coords(2,:))",
                (2, 3): "distance3(coords(2,:),coords(3,:))",
                (1, 3): "distance3(coords(1,:),coords(3,:))",
            }
            assignments = "\n".join(
                f"  r({index})={pair_value[pair]}"
                for index, pair in enumerate(triatomic_order, 1)
            )
            body = f"""\
  type(dual2) :: r({pair_count}),energy
  type(dual2) :: dedr({pair_count})
  common /z{common}/ r,energy,dedr
{assignments}
  call {entry}()
  value=energy"""
        else:
            body = f"""\
  type(dual2) :: r({pair_count}),energy
  type(dual2) :: dedr({pair_count})
  integer :: left,right,k
  common /z{common}/ r,energy,dedr
  k=0
  do left=1,natoms-1
    do right=left+1,natoms
      k=k+1
      r(k)=distance3(coords(left,:),coords(right,:))
    end do
  end do
  call {entry}()
  value=energy"""
    elif plan.strategy == "distance-batch":
        body = _distance_call(plan)
    elif plan.strategy == "section2-surf":
        body = f"""\
  type(dual2) :: flat(3*natoms),gradient(3*natoms)
  integer :: atom,axis,k
  do atom=1,natoms
    do axis=1,3
      k=3*(atom-1)+axis
      flat(k)=coords(atom,axis)
    end do
  end do
  call {entry}(value,flat,gradient,3*natoms)"""
    elif plan.strategy == "cartesian-pot":
        body = """\
  type(dual2) :: x(natoms),y(natoms),z(natoms)
  type(dual2) :: dx(natoms),dy(natoms),dz(natoms)
  x=coords(:,1); y=coords(:,2); z=coords(:,3)
  call zpot(x,y,z,value,dx,dy,dz)"""
    elif plan.strategy == "ho-mm":
        if plan.entry_name == "siohpot":
            body = """\
  type(dual2) :: x(natoms),y(natoms),z(natoms),q(natoms),v
  type(dual2) :: dx(natoms),dy(natoms),dz(natoms)
  integer :: indmm(natoms),atom
  x=coords(:,1); y=coords(:,2); z=coords(:,3)
  do atom=1,natoms
    select case (mod(atom-1,3))
    case (0)
      indmm(atom)=14; q(atom)=4
    case (1)
      indmm(atom)=8; q(atom)=-2
    case (2)
      indmm(atom)=1; q(atom)=1
    end select
  end do
  call zsiohpot(x,y,z,q,indmm,v,dx,dy,dz,natoms,natoms,0)
  value=v"""
        elif len(plan.entry_arguments) == 7:
            body = f"""\
  type(dual2) :: x(natoms),y(natoms),z(natoms)
  character(2) :: symbol(natoms)
  x=coords(:,1); y=coords(:,2); z=coords(:,3)
  symbol='AL'
  call {entry}(x,y,z,value,natoms,natoms,symbol)"""
        elif len(plan.entry_arguments) == 9:
            body = f"""\
  type(dual2) :: x(natoms),y(natoms),z(natoms)
  type(dual2) :: dx(natoms),dy(natoms),dz(natoms)
  x=coords(:,1); y=coords(:,2); z=coords(:,3)
  call {entry}(x,y,z,value,dx,dy,dz,natoms,natoms)"""
        else:
            body = f"""\
  type(dual2) :: x(natoms),y(natoms),z(natoms)
  x=coords(:,1); y=coords(:,2); z=coords(:,3)
  call {entry}(x,y,z,value,natoms,natoms)"""
    elif plan.strategy == "flat-cartesian":
        if plan.entry_name == "f":
            body = """\
  type(dual2) :: matrix(3,natoms)
  matrix=transpose(coords)
  value=zf(matrix)"""
        elif plan.entry_name == "c2h7pot":
            body = f"""\
  type(dual2) :: xyz(natoms,3)
  xyz=coords*{BOHR_TO_ANGSTROM}
  call {entry}(xyz,value)
  value=value/{KCAL_PER_HARTREE}"""
        else:
            raise AssertionError(plan.entry_name)
    elif plan.strategy == "matrix-cartesian":
        body = f"""\
  type(dual2) :: matrix(3,natoms)
  matrix=transpose(coords)*{BOHR_TO_ANGSTROM}
  call {entry}(matrix,value)
  value=value/{EV_PER_HARTREE}"""
    elif plan.strategy == "fh2o-nn":
        body = f"""\
  type(dual2) :: matrix(3,natoms),states(3)
  matrix=transpose(coords)*{BOHR_TO_ANGSTROM}
  call zfh2onn(matrix,value,states(1),states(2),states(3))
  value=value/{EV_PER_HARTREE}"""
    elif plan.strategy == "fh2o-soc":
        body = f"""\
  type(dual2) :: matrix(3,natoms),vg,socg,vgsoc
  matrix=transpose(coords)*{BOHR_TO_ANGSTROM}
  call zfh2o_soc_nn(matrix,vg,socg,vgsoc)
  value=vgsoc/{KCAL_PER_HARTREE}"""
    elif plan.strategy == "triatomic-function":
        body = f"""\
  type(dual2) :: r12,r13,r23
  r12=distance3(coords(1,:),coords(2,:))*{BOHR_TO_ANGSTROM}
  r13=distance3(coords(1,:),coords(3,:))*{BOHR_TO_ANGSTROM}
  r23=distance3(coords(2,:),coords(3,:))*{BOHR_TO_ANGSTROM}
  value={entry}(r12,r13,r23)/{KCAL_PER_HARTREE}"""
    elif plan.strategy == "distance-function":
        body = f"""\
  type(dual2) :: r(6)
  call pair_distances(coords,natoms,r)
  r=r*{BOHR_TO_ANGSTROM}
  value={entry}(r)/{KCAL_PER_HARTREE}"""
    elif plan.strategy == "methane-radau":
        # The deposited calling routine getpot_ch4t8.f90, with its constants.
        body = f"""\
  real*8, parameter :: electrons=5.48579903d-4
  real*8, parameter :: mass_c=12.0d0/electrons-6.0d0
  real*8, parameter :: mass_h=1.007825d0/electrons-1.0d0
  type(dual2) :: radau(4,3),shift,z(10)
  integer :: left,right,k,axis
  do axis=1,3
    do k=1,4
      radau(k,axis)=coords(k+1,axis)-coords(1,axis)
    end do
    shift=radau(1,axis)+radau(2,axis)+radau(3,axis)+radau(4,axis)
    shift=shift*(0.25d0*(1.0d0-sqrt(mass_c/(mass_c+4.0d0*mass_h))))
    do k=1,4
      radau(k,axis)=radau(k,axis)-shift
    end do
  end do
  do k=1,4
    z(k)=norm3(radau(k,:))
  end do
  k=4
  do left=1,3
    do right=left+1,4
      k=k+1
      z(k)=acos((radau(left,1)*radau(right,1)+ &
                 radau(left,2)*radau(right,2)+ &
                 radau(left,3)*radau(right,3))/(z(left)*z(right)))
    end do
  end do
  call {entry}(z,value,1)
  value=value+28.11193019d0*4.556335d-6"""
    elif plan.strategy == "n4-cartesian":
        body = """\
  type(dual2) :: x(natoms),y(natoms),z(natoms)
  type(dual2) :: dx(natoms),dy(natoms),dz(natoms)
  x=coords(:,1); y=coords(:,2); z=coords(:,3)
  call zn4pipnn(x,y,z,value,dx,dy,dz,0)"""
    elif plan.strategy == "energy-gradient":
        states = diabatic_states(plan.record)
        body = f"""\
  type(dual2) :: energies({states}),gradient(3,natoms,{states})
  type(dual2) :: coupling({states},{states},natoms,3)
  type(dual2) :: transform({states},{states})
  call zenergy_gradient(coords,energies,gradient,coupling,transform,natoms,{states})
  value=energies(1)"""
    elif plan.strategy == "no2-nn":
        body = f"""\
  type(dual2) :: xcart(3,natoms),vpes(3),dvdxa(3*natoms)
  type(dual2) :: dvdx(3*natoms,3)
  xcart=transpose(coords)*{BOHR_TO_ANGSTROM}
  call zevvdvdx(xcart,value,vpes,dvdxa,dvdx,0)
  value=value/{EV_PER_HARTREE}"""
    elif plan.strategy == "four-body-trbunk":
        # trbunk returns one coefficient of the angular expansion. Its phase
        # and normalization follow from the expansion that vcalc keeps in
        # comments: A(L1,L2,L)*G(L1,L2,L) summed over L.
        body = HF_DIMER_COORDINATES + """\
  type(dual2) :: q1(0:4,0:4),q2(0:4,0:4),twist(0:4),planar,sines
  type(dual2) :: coefficient
  real(kind(1.0d0)) :: weight
  integer :: l1,l2,m
""" + HF_DIMER_VECTORS + """\
  call reduced_legendre(cos1,q1)
  call reduced_legendre(cos2,q2)
  planar=align-cos1*cos2
  sines=(1.0d0-cos1**2)*(1.0d0-cos2**2)
  twist(0)=1.0d0
  twist(1)=planar
  do m=2,4
    twist(m)=2.0d0*planar*twist(m-1)-sines*twist(m-2)
  end do
  value=0.0d0
  do l1=0,4
    do l2=0,4
      do m=0,min(l1,l2)
        call ztrbunk(separation,r1,r2,coefficient,l1,l2,m)
        weight=16.0d0*atan(1.0d0)
        if (m.gt.0) weight=weight*sqrt(2.0d0)*(-1)**m
        value=value+weight*coefficient*q1(l1,m)*q2(l2,m)*twist(m)
      end do
    end do
  end do
contains
  ! Normalized associated Legendre functions without their factor sin**m.
  subroutine reduced_legendre(cosine,q)
    type(dual2), intent(in) :: cosine
    type(dual2), intent(out) :: q(0:4,0:4)
    real(kind(1.0d0)) :: norm
    integer :: l,m,k
    do m=0,4
      q(m,m)=1.0d0
      do k=1,m
        q(m,m)=q(m,m)*(2*k-1)
      end do
      if (m.lt.4) q(m+1,m)=cosine*(2*m+1)*q(m,m)
      do l=m+2,4
        q(l,m)=((2*l-1)*cosine*q(l-1,m)-(l+m-1)*q(l-2,m))/(l-m)
      end do
      do l=m,4
        norm=(2*l+1)/(16.0d0*atan(1.0d0))
        do k=l-m+1,l+m
          norm=norm/k
        end do
        q(l,m)=q(l,m)*sqrt(norm)
      end do
    end do
  end subroutine reduced_legendre"""
    elif plan.strategy == "four-body-diatom":
        body = HF_DIMER_COORDINATES + HF_DIMER_VECTORS + """\
  call zpot(r1,r2,separation,cos1,cos2,align,value)"""
    elif plan.strategy == "multistate-cartesian":
        body = f"""\
  type(dual2) :: xx(3,natoms),uu(5,5),guu(3,natoms,5,5)
  type(dual2) :: vv(5),gvv(3,natoms,5),dvec(3,natoms,5,5),cc(5,5)
  xx={_state_coordinates(plan)}
  call zpot(0,xx,uu,guu,vv,gvv,dvec,cc,0)
  value=vv(1)"""
    elif plan.strategy == "nh3-cartesian":
        body = """\
  type(dual2) :: flat(3*natoms),u11,u22,u12,v1,v2
  type(dual2) :: gu11(3*natoms),gu22(3*natoms),gu12(3*natoms)
  type(dual2) :: gv1(3*natoms),gv2(3*natoms)
  flat=reshape(transpose(coords),[3*natoms])
  call zpot(flat,u11,u22,u12,v1,v2,gu11,gu22,gu12,gv1,gv2)
  value=v1"""
    else:
        raise AssertionError(plan.strategy)

    rendered_body = body
    return f"""\
subroutine potlibc_generated_energy(coords,value,natoms)
  use dual2_mod
{module_use}  implicit none
  integer, intent(in) :: natoms
  type(dual2), intent(in) :: coords(natoms,3)
  type(dual2), intent(out) :: value
  interface
    function distance3(left,right) result(distance)
      use dual2_mod
      type(dual2), intent(in) :: left(3),right(3)
      type(dual2) :: distance
    end function distance3
    function norm3(vector) result(length)
      use dual2_mod
      type(dual2), intent(in) :: vector(3)
      type(dual2) :: length
    end function norm3
    function cross3(left,right) result(product)
      use dual2_mod
      type(dual2), intent(in) :: left(3),right(3)
      type(dual2) :: product(3)
    end function cross3
    subroutine pair_distances(coords,natoms,r)
      use dual2_mod
      integer, intent(in) :: natoms
      type(dual2), intent(in) :: coords(natoms,3)
      type(dual2), intent(out) :: r(natoms*(natoms-1)/2)
    end subroutine pair_distances
  end interface
{rendered_body}
end subroutine potlibc_generated_energy

function distance3(left,right) result(distance)
  use dual2_mod
  implicit none
  type(dual2), intent(in) :: left(3),right(3)
  type(dual2) :: distance
  distance=sqrt((left(1)-right(1))**2+(left(2)-right(2))**2+ &
                (left(3)-right(3))**2)
end function distance3

function norm3(vector) result(length)
  use dual2_mod
  implicit none
  type(dual2), intent(in) :: vector(3)
  type(dual2) :: length
  length=sqrt(vector(1)**2+vector(2)**2+vector(3)**2)
end function norm3

function cross3(left,right) result(product)
  use dual2_mod
  implicit none
  type(dual2), intent(in) :: left(3),right(3)
  type(dual2) :: product(3)
  product(1)=left(2)*right(3)-left(3)*right(2)
  product(2)=left(3)*right(1)-left(1)*right(3)
  product(3)=left(1)*right(2)-left(2)*right(1)
end function cross3

subroutine pair_distances(coords,natoms,r)
  use dual2_mod
  implicit none
  integer, intent(in) :: natoms
  type(dual2), intent(in) :: coords(natoms,3)
  type(dual2), intent(out) :: r(natoms*(natoms-1)/2)
  integer :: left,right,k
  k=0
  do left=1,natoms-1
    do right=left+1,natoms
      k=k+1
      r(k)=sqrt((coords(left,1)-coords(right,1))**2+ &
                (coords(left,2)-coords(right,2))**2+ &
                (coords(left,3)-coords(right,3))**2)
    end do
  end do
end subroutine pair_distances
"""


# The deposited code of ch52008 runs in plain double precision for energies and
# forces. dual2_mod and jet3_mod have the same procedures.
_CBE_KINKS = """\
double precision function angle_at_kink(cosine,rest,f,g,h)
  implicit none
  double precision, intent(in) :: cosine,rest,f,g,h
  angle_at_kink=acos(max(-1.0d0,min(1.0d0,cosine)))
end function angle_at_kink

double precision function tilt_at_kink(cosine,rest,f)
  implicit none
  double precision, intent(in) :: cosine,rest,f
  tilt_at_kink=-abs(cosine)
  if (tilt_at_kink<-1.0d0) tilt_at_kink=-1.0d0
  tilt_at_kink=acos(tilt_at_kink)
end function tilt_at_kink

double precision function slope_at_kink(slope,cosine,rest,f,g,h)
  use iso_c_binding, only: c_double,c_int
  use ieee_arithmetic, only: ieee_quiet_nan,ieee_value
  implicit none
  double precision, intent(in) :: slope,cosine,rest,f,g,h
  interface
    pure integer(c_int) function potlibc_kink_kind(cosine,rest,factor) bind(c)
      import c_double,c_int
      real(c_double), value :: cosine,rest,factor
    end function
  end interface
  select case (potlibc_kink_kind(cosine,rest,f*g*h))
  case (0)
    slope_at_kink=slope
  case (1)
    slope_at_kink=0.0d0
  case default
    slope_at_kink=ieee_value(0.0d0,ieee_quiet_nan)
  end select
end function slope_at_kink

subroutine plane_at_line(cx,cy,cz,norm,a1,a2,a3,b1,b2,b3, &
                         bond1,bond2,bond3,f,h,slope)
  use iso_c_binding, only: c_double,c_int
  use ieee_arithmetic, only: ieee_quiet_nan,ieee_value
  implicit none
  double precision, intent(inout) :: cx,cy,cz,norm
  double precision, intent(in) :: a1,a2,a3,b1,b2,b3,bond1,bond2,bond3
  double precision, intent(in) :: f,h,slope
  interface
    integer(c_int) function potlibc_plane_kind(a,b,bond,strength,slope) bind(c)
      import c_double,c_int
      real(c_double), intent(in) :: a(3),b(3),bond(3)
      real(c_double), value :: strength,slope
    end function
    subroutine potlibc_discontinuous() bind(c,name="potlibc_discontinuous_")
    end subroutine
  end interface
  integer(c_int) :: kind
  kind=potlibc_plane_kind([a1,a2,a3],[b1,b2,b3],[bond1,bond2,bond3], &
                          max(abs(f),abs(h)),slope)
  if (kind == 0) return
  if (kind == 3) call potlibc_discontinuous()
  cx=0.0d0
  cy=0.0d0
  cz=0.0d0
  norm=1.0d0
  if (kind == 2) cx=ieee_value(0.0d0,ieee_quiet_nan)
end subroutine plane_at_line

double precision function slope_at_fold(slope,cosine,rest,f)
  use iso_c_binding, only: c_double,c_int
  use ieee_arithmetic, only: ieee_quiet_nan,ieee_value
  implicit none
  double precision, intent(in) :: slope,cosine,rest,f
  double precision, external :: slope_at_kink
  interface
    pure integer(c_int) function potlibc_fold_kind(cosine,rest,factor) bind(c)
      import c_double,c_int
      real(c_double), value :: cosine,rest,factor
    end function
  end interface
  slope_at_fold=slope_at_kink(slope,cosine,rest,f,1.0d0,1.0d0)
  if (potlibc_fold_kind(cosine,rest,f)==2) &
    slope_at_fold=ieee_value(0.0d0,ieee_quiet_nan)
end function slope_at_fold
"""


def _line_limit_bridge(plan: SurfacePlan) -> str:
    """Compare the limits from several sides where atoms in line lack a plane."""
    bridge = _energy_bridge(plan)
    if plan.record["id"] not in _LINE_LIMITS:
        return bridge
    bridge = re.sub(
        r"(?m)^(end )?subroutine potlibc_generated_energy\b",
        r"\g<1>subroutine potlibc_source_energy",
        bridge,
    )
    return bridge + """
subroutine potlibc_generated_energy(coords,value,natoms)
  use dual2_mod
  implicit none
  integer, intent(in) :: natoms
  type(dual2), intent(in) :: coords(natoms,3)
  type(dual2), intent(out) :: value
  type(dual2) :: other
  integer :: way,ways,choice
  interface
    subroutine potlibc_state_restore() bind(c)
    end subroutine potlibc_state_restore
  end interface
  call potlibc_source_energy(coords,value,natoms)
  ways=line_ways
  do choice=1,ways*2**half_turns-1
    way=mod(choice,ways)
    call potlibc_state_restore()
    line_way=way
    turn_signs=choice/ways
    call potlibc_source_energy(coords,other,natoms)
    call same_limit(value,other)
  end do
end subroutine potlibc_generated_energy
"""


def _cbe_adapter() -> str:
    return """\
! The source rounds the unit of its gradient, the ratio of its energy and length
! units, to 0.0201723. The kernel keeps that number, and so the bits of the
! reference kernel. What the adapter returns is multiplied by the rest.
module potlibc_cbe_unit
  implicit none
  double precision, parameter :: unit=0.03812d0*0.52918d0/0.0201723d0
end module potlibc_cbe_unit

subroutine potlib_plugin_initialize() bind(c)
  implicit none
  call prepot()
  call zprepot()
  call jprepot()
end subroutine potlib_plugin_initialize

integer(c_int) function potlib_plugin_atom_count() bind(c)
  use iso_c_binding, only: c_int
  implicit none
  potlib_plugin_atom_count=6
end function potlib_plugin_atom_count

integer(c_int) function potlib_plugin_metadata(natoms,derivatives,atomic_numbers,reference) bind(c)
  use iso_c_binding, only: c_double,c_int
  implicit none
  integer(c_int), value :: natoms
  integer(c_int), intent(out) :: derivatives,atomic_numbers(*)
  real(c_double), intent(out) :: reference(*)
  integer, parameter :: maxatom=25
  character(75) :: ref(5)
  double precision :: cartnu(maxatom,3)
  integer :: indexes(maxatom),irctnt,native_atoms,icartr,mder,msurf
  integer :: atom,axis,k
  common /infocm/ cartnu,indexes,irctnt,native_atoms,icartr,mder,msurf,ref
  if (natoms.ne.native_atoms) then
    potlib_plugin_metadata=1
    return
  end if
  derivatives=2
  do atom=1,natoms
    atomic_numbers(atom)=indexes(atom)
    do axis=1,3
      k=3*(atom-1)+axis
      reference(k)=cartnu(atom,axis)
    end do
  end do
  potlib_plugin_metadata=0
end function potlib_plugin_metadata

subroutine potlib_plugin_evaluate(n,x,energy,force) bind(c)
  use potlibc_cbe_unit, only: unit
  use iso_c_binding, only: c_double,c_int
  implicit none
  integer(c_int), value :: n
  real(c_double), intent(in) :: x(*)
  real(c_double), intent(out) :: energy(*),force(*)
  integer, parameter :: maxatom=25,isurf=5,jsurf=15,natoms=6
  double precision :: pengygs,pengyes(isurf),pengyij(jsurf)
  double precision :: dgscart(maxatom,3),descart(maxatom,3,isurf)
  double precision :: dijcart(maxatom,3,jsurf),cart(maxatom,3),anuzero
  integer :: nullbl(maxatom),nflag(20),nasurf(isurf+1,isurf+1),nder
  integer :: sample,atom,axis,k
  common /usrocm/ pengygs,pengyes,pengyij,dgscart,descart,dijcart
  common /usricm/ cart,anuzero,nullbl,nflag,nasurf,nder
  do sample=1,n
    do atom=1,natoms
      do axis=1,3
        k=(sample-1)*3*natoms+3*(atom-1)+axis
        cart(atom,axis)=x(k)
      end do
    end do
    call pot()
    energy(sample)=pengygs
    do atom=1,natoms
      do axis=1,3
        k=(sample-1)*3*natoms+3*(atom-1)+axis
        force(k)=-dgscart(atom,axis)*unit
      end do
    end do
  end do
end subroutine potlib_plugin_evaluate

subroutine potlib_plugin_energy_directional(n,x,direction,derivative) bind(c)
  use dual2_mod
  use iso_c_binding, only: c_double,c_int
  implicit none
  integer(c_int), value :: n
  real(c_double), intent(in) :: x(*),direction(*)
  real(c_double), intent(out) :: derivative(*)
  integer, parameter :: maxatom=25,isurf=5,jsurf=15,natoms=6
  type(dual2) :: pengygs,pengyes(isurf),pengyij(jsurf)
  type(dual2) :: dgscart(maxatom,3),descart(maxatom,3,isurf)
  type(dual2) :: dijcart(maxatom,3,jsurf),cart(maxatom,3),anuzero
  integer :: nullbl(maxatom),nflag(20),nasurf(isurf+1,isurf+1),nder
  integer :: sample,atom,axis,k
  common /zusrocm/ pengygs,pengyes,pengyij,dgscart,descart,dijcart
  common /zusricm/ cart,anuzero,nullbl,nflag,nasurf,nder
  do sample=1,n
    do atom=1,natoms
      do axis=1,3
        k=(sample-1)*3*natoms+3*(atom-1)+axis
        cart(atom,axis)=dual2(x(k),0.0d0,direction(k),0.0d0)
      end do
    end do
    call zpot()
    derivative(sample)=pengygs%b
  end do
end subroutine potlib_plugin_energy_directional

subroutine potlib_plugin_hvp(n,x,direction,product) bind(c)
  use dual2_mod
  use potlibc_cbe_unit, only: unit
  use iso_c_binding, only: c_double,c_int
  implicit none
  integer(c_int), value :: n
  real(c_double), intent(in) :: x(*),direction(*)
  real(c_double), intent(out) :: product(*)
  integer, parameter :: maxatom=25,isurf=5,jsurf=15,natoms=6
  type(dual2) :: pengygs,pengyes(isurf),pengyij(jsurf)
  type(dual2) :: dgscart(maxatom,3),descart(maxatom,3,isurf)
  type(dual2) :: dijcart(maxatom,3,jsurf),cart(maxatom,3),anuzero
  integer :: nullbl(maxatom),nflag(20),nasurf(isurf+1,isurf+1),nder
  integer :: sample,atom,axis,k
  common /zusrocm/ pengygs,pengyes,pengyij,dgscart,descart,dijcart
  common /zusricm/ cart,anuzero,nullbl,nflag,nasurf,nder
  do sample=1,n
    do atom=1,natoms
      do axis=1,3
        k=(sample-1)*3*natoms+3*(atom-1)+axis
        cart(atom,axis)=dual2(x(k),0.0d0,direction(k),0.0d0)
      end do
    end do
    call zpot()
    do atom=1,natoms
      do axis=1,3
        k=(sample-1)*3*natoms+3*(atom-1)+axis
        product(k)=dgscart(atom,axis)%b*unit
      end do
    end do
  end do
end subroutine potlib_plugin_hvp

subroutine potlib_plugin_gradient_jet(n,order,x,direction,jet,operations,scale) bind(c)
  use jet3_mod
  use potlibc_cbe_unit, only: unit
  use iso_c_binding, only: c_double,c_int,c_int64_t
  implicit none
  integer(c_int), value :: n,order
  real(c_double), intent(in) :: x(*),direction(*)
  real(c_double), intent(out) :: jet(*)
  integer(c_int64_t), intent(out) :: operations
  real(c_double), intent(out) :: scale
  integer, parameter :: maxatom=25,isurf=5,jsurf=15,natoms=6
  type(jet3) :: pengygs,pengyes(isurf),pengyij(jsurf)
  type(jet3) :: dgscart(maxatom,3),descart(maxatom,3,isurf)
  type(jet3) :: dijcart(maxatom,3,jsurf),cart(maxatom,3),anuzero
  integer :: nullbl(maxatom),nflag(20),nasurf(isurf+1,isurf+1),nder
  integer :: sample,atom,axis,k,level
  common /jusrocm/ pengygs,pengyes,pengyij,dgscart,descart,dijcart
  common /jusricm/ cart,anuzero,nullbl,nflag,nasurf,nder
  call jet3_reset()
  scale=0.0d0
  do sample=1,n
    do atom=1,natoms
      do axis=1,3
        k=(sample-1)*3*natoms+3*(atom-1)+axis
        cart(atom,axis)=jet3(x(k),direction(k),0.0d0,0.0d0)
      end do
    end do
    call jpot()
    do atom=1,natoms
      do axis=1,3
        scale=max(scale,abs(dgscart(atom,axis)%re*unit))
        do level=1,order
          k=((level-1)*n+(sample-1))*3*natoms+3*(atom-1)+axis
          select case (level)
          case (1)
            jet(k)=dgscart(atom,axis)%d1*unit
          case (2)
            jet(k)=dgscart(atom,axis)%d2*unit
          case default
            jet(k)=dgscart(atom,axis)%d3*unit
          end select
          scale=max(scale,abs(jet(k)))
        end do
      end do
    end do
  end do
  operations=jet3_operations()
end subroutine potlib_plugin_gradient_jet
"""


# These sources read their parameter files in the first evaluation. The state
# snapshot has to come after it: otherwise every seed is a first evaluation, and
# parallel handles read through the same process-wide Fortran units.
FIRST_CALL_READERS = {"ch4br", "ch4f-noso", "ch4f-so", "ch4t8", "pes-h3cl"}
FIRST_CALL = """
subroutine potlibc_generated_first_call(natoms)
  use dual2_mod
  use iso_c_binding, only: c_int
  implicit none
  integer(c_int), intent(in) :: natoms
  type(dual2) :: coords(natoms,3),value
  integer :: atom
  do atom=1,natoms
    coords(atom,1)=dual2(2.0d0*atom,0.0d0,0.0d0,0.0d0)
    coords(atom,2)=dual2(1.7d0*mod(atom,2),0.0d0,0.0d0,0.0d0)
    coords(atom,3)=dual2(1.3d0*mod(atom,3),0.0d0,0.0d0,0.0d0)
  end do
  call potlibc_generated_energy(coords,value,natoms)
end subroutine potlibc_generated_first_call
"""


def _adapter(
    plan: SurfacePlan, gradient: str, *, checked: bool
) -> tuple[str, str]:
    """Return the C ABI and the routines that each derivative type needs."""
    fixed_atoms = 0 if plan.variable_atoms else plan.atoms
    init_name = _initialization_name(plan)
    if plan.strategy in {"triatomic-function", "distance-function"}:
        init_name = "potlibc_standalone_init"
        init_use = (
            "  use potlibc_standalone_pes, only: "
            "zpotlibc_standalone_init\n"
        )
    else:
        init_use = (
            f"  use {plan.module_name}, only: z{init_name}\n"
            if plan.module_name and init_name
            else ""
        )
    init_call = f"  call z{init_name}()\n" if init_name else ""
    metadata_init = ""
    first_call = ""
    if plan.record["id"] == "n4pes-l-imls-g2-v1":
        init_use = (
            "  use potlibc_n4_data_state, only: zpotlibc_n4_prepare\n"
        )
        init_call = "  call zpotlibc_n4_prepare()\n  call zprepot()\n"
    if plan.record["id"] in {"nich4", "niheam5", "niheam6", "niheam7"}:
        archived_units = (4, 7) if plan.record["id"] == "nich4" else (4,)
        init_call = "".join(
            f"  close({unit})\n"
            f"  open(unit={unit},status='scratch',action='readwrite')\n"
            f"  call zpotlibc_archived_unit{unit}({unit})\n"
            f"  rewind({unit})\n"
            for unit in archived_units
        ) + init_call
        metadata_init = "  call zsetup(3*natoms)\n" + "".join(
            f"  close({unit})\n" for unit in archived_units
        )
    if plan.record["id"] in FIRST_CALL_READERS:
        metadata_init = "  call potlibc_generated_first_call(natoms)\n"
        first_call = FIRST_CALL
    atom_check = (
        "  if (natoms.lt.1) then"
        if plan.variable_atoms
        else f"  if (natoms.ne.{fixed_atoms}) then"
    )
    metadata = plan.record.get("atomic_metadata", {"kind": "unknown"})
    numbers: list[int] = []
    if metadata["kind"] in {"fixed", "pseudo-atoms"}:
        if len(metadata["numbers"]) == fixed_atoms:
            numbers = metadata["numbers"]
    elif metadata["kind"] == "repeating-variable":
        numbers = metadata["numbers"]
    elif metadata["kind"] == "homonuclear-variable":
        numbers = [metadata["number"]]
    if numbers and fixed_atoms:
        atom_metadata = "\n".join(
            f"  atomic_numbers({index})={number}"
            for index, number in enumerate(numbers, 1)
        )
    elif len(numbers) == 1:
        atom_metadata = f"""\
  do index=1,natoms
    atomic_numbers(index)={numbers[0]}
  end do"""
    elif numbers:
        cases = "\n".join(
            f"    case ({index})\n      atomic_numbers(index)={number}"
            for index, number in enumerate(numbers)
        )
        atom_metadata = f"""\
  do index=1,natoms
    select case (mod(index-1,{len(numbers)}))
{cases}
    end select
  end do"""
    else:
        atom_metadata = """\
  do index=1,natoms
    atomic_numbers(index)=0
  end do"""
    second_prepare = ""
    if gradient == LANES:
        # After the first copy has closed the Fortran units that both read.
        second_prepare = (
            "  call potlibc_generated_initialize_second()\n"
            "  call potlibc_generated_prepare_second(natoms)\n"
        )
    entry = f"""\
module potlibc_generated_state
  use iso_c_binding, only: c_int
  implicit none
  integer(c_int), save :: selected_atoms={fixed_atoms}
end module potlibc_generated_state

subroutine potlib_plugin_initialize() bind(c)
  implicit none
  call potlibc_generated_initialize()
end subroutine potlib_plugin_initialize

integer(c_int) function potlib_plugin_atom_count() bind(c)
  use iso_c_binding, only: c_int
  implicit none
  potlib_plugin_atom_count={fixed_atoms}
end function potlib_plugin_atom_count

integer(c_int) function potlib_plugin_metadata(natoms,derivatives,atomic_numbers,reference) bind(c)
  use iso_c_binding, only: c_double,c_int
  use potlibc_generated_state, only: selected_atoms
  implicit none
  integer(c_int), value :: natoms
  integer(c_int), intent(out) :: derivatives,atomic_numbers(*)
  real(c_double), intent(out) :: reference(*)
  integer :: index
  interface
    subroutine potlibc_state_checkpoint() bind(c)
    end subroutine potlibc_state_checkpoint
  end interface
{atom_check}
    potlib_plugin_metadata=1
    return
  end if
  selected_atoms=natoms
  call potlibc_generated_prepare(natoms)
{second_prepare}  derivatives=2
{atom_metadata}
  do index=1,3*natoms
    reference(index)=0.0_c_double
  end do
  call potlibc_state_checkpoint()
  potlib_plugin_metadata=0
end function potlib_plugin_metadata

{evaluation_routines(gradient, checked=checked)}\
{diabatic_routines(gradient, diabatic_states(plan.record))}"""
    core = f"""\
subroutine potlibc_generated_initialize()
{init_use}  implicit none
{init_call}end subroutine potlibc_generated_initialize

subroutine potlibc_generated_prepare(natoms)
  use iso_c_binding, only: c_int
  implicit none
  integer(c_int), intent(in) :: natoms
{metadata_init}end subroutine potlibc_generated_prepare

{_line_limit_bridge(plan)}{_diabatic_matrix(plan)}
{first_call}"""
    return entry, core


def _pseudo_atom_table(plan: SurfacePlan) -> str:
    """Give the C table that marks the atoms that are not one element."""
    metadata = plan.record.get("atomic_metadata", {})
    if metadata.get("kind") != "pseudo-atoms":
        return ""
    rows = []
    for index, atom in enumerate(metadata["atoms"]):
        if atom["kind"] == "element":
            continue
        mass = "NAN" if atom["mass"] is None else repr(float(atom["mass"]))
        source = atom["mass_source"].upper().replace(" ", "_")
        rows.append(
            f"""\
    [{index}] = {{
        .label = "{atom['label']}",
        .description = "{atom['description']}",
        .kind = POTLIBC_ATOM_{atom['kind'].upper()},
        .mass = {mass},
        .mass_source = POTLIBC_MASS_{source},
        .mass_reference = "{atom['reference']}",
    }},
"""
        )
    return f"""\
#include <math.h>
#include "potlibc.h"

extern const potlibc_atom potlib_plugin_pseudo_atoms[];
const potlibc_atom potlib_plugin_pseudo_atoms[{len(metadata['atoms'])}] = {{
{''.join(rows)}}};
"""


def _gradient_kind(plan: SurfacePlan, derivatives: str) -> str:
    """Choose between the deposited gradient and derivatives of the energy."""
    if derivatives == RECORDED:
        record = json.loads(GRADIENTS.read_text(encoding="utf-8"))["surfaces"]
        derivatives = record.get(plan.record["id"], {"gradient": LANES})["gradient"]
    if derivatives == DEPOSITED and _deposited_bridge(plan) is None:
        return LANES
    return derivatives


def _deposited_bridge(plan: SurfacePlan) -> str | None:
    if plan.record["id"] in {
        *DIABATIC_STATES, "ch5j1", "ch5j2", "soc-fh2o-nn", *_LOWEST_STATE,
        *_LINE_LIMITS,
    }:
        # The source has the gradients of the matrix elements, or of one choice
        # of a hydrogen, but not those of the energy. _LOWEST_STATE has no vectors,
        # and _LINE_LIMITS needs the energies of several ways off a line or for both
        # signs of a torsion.
        return None
    return gradient_bridge(
        plan,
        _energy_bridge(plan),
        _internal_distance_order(plan)
        if plan.strategy in {"pair-common", "distance-batch"}
        else None,
        BOHR_TO_ANGSTROM,
        EV_PER_HARTREE,
    )


def surfaces_with_gradient(vendor: Path) -> list[str]:
    """Return the ids of the surfaces whose source has a gradient to call."""
    return [
        item["id"]
        for item in inventory(vendor)["surfaces"]
        if item["path"] != "src/CH5/ch52008.f"
        and _deposited_bridge(_plan(item, vendor)) is not None
    ]


def plugin_sources(
    plan: SurfacePlan, vendor: Path, derivatives: str = RECORDED
) -> tuple[str, str, str]:
    """Return the surface, utility and adapter files of one plugin."""
    source, utility = _transform(plan, vendor)
    if plan.record["path"] == "src/CH5/ch52008.f":
        return source, utility, _cbe_adapter()
    gradient = _gradient_kind(plan, derivatives)
    # The audit builds with -Dderivatives=deposited to see the source's own gradient.
    entry, core = _adapter(plan, gradient, checked=derivatives == RECORDED)
    if gradient == DEPOSITED:
        source = exact_conversions(source)
        core += _deposited_bridge(plan) or ""
    return assemble(gradient, source, utility, entry, core)


def generate(
    vendor: Path,
    surface_id: str,
    output_source: Path,
    output_utility: Path,
    output_adapter: Path,
    output_data_c: Path | None = None,
    output_data_bin: Path | None = None,
    derivatives: str = RECORDED,
) -> SurfacePlan:
    catalog = inventory(vendor)
    matches = [item for item in catalog["surfaces"] if item["id"] == surface_id]
    if not matches:
        raise ValueError(f"unknown surface id {surface_id!r}")
    plan = _plan(matches[0], vendor)
    for output, text in zip(
        (output_source, output_utility, output_adapter),
        plugin_sources(plan, vendor, derivatives),
    ):
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(text, encoding="utf-8")
    if output_data_c is not None and output_data_bin is not None:
        output_data_c.parent.mkdir(parents=True, exist_ok=True)
        output_data_bin.parent.mkdir(parents=True, exist_ok=True)
        if surface_id == "n4pes-l-imls-g2-v1":
            package_path = plan.source.with_suffix(".tar")
            member = f"{package_path.stem}/pes.dat"
            with tarfile.open(package_path) as package:
                extracted = package.extractfile(member)
                if extracted is None:
                    raise ValueError(f"{surface_id}: archive has no {member}")
                output_data_bin.write_bytes(extracted.read())
            binary_path = str(output_data_bin.resolve()).replace("\\", "\\\\")
            output_data_c.write_text(
                f"""\
#define _GNU_SOURCE
#include <errno.h>
#include <linux/memfd.h>
#include <stddef.h>
#include <sys/mman.h>
#include <unistd.h>

__asm__(".pushsection .rodata\\n"
        ".global potlibc_n4_data_start\\n"
        "potlibc_n4_data_start:\\n"
        ".incbin \\"{binary_path}\\"\\n"
        ".global potlibc_n4_data_end\\n"
        "potlibc_n4_data_end:\\n"
        ".popsection\\n");
extern const unsigned char potlibc_n4_data_start[];
extern const unsigned char potlibc_n4_data_end[];
static int data_fd = -1;

int potlibc_n4_data_fd(void)
{{
    if (data_fd >= 0) {{
        return data_fd;
    }}
    data_fd = memfd_create("potlibc-n4-data", MFD_CLOEXEC);
    if (data_fd < 0) {{
        return -1;
    }}
    const unsigned char *position = potlibc_n4_data_start;
    size_t remaining =
        (size_t)(potlibc_n4_data_end - potlibc_n4_data_start);
    while (remaining != 0) {{
        ssize_t written = write(data_fd, position, remaining);
        if (written < 0 && errno == EINTR) {{
            continue;
        }}
        if (written <= 0) {{
            close(data_fd);
            data_fd = -1;
            return -1;
        }}
        position += written;
        remaining -= (size_t)written;
    }}
    if (lseek(data_fd, 0, SEEK_SET) < 0) {{
        close(data_fd);
        data_fd = -1;
    }}
    return data_fd;
}}

__attribute__((destructor)) static void close_data(void)
{{
    if (data_fd >= 0) close(data_fd);
}}
""",
                encoding="utf-8",
            )
        else:
            output_data_c.write_text(_pseudo_atom_table(plan), encoding="utf-8")
            output_data_bin.write_bytes(b"")
        with output_data_c.open("a", encoding="utf-8") as output:
            output.write(c_tables(plan.record))
    return plan


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Generate a mixed-forward-dual POTLIB plugin at build time."
    )
    parser.add_argument("vendor_root", type=Path)
    parser.add_argument("surface_id")
    parser.add_argument("output_source", type=Path)
    parser.add_argument("output_utility", type=Path)
    parser.add_argument("output_adapter", type=Path)
    parser.add_argument("output_data_c", type=Path, nargs="?")
    parser.add_argument("output_data_bin", type=Path, nargs="?")
    parser.add_argument(
        "--derivatives",
        choices=(RECORDED, DEPOSITED, LANES),
        default=RECORDED,
        help="use the deposited gradient where data/gradients.json records it as "
        "exact, wherever there is one, or nowhere",
    )
    args = parser.parse_args(argv)
    try:
        plan = generate(
            args.vendor_root,
            args.surface_id,
            args.output_source,
            args.output_utility,
            args.output_adapter,
            args.output_data_c,
            args.output_data_bin,
            args.derivatives,
        )
    except (OSError, RuntimeError, ValueError, StopIteration) as error:
        parser.error(str(error))
    print(
        f"{plan.record['id']}: {plan.record['interface_family']} "
        f"via {plan.strategy}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
