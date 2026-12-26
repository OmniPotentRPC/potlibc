# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Charge, spin and reference geometry that the PotLib deposit gives.

Every value here points to the file of the deposit that gives it. Quotes are
checked against that file, and coordinates are read from it, so a value cannot
drift from its source. A surface without an entry publishes "unknown" or
"none".
"""

from __future__ import annotations

import io
import json
import math
import re
import tarfile
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any


BOHR_IN_ANGSTROM = 0.529177210903

# Surfaces of an ion: the charge and the words of the source that name it.
STATED_CHARGES = {
    surface: (1, "System: H3plus")
    for surface in ("h3pluskbnn", "h3pluskbnnd", "h3plusuno", "h3plusunod")
}

# Systems whose name is not the formula of one neutral molecule.
UNKNOWN_CHARGES = {
    "ALC": "the deposit names merged groups A and C and states no charge",
    "MCH": "the deposit names model atoms M and X and states no charge",
    "MXH": "the deposit names model atoms M and X and states no charge",
    "YRH": "the deposit names model atoms Y and R and states no charge",
    "SiOH": "the surface sums fixed ionic charges, so the total depends on "
            "the atoms of the caller",
}

# Surfaces without a header: where the deposit names the system.
SYSTEM_SOURCES = {
    "c2h7pot5": ("C2H7", "src/C2H7/interface_c2h7pot5_mod.f90",
                 "SURFACE FOR H + C2H6"),
    "pes-shell": ("C3H7NO", "src/C3H7NO/Full-PES/README", "System: C3H7NO"),
    "bjkkl": ("F2H2", "src/F2H2/bjkkl.f", "H. Lischka, J. Chem. Phys. 92"),
    "pes-h3cl": ("H3Cl", "src/H3Cl/H3Cl-package-mass-independent/readme",
                 "System: H3Cl"),
    "fh2o-pipnn": ("FH2O", "src/done/FH2O/readme.txt", "System: FH2O"),
    "soc-fh2o-nn": ("FH2O", "src/done/FH2O/readme.txt", "System: FH2O"),
    "ho3-pes": ("HO3", "src/done/HO3/ho3_pes/readme.txt", "System: HO3"),
    "h3o2-pipnn": ("O2H3", "src/done/O2H3/pip-nn-pes-OH+H2O/readme.txt",
                   "System: O2H3"),
}

SINGLET, DOUBLET, TRIPLET, QUARTET, QUINTET, SEXTET = range(1, 7)

# Spin multiplicity 2S+1 and the words of the source that state it. A
# "singlet" or "triplet" curve of a diatomic inside a LEPS or DIM form says
# nothing about the whole system and is not listed.
MULTIPLICITIES: dict[str, tuple[int, str]] = {
    "phsh-aprp": (SINGLET, "three coupled singlet PESs"),
    "phoh-aprp": (SINGLET, "three coupled singlet PESs"),
    "ch3nh2": (SINGLET, "two coupled singlet PESs"),
    "nh3code1": (SINGLET, "first singlet excited (U22) diabats"),
    "nh3code2": (SINGLET, "first singlet excited (U22) diabats"),
    "pes-n4-singlet-umn-v3": (SINGLET, "module PES_N4_singlet_umn_v3"),
    "pes-n4-meg2": (SINGLET, "module PES_N4_singlet_umn_v4"),
    "n4-1a-mb-pip-meg3": (SINGLET, "module PES_N4_singlet_umn_v5"),
    "fh2o-pipnn": (DOUBLET, "surface for FH2O(X2A')"),
    "n3-4app-mb-pip-meg": (QUARTET, 'N3 4App (quartet A" state)'),
    "o3-14-3ap-2022": (TRIPLET, "fourteen coupled 3A' states of O3"),
    "o3-14-3ap-2023": (TRIPLET, "list of considered states in 3A' symmetry"),
    "o3-6-5ap-2023": (QUINTET, "six coupled 5A' states of O3"),
    "o4-singlet": (SINGLET, "PES of singlet O4"),
    "o4-triplet": (TRIPLET, "PES of triplet O4"),
    "o4-triplet-v2": (TRIPLET, "PES of triplet O4"),
    "o4-quintet": (QUINTET, "PES of quintet O4"),
    "pes-o4-singlet-umn-v1": (SINGLET, "PES of singlet O4"),
    "pes-o4-triplet-umn-v2": (TRIPLET, "PES of triplet O4"),
    "pes-o4-quintet-umn-v1": (QUINTET, "PES of quintet O4"),
    "o4pes": (SINGLET, "singlet O4 system using CASSCF+CASPT2"),
}
MULTIPLICITIES.update({
    surface: (TRIPLET, "(adiabatic triplet")
    for surface in (
        "n2o-3ap-mb-pip-meg2", "n2o-3app-mb-pip-meg2", "pes-n2o-3ap-umn-v1",
        "pes-n2o-3app-umn-v1", "n2o-3ap-gpip", "n2o-3app-gpip",
        "n2o2-3a-mb-pip-meg2", "pes-n2o2-triplet-umn-v1",
    )
})
for _spin, _word, _digit in (
    (SINGLET, "singlet", 1), (TRIPLET, "triplet", 3), (QUINTET, "quintet", 5)
):
    for _state, _root, _symmetry in (
        ("1", "1st", "ap"), ("1", "1st", "app"), ("2", "2nd", "ap")
    ):
        if (_state, _symmetry) == ("2", "app"):
            continue
        for _name in ("o3-{}-{}{}", "pes-o3-{}-{}{}-umn-v1"):
            MULTIPLICITIES[_name.format(_state, _digit, _symmetry)] = (
                _spin,
                f"({_root} adiab. {_word} A{chr(39) if _symmetry == 'ap' else chr(34)} state)",
            )
for _spin, _word, _digit in (
    (DOUBLET, "Doublet", 2), (QUARTET, "Quartet", 4), (SEXTET, "Sextet", 6)
):
    for _name in ("no2-{}ap-mb-pip-meg", "no2-{}ap-pip-nn"):
        MULTIPLICITIES[_name.format(_digit)] = (
            _spin, f"-{_word} A' ({_digit}Ap) surface"
        )
# The words above are in another file than the source of the surface.
QUOTE_FILES = {"fh2o-pipnn": "src/done/FH2O/readme.txt"}


@dataclass(frozen=True)
class Table:
    """Cartesian coordinates that a file of the deposit lists."""

    file: str
    line: int
    description: str
    member: str | None = None
    columns: tuple[int, int | None] = (-3, None)
    lines: int | None = None
    unit: str = "angstrom"
    order: tuple[int, ...] | None = None

    def coordinates(self, vendor: Path, atoms: int) -> list[float]:
        text = _read(vendor, self.file, self.member).splitlines()
        count = self.lines or atoms
        numbers = [
            float(token.lower().replace("d", "e"))
            for line in text[self.line - 1:self.line - 1 + count]
            for token in line.split()[slice(*self.columns)]
        ]
        if len(numbers) != 3 * atoms:
            raise ValueError(f"{self.source}: {len(numbers)} numbers for {atoms} atoms")
        rows = [numbers[3 * index:3 * index + 3] for index in range(atoms)]
        order = self.order or tuple(range(atoms))
        if sorted(order) != list(range(atoms)):
            raise ValueError(f"{self.source}: {order} does not order {atoms} atoms")
        return [value for index in order for value in rows[index]]

    @property
    def source(self) -> str:
        member = f" ({self.member})" if self.member else ""
        return f"{self.file}{member}, line {self.line}"


@dataclass(frozen=True)
class Internal:
    """Internal coordinates that a file of the deposit gives completely."""

    file: str
    quote: str
    description: str
    xyz: tuple[tuple[float, float, float], ...]
    unit: str = "angstrom"

    def coordinates(self, vendor: Path, atoms: int) -> list[float]:
        _require_quote(vendor, self.file, self.quote)
        if len(self.xyz) != atoms:
            raise ValueError(f"{self.file}: {len(self.xyz)} atoms, not {atoms}")
        return [value for row in self.xyz for value in row]

    @property
    def source(self) -> str:
        return f'{self.file}: "{self.quote}"'


# Surfaces whose source gives the elements of a diabatic matrix, and the number of
# states. NSURF counts the elements of the upper triangle by columns. potlibc
# computes the ground state, the lowest eigenvalue.
DIABATIC_STATES = {
    "h3pluskbnn": 3,
    "h3pluskbnnd": 3,
    "h3plusuno": 3,
    "h3plusunod": 3,
    **dict.fromkeys(
        (
            "brh2secd", "brh2so", "brh2so2001", "lifhd", "lifhj", "lifhjs",
            "mch-sb", "mch-sl", "mch-tl", "mch-wb", "mch-wl", "mxh-sbd",
            "mxh-sld", "mxh-wld", "nafh1v", "nafh1v2001", "nafh2d", "nafh2v",
            "nah2-7l", "nah2-7l2001", "nah2-7ld", "nah2-7s", "nah2-7s2001",
            "nah2-7sd", "nah25f", "nah25f2001", "nah25g", "nah25g2001",
            "nah26-der", "yrh-der",
        ),
        2,
    ),
}
# Surfaces whose source computes such a matrix and its eigenvalues.
DIAGONALIZING_SOURCES = {
    **dict.fromkeys(("ch3nh2", "nh3code1", "nh3code2"), 2),
    **dict.fromkeys(
        (
            "phoh-aprp", "phsh-aprp", "phsch3-aprp", "phsch3-ia", "phsch3-ii",
            "phsch3-iii", "phsch3-s-1-8", "phsch3-s-2-0", "phsch3-s-2-2",
            "phsch3-s-2-5",
        ),
        3,
    ),
    "o3-6-5ap-2023": 6,
    "o3-14-3ap-2022": 14,
    "o3-14-3ap-2023": 14,
}


def diabatic_states(record: dict[str, Any]) -> int:
    """Give the number of diabatic states in the source, or zero."""
    surface = record["id"]
    return {**DIABATIC_STATES, **DIAGONALIZING_SOURCES}.get(surface, 0)


def _read(vendor: Path, file: str, member: str | None = None) -> str:
    path = vendor / file
    if member is None:
        return path.read_text(encoding="latin-1")
    if path.suffix == ".zip":
        with zipfile.ZipFile(path) as package:
            return package.read(member).decode("latin-1")
    with tarfile.open(path) as package:
        extracted = package.extractfile(member)
        if extracted is None:
            raise ValueError(f"{file} has no {member}")
        return io.TextIOWrapper(extracted, encoding="latin-1").read()


def _words(text: str) -> str:
    """Join lines without their comment marks, with single spaces."""
    return " ".join(re.sub(r"(?m)^[cC*!]", " ", text).split())


def _require_quote(vendor: Path, file: str, quote: str) -> None:
    if quote not in _words(_read(vendor, file)):
        raise ValueError(f"{file} does not say {quote!r}")


def _hydrogen_peroxide() -> tuple[tuple[float, float, float], ...]:
    oh, oo = 0.96265, 1.45248
    bend, torsion = math.radians(99.909), math.radians(112.456)
    return (
        (oh * math.cos(bend), oh * math.sin(bend), 0.0),
        (0.0, 0.0, 0.0),
        (oo, 0.0, 0.0),
        (oo - oh * math.cos(bend), oh * math.sin(bend) * math.cos(torsion),
         oh * math.sin(bend) * math.sin(torsion)),
    )


def _hydrogen_fluoride_dimer(
    order: str,
) -> tuple[tuple[float, float, float], ...]:
    """Place the monomers as subroutine pot of f2h2sqsbde.f does."""
    first, second, separation = 1.7445, 1.7404, 5.1440
    left, right = math.radians(9.0007), math.radians(64.1361)
    torsion = math.radians(180.0)
    share = 1837.152756 / (1837.152756 + 34631.9678)
    hydrogens, fluorines = [], []
    for origin, length, bend, turn in (
        (0.0, first, left, 0.0), (separation, second, right, torsion)
    ):
        axis = (math.cos(bend), math.sin(bend) * math.cos(turn),
                math.sin(bend) * math.sin(turn))
        for atoms, factor in ((hydrogens, 1.0 - share), (fluorines, -share)):
            atoms.append((origin + length * factor * axis[0],
                          length * factor * axis[1], length * factor * axis[2]))
    pairs = (fluorines, hydrogens) if order == "FHFH" else (hydrogens, fluorines)
    return tuple(atoms[index] for index in range(2) for atoms in pairs)


def _fluorine_and_water() -> tuple[tuple[float, float, float], ...]:
    """Convert Jacobi coordinates as subroutine jcb3tocart does."""
    first, second, third = 0.96900, 1.04766, 2.03327
    left, right, turn = map(math.radians, (106.21027, 33.12256, 64.17181))
    hydrogen, oxygen = 1.00783, 15.99491
    diatom = hydrogen + oxygen
    ends = [
        (scale * math.sin(left), 0.0, scale * math.cos(left))
        for scale in (first * oxygen / diatom, -first * hydrogen / diatom)
    ]
    fluorine = (
        third * math.sin(right) * math.cos(turn),
        third * math.sin(right) * math.sin(turn),
        third * math.cos(right) + hydrogen * second / (diatom + hydrogen),
    )
    return (ends[0], (0.0, 0.0, second), fluorine, ends[1])


def _four_oxygens() -> tuple[tuple[float, float, float], ...]:
    """Place four atoms at the distances r12, r13, r14, r23, r24 and r34."""
    r12, r13, r14, r23, r24, r34 = (
        1.208, 8.87100487063, 9.96282078241, 9.82694933693, 10.9808487407,
        10.6246822707,
    )
    x3 = (r12**2 + r13**2 - r23**2) / (2.0 * r12)
    y3 = math.sqrt(r13**2 - x3**2)
    x4 = (r12**2 + r14**2 - r24**2) / (2.0 * r12)
    y4 = (r13**2 + r14**2 - r34**2 - 2.0 * x3 * x4) / (2.0 * y3)
    z4 = math.sqrt(max(0.0, r14**2 - x4**2 - y4**2))
    return ((0.0, 0.0, 0.0), (r12, 0.0, 0.0), (x3, y3, 0.0), (x4, y4, z4))


def _umn_test(stem: str, description: str) -> Table:
    """First geometry of the test that the deposit ships beside a surface."""
    name = stem.rsplit("/", 1)[1]
    return Table(f"src/{stem}_test.zip", 2, description, member=f"{name}.data")


_N2_N2 = "test geometry 1: N2 + N2"
_O2_O = "test geometry 1: O2 + O"
_O2_O2 = "test geometry 1: O2 + O2"
_SADDLE = "H + CH4 saddle point that the deposit lists for Jordan-Gilbert"
_FLUORINE_SADDLE = "start of the saddle point search for F + CH4"


def _methane_saddle(edition: str, order: tuple[int, ...]) -> Table:
    line = {"ch5jg2008": 60, "ch5jg2008X": 61}[edition]
    return Table(f"src/CH5/{edition}.f", line, _SADDLE, unit="bohr", order=order)


# The deposit gives these geometries for the surface itself.
OWN_GEOMETRIES: dict[str, Table | Internal] = {
    "n4-1a-mb-pip-meg3": _umn_test("N4/N4_1A_MB-PIP-MEG3", _N2_N2),
    "pes-n4-meg2": _umn_test("N4/PES_N4_MEG2", _N2_N2),
    "pes-n4-singlet-umn-v3": _umn_test("N4/PES_N4_singlet_umn_v3", _N2_N2),
    "n4pes-gpip-meg": _umn_test("N4/n4pes-gpip-meg", _N2_N2),
    "n4pes-gpip-v2": _umn_test("N4/n4pes-gpip-v2", _N2_N2),
    "n4pes-gpip-v2-package": Table(
        "src/N4/n4pes-gpip-v2/test.dat", 1, "test geometry: planar N4",
        unit="bohr"),
    "n4pes": Table(
        "src/N4/n4pes_130624/n4pes.dat", 1, "test geometry: planar N4",
        unit="bohr"),
    "n4pes-l-imls-g2-v1": Table(
        "src/N4/n4pes_L-IMLS-G2_v1.tar", 135, "test geometry 1: planar N4",
        member="n4pes_L-IMLS-G2_v1/example.f", columns=(-1, None), lines=12,
        unit="bohr"),
    "n3-4app-mb-pip-meg": _umn_test(
        "done/N3/N3_4App_MB-PIP-MEG", "test geometry 1: N2 + N"),
    "n2o2-3a-mb-pip-meg2": _umn_test(
        "done/N2O2/N2O2_3A_MB-PIP-MEG2", "test geometry 1: O2 + N2"),
    "pes-n2o2-triplet-umn-v1": _umn_test(
        "done/N2O2/PES_N2O2_triplet_umn_v1", "test geometry 1: O2 + N2"),
    "o4-quintet": _umn_test("done/O4/O4_quintet", _O2_O2),
    "o4-singlet": _umn_test("done/O4/O4_singlet", _O2_O2),
    "o4-triplet-v2": _umn_test("done/O4/O4_triplet_v2", _O2_O2),
    "pes-o4-quintet-umn-v1": _umn_test("done/O4/PES_O4_quintet_umn_v1", _O2_O2),
    "pes-o4-singlet-umn-v1": _umn_test("done/O4/PES_O4_singlet_umn_v1", _O2_O2),
    "pes-o4-triplet-umn-v2": _umn_test("done/O4/PES_O4_triplet_umn_v2", _O2_O2),
    "o4pes": Internal(
        "src/done/O4/o4pes.f90",
        "r1 = (/1.208, 8.87100487063, 9.96282078241, 9.82694933693, "
        "10.9808487407, 10.6246822707/)",
        "test geometry: O2 + O + O", _four_oxygens()),
    "ho3-pes": Table(
        "src/done/HO3/ho3_pes/test.xyz", 45, "trans minimum of HO3"),
    "h3o2-pipnn": Table(
        "src/done/O2H3/pip-nn-pes-OH+H2O/test-h3o2.xyz", 3,
        "saddle point of OH + H2O"),
    "fh2o-pipnn": Internal(
        "src/done/FH2O/test.f",
        "0.96900 1.04766 2.03327 106.21027 33.12256 64.17181",
        "stationary point 5 of F + H2O", _fluorine_and_water()),
    "soc-fh2o-nn": Internal(
        "src/done/FH2O/test.f",
        "0.96900 1.04766 2.03327 106.21027 33.12256 64.17181",
        "stationary point 5 of F + H2O", _fluorine_and_water()),
    "pes-h3cl": Table(
        "src/H3Cl/H3Cl-package-mass-independent/test.in", 2,
        "ab initio global minimum of H2 + HCl"),
    "pes-shell": Table(
        "src/C3H7NO/Full-PES/geom.xyz", 3, "test geometry: N-methylacetamide",
        columns=(1, 4)),
    "h2o2": Internal(
        "src/H2O2/h2o2.f",
        "minimum configuration is at R(OH)=0.96265, R(OO)=1.45248, "
        "theta(OOH)=99.909, and dihed angle=112.456 degrees",
        "minimum of H2O2", _hydrogen_peroxide()),
    "nich4": Table(
        "src/NinR/nich4.tar", 2, "CH4 far from the rigid Ni(111) surface",
        member="METHANE/geom0", unit="bohr"),
    "ch5jg2008": _methane_saddle("ch5jg2008", (0, 1, 2, 3, 4, 5)),
    "ch5jg2008x": _methane_saddle("ch5jg2008X", (0, 1, 2, 3, 4, 5)),
}
for _root in ("1", "2"):
    for _digit in (1, 3, 5):
        for _symmetry in ("Ap", "App"):
            if (_root, _symmetry) == ("2", "App"):
                continue
            _stem = f"O3_{_root}_{_digit}{_symmetry}"
            _identifier = _stem.lower().replace("_", "-")
            OWN_GEOMETRIES[f"pes-{_identifier}-umn-v1"] = _umn_test(
                f"done/O3/PES_{_stem}_umn_v1", _O2_O)
            # The deposit has no test of o3-1-3ap.
            if _identifier != "o3-1-3ap":
                OWN_GEOMETRIES[_identifier] = _umn_test(f"done/O3/{_stem}", _O2_O)
for _digit in (2, 4, 6):
    OWN_GEOMETRIES[f"no2-{_digit}ap-mb-pip-meg"] = _umn_test(
        f"done/NO2/NO2_{_digit}Ap_MB-PIP-MEG", "test geometry 1: O2 + N")
for _symmetry in ("Ap", "App"):
    for _identifier, _stem in (
        ("n2o-3{}-mb-pip-meg2", "N2O_3{}_MB-PIP-MEG2"),
        ("pes-n2o-3{}-umn-v1", "PES_N2O_3{}_umn_v1"),
        ("n2o-3{}-gpip", "n2o-3{}-gpip"),
    ):
        OWN_GEOMETRIES[_identifier.format(_symmetry.lower())] = _umn_test(
            f"done/N2O/{_stem.format(_symmetry)}", "test geometry 1: O + N2")
for _number in (5, 6, 7):
    OWN_GEOMETRIES[f"niheam{_number}"] = Table(
        f"src/NinR/niheam{_number}.tar", 2,
        "H at a threefold site of Ni(111) with three displaced Ni atoms",
        member=f"EAM{_number}/geom7", unit="bohr")
for _edition in ("f2h2s2", "f2h2sqsbde", "f2h2s2-2001", "f2h2sqsbde2001"):
    OWN_GEOMETRIES[_edition] = Internal(
        f"src/F2H2/{_edition}.f",
        "E(1.7445,1.7404,5.1440,9.0007,64.1361,180)=-1.307CM-1 IS "
        "THE ABSOLUTE MINIMUM OF THE POTENTIAL",
        "minimum of (HF)2 on the SQSBDE surface",
        _hydrogen_fluoride_dimer("HFHF" if "2001" in _edition else "FHFH"),
        unit="bohr")
for _edition in ("ih2rmc1d", "ih2rmc3d", "ih2rmc1d2001", "ih2rmc3d2001"):
    OWN_GEOMETRIES[_edition] = Internal(
        f"src/IH2/{_edition}.f", "DATA S / 1.6783D0, 1.2801D0/",
        "collinear saddle point of I + H2 on the RMC surface",
        ((0.0, 0.0, 0.0), (1.6783, 0.0, 0.0), (1.6783 + 1.2801, 0.0, 0.0)))
for _edition in ("so", "noso"):
    OWN_GEOMETRIES[f"ch4f-{_edition}"] = Table(
        f"src/CH4F/ch4f-{_edition}.tar", {"so": 113, "noso": 114}[_edition],
        _FLUORINE_SADDLE, member=f"ch4f-{_edition}.dat", unit="bohr")

# The deposit gives these geometries for another surface of the same system.
RELATED_GEOMETRIES: dict[str, Table | Internal] = {
    **{
        surface: _methane_saddle("ch5jg2008", (4, 0, 1, 2, 3, 5))
        for surface in (
            "ch52008", "ch5jg2", "ch5jg2001", "ch5jg2001x", "ch5jg2x",
            "ch5jgx", "ch5jj", "ch5jj2", "ch5jj2001",
        )
    },
    **{
        surface: _methane_saddle("ch5jg2008", (4, 1, 2, 3, 0, 5))
        for surface in ("ch5j1", "ch5j2")
    },
    "ch4t8": Table(
        "src/CH5/ch5jg2008.f", 51, "tetrahedral CH4 that the deposit "
        "lists for the Jordan-Gilbert CH5 surface", unit="bohr"),
    "ch4f2006": OWN_GEOMETRIES["ch4f-so"],
    "bjkkl": Internal(
        "src/F2H2/f2h2sqsbde.f",
        "E(1.7445,1.7404,5.1440,9.0007,64.1361,180)=-1.307CM-1 IS "
        "THE ABSOLUTE MINIMUM OF THE POTENTIAL",
        "minimum of (HF)2 on the SQSBDE surface",
        _hydrogen_fluoride_dimer("FHFH"), unit="bohr"),
    **{
        surface: OWN_GEOMETRIES["ih2rmc3d"]
        for surface in (
            "ih2eleps", "ih2eleps2001", "ih2elepsa", "ih2elepsa2001",
            "ih2raff", "ih2raff2001",
        )
    },
    "pes-n4-mb-pip-nn": OWN_GEOMETRIES["pes-n4-meg2"],
    "n3pes": OWN_GEOMETRIES["n3-4app-mb-pip-meg"],
    "o3-1-3ap": OWN_GEOMETRIES["pes-o3-1-3ap-umn-v1"],
    "o3-14-3ap-2022": OWN_GEOMETRIES["pes-o3-1-3ap-umn-v1"],
    "o3-14-3ap-2023": OWN_GEOMETRIES["pes-o3-1-3ap-umn-v1"],
    "o3-6-5ap-2023": OWN_GEOMETRIES["pes-o3-1-5ap-umn-v1"],
    "o3pes": OWN_GEOMETRIES["pes-o3-1-1ap-umn-v1"],
    "o4-triplet": OWN_GEOMETRIES["o4-triplet-v2"],
    **{
        f"no2-{digit}ap-pip-nn": OWN_GEOMETRIES[f"no2-{digit}ap-mb-pip-meg"]
        for digit in (2, 4, 6)
    },
    **{
        surface: Table(
            "src/NH3/NH3_2.tar.bz2", 1, "planar NH3",
            member="NH3.2state/test/geom.in", columns=(2, 5), unit="bohr")
        for surface in ("nh3code1", "nh3code2")
    },
    "phoh-aprp": Table(
        "src/C6H6O/C6H5OH_4.tar.bz2", 1, "planar phenol",
        member="C6H5OH.4state/test/geom.in", columns=(2, 5), unit="bohr"),
    "oh3": Table(
        "src/OH3/oh3pes.zip", 3, "van der Waals complex of OH and H2",
        member="OH3/test_singles/vdWg.xyz", order=(3, 0, 1, 2)),
}


def _formula(record: dict[str, Any]) -> str:
    system = SYSTEM_SOURCES.get(record["id"], (record["system"],))[0]
    return re.split(r" \(| A'", system)[0]


def electronic_state(record: dict[str, Any], vendor: Path) -> dict[str, Any]:
    """Give the charge and the spin with the words of the deposit."""
    surface, path = record["id"], record["path"]
    formula = _formula(record)
    result: dict[str, Any] = {}
    if surface in STATED_CHARGES:
        charge, quote = STATED_CHARGES[surface]
        _require_quote(vendor, path, quote)
        result["charge"] = {
            "value": charge, "source": "stated", "reference": f"{path}: {quote}"
        }
    elif formula in UNKNOWN_CHARGES:
        result["charge"] = {
            "value": None, "source": "unknown",
            "reference": UNKNOWN_CHARGES[formula],
        }
    else:
        if surface in SYSTEM_SOURCES:
            _, path, quote = SYSTEM_SOURCES[surface]
            _require_quote(vendor, path, quote)
        if not re.fullmatch(r"(?:[A-Z][a-z]?\d*(?:, |-)?|[mnR])+", formula):
            raise ValueError(f"{surface}: {formula!r} is not a neutral formula")
        result["charge"] = {
            "value": 0, "source": "formula",
            "reference": f"{path}: the system is {formula}, "
                         "without a sign or a stated charge",
        }
    if surface in MULTIPLICITIES:
        multiplicity, quote = MULTIPLICITIES[surface]
        path = QUOTE_FILES.get(surface, record["path"])
        _require_quote(vendor, path, quote)
        result["multiplicity"] = {
            "value": multiplicity, "reference": f"{path}: {quote}"
        }
    else:
        result["multiplicity"] = {"value": None, "reference": ""}
    return result


def reference_geometry(
    record: dict[str, Any], vendor: Path
) -> dict[str, Any] | None:
    """Give the geometry of the deposit in bohr and in the published order."""
    surface = record["id"]
    kind = "surface" if surface in OWN_GEOMETRIES else "system"
    geometry = OWN_GEOMETRIES.get(surface, RELATED_GEOMETRIES.get(surface))
    if geometry is None:
        return None
    scale = {"bohr": 1.0, "angstrom": 1.0 / BOHR_IN_ANGSTROM}[geometry.unit]
    values = geometry.coordinates(vendor, int(record["atom_count"]["value"]))
    return {
        "source": kind,
        "description": geometry.description,
        "reference": geometry.source,
        "coordinates_bohr": [value * scale for value in values],
    }


def c_tables(record: dict[str, Any]) -> str:
    """Give the C data that the library reads from the plugin."""
    state = record["electronic_state"]
    charge, multiplicity = state["charge"], state["multiplicity"]
    value = "POTLIBC_UNKNOWN_CHARGE" if charge["value"] is None else charge["value"]
    text = f"""\
#include "potlibc.h"

extern const potlibc_electronic_state potlib_plugin_electronic_state;
const potlibc_electronic_state potlib_plugin_electronic_state = {{
    .charge = {value},
    .charge_source = POTLIBC_CHARGE_{charge['source'].upper()},
    .charge_reference = {json.dumps(charge['reference'])},
    .multiplicity = {multiplicity['value'] or 0},
    .multiplicity_reference = {json.dumps(multiplicity['reference'])},
}};
"""
    geometry = record["reference_geometry"]
    if geometry is None:
        return text
    rows = "".join(
        f"    {value!r},\n" for value in geometry["coordinates_bohr"]
    )
    return text + f"""\

static const double reference_coordinates[] = {{
{rows}}};
extern const potlibc_reference_geometry potlib_plugin_reference_geometry;
const potlibc_reference_geometry potlib_plugin_reference_geometry = {{
    .source = POTLIBC_GEOMETRY_{geometry['source'].upper()},
    .coordinates = reference_coordinates,
    .description = {json.dumps(geometry['description'])},
    .reference = {json.dumps(geometry['reference'])},
}};
"""
