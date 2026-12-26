#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Inventory every Fortran source in the vendored PotLib 2023 archive."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
import tarfile
from collections import defaultdict
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))

from surface_facts import (  # noqa: E402
    diabatic_states,
    electronic_state,
    reference_geometry,
)

FORTRAN_SUFFIXES = {".f", ".F", ".f90", ".F90"}
EXPECTED_FILE_COUNT = 403
HEADER = re.compile(r"(?im)^[c*!][ \t]*([^:\n]+?)[ \t]*:[ \t]*(.*?)[ \t]*$")
DOI = re.compile(
    r"(?i)\b10\.\d{4,9}/[-._;()/:A-Z0-9]+"
)
ROUTINE = re.compile(
    r"(?i)^\s*(?:[a-z][\w*() ]+\s+)?"
    r"(subroutine|function|program|module)\s+([a-z_]\w*)\s*(?:\((.*)\))?\s*$"
)
ENTRY = re.compile(r"(?i)^\s*entry\s+([a-z_]\w*)\s*(?:\((.*)\))?\s*$")
USE = re.compile(
    r"(?im)^\s*use(?:\s*,[^:]+::)?\s+([a-z_]\w*)", re.IGNORECASE
)
INCLUDE = re.compile(r"(?im)^\s*include\s*[\"']([^\"']+)[\"']")
CALL = re.compile(r"(?i)\bcall\s+([a-z_]\w*)")
COMMON = re.compile(r"(?i)\bcommon\s*/\s*([a-z_]\w*)\s*/")
FILE_ARGUMENT = re.compile(r"(?i)\bfile\s*=\s*(['\"])(.*?)\1")
UNIT_ARGUMENT = re.compile(r"(?i)(?:\bunit\s*=\s*)?(\d+)")
READ = re.compile(r"(?i)\bread\s*\(\s*(?:unit\s*=\s*)?(\d+)")

KNOWN_HELPERS = {
    "C2H7/interface_c2h7pot5_mod.f90": "adapter_module",
    "C3H7NO/Full-PES/basis.f90": "helper_module",
    "C3H7NO/Full-PES/gradient.f90": "helper_module",
    "CH4/getpot_ch4t8.f90": "adapter",
    "done/FH2O/jcb3_xyz.f": "coordinate_helper",
}
KNOWN_CUSTOM_SURFACES = {
    "F2H2/bjkkl.f",
    "done/FH2O/soc-fh2o-nn.f",
}
ARCHIVED_SURFACES = {
    "NinR/nich4.f": ("NinR/nich4.tar", "METHANE/methane.f"),
    "NinR/niheam5.f": ("NinR/niheam5.tar", "EAM5/hni5.f"),
    "NinR/niheam6.f": ("NinR/niheam6.tar", "EAM6/hni6.f"),
    "NinR/niheam7.f": ("NinR/niheam7.tar", "EAM7/hni7.f"),
}
# The headers call the atom count variable, but the lattice in the archived
# fort.4 fixes how many atoms SURF takes: the gas atoms, and the three nickel
# atoms that the H/Ni potentials leave out of the lattice.
ARCHIVED_ATOMS = {
    "NinR/nich4.f": ["H", "H", "H", "H", "C"],
    "NinR/niheam5.f": ["H", "NI", "NI", "NI"],
    "NinR/niheam6.f": ["H", "NI", "NI", "NI"],
    "NinR/niheam7.f": ["H", "NI", "NI", "NI"],
}

# What a user of one surface must know and its deposited header does not say
_ETHANE_NOTE = (
    "The deposited source gives a reaction energy of -1.09 kcal/mol for H + C2H6 "
    "-> H2 + C2H5, between its own minima. The publication, J. Chem. Phys. 124, "
    "044315 (2006), gives -0.43 kcal/mol. The barrier agrees with it, at 11.45 "
    "kcal/mol. The difference comes from the published code: potlibc returns "
    "its values unchanged."
    " The two carbons have fixed roles: atom 5, with atoms 6 to 8, is the methyl "
    "group that reacts with atom 9. At the saddle point, trading it with the "
    "other methyl group changes the energy by 130 kcal/mol. The hydrogens within "
    "a methyl group can stand in any order there, and in strongly distorted "
    "shapes their order changes the energy by at most 0.07 kcal/mol."
)
_CH5J_NOTE = (
    "The energies and forces differ from those of the deposited file when the "
    "mean distance of the four methane hydrogens, atoms 2, 3, 4 and 6, from "
    "carbon is between 3.019 and 3.119 bohr. The methane angle goes over to 90 "
    "degrees there. The deposit computes the coefficients of that switch from F "
    "and sets F to PI/2 three lines later. Its energy then depends on what was in "
    "memory, jumps at 3.019 bohr, and is 0.27 hartree too high at 3.04 bohr when "
    "gfortran compiles it. potlibc sets F first, and the energy and the forces "
    "are smooth there. They also differ for some orders of the hydrogens. The "
    "out-of-plane term of the deposit is right only when atoms 2, 3 and 4 have "
    "one handedness and when the hydrogen farthest from carbon is atom 6. The "
    "other hand is 0.93 kcal/mol too high at the H + CH4 saddle point, and the "
    "reactants with the incoming hydrogen as atom 1 are 5.9 kcal/mol too high. "
    "potlibc puts the hydrogens in order for that term, with the handedness test "
    "of ch5jg2001. Where carbon crosses the plane of atoms 2, 3 and 4, the energy "
    "is continuous and the force on carbon jumps by up to 0.012 hartree/bohr. "
    "Exactly in the plane no force exists, and potlibc returns "
    "POTLIBC_ERROR_NONFINITE_RESULT for one. "
    "Past that plane the energy is lower than in the deposit, by up to 2.4 "
    "kcal/mol with carbon at most 0.3 bohr past it, and by up to 9 farther past "
    "it, for shapes less than 60 kcal/mol above CH4 + H. As in the deposit, "
    "the energy jumps where atoms 1 and 6 are equally far from carbon: by up to "
    "12 kcal/mol at 2.8 to 3.5 bohr, 9 at 3.5 to 5 bohr and 0.3 at 5 to 8 bohr. "
    "The deposit returns one of the two energies there, and potlibc returns "
    "POTLIBC_ERROR_DISCONTINUOUS. The same holds for any two hydrogens that are "
    "the farthest from carbon. "
    "Atom 1 is the hydrogen that forms H-H with atom 6, as the source states. "
    "With another methane hydrogen in its place the energy rises by 0.64 kcal/mol "
    "at the saddle point and by 8.9 kcal/mol in the products."
)
_EACH_HAND_NOTE = (
    "The deposit tests the handedness of one group of three methane hydrogens, "
    "and its energy jumps where carbon passes through the plane of that group: by "
    "0.6 kcal/mol with H2 straight above CH3, up to 3 for other places of H2, and "
    "up to 11 at a straight H-C-H angle, for shapes less than 100 kcal/mol above "
    "CH4 + H. potlibc tests each of the four groups, as ch4o98-2001 does, and the "
    "energy is continuous. It is that of the deposit while carbon is inside the "
    "four hydrogens. Past the plane of three of them it differs, by up to 4 "
    "kcal/mol for shapes less than 20 kcal/mol above CH4 + H and by up to 14 for "
    "shapes less than 100 above. The force on carbon still jumps at the plane, by "
    "up to 0.017 hartree/bohr. Exactly in the plane no force exists, and potlibc "
    "returns POTLIBC_ERROR_NONFINITE_RESULT for one."
)
_ORDER_BUG = (
    "The authors state in the file that it contains a bug related to the ordering "
    "of the H atoms and that a corrected version replaced it on 9/8/2011."
)


def _hand_note(first: int, center: int, origin: str = _ORDER_BUG) -> str:
    a, b, d = first, first + 1, first + 2
    return (
        f"The energy depends on the order of the methane hydrogens. {origin} "
        "potlibc returns the values of the deposit. Trading two of these hydrogens "
        "changes the energy by 0.5 kcal/mol in the reactants, 2.3 at the saddle "
        "point and 3.2 in the products. The order is right when (a - C) . "
        f"[(b - C) x (d - C)] is positive, with a, b and d the atoms {a}, {b} and "
        f"{d}, and C the carbon, atom {center}. ch5jg2001 sets the order itself."
    )


_ATTACKING_HYDROGEN_NOTE = (
    "The three hydrogens of NH3 are atoms 1, 3 and 4, and any order of them gives "
    "the same energy. The last hydrogen, atom {atom}, has its own role: {role}. "
    "Trading it with a hydrogen of NH3 changes the energy by tens to hundreds of "
    "kcal/mol, so the products are NH2 + {product} with the reacting hydrogen "
    "among the atoms 1, 3 and 4."
)
_ATTACKING_H_NOTE = _ATTACKING_HYDROGEN_NOTE.format(
    atom=5, role="it attacks NH3", product="H2"
)
_CENTERED_OXYGEN_NOTE = (
    "The surface has a cusp where oxygen is halfway between the two hydrogens "
    "on the H-O-H line. The force on oxygen changes sign there without passing "
    "through zero, with 0.12 hartree/bohr on either side for O-H distances of "
    "2.1 bohr. oh2m3a removes the cusp with one more parameter."
)
_METHANE_HAND_NOTE = (
    "The energy is the same for every order of the methane hydrogens. The "
    "deposited file gives two energies, one for each hand of that order, 3.57 "
    "kcal/mol apart near the saddle point. potlibc uses the handedness test of "
    "ch4o98-2001. The energies differ from those of the deposited file for the "
    "other hand, and where carbon has passed through the plane of three "
    "hydrogens. In that plane the force on carbon jumps by up to 0.02 "
    "hartree/bohr while the fourth hydrogen leaves, as in ch4o98-2001."
    " The Morse term between carbon and oxygen uses the C-H length r0ch, 1.094 "
    "angstrom, although the source also sets a C-O length r0cb of 2.136 angstrom. "
    "potlibc keeps r0ch. That the authors fitted with it is inferred, because the "
    "supporting information of the 1998 paper was not available: r0ch gives a "
    "barrier of 12.9 kcal/mol, close to the 13.0 of ch4o98-2001, and r0cb would "
    "give 38."
)
_METHANE_HAND_FLUORINE_NOTE = (
    "The energy is the same for every order of the methane hydrogens. The "
    "deposited file gives two energies, one for each hand of that order, up to "
    "0.12 kcal/mol apart on the product side. potlibc uses the handedness test "
    "of ch4o98-2001. The energies differ from those of the deposited file for "
    "the other hand, and where carbon has passed through the plane of three "
    "hydrogens. In that plane the force on carbon jumps by up to 0.003 "
    "hartree/bohr."
    " The Morse term between carbon and fluorine uses the C-H length r0ch, 1.094 "
    "angstrom, although the parameter file also gives a C-F length r0cb of 1.320 "
    "angstrom. potlibc keeps r0ch, because only r0ch gives the published saddle "
    "point. The surface is published in C. Rangel, M. Navarrete and J. "
    "Espinosa-Garcia, J. Phys. Chem. A 109, 1441 (2005), "
    "doi:10.1021/jp044765v. The paper of 1996 that the header cites is about "
    "H + CH4."
)
_DIABATIC_ION_NOTE = (
    "potlibc returns the energy of the ground state: the lowest eigenvalue of "
    "the 3x3 diabatic matrix, with zero at H2 and H+ far apart. The deposited "
    "file gives only the elements of that matrix, which NSURF selects in the "
    "order U11, U12, U22, U13, U23 and U33. The elements depend on the "
    "order of the three hydrogens, and the ground state does not. {crossing}"
)
_KBNN_NOTE = _DIABATIC_ION_NOTE.format(
    crossing="The two lowest states meet at equilateral shapes with a side "
    "below 0.676 bohr, more than 0.85 hartree above the zero. The energy has "
    "a kink there and no gradient, and potlibc returns "
    "POTLIBC_ERROR_NONFINITE_RESULT."
)
_UNO_NOTE = _DIABATIC_ION_NOTE.format(
    crossing="The ground state meets no other state at equilateral shapes "
    "with a side from 0.4 to 30 bohr."
)
_FIRST_BOND_NOTE = (
    "The hydrogens are not equivalent. The Sato parameter of both H-F pairs "
    "uses the distance from F to the first hydrogen. Trading the hydrogens "
    "changes the energy by up to 1.8 kcal/mol for shapes less than 60 kcal/mol "
    "above the lowest energy. fh2n5 has no such change."
)
_RESTRAINED_NOTE = (
    "The oxygen atoms are not equivalent. The fit restrains the neural network "
    "to be nearly the same for each order of the atoms, but does not enforce "
    "it. Trading two atoms changes the ground-state energy by up to "
    "{change} kcal/mol for shapes less than 60 kcal/mol above O2 + O."
)
_STATES_MEET = (
    " The two states meet {where}. The energy has a kink there and no gradient, "
    "and potlibc returns POTLIBC_ERROR_NONFINITE_RESULT."
)
_SODIUM_MEETS = _STATES_MEET.format(
    where="at shapes with both hydrogens at the same distance from Na"
)
_MODEL_MEETS = _STATES_MEET.format(
    where="along a line of bent shapes, by design of this model"
)


def _two_state_notes() -> dict[str, str]:
    """Say what a surface with a 2x2 diabatic matrix returns.

    Each row has the files, the height of U11 above the ground state in hartree
    at the products, and what else there is to know.
    """
    # NSURF 4, or NFLAG(4) = 1 in the 2001 editions, selects the ground state.
    own_state = {
        "LiFH/LiFHd.f", "NaH2/nah26_der.f", "NaH2/nah2_7l.f", "NaH2/nah2_7ld.f",
        "NaH2/nah2_7s.f", "NaH2/nah2_7sd.f", "NaH2/nah2_7l2001.f",
        "NaH2/nah2_7s2001.f",
    }
    rows = (
        (("LiFH/LiFHJ.f", "LiFH/LiFHJS.f"), "0.228", ""),
        (("LiFH/LiFHd.f",), "0.222", ""),
        (("NaFH/nafh1v.f", "NaFH/nafh1v2001.f"), "0.097", ""),
        (("NaFH/nafh2d.f",), "0.212", ""),
        (("NaFH/nafh2v.f",), "0.194", ""),
        (("NaH2/nah25f.f", "NaH2/nah25f2001.f"), "0.08", _SODIUM_MEETS),
        (("NaH2/nah25g.f", "NaH2/nah25g2001.f"), "0.088", _SODIUM_MEETS),
        (("NaH2/nah26_der.f",), "0.078", _SODIUM_MEETS),
        (
            tuple(
                f"NaH2/nah2_7{name}.f"
                for name in ("l", "ld", "l2001", "s", "sd", "s2001")
            ),
            "0.088",
            _SODIUM_MEETS,
        ),
        (
            tuple(f"MCH/MCH_{name}.f" for name in ("SB", "SL", "TL", "WB", "WL")),
            "0.212",
            _MODEL_MEETS,
        ),
        (tuple(f"MXH/MXH_{name}.f" for name in ("SBd", "SLd", "WLd")), "0.212", ""),
    )
    notes = {}
    for paths, height, crossing in rows:
        for path in paths:
            common = path.endswith("2001.f")
            selected = "ENGYGS, ENGYIJ(1) and ENGYES(1)" if common else "NSURF 1, 2 and 3"
            note = (
                "potlibc returns the energy of the ground state: the lowest "
                "eigenvalue of the 2x2 diabatic matrix. The deposited file gives "
                f"its elements U11, U12 and U22 as {selected}. U11 describes the "
                f"reactants. At the products it lies {height} hartree above the "
                "ground state."
            )
            if path in own_state:
                choice = "NFLAG(4) = 1" if common else "NSURF 4"
                note += f" The file gives the same ground state for {choice}."
            notes[path] = note + crossing
    notes["YRH/yrh_der.f"] = (
        "potlibc returns the energy of the ground state: the lowest eigenvalue "
        "of the 2x2 diabatic matrix. The deposited file gives its elements U11, "
        "U12 and U22 as NSURF 1, 2 and 3. U11 is the ground state in the "
        "reactants and the products, and the states mix in between."
    )
    for path in ("BrH2/brh2secd.f", "BrH2/brh2so.f", "BrH2/brh2so2001.f"):
        notes[path] = (
            "potlibc returns the energy of the ground state with spin-orbit "
            "coupling: the lowest eigenvalue of a 2x2 matrix. The deposited file "
            "gives its elements U11, U12 and U22. The energy is zero with Br far "
            "from H2, as the source states, and U11 is 0.0056 hartree there. "
            "brh2sec has the surface without spin-orbit coupling."
        )
    return notes


SURFACE_NOTES = {
    **_two_state_notes(),
    "C2H6F/C2H6F-rev2019.f": (
        "The C-H-F bend uses only the carbon and the hydrogen nearest to F. "
        "Where F is equally far from both carbons, the energy jumps, by up to "
        "2.5 kcal/mol for shapes less than 60 kcal/mol above C2H6 + F, and "
        "potlibc returns "
        "POTLIBC_ERROR_DISCONTINUOUS. Where F is equally far from its two "
        "nearest hydrogens, the energy jumps if their C-H-F bends differ, with "
        "the same error. If they are the same, only the force jumps, and "
        "potlibc returns POTLIBC_ERROR_NONFINITE_RESULT for it."
    ),
    "FH2/fh2n5b.f": _FIRST_BOND_NOTE,
    "FH2/fh2n5b2001.f": _FIRST_BOND_NOTE,
    "done/O3/O3_14_3Ap_2022.f90": _RESTRAINED_NOTE.format(change="2.9"),
    "done/O3/O3_14_3Ap_2023.f90": _RESTRAINED_NOTE.format(change="4.5"),
    "done/O3/O3_6_5Ap_2023.f90": _RESTRAINED_NOTE.format(change="4.9"),
    "C2H7/c2h7.f": _ETHANE_NOTE,
    "C2H7/c2h7pot5.f": _ETHANE_NOTE,
    "CH4F/ch4f-noso.f": _METHANE_HAND_FLUORINE_NOTE,
    "CH4F/ch4f-so.f": _METHANE_HAND_FLUORINE_NOTE,
    "CH4O/ch4o95-2001.f": _METHANE_HAND_NOTE,
    "CH4O/ch4o98.f": _METHANE_HAND_NOTE,
    "CH5/ch5j1.f": _CH5J_NOTE,
    "CH5/ch5j2.f": _CH5J_NOTE,
    "CH5/ch5jg2008.f": (
        "The energies and forces differ from those of the deposited file. Its "
        "reorder of 9/8/2011 tests hydrogens 3, 4 and 5 for the handedness of "
        "methane, but this file numbers carbon first, so it has to test 2, 3 "
        "and 4. The deposited test picks the wrong hand of every methane. At the "
        "saddle point of the header that raises the energy by 2.32 kcal/mol "
        "and leaves a force of 9e-3 hartree/bohr. With the corrected test the "
        "surface agrees with ch5jg2001. " + _EACH_HAND_NOTE
    ),
    "CH5/ch5jg2.f": _EACH_HAND_NOTE,
    "CH5/ch5jg2001.f": _EACH_HAND_NOTE,
    "CH5/ch5jg2001X.f": _hand_note(3, 2),
    "CH5/ch5jg2X.f": _hand_note(3, 2),
    "CH5/ch5jgX.f": _hand_note(3, 2, (
        "The database dropped the file on 9/8/2011 as identical to ch5jg2001, "
        "which was corrected on the same day, and this copy was not."
    )),
    "CH5/ch5jg2008X.f": _hand_note(2, 1),
    "NH4/nh4.f": _ATTACKING_H_NOTE,
    "NH4/nh42001.f": _ATTACKING_H_NOTE,
    "NH4/nh42009.f": _ATTACKING_H_NOTE,
    "NH3OH/nh3oh-2013.f": _ATTACKING_HYDROGEN_NOTE.format(
        atom=6, role="it belongs to OH", product="H2O"
    ),
    "OH2/oh2dim.f": (
        "The energy is zero with O far from H2, as the source states and as in "
        "oh2dim2001. The deposited file does not do that when it is compiled "
        "unchanged: the date stamp of line 435 starts in column 72, so the "
        "compiler reads VSP as VSP1, which is never set. Its energies are then "
        "lower by the H2 well depth, 109.489 kcal/mol, except where both bonds "
        "are longer than 2.2 Angstrom. The forces are the same."
    ),
    "done/FH2O/soc-fh2o-nn.f": (
        "The energy of the deposit has small steps. Its spin-orbit term takes a "
        "torsion that is undefined where H-O-H is straight, where F is in line "
        "with one H and the centre of mass of O and the other H, and near the "
        "products where O-H or H-F is in line with the centres of mass of both. "
        "An arbitrarily small bend there changes the energy by up to 3.4e-4 "
        "hartree. potlibc returns no energy at such a shape but "
        "POTLIBC_ERROR_DISCONTINUOUS. Where the two H-F distances are equal the "
        "energy can change by up to 4e-5 hartree, because the term treats the "
        "closer hydrogen differently. potlibc returns the same error there if the "
        "energies of both sides differ, and a force only where both sides give "
        "the same. Trading the hydrogens changes the energy by up to 1e-4 hartree."
    ),
    "OH2/oh2m3n.f": _CENTERED_OXYGEN_NOTE,
    "OH2/oh2m3n2001.f": _CENTERED_OXYGEN_NOTE,
    "OH2/oh2sl.f": (
        "When H-H is longer than 37.8 bohr, the deposit cuts the energy to "
        "eight decimals. That energy has no derivative, so potlibc returns it "
        "uncut."
    ),
    "OH2/oh2sl2001.f": (
        "When O-H1 or H-H is longer than 30 bohr, the deposit converts the "
        "distances from bohr to angstrom again in each pass of its numerical "
        "derivative, and returns the energy of a much smaller triangle. "
        "potlibc converts them once, so it agrees with oh2sl, which holds the "
        "same surface. It also returns the energy uncut, as for oh2sl."
    ),
    "H3plus/h3plusKBNN.f": _KBNN_NOTE,
    "H3plus/h3plusKBNNd.f": _KBNN_NOTE,
    "H3plus/h3plusUNO.f": _UNO_NOTE,
    "H3plus/h3plusUNOd.f": _UNO_NOTE,
    "NinR/nich4.f": (
        "The energy jumps when carbon crosses z = 0, the plane of the top "
        "nickel layer. The bend term uses a surface point at z = 0 above or "
        "below carbon, and its angle changes from t to 180 - t degrees there. "
        "With carbon at z = 0 the deposited file gives NaN and potlibc returns "
        "POTLIBC_ERROR_DISCONTINUOUS. Where this term has no weight, as in "
        "compact CH4 far from the metal, both return an energy. The deposited "
        "energy also depends on the order of the hydrogens, by 0.83 kcal/mol at "
        "the authors' along-surface saddle point. potlibc gives the bend term "
        "the right hand in any order, which lowers intact CH4 by 0.01 kcal/mol "
        "far from the metal and by 0.04 kcal/mol adsorbed. The deposited energy "
        "of free CH4 also has steps of 9.9 kcal/mol with carbon 16.7 and 18.7 "
        "bohr above the nickel. DISTA gives an atom a distance of 200 bohr from "
        "the surface when its electron density is zero, and 20 bohr when it is "
        "tiny. potlibc replaces these six constants, R(MAPB2(KC,1)) to "
        "R(MAPB2(KC,5)) = 200.0, by 20.0, which removes the steps."
    ),
    "H3Cl/H3Cl-package-mass-independent/pes-H3Cl.f": (
        "With H-Cl-H-H on a line and the centers of the H-H and H-Cl molecules "
        "close to each other, the long-range term of the deposited code makes "
        "the energy change in steps of up to 0.035 hartree."
    ),
}

ATOMIC_NUMBERS = {
    "H": 1, "HE": 2, "LI": 3, "BE": 4, "B": 5, "C": 6, "N": 7, "O": 8,
    "F": 9, "NE": 10, "NA": 11, "MG": 12, "AL": 13, "SI": 14, "P": 15,
    "S": 16, "CL": 17, "AR": 18, "K": 19, "CA": 20, "SC": 21, "TI": 22,
    "V": 23, "CR": 24, "MN": 25, "FE": 26, "CO": 27, "NI": 28, "CU": 29,
    "ZN": 30, "GA": 31, "GE": 32, "AS": 33, "SE": 34, "BR": 35, "KR": 36,
    "RB": 37, "SR": 38, "Y": 39, "ZR": 40, "NB": 41, "MO": 42, "TC": 43,
    "RU": 44, "RH": 45, "PD": 46, "AG": 47, "CD": 48, "IN": 49, "SN": 50,
    "SB": 51, "TE": 52, "I": 53, "XE": 54, "CS": 55, "BA": 56, "LA": 57,
    "CE": 58, "PR": 59, "ND": 60, "PM": 61, "SM": 62, "EU": 63, "GD": 64,
    "TB": 65, "DY": 66, "HO": 67, "ER": 68, "TM": 69, "YB": 70, "LU": 71,
    "HF": 72, "TA": 73, "W": 74, "RE": 75, "OS": 76, "IR": 77, "PT": 78,
    "AU": 79, "HG": 80, "TL": 81, "PB": 82, "BI": 83, "PO": 84, "AT": 85,
    "RN": 86,
}
ATOM_ORDER_CORRECTIONS = {
    "LiFH/LiFHJ.f": ["LI", "H", "F"],
    "LiFH/LiFHJS.f": ["LI", "H", "F"],
    "LiFH/LiFHd.f": ["LI", "H", "F"],
    "NaFH/nafh1v.f": ["NA", "H", "F"],
    "NaFH/nafh2d.f": ["NA", "H", "F"],
    "NaFH/nafh2v.f": ["NA", "H", "F"],
    # The sketch of the molecule in the source gives C1 H2 H3 H4 C5 H6-H9.
    "C2H7/c2h7.f": ["C", "H", "H", "H", "C", "H", "H", "H", "H"],
    "C6H5SH/phsh_aprp.f90": ["C"] * 6 + ["S"] + ["H"] * 6,
    "C6H6O/phoh_aprp.f": ["C"] * 6 + ["O"] + ["H"] * 6,
    "CH3NH2/CH3NH2.f": ["H", "H", "N", "C", "H", "H", "H"],
    "CH4CN/ch4cn-2016.f": ["H", "C", "H", "H", "H", "C", "N"],
    "CH5/ch5j1.f": ["H", "H", "H", "H", "C", "H"],
    "CH5/ch5j2.f": ["H", "H", "H", "H", "C", "H"],
    "ClNH3/clnh3-2012.f": ["H", "N", "H", "H", "CL"],
    "GeH4OH/geh4oh-2014.f": ["H", "GE", "H", "H", "H", "O", "H"],
    "NH3CN/nh3cn.f": ["H", "N", "H", "H", "C", "N"],
    "NH3OH/nh3oh-2013.f": ["H", "N", "H", "H", "O", "H"],
    "SiH4Cl/sih4cl.f": ["H", "SI", "H", "H", "H", "CL"],
    # Deposits without a header. The sketch in c2h7pot5.f and the readme files
    # give the order.
    "C2H7/c2h7pot5.f": ["C", "H", "H", "H", "C", "H", "H", "H", "H"],
    "C3H7NO/Full-PES/pes_shell.f90": [
        "H", "H", "H", "C", "N", "H", "O", "C", "C", "H", "H", "H",
    ],
    "H3Cl/H3Cl-package-mass-independent/pes-H3Cl.f": ["H", "H", "H", "CL"],
    "done/FH2O/fh2o-pipnn.f": ["H", "H", "F", "O"],
    "done/FH2O/soc-fh2o-nn.f": ["H", "H", "F", "O"],
    "done/HO3/ho3_pes/ho3_pes.f": ["H", "O", "O", "O"],
    "done/O2H3/pip-nn-pes-OH+H2O/h3o2-pipnn.f": ["H", "H", "H", "O", "O"],
    # Two HF molecules, each with its atoms together. The POTLIB-2001 versions
    # take H first. The 4-1S versions take internal coordinates, and the
    # generated adapter measures both bond vectors from F to H.
    "F2H2/f2h2s2-2001.f": ["H", "F", "H", "F"],
    "F2H2/f2h2sqsbde2001.f": ["H", "F", "H", "F"],
    "F2H2/f2h2s2.f": ["F", "H", "F", "H"],
    "F2H2/f2h2sqsbde.f": ["F", "H", "F", "H"],
    "F2H2/bjkkl.f": ["F", "H", "F", "H"],
    "H2O2/h2o2.f": ["H", "O", "O", "H"],
    # PREPOT labels the bonds R(1), R(2) and R(3) with these atoms, although
    # the formula in the header puts the two equal atoms first.
    "Cl2H/hcl2lep.f": ["H", "CL", "CL"],
    "F2H/hf2eleps.f": ["H", "F", "F"],
    "I2H/ihielepsa.f": ["I", "H", "I"],
    "I2H/ihielepsb.f": ["I", "H", "I"],
}
# X(1)-X(3) is a hydrogen atom and X(4)-X(6) the central atom. ch5jg2008.f and
# ch5jg2008X.f are not here: they number carbon first, although their INDEXES
# array still has the older order.
ATOM_ORDER_CORRECTIONS.update({
    path: ["H", center, "H", "H", "H", *rest]
    for center, rest, paths in [
        ("C", ["BR"], ["CH4Br/ch4br.f"]),
        ("C", ["CL"], [
            "CH4Cl/ch4cl.f", "CH4Cl/ch4cl2001.f", "CH4Cl/ch4cl2005.f",
        ]),
        ("C", ["F"], [
            "CH4F/ch4f-noso.f", "CH4F/ch4f-so.f", "CH4F/ch4f2006.f",
        ]),
        ("C", ["O"], [
            "CH4O/ch4o-2014.f", "CH4O/ch4o00.f", "CH4O/ch4o01-2001.f",
            "CH4O/ch4o95-2001.f", "CH4O/ch4o98-2001.f", "CH4O/ch4o98.f",
        ]),
        ("C", ["O", "H"], [
            "CH4OH/ch4oh.f", "CH4OH/ch4oh2001.f", "CH4OH/ch4oh2014.f",
        ]),
        ("C", ["H"], [
            "CH5/ch52008.f", "CH5/ch5jg2.f", "CH5/ch5jg2001.f",
            "CH5/ch5jg2001X.f", "CH5/ch5jg2X.f", "CH5/ch5jgX.f",
            "CH5/ch5jj.f", "CH5/ch5jj2.f", "CH5/ch5jj2001.f",
        ]),
        ("GE", ["H"], ["GeH5/geh5-2001.f", "GeH5/geh5.f"]),
        ("N", [], ["NH4/nh4.f", "NH4/nh42001.f", "NH4/nh42009.f"]),
        ("SI", ["H"], [
            "SiH5/sih5-1-2001.f", "SiH5/sih5-2-2001.f", "SiH5/sih5-2.f",
        ]),
    ]
    for path in paths
})
# Atoms 1-6 are the ring, S is atom 12 and the methyl carbon is atom 13.
ATOM_ORDER_CORRECTIONS.update({
    f"C7H8S/phsch3_{name}.f90":
        ["C"] * 6 + ["H"] * 5 + ["S", "C"] + ["H"] * 3
    for name in [
        "aprp", "Ia", "II", "III", "S-1.8", "S-2.0", "S-2.2", "S-2.5",
    ]
})
# The sources draw O1--O2 and N3--N4, O1--O2 and N3, or O1 and N2--N3.
ATOM_ORDER_CORRECTIONS.update({
    f"done/{path}": symbols
    for symbols, paths in [
        (["O", "O", "N", "N"], [
            "N2O2/N2O2_3A_MB-PIP-MEG2.f90",
            "N2O2/PES_N2O2_triplet_umn_v1.f90",
        ]),
        (["O", "O", "N"], [
            f"NO2/NO2_{state}{version}"
            for state in ("2Ap", "4Ap", "6Ap")
            for version in ("_MB-PIP-MEG.f90", "_PIP-NN/no2-pipnn.f")
        ]),
        (["O", "N", "N"], [
            "N2O/N2O_3Ap_MB-PIP-MEG2.f90",
            "N2O/N2O_3App_MB-PIP-MEG2.f90",
            "N2O/PES_N2O_3Ap_umn_v1.f90",
            "N2O/PES_N2O_3App_umn_v1.f90",
            "N2O/n2o-3Ap-gpip.f",
            "N2O/n2o-3App-gpip.f",
        ]),
    ]
    for path in paths
})
ATOM_ORDER_SOURCES = {
    "F2H2/f2h2s2-2001.f": "indexes",
    "F2H2/f2h2sqsbde2001.f": "indexes",
    "F2H2/f2h2s2.f": "adapter",
    "F2H2/f2h2sqsbde.f": "adapter",
    "F2H2/bjkkl.f": "adapter",
}
# The generated adapters evaluate these variable-size surfaces with a repeated
# list of elements, although the sources can also take other combinations.
VARIABLE_ELEMENTS = {
    "AlmHn/vbo-beta1.f": ["AL"],
    "AlmHn/vbo2-beta1.f": ["AL"],
    "SiOH/SiOH.f": ["SI", "O", "H"],
}
KREEVOY = "doi:10.1515/zna-1989-0511"
FARADAY = "Faraday Discuss. 127, 1 (2004)"


def _pseudo(
    label: str, kind: str, description: str, mass: float | None = None,
    mass_source: str = "not stated", reference: str = "",
) -> dict[str, Any]:
    return {
        "label": label, "kind": kind, "description": description,
        "mass": mass, "mass_source": mass_source, "reference": reference,
    }


def _hydride_transfer(mass_source: str) -> list[dict[str, Any] | str]:
    return [
        _pseudo("A*", "group", "acceptor group", 15.0, mass_source, KREEVOY),
        "H",
        _pseudo("C*", "group", "methyl donor", 15.0, mass_source, KREEVOY),
    ]


# Atoms that are not one element, in the order of R(1), R(2) and R(3) in each
# source. The label is the letter that the source uses with a star, because a
# bare C or Y would read as an element. No deposited file gives a mass. The
# headers of chc, chc5m0, chc6m0 and chc7m10 call these surfaces unpublished, so
# their mass follows from the published members of the family.
PSEUDO_ATOMS: dict[str, list[dict[str, Any] | str]] = {
    **{
        f"ALC/{name}.f": _hydride_transfer("stated")
        for name in (
            "chc7m0", "chc7m1", "chc7m4", "chc7m5", "chc7m7", "chc7p2",
            "chc7p3", "chc7p5",
        )
    },
    **{
        f"ALC/{name}.f": _hydride_transfer("inferred")
        for name in ("chc", "chc5m0", "chc6m0", "chc7m10")
    },
    **{
        f"MXH/MXH_{name}.f": [
            _pseudo("M*", "model", "model metal atom", 6.04695, "stated", FARADAY),
            "H",
            _pseudo("X*", "model", "model atom", 2.01565, "stated", FARADAY),
        ]
        for name in ("SBd", "SLd", "WLd")
    },
    **{
        f"MCH/MCH_{name}.f": [
            _pseudo("M*", "model", "model metal atom"),
            "H",
            _pseudo("X*", "model", "model atom"),
        ]
        for name in ("SB", "SL", "TL", "WB", "WL")
    },
    "YRH/yrh_der.f": [
        _pseudo("Y*", "model", "model metal atom", 10.0, "stated", FARADAY),
        _pseudo("R*", "model", "model atom", 6.0, "stated", FARADAY),
        "H",
    ],
}
COORDINATE_CORRECTIONS = {
    "F2H/hf2jotii.f": (
        "R(1) = R(H-F) R(2) = R(F-F') R(3) = R(H-F')"
    ),
    "I2H/hi2kka.f": (
        "R(1) = R(I-H) R(2) = R(H-I') R(3) = R(I-I')"
    ),
    "NaFH/nafh2d.f": (
        "R(1) = R(Na-H) R(2) = R(H-F) R(3) = R(Na-F)"
    ),
    "NaFH/nafh2v.f": (
        "R(1) = R(Na-H) R(2) = R(H-F) R(3) = R(Na-F)"
    ),
}
COORDINATE_CORRECTIONS.update({
    path: "R(1) = R(F-H) R(2) = R(H-H') R(3) = R(F-H')"
    for path in [
        "FH2/fh25av.f",
        "FH2/fh26sec.f",
        "FH2/fh2n5.f",
        "FH2/fh2n5a.f",
        "FH2/fh2n5b.f",
        "FH2/fh2n5z.f",
    ]
})
COORDINATE_CORRECTIONS.update({
    path: "R(1) = R(1H-2H) R(2) = R(2H-3H) R(3) = R(1H-3H)"
    for path in [
        "H3/a2.f",
        "H3/a3.f",
        "H3/a4.f",
        "H3/cci.f",
        "H3/h3_bh.f",
        "H3/h3bkmp.f",
        "H3/h3bkmp3.f",
        "H3/h3lsth.f",
        "H3/h3pk2.f",
        "H3/h3tk.f",
        "H3plus/h3plusKBNN.f",
        "H3plus/h3plusKBNNd.f",
        "H3plus/h3plusUNO.f",
        "H3plus/h3plusUNOd.f",
    ]
})
COORDINATE_CORRECTIONS.update({
    path: "R(1) = R(I-H) R(2) = R(H-H') R(3) = R(I-H')"
    for path in [
        "IH2/ih2raff.f",
        "IH2/ih2rmc1d.f",
        "IH2/ih2rmc3d.f",
    ]
})
COORDINATE_CORRECTIONS.update({
    path: "R(1) = R(Na-H) R(2) = R(H-H') R(3) = R(Na-H')"
    for path in ["NaH2/nah25f.f", "NaH2/nah25g.f"]
})
COORDINATE_CORRECTIONS["O2H/ho2mb.f"] = (
    "R(1) = R(H-O) R(2) = R(O-O') R(3) = R(H-O')"
)
COORDINATE_CORRECTIONS.update({
    path: "R(1) = R(O-H) R(2) = R(H-H') R(3) = R(O-H')"
    for path in ["OH2/oh2pol.f", "OH2/oh2sl.f"]
})


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_source(path: Path) -> str:
    return path.read_bytes().decode("latin-1")


def header_fields(text: str) -> dict[str, str]:
    """Return normalized PotLib header fields from the beginning of a file.

    Some files hold a second header for a helper routine, so the first value of
    a field describes the surface.
    """
    fields: dict[str, str] = {}
    for key, value in HEADER.findall(text[:16000]):
        key = " ".join(key.lower().split())
        value = " ".join(value.split())
        if value:
            fields.setdefault(key, value)
    return fields


def header_block(text: str, names: tuple[str, ...]) -> str:
    """Return a normalized, possibly multiline field from a PotLib header."""
    wanted = {name.lower() for name in names}
    values: list[str] = []
    active = False
    for raw in text[:16000].splitlines():
        if not raw or raw[0] not in "cC*!":
            if active and raw.strip():
                break
            continue
        body = raw[1:]
        line = body.strip()
        match = re.match(r"([^:]+?)\s*:+\s*(.*)$", line)
        if match and len(body) - len(body.lstrip()) <= 4:
            key = " ".join(match.group(1).lower().split())
            active = key in wanted
            if active and match.group(2).strip():
                values.append(match.group(2).strip())
            continue
        if active:
            if not line:
                active = False
            else:
                values.append(line)
    return " ".join(" ".join(values).split())


def _deduplicate_text(value: str) -> str:
    words = value.split()
    midpoint = len(words) // 2
    if len(words) % 2 == 0 and words[:midpoint] == words[midpoint:]:
        return " ".join(words[:midpoint])
    return value


def surface_documentation(
    text: str, fields: dict[str, str], source_path: str
) -> dict[str, Any]:
    """Extract the deposited descriptive metadata without interpreting it."""
    reference_parts = [
        header_block(text, ("reference", "references", "ref")),
        header_block(text, ("cross reference",)),
    ]
    reference = "; ".join(part for part in reference_parts if part)
    dois = sorted(
        {
            match.group(0).rstrip(".,;)")
            for match in DOI.finditer(text[:16000])
        }
    )
    coordinates = COORDINATE_CORRECTIONS.get(
        source_path,
        header_block(
            text,
            (
                "coordinates",
                "coordinates - distances",
                "coord",
                "input coordinate matrix",
                "the coordinates are defined as follows",
            ),
        ),
    )
    documentation = {
        "formula": fields.get("system", ""),
        "coordinates": _deduplicate_text(coordinates),
        "reference": reference,
        "dois": dois,
    }
    if source_path in SURFACE_NOTES:
        documentation["note"] = SURFACE_NOTES[source_path]
    return documentation


def active_lines(text: str, fixed_form: bool) -> list[str]:
    """Remove fixed/free-form comments and join Fortran continuations."""
    physical: list[str] = []
    for raw in text.splitlines():
        if not raw.strip():
            continue
        if raw[0] in "cC*":
            continue
        stripped = raw.lstrip()
        if stripped.startswith("!"):
            continue
        physical.append(raw.split("!", 1)[0].rstrip())

    fixed: list[str] = []
    for raw in physical:
        fixed_continuation = fixed_form and (
            len(raw) > 5 and raw[5] not in {" ", "0"} and not raw[:5].strip()
            # h3dmbev.f starts this statement one column too early.
            and not re.match(r"(?i) {5}implicit\b", raw)
        )
        if fixed_continuation and fixed:
            fixed[-1] += " " + raw[6:].strip()
        else:
            fixed.append(raw.strip())

    logical: list[str] = []
    pending = ""
    for raw in fixed:
        free_continuation = raw.lstrip().startswith("&")
        body = raw.lstrip()[1:].lstrip() if free_continuation else raw.strip()
        if pending:
            pending += " " + body
        else:
            pending = body
        if pending.endswith("&"):
            pending = pending[:-1].rstrip()
        else:
            logical.append(" ".join(pending.split()))
            pending = ""
    if pending:
        logical.append(" ".join(pending.split()))
    return logical


def declarations(lines: list[str]) -> list[dict[str, Any]]:
    result: list[dict[str, Any]] = []
    for line in lines:
        match = ENTRY.match(line)
        if match:
            result.append(
                {
                    "kind": "entry",
                    "name": match.group(1),
                    "arguments": split_arguments(match.group(2)),
                    "signature": line,
                }
            )
            continue
        match = ROUTINE.match(line)
        if match:
            result.append(
                {
                    "kind": match.group(1).lower(),
                    "name": match.group(2),
                    "arguments": split_arguments(match.group(3)),
                    "signature": line,
                }
            )
    return result


def split_arguments(arguments: str | None) -> list[str]:
    if not arguments:
        return []
    return [part.strip() for part in arguments.split(",") if part.strip()]


def stable_id(relative: str) -> str:
    stem = Path(relative).stem.lower()
    slug = re.sub(r"[^a-z0-9]+", "-", stem).strip("-")
    if relative == "N4/n4pes-gpip-v2/n4pes-gpip-v2.f":
        return "n4pes-gpip-v2-package"
    return slug


def interface_documents(vendor: Path) -> dict[str, dict[str, str]]:
    documents: dict[str, dict[str, str]] = {}
    for path in sorted((vendor / "interface").glob("*.html")):
        text = path.read_text(encoding="latin-1", errors="replace")
        heading = re.search(r"(?is)<h2[^>]*>\s*(?:Interface\s+)?(.*?)\s*</h2>", text)
        pre = re.search(r"(?is)<pre[^>]*>(.*?)</pre>", text)
        if not heading:
            continue
        name = re.sub(r"<[^>]+>", "", heading.group(1)).strip()
        family = next(
            (
                candidate
                for candidate in (
                    "POTLIB-2001",
                    "HO-MM-0",
                    "HO-MM-1",
                    "3-1V",
                    "3-2V",
                    "3-XS",
                    "4-1S",
                    "4-XS",
                    "5-1S",
                    "6-1S",
                    "7-1S",
                )
                if candidate.lower() in name.lower()
            ),
            name,
        )
        sample = ""
        if pre:
            sample = " ".join(re.sub(r"<[^>]+>", "", pre.group(1)).split())
        documents[family.upper()] = {
            "path": path.relative_to(vendor).as_posix(),
            "sample_signature": sample,
        }
    return documents


def choose_entry(
    items: list[dict[str, Any]], preferred_family: str = ""
) -> dict[str, Any] | None:
    priorities = (
        ("surf", "pot")
        if preferred_family.upper().replace(" ", "-") == "SECTION-2"
        else ("pot", "surf")
    ) + (
        "getpot",
        "pesh3cl",
        "ho3_pes_interface",
        "n4pipnn",
        "fh2onn",
        "h3o2pipnn",
        "pes",
        "f",
    )
    lowered = [
        (item["name"].lower(), item)
        for item in items
        if item["kind"] in {"subroutine", "function", "entry"}
    ]
    for name in priorities:
        for candidate, item in lowered:
            if candidate == name:
                return item
    for candidate, item in lowered:
        if any(token in candidate for token in ("pot", "pes", "energy_gradient")):
            return item
    return lowered[0][1] if lowered else None


def interface_family(
    fields: dict[str, str],
    entry: dict[str, Any] | None,
    commons: set[str],
    is_module_package: bool,
) -> tuple[str, str]:
    declared = fields.get("interface", "").strip()
    if declared:
        normalized = declared.upper().replace("SECTION 2", "SECTION-2")
        normalized = {
            "POTLIB200": "POTLIB-2001",
            "POTLIB2001": "POTLIB-2001",
        }.get(normalized, normalized)
        return normalized, "header"
    if entry:
        name = entry["name"].lower()
        args = [arg.lower() for arg in entry["arguments"]]
        joined = ",".join(args)
        if name == "surf":
            return "SECTION-2", "entry-name"
        if {"natom", "maxatom"}.issubset(args) and all(
            coordinate in args for coordinate in ("x", "y", "z")
        ):
            derivative = any(arg in joined for arg in ("der", "grad", "dvd"))
            return ("HO-MM-1" if derivative else "HO-MM-0"), "signature"
        if name == "pot" and {"r", "e", "nsurf"} <= set(args) and any(
            count in args for count in ("nt", "nvals")
        ):
            derivative = any(arg in joined for arg in ("de", "dedr", "grad"))
            return ("3-2V" if derivative else "3-1V"), "signature"
        if name == "pot" and args[:2] in (["rvp", "evp"], ["rr", "ee"]):
            return "3-1V", "signature"
    lowered_commons = {name.lower() for name in commons}
    if {"infocm", "usricm"} <= lowered_commons:
        return "POTLIB-2001", "common-blocks"
    if entry and entry["name"].lower() == "pot" and not entry["arguments"]:
        if "pt1cm" in lowered_commons:
            return "3-XS", "common-blocks"
        if "potcm" in lowered_commons:
            return "3-1S", "common-blocks"
    if is_module_package:
        return "CUSTOM-PACKAGE", "module/package-entry"
    return "SECTION-2", "nonstandard-entry"


def atom_count(
    fields: dict[str, str],
    entry: dict[str, Any] | None,
    family: str,
    relative: str,
) -> dict[str, Any]:
    if relative in ARCHIVED_ATOMS:
        return {"kind": "fixed", "value": len(ARCHIVED_ATOMS[relative])}
    value = fields.get("number of bodies", "")
    match = re.search(r"\d+", value)
    if match:
        return {"kind": "fixed", "value": int(match.group())}
    if "variable" in value.lower():
        return {"kind": "variable", "symbol": variable_atom_symbol(entry)}
    family_atoms = re.match(r"(\d+)-", family)
    if family_atoms:
        return {"kind": "fixed", "value": int(family_atoms.group(1))}
    if entry:
        for argument in entry["arguments"]:
            if argument.lower() in {"natom", "natoms"}:
                return {"kind": "variable", "symbol": argument.upper()}
        signature = entry["signature"]
        dimensions = re.findall(r"(?i)\(\s*3\s*,\s*(\d+)\s*\)", signature)
        if dimensions:
            return {"kind": "fixed", "value": int(dimensions[0])}
    for candidate in (fields.get("system", ""), package_key(relative).split("/")[-1]):
        inferred = formula_atom_count(candidate)
        if inferred is not None:
            return {"kind": "fixed", "value": inferred, "inferred_from": candidate}
    return {"kind": "unknown", "value": None}


def variable_atom_symbol(entry: dict[str, Any] | None) -> str:
    if entry:
        for argument in entry["arguments"]:
            if argument.lower() in {"natom", "natoms"}:
                return argument.upper()
    return "NATOM"


def call_argument_lists(text: str, name: str) -> list[str]:
    results: list[str] = []
    for match in re.finditer(rf"(?i)\b{re.escape(name)}\s*\(", text):
        start = match.end()
        depth = 1
        quote = ""
        for index in range(start, len(text)):
            character = text[index]
            if quote:
                if character == quote:
                    quote = ""
                continue
            if character in {"'", '"'}:
                quote = character
            elif character == "(":
                depth += 1
            elif character == ")":
                depth -= 1
                if depth == 0:
                    results.append(text[start:index])
                    break
    return results


def keyword_expression(arguments: str, keyword: str) -> str | None:
    match = re.search(rf"(?i)\b{re.escape(keyword)}\s*=\s*", arguments)
    if not match:
        return None
    start = match.end()
    depth = 0
    quote = ""
    for index in range(start, len(arguments)):
        character = arguments[index]
        if quote:
            if character == quote:
                quote = ""
            continue
        if character in {"'", '"'}:
            quote = character
        elif character == "(":
            depth += 1
        elif character == ")":
            depth -= 1
        elif character == "," and depth == 0:
            return arguments[start:index].strip()
    return arguments[start:].strip()


def formula_atom_count(system: str) -> int | None:
    compact = re.sub(r"[^A-Za-z0-9+]", "", system)
    if not compact or len(compact) > 24:
        return None
    if compact.isalpha() and compact.isupper():
        return len(compact)
    parts = compact.split("+")
    total = 0
    for part in parts:
        position = 0
        subtotal = 0
        for match in re.finditer(r"([A-Z][a-z]?)(\d*)", part):
            if match.start() != position:
                return None
            subtotal += int(match.group(2) or "1")
            position = match.end()
        if position != len(part) or subtotal == 0:
            return None
        total += subtotal
    return total or None


def formula_symbols(system: str) -> list[str] | None:
    neutral_formula = re.sub(r"(?i)(?:plus|minus)$", "", system)
    compact = re.sub(r"[^A-Za-z0-9+]", "", neutral_formula)
    if not compact or len(compact) > 32:
        return None
    symbols: list[str] = []
    for part in compact.split("+"):
        position = 0
        for match in re.finditer(r"([A-Z][a-z]?)(\d*)", part):
            if match.start() != position:
                return None
            symbol = match.group(1).upper()
            count = int(match.group(2) or "1")
            symbols.extend([symbol] * count)
            position = match.end()
        if position != len(part):
            return None
    return symbols or None


def atomic_metadata(
    system: str, count: dict[str, Any], source_path: str, text: str
) -> dict[str, Any]:
    pseudo_atoms = PSEUDO_ATOMS.get(source_path)
    if pseudo_atoms is not None:
        atoms = [
            {
                "label": atom.capitalize(), "kind": "element",
                "atomic_number": ATOMIC_NUMBERS[atom],
            }
            if isinstance(atom, str)
            else {**atom, "atomic_number": 0}
            for atom in pseudo_atoms
        ]
        return {
            "kind": "pseudo-atoms",
            "atoms": atoms,
            "numbers": [atom["atomic_number"] for atom in atoms],
        }
    elements = VARIABLE_ELEMENTS.get(source_path)
    if elements is not None:
        return {
            "kind": "repeating-variable",
            "source": "adapter",
            "symbols": elements,
            "numbers": [ATOMIC_NUMBERS[symbol] for symbol in elements],
        }
    symbols = ATOM_ORDER_CORRECTIONS.get(
        source_path, ARCHIVED_ATOMS.get(source_path)
    )
    source = ATOM_ORDER_SOURCES.get(
        source_path,
        "archived_data" if source_path in ARCHIVED_ATOMS else "coordinate_header",
    )
    formula = formula_symbols(system)
    if symbols is None and count["kind"] == "fixed" and int(count["value"]) == 3:
        indexes: list[int] = []
        for index in range(1, 4):
            matches = re.findall(
                rf"(?im)^(?![c*!])\s*indexes\s*\(\s*{index}\s*\)"
                r"\s*=\s*(\d+)\b",
                text,
            )
            if len(matches) != 1:
                indexes = []
                break
            indexes.append(int(matches[0]))
        number_symbols = {number: symbol for symbol, number in ATOMIC_NUMBERS.items()}
        if indexes and all(number in number_symbols for number in indexes):
            indexed_symbols = [number_symbols[number] for number in indexes]
            if indexed_symbols != formula:
                symbols = indexed_symbols
                source = "indexes"
    if symbols is None:
        symbols = formula
        source = "system_formula"
    if count["kind"] == "fixed":
        expected = int(count["value"])
        if symbols is not None and len(symbols) == expected:
            if all(symbol in ATOMIC_NUMBERS for symbol in symbols):
                return {
                    "kind": "fixed",
                    "source": source,
                    "symbols": symbols,
                    "numbers": [ATOMIC_NUMBERS[symbol] for symbol in symbols],
                }
            return {
                "kind": "unknown",
                "reason": "formula contains symbols outside periodic table map",
            }
        return {
            "kind": "unknown",
            "reason": "system formula does not resolve a unique fixed atom list",
        }
    if count["kind"] == "variable":
        cluster = re.fullmatch(r"([A-Z][a-z]?)n", system)
        if symbols is None and cluster:
            symbols = [cluster.group(1).upper()]
        if symbols is not None and len(set(symbols)) == 1 and symbols[0] in ATOMIC_NUMBERS:
            return {
                "kind": "homonuclear-variable",
                "source": "system_formula",
                "symbol": symbols[0],
                "number": ATOMIC_NUMBERS[symbols[0]],
            }
        return {
            "kind": "unknown",
            "reason": "variable-size system has no unambiguous elemental species",
        }
    return {"kind": "unknown", "reason": "atom count is unknown"}


def external_data_references(
    text: str, fields: dict[str, str], source: Path, vendor: Path
) -> tuple[list[dict[str, Any]], list[int]]:
    active = "\n".join(active_lines(text, source.suffix.lower() != ".f90"))
    read_units = {int(unit) for unit in READ.findall(active)}
    references: dict[str, dict[str, Any]] = {}
    declared = fields.get("data file", "")
    if declared:
        for token in re.findall(r"[\w.+-]+\.(?:dat|txt|par|tar|in|pes)\b", declared, re.I):
            references[token] = {"name": token, "evidence": ["header"]}
    for contents in call_argument_lists(active, "open"):
        expression = keyword_expression(contents, "file")
        if not expression:
            continue
        file_match = FILE_ARGUMENT.fullmatch(f"file={expression}")
        literal = file_match is not None
        name = file_match.group(2) if file_match else expression
        record = references.setdefault(name, {"name": name, "evidence": []})
        record["evidence"].append("OPEN")
        record["literal"] = literal
        unit_match = UNIT_ARGUMENT.search(contents)
        if unit_match:
            unit = int(unit_match.group(1))
            record["unit"] = unit
            record["read"] = unit in read_units
    for record in references.values():
        matches = []
        if record.get("literal", True):
            matches = sorted(
                path.relative_to(vendor).as_posix()
                for path in source.parent.rglob(Path(record["name"]).name)
                if path.is_file()
            )
        record["resolved_paths"] = matches
        record["evidence"] = sorted(set(record["evidence"]))
    return sorted(references.values(), key=lambda item: item["name"].lower()), sorted(read_units)


def package_key(relative: str) -> str:
    parts = relative.split("/")
    if parts[0] == "done" and len(parts) > 1:
        return "/".join(parts[:2])
    return parts[0]


def is_test_driver(relative: str, _decls: list[dict[str, Any]]) -> bool:
    basename = Path(relative).name.lower()
    return basename in {"test.f", "test.f90", "main.f", "main.f90"}


def classify_source(
    relative: str,
    text: str,
    fields: dict[str, str],
    decls: list[dict[str, Any]],
) -> tuple[bool, str, list[str]]:
    evidence: list[str] = []
    if "__MACOSX/" in relative or Path(relative).name.startswith("._"):
        return False, "macos_metadata", evidence
    if relative in KNOWN_HELPERS:
        return False, KNOWN_HELPERS[relative], evidence
    if relative in KNOWN_CUSTOM_SURFACES:
        return True, "package_surface", ["known custom package PES entry"]

    names = {item["name"].lower() for item in decls}
    canonical = "pot" in names
    surf = "surf" in names
    if canonical:
        evidence.append("active POT/ENTRY POT")
    if surf:
        evidence.append("active Section-2 SURF entry")
    if fields.get("interface", "").upper().startswith(("HO-MM", "HE-MM")):
        evidence.append("molecular-mechanics interface header")
    header_surface = bool(fields.get("system") and fields.get("interface"))
    has_implementation = any(
        item["kind"] in {"subroutine", "function"} for item in decls
    )
    package_entry = any(
        any(token in name for token in ("pot", "pes", "energy_gradient"))
        for name in names
    )

    if canonical or surf:
        return True, "surface_entry", evidence
    if header_surface and has_implementation:
        evidence.append("PotLib surface header and active implementation")
        return True, "declared_surface", evidence
    if package_entry and has_implementation:
        evidence.append("custom module/package PES implementation")
        return True, "package_surface", evidence
    if is_test_driver(relative, decls):
        return False, "test_driver", evidence
    if fields.get("interface") and not has_implementation:
        return False, "package_manifest", evidence
    if any(item["kind"] == "module" for item in decls):
        return False, "helper_module", evidence
    if any(item["kind"] == "program" for item in decls):
        if any(item["kind"] == "function" for item in decls):
            evidence.append("standalone package containing PES function")
            return True, "package_surface", evidence
        return False, "test_driver", evidence
    return False, "helper_source", evidence


def build_dependencies(records: dict[str, dict[str, Any]]) -> None:
    modules: dict[str, set[str]] = defaultdict(set)
    symbols: dict[str, set[str]] = defaultdict(set)
    basenames: dict[str, set[str]] = defaultdict(set)
    for relative, record in records.items():
        basenames[Path(relative).name.lower()].add(relative)
        for item in record["_declarations"]:
            if item["kind"] == "module":
                modules[item["name"].lower()].add(relative)
            elif item["kind"] in {"subroutine", "function"}:
                symbols[item["name"].lower()].add(relative)

    for relative, record in records.items():
        text = record["_active"]
        package = package_key(relative)
        dependencies: dict[str, set[str]] = defaultdict(set)
        for name in USE.findall(text):
            for provider in modules.get(name.lower(), set()):
                if provider != relative and package_key(provider) == package:
                    dependencies[provider].add("USE")
        for name in INCLUDE.findall(text):
            candidates = basenames.get(Path(name).name.lower(), set())
            for provider in candidates:
                if provider != relative and package_key(provider) == package:
                    dependencies[provider].add("INCLUDE")
        for name in CALL.findall(text):
            providers = {
                provider
                for provider in symbols.get(name.lower(), set())
                if provider != relative and package_key(provider) == package
            }
            if len(providers) == 1:
                dependencies[next(iter(providers))].add("CALL")
        record["source_dependencies"] = [
            {"path": path, "evidence": sorted(kinds)}
            for path, kinds in sorted(dependencies.items())
        ]


def owner_ids(
    relative: str,
    records: dict[str, dict[str, Any]],
    surface_ids: dict[str, str],
) -> list[str]:
    owners: set[str] = set()
    dependencies = {
        dependency["path"] for dependency in records[relative]["source_dependencies"]
    }
    owners.update(surface_ids[path] for path in dependencies if path in surface_ids)
    for surface_path, identifier in surface_ids.items():
        surface_dependencies = {
            dependency["path"]
            for dependency in records[surface_path]["source_dependencies"]
        }
        if relative in surface_dependencies:
            owners.add(identifier)
    if owners:
        return sorted(owners)

    normalized = relative.replace("__MACOSX/", "").replace("/._", "/")
    parent = Path(normalized).parent
    same_directory = {
        identifier
        for path, identifier in surface_ids.items()
        if Path(path).parent == parent
    }
    if same_directory:
        return sorted(same_directory)
    same_package = {
        identifier
        for path, identifier in surface_ids.items()
        if package_key(path) == package_key(relative)
    }
    return sorted(same_package)


def inventory(vendor: Path) -> dict[str, Any]:
    vendor = vendor.resolve()
    src = vendor / "src"
    if not src.is_dir():
        raise ValueError(f"vendor root has no src directory: {vendor}")
    paths = sorted(
        path
        for path in src.rglob("*")
        if path.is_file() and path.suffix in FORTRAN_SUFFIXES
    )
    documents = interface_documents(vendor)
    records: dict[str, dict[str, Any]] = {}
    ambiguities: list[dict[str, str]] = []

    for path in paths:
        relative = path.relative_to(src).as_posix()
        text = read_source(path)
        fields = header_fields(text)
        implementation_text = text
        archive_record: dict[str, str] | None = None
        if relative in ARCHIVED_SURFACES:
            archive_relative, member = ARCHIVED_SURFACES[relative]
            archive = src / archive_relative
            with tarfile.open(archive) as package:
                extracted = package.extractfile(member)
                if extracted is None:
                    raise ValueError(f"{archive_relative} has no {member}")
                implementation = extracted.read()
            implementation_text = implementation.decode("latin-1")
            archive_record = {
                "path": f"src/{archive_relative}",
                "member": member,
                "archive_sha256": digest(archive),
                "member_sha256": hashlib.sha256(implementation).hexdigest(),
            }
        lines = active_lines(
            implementation_text,
            relative in ARCHIVED_SURFACES or path.suffix.lower() != ".f90",
        )
        decls = declarations(lines)
        if archive_record is not None:
            is_surface = True
            classification = "archived_package_surface"
            evidence = ["implementation source in vendor package archive"]
        else:
            is_surface, classification, evidence = classify_source(
                relative, text, fields, decls
            )
        entry = (
            choose_entry(decls, fields.get("interface", "")) if is_surface else None
        )
        commons = set(COMMON.findall("\n".join(lines)))
        family, family_evidence = interface_family(
            fields,
            entry,
            commons,
            any(item["kind"] == "module" for item in decls),
        )
        external, read_units = external_data_references(
            text, fields, path, vendor
        )
        record: dict[str, Any] = {
            "path": f"src/{relative}",
            "sha256": digest(path),
            "classification": classification,
            "source_dependencies": [],
            "external_data_files": external,
            "_relative": relative,
            "_active": "\n".join(lines),
            "_declarations": decls,
            "_surface": is_surface,
        }
        if is_surface:
            identifier = stable_id(relative)
            record.update(
                {
                    "id": identifier,
                    "system": fields.get("system", ""),
                    "name": fields.get("common name", path.stem),
                    "documentation": surface_documentation(
                        text, fields, relative
                    ),
                    "atom_count": atom_count(fields, entry, family, relative),
                    "interface_family": family,
                    "interface_evidence": family_evidence,
                    "interface_document": documents.get(family.upper(), {}).get(
                        "path"
                    ),
                    "entry": entry,
                    "declarations": decls,
                    "common_blocks": sorted(name.lower() for name in commons),
                    "surface_evidence": evidence,
                }
            )
            record["atomic_metadata"] = atomic_metadata(
                record["system"], record["atom_count"], relative, text
            )
            if archive_record is not None:
                record["archive_source"] = archive_record
            if record["atom_count"]["kind"] == "unknown":
                ambiguities.append(
                    {
                        "path": record["path"],
                        "code": "unknown_atom_count",
                        "detail": "No body count or variable NATOM signature was found.",
                    }
                )
            if entry is None:
                ambiguities.append(
                    {
                        "path": record["path"],
                        "code": "unknown_entry",
                        "detail": "Surface evidence exists but no callable entry was parsed.",
                    }
                )
        else:
            record.update(
                {
                    "category": classification,
                    "reason": {
                        "macos_metadata": "AppleDouble/macOS metadata, not Fortran source",
                        "test_driver": "test or example driver for a packaged surface",
                        "package_manifest": "package documentation stored with a Fortran suffix",
                        "helper_module": "support module without an independent PES entry",
                        "helper_source": "support source without an independent PES entry",
                        "adapter_module": "adapter module for another PES implementation",
                        "adapter": "coordinate/interface adapter for another PES implementation",
                        "coordinate_helper": "coordinate conversion helper",
                    }.get(classification, "non-surface package source"),
                    "owner_surface_ids": [],
                }
            )
        if read_units and not external:
            ambiguities.append(
                {
                    "path": record["path"],
                    "code": "unresolved_read_unit",
                    "detail": f"READ uses units {read_units} without a literal OPEN filename.",
                }
            )
        records[relative] = record

    identifiers: dict[str, list[str]] = defaultdict(list)
    for relative, record in records.items():
        if record["_surface"]:
            identifiers[record["id"]].append(relative)
    for duplicate_paths in identifiers.values():
        if len(duplicate_paths) < 2:
            continue
        for relative in duplicate_paths:
            parent = Path(relative).parent.name.lower()
            records[relative]["id"] = re.sub(
                r"[^a-z0-9]+", "-", parent
            ).strip("-")
    final_ids = [
        record["id"] for record in records.values() if record["_surface"]
    ]
    if len(final_ids) != len(set(final_ids)):
        raise ValueError("surface identifiers remain ambiguous after path disambiguation")

    for record in records.values():
        if record["_surface"]:
            record["electronic_state"] = electronic_state(record, vendor)
            record["diabatic_states"] = diabatic_states(record)
            record["reference_geometry"] = reference_geometry(record, vendor)

    build_dependencies(records)
    surface_ids = {
        relative: record["id"]
        for relative, record in records.items()
        if record["_surface"]
    }
    for relative, record in records.items():
        if record["_surface"]:
            continue
        record["owner_surface_ids"] = owner_ids(relative, records, surface_ids)
        if not record["owner_surface_ids"]:
            ambiguities.append(
                {
                    "path": record["path"],
                    "code": "missing_owner_surface",
                    "detail": "The archive contains no implementation source for this package manifest.",
                }
            )
    for record in records.values():
        for dependency in record["source_dependencies"]:
            dependency["path"] = f"src/{dependency['path']}"

    public_keys = {
        "_relative",
        "_active",
        "_declarations",
        "_surface",
    }
    surfaces = []
    non_surfaces = []
    for record in records.values():
        public = {key: value for key, value in record.items() if key not in public_keys}
        (surfaces if record["_surface"] else non_surfaces).append(public)

    classified_paths = [item["path"] for item in surfaces + non_surfaces]
    actual_surface_rejections = []
    for relative, record in records.items():
        if record["_surface"]:
            continue
        names = {
            item["name"].lower()
            for item in record["_declarations"]
            if item["kind"] in {"subroutine", "entry"}
        }
        fields = header_fields(read_source(src / relative))
        if names & {"pot", "surf"} or fields.get("interface", "").upper().startswith(
            ("HO-MM", "HE-MM")
        ):
            actual_surface_rejections.append(record["path"])
    validation = {
        "expected_fortran_files": EXPECTED_FILE_COUNT,
        "discovered_fortran_files": len(paths),
        "classified_fortran_files": len(classified_paths),
        "unique_classified_paths": len(set(classified_paths)),
        "all_files_classified_once": (
            len(paths) == len(classified_paths) == len(set(classified_paths))
        ),
        "matches_expected_vendor_count": len(paths) == EXPECTED_FILE_COUNT,
        "actual_surface_rejections": actual_surface_rejections,
        "no_actual_surface_rejected": not actual_surface_rejections,
        "unowned_non_surface_files": sum(
            not item["owner_surface_ids"] for item in non_surfaces
        ),
    }
    counts = {
        "fortran_files": len(paths),
        "primary_surface_sources": len(surfaces),
        "non_surface_files": len(non_surfaces),
        "ambiguities": len(ambiguities),
        "interface_families": dict(
            sorted(
                (
                    family,
                    sum(item["interface_family"] == family for item in surfaces),
                )
                for family in {item["interface_family"] for item in surfaces}
            )
        ),
    }
    return {
        "schema_version": 2,
        "vendor_root": "upstream/potlib2023",
        "counts": counts,
        "validation": validation,
        "ambiguities": sorted(
            ambiguities, key=lambda item: (item["path"], item["code"])
        ),
        "surfaces": surfaces,
        "non_surfaces": non_surfaces,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Inventory PotLib 2023 Fortran surface and support sources."
    )
    parser.add_argument("vendor_root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--meson", action="store_true")
    args = parser.parse_args(argv)
    try:
        result = inventory(args.vendor_root)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    if args.meson:
        for surface in result["surfaces"]:
            atom_count = surface["atom_count"]
            test_atoms = 0 if atom_count["kind"] == "fixed" else 3
            print(f"{surface['id']}|{surface['path']}|{test_atoms}")
    validation = result["validation"]
    print(
        f"{result['counts']['fortran_files']} files: "
        f"{result['counts']['primary_surface_sources']} surfaces, "
        f"{result['counts']['non_surface_files']} non-surfaces, "
        f"{result['counts']['ambiguities']} ambiguities",
        file=sys.stderr,
    )
    if not (
        validation["all_files_classified_once"]
        and validation["matches_expected_vendor_count"]
        and validation["no_actual_surface_rejected"]
    ):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
