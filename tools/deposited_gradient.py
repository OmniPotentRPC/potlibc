#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Turn the energy bridge of a surface into one that returns its own gradient.

The deposited source computes a gradient beside the energy. The bridge asks for
it and brings it to Cartesian coordinates and to the units of the energy bridge.
Whether that gradient is the derivative of the energy is a property of each
source: ``data/gradients.json`` records the check.
"""

from __future__ import annotations

import re
from typing import Any

HEADER = "subroutine potlibc_generated_energy(coords,value,natoms)"
FOOTER = "end subroutine potlibc_generated_energy"
_COMPONENTS = """\
  gradient(:,1)=dx; gradient(:,2)=dy; gradient(:,3)=dz"""

PAIR_GRADIENT = """
subroutine pair_gradient(coords,natoms,left,right,slope,gradient)
  use dual2_mod
  implicit none
  integer, intent(in) :: natoms,left,right
  type(dual2), intent(in) :: coords(natoms,3),slope
  type(dual2), intent(inout) :: gradient(natoms,3)
  type(dual2) :: difference(3),distance,ratio
  integer :: axis
  difference=coords(left,:)-coords(right,:)
  distance=sqrt(difference(1)**2+difference(2)**2+difference(3)**2)
  ! Coincident atoms have no direction to share.
  if (distance%re.eq.0.0d0) return
  ratio=slope/distance
  do axis=1,3
    gradient(left,axis)=gradient(left,axis)+ratio*difference(axis)
    gradient(right,axis)=gradient(right,axis)-ratio*difference(axis)
  end do
end subroutine pair_gradient
"""


_ENERGY_UNIT = re.compile(r"(?i)\beconv\s*=\s*(\d*\.\d+d[+-]?\d+)")
_LENGTH_UNIT = re.compile(r"(?i)\bcconv\s*=\s*(\d*\.\d+d[+-]?\d+)")
_GRADIENT_UNIT = re.compile(
    r"(?i)(\bgconv\s*=\s*)(\d*\.\d+d[+-]?\d+)"
)


def exact_conversions(text: str) -> str:
    """Make the unit of the gradient the ratio of the energy and length units.

    Three families of sources round that ratio, which leaves their gradients off
    by a constant factor: 2.1e-6, 4e-9 and 1.6e-9.
    """
    text = text.replace(
        "0.019446738064289093d0", repr(0.5291770696640015 / 27.211610794067383) + "d0"
    )
    if re.search(r"(?i)0\.03812d0", text) and re.search(r"(?i)0\.52918d0", text):
        text = re.sub(r"(?i)\b0\.0201723d0", "0.0201723416d0", text)
    units = [
        {match.lower() for match in pattern.findall(text)}
        for pattern in (_ENERGY_UNIT, _LENGTH_UNIT)
    ]
    if all(len(values) == 1 for values in units):
        energy, length = (values.pop() for values in units)
        text = _GRADIENT_UNIT.sub(rf"\g<1>{energy}*{length}", text)
    return text


def _pairs(
    plan: Any, order: tuple[tuple[int, int], ...] | None, slope: str
) -> str:
    if order is None:
        order = tuple(
            (left, right)
            for left in range(1, plan.atoms)
            for right in range(left + 1, plan.atoms + 1)
        )
    calls = "\n".join(
        f"  call pair_gradient(coords,natoms,{left},{right},"
        f"{slope.format(index)},gradient)"
        for index, (left, right) in enumerate(order, 1)
    )
    return f"  gradient=0.0d0\n{calls}"


def _request(
    plan: Any,
    order: tuple[tuple[int, int], ...] | None,
    bohr: str,
    electronvolt: str,
) -> tuple[tuple[tuple[str, str], ...], str] | None:
    """Return the changes that ask for the gradient, and its assignment."""
    arguments = plan.entry_arguments
    if plan.strategy == "potlib-common":
        if plan.record["id"].startswith("c2h6"):
            # The derivatives of these sources are commented out.
            return None
        return (("  call zpot()\n", "  nder=1\n  call zpot()\n"),), """\
  do atom=1,natoms
    do axis=1,3
      gradient(atom,axis)=dgscart(atom,axis)
    end do
  end do"""
    if plan.strategy == "pair-common":
        return (), _pairs(plan, order, "dedr({})")
    if plan.strategy == "distance-batch" and {"de", "der", "dedr"} & set(arguments):
        return (), _pairs(plan, order, "derivatives({},1)")
    if plan.strategy == "section2-surf":
        return (), """\
  do atom=1,natoms
    do axis=1,3
      gradient(atom,axis)=gradient_flat(3*(atom-1)+axis)
    end do
  end do"""
    if plan.strategy == "cartesian-pot":
        return (), _COMPONENTS
    if plan.strategy == "ho-mm" and "dvdx" in arguments:
        return (), _COMPONENTS
    if plan.strategy == "multistate-cartesian":
        return (
            (("call zpot(0,", "call zpot(1,"),),
            "  gradient=transpose(gvv(:,:,1))",
        )
    if plan.strategy == "nh3-cartesian":
        return (), "  gradient=transpose(reshape(gv1,[3,natoms]))"
    if plan.strategy == "n4-cartesian":
        return (("dx,dy,dz,0)", "dx,dy,dz,1)"),), _COMPONENTS
    if plan.strategy == "energy-gradient":
        return (), "  gradient=transpose(state_gradient(:,:,1))"
    if plan.strategy == "no2-nn":
        return (("dvdxa,dvdx,0)", "dvdxa,dvdx,1)"),), f"""\
  gradient=transpose(reshape(dvdxa,[3,natoms]))*{bohr}/{electronvolt}"""
    return None


def gradient_bridge(
    plan: Any,
    energy_bridge: str,
    order: tuple[tuple[int, int], ...] | None,
    bohr: str,
    electronvolt: str,
) -> str | None:
    """Return the bridge, or None when the source has no gradient."""
    request = _request(plan, order, bohr, electronvolt)
    if request is None:
        return None
    changes, assignment = request
    start = energy_bridge.index(HEADER)
    end = energy_bridge.index(FOOTER)
    text = energy_bridge[start:end]
    if plan.strategy in {"section2-surf", "energy-gradient"}:
        name = "gradient_flat" if plan.strategy == "section2-surf" else "state_gradient"
        text = re.sub(r"\bgradient\b", name, text)
    for old, new in changes:
        if text.count(old) != 1:
            raise ValueError(
                f"{plan.record['id']}: the energy bridge has {text.count(old)} "
                f"places for {old!r}"
            )
        text = text.replace(old, new)
    text = text.replace(
        HEADER,
        "subroutine potlibc_generated_gradient(coords,value,gradient,natoms)",
    )
    text = text.replace(
        "  type(dual2), intent(out) :: value\n",
        "  type(dual2), intent(out) :: value,gradient(natoms,3)\n",
    )
    return (
        text
        + assignment
        + "\nend subroutine potlibc_generated_gradient\n"
        + PAIR_GRADIENT
    )
