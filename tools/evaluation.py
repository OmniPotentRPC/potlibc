#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Emit the plugin routines that evaluate a generated surface."""

from __future__ import annotations

import re
from collections.abc import Iterator
from itertools import groupby, product

try:
    from .arithmetic import (
        direction_names,
        first_order_module,
        first_order_source,
        rename_module,
        second_order_module,
    )
except ImportError:
    from arithmetic import (  # type: ignore[no-redef]
        direction_names,
        first_order_module,
        first_order_source,
        rename_module,
        second_order_module,
    )

DEPOSITED = "deposited"
LANES = "lanes"
# gfortran keeps a value with three directions in registers. More directions in
# one pass cost more for each direction.
LANE_COUNT = 3
FIRST_ORDER = "first_order_mod"
SECOND_ORDER = "second_order_mod"

_POINTERS = """\
  integer(c_int), value :: n
  real(c_double), intent(in) :: x(*){inputs}
  real(c_double), intent(out) :: {outputs}
  type(dual2), allocatable :: coords(:,:){arrays}
  type(dual2) :: value
  integer :: sample,atom,axis,k{integers}{declarations}
  integer(c_int) :: natoms
  interface
    subroutine potlibc_state_restore() bind(c)
    end subroutine potlibc_state_restore
    subroutine potlibc_state_restore_copy(copy) bind(c)
      import c_int
      integer(c_int), value :: copy
    end subroutine potlibc_state_restore_copy
  end interface
  natoms=selected_atoms
  allocate(coords(natoms,3){allocations})
"""


def _header(
    name: str,
    arguments: str,
    outputs: str,
    module: str,
    *,
    inputs: str = "",
    integers: str = "",
    declarations: str = "",
    gradient: bool = False,
) -> str:
    return (
        f"subroutine {name}({arguments}) bind(c)\n"
        f"  use {module}\n"
        "  use ieee_arithmetic, only: ieee_is_finite\n"
        "  use iso_c_binding, only: c_double,c_int\n"
        "  use potlibc_generated_state, only: selected_atoms\n"
        "  implicit none\n"
        + _POINTERS.format(
            inputs=inputs,
            outputs=outputs,
            arrays=",gradient(:,:)" if gradient else "",
            integers=integers,
            declarations=declarations,
            allocations=",gradient(natoms,3)" if gradient else "",
        )
    )


def _load(components: dict[str, str], indent: str) -> str:
    lines = [
        "do atom=1,natoms",
        "  do axis=1,3",
        "    k=(sample-1)*3*natoms+3*(atom-1)+axis",
        *(f"    coords(atom,axis)%{name}={value}" for name, value in components.items()),
        "  end do",
        "end do",
    ]
    return "".join(f"{indent}{line}\n" for line in lines)


def deposited_routines(module: str, *, checked: bool) -> str:
    """One pass gives the energy and, from its slope, a Hessian product.

    The pass also carries the slope of the energy along a direction with a part
    along every coordinate. The gradient has to give the same slope, or the energy
    supplies the forces. That covers a gradient that is not finite because it
    divides by the sine of a straight angle, and a kink, where the arithmetic makes
    the slope NaN while the gradient of the source is finite but has no meaning.
    Without ``checked`` any finite gradient is good enough.
    """
    call = """\
    call potlibc_state_restore()
    call potlibc_generated_gradient(coords,value,gradient,natoms)
"""
    store = """\
    do atom=1,natoms
      do axis=1,3
        k=(sample-1)*3*natoms+3*(atom-1)+axis
        {}
      end do
    end do
  end do
"""
    fallback = (
        """\
    slope=sum(gradient%re*seeds)
    if (abs(slope-value%b) < same_slope*max(1.0d-2,sum(abs(gradient%re*seeds)))) &
      cycle
    do target=1,3*natoms
"""
        + _load(
            {
                "re": "x(k)",
                "b": "merge(1.0d0,0.0d0,3*(atom-1)+axis==target)",
            },
            "      ",
        )
        + """\
      call potlibc_state_restore()
      call potlibc_generated_energy(coords,value,natoms)
      energy(sample)=value%re
      force((sample-1)*3*natoms+target)=-value%b
    end do
  end do
"""
    )
    return (
        _header(
            "potlib_plugin_evaluate", "n,x,energy,force", "energy(*),force(*)",
            module, integers=",target", gradient=True, declarations=f"""
  real(c_double), parameter :: same_slope={'1.0d-8' if checked else 'huge(1.0d0)'}
  real(c_double) :: seeds(selected_atoms,3),slope""",
        )
        + """\
  do axis=1,3
    do atom=1,natoms
      seeds(atom,axis)=0.5d0+modulo(0.618034d0*(3*atom+axis),0.5d0)
    end do
  end do
  do sample=1,n
"""
        + _load({"re": "x(k)", "b": "seeds(atom,axis)"}, "    ")
        + call
        + "    energy(sample)=value%re\n"
        + store.format("force(k)=-gradient(atom,axis)%re").removesuffix(
            "  end do\n"
        )
        + fallback
        + "end subroutine potlib_plugin_evaluate\n\n"
        + _directional(
            module, {"b": "direction(k)"}, "b", "potlibc_state_restore()"
        )
        + _header(
            "potlib_plugin_hvp", "n,x,direction,product", "product(*)",
            module, inputs=",direction(*)", gradient=True,
        )
        + "  do sample=1,n\n"
        + _load({"re": "x(k)", "b": "direction(k)"}, "    ")
        + call
        + "    if (.not. ieee_is_finite(value%b)) gradient%b=value%b\n"
        + store.format("product(k)=gradient(atom,axis)%b")
        + "end subroutine potlib_plugin_hvp\n"
    )


def _directional(
    module: str, seeds: dict[str, str], result: str, restore: str
) -> str:
    return (
        _header(
            "potlib_plugin_energy_directional", "n,x,direction,derivative",
            "derivative(*)", module, inputs=",direction(*)",
        )
        + "  do sample=1,n\n"
        + _load({"re": "x(k)", **seeds}, "    ")
        + f"""\
    call {restore}
    call potlibc_generated_energy(coords,value,natoms)
    derivative(sample)=value%{result}
  end do
end subroutine potlib_plugin_energy_directional

"""
    )


def lane_routines(first: str, second: str, count: int) -> str:
    """Carry one coordinate in each lane, and Hessian products in ``ab``."""
    lanes = direction_names(count)
    targets = [f"3*(atom-1)+axis==target+{lane}" for lane in range(count)]
    seeds = {
        name: f"merge(1.0d0,0.0d0,{target})"
        for name, target in zip(lanes, targets)
    }
    slopes = "".join(
        f"      if (target+{lane}<=3*natoms) force(k+{lane})=-value%{name}\n"
        for lane, name in enumerate(lanes)
    )
    return (
        _header(
            "potlib_plugin_evaluate", "n,x,energy,force", "energy(*),force(*)",
            first, integers=",target",
        )
        + f"  do sample=1,n\n    do target=1,3*natoms,{count}\n"
        + _load({"re": "x(k)", **seeds}, "      ")
        + f"""\
      call potlibc_state_restore_copy(0_c_int)
      call potlibc_generated_energy(coords,value,natoms)
      energy(sample)=value%re
      k=(sample-1)*3*natoms+target
{slopes}    end do
  end do
end subroutine potlib_plugin_evaluate

"""
        + _directional(
            first,
            {lanes[0]: "direction(k)", **{name: "0.0d0" for name in lanes[1:]}},
            lanes[0],
            "potlibc_state_restore_copy(0_c_int)",
        )
        + _header(
            "potlib_plugin_hvp", "n,x,direction,product", "product(*)",
            second, inputs=",direction(*)", integers=",target",
        )
        + "  do sample=1,n\n    do target=1,3*natoms\n"
        + _load(
            {
                "re": "x(k)",
                "a": "merge(1.0d0,0.0d0,3*(atom-1)+axis==target)",
                "b": "direction(k)",
                "ab": "0.0d0",
            },
            "      ",
        )
        + """\
      call potlibc_state_restore_copy(1_c_int)
      call potlibc_generated_energy_second(coords,value,natoms)
      product((sample-1)*3*natoms+target)=value%ab
    end do
  end do
end subroutine potlib_plugin_hvp
"""
    )


def diabatic_routines(gradient: str, states: int) -> str:
    """Return the diabatic energies, their couplings and the gradients of both.

    The couplings are the upper triangle of the matrix by rows. A gradient that the
    caller leaves out is a null pointer in C.
    """
    if not states:
        return ""
    lanes = direction_names(1 if gradient == DEPOSITED else LANE_COUNT)
    seeds = {
        name: f"merge(1.0d0,0.0d0,3*(atom-1)+axis==target+{lane})"
        for lane, name in enumerate(lanes)
    }
    slopes = "".join(
        f"          if (target+{lane}<=size) "
        f"{{0}}(k+{lane})=matrix(row,column)%{name}\n"
        for lane, name in enumerate(lanes)
    )
    energy, coupling = map(slopes.format, ("state_gradient", "coupling_gradient"))
    return f"""
integer(c_int) function potlib_plugin_diabatic_state_count() bind(c)
  use iso_c_binding, only: c_int
  implicit none
  potlib_plugin_diabatic_state_count={states}
end function potlib_plugin_diabatic_state_count

subroutine potlib_plugin_diabatic_states(n,x,states,coupling, &
    state_gradient,coupling_gradient) bind(c)
  use {FIRST_ORDER}
  use iso_c_binding, only: c_double,c_int
  use potlibc_generated_state, only: selected_atoms
  implicit none
  integer(c_int), value :: n
  real(c_double), intent(in) :: x(*)
  real(c_double), intent(out) :: states(*),coupling(*)
  real(c_double), intent(out), optional :: state_gradient(*)
  real(c_double), intent(out), optional :: coupling_gradient(*)
  type(dual2), allocatable :: coords(:,:)
  type(dual2) :: matrix({states},{states})
  integer :: sample,atom,axis,k,target,row,column,pair,size
  integer(c_int) :: natoms
  interface
    subroutine potlibc_state_restore_copy(copy) bind(c)
      import c_int
      integer(c_int), value :: copy
    end subroutine potlibc_state_restore_copy
  end interface
  natoms=selected_atoms
  size=3*natoms
  allocate(coords(natoms,3))
  do sample=1,n
    do target=1,size,{len(lanes)}
""" + _load({"re": "x(k)", **seeds}, "      ") + f"""\
      call potlibc_state_restore_copy(0_c_int)
      call potlibc_generated_diabats(coords,matrix,natoms)
      pair=(sample-1)*{states * (states - 1) // 2}
      do row=1,{states}
        column=row
        k=(sample-1)*{states}+row
        states(k)=matrix(row,row)%re
        k=(k-1)*size+target
        if (present(state_gradient)) then
{energy}\
        end if
        do column=row+1,{states}
          pair=pair+1
          coupling(pair)=matrix(row,column)%re
          if (.not.present(coupling_gradient)) cycle
          k=(pair-1)*size+target
{coupling}\
        end do
      end do
      if (.not.(present(state_gradient).or.present(coupling_gradient))) exit
    end do
  end do
end subroutine potlib_plugin_diabatic_states
"""


def evaluation_routines(gradient: str, *, checked: bool) -> str:
    if gradient == DEPOSITED:
        return deposited_routines(FIRST_ORDER, checked=checked)
    return lane_routines(FIRST_ORDER, SECOND_ORDER, LANE_COUNT)


_UNIT = re.compile(
    r"(?i)^\s*(?:(?!end\b)[\w*() ,]+\s)?"
    r"(?:subroutine|function|entry|module|program|block\s*data)\s+(\w+)\s*"
    r"(?:\(|!|$|result\b|bind\b)"
)
_UNNAMED_BLOCK_DATA = re.compile(r"(?im)^(\s*block\s*data)[ \t]*(?=!|$)")
_BLOCK = re.compile(r"/\s*(\w+)\s*/")
_FORMAT = re.compile(r"(?i)^\s*\d+\s*format\s*\(")
_STORAGE = re.compile(r"(?i)^\s*(?:common|save)\b")


def _storage_lines(text: str) -> Iterator[tuple[str, str, bool]]:
    """Yield code, comment and whether a COMMON or SAVE statement holds them."""
    storage = False
    for line in text.splitlines():
        code, mark, comment = line.partition("!")
        storage = storage or bool(_STORAGE.match(code))
        yield code, mark + comment, storage
        if code.strip():
            storage = storage and code.rstrip().endswith("&")


def second_copy(text: str) -> str:
    """Rename what a copy of the surface would share with the first one.

    These are the names of its program units and of its common blocks. Names that
    are bound to C stay.
    """
    names = set()
    interface = False
    for line in text.splitlines():
        if re.match(r"(?i)\s*(?:abstract\s+)?interface\b", line):
            interface = True
        elif re.match(r"(?i)\s*end\s*interface\b", line):
            interface = False
        unit = _UNIT.match(line)
        if (
            unit
            and not interface
            and not re.search(r"(?i)\bbind\s*\(", line)
            and unit.group(1).lower() != "procedure"
        ):
            names.add(unit.group(1).lower())
    word = re.compile(
        r"(?i)(?<!%)\b(" + "|".join(map(re.escape, sorted(names))) + r")\b"
    )
    lines = []
    kept = False
    for code, comment, storage in _storage_lines(text):
        # A Hollerith constant in a FORMAT counts its characters.
        kept = kept or bool(_FORMAT.match(code))
        if storage:
            code = _BLOCK.sub(r"/\1_second/", code)
        lines.append((code if kept else word.sub(r"\1_second", code)) + comment)
        kept = kept and code.rstrip().endswith("&")
    return _UNNAMED_BLOCK_DATA.sub(r"\1 unnamed_second", "\n".join(lines) + "\n")


_CONSTANT = re.compile(
    r"(?i)^[ \t]*(\w+)\(([\d, ]+)\)[ \t]*=[ \t]*([-+]?[\d.]+d[-+]?\d+)[ \t]*$"
)
_LONG_TABLE = 5000
_LONG_RUN = 16


def _constant_tables(text: str) -> str:
    """Turn very long runs of constant assignments into array assignments.

    A few sources set 7,000 to 33,000 weights in as many statements. Inlining the
    assignment in each of them keeps gfortran busy for many minutes.
    """
    lines = text.splitlines()
    parsed = [_CONSTANT.match(line) for line in lines]
    if sum(match is not None for match in parsed) < _LONG_TABLE:
        return text
    result: list[str] = []
    runs = groupby(
        zip(lines, parsed), key=lambda pair: pair[1] and pair[1].group(1).lower()
    )
    for name, run in runs:
        pairs = list(run)
        if name is None or len(pairs) < _LONG_RUN:
            result += [line for line, _ in pairs]
            continue
        indices = [tuple(map(int, match.group(2).split(","))) for _, match in pairs]
        shape = indices[-1]
        # The last index runs fastest in these sources.
        if indices != list(product(*(range(1, extent + 1) for extent in shape))):
            result += [line for line, _ in pairs]
            continue
        values = ",".join(match.group(3) for _, match in pairs)
        extents = ",".join(map(str, shape))
        order = ",".join(str(rank) for rank in range(len(shape), 0, -1))
        result.append(
            f"{name}=reshape([{values}],[{extents}],order=[{order}])"
        )
    return "\n".join(result) + "\n"


def assemble(
    gradient: str, source: str, utility: str, entry: str, core: str
) -> tuple[str, str, str]:
    """Return the three files of a plugin: the surface, its copy and the C ABI.

    The arithmetic and the surface that uses it share a file, so that the
    compiler can inline the arithmetic.
    """
    surface = _constant_tables("\n".join((source, utility, core)))
    count = 1 if gradient == DEPOSITED else LANE_COUNT
    first = first_order_module(count, FIRST_ORDER) + rename_module(
        first_order_source(surface, count), FIRST_ORDER
    )
    second = "! The first copy of the surface serves every routine.\n"
    if gradient == LANES:
        second = second_order_module(SECOND_ORDER) + rename_module(
            second_copy(surface), SECOND_ORDER
        )
    return first, second, entry
