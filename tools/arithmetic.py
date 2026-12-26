#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Derive first-order arithmetic from the mixed second-order module.

``src/dual2_mod.f90`` is the only source of the derivative rules. A first-order
type keeps the value ``re`` and its rules for the direction ``b``, once for each
direction that a surface carries, and drops ``a`` and ``ab``. The directions are
separate components instead of an array because gfortran keeps the components of
a small derived type in registers and an array component in memory.
"""

from __future__ import annotations

import re
from pathlib import Path

DUAL2_SOURCE = Path(__file__).resolve().parents[1] / "src" / "dual2_mod.f90"
_STATEMENT = re.compile(r"^(\s*)(.*?)(\s*&\s*)?$")

# x**y takes the rule for a constant exponent in every direction that leaves
# the exponent alone, as a separate evaluation of that direction does.
_POWER = """\
  elemental function pow_dd(x, y) result(z)
    type(dual2), intent(in) :: x, y
    type(dual2) :: z, w
    z = pow_dr(x, y%re)
    if (is_constant(y)) return
    w = exp_d(mul_dd(y, log_d(x)))
    if (y%b /= 0d0) z%b = w%b
  end function
"""
_EIGENVALUES = """\
  subroutine potlibc_dsyev(jobz,uplo,n,a,lda,w,work,lwork,info)
    character, intent(in) :: jobz,uplo
    integer, intent(in) :: n,lda,lwork
    type(dual2), intent(inout) :: a(lda,*),work(*)
    type(dual2), intent(out) :: w(*)
    integer, intent(out) :: info
    type(dual2), allocatable :: original(:,:)
    type(dual2) :: coupling
    real(c_double), allocatable :: matrix(:,:),values(:),workspace(:)
    integer :: i,p,q,real_lwork
    if (lwork == -1) then
      work(1)=real(max(1,3*n-1),c_double)
      info=0
      return
    end if
    allocate(original(n,n),matrix(n,n),values(n))
    do q=1,n
      do p=1,n
        if ((uplo == 'U' .or. uplo == 'u') .eqv. (p <= q)) then
          original(p,q)=a(p,q)
        else
          original(p,q)=a(q,p)
        end if
        matrix(p,q)=original(p,q)%re
      end do
    end do
    real_lwork=max(1,lwork)
    allocate(workspace(real_lwork))
    call dsyev(jobz,uplo,n,matrix,n,values,workspace,real_lwork,info)
    if (info /= 0) return
    do i=1,n
      w(i)=values(i)
      do q=1,n
        do p=1,n
          w(i)%b=w(i)%b+matrix(p,i)*original(p,q)%b*matrix(q,i)
        end do
      end do
    end do
    do q=1,n
      do p=1,n
        a(p,q)=matrix(p,q)
      end do
    end do
    ! A deposited gradient contains the eigenvectors, so a Hessian product needs
    ! their slopes. Inside a degenerate pair these are not defined.
    do i=1,n
      do q=1,n
        if (values(i) == values(q)) cycle
        coupling=0d0
        coupling%b=dot_product(matrix(:,q),matmul(original%b,matrix(:,i))) &
          /(values(i)-values(q))
        do p=1,n
          a(p,i)%b=a(p,i)%b+matrix(p,q)*coupling%b
        end do
      end do
    end do
  end subroutine
"""
# Each direction is scaled by its own largest seed.
_LOWEST_EIGENVALUE = """\
  function lowest_eigenvalue(matrix,seeds) result(lowest)
    type(dual2), intent(in) :: matrix(:,:),seeds
    type(dual2) :: lowest
    real(c_double), parameter :: meeting = 1d-13, alike = 1d-10
    real(c_double) :: states(size(matrix,1),size(matrix,1))
    real(c_double) :: values(size(matrix,1)),work(8*size(matrix,1))
    integer :: n,met,info
    n=size(matrix,1)
    states=matrix%re
    call dsyev('V','U',n,states,n,values,work,size(work),info)
    if (info /= 0) values=ieee_value(0d0,ieee_quiet_nan)
    met=max(1,count(values-values(1) <= meeting))
    lowest=values(1)
    call differentiate(matrix%b,seeds%b,lowest%b)
  contains
    subroutine differentiate(derivative,seed,slope)
      real(c_double), intent(in) :: derivative(:,:),seed
      real(c_double), intent(out) :: slope
      real(c_double) :: block(n,n)
      integer :: row,column
      block=matmul(transpose(states),matmul(derivative,states))
      slope=block(1,1)
      do column=1,met
        do row=1,met
          if (.not. abs(block(row,column)-merge(slope,0d0,row == column)) &
              <= alike*seed) then
            slope=ieee_value(0d0,ieee_quiet_nan)
            return
          end if
        end do
      end do
    end subroutine
  end function

  pure function largest_seeds(x) result(z)
    type(dual2), intent(in) :: x(:)
    type(dual2) :: z
    z=0d0
    z%b = maxval(abs(x%b))
  end function
"""
_SEEDS = "maxval(abs(coords%a)),maxval(abs(coords%b))"
_DISTANCE_SEEDS = re.compile(
    r"MAX\(MAXVAL\(ABS\((R\(1:3\))%A\)\),\s*&?\s*&?\s*"
    r"MAXVAL\(\1%RE\)\*MAXVAL\(ABS\(\1%AB\)\)\),\s*&?\s*&?\s*"
    r"MAX\(1\.D0,\s*MAXVAL\(ABS\(\1%B\)\)\)",
    re.I,
)
_TURNS = "value%a-pengygs%a,value%b-pengygs%b"
_NO_SLOPE = re.compile(
    r"(?m)^( *)value%a=(ieee_value\(0d0,ieee_quiet_nan\))\n"
    r" *value%b=value%a\n *value%ab=value%a$"
)


def direction_names(count: int) -> tuple[str, ...]:
    return ("b",) if count == 1 else tuple(f"b{i}" for i in range(1, count + 1))


def _split_arguments(text: str) -> list[str]:
    items = [""]
    depth = 0
    for character in text:
        depth += {"(": 1, ")": -1}.get(character, 0)
        if character == "," and depth == 0:
            items.append("")
        else:
            items[-1] += character
    return [item.strip() for item in items]


def _keep_directions(line: str, names: tuple[str, ...]) -> str:
    """List every direction in each MAX over the derivatives of some values."""
    result = ""
    while "max(" in line:
        head, line = line.split("max(", 1)
        end = 0
        depth = 1
        while depth:
            depth += {"(": 1, ")": -1}.get(line[end], 0)
            end += 1
        arguments: list[str] = []
        for argument in _split_arguments(line[: end - 1]):
            argument = argument.replace("&", "").strip()
            if re.search(r"%ab?\b", argument):
                continue
            arguments += dict.fromkeys(
                re.sub(r"%b\b", f"%{name}", argument) for name in names
            )
        name = "max" if len(arguments) > 1 else ""
        result += f"{head}{name}({', '.join(arguments)})"
        line = line[end:]
    return result + line


def _replace_procedure(text: str, name: str, replacement: str) -> str:
    text, count = re.subn(
        rf"(?ms)^  (?:elemental function|function|subroutine) {name}\(.*?"
        r"^  end (?:function|subroutine)\n",
        lambda _: replacement,
        text,
    )
    if count != 1:
        raise ValueError(f"dual2_mod has {count} definitions of {name}")
    return text


def first_order_module(count: int, module_name: str) -> str:
    """Return dual2_mod with ``count`` first-order directions."""
    names = direction_names(count)
    text = DUAL2_SOURCE.read_text(encoding="utf-8")
    text = _replace_procedure(text, "pow_dd", _POWER)
    text = _replace_procedure(text, "potlibc_dsyev", _EIGENVALUES)
    text = _replace_procedure(text, "lowest_eigenvalue", _LOWEST_EIGENVALUE)
    text = re.sub(r"(?m)^( *\w+)%a = (.*)\n\1%b = \w+%a$", r"\1%b = \2", text)
    text = re.sub(r"&[ \t]*\n[ \t]*", "", text)
    lines: list[str] = []
    for line in text.splitlines():
        if line.strip() == "real(c_double) :: re, a, b, ab":
            lines.append(f"    real(c_double) :: {', '.join(('re',) + names)}")
            continue
        constructor = re.fullmatch(r"(\s*)(\w+) = dual2\((.*)\)", line)
        if constructor:
            indent, target, arguments = constructor.groups()
            value, _, tangent, _ = _split_arguments(arguments)
            lines.append(f"{indent}{target}%re = {value}")
            line = f"{indent}{target}%b = {tangent}"
        line = re.sub(r"\w+%a == 0d0 \.and\. ", "", line)
        line = re.sub(r" \.and\. \w+%ab == 0d0", "", line)
        if re.search(r"%b\b", line) and "max(" in line:
            lines.append(_keep_directions(line, names))
            continue
        if re.search(r"%ab?\b", line):
            if not re.match(r"\s*(?:if \([^()]*\) )?\w+%ab? = ", line):
                raise ValueError(f"no first-order form of {line.strip()!r}")
            continue
        test = re.match(r"\s*is_constant = (\w+)%b == 0d0$", line)
        if test:
            condition = " .and. ".join(
                f"{test.group(1)}%{name} == 0d0" for name in names
            )
            lines.append(f"    is_constant = {condition}")
        elif "%b" in line:
            lines += [re.sub(r"%b\b", f"%{name}", line) for name in names]
        else:
            lines.append(line)
    return rename_module("\n".join(lines) + "\n", module_name)


def second_order_module(module_name: str) -> str:
    return rename_module(DUAL2_SOURCE.read_text(encoding="utf-8"), module_name)


def rename_module(text: str, module_name: str) -> str:
    return re.sub(r"\bdual2_mod\b", module_name, text)


def first_order_source(text: str, count: int) -> str:
    """Give the constructors and seeds of a dual2 source their first-order form."""
    names = direction_names(count)
    text = text.replace(_SEEDS, "largest_seeds(reshape(coords,[size(coords)]))")
    text = _DISTANCE_SEEDS.sub(r"largest_seeds(\1)", text)
    text = text.replace(
        _TURNS,
        "maxval(abs([" + ",".join(f"value%{n}-pengygs%{n}" for n in names)
        + "])),0d0",
    )
    text = _NO_SLOPE.sub(
        lambda match: "\n".join(
            f"{match[1]}value%{name}={match[2]}" for name in names
        ),
        text,
    )
    zeros = ",0d0" * count
    return re.sub(
        r"(?i)(?<=\w|\)|\.),\s*0(?:\.0*)?d0,\s*0(?:\.0*)?d0,\s*0(?:\.0*)?d0\s*\)",
        f"{zeros})",
        text,
    )
