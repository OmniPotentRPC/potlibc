#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Rohit Goswami
# SPDX-License-Identifier: BSD-3-Clause
"""Compare the derived first-order arithmetic with the module it comes from.

``tools/arithmetic.py`` turns ``src/dual2_mod.f90`` into a type that carries
several directions. One program is built with both types: with ``dual2`` it takes
one direction in each pass, with the derived type all of them in one pass. Every
value and slope has to be the same number.
"""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "tools"))
from arithmetic import direction_names, first_order_module  # noqa: E402

DIRECTIONS = 3
VALUES = (0.0, -0.0, 1.0, -1.0, 0.37, -0.37, 2.5, -2.5, 3.0, 800.0)
# The first operand moves along two directions, the second along one, so that
# each rule for a constant operand is met with and without a moving partner.
SEEDS = ((1.0, 0.0, -2.0), (0.0, 0.0, 3.0))
EXPRESSIONS = (
    "x+y", "x-y", "x*y", "x/y", "x**y", "x+1.5d0", "1.5d0-x", "2d0*x", "x/3d0",
    "3d0/x", "x**2", "x**3", "x**(-1)", "x**0", "x**2d0", "x**0.5d0", "x**1.5d0",
    "2d0**x", "-x", "sqrt(x)", "exp(x)", "exp(-x)", "log(x)", "log10(x)",
    "abs(x)", "sin(x)", "cos(x)", "tan(x)", "sinh(x)", "cosh(x)", "tanh(x)",
    "acos(x)", "asin(x)", "atan(x)", "atan2(x,y)", "erf(x)", "erfc(x)",
    "min(x,y)", "max(x,y)", "min(x,1d0)", "max(x,1d0)", "sign(x,y)",
    "mod(x,y)", "dot_product([x,y],[y,x])", "maxval([x,y])", "minval([x,y])",
    "square_of_shifted_abs(x,y)", "mean_size_of_torsions(x,y)",
    "angle_at_kink(x,y,x,y,x)", "angle_at_kink(x,2d0,y,1d0,1d0)",
    "slope_at_kink(y,x,y,x,1d0,1d0)", "tilt_at_kink(x,y,1d0)",
    "slope_at_fold(y,x,y,x)", "tilt_at_kink(x,y,x)",
    "straight_bend(x,y,1d0,1d0)", "term_at_tie(x,y,1d0)", "normal(x,y)",
    "between_branches(x,y,1d0,1d-9)", "limit(x,y)", "torsion(x,y)",
    "half_turn(x,y)",
    "lowest_eigenvalue(reshape([x,y,y,2d0-x],[2,2]),{seeds})",
)


# The normal and the torsion are those of atoms in line where y is zero.
_FUNCTIONS = """\
type(dual2) function normal(x,y)
  type(dual2), intent(in) :: x,y
  type(dual2) :: cx,cy,cz,norm,one,zero
  one=1d0
  zero=0d0
  cx=x*y
  cy=x-y
  cz=x+y
  norm=y
  call plane_at_line(cx,cy,cz,norm,one,zero,zero,one,y,zero,one,zero,zero,x,y)
  normal=cx+2d0*cy+3d0*cz+4d0*norm
end function
type(dual2) function limit(x,y)
  type(dual2), intent(in) :: x,y
  limit=x
  call same_limit(limit,y)
end function
type(dual2) function torsion(x,y)
  type(dual2), intent(in) :: x,y
  type(dual2) :: atoms(12)
  atoms=0d0
  atoms(1)=1d0
  atoms(2)=x
  atoms(3)=1d-4*y
  atoms(7)=2d0
  atoms(10)=3d0
  atoms(11)=y
  atoms(12)=1d-4*x
  torsion=5d0
  if (torsion_at_line(torsion,atoms,[1,2,3,4])) torsion=2d0*torsion
end function
type(dual2) function half_turn(x,y)
  type(dual2), intent(in) :: x,y
  type(dual2) :: atoms(12)
  atoms=0d0
  atoms(2)=1d0
  atoms(7)=1d0
  atoms(10)=1d0
  atoms(11)=-1d0
  half_turn=x*y
  if (.not.torsion_at_half_turn(half_turn,atoms)) half_turn=0d0
end function
"""
# The plugin supplies this procedure.
_JUMP = """\
subroutine potlibc_discontinuous() bind(c,name="potlibc_discontinuous_")
end subroutine
"""

# These look for a kink in all directions of a pass at once.
SHARED = {"normal(x,y)", "between_branches(x,y,1d0,1d-9)", "limit(x,y)"}


def _program(
    module: str, names: tuple[str, ...], seeds: tuple[range, ...], sizes: str
) -> str:
    """Print every value, then its slopes, for each pass over the directions."""
    lines = ["program compare", f"use {module}", "implicit none", "type(dual2) :: x,y,z"]
    lines += ["x=0d0", "y=0d0"]
    for directions in seeds:
        for name, direction in zip(names, directions):
            lines += [f"x%{name}={SEEDS[0][direction]}d0"]
            lines += [f"y%{name}={SEEDS[1][direction]}d0"]
        lines += ["call table(x,y)"]
    lines += ["contains", "subroutine table(xin,yin)", "type(dual2) :: xin,yin"]
    lines += [f"real(8) :: values({len(VALUES)})", "integer :: i,j"]
    lines += [f"values=[{','.join(f'{value}d0' for value in VALUES)}]"]
    lines += ["do i=1,size(values)", "do j=1,size(values)"]
    lines += ["x=xin", "y=yin", "x%re=values(i)", "y%re=values(j)"]
    for expression in EXPRESSIONS:
        slopes = ",".join(f"z%{name}" for name in names)
        lines += [f"z={expression.format(seeds=sizes)}", f"print '(*(z16.16,1x))',z%re,{slopes}"]
    lines += ["end do", "end do", "end subroutine", _FUNCTIONS, "end program"]
    return "\n".join(lines) + "\n" + _JUMP


def _rgsafemath_flags() -> tuple[list[str], list[str]]:
    cflags: list[str] = []
    ldflags: list[str] = []
    inc = os.environ.get("POTLIBC_RGSM_INCLUDE")
    if not inc:
        subproj_inc = ROOT / "subprojects" / "rgsafemath" / "include"
        if subproj_inc.is_dir():
            inc = str(subproj_inc)
    if inc:
        cflags.append(f"-I{inc}")
    lib = os.environ.get("POTLIBC_MATH_LIB")
    if lib:
        lib_path = Path(lib).resolve()
        ldflags.extend([str(lib_path), f"-Wl,-rpath,{lib_path.parent}"])
    else:
        build_root = Path(
            os.environ.get("POTLIBC_PLUGIN_DIR", str(ROOT / "build"))
        ).resolve()
        candidates = sorted(build_root.glob("libpotlib_rgsafemath.so*"))
        if candidates:
            lib_path = candidates[0].resolve()
            ldflags.extend([str(lib_path), f"-Wl,-rpath,{lib_path.parent}"])
        else:
            cflags.extend(
                subprocess.check_output(
                    ["pkg-config", "--cflags", "rgsafemath"], text=True
                ).split()
            )
            ldflags.extend(
                subprocess.check_output(
                    ["pkg-config", "--libs", "rgsafemath"], text=True
                ).split()
            )
    return cflags, ldflags


def _table(directory: Path, name: str, module: str, program: str) -> list[list[str]]:
    build = directory / name
    build.mkdir()
    (build / "module.f90").write_text(module)
    (build / "program.f90").write_text(program)
    cflags, ldflags = _rgsafemath_flags()
    subprocess.run(
        [
            "gfortran", "-O0", "-ffree-line-length-none", *cflags,
            "module.f90", "program.f90", str(ROOT / "src" / "kink.c"),
            *ldflags, "-llapack", "-o", "compare",
        ],
        cwd=build, check=True,
    )
    output = subprocess.run(
        ["./compare"], cwd=build, check=True, capture_output=True, text=True
    ).stdout
    return [line.split() for line in output.splitlines()]


def _is_nan(bits: str) -> bool:
    return int(bits, 16) & ((1 << 63) - 1) > 0x7FF << 52


def _same(left: str, right: str) -> bool:
    """Compare bit patterns; the signs of zeros and of NaNs do not matter."""
    a, b = int(left, 16), int(right, 16)
    magnitude = (1 << 63) - 1
    infinity = 0x7FF << 52
    if a & magnitude == b & magnitude == 0:
        return True
    return a == b or min(a & magnitude, b & magnitude) > infinity


def main() -> int:
    with tempfile.TemporaryDirectory() as temporary:
        directory = Path(temporary)
        reference = _table(
            directory, "dual2", (ROOT / "src" / "dual2_mod.f90").read_text(),
            _program(
                "dual2_mod", ("b",),
                tuple(range(d, d + 1) for d in range(DIRECTIONS)),
                "maxval(abs([x%a,y%a])),maxval(abs([x%b,y%b]))",
            ),
        )
        derived = _table(
            directory, "lanes", first_order_module(DIRECTIONS, "lanes_mod"),
            _program(
                "lanes_mod", direction_names(DIRECTIONS), (range(DIRECTIONS),),
                "largest_seeds([x,y])",
            ),
        )
    failures = 0
    # The first direction leaves the exponent of x**y alone, so its pass holds
    # the power itself instead of an exponential.
    for index, row in enumerate(derived):
        expected = [reference[index][0]] + [
            reference[index + d * len(derived)][1] for d in range(DIRECTIONS)
        ]
        pair, expression = divmod(index, len(EXPRESSIONS))
        if EXPRESSIONS[expression] in SHARED and any(map(_is_nan, expected[1:])):
            expected[1:] = [next(filter(_is_nan, expected))] * DIRECTIONS
        if not all(map(_same, row, expected)):
            x, y = (VALUES[i] for i in divmod(pair, len(VALUES)))
            print(f"{EXPRESSIONS[expression]} at x={x}, y={y}: {row} not {expected}")
            failures += 1
    if len(reference) != DIRECTIONS * len(derived) or not derived:
        print("the programs printed tables of different sizes")
        failures += 1
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
