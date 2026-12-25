! SPDX-FileCopyrightText: 2026 Rohit Goswami
! SPDX-License-Identifier: BSD-3-Clause
program test_dual2
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use dual2_mod
  implicit none

  type(dual2) :: x, y, z, first(3), second(3)

  x = dual2(0d0, 1d0, -2d0, 3d0)
  z = sqrt(x)
  call expect(z, 0d0, 0d0, 0d0, 0d0, "sqrt zero subgradient")

  x = dual2(-0d0, 1d0, -2d0, 3d0)
  z = abs(x)
  call expect(z, 0d0, 0d0, 0d0, 0d0, "abs signed-zero subgradient")

  x = dual2(-2d0, 3d0, 5d0, 7d0)
  y = dual2(1d0, 0d0, 0d0, 0d0)
  z = sign(x, y)
  call expect(z, 2d0, -3d0, -5d0, -7d0, "sign positive selector")
  y%re = -1d0
  z = sign(x, y)
  call expect(z, -2d0, 3d0, 5d0, 7d0, "sign negative selector")

  x = dual2(-2d0, 1d0, 2d0, 3d0)
  z = x**2d0
  call expect(z, 4d0, -4d0, -8d0, -8d0, "integral real power")
  x = dual2(0d0, 1d0, 2d0, 3d0)
  z = x**0
  call expect(z, 1d0, 0d0, 0d0, 0d0, "zero power")

  z = x**2d0
  call expect(z, 0d0, 0d0, 0d0, 4d0, "real square at zero")
  z = x**2.0
  call expect(z, 0d0, 0d0, 0d0, 4d0, "single-precision square at zero")
  z = x**dual2(2d0, 0d0, 0d0, 0d0)
  call expect(z, 0d0, 0d0, 0d0, 4d0, "constant dual square at zero")
  z = x**1d0
  call expect(z, 0d0, 1d0, 2d0, 3d0, "real first power at zero")
  z = x**3d0
  call expect(z, 0d0, 0d0, 0d0, 0d0, "real cube at zero")
  z = x**0.5d0
  call expect(z, 0d0, 0d0, 0d0, 0d0, "square-root power at zero")
  z = x**1.5d0
  call expect(z, 0d0, 0d0, 0d0, 0d0, "three-halves power at zero")
  z = x**2.5d0
  call expect(z, 0d0, 0d0, 0d0, 0d0, "five-halves power at zero")

  x = exp(dual2(800d0, 1d0, 2d0, 3d0))
  z = tanh(x)
  call expect(z, 1d0, 0d0, 0d0, 0d0, "tanh of an overflowed argument")
  z = 1d0/(1d0 + x)
  call expect(z, 0d0, 0d0, 0d0, 0d0, "real over an overflowed argument")
  z = dual2(3d0, 1d0, 2d0, 3d0)/x
  call expect(z, 0d0, 0d0, 0d0, 0d0, "dual over an overflowed argument")
  z = acos(dual2(1d0, 0d0, 0d0, 0d0))
  call expect(z, 0d0, 0d0, 0d0, 0d0, "acos of a clipped cosine")
  z = asin(dual2(0d0, 0d0, 0d0, 0d0))
  call expect(z, 0d0, 0d0, 0d0, 0d0, "asin of a constant")
  y = dual2(2d0**(-400), 2d0**(-400), 2d0**(-400), 0d0)
  z = y/y
  call expect(z, 1d0, 0d0, 0d0, 0d0, "quotient of tiny values")
  z = 2d0**(-400)/y
  call expect(z, 1d0, -1d0, -1d0, 2d0, "real over a tiny value")

  x = dual2(1d0, 1d0, 2d0, 3d0)
  z = min(1d0, x)
  call expect(z, 1d0, 0d0, 0d0, 0d0, "min constant-bound tie")
  z = min(x, 1d0)
  call expect(z, 1d0, 0d0, 0d0, 0d0, "min dual-first constant-bound tie")
  z = min(x, 1.0)
  call expect(z, 1d0, 0d0, 0d0, 0d0, "min real constant-bound tie")
  z = min(x, 1)
  call expect(z, 1d0, 0d0, 0d0, 0d0, "min integer constant-bound tie")
  x%re = -1d0
  z = max(-1d0, x)
  call expect(z, -1d0, 0d0, 0d0, 0d0, "max constant-bound tie")
  z = max(x, -1d0)
  call expect(z, -1d0, 0d0, 0d0, 0d0, "max dual-first constant-bound tie")
  z = max(x, -1.0)
  call expect(z, -1d0, 0d0, 0d0, 0d0, "max real constant-bound tie")
  z = max(x, -1)
  call expect(z, -1d0, 0d0, 0d0, 0d0, "max integer constant-bound tie")

  x = dual2(-1.5d0, 1d0, 2d0, 3d0)
  z = dble(x)
  call expect(z, -1.5d0, 1d0, 2d0, 3d0, "dble keeps derivatives")
  z = real(x)
  call expect(z, -1.5d0, 1d0, 2d0, 3d0, "real keeps derivatives")

  x = dual2(0d0, 1d0, -2d0, 3d0)
  z = square_of_shifted_abs(x, dual2(0.5d0, 0d0, 0d0, 0d0))
  call expect(z, 0.25d0, 0d0, 0d0, -4d0, "shifted square at zero")
  x%re = -1d0
  z = square_of_shifted_abs(x, dual2(0.5d0, 0d0, 0d0, 0d0))
  call expect(z, 2.25d0, -3d0, 6d0, -13d0, "shifted square of a negative value")

  x = dual2(0d0, 1d0, 2d0, 3d0)
  z = mean_size_of_torsions(x, -x)
  call expect(z, 0d0, 1d0, 2d0, 3d0, "torsion at the flat molecule")
  x%re = 0.25d0
  y = dual2(-0.75d0, 1d0, 1d0, 1d0)
  z = mean_size_of_torsions(x, y)
  call expect(z, 0.5d0, 0d0, 0.5d0, 1d0, "mean size of two torsions")

  first = dual2(0d0, 0d0, 0d0, 0d0)
  first(1)%re = 1d0
  second = first
  second(1)%re = 2d0
  second(2) = dual2(0d0, 1d0, 1d0, 0d0)
  z = angle_squared(first, second)
  call expect(z, 0d0, 0d0, 0d0, 0.5d0, "squared angle of parallel vectors")
  second(1)%re = 0d0
  second(2) = dual2(1d0, 0d0, 0d0, 0d0)
  z = angle_squared(first, second)
  if (abs(z%re - acos(0d0)**2) > 1d-15) error stop "squared right angle"

  x = dual2(1000d0, 0d0, 0d0, 0d0)
  z = exp(x)
  if (ieee_is_finite(z%re)) error stop "exp overflow primal hidden"
  if (z%a /= 0d0 .or. z%b /= 0d0 .or. z%ab /= 0d0) &
    error stop "exp constant tangent is nonzero"

contains

  subroutine expect(value, re, a, b, ab, label)
    type(dual2), intent(in) :: value
    double precision, intent(in) :: re, a, b, ab
    character(len=*), intent(in) :: label

    if (value%re /= re .or. value%a /= a .or. value%b /= b .or. &
        value%ab /= ab) then
      write(*, '(a,4(1x,es24.16))') trim(label), value%re, value%a, &
        value%b, value%ab
      error stop "dual edge-case mismatch"
    end if
  end subroutine expect
end program test_dual2
