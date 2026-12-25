! SPDX-FileCopyrightText: 2026 Rohit Goswami
! SPDX-License-Identifier: BSD-3-Clause
program test_dual2
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use dual2_mod
  implicit none

  type(dual2) :: x, y, z, matrix(2,2)

  x = dual2(0d0, 1d0, -2d0, 3d0)
  z = sqrt(x)
  call expect(z, 0d0, 0d0, 0d0, 0d0, "sqrt zero subgradient")

  ! The cube of this root is zero.
  z = sqrt(scale(1d0, -800)*dual2(1d0, 2d0, 3d0, 4d0))*scale(1d0, 400)
  call expect(z, 1d0, 1d0, 1.5d0, 0.5d0, "sqrt of a tiny value")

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

  x = dual2(1000d0, 0d0, 0d0, 0d0)
  z = exp(x)
  if (ieee_is_finite(z%re)) error stop "exp overflow primal hidden"
  if (z%a /= 0d0 .or. z%b /= 0d0 .or. z%ab /= 0d0) &
    error stop "exp constant tangent is nonzero"

  ! The eigenvalues are -5 and 5 with the derivatives (3*3+4*4)/5 of the radius
  matrix(1,1) = dual2(3d0, 3d0, 0d0, 0d0)
  matrix(2,2) = -matrix(1,1)
  matrix(1,2) = dual2(4d0, 0d0, 5d0, 0d0)
  matrix(2,1) = matrix(1,2)
  z = lowest_eigenvalue(matrix, 1d0, 1d0)
  call expect_near(z, -5d0, -1.8d0, -4d0, 1.44d0, "lowest of two states")
  matrix%re = 0d0
  z = lowest_eigenvalue(matrix, 1d0, 1d0)
  if (z%re /= 0d0 .or. ieee_is_finite(z%a) .or. ieee_is_finite(z%b) .or. &
      ieee_is_finite(z%ab)) error stop "a crossing has a derivative"
  matrix(2,2) = dual2(0d0, 3d0, 0d0, 0d0)
  matrix(1,2) = dual2(0d0, 0d0, 0d0, 0d0)
  matrix(2,1) = matrix(1,2)
  z = lowest_eigenvalue(matrix, 1d0, 1d0)
  call expect_near(z, 0d0, 3d0, 0d0, 0d0, "states that change alike")

contains

  subroutine expect_near(value, re, a, b, ab, label)
    type(dual2), intent(in) :: value
    double precision, intent(in) :: re, a, b, ab
    character(len=*), intent(in) :: label

    if (.not. maxval(abs([value%re - re, value%a - a, value%b - b, &
        value%ab - ab])) < 1d-14) then
      write(*, '(a,4(1x,es24.16))') trim(label), value%re, value%a, &
        value%b, value%ab
      error stop "eigenvalue mismatch"
    end if
  end subroutine expect_near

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
