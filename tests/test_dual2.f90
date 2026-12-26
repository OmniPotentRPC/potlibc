! SPDX-FileCopyrightText: 2026 Rohit Goswami
! SPDX-License-Identifier: BSD-3-Clause
program test_dual2
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, &
    ieee_quiet_nan, ieee_value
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
  ! The bend f*(angle - rest)**2 at a cosine that is 1 or -1 up to rounding.
  x = dual2(-1d0 + 2d0**(-51), 1d0, 2d0, 3d0)
  z = angle_at_kink(x, 1.9d0, 1d0, 1d0, 1d0)
  if (abs(z%re - acos(-1d0)) > 1d-7) error stop "angle at a kink"
  if (.not. (ieee_is_nan(z%a) .and. ieee_is_nan(z%b) .and. &
             ieee_is_nan(z%ab))) error stop "derivative at a kink"
  x%re = 1d0 + 2d0**(-52)
  z = angle_at_kink(x, 1.9d0, 1d0, 1d0, 1d0)
  if (z%re /= 0d0 .or. .not. ieee_is_nan(z%a)) error stop "kink at zero degrees"
  z = angle_at_kink(x, 1.9d0, 0d0, 1d0, 1d0)
  call expect(z, 0d0, 0d0, 0d0, 0d0, "bend without strength")
  x%re = -1d0 + 2d0**(-49)
  y = acos(x)
  z = angle_at_kink(x, 1.9d0, 1d0, 1d0, 1d0)
  call expect(z, y%re, y%a, y%b, y%ab, "angle next to a kink")
  ! acos(-abs(c)) turns at c = 0.
  y = dual2(1.9d0, 0d0, 0d0, 0d0)
  x%re = 2d0**(-48)
  z = tilt_at_kink(x, y, 1d0)
  if (abs(z%re - acos(0d0)) > 1d-13 .or. .not. ieee_is_nan(z%b)) &
    error stop "bond in a plane"
  z = slope_at_fold(x, x, y, y)
  if (.not. ieee_is_nan(z%re)) error stop "slope of a bond in a plane"
  ! At rest in the plane there is no kink, and the square has a curvature.
  y = dual2(acos(0d0), 0d0, 0d0, 0d0)
  x%re = 0d0
  z = tilt_at_kink(x, y, dual2(1d0, 0d0, 0d0, 0d0)) - y
  z = z*z
  call expect(z, 0d0, 0d0, 0d0, 2d0*x%a*x%b, "bond at rest in a plane")
  z = tilt_at_kink(dual2(ieee_value(0d0, ieee_quiet_nan), 0d0, 0d0, 0d0), &
                   y, y)
  if (.not. ieee_is_nan(z%re)) error stop "plane of three points in line"
  x%re = 0.5d0
  y = acos(-x)
  z = tilt_at_kink(x, y, 1d0)
  call expect(z, y%re, y%a, y%b, y%ab, "bond next to a plane")
  ! (pi - acos(c))**2 is 2*(1 + c) + (1 + c)**2/3 + ... at c = -1.
  x%re = -1d0
  y = dual2(1d0, 0d0, 0d0, 0d0)
  z = straight_bend(x, y, 1d0, 1d0)
  call expect(z, 0d0, 2d0, 4d0, 6d0 + 2d0*(2d0/3d0), "straight bend at rest")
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

  ! Rounding can take the cosine of atoms in line past 1.
  z = acos(dual2(1d0+4d0*epsilon(1d0), 0d0, 0d0, 0d0))
  call expect(z, 0d0, 0d0, 0d0, 0d0, "angle of a rounded cosine")
  z = acos(dual2(-1d0-4d0*epsilon(1d0), 1d0, 1d0, 0d0))
  if (z%re /= acos(-1d0) .or. ieee_is_finite(z%a)) &
    error stop "a straight angle has a derivative"
  z = acos(dual2(1d0+1d-10, 0d0, 0d0, 0d0))
  if (.not. ieee_is_nan(z%re)) error stop "a wrong cosine has an angle"
  call test_line_limits()
  call test_half_turns()

contains

  ! Atoms in line have no normal and no torsion, and all four ways off the line
  ! must give another one. Other shapes must keep what the source computed.
  subroutine test_line_limits()
    type(dual2) :: atoms(12), normal(3), angle
    double precision :: found(4)
    integer :: way

    atoms = dual2(0d0, 0d0, 0d0, 0d0)
    atoms%re = [1d0, 0d0, 0d0, 0d0, 0d0, 0d0, 0d0, 0d0, 2d0, 0d0, 1d0, 3d0]
    angle = dual2(7d0, 1d0, 2d0, 3d0)
    if (torsion_at_line(angle, atoms, [1, 2, 3, 4])) &
      error stop "four atoms with a torsion are in line"
    call expect(angle, 7d0, 1d0, 2d0, 3d0, "torsion away from a line")
    if (line_ways /= 1) error stop "no atoms were in line"
    atoms(1:3)%re = [0d0, 0d0, -1d0]
    do way = 0, 3
      line_way = way
      if (.not. torsion_at_line(angle, atoms, [1, 2, 3, 4])) &
        error stop "a torsion about atoms in line"
      found(way+1) = angle%re
      if (.not. normal_at_line(atoms(1:3), atoms(4:6), atoms(7:9), [1, 2, 3], &
        normal)) error stop "a normal of atoms in line"
      if (abs(norm2(normal%re)-1d0) > 1d-14 .or. abs(normal(3)%re) > 1d-14) &
        error stop "the normal is not perpendicular to the line"
    end do
    line_way = 0
    if (line_ways /= 4) error stop "atoms in line were not reported"
    if (abs(abs(found(2)-found(1))-acos(-1d0)) > 1d-12 .or. &
      abs(abs(found(4)-found(3))-acos(-1d0)) > 1d-12 .or. &
      abs(found(3)-found(1)) < 0.1d0) error stop "the ways off a line agree"
  end subroutine test_line_limits

  ! Torsions of 180 degrees must take the sign that the adapter asks for, and keep
  ! their derivatives. No other torsion may change.
  subroutine test_half_turns()
    type(dual2) :: x(12), angle
    double precision :: pi, last(3, 3)
    integer :: signs, shape

    pi = acos(-1d0)
    x = dual2(0d0, 0d0, 0d0, 0d0)
    x%re = [1d0, 1d0, 0d0, 0d0, 0d0, 0d0, 0d0, 0d0, 2d0, 0d0, 0d0, 0d0]
    ! A torsion of zero, one next to 180 degrees, and three atoms in line.
    last(:, 1) = [1d0, 1d0, 3d0]
    last(:, 2) = [-1d0, -1d0-1d-12, 3d0]
    last(:, 3) = [0d0, 0d0, 3d0]
    do shape = 1, 3
      x(10:12)%re = last(:, shape)
      angle = dual2(3d0, 1d0, 2d0, 3d0)
      if (torsion_at_half_turn(angle, x) .or. half_turns /= 0) &
        error stop "a torsion that is not 180 degrees was counted"
      call expect(angle, 3d0, 1d0, 2d0, 3d0, "torsion that is not 180 degrees")
    end do
    x(10:12)%re = [-1d0, -1d0, 3d0]
    do signs = 0, 3
      half_turns = 0
      turn_signs = signs
      angle = dual2(-pi, 1d0, 2d0, 3d0)
      if (.not. torsion_at_half_turn(angle, x)) error stop "no torsion of 180 degrees"
      call expect(angle, merge(-pi, pi, btest(signs, 0)), 1d0, 2d0, 3d0, "first turn")
      angle = dual2(pi, 1d0, 2d0, 3d0)
      if (.not. torsion_at_half_turn(angle, x)) error stop "no torsion of 180 degrees"
      call expect(angle, merge(-pi, pi, btest(signs, 1)), 1d0, 2d0, 3d0, "second turn")
      if (half_turns /= 2) error stop "a torsion of 180 degrees was not counted"
    end do
    half_turns = 0
    turn_signs = 0
  end subroutine test_half_turns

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
