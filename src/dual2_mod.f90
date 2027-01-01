! SPDX-FileCopyrightText: 2026 Rohit Goswami
! SPDX-License-Identifier: BSD-3-Clause
! Two-direction forward-mode arithmetic with the mixed epsilon_a*epsilon_b term.
module dual2_mod
  use iso_c_binding, only: c_double, c_int, c_size_t
  use ieee_arithmetic, only: ieee_quiet_nan, ieee_value
  implicit none

  type :: dual2
    sequence
    real(c_double) :: re, a, b, ab
  end type

  ! A quotient whose denominator lies outside this range is differentiated
  ! without powers of the denominator, which would overflow or underflow.
  real(c_double), parameter, private :: smallest_power_base = 1d-100
  real(c_double), parameter, private :: largest_power_base = 1d150

  ! `line_ways` is above 1 if the source needed a plane, torsion or axis that atoms
  ! in line do not have. It is the number of ways off the line to compare, and
  ! `line_way` is the one that stood in for the missing direction.
  integer :: line_ways = 1, line_way = 0
  ! The sine of an angle from an inverse cosine loses digits close to a line. It
  ! has ten of them at this angle, in rad. Below it the next routines take the
  ! sine from the cross product, which keeps all.
  real(c_double), parameter :: near_line = 1d-3
  ! `half_turns` counts the torsions of exactly 180 degrees that the source uses as
  ! a number. Bit k-1 of `turn_signs` tells whether the k-th one is -180 instead.
  integer :: half_turns = 0, turn_signs = 0
  private :: way_off_line, cross_r, cross_d, sine_r, rounded_cosine, near_line, no_slope

  interface assignment(=)
    module procedure assign_r, assign_s, assign_i
  end interface
  interface operator(+)
    module procedure add_dd, add_dr, add_rd, add_ds, add_sd, add_di, add_id, pos_d
  end interface
  interface operator(-)
    module procedure sub_dd, sub_dr, sub_rd, sub_ds, sub_sd, sub_di, sub_id, neg_d
  end interface
  interface operator(*)
    module procedure mul_dd, mul_dr, mul_rd, mul_ds, mul_sd, mul_di, mul_id
  end interface
  interface operator(/)
    module procedure div_dd, div_dr, div_rd, div_ds, div_sd, div_di, div_id
  end interface
  interface operator(**)
    module procedure pow_di, pow_dr, pow_ds, pow_dd, pow_rd, pow_sd
  end interface
  interface operator(<)
    module procedure lt_dd, lt_dr, lt_rd, lt_ds, lt_sd, lt_di, lt_id
  end interface
  interface operator(<=)
    module procedure le_dd, le_dr, le_rd, le_ds, le_sd, le_di, le_id
  end interface
  interface operator(>)
    module procedure gt_dd, gt_dr, gt_rd, gt_ds, gt_sd, gt_di, gt_id
  end interface
  interface operator(>=)
    module procedure ge_dd, ge_dr, ge_rd, ge_ds, ge_sd, ge_di, ge_id
  end interface
  interface operator(==)
    module procedure eq_dd, eq_dr, eq_rd, eq_ds, eq_sd, eq_di, eq_id
  end interface
  interface operator(/=)
    module procedure ne_dd, ne_dr, ne_rd, ne_ds, ne_sd, ne_di, ne_id
  end interface
  interface sqrt
    module procedure sqrt_d
  end interface
  interface exp
    module procedure exp_d
  end interface
  interface log
    module procedure log_d
  end interface
  interface log10
    module procedure log10_d
  end interface
  interface abs
    module procedure abs_d
  end interface
  interface sin
    module procedure sin_d
  end interface
  interface cos
    module procedure cos_d
  end interface
  interface tan
    module procedure tan_d
  end interface
  interface tanh
    module procedure tanh_d
  end interface
  interface sinh
    module procedure sinh_d
  end interface
  interface cosh
    module procedure cosh_d
  end interface
  interface acos
    module procedure acos_d
  end interface
  interface angle_at_kink
    module procedure angle_at_kink_ddddd, angle_at_kink_dddrr, &
      angle_at_kink_ddrrr, angle_at_kink_drdrr, angle_at_kink_drrrr
  end interface
  interface slope_at_kink
    module procedure slope_at_kink_dddddd, slope_at_kink_ddddrr
  end interface
  interface slope_at_fold
    module procedure slope_at_fold_dddd
  end interface
  interface straight_bend
    module procedure straight_bend_ddrr
  end interface
  interface between_branches
    module procedure between_branches_ddrr
  end interface
  interface tilt_at_kink
    module procedure tilt_at_kink_ddd, tilt_at_kink_ddr
  end interface
  interface plane_at_line
    module procedure plane_at_line_d
  end interface
  interface no_torsion
    module procedure no_torsion_d
  end interface
  interface
    pure integer(c_int) function potlibc_kink_kind(cosine, rest, factor) bind(c)
      import c_double, c_int
      real(c_double), value :: cosine, rest, factor
    end function
    pure integer(c_int) function potlibc_branch_kind(step, hartree, gap, width) &
      bind(c)
      import c_double, c_int
      real(c_double), value :: step, hartree, gap, width
    end function
    pure integer(c_int) function potlibc_half_turn(first, axis, last) bind(c)
      import c_double, c_int
      real(c_double), intent(in) :: first(3), axis(3), last(3)
    end function
    pure integer(c_int) function potlibc_fold_kind(cosine, rest, factor) bind(c)
      import c_double, c_int
      real(c_double), value :: cosine, rest, factor
    end function
    integer(c_int) function potlibc_plane_kind(a, b, bond, strength, slope) &
      bind(c)
      import c_double, c_int
      real(c_double), intent(in) :: a(3), b(3), bond(3)
      real(c_double), value :: strength, slope
    end function
    integer(c_int) function potlibc_torsion_kind(first, axis, last, strength) &
      bind(c)
      import c_double, c_int
      real(c_double), intent(in) :: first(3), axis(3), last(3)
      real(c_double), value :: strength
    end function
    pure integer(c_int) function potlibc_only_energy() bind(c)
      import c_int
    end function
    pure integer(c_int) function potlibc_in_line(a, b) bind(c)
      import c_double, c_int
      real(c_double), intent(in) :: a(3), b(3)
    end function
    pure integer(c_int) function potlibc_limit_kind(step, change, size) bind(c)
      import c_double, c_int
      real(c_double), value :: step, change, size
    end function
    subroutine potlibc_discontinuous() bind(c, name="potlibc_discontinuous_")
    end subroutine
    pure integer(c_int) function potlibc_equally_near(first, second) bind(c)
      import c_double, c_int
      real(c_double), value :: first, second
    end function
    pure integer(c_int) function potlibc_choice_kind(step, slope) bind(c)
      import c_double, c_int
      real(c_double), value :: step, slope
    end function
    pure real(c_double) function rgsafemath_dot2(x, y, n) bind(c)
      import c_double, c_size_t
      real(c_double), intent(in) :: x(*), y(*)
      integer(c_size_t), value :: n
    end function
    pure real(c_double) function rgsafemath_blue_norm2(x, n) bind(c)
      import c_double, c_size_t
      real(c_double), intent(in) :: x(*)
      integer(c_size_t), value :: n
    end function
    pure real(c_double) function rgsafemath_exp_certified(x) bind(c)
      import c_double
      real(c_double), value :: x
    end function
    pure real(c_double) function rgsafemath_ln_certified(x) bind(c)
      import c_double
      real(c_double), value :: x
    end function
    pure real(c_double) function rgsafemath_log10_certified(x) bind(c)
      import c_double
      real(c_double), value :: x
    end function
    pure real(c_double) function rgsafemath_pow_certified(x, y) bind(c)
      import c_double
      real(c_double), value :: x, y
    end function
    pure real(c_double) function rgsafemath_sin_certified(x) bind(c)
      import c_double
      real(c_double), value :: x
    end function
    pure real(c_double) function rgsafemath_cos_certified(x) bind(c)
      import c_double
      real(c_double), value :: x
    end function
    pure real(c_double) function rgsafemath_tan_certified(x) bind(c)
      import c_double
      real(c_double), value :: x
    end function
    pure real(c_double) function rgsafemath_sinh_certified(x) bind(c)
      import c_double
      real(c_double), value :: x
    end function
    pure real(c_double) function rgsafemath_cosh_certified(x) bind(c)
      import c_double
      real(c_double), value :: x
    end function
    pure real(c_double) function rgsafemath_tanh_certified(x) bind(c)
      import c_double
      real(c_double), value :: x
    end function
    pure real(c_double) function rgsafemath_asin_certified(x) bind(c)
      import c_double
      real(c_double), value :: x
    end function
    pure real(c_double) function rgsafemath_acos_certified(x) bind(c)
      import c_double
      real(c_double), value :: x
    end function
    pure real(c_double) function rgsafemath_atan_certified(x) bind(c)
      import c_double
      real(c_double), value :: x
    end function
    pure real(c_double) function rgsafemath_atan2_certified(y, x) bind(c)
      import c_double
      real(c_double), value :: y, x
    end function
    pure real(c_double) function rgsafemath_erf_certified(x) bind(c)
      import c_double
      real(c_double), value :: x
    end function
    pure real(c_double) function rgsafemath_erfc_certified(x) bind(c)
      import c_double
      real(c_double), value :: x
    end function
  end interface
  interface asin
    module procedure asin_d
  end interface
  interface atan
    module procedure atan_d
  end interface
  interface atan2
    module procedure atan2_dd, atan2_dr, atan2_rd, atan2_ds, atan2_sd
  end interface
  interface erf
    module procedure erf_d
  end interface
  interface erfc
    module procedure erfc_d
  end interface
  interface min
    module procedure min_dd, min_dr, min_rd, min_ds, min_sd, min_di, min_id
  end interface
  interface max
    module procedure max_dd, max_dr, max_rd, max_ds, max_sd, max_di, max_id
  end interface
  interface minval
    module procedure minval_d
  end interface
  interface maxval
    module procedure maxval_d
  end interface
  interface sign
    module procedure sign_dd, sign_dr, sign_rd, sign_ds, sign_sd, sign_di, sign_id
  end interface
  interface mod
    module procedure mod_dd, mod_dr, mod_rd, mod_ds, mod_sd, mod_di, mod_id
  end interface
  interface nint
    module procedure nint_d
  end interface
  interface int
    module procedure int_d
  end interface
  interface dble
    module procedure dble_d
  end interface
  interface dot_product
    module procedure dot_product_dd
  end interface
  interface matmul
    module procedure matmul_dd_22, matmul_dd_21, matmul_dd_12
  end interface
  interface real
    module procedure dble_d
  end interface
  interface conjg
    module procedure conjg_d
  end interface

contains
  function minval_d(values) result(value)
    type(dual2), intent(in) :: values(:)
    type(dual2) :: value
    integer :: index
    value = values(1)
    do index = 2, size(values)
      value = min_dd(value, values(index))
    end do
  end function

  function maxval_d(values) result(value)
    type(dual2), intent(in) :: values(:)
    type(dual2) :: value
    integer :: index
    value = values(1)
    do index = 2, size(values)
      value = max_dd(value, values(index))
    end do
  end function

  function dot_product_dd(left, right) result(value)
    type(dual2), intent(in) :: left(:), right(:)
    type(dual2) :: value
    integer :: index
    value = constant_d(0d0)
    do index = 1, size(left)
      value = value + left(index) * right(index)
    end do
  end function

  function matmul_dd_22(left, right) result(value)
    type(dual2), intent(in) :: left(:,:), right(:,:)
    type(dual2) :: value(size(left,1),size(right,2))
    integer :: row, column, inner
    do column = 1, size(right,2)
      do row = 1, size(left,1)
        value(row,column) = constant_d(0d0)
        do inner = 1, size(left,2)
          value(row,column) = value(row,column) + left(row,inner) * right(inner,column)
        end do
      end do
    end do
  end function

  function matmul_dd_21(left, right) result(value)
    type(dual2), intent(in) :: left(:,:), right(:)
    type(dual2) :: value(size(left,1))
    integer :: row, inner
    do row = 1, size(left,1)
      value(row) = constant_d(0d0)
      do inner = 1, size(left,2)
        value(row) = value(row) + left(row,inner) * right(inner)
      end do
    end do
  end function

  function matmul_dd_12(left, right) result(value)
    type(dual2), intent(in) :: left(:), right(:,:)
    type(dual2) :: value(size(right,2))
    integer :: column, inner
    do column = 1, size(right,2)
      value(column) = constant_d(0d0)
      do inner = 1, size(left)
        value(column) = value(column) + left(inner) * right(inner,column)
      end do
    end do
  end function

  elemental function pos_d(value) result(result_value)
    type(dual2), intent(in) :: value
    type(dual2) :: result_value
    result_value = value
  end function


  elemental subroutine assign_r(x, value)
    type(dual2), intent(out) :: x
    real(c_double), intent(in) :: value
    x = dual2(value, 0.0_c_double, 0.0_c_double, 0.0_c_double)
  end subroutine

  elemental subroutine assign_s(x, value)
    type(dual2), intent(out) :: x
    real, intent(in) :: value
    x = dual2(real(value, c_double), 0.0_c_double, 0.0_c_double, 0.0_c_double)
  end subroutine

  elemental subroutine assign_i(x, value)
    type(dual2), intent(out) :: x
    integer, intent(in) :: value
    x = dual2(real(value, c_double), 0.0_c_double, 0.0_c_double, 0.0_c_double)
  end subroutine

  elemental function constant_d(value) result(x)
    real(c_double), intent(in) :: value
    type(dual2) :: x
    x = dual2(value, 0.0_c_double, 0.0_c_double, 0.0_c_double)
  end function

  elemental logical function is_constant(x)
    type(dual2), intent(in) :: x
    is_constant = x%a == 0d0 .and. x%b == 0d0 .and. x%ab == 0d0
  end function

  elemental function unary_d(x, value, first, second) result(y)
    type(dual2), intent(in) :: x
    real(c_double), intent(in) :: value, first, second
    type(dual2) :: y
    y%re = value
    y%a = first*x%a
    y%b = first*x%b
    y%ab = first*x%ab + second*x%a*x%b
  end function

  elemental function add_dd(x, y) result(z)
    type(dual2), intent(in) :: x, y
    type(dual2) :: z
    z = dual2(x%re+y%re, x%a+y%a, x%b+y%b, x%ab+y%ab)
  end function

  elemental function add_dr(x, y) result(z)
    type(dual2), intent(in) :: x
    real(c_double), intent(in) :: y
    type(dual2) :: z
    z = x; z%re = z%re + y
  end function

  elemental function add_rd(x, y) result(z)
    real(c_double), intent(in) :: x
    type(dual2), intent(in) :: y
    type(dual2) :: z
    z = y; z%re = x + z%re
  end function

  elemental function add_ds(x, y) result(z)
    type(dual2), intent(in) :: x
    real, intent(in) :: y
    type(dual2) :: z
    z = add_dr(x, real(y, c_double))
  end function

  elemental function add_sd(x, y) result(z)
    real, intent(in) :: x
    type(dual2), intent(in) :: y
    type(dual2) :: z
    z = add_rd(real(x, c_double), y)
  end function

  elemental function add_di(x, y) result(z)
    type(dual2), intent(in) :: x
    integer, intent(in) :: y
    type(dual2) :: z
    z = add_dr(x, real(y, c_double))
  end function

  elemental function add_id(x, y) result(z)
    integer, intent(in) :: x
    type(dual2), intent(in) :: y
    type(dual2) :: z
    z = add_rd(real(x, c_double), y)
  end function

  elemental function sub_dd(x, y) result(z)
    type(dual2), intent(in) :: x, y
    type(dual2) :: z
    z = dual2(x%re-y%re, x%a-y%a, x%b-y%b, x%ab-y%ab)
  end function

  elemental function sub_dr(x, y) result(z)
    type(dual2), intent(in) :: x
    real(c_double), intent(in) :: y
    type(dual2) :: z
    z = x; z%re = z%re - y
  end function

  elemental function sub_rd(x, y) result(z)
    real(c_double), intent(in) :: x
    type(dual2), intent(in) :: y
    type(dual2) :: z
    z = dual2(x-y%re, -y%a, -y%b, -y%ab)
  end function

  elemental function sub_ds(x, y) result(z)
    type(dual2), intent(in) :: x
    real, intent(in) :: y
    type(dual2) :: z
    z = sub_dr(x, real(y, c_double))
  end function

  elemental function sub_sd(x, y) result(z)
    real, intent(in) :: x
    type(dual2), intent(in) :: y
    type(dual2) :: z
    z = sub_rd(real(x, c_double), y)
  end function

  elemental function sub_di(x, y) result(z)
    type(dual2), intent(in) :: x
    integer, intent(in) :: y
    type(dual2) :: z
    z = sub_dr(x, real(y, c_double))
  end function

  elemental function sub_id(x, y) result(z)
    integer, intent(in) :: x
    type(dual2), intent(in) :: y
    type(dual2) :: z
    z = sub_rd(real(x, c_double), y)
  end function

  elemental function neg_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    z = dual2(-x%re, -x%a, -x%b, -x%ab)
  end function

  elemental function mul_dd(x, y) result(z)
    type(dual2), intent(in) :: x, y
    type(dual2) :: z
    z%re = x%re*y%re
    z%a = x%a*y%re + x%re*y%a
    z%b = x%b*y%re + x%re*y%b
    z%ab = x%ab*y%re + x%a*y%b + x%b*y%a + x%re*y%ab
  end function

  elemental function mul_dr(x, y) result(z)
    type(dual2), intent(in) :: x
    real(c_double), intent(in) :: y
    type(dual2) :: z
    z = dual2(x%re*y, x%a*y, x%b*y, x%ab*y)
  end function

  elemental function mul_rd(x, y) result(z)
    real(c_double), intent(in) :: x
    type(dual2), intent(in) :: y
    type(dual2) :: z
    z = mul_dr(y, x)
  end function

  elemental function mul_ds(x, y) result(z)
    type(dual2), intent(in) :: x
    real, intent(in) :: y
    type(dual2) :: z
    z = mul_dr(x, real(y, c_double))
  end function

  elemental function mul_sd(x, y) result(z)
    real, intent(in) :: x
    type(dual2), intent(in) :: y
    type(dual2) :: z
    z = mul_dr(y, real(x, c_double))
  end function

  elemental function mul_di(x, y) result(z)
    type(dual2), intent(in) :: x
    integer, intent(in) :: y
    type(dual2) :: z
    z = mul_dr(x, real(y, c_double))
  end function

  elemental function mul_id(x, y) result(z)
    integer, intent(in) :: x
    type(dual2), intent(in) :: y
    type(dual2) :: z
    z = mul_dr(y, real(x, c_double))
  end function

  elemental function inverse_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    z = unary_d(x, 1.0_c_double/x%re, -1.0_c_double/x%re**2, 2.0_c_double/x%re**3)
  end function

  elemental function extreme_quotient(x, y) result(z)
    type(dual2), intent(in) :: x, y
    type(dual2) :: z
    if (abs(y%re) > huge(y%re) .and. abs(x%re) <= huge(x%re)) then
      ! An overflowed denominator, as in 1/(1+exp(x)) for a large x.
      z = constant_d(0.0_c_double)
      return
    end if
    z%re = x%re/y%re
    z%a = (x%a-z%re*y%a)/y%re
    z%b = (x%b-z%re*y%b)/y%re
    z%ab = (x%ab-z%a*y%b-z%b*y%a-z%re*y%ab)/y%re
  end function

  elemental function div_dd(x, y) result(z)
    type(dual2), intent(in) :: x, y
    type(dual2) :: z
    if (abs(y%re) < smallest_power_base .or. abs(y%re) > largest_power_base) then
      z = extreme_quotient(x, y)
      return
    end if
    z = mul_dd(x, inverse_d(y))
    z%re = x%re/y%re
    z%a = (x%a*y%re-x%re*y%a)/(y%re*y%re)
    z%b = (x%b*y%re-x%re*y%b)/(y%re*y%re)
  end function

  elemental function div_dr(x, y) result(z)
    type(dual2), intent(in) :: x
    real(c_double), intent(in) :: y
    type(dual2) :: z
    z = mul_dr(x, 1.0_c_double/y)
    z%re = x%re/y
    z%a = x%a/y
    z%b = x%b/y
    z%ab = x%ab/y
  end function

  elemental function div_rd(x, y) result(z)
    real(c_double), intent(in) :: x
    type(dual2), intent(in) :: y
    type(dual2) :: z
    if (abs(y%re) < smallest_power_base .or. abs(y%re) > largest_power_base) then
      z = extreme_quotient(constant_d(x), y)
      return
    end if
    z = mul_dr(inverse_d(y), x)
    z%re = x/y%re
    z%a = -x*y%a/(y%re*y%re)
    z%b = -x*y%b/(y%re*y%re)
  end function

  elemental function div_ds(x, y) result(z)
    type(dual2), intent(in) :: x
    real, intent(in) :: y
    type(dual2) :: z
    z = div_dr(x, real(y, c_double))
  end function

  elemental function div_sd(x, y) result(z)
    real, intent(in) :: x
    type(dual2), intent(in) :: y
    type(dual2) :: z
    z = div_rd(real(x, c_double), y)
  end function

  elemental function div_di(x, y) result(z)
    type(dual2), intent(in) :: x
    integer, intent(in) :: y
    type(dual2) :: z
    z = div_dr(x, real(y, c_double))
  end function

  elemental function div_id(x, y) result(z)
    integer, intent(in) :: x
    type(dual2), intent(in) :: y
    type(dual2) :: z
    z = div_rd(real(x, c_double), y)
  end function

  elemental function pow_di(x, n) result(z)
    type(dual2), intent(in) :: x
    integer, intent(in) :: n
    type(dual2) :: z
    if (n == 0) then
      z = constant_d(1.0_c_double)
    else if (n == 1) then
      z = x
    else
      z = unary_d(x, x%re**n, real(n,c_double)*x%re**(n-1), &
                  real(n,c_double)*real(n-1,c_double)*x%re**(n-2))
    end if
  end function

  elemental function pow_dr(x, n) result(z)
    type(dual2), intent(in) :: x
    real(c_double), intent(in) :: n
    type(dual2) :: z
    if (n == 0.0_c_double) then
      z = constant_d(1.0_c_double)
    else if (n == 1.0_c_double) then
      z = x
    else if (n == anint(n)) then
      z = pow_di(x, int(n))
    else if (x%re == 0.0_c_double .and. n > 0.0_c_double) then
      ! Exact for n > 2. Below that a derivative diverges, and zero is the
      ! same choice that sqrt_d makes.
      z = constant_d(0.0_c_double)
    else
      z = unary_d(x, rgsafemath_pow_certified(x%re, n), &
                  n*rgsafemath_pow_certified(x%re, n-1.0_c_double), &
                  n*(n-1.0_c_double)*rgsafemath_pow_certified(x%re, n-2.0_c_double))
    end if
  end function

  elemental function pow_ds(x, n) result(z)
    type(dual2), intent(in) :: x
    real, intent(in) :: n
    type(dual2) :: z
    z = pow_dr(x, real(n, c_double))
  end function

  elemental function pow_dd(x, y) result(z)
    type(dual2), intent(in) :: x, y
    type(dual2) :: z
    if (is_constant(y)) then
      z = pow_dr(x, y%re)
    else
      z = exp_d(mul_dd(y, log_d(x)))
    end if
  end function

  elemental function pow_rd(x, y) result(z)
    real(c_double), intent(in) :: x
    type(dual2), intent(in) :: y
    type(dual2) :: z
    real(c_double) :: value, lx
    value = rgsafemath_pow_certified(x, y%re)
    lx = rgsafemath_ln_certified(x)
    z = unary_d(y, value, value*lx, value*lx*lx)
  end function

  elemental function pow_sd(x, y) result(z)
    real, intent(in) :: x
    type(dual2), intent(in) :: y
    type(dual2) :: z
    z = pow_rd(real(x, c_double), y)
  end function

  elemental function sqrt_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    real(c_double) :: value
    if (x%re == 0d0) then
      z = constant_d(0d0)
      return
    end if
    value = sqrt(x%re)
    z = unary_d(x, value, 0.5_c_double/value, -0.25_c_double/value**3)
    z%a = x%a/(2.0_c_double*value)
    z%b = x%b/(2.0_c_double*value)
    ! The cube of a very small root is zero.
    if (value < smallest_power_base) &
      z%ab = (0.5_c_double*x%ab-z%a*z%b)/value
  end function

  elemental function exp_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    real(c_double) :: value
    value = rgsafemath_exp_certified(x%re)
    if (is_constant(x)) then
      z = constant_d(value)
    else
      z = unary_d(x, value, value, value)
      ! An infinite value has no slope in a direction that leaves x alone.
      if (x%a == 0d0) z%a = 0d0
      if (x%b == 0d0) z%b = 0d0
    end if
  end function

  elemental function log_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    z = unary_d(x, rgsafemath_ln_certified(x%re), 1.0_c_double/x%re, -1.0_c_double/x%re**2)
    z%a = x%a/x%re
    z%b = x%b/x%re
  end function

  elemental function log10_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    real(c_double), parameter :: ln10 = log(10.0_c_double)
    z = unary_d(x, rgsafemath_log10_certified(x%re), 1.0_c_double/(x%re*ln10), -1.0_c_double/(x%re**2*ln10))
  end function

  elemental function abs_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    if (x%re > 0.0_c_double) then
      z = x
    else if (x%re < 0.0_c_double) then
      z = neg_d(x)
    else
      z = constant_d(0d0)
    end if
  end function

  ! (abs(x) + shift)**2. At x = 0 the zero subgradient of ABS drops the
  ! curvature of x**2, so the source's own form loses it. The force there stays
  ! the mean of the two sides, also where the shift gives the square a cusp.
  elemental function square_of_shifted_abs(x, shift) result(z)
    type(dual2), intent(in) :: x, shift
    type(dual2) :: z
    z = (abs_d(x) + shift)**2
    if (x%re == 0.0_c_double) z%ab = z%ab + 2.0_c_double*x%a*x%b
  end function

  ! (abs(x) + abs(y))/2 for two torsions that a turn changes by opposite amounts.
  ! At 0 and 180 degrees the zero subgradient, or signs that rounding chooses,
  ! would lose that turn. There the derivatives are those of (x - y)/2.
  elemental function mean_size_of_torsions(x, y) result(z)
    type(dual2), intent(in) :: x, y
    type(dual2) :: z
    z = 0.5_c_double*(abs_d(x) + abs_d(y))
    if (max(abs(rgsafemath_sin_certified(x%re)), abs(rgsafemath_sin_certified(y%re))) < 1.0e-8_c_double) then
      z%a = 0.5_c_double*(x%a - y%a)
      z%b = 0.5_c_double*(x%b - y%b)
      z%ab = 0.5_c_double*(x%ab - y%ab)
    end if
  end function

  elemental function sin_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    real(c_double) :: s, co
    s = rgsafemath_sin_certified(x%re)
    co = rgsafemath_cos_certified(x%re)
    z = unary_d(x, s, co, -s)
  end function

  elemental function cos_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    real(c_double) :: s, co
    s = rgsafemath_sin_certified(x%re)
    co = rgsafemath_cos_certified(x%re)
    z = unary_d(x, co, -s, -co)
  end function

  elemental function tan_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    real(c_double) :: value, co, sec2
    value = rgsafemath_tan_certified(x%re)
    co = rgsafemath_cos_certified(x%re)
    sec2 = 1.0_c_double/(co*co)
    z = unary_d(x, value, sec2, 2.0_c_double*value*sec2)
    z%a = x%a/(co*co)
    z%b = x%b/(co*co)
  end function

  elemental function tanh_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    real(c_double) :: value, first
    value = rgsafemath_tanh_certified(x%re); first = 1.0_c_double-value**2
    if (first == 0.0_c_double) then
      ! The argument may have overflowed, which leaves its derivatives
      ! infinite or undefined where tanh itself is flat.
      z = constant_d(value)
    else
      z = unary_d(x, value, first, -2.0_c_double*value*first)
    end if
  end function

  elemental function sinh_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    real(c_double) :: sh, ch
    sh = rgsafemath_sinh_certified(x%re)
    ch = rgsafemath_cosh_certified(x%re)
    z = unary_d(x, sh, ch, sh)
  end function

  elemental function cosh_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    real(c_double) :: sh, ch
    sh = rgsafemath_sinh_certified(x%re)
    ch = rgsafemath_cosh_certified(x%re)
    z = unary_d(x, ch, sh, ch)
  end function

  ! Rounding can take the cosine of atoms in line past 1 or -1, where the
  ! inverse cosine has no value.
  elemental function rounded_cosine(x) result(z)
    real(c_double), intent(in) :: x
    real(c_double) :: z
    z = x
    if (abs(x) > 1.0_c_double .and. abs(x) < 1.0_c_double+1d-14) &
      z = sign(1.0_c_double, x)
  end function

  ! Whether the angle of `cosine`, the value of `x`, needs no derivative. A source
  ! that clips a cosine to 1 or -1 passes a constant. In line only the energy
  ! exists.
  elemental logical function no_slope(x, cosine)
    type(dual2), intent(in) :: x
    real(c_double), intent(in) :: cosine
    no_slope = is_constant(x)
    if (.not. no_slope .and. abs(cosine) == 1.0_c_double) &
      no_slope = potlibc_only_energy() /= 0_c_int
  end function

  elemental function acos_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    real(c_double) :: den, cosine
    cosine = rounded_cosine(x%re)
    if (no_slope(x, cosine)) then
      z = constant_d(rgsafemath_acos_certified(cosine))
      return
    end if
    den = sqrt(1.0_c_double-cosine**2)
    z = unary_d(x, rgsafemath_acos_certified(cosine), -1.0_c_double/den, -cosine/den**3)
    z%a = -x%a/den
    z%b = -x%b/den
    if (x%a == 0d0) z%a = 0d0
    if (x%b == 0d0) z%b = 0d0
  end function

  ! The angle of a cosine in a bend term with the slope f*g*h*(angle-rest).
  ! With the atoms in line it has no derivative, see src/kink.c.
  elemental function angle_at_kink_ddddd(cosine, rest, f, g, h) result(z)
    type(dual2), intent(in) :: cosine, rest, f, g, h
    type(dual2) :: z
    z = angle_or_kink(cosine, rest%re, f%re*g%re*h%re)
  end function

  elemental function angle_at_kink_dddrr(cosine, rest, f, g, h) result(z)
    type(dual2), intent(in) :: cosine, rest, f
    real(c_double), intent(in) :: g, h
    type(dual2) :: z
    z = angle_or_kink(cosine, rest%re, f%re*g*h)
  end function

  elemental function angle_at_kink_ddrrr(cosine, rest, f, g, h) result(z)
    type(dual2), intent(in) :: cosine, rest
    real(c_double), intent(in) :: f, g, h
    type(dual2) :: z
    z = angle_or_kink(cosine, rest%re, f*g*h)
  end function

  elemental function angle_at_kink_drdrr(cosine, rest, f, g, h) result(z)
    type(dual2), intent(in) :: cosine, f
    real(c_double), intent(in) :: rest, g, h
    type(dual2) :: z
    z = angle_or_kink(cosine, rest, f%re*g*h)
  end function

  elemental function angle_at_kink_drrrr(cosine, rest, f, g, h) result(z)
    type(dual2), intent(in) :: cosine
    real(c_double), intent(in) :: rest, f, g, h
    type(dual2) :: z
    z = angle_or_kink(cosine, rest, f*g*h)
  end function

  elemental function angle_or_kink(cosine, rest, factor) result(z)
    type(dual2), intent(in) :: cosine
    real(c_double), intent(in) :: rest, factor
    type(dual2) :: z
    integer(c_int) :: kind
    kind = potlibc_kink_kind(cosine%re, rest, factor)
    if (kind == 0_c_int) then
      z = acos_d(cosine)
      return
    end if
    z = constant_d(rgsafemath_acos_certified(max(-1.0_c_double, min(1.0_c_double, cosine%re))))
    if (kind == 2_c_int) then
      z%a = ieee_value(0.0_c_double, ieee_quiet_nan)
      z%b = z%a
      z%ab = z%a
    end if
  end function

  ! The value where a surface changes from one branch to another. The energy jumps
  ! if theirs differ. `hartree` is one hartree in their unit. The value has the
  ! derivatives of both, if they agree within the width.
  function between_branches_ddrr(chosen, other, hartree, width) result(z)
    type(dual2), intent(in) :: chosen, other
    real(c_double), intent(in) :: hartree, width
    type(dual2) :: z
    integer(c_int) :: kind
    z = chosen
    kind = potlibc_branch_kind(chosen%re-other%re, hartree, &
      max(abs(chosen%a-other%a), abs(chosen%b-other%b), &
      abs(chosen%ab-other%ab)), width)
    if (kind == 0_c_int) return
    if (kind == 3_c_int) call potlibc_discontinuous()
    z = constant_d(chosen%re)
    if (kind == 2_c_int) then
      z%a = ieee_value(0.0_c_double, ieee_quiet_nan)
      z%b = z%a
      z%ab = z%a
    end if
  end function

  ! The angle whose cosine is -abs(cosine). It also turns at 90 degrees.
  elemental function tilt_at_kink_ddd(cosine, rest, f) result(z)
    type(dual2), intent(in) :: cosine, rest, f
    type(dual2) :: z
    z = tilt_at_kink_ddr(cosine, rest, f%re)
  end function

  elemental function tilt_at_kink_ddr(cosine, rest, f) result(z)
    type(dual2), intent(in) :: cosine, rest
    real(c_double), intent(in) :: f
    type(dual2) :: z
    integer(c_int) :: kind
    kind = potlibc_fold_kind(cosine%re, rest%re, f)
    if (kind == 0_c_int) then
      ! ABS makes a zero of a NaN, which three atoms in line leave here.
      if (cosine%re > 0.0_c_double) then
        z = angle_or_kink(-cosine, rest%re, f)
      else
        z = angle_or_kink(cosine, rest%re, f)
      end if
      return
    end if
    ! Without a kink the energy goes with the square of the cosine, which has a
    ! curvature. ABS would drop it at zero.
    z = acos_d(cosine)
    if (kind == 2_c_int) then
      z%a = ieee_value(0.0_c_double, ieee_quiet_nan)
      z%b = z%a
      z%ab = z%a
    end if
  end function

  ! The derivative of that angle in its cosine, as a source that computes
  ! forces itself gives it away from a kink.
  elemental function slope_at_kink_dddddd(slope, cosine, rest, f, g, h) &
    result(z)
    type(dual2), intent(in) :: slope, cosine, rest, f, g, h
    type(dual2) :: z
    z = slope_or_kink(slope, cosine%re, rest%re, f%re*g%re*h%re)
  end function

  elemental function slope_at_kink_ddddrr(slope, cosine, rest, f, g, h) &
    result(z)
    type(dual2), intent(in) :: slope, cosine, rest, f
    real(c_double), intent(in) :: g, h
    type(dual2) :: z
    z = slope_or_kink(slope, cosine%re, rest%re, f%re*g*h)
  end function

  ! The same for tilt_at_kink.
  elemental function slope_at_fold_dddd(slope, cosine, rest, f) result(z)
    type(dual2), intent(in) :: slope, cosine, rest, f
    type(dual2) :: z
    z = slope_or_kink(slope, cosine%re, rest%re, f%re)
    if (potlibc_fold_kind(cosine%re, rest%re, f%re) == 2_c_int) then
      z = constant_d(ieee_value(0.0_c_double, ieee_quiet_nan))
    end if
  end function

  elemental function slope_or_kink(slope, cosine, rest, factor) result(z)
    type(dual2), intent(in) :: slope
    real(c_double), intent(in) :: cosine, rest, factor
    type(dual2) :: z
    integer(c_int) :: kind
    kind = potlibc_kink_kind(cosine, rest, factor)
    if (kind == 0_c_int) then
      z = slope
    else if (kind == 2_c_int) then
      z = constant_d(ieee_value(0.0_c_double, ieee_quiet_nan))
    else
      z = constant_d(0.0_c_double)
    end if
  end function

  ! The normal (cx, cy, cz) of three atoms and its length, from the vectors a and
  ! b between them. f and h are the strengths of the terms that use it, and slope
  ! is a derivative of theirs. With the atoms in line there is no normal, see
  ! src/kink.c. Where the energy jumps, the call ends, or sets jump to 1.
  subroutine plane_at_line_d(cx, cy, cz, norm, a1, a2, a3, b1, b2, b3, &
    bond1, bond2, bond3, f, h, slope, jump)
    type(dual2), intent(inout) :: cx, cy, cz, norm
    type(dual2), intent(in) :: a1, a2, a3, b1, b2, b3, bond1, bond2, bond3
    type(dual2), intent(in) :: f, h
    type(dual2), intent(in), optional :: slope
    integer, intent(out), optional :: jump
    real(c_double) :: change
    integer(c_int) :: kind
    change = max(abs(f%a), abs(f%b), abs(f%ab), abs(h%a), abs(h%b), abs(h%ab))
    if (present(slope)) change = max(change, abs(slope%re))
    if (present(jump)) jump = 0
    kind = potlibc_plane_kind([a1%re, a2%re, a3%re], [b1%re, b2%re, b3%re], &
      [bond1%re, bond2%re, bond3%re], max(abs(f%re), abs(h%re)), change)
    if (kind == 0_c_int) return
    if (kind == 3_c_int) then
      if (.not. present(jump)) call potlibc_discontinuous()
      jump = 1
    end if
    cx = constant_d(0.0_c_double)
    cy = cx
    cz = cx
    norm = constant_d(1.0_c_double)
    if (kind == 2_c_int) then
      cx%a = ieee_value(0.0_c_double, ieee_quiet_nan)
      cx%b = cx%a
      cx%ab = cx%a
    end if
  end subroutine

  ! True if the torsion has no value and its term no strength.
  logical function no_torsion_d(first, axis, last, strength)
    type(dual2), intent(in) :: first(3), axis(3), last(3), strength
    integer(c_int) :: kind
    kind = potlibc_torsion_kind(first%re, axis%re, last%re, strength%re)
    if (kind == 3_c_int) call potlibc_discontinuous()
    no_torsion_d = kind /= 0_c_int
  end function

  ! Three atoms in line have no normal, and a torsion about them has no value.
  ! The next routines then give the limit for atoms that approach the line along
  ! `way_off_line`. An adapter evaluates the source for each of `line_ways` ways
  ! and passes the results to `same_limit`. Ways 0 and 1 are opposite, as are 2 and
  ! 3, so a step along any plane through the line is found.
  pure function way_off_line(atom) result(step)
    integer, intent(in) :: atom
    real(c_double) :: step(3), arg(3)
    arg = [1.3_c_double, 2.7_c_double, 4.1_c_double]*atom + &
      [2.1_c_double, 0.9_c_double, 3.3_c_double]*(line_way/2) + &
      [0.0_c_double, 1.0_c_double, 2.0_c_double]
    step = [rgsafemath_cos_certified(arg(1)), &
      rgsafemath_cos_certified(arg(2)), &
      rgsafemath_cos_certified(arg(3))]
    if (mod(line_way, 2) == 1) step = -step
  end function

  pure function cross_r(a, b) result(z)
    real(c_double), intent(in) :: a(3), b(3)
    real(c_double) :: z(3)
    z = [a(2)*b(3)-a(3)*b(2), a(3)*b(1)-a(1)*b(3), a(1)*b(2)-a(2)*b(1)]
  end function

  pure function cross_d(a, b) result(z)
    type(dual2), intent(in) :: a(3), b(3)
    type(dual2) :: z(3)
    z = [a(2)*b(3)-a(3)*b(2), a(3)*b(1)-a(1)*b(3), a(1)*b(2)-a(2)*b(1)]
  end function

  pure real(c_double) function sine_r(a, b)
    real(c_double), intent(in) :: a(3), b(3)
    real(c_double) :: c(3)
    c = cross_r(a, b)
    sine_r = rgsafemath_blue_norm2(c, 3_c_size_t) / &
      (rgsafemath_blue_norm2(a, 3_c_size_t)*rgsafemath_blue_norm2(b, 3_c_size_t))
  end function

  ! Set `normal` to the unit vector along (first-center) x (last-center) and
  ! return true if the atoms are in line or almost. `atoms` holds their numbers.
  logical function normal_at_line(first, center, last, atoms, normal)
    type(dual2), intent(in) :: first(3), center(3), last(3)
    integer, intent(in) :: atoms(3)
    type(dual2), intent(inout) :: normal(3)
    real(c_double) :: a(3), b(3), n(3), middle(3)
    a = first%re-center%re
    b = last%re-center%re
    normal_at_line = sine_r(a, b) < near_line
    if (.not. normal_at_line) return
    if (potlibc_in_line(a, b) == 0_c_int) then
      normal = cross_d(first-center, last-center)
      normal = normal/sqrt(dot_product(normal, normal))
      return
    end if
    line_ways = max(line_ways, 4)
    middle = way_off_line(atoms(2))
    n = cross_r(a, way_off_line(atoms(3))-middle) + &
      cross_r(way_off_line(atoms(1))-middle, b)
    normal = constant_d(n/rgsafemath_blue_norm2(n, 3_c_size_t))
  end function

  ! Set `angle` to the torsion of four atoms and return true if three neighbors
  ! are in line or almost. `x` holds the coordinates, and `atoms` the numbers.
  logical function torsion_at_line(angle, x, atoms)
    type(dual2), intent(inout) :: angle
    type(dual2), intent(in) :: x(12)
    integer, intent(in) :: atoms(4)
    type(dual2) :: u(3), v(3), axis(3)
    logical :: first, last
    first = normal_at_line(x(7:9), x(4:6), x(1:3), atoms([3, 2, 1]), u)
    last = normal_at_line(x(10:12), x(7:9), x(4:6), atoms([4, 3, 2]), v)
    torsion_at_line = first .or. last
    if (.not. torsion_at_line) return
    axis = x(7:9)-x(4:6)
    if (.not. first) u = cross_d(x(4:6)-x(1:3), axis)
    if (.not. last) v = cross_d(axis, x(10:12)-x(7:9))
    angle = atan2(dot_product(cross_d(u, v), axis)/ &
      sqrt(dot_product(axis, axis)), dot_product(u, v))
  end function

  ! Return true if a torsion of four atoms, whose coordinates are in `x`, is exactly
  ! 180 degrees, and choose the sign of `angle`, which is that torsion. An adapter
  ! evaluates the source for each choice of all signs, see `same_limit`.
  logical function torsion_at_half_turn(angle, x)
    type(dual2), intent(inout) :: angle
    type(dual2), intent(in) :: x(12)
    torsion_at_half_turn = potlibc_half_turn(x(4:6)%re-x(1:3)%re, &
      x(7:9)%re-x(4:6)%re, x(10:12)%re-x(7:9)%re) /= 0_c_int
    if (.not. torsion_at_half_turn) return
    if (btest(turn_signs, half_turns)) then
      angle%re = -rgsafemath_acos_certified(-1.0_c_double)
    else
      angle%re = rgsafemath_acos_certified(-1.0_c_double)
    end if
    half_turns = half_turns+1
  end function

  ! Set `part` to the direction of the part of `bond` that is perpendicular to
  ! `axis`, and return true, if there is none. `atoms` holds the numbers of the
  ! atoms of the bond.
  logical function no_perpendicular_part(bond, axis, atoms, part)
    type(dual2), intent(in) :: bond(3), axis(3)
    integer, intent(in) :: atoms(2)
    type(dual2), intent(inout) :: part(3)
    real(c_double) :: step(3), ax(3)
    ax = axis%re
    no_perpendicular_part = potlibc_in_line(bond%re, ax) /= 0_c_int
    if (.not. no_perpendicular_part) return
    line_ways = max(line_ways, 4)
    step = way_off_line(atoms(2))-way_off_line(atoms(1))
    step = step-ax*rgsafemath_dot2(ax, step, 3_c_size_t)/ &
      rgsafemath_dot2(ax, ax, 3_c_size_t)
    part = constant_d(step/rgsafemath_blue_norm2(step, 3_c_size_t))
  end function

  ! Set `axis` to the direction with the same angle to all three bonds of the
  ! first atom in `x`, and return true, if two bonds have the same direction.
  ! With another atom far away the energy can jump in a few degrees around the
  ! line only. So these ways are at equal angles from the plane of the third bond.
  ! It takes an odd number, because opposite ways give the same energy. The first
  ! angle is not zero, because the two sides of that plane do too.
  logical function trisector_at_line(axis, x)
    type(dual2), intent(inout) :: axis(3)
    type(dual2), intent(in) :: x(12)
    integer, parameter :: ways = 17
    real(c_double), parameter :: pi = acos(-1.0_c_double)
    real(c_double) :: u(3, 3), turn(3, 3), length, n(3), side(3)
    integer :: i, j, k
    trisector_at_line = .false.
    do i = 1, 3
      u(:, i) = x(3*i+1:3*i+3)%re-x(1:3)%re
      length = rgsafemath_blue_norm2(u(:, i), 3_c_size_t)
      u(:, i) = u(:, i)/length
      turn(:, i) = (way_off_line(i+1)-way_off_line(1))/length
      turn(:, i) = turn(:, i)-u(:, i)*rgsafemath_dot2(u(:, i), turn(:, i), 3_c_size_t)
    end do
    do i = 1, 3
      j = mod(i, 3)+1
      k = mod(j, 3)+1
      if (rgsafemath_dot2(u(:, i), u(:, j), 3_c_size_t) < 0.0_c_double) cycle
      trisector_at_line = potlibc_in_line(u(:, i), u(:, j)) /= 0_c_int
      if (.not. trisector_at_line) cycle
      line_ways = ways
      if (rgsafemath_dot2(u(:, i), u(:, k), 3_c_size_t) > 0.0_c_double .and. &
          potlibc_in_line(u(:, i), u(:, k)) /= 0_c_int) then
        n = cross_r(turn(:, j)-turn(:, i), turn(:, k)-turn(:, i))
      else
        side = u(:, k)-u(:, i)*rgsafemath_dot2(u(:, i), u(:, k), 3_c_size_t)
        ! With all atoms in line every plane is the same.
        if (potlibc_in_line(u(:, i), u(:, k)) /= 0_c_int) side = turn(:, j)-turn(:, i)
        side = side/rgsafemath_blue_norm2(side, 3_c_size_t)
        associate (angle => (2*line_way+0.25_c_double)*pi/ways)
          n = cross_r(rgsafemath_cos_certified(angle)*side + &
            rgsafemath_sin_certified(angle)*cross_r(u(:, i), side), &
            u(:, k)-u(:, i))
        end associate
      end if
      axis = constant_d(n/rgsafemath_blue_norm2(n, 3_c_size_t))
      return
    end do
  end function

  ! Compare the results of two ways off the line, or of two signs of a torsion of
  ! 180 degrees. The energy jumps if they differ. If only the derivatives differ,
  ! `value` keeps the energy.
  subroutine same_limit(value, other)
    type(dual2), intent(inout) :: value
    type(dual2), intent(in) :: other
    integer(c_int) :: kind
    kind = potlibc_limit_kind(value%re-other%re, &
      max(abs(value%a-other%a), abs(value%b-other%b), abs(value%ab-other%ab)), &
      max(abs(value%a), abs(value%b), abs(value%ab)))
    if (kind == 3_c_int) call potlibc_discontinuous()
    if (kind /= 2_c_int) return
    value%a = ieee_value(0.0_c_double, ieee_quiet_nan)
    value%b = value%a
    value%ab = value%a
  end subroutine

  ! (pi - angle)**2, which is smooth at 180 degrees and has a kink at 0. The
  ! series holds close to 180 degrees, where the angle itself has no
  ! derivative.
  elemental function straight_bend_ddrr(cosine, f, g, h) result(z)
    type(dual2), intent(in) :: cosine, f
    real(c_double), intent(in) :: g, h
    type(dual2) :: z
    real(c_double), parameter :: straight = acos(-1.0_c_double)
    real(c_double) :: c, u, bend, square
    integer(c_int) :: kind
    c = max(-1.0_c_double, min(1.0_c_double, cosine%re))
    u = 1.0_c_double+c
    if (u < 0.01_c_double) then
      z = unary_d(cosine, &
        u*(2+u*(1/3.0_c_double+u*(4/45.0_c_double+u*(1/35.0_c_double &
          +u*(16/1575.0_c_double+u*(8/2079.0_c_double &
          +u*32/21021.0_c_double)))))), &
        2+u*(2/3.0_c_double+u*(4/15.0_c_double+u*(4/35.0_c_double &
          +u*(16/315.0_c_double+u*(16/693.0_c_double &
          +u*32/3003.0_c_double))))), &
        2/3.0_c_double+u*(8/15.0_c_double+u*(12/35.0_c_double &
          +u*(64/315.0_c_double+u*(80/693.0_c_double &
          +u*64/1001.0_c_double)))))
      return
    end if
    bend = rgsafemath_acos_certified(-c)
    kind = potlibc_kink_kind(c, straight, f%re*g*h)
    if (kind == 0_c_int) then
      square = (1.0_c_double-c)*u
      z = unary_d(cosine, bend**2, 2*bend/sqrt(square), &
        2/square+2*bend*c/(square*sqrt(square)))
    else
      z = constant_d(bend**2)
      if (kind == 2_c_int) then
        z%a = ieee_value(0.0_c_double, ieee_quiet_nan)
        z%b = z%a
        z%ab = z%a
      end if
    end if
  end function

  ! Whether two distances are the same up to rounding.
  elemental logical function equally_near(first, second)
    type(dual2), intent(in) :: first, second
    equally_near = potlibc_equally_near(first%re, second%re) /= 0_c_int
  end function

  ! A source uses only the nearest of several atoms, and `term` and `other` are
  ! its terms for two that are equally near. `unit` is the size of their energy
  ! unit in hartree. The energy jumps if the terms differ.
  elemental logical function jumps_at_tie(term, other, unit)
    type(dual2), intent(in) :: term, other
    real(c_double), intent(in) :: unit
    jumps_at_tie = potlibc_choice_kind( &
        (term%re-other%re)*unit, 0.0_c_double) == 3_c_int
  end function

  ! The term where the energy does not jump. It has a kink unless it is flat.
  elemental function term_at_tie(term, slope, unit) result(z)
    type(dual2), intent(in) :: term, slope
    real(c_double), intent(in) :: unit
    type(dual2) :: z
    z = term
    if (potlibc_choice_kind(0.0_c_double, slope%re*unit) /= 2_c_int) return
    z%a = ieee_value(0.0_c_double, ieee_quiet_nan)
    z%b = z%a
    z%ab = z%a
  end function

  elemental function asin_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    real(c_double) :: den, cosine
    cosine = rounded_cosine(x%re)
    if (no_slope(x, cosine)) then
      z = constant_d(rgsafemath_asin_certified(cosine))
      return
    end if
    den = sqrt(1.0_c_double-cosine**2)
    z = unary_d(x, rgsafemath_asin_certified(cosine), 1.0_c_double/den, cosine/den**3)
    z%a = x%a/den
    z%b = x%b/den
    if (x%a == 0d0) z%a = 0d0
    if (x%b == 0d0) z%b = 0d0
  end function

  elemental function atan_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    real(c_double) :: den
    den = 1.0_c_double+x%re**2
    z = unary_d(x, rgsafemath_atan_certified(x%re), 1.0_c_double/den, -2.0_c_double*x%re/den**2)
    z%a = x%a/den
    z%b = x%b/den
  end function

  elemental function atan2_dd(y, x) result(z)
    type(dual2), intent(in) :: y, x
    type(dual2) :: z
    real(c_double) :: r2, r4, fy, fx, fyy, fyx, fxx
    r2 = x%re**2 + y%re**2; r4 = r2**2
    fy = x%re/r2; fx = -y%re/r2
    fyy = -2.0_c_double*x%re*y%re/r4
    fyx = (y%re**2-x%re**2)/r4
    fxx = 2.0_c_double*x%re*y%re/r4
    z%re = rgsafemath_atan2_certified(y%re, x%re)
    z%a = fy*y%a + fx*x%a
    z%b = fy*y%b + fx*x%b
    z%ab = fy*y%ab + fx*x%ab + fyy*y%a*y%b + &
           fyx*(y%a*x%b+y%b*x%a) + fxx*x%a*x%b
  end function

  elemental function atan2_dr(y, x) result(z)
    type(dual2), intent(in) :: y
    real(c_double), intent(in) :: x
    type(dual2) :: z
    z = atan2_dd(y, constant_d(x))
  end function

  elemental function atan2_rd(y, x) result(z)
    real(c_double), intent(in) :: y
    type(dual2), intent(in) :: x
    type(dual2) :: z
    z = atan2_dd(constant_d(y), x)
  end function

  elemental function atan2_ds(y, x) result(z)
    type(dual2), intent(in) :: y
    real, intent(in) :: x
    type(dual2) :: z
    z = atan2_dr(y, real(x, c_double))
  end function

  elemental function atan2_sd(y, x) result(z)
    real, intent(in) :: y
    type(dual2), intent(in) :: x
    type(dual2) :: z
    z = atan2_rd(real(y, c_double), x)
  end function

  elemental function erf_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    real(c_double) :: first
    first = 2.0_c_double/sqrt(rgsafemath_acos_certified(-1.0_c_double))*rgsafemath_exp_certified(-x%re**2)
    z = unary_d(x, rgsafemath_erf_certified(x%re), first, -2.0_c_double*x%re*first)
  end function

  elemental function erfc_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    real(c_double) :: first
    first = -2.0_c_double/sqrt(rgsafemath_acos_certified(-1.0_c_double))*rgsafemath_exp_certified(-x%re**2)
    z = unary_d(x, rgsafemath_erfc_certified(x%re), first, -2.0_c_double*x%re*first)
  end function

  elemental function min_dd(x, y) result(z)
    type(dual2), intent(in) :: x, y
    type(dual2) :: z
    if (x%re < y%re) then
      z=x
    else if (y%re < x%re) then
      z=y
    else
      z=x
    end if
  end function

  elemental function min_dr(x, y) result(z)
    type(dual2), intent(in) :: x
    real(c_double), intent(in) :: y
    type(dual2) :: z
    if (x%re < y) then
      z=x
    else if (x%re == y .or. y < x%re) then
      z=constant_d(y)
    else
      z=x
    end if
  end function
  elemental function min_rd(x, y) result(z)
    real(c_double), intent(in) :: x
    type(dual2), intent(in) :: y
    type(dual2) :: z
    if (y%re < x) then
      z=y
    else
      z=constant_d(x)
    end if
  end function
  elemental function min_ds(x, y) result(z)
    type(dual2), intent(in) :: x; real, intent(in) :: y; type(dual2) :: z
    z=min_dr(x,real(y,c_double))
  end function
  elemental function min_sd(x, y) result(z)
    real, intent(in) :: x; type(dual2), intent(in) :: y; type(dual2) :: z
    z=min_rd(real(x,c_double),y)
  end function
  elemental function min_di(x, y) result(z)
    type(dual2), intent(in) :: x; integer, intent(in) :: y; type(dual2) :: z
    z=min_dr(x,real(y,c_double))
  end function
  elemental function min_id(x, y) result(z)
    integer, intent(in) :: x; type(dual2), intent(in) :: y; type(dual2) :: z
    z=min_rd(real(x,c_double),y)
  end function

  elemental function max_dd(x, y) result(z)
    type(dual2), intent(in) :: x, y
    type(dual2) :: z
    if (x%re > y%re) then
      z=x
    else if (y%re > x%re) then
      z=y
    else
      z=x
    end if
  end function

  elemental function max_dr(x, y) result(z)
    type(dual2), intent(in) :: x
    real(c_double), intent(in) :: y
    type(dual2) :: z
    if (x%re > y) then
      z=x
    else if (x%re == y .or. y > x%re) then
      z=constant_d(y)
    else
      z=x
    end if
  end function
  elemental function max_rd(x, y) result(z)
    real(c_double), intent(in) :: x
    type(dual2), intent(in) :: y
    type(dual2) :: z
    if (y%re > x) then
      z=y
    else
      z=constant_d(x)
    end if
  end function
  elemental function max_ds(x, y) result(z)
    type(dual2), intent(in) :: x; real, intent(in) :: y; type(dual2) :: z
    z=max_dr(x,real(y,c_double))
  end function
  elemental function max_sd(x, y) result(z)
    real, intent(in) :: x; type(dual2), intent(in) :: y; type(dual2) :: z
    z=max_rd(real(x,c_double),y)
  end function
  elemental function max_di(x, y) result(z)
    type(dual2), intent(in) :: x; integer, intent(in) :: y; type(dual2) :: z
    z=max_dr(x,real(y,c_double))
  end function
  elemental function max_id(x, y) result(z)
    integer, intent(in) :: x; type(dual2), intent(in) :: y; type(dual2) :: z
    z=max_rd(real(x,c_double),y)
  end function

  elemental function sign_dd(x, y) result(z)
    type(dual2), intent(in) :: x, y
    type(dual2) :: z
    z = abs_d(x)
    if (y%re < 0.0_c_double) z = neg_d(z)
  end function
  elemental function sign_dr(x, y) result(z)
    type(dual2), intent(in) :: x; real(c_double), intent(in) :: y; type(dual2) :: z
    z=sign_dd(x,constant_d(y))
  end function
  elemental function sign_rd(x, y) result(z)
    real(c_double), intent(in) :: x; type(dual2), intent(in) :: y; type(dual2) :: z
    z=sign_dd(constant_d(x),y)
  end function
  elemental function sign_ds(x, y) result(z)
    type(dual2), intent(in) :: x; real, intent(in) :: y; type(dual2) :: z
    z=sign_dr(x,real(y,c_double))
  end function
  elemental function sign_sd(x, y) result(z)
    real, intent(in) :: x; type(dual2), intent(in) :: y; type(dual2) :: z
    z=sign_rd(real(x,c_double),y)
  end function
  elemental function sign_di(x, y) result(z)
    type(dual2), intent(in) :: x; integer, intent(in) :: y; type(dual2) :: z
    z=sign_dr(x,real(y,c_double))
  end function
  elemental function sign_id(x, y) result(z)
    integer, intent(in) :: x; type(dual2), intent(in) :: y; type(dual2) :: z
    z=sign_rd(real(x,c_double),y)
  end function

  elemental function mod_dd(x, y) result(z)
    type(dual2), intent(in) :: x, y
    type(dual2) :: z
    real(c_double) :: q
    q = aint(x%re/y%re)
    z = sub_dd(x, mul_dr(y, q))
  end function
  elemental function mod_dr(x, y) result(z)
    type(dual2), intent(in) :: x; real(c_double), intent(in) :: y; type(dual2) :: z
    z=mod_dd(x,constant_d(y))
  end function
  elemental function mod_rd(x, y) result(z)
    real(c_double), intent(in) :: x; type(dual2), intent(in) :: y; type(dual2) :: z
    z=mod_dd(constant_d(x),y)
  end function
  elemental function mod_ds(x, y) result(z)
    type(dual2), intent(in) :: x; real, intent(in) :: y; type(dual2) :: z
    z=mod_dr(x,real(y,c_double))
  end function
  elemental function mod_sd(x, y) result(z)
    real, intent(in) :: x; type(dual2), intent(in) :: y; type(dual2) :: z
    z=mod_rd(real(x,c_double),y)
  end function
  elemental function mod_di(x, y) result(z)
    type(dual2), intent(in) :: x; integer, intent(in) :: y; type(dual2) :: z
    z=mod_dr(x,real(y,c_double))
  end function
  elemental function mod_id(x, y) result(z)
    integer, intent(in) :: x; type(dual2), intent(in) :: y; type(dual2) :: z
    z=mod_rd(real(x,c_double),y)
  end function

  elemental integer function nint_d(x)
    type(dual2), intent(in) :: x
    nint_d = nint(x%re)
  end function
  elemental integer function int_d(x)
    type(dual2), intent(in) :: x
    int_d = int(x%re)
  end function
  ! POTLIB values already have double precision, so DBLE and REAL of one keep
  ! the derivatives.
  elemental function dble_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    z = x
  end function
  elemental function conjg_d(x) result(z)
    type(dual2), intent(in) :: x
    type(dual2) :: z
    z = x
  end function

  elemental logical function lt_dd(x,y)
    type(dual2),intent(in)::x,y; lt_dd=x%re<y%re
  end function
  elemental logical function lt_dr(x,y)
    type(dual2),intent(in)::x; real(c_double),intent(in)::y; lt_dr=x%re<y
  end function
  elemental logical function lt_rd(x,y)
    real(c_double),intent(in)::x; type(dual2),intent(in)::y; lt_rd=x<y%re
  end function
  elemental logical function lt_ds(x,y)
    type(dual2),intent(in)::x; real,intent(in)::y; lt_ds=x%re<y
  end function
  elemental logical function lt_sd(x,y)
    real,intent(in)::x; type(dual2),intent(in)::y; lt_sd=x<y%re
  end function
  elemental logical function lt_di(x,y)
    type(dual2),intent(in)::x; integer,intent(in)::y; lt_di=x%re<y
  end function
  elemental logical function lt_id(x,y)
    integer,intent(in)::x; type(dual2),intent(in)::y; lt_id=x<y%re
  end function

  elemental logical function le_dd(x,y)
    type(dual2),intent(in)::x,y; le_dd=x%re<=y%re
  end function
  elemental logical function le_dr(x,y)
    type(dual2),intent(in)::x; real(c_double),intent(in)::y; le_dr=x%re<=y
  end function
  elemental logical function le_rd(x,y)
    real(c_double),intent(in)::x; type(dual2),intent(in)::y; le_rd=x<=y%re
  end function
  elemental logical function le_ds(x,y)
    type(dual2),intent(in)::x; real,intent(in)::y; le_ds=x%re<=y
  end function
  elemental logical function le_sd(x,y)
    real,intent(in)::x; type(dual2),intent(in)::y; le_sd=x<=y%re
  end function
  elemental logical function le_di(x,y)
    type(dual2),intent(in)::x; integer,intent(in)::y; le_di=x%re<=y
  end function
  elemental logical function le_id(x,y)
    integer,intent(in)::x; type(dual2),intent(in)::y; le_id=x<=y%re
  end function

  elemental logical function gt_dd(x,y)
    type(dual2),intent(in)::x,y; gt_dd=x%re>y%re
  end function
  elemental logical function gt_dr(x,y)
    type(dual2),intent(in)::x; real(c_double),intent(in)::y; gt_dr=x%re>y
  end function
  elemental logical function gt_rd(x,y)
    real(c_double),intent(in)::x; type(dual2),intent(in)::y; gt_rd=x>y%re
  end function
  elemental logical function gt_ds(x,y)
    type(dual2),intent(in)::x; real,intent(in)::y; gt_ds=x%re>y
  end function
  elemental logical function gt_sd(x,y)
    real,intent(in)::x; type(dual2),intent(in)::y; gt_sd=x>y%re
  end function
  elemental logical function gt_di(x,y)
    type(dual2),intent(in)::x; integer,intent(in)::y; gt_di=x%re>y
  end function
  elemental logical function gt_id(x,y)
    integer,intent(in)::x; type(dual2),intent(in)::y; gt_id=x>y%re
  end function

  elemental logical function ge_dd(x,y)
    type(dual2),intent(in)::x,y; ge_dd=x%re>=y%re
  end function
  elemental logical function ge_dr(x,y)
    type(dual2),intent(in)::x; real(c_double),intent(in)::y; ge_dr=x%re>=y
  end function
  elemental logical function ge_rd(x,y)
    real(c_double),intent(in)::x; type(dual2),intent(in)::y; ge_rd=x>=y%re
  end function
  elemental logical function ge_ds(x,y)
    type(dual2),intent(in)::x; real,intent(in)::y; ge_ds=x%re>=y
  end function
  elemental logical function ge_sd(x,y)
    real,intent(in)::x; type(dual2),intent(in)::y; ge_sd=x>=y%re
  end function
  elemental logical function ge_di(x,y)
    type(dual2),intent(in)::x; integer,intent(in)::y; ge_di=x%re>=y
  end function
  elemental logical function ge_id(x,y)
    integer,intent(in)::x; type(dual2),intent(in)::y; ge_id=x>=y%re
  end function

  elemental logical function eq_dd(x,y)
    type(dual2),intent(in)::x,y; eq_dd=x%re==y%re
  end function
  elemental logical function eq_dr(x,y)
    type(dual2),intent(in)::x; real(c_double),intent(in)::y; eq_dr=x%re==y
  end function
  elemental logical function eq_rd(x,y)
    real(c_double),intent(in)::x; type(dual2),intent(in)::y; eq_rd=x==y%re
  end function
  elemental logical function eq_ds(x,y)
    type(dual2),intent(in)::x; real,intent(in)::y; eq_ds=x%re==y
  end function
  elemental logical function eq_sd(x,y)
    real,intent(in)::x; type(dual2),intent(in)::y; eq_sd=x==y%re
  end function
  elemental logical function eq_di(x,y)
    type(dual2),intent(in)::x; integer,intent(in)::y; eq_di=x%re==y
  end function
  elemental logical function eq_id(x,y)
    integer,intent(in)::x; type(dual2),intent(in)::y; eq_id=x==y%re
  end function

  elemental logical function ne_dd(x,y)
    type(dual2),intent(in)::x,y; ne_dd=x%re/=y%re
  end function
  elemental logical function ne_dr(x,y)
    type(dual2),intent(in)::x; real(c_double),intent(in)::y; ne_dr=x%re/=y
  end function
  elemental logical function ne_rd(x,y)
    real(c_double),intent(in)::x; type(dual2),intent(in)::y; ne_rd=x/=y%re
  end function
  elemental logical function ne_ds(x,y)
    type(dual2),intent(in)::x; real,intent(in)::y; ne_ds=x%re/=y
  end function
  elemental logical function ne_sd(x,y)
    real,intent(in)::x; type(dual2),intent(in)::y; ne_sd=x/=y%re
  end function
  elemental logical function ne_di(x,y)
    type(dual2),intent(in)::x; integer,intent(in)::y; ne_di=x%re/=y
  end function
  elemental logical function ne_id(x,y)
    integer,intent(in)::x; type(dual2),intent(in)::y; ne_id=x/=y%re
  end function

  subroutine potlibc_dsyev(jobz,uplo,n,a,lda,w,work,lwork,info)
    character, intent(in) :: jobz,uplo
    integer, intent(in) :: n,lda,lwork
    type(dual2), intent(inout) :: a(lda,*),work(*)
    type(dual2), intent(out) :: w(*)
    integer, intent(out) :: info
    type(dual2), allocatable :: original(:,:)
    real(c_double), allocatable :: matrix(:,:),values(:),workspace(:)
    real(c_double) :: da,db,dab,left_a,left_b,denominator
    integer :: i,j,p,q,real_lwork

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
      da=0.0_c_double
      db=0.0_c_double
      dab=0.0_c_double
      do q=1,n
        do p=1,n
          da=da+matrix(p,i)*original(p,q)%a*matrix(q,i)
          db=db+matrix(p,i)*original(p,q)%b*matrix(q,i)
          dab=dab+matrix(p,i)*original(p,q)%ab*matrix(q,i)
        end do
      end do
      do j=1,n
        if (j == i) cycle
        denominator=values(i)-values(j)
        if (denominator == 0.0_c_double) cycle
        left_a=0.0_c_double
        left_b=0.0_c_double
        do q=1,n
          do p=1,n
            left_a=left_a+matrix(p,j)*original(p,q)%a*matrix(q,i)
            left_b=left_b+matrix(p,j)*original(p,q)%b*matrix(q,i)
          end do
        end do
        dab=dab+2.0_c_double*left_a*left_b/denominator
      end do
      w(i)=dual2(values(i),da,db,dab)
    end do
    do q=1,n
      do p=1,n
        a(p,q)=dual2(matrix(p,q),0.0_c_double,0.0_c_double,0.0_c_double)
      end do
    end do
  end subroutine

  ! Lowest eigenvalue of a real symmetric matrix, with its derivatives.
  !
  ! seed_a and seed_b are the largest components of the two seeds. They give
  ! the derivatives of the matrix a scale. Where the lowest state meets another
  ! one, the eigenvalue has a derivative only when both states change alike.
  ! Otherwise the surface has a kink there and the derivative is NaN.
  function lowest_eigenvalue(matrix,seed_a,seed_b) result(lowest)
    use, intrinsic :: ieee_arithmetic, only: ieee_quiet_nan, ieee_value
    type(dual2), intent(in) :: matrix(:,:)
    real(c_double), intent(in) :: seed_a,seed_b
    type(dual2) :: lowest
    ! States closer than this meet, in units of the energy.
    real(c_double), parameter :: meeting = 1d-13
    ! States whose derivatives differ by less than this change alike. It is
    ! above the difference that two states closer than `meeting` have where
    ! their coupling fades with the distance.
    real(c_double), parameter :: alike = 1d-10
    real(c_double) :: states(size(matrix,1),size(matrix,1))
    real(c_double), dimension(size(matrix,1),size(matrix,1)) :: da,db,dab
    real(c_double) :: values(size(matrix,1)),work(8*size(matrix,1)),undefined
    integer :: n,met,other,p,q,info

    n=size(matrix,1)
    undefined=ieee_value(undefined,ieee_quiet_nan)
    states=matrix%re
    call dsyev('V','U',n,states,n,values,work,size(work),info)
    if (info /= 0) then
      lowest=dual2(undefined,undefined,undefined,undefined)
      return
    end if
    da=between_states(matrix%a)
    db=between_states(matrix%b)
    dab=between_states(matrix%ab)
    met=count(values-values(1) <= meeting)
    do other=met+1,n
      do q=1,met
        do p=1,met
          dab(p,q)=dab(p,q)+(da(p,other)*db(other,q)+db(p,other)*da(other,q)) &
            /(values(1)-values(other))
        end do
      end do
    end do
    lowest=dual2(values(1),da(1,1),db(1,1),dab(1,1))
    if (.not. change_alike(da,seed_a)) lowest%a=undefined
    if (.not. change_alike(db,seed_b)) lowest%b=undefined
    if (lowest%a /= lowest%a .or. lowest%b /= lowest%b .or. &
        .not. change_alike(dab,seed_a*seed_b)) lowest%ab=undefined

  contains

    function between_states(derivative) result(block)
      real(c_double), intent(in) :: derivative(:,:)
      real(c_double) :: block(n,n)
      block=matmul(transpose(states),matmul(derivative,states))
    end function

    logical function change_alike(derivative,seed)
      real(c_double), intent(in) :: derivative(:,:),seed
      integer :: row,column
      change_alike=.true.
      do column=1,met
        do row=1,met
          if (abs(derivative(row,column)-merge(derivative(1,1),0.0_c_double, &
              row == column)) > alike*seed) change_alike=.false.
        end do
      end do
    end function
  end function

end module dual2_mod
