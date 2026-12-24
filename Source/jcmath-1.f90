!jcmath-1.f90
module jcmath1
  implicit none
  use iso_c_binding, only: c_int, c_double, c_long_DOUBLE
  integer, parameter :: c_ldbl = kind(c_long_DOUBLE)

    integer, parameter :: dp = kind(1.0d0)  ! Usually 64-bit
    integer, parameter :: real80 = selected_real_kind(p=18) 
    ! p=18 means at least 18 decimal digits precision (80-bit)

    ! real(dp) :: x_dp
    ! real(real80) :: x_real80

    ! Assign a double precision value
    ! x_dp = 3.141592653589793238d0

    ! Cast from double precision to real80
    ! x_real80 = real(x_dp, kind=real80)

  integer, parameter :: mi_len = 16
  integer, parameter :: mi_max = 1000000000
  logical :: roundDown, roundUp ! have to be set before other functions are called.
contains
  subroutine SetRoundUp(trueOrFalse)
    integer(c_int), intent(in) :: trueOrFalse
    roundUp = (trueOrFalse .NE. 0)
  end subroutine SetRoundUp
  subroutine SetRoundDown(trueOrFalse)
    integer(c_int), intent(in) :: trueOrFalse
    roundDown = (trueOrFalse .NE. 0) 
  end subroutine SetRoundDown
  subroutine init_jcmath()
    roundUp = .true
    roundDown = .true
  end subroutine init_jcmath
  subroutine absl(x, y)
    real(c_ldbl), intent(in) :: x
    real(c_ldbl), intent(out) :: y
    y = x
    if (y .LT. 0.0_c_ldbl) y = -y
  end subroutine absl
  subroutine adjustl(g, y)
    real(c_ldbl), intent(in) :: g
    real(c_double), intent(out) :: y
    real(c_ldbl) :: c
    y = dble(g)_c_double
    c = real(y, kind=c_ldbl)
    if (c .EQ. g) then
      return
    end if
    if (roundDown .or. (c > g)) then
      g = g * 2
      g = g - c
      y = dble(g)_c_double
    else if (roundUp .or. (c < g)) then
      c = c * 2
      c = c - g
      y = dble(c)_c_double
    end if
  end subroutine adjustl
  subroutine multinvl(x, y, r)
    real(c_ldbl), intent(in) :: x
    real(c_double), intent(in) :: r  ! only use r to test the output of the function (that had previously used zero as its r value), otherwise set it to zero (0.0)
    real(c_double), intent(out) :: y
    integer :: a
    real(c_ldbl) :: arr(mi_len), g, one
    if (r .EQ. 0.0_c_double) then
      g = 1.0_c_ldbl / x
    else
      g = real(r)_c_ldbl
    end if
    do p = 1, mi_len
      arr(p) = 0.0_c_ldbl
    end do
    do i = 1, mi_max
      one = g * x
      if (one .EQ. 1.0_c_ldbl) then
        ! y = dble(g)_c_double
        call adjustl(g, y)
        return
      end if
      a = mod(i, mi_len)
      if (a .EQ. 0) a = mi_len
      arr(a) = g
      g = g * (2.0_c_ldbl - one)
      do j = 1, mi_len
        if (g .EQ. arr(j)) then
          ! y = dble(g)_c_double
          call adjustl(g, y)
          return
        end if
      end do
    end do
    ! y = dble(g)_c_double
    call adjustl(g, y)
  end subroutine multinvl
  subroutine divl(n, d, y)
    real(c_ldbl), intent(in) :: n, d
    real(c_double), intent(out) :: y
    call multinvl(d, y, 0d0)
    d = real(y, kind = c_ldbl) * n
    call adjustl(d, y)
  end subroutine divl
  subroutine div(n, d, r)
    real(c_double), intent(in) :: n, d
    real(c_double), intent(out) :: r
    real(c_ldbl) :: a, b
    a = real(n, kind = c_ldbl)
    b = real(d, kind = c_ldbl)
    call divl(a, b, r)
  end subroutine div
  subroutine round(a, prec, r)
    real(c_double), intent(in) :: a, prec ! prec = 1d0
    real(c_double), intent(out) :: r
    real(c_double) :: b
    b = prec * a
    b = b + 0.5
    b = real(INT(b), kind = c_double)
    call div(b, prec, r)
  end subroutine round
  subroutine nthroot(x, n, r)
    real(c_double), intent(in) :: x
    integer(c_int), intent(in) :: n
    real(c_double), intent(out) :: r
    real(c_double) :: q, a, g
    call multinvl(real(n, kind = c_ldbl), a, 0.0d0)
    g = x ** a
    call div(x, g ** real(n-1, kind = c_double), q)
    a = real(n-1, kind = c_double) * g + q
    call div(a, real(n, kind = c_double), r)
  end subroutine nthroot
  subroutine sqrt(x, r)
    real(c_double), intent(in) :: x
    real(c_double), intent(out) :: r
    call nthroot(x, 2, r)
  end subroutine sqrt
  subroutine cbrt(x, r)
    real(c_double), intent(in) :: x
    real(c_double), intent(out) :: r
    call nthroot(x, 3, r)
  end subroutine cbrt

  subroutine array_sum(arr, n, sum)
    integer, intent(in) :: n
    real(c_double), intent(in) :: arr(*)
    real(c_double), intent(out) :: sum
    sum = 0.0_c_double
    do i = 1, n
      sum = sum + arr(i)
    end do
  end subroutine array_sum
end module mylib
