!jcmath-1.f90
module jcmath1
  implicit none
  use iso_c_binding, only: c_int, c_double, c_long_double
  logical :: roundDown, roundUp ! have to be set before other functions are called.
  integer, parameter :: mi_len = 16
  integer, parameter :: mi_max = 1000000
contains
  subroutine absl(x, y)
    real(c_long_double), intent(in) :: x
    real(c_long_double), intent(out) :: y
    y = x
    if (y .LT. 0.0_c_long_double) y = -y
  end subroutine absl
  subroutine adjustl(g, y)
    real(c_long_double), intent(in) :: g
    real(c_double), intent(out) :: y
    real(c_long_double) :: c
    y = dble(g)_c_double
    c = real(y, kind=c_long_double)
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
  subroutine multinvl(x, y, g, n)
    real(c_long_double), intent(in) :: x, g
    real(c_double), intent(out) :: y
    integer, intent(in) :: n, a
    real(c_long_double) :: arr(mi_len), one
    if (g .EQ. 0.0_c_long_double) then
      if (x .EQ. 0.0_c_long_double) then
        y = nan(8.0)_c_double
        return
      end if
      g = 1.0_c_long_double / x
    end if
    if (n .EQ. 0) n = mi_max
    do p = 1, mi_len
      arr(p) = 0.0_c_long_double
    end do
    do i = 1, n
      one = g * x
      if (one .EQ. 1.0_c_long_double) then
        ! y = dble(g)_c_double
        call adjustl(g, y)
        return
      end if
      a = mod(i, mi_len)
      if (a .EQ. 0) a = mi_len
      arr(a) = g
      g = g * (2.0_c_long_double - one)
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
