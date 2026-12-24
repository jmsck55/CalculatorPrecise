!jcmath-1.f90
module jcmath1
  implicit none
  use iso_c_binding, only: c_int, c_double
contains
  subroutine absl(x, y)
    real(c_long_double), intent(in) :: x
    real(c_long_double), intent(out) :: y
    y = x
    if (y .LT. 0.0_c_long_double) y = -y
  end subroutine absl

  subroutine multinvl(x, y, g, n, len)
    real(c_long_double), intent(in) :: x, g
    real(c_double), intent(out) :: y
    integer, intent(in) :: n, len, a
    real(c_long_double) :: arr(*), one
    if (g .EQ. 0.0_c_long_double) then
      if (x .EQ. 0.0_c_long_double) then
        y = nan(8.0)_c_double
        return
      end if
      g = 1.0_c_long_double / x
    end if
    if (n .EQ. 0) n = 1000000 
    if (len .EQ. 0) len = 16
    do p = 1, len
      arr(p) = 0.0_c_long_double
    end do
    do i = 1, n
      one = g * x
      if (one .EQ. 1.0_c_long_double) then
        y = g
        return
      end if
      a = mod(i, len)
      if (a .EQ. 0) a = len
      arr(a) = g
      g = g * (2.0_c_long_double - one)
      do j = 1, len
        if (g .EQ. arr(j)) then
          y = dble(g)_c_double
          return
        end if
      end do
    end do
    y = dble(g)_c_double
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
