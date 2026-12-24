!jcmath-1.f90
module jcmath1
  implicit none
  use iso_c_binding, only: c_int, c_double, c_long_double
  logical :: roundDown, roundUp ! have to be set before other functions are called.
  integer, parameter :: mi_len = 16
  integer, parameter :: mi_max = 1000000000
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
    call SetRoundUp(1)
    call SetRoundDown(1)
  end subroutine init_jcmath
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
  subroutine multinvl(x, y, r)
    real(c_long_double), intent(in) :: x
    real(c_double), intent(in) :: r  ! only use r to test the output of the function (that had previously used zero as its r value), otherwise set it to zero (0.0)
    real(c_double), intent(out) :: y
    integer :: a
    real(c_long_double) :: arr(mi_len), g, one
    if (r .EQ. 0.0_c_double) then
      g = 1.0_c_long_double / x
    else
      g = real(r)_c_long_double
    end if
    do p = 1, mi_len
      arr(p) = 0.0_c_long_double
    end do
    do i = 1, mi_max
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
