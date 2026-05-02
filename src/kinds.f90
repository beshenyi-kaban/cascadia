!> Precision kinds used throughout cascadia.
!>
!> All public APIs use `dp` (double precision, ~15 decimal digits).
!> `sp` is provided for memory-bound storage of large auxiliary fields where
!> the loss of precision is acceptable.
module cascadia_kinds
  implicit none
  private

  public :: sp, dp, i4, i8

  integer, parameter :: sp = selected_real_kind(6, 37)
  integer, parameter :: dp = selected_real_kind(15, 307)
  integer, parameter :: i4 = selected_int_kind(9)
  integer, parameter :: i8 = selected_int_kind(15)

  ! Numerical tolerance used for "are we there yet?" comparisons on time.
  ! Exposed publicly for tests; do not modify at runtime.
  real(dp), parameter, public :: TIME_EPS = 1.0e-12_dp
end module cascadia_kinds
