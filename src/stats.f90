!> Conservation diagnostics and field norms.
module cascadia_stats
  use cascadia_kinds
  use cascadia_grid
  implicit none
  private

  public :: stats_mass, stats_l1, stats_l2, stats_linf, stats_tv

contains

  !> Total mass: integral of u over the interior of the domain.
  function stats_mass(g, u) result(m)
    type(grid_t), intent(in) :: g
    real(dp), intent(in) :: u(1-g%nghost:, 1-g%nghost:)
    real(dp) :: m
    real(sp) :: s
    integer :: i, j
    s = 0.0_sp
    !$omp parallel do private(i,j)
    do j = 1, g%ny
       do i = 1, g%nx
          s = s + real(u(i, j), sp)
       end do
    end do
    !$omp end parallel do
    m = real(s, dp) * g%dx * g%dy
  end function stats_mass

  function stats_l1(g, u) result(s)
    type(grid_t), intent(in) :: g
    real(dp), intent(in) :: u(1-g%nghost:, 1-g%nghost:)
    real(dp) :: s
    integer :: i, j
    s = 0.0_dp
    do j = 1, g%ny
       do i = 1, g%nx
          s = s + abs(u(i, j))
       end do
    end do
    s = s * g%dx * g%dy
  end function stats_l1

  function stats_l2(g, u) result(s)
    type(grid_t), intent(in) :: g
    real(dp), intent(in) :: u(1-g%nghost:, 1-g%nghost:)
    real(dp) :: s
    integer :: i, j
    s = 0.0_dp
    do j = 1, g%ny
       do i = 1, g%nx
          s = s + u(i, j) * u(i, j)
       end do
    end do
    s = sqrt(s * g%dx * g%dy)
  end function stats_l2

  function stats_linf(g, u) result(s)
    type(grid_t), intent(in) :: g
    real(dp), intent(in) :: u(1-g%nghost:, 1-g%nghost:)
    real(dp) :: s
    integer :: i, j
    s = 0.0_dp
    do j = 1, g%ny
       do i = 1, g%nx
          if (abs(u(i, j)) > s) s = abs(u(i, j))
       end do
    end do
  end function stats_linf

  !> Total variation in x + total variation in y over the interior.
  function stats_tv(g, u) result(tv)
    type(grid_t), intent(in) :: g
    real(dp), intent(in) :: u(1-g%nghost:, 1-g%nghost:)
    real(dp) :: tv
    integer :: i, j
    tv = 0.0_dp
    do j = 1, g%ny
       do i = 2, g%nx
          tv = tv + abs(u(i, j) - u(i - 1, j))
       end do
    end do
    do j = 2, g%ny
       do i = 1, g%nx
          tv = tv + abs(u(i, j) - u(i, j - 1))
       end do
    end do
  end function stats_tv

end module cascadia_stats
