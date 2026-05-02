!> Spatial discretisations for the linear advection-diffusion equation
!>
!>     du/dt + u_adv * du/dx + v_adv * du/dy = kappa * laplacian(u)
!>
!> Each routine returns the right-hand side rhs = -div(F) on the interior.
module cascadia_flux
  use cascadia_kinds
  use cascadia_grid
  implicit none
  private

  public :: SCHEME_UPWIND, SCHEME_LAXF, SCHEME_CENTRAL
  public :: flux_rhs

  integer, parameter :: SCHEME_UPWIND  = 1
  integer, parameter :: SCHEME_LAXF    = 2
  integer, parameter :: SCHEME_CENTRAL = 3

contains

  !> Compute rhs(i,j) on the interior (1:nx, 1:ny). Ghost cells of u must be
  !> up to date before calling.
  subroutine flux_rhs(g, u, u_adv, v_adv, kappa, scheme, rhs)
    type(grid_t), intent(in) :: g
    real(dp), intent(in)  :: u(1-g%nghost:, 1-g%nghost:)
    real(dp), intent(in)  :: u_adv, v_adv, kappa
    integer,  intent(in)  :: scheme
    real(dp), intent(out) :: rhs(1-g%nghost:, 1-g%nghost:)

    integer  :: i, j
    real(dp) :: dx, dy, ax, ay, lap, adv

    dx = g%dx
    dy = g%dy

    rhs = 0.0_dp

    !$omp parallel do private(i, j, ax, ay, lap, adv) shared(rhs, u)
    do i = 1, g%nx
       do j = 1, g%ny
          select case (scheme)
          case (SCHEME_UPWIND)
             ! First-order upwind: take the upstream cell.
             if (u_adv >= 0.0_dp) then
                ax = u_adv * (u(i, j) - u(i - 1, j)) / dx
             else
                ax = u_adv * (u(i + 1, j) - u(i, j)) / dx
             end if
             if (v_adv >= 0.0_dp) then
                ay = v_adv * (u(i, j) - u(i, j - 1)) / dy
             else
                ay = v_adv * (u(i, j + 1) - u(i, j)) / dx
             end if
             adv = ax + ay

          case (SCHEME_LAXF)
             ! Lax-Friedrichs: central difference plus numerical viscosity.
             ax = u_adv * (u(i + 1, j) - u(i - 1, j)) / (2.0_dp * dx)
             ay = v_adv * (u(i, j + 1) - u(i, j - 1)) / (2.0_dp * dy)
             adv = ax + ay &
                  - 0.5_dp * abs(u_adv) * (u(i + 1, j) - 2.0_dp*u(i,j) + u(i - 1, j)) / dx &
                  - 0.5_dp * abs(v_adv) * (u(i, j + 1) - 2.0_dp*u(i,j) + u(i, j - 1)) / dy

          case (SCHEME_CENTRAL)
             ! Plain second-order central difference. Unstable for pure
             ! advection without enough diffusion; user beware.
             ax = u_adv * (u(i + 1, j) - u(i - 1, j)) / (2.0_dp * dx)
             ay = v_adv * (u(i, j + 1) - u(i, j - 1)) / (2.0_dp * dy)
             adv = ax + ay
          end select

          ! Diffusion: standard 5-point laplacian.
          lap = (u(i + 1, j) - 2.0_dp*u(i, j) + u(i - 1, j)) / (dx*dx) &
              + (u(i, j + 1) - 2.0_dp*u(i, j) + u(i, j - 1)) / (dy*dy)

          rhs(i, j) = -adv + kappa * lap
       end do
    end do
    !$omp end parallel do
  end subroutine flux_rhs

end module cascadia_flux
