!> Explicit time integrators.
!>
!> Each integrator advances u from t to t + dt using the rhs provided by
!> cascadia_flux. BCs are reapplied between stages via the bc_cb callback.
module cascadia_integrate
  use cascadia_kinds
  use cascadia_grid
  use cascadia_flux
  implicit none
  private

  public :: INT_EULER, INT_RK2, INT_RK4
  public :: integrate_step
  public :: cfl_dt

  integer, parameter :: INT_EULER = 1
  integer, parameter :: INT_RK2   = 2
  integer, parameter :: INT_RK4   = 3

  abstract interface
     subroutine bc_cb_i(g, f)
       import :: grid_t, dp
       type(grid_t), intent(in) :: g
       real(dp), intent(inout) :: f(1-g%nghost:, 1-g%nghost:)
     end subroutine bc_cb_i
  end interface

contains

  !> Maximum stable time step from the advective CFL condition,
  !>     dt <= cfl * min(dx, dy) / (|u| + |v|).
  pure function cfl_dt(g, u_adv, v_adv, cfl) result(dt)
    type(grid_t), intent(in) :: g
    real(dp), intent(in) :: u_adv, v_adv, cfl
    real(dp) :: dt, denom, h
    h = min(g%dx, g%dy)
    denom = abs(u_adv) + abs(v_adv)
    if (denom > 0.0_dp) then
       dt = cfl * h / denom
    else
       dt = huge(1.0_dp)
    end if
  end function cfl_dt

  subroutine integrate_step(g, u, u_adv, v_adv, kappa, scheme, integrator, &
                            dt, bc_cb)
    type(grid_t), intent(in) :: g
    real(dp), intent(inout) :: u(1-g%nghost:, 1-g%nghost:)
    real(dp), intent(in) :: u_adv, v_adv, kappa, dt
    integer,  intent(in) :: scheme, integrator
    procedure(bc_cb_i)   :: bc_cb

    real(dp), allocatable :: k1(:,:), k2(:,:), k3(:,:), k4(:,:), utmp(:,:)

    call grid_alloc_field(g, k1)
    call grid_alloc_field(g, utmp)

    select case (integrator)
    case (INT_EULER)
       call flux_rhs(g, u, u_adv, v_adv, kappa, scheme, k1)
       u = u + dt * k1
       call bc_cb(g, u)

    case (INT_RK2)
       ! Midpoint method: k1 = f(u),  u_mid = u + dt*k1,  u^{n+1} = u + dt*k2
       call grid_alloc_field(g, k2)
       call flux_rhs(g, u, u_adv, v_adv, kappa, scheme, k1)
       utmp = u + dt * k1
       call bc_cb(g, utmp)
       call flux_rhs(g, utmp, u_adv, v_adv, kappa, scheme, k2)
       u = u + dt * k2
       call bc_cb(g, u)

    case (INT_RK4)
       call grid_alloc_field(g, k2)
       call grid_alloc_field(g, k3)
       call grid_alloc_field(g, k4)
       call flux_rhs(g, u, u_adv, v_adv, kappa, scheme, k1)
       utmp = u + 0.5_dp * dt * k1
       call bc_cb(g, utmp)
       call flux_rhs(g, utmp, u_adv, v_adv, kappa, scheme, k2)
       utmp = u + 0.5_dp * dt * k2
       call bc_cb(g, utmp)
       call flux_rhs(g, utmp, u_adv, v_adv, kappa, scheme, k3)
       utmp = u + dt * k3
       call bc_cb(g, utmp)
       call flux_rhs(g, utmp, u_adv, v_adv, kappa, scheme, k4)
       u = u + (dt / 6.0_dp) * (k1 + 2.0_dp*k2 + 2.0_dp*k3 + k4)
       call bc_cb(g, u)
    end select
  end subroutine integrate_step

end module cascadia_integrate
