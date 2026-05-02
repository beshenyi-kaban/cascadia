!> Top-level driver tying grid + flux + integrator + BCs + IO together.
module cascadia_solver
  use cascadia_kinds
  use cascadia_grid
  use cascadia_bc
  use cascadia_flux
  use cascadia_integrate
  use cascadia_stats
  use cascadia_io
  implicit none
  private

  public :: solver_t
  public :: solver_init, solver_free
  public :: solver_set_velocity, solver_set_diffusivity
  public :: solver_set_initial, solver_set_bc
  public :: solver_run, solver_step
  public :: solver_write_vtk
  public :: solver_field

  type :: solver_t
     type(grid_t) :: g
     real(dp), allocatable :: u(:,:)
     real(dp) :: u_adv = 0.0_dp, v_adv = 0.0_dp
     real(dp) :: kappa = 0.0_dp
     real(dp) :: t = 0.0_dp
     integer  :: scheme = SCHEME_UPWIND
     integer  :: integrator = INT_RK2
     integer  :: bc_x = BC_PERIODIC
     integer  :: bc_y = BC_PERIODIC
     real(dp) :: bc_value = 0.0_dp
     integer  :: nsteps = 0
  end type solver_t

  ! Module-private cache used by the BC callback. Not reentrant, but the
  ! solver only ever runs one step at a time so this is safe in practice.
  type(solver_t), pointer :: bc_ctx => null()

contains

  subroutine solver_init(s, g, scheme, integrator)
    type(solver_t), intent(out), target :: s
    type(grid_t),   intent(in)  :: g
    integer, intent(in), optional :: scheme, integrator

    s%g = g
    if (present(scheme))     s%scheme = scheme
    if (present(integrator)) s%integrator = integrator
    call grid_alloc_field(s%g, s%u)
  end subroutine solver_init

  subroutine solver_free(s)
    type(solver_t), intent(inout) :: s
    if (allocated(s%u)) deallocate(s%u)
    call grid_free(s%g)
  end subroutine solver_free

  subroutine solver_set_velocity(s, u, v)
    type(solver_t), intent(inout) :: s
    real(dp), intent(in) :: u, v
    s%u_adv = u
    s%v_adv = v
  end subroutine solver_set_velocity

  subroutine solver_set_diffusivity(s, kappa)
    type(solver_t), intent(inout) :: s
    real(dp), intent(in) :: kappa
    s%kappa = kappa
  end subroutine solver_set_diffusivity

  subroutine solver_set_bc(s, bc_x, bc_y, value)
    type(solver_t), intent(inout) :: s
    integer, intent(in) :: bc_x, bc_y
    real(dp), intent(in), optional :: value
    s%bc_x = bc_x; s%bc_y = bc_y
    if (present(value)) s%bc_value = value
  end subroutine solver_set_bc

  subroutine solver_set_initial(s, f)
    type(solver_t), intent(inout) :: s
    interface
       pure function f(x, y) result(z)
         import :: dp
         real(dp), intent(in) :: x, y
         real(dp) :: z
       end function f
    end interface
    integer :: i, j
    do j = 1, s%g%ny
       do i = 1, s%g%nx
          s%u(i, j) = f(grid_xc(s%g, i), grid_yc(s%g, j))
       end do
    end do
  end subroutine solver_set_initial

  function solver_field(s) result(p)
    type(solver_t), intent(in), target :: s
    real(dp), pointer :: p(:,:)
    p => s%u
  end function solver_field

  ! ---- BC trampoline ----------------------------------------------------
  subroutine bc_trampoline(g, f)
    type(grid_t), intent(in) :: g
    real(dp), intent(inout) :: f(1-g%nghost:, 1-g%nghost:)
    call bc_apply(g, f, bc_ctx%bc_x, bc_ctx%bc_y, bc_ctx%bc_value)
  end subroutine bc_trampoline

  subroutine solver_step(s, dt)
    type(solver_t), intent(inout), target :: s
    real(dp), intent(in) :: dt
    bc_ctx => s
    call bc_apply(s%g, s%u, s%bc_x, s%bc_y, s%bc_value)
    call integrate_step(s%g, s%u, s%u_adv, s%v_adv, s%kappa, s%scheme, &
                        s%integrator, dt, bc_trampoline)
    s%t = s%t + dt
    s%nsteps = s%nsteps + 1
  end subroutine solver_step

  !> Run until t >= t_end using adaptive dt from the advective CFL.
  subroutine solver_run(s, t_end, cfl)
    type(solver_t), intent(inout) :: s
    real(dp), intent(in) :: t_end
    real(dp), intent(in), optional :: cfl
    real(dp) :: c, dt
    c = 0.45_dp
    if (present(cfl)) c = cfl

    do while (s%t < t_end)
       dt = cfl_dt(s%g, s%u_adv, s%v_adv, c)
       ! Clamp final step so we land exactly on t_end.
       if (s%t + dt > t_end) dt = t_end - s%t
       if (dt <= TIME_EPS) exit
       call solver_step(s, dt)
    end do
  end subroutine solver_run

  subroutine solver_write_vtk(s, filename, field_name)
    type(solver_t), intent(in) :: s
    character(len=*), intent(in) :: filename
    character(len=*), intent(in), optional :: field_name
    call io_write_vtk(s%g, s%u, filename, field_name)
  end subroutine solver_write_vtk

end module cascadia_solver
