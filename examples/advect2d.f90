!> Solid-body rotation of a Gaussian blob via 2D linear advection-diffusion.
program advect2d
  use cascadia
  implicit none

  type(grid_t)   :: g
  type(solver_t) :: s
  real(dp) :: m0, m1

  call grid_init(g, nx=200, ny=200, &
                  xmin=0.0_dp, xmax=1.0_dp, &
                  ymin=0.0_dp, ymax=1.0_dp, &
                  nghost=1, periodic_x=.true., periodic_y=.true.)

  call solver_init(s, g, scheme=SCHEME_UPWIND, integrator=INT_RK2)
  call solver_set_velocity(s, u=1.0_dp, v=0.5_dp)
  call solver_set_diffusivity(s, kappa=1.0e-4_dp)
  call solver_set_bc(s, BC_PERIODIC, BC_PERIODIC)
  call solver_set_initial(s, gaussian)

  m0 = stats_mass(g, s%u)
  call solver_run(s, t_end=1.0_dp, cfl=0.45_dp)
  m1 = stats_mass(g, s%u)

  print '(A,I0,A,ES12.4)', 'steps=', s%nsteps, '  t=', s%t
  print '(A,ES16.8)',      'mass(0)=', m0
  print '(A,ES16.8)',      'mass(T)=', m1
  print '(A,ES16.8)',      'rel mass err=', (m1 - m0) / m0

  call solver_write_vtk(s, 'advect2d.vtk', 'u')
  call solver_free(s)

contains
  pure function gaussian(x, y) result(z)
    real(dp), intent(in) :: x, y
    real(dp) :: z, r2
    r2 = (x - 0.5_dp)**2 + (y - 0.5_dp)**2
    z = exp(-r2 / 0.01_dp)
  end function gaussian
end program advect2d
