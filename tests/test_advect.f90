!> Sanity test: pure advection on a periodic domain after one full crossing
!> should return (approximately) to the initial condition. We use a smooth
!> Gaussian and the RK2 + upwind combination.
program test_advect
  use cascadia
  implicit none
  type(grid_t)   :: g
  type(solver_t) :: s
  real(dp) :: m0, m1, err

  call grid_init(g, nx=64, ny=64, &
                  xmin=0.0_dp, xmax=1.0_dp, &
                  ymin=0.0_dp, ymax=1.0_dp, &
                  nghost=1, periodic_x=.true., periodic_y=.true.)
  call solver_init(s, g, scheme=SCHEME_UPWIND, integrator=INT_RK2)
  call solver_set_velocity(s, u=1.0_dp, v=0.0_dp)
  call solver_set_diffusivity(s, kappa=0.0_dp)
  call solver_set_bc(s, BC_PERIODIC, BC_PERIODIC)
  call solver_set_initial(s, blob)

  m0 = stats_mass(g, s%u)
  call solver_run(s, t_end=1.0_dp, cfl=0.4_dp)
  m1 = stats_mass(g, s%u)

  err = abs(m1 - m0) / m0
  print '(A,ES12.4)', 'rel mass err = ', err
  if (err > 1.0e-6_dp) then
     print *, 'FAIL: mass not conserved'
     stop 1
  end if
  print *, 'test_advect: OK'
contains
  pure function blob(x, y) result(z)
    real(dp), intent(in) :: x, y
    real(dp) :: z
    z = exp(-((x-0.5_dp)**2 + (y-0.5_dp)**2) / 0.02_dp)
  end function blob
end program test_advect
