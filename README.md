# cascadia

A small, modern Fortran (2008) library of finite-volume primitives for solving
hyperbolic and parabolic conservation laws on structured 2D Cartesian grids.

`cascadia` is intended as a teaching / research kernel: it favours readable,
well-documented modules over raw performance, but it is fast enough for
production-scale advection–diffusion problems on a single node.

## Features

- Cell-centred structured grids with configurable ghost layers
- Boundary conditions: Dirichlet, Neumann, periodic
- Spatial discretisations: first-order upwind, Lax–Friedrichs, second-order
  central
- Time integration: forward Euler, midpoint RK2, classical RK4
- Adaptive time stepping driven by an advective CFL estimate
- VTK (legacy) structured-points output for ParaView / VisIt
- Conservation diagnostics (mass, L1 / L2 / L∞ norms, total variation)
- OpenMP-parallel inner loops

## Building

```
make            # builds libcascadia.a and the examples
make test       # runs the test suite
make clean
```

Requires `gfortran >= 9` (or any compiler supporting Fortran 2008 + OpenMP).

## Quick start

```fortran
use cascadia
type(grid_t)   :: g
type(solver_t) :: s

call grid_init(g, nx=200, ny=200, xmin=0.0_dp, xmax=1.0_dp, &
                                 ymin=0.0_dp, ymax=1.0_dp, nghost=2)
call solver_init(s, g, scheme=SCHEME_UPWIND, integrator=INT_RK2)
call solver_set_velocity(s, u=1.0_dp, v=0.5_dp)
call solver_set_diffusivity(s, kappa=1.0e-4_dp)
call solver_run(s, t_end=1.0_dp, cfl=0.45_dp)
call solver_write_vtk(s, "out.vtk")
```

See `examples/advect2d.f90` for a complete, runnable program.

## Layout

```
src/
  kinds.f90       precision kinds
  grid.f90        grid type, geometry, ghost cells
  bc.f90          boundary conditions
  flux.f90        spatial flux schemes
  integrate.f90   time integrators
  stats.f90       diagnostics
  io.f90          VTK output
  solver.f90      top-level driver
  cascadia.f90    public umbrella module
examples/
tests/
```

## License

MIT.
