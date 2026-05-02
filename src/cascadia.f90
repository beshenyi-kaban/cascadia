!> Public umbrella module. `use cascadia` to get everything at once.
module cascadia
  use cascadia_kinds
  use cascadia_grid
  use cascadia_bc
  use cascadia_flux
  use cascadia_integrate
  use cascadia_stats
  use cascadia_io
  use cascadia_solver
  implicit none
  public
end module cascadia
