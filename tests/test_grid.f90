program test_grid
  use cascadia
  implicit none
  type(grid_t) :: g
  real(dp), allocatable :: f(:,:)
  integer :: failures
  real(dp) :: x1, xN

  failures = 0

  call grid_init(g, nx=10, ny=8, &
                  xmin=0.0_dp, xmax=1.0_dp, &
                  ymin=0.0_dp, ymax=2.0_dp, &
                  nghost=2)

  ! Cell-centred: first centre at xmin + 0.5*dx, last at xmax - 0.5*dx.
  x1 = grid_xc(g, 1)
  xN = grid_xc(g, g%nx)
  if (abs(x1 - (g%xmin + 0.5_dp * g%dx)) > 1.0e-12_dp) then
     print *, 'FAIL: xc(1) = ', x1
     failures = failures + 1
  end if
  if (abs(xN - (g%xmax - 0.5_dp * g%dx)) > 1.0e-12_dp) then
     print *, 'FAIL: xc(N) = ', xN
     failures = failures + 1
  end if

  call grid_alloc_field(g, f)
  if (.not. allocated(f)) then
     print *, 'FAIL: field not allocated'
     failures = failures + 1
  end if
  if (lbound(f,1) /= 1 - g%nghost .or. ubound(f,1) /= g%nx + g%nghost) then
     print *, 'FAIL: x-bounds wrong: ', lbound(f,1), ubound(f,1)
     failures = failures + 1
  end if

  if (failures == 0) then
     print *, 'test_grid: OK'
  else
     print *, 'test_grid: ', failures, ' failure(s)'
     stop 1
  end if
end program test_grid
