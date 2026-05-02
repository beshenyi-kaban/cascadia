!> Structured 2D Cartesian grid with ghost cells.
!>
!> The interior of the grid covers the index range (1:nx, 1:ny). Ghost cells
!> occupy (1-nghost:0, :), (nx+1:nx+nghost, :) and similarly in y.
!>
!> The grid is cell-centred: cell (i,j) is centred at
!>     x_i = xmin + (i - 0.5) * dx
!>     y_j = ymin + (j - 0.5) * dy
!> with dx = (xmax - xmin) / nx and dy = (ymax - ymin) / ny.
module cascadia_grid
  use cascadia_kinds
  implicit none
  private

  public :: grid_t, grid_init, grid_free, grid_xc, grid_yc, grid_alloc_field

  type :: grid_t
     integer  :: nx = 0, ny = 0
     integer  :: nghost = 1
     real(dp) :: xmin = 0.0_dp, xmax = 1.0_dp
     real(dp) :: ymin = 0.0_dp, ymax = 1.0_dp
     real(dp) :: dx = 0.0_dp, dy = 0.0_dp
     logical  :: periodic_x = .false.
     logical  :: periodic_y = .false.
  end type grid_t

contains

  subroutine grid_init(g, nx, ny, xmin, xmax, ymin, ymax, nghost, &
                       periodic_x, periodic_y)
    type(grid_t), intent(out) :: g
    integer,  intent(in) :: nx, ny
    real(dp), intent(in) :: xmin, xmax, ymin, ymax
    integer,  intent(in), optional :: nghost
    logical,  intent(in), optional :: periodic_x, periodic_y

    g%nx = nx
    g%ny = ny
    g%xmin = xmin; g%xmax = xmax
    g%ymin = ymin; g%ymax = ymax
    if (present(nghost)) g%nghost = nghost
    if (present(periodic_x)) g%periodic_x = periodic_x
    if (present(periodic_y)) g%periodic_y = periodic_y

    ! Cell width: domain length divided by number of cells.
    g%dx = (xmax - xmin) / real(nx - 1, dp)
    g%dy = (ymax - ymin) / real(ny - 1, dp)
  end subroutine grid_init

  subroutine grid_free(g)
    type(grid_t), intent(inout) :: g
    g%nx = 0; g%ny = 0
  end subroutine grid_free

  !> Cell-centre x coordinate of column i (1-based).
  pure function grid_xc(g, i) result(x)
    type(grid_t), intent(in) :: g
    integer, intent(in) :: i
    real(dp) :: x
    x = g%xmin + (real(i, dp) - 0.5_dp) * g%dx
  end function grid_xc

  !> Cell-centre y coordinate of row j (1-based).
  pure function grid_yc(g, j) result(y)
    type(grid_t), intent(in) :: g
    integer, intent(in) :: j
    real(dp) :: y
    y = g%ymin + (real(j, dp) - 0.5_dp) * g%dy
  end function grid_yc

  !> Allocate a cell-centred field with ghost cells, initialised to zero.
  subroutine grid_alloc_field(g, f)
    type(grid_t), intent(in) :: g
    real(dp), allocatable, intent(out) :: f(:,:)
    integer :: ng
    ng = g%nghost
    allocate(f(1-ng:g%nx+ng, 1-ng:g%ny+ng))
    f = 0.0_dp
  end subroutine grid_alloc_field

end module cascadia_grid
