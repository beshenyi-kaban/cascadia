!> Boundary condition application for cell-centred fields.
!>
!> Ghost cells are filled from interior values according to the requested BC
!> kind. All routines operate on a single scalar field; for systems, call once
!> per component.
module cascadia_bc
  use cascadia_kinds
  use cascadia_grid
  implicit none
  private

  public :: BC_DIRICHLET, BC_NEUMANN, BC_PERIODIC
  public :: bc_apply

  integer, parameter :: BC_DIRICHLET = 1
  integer, parameter :: BC_NEUMANN   = 2
  integer, parameter :: BC_PERIODIC  = 3

contains

  !> Fill ghost cells of f according to (kind_x, kind_y).
  !> dirichlet_value is used only for BC_DIRICHLET.
  subroutine bc_apply(g, f, kind_x, kind_y, dirichlet_value)
    type(grid_t), intent(in) :: g
    real(dp), intent(inout) :: f(1-g%nghost:, 1-g%nghost:)
    integer,  intent(in) :: kind_x, kind_y
    real(dp), intent(in), optional :: dirichlet_value

    integer  :: i, j, ng, nx, ny
    real(dp) :: dval

    ng = g%nghost
    nx = g%nx
    ny = g%ny
    dval = 0.0_dp
    if (present(dirichlet_value)) dval = dirichlet_value

    ! ---- x boundaries ----
    select case (kind_x)
    case (BC_DIRICHLET)
       do j = 1, ny
          do i = 1, ng
             f(1 - i, j)      = dval
             f(nx + i, j)     = dval
          end do
       end do
    case (BC_NEUMANN)
       ! Zero-gradient: ghost equals nearest interior cell.
       do j = 1, ny
          do i = 1, ng
             f(1 - i, j)  = f(i, j)
             f(nx + i, j) = f(nx - i, j)
          end do
       end do
    case (BC_PERIODIC)
       ! Wrap around: leftmost ghost <- rightmost interior, etc.
       do j = 1, ny
          f(0,    j) = f(nx, j)
          f(nx+1, j) = f(1,  j)
       end do
    end select

    ! ---- y boundaries ----
    select case (kind_y)
    case (BC_DIRICHLET)
       do j = 1, ng
          do i = 1, nx
             f(i, 1 - j)  = dval
             f(i, ny + j) = dval
          end do
       end do
    case (BC_NEUMANN)
       do j = 1, ng
          do i = 1, nx
             f(i, 1 - j)  = f(i, j)
             f(i, ny + j) = f(i, ny - j)
          end do
       end do
    case (BC_PERIODIC)
       do i = 1, nx
          f(i, 0)    = f(i, ny)
          f(i, ny+1) = f(i, 1)
       end do
    end select
  end subroutine bc_apply

end module cascadia_bc
