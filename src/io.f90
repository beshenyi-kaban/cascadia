!> Legacy VTK structured-points output for ParaView / VisIt.
module cascadia_io
  use cascadia_kinds
  use cascadia_grid
  implicit none
  private

  public :: io_write_vtk

contains

  !> Write u as a STRUCTURED_POINTS VTK file. Only interior cells are written.
  subroutine io_write_vtk(g, u, filename, field_name)
    type(grid_t), intent(in) :: g
    real(dp), intent(in) :: u(1-g%nghost:, 1-g%nghost:)
    character(len=*), intent(in) :: filename
    character(len=*), intent(in), optional :: field_name

    integer :: unit, i, j, ios
    character(len=64) :: fname

    fname = 'scalar'
    if (present(field_name)) fname = field_name

    open(newunit=unit, file=filename, status='replace', action='write', &
         form='formatted', iostat=ios)
    if (ios /= 0) return

    write(unit, '(A)') '# vtk DataFile Version 3.0'
    write(unit, '(A)') 'cascadia output'
    write(unit, '(A)') 'ASCII'
    write(unit, '(A)') 'DATASET STRUCTURED_POINTS'
    write(unit, '(A,3I8)')   'DIMENSIONS ', g%nx, g%ny, 1
    write(unit, '(A,3ES16.8)') 'ORIGIN ', g%xmin, g%ymin, 0.0_dp
    write(unit, '(A,3ES16.8)') 'SPACING ', g%dx, g%dy, 1.0_dp
    write(unit, '(A,I12)')    'POINT_DATA ', g%nx * g%ny
    write(unit, '(A,A,A)')    'SCALARS ', trim(fname), ' double 1'
    write(unit, '(A)')        'LOOKUP_TABLE default'

    ! VTK expects fastest-varying index first (x), then y, then z.
    do i = 1, g%nx
       do j = 1, g%ny
          write(unit, '(ES16.8)') u(i, j)
       end do
    end do

    close(unit)
  end subroutine io_write_vtk

end module cascadia_io
