subroutine read_csv(filename, nrows, ncols, data_out, ierr)
  ! Reads a CSV file and fills a 2D array with the entries.
  !
  ! Parameters
  ! ----------
  ! filename : path to the CSV file
  ! nrows    : number of data rows    (excluding header)
  ! ncols    : number of columns
  !
  ! Output
  ! ------
  ! data_out : array of values read   (nrows, ncols)
  ! ierr     : 0 on success, non-zero on failure

  implicit none

  character(len=*), intent(in)  :: filename
  integer,          intent(in)  :: nrows, ncols
  real(8),          intent(out) :: data_out(nrows, ncols)
  integer,          intent(out) :: ierr

  ! Local variables
  integer            :: unit, i, ios
  character(len=512) :: line
  character(len=64)  :: token
  integer            :: pos, next, col

  ierr = 0
  unit = 20

  open(unit=unit, file=trim(filename), status='old', action='read', iostat=ios)
  if (ios /= 0) then
    write(*,*) 'ERROR: could not open file: ', trim(filename)
    ierr = 1
    return
  end if

  ! ----------------------------------------------------------------
  ! Skip header line
  ! ----------------------------------------------------------------
  !read(unit, '(A)', iostat=ios) line
  !if (ios /= 0) then
  !  write(*,*) 'ERROR: could not read header line'
  !  ierr = 2
  !  close(unit)
  !  return
  !end if

  ! ----------------------------------------------------------------
  ! Read data rows
  ! ----------------------------------------------------------------
  do i = 1, nrows
    read(unit, '(A)', iostat=ios) line
    if (ios /= 0) then
      write(*,'(A,I0)') 'ERROR: failed reading row ', i
      ierr = 3
      close(unit)
      return
    end if

    ! Parse comma-separated tokens from the line
    pos = 1
    col = 1
    do while (col <= ncols)
      ! Find next comma or end of string
      next = index(line(pos:), ',')

      if (next == 0) then
        ! No more commas: take the rest of the line as last token
        token = adjustl(trim(line(pos:)))
      else
        token = adjustl(trim(line(pos : pos + next - 2)))
        pos   = pos + next
      end if

      read(token, *, iostat=ios) data_out(i, col)
      if (ios /= 0) then
        write(*,'(A,I0,A,I0)') 'ERROR: could not parse value at row ', i, ', col ', col
        ierr = 4
        close(unit)
        return
      end if

      col = col + 1
      if (next == 0) exit   ! end of line reached
    end do

  end do

  close(unit)

end subroutine read_csv