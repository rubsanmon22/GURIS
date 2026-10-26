!=====================================================
! The subroutine read_fields_txt is an example to read fields from a txt file
! Update  : 03/06/2026
! Authors: R. Sandez and M. Cécere
!=====================================================

module mod_reader_txt
  use mod_precision
  use mod_config
  use mod_grid
  implicit none

contains

  subroutine read_fields_txt(cfg, grid)
    type(config_t), intent(in)  :: cfg
    type(grid_t), intent(out)   :: grid
    integer                     :: unit, ios, n, ntot, i, j, k
    character(len=2048)         :: line
    real(dp)                    :: xx, yy, zz, bx, by, bz, vplasx, vplasy, vplasz !ex, ey, ez
    logical                     :: exists
    logical, allocatable        :: filled(:,:,:)
    real(dp), parameter         :: coordinate_tolerance = 1.0e-6_dp

    ntot = cfg%nx * cfg%ny * cfg%nz
    inquire(file=trim(cfg%field_file), exist=exists)
    if (.not. exists) then
       write(*,*) "ERROR: field file does not exist: ", trim(cfg%field_file)
       stop
    end if
    call allocate_base_grid(grid, cfg%nx, cfg%ny, cfg%nz)
    call set_uniform_coordinates(grid, cfg%xmin, cfg%xmax, cfg%ymin, cfg%ymax, cfg%zmin, cfg%zmax)
    allocate(filled(grid%nx, grid%ny, grid%nz))
    filled = .false.
    print*, grid%dx, grid%dy, grid%dz
    open(newunit=unit, file=trim(cfg%field_file), status="old", action="read", iostat=ios)
    if (ios /= 0) stop "ERROR: could not open TXT field file"
    n = 0
    do
       read(unit, '(A)', iostat=ios) line
       if (ios /= 0) exit
       if (len_trim(line) == 0) cycle
       if (line(1:1) == '#') cycle
       read(line, *, iostat=ios) xx, yy, zz, bx, by, bz, vplasx, vplasy, vplasz !ex, ey, ez
       if (ios /= 0) cycle
       n = n + 1
       if (n > ntot) stop "ERROR: too many data rows in TXT field file"
       ! Indexar por las coordenadas evita depender del orden de las filas
       ! producido por el programa que generó el archivo.
       i = nint((xx - grid%xmin) / grid%dx) + 1
       j = nint((yy - grid%ymin) / grid%dy) + 1
       k = nint((zz - grid%zmin) / grid%dz) + 1
       if (i < 1 .or. i > grid%nx .or. j < 1 .or. j > grid%ny .or. &
           k < 1 .or. k > grid%nz) then
          write(*,*) "ERROR: coordinate outside configured grid: ", xx, yy, zz
          stop
       end if
       if (filled(i,j,k)) then
          write(*,*) "ERROR: duplicate coordinate in TXT field file: ", xx, yy, zz
          stop
       end if
       ! data_new.py escribe con formato %.6e; aceptar ese redondeo,
       ! pero seguir rechazando coordenadas de otra grilla.
       if (abs(xx-grid%x(i)) > coordinate_tolerance*max(1.0_dp,abs(grid%x(i))) .or. &
           abs(yy-grid%y(j)) > coordinate_tolerance*max(1.0_dp,abs(grid%y(j))) .or. &
           abs(zz-grid%z(k)) > coordinate_tolerance*max(1.0_dp,abs(grid%z(k)))) then
          write(*,*) "ERROR: TXT coordinates do not match the configured uniform grid: ", xx, yy, zz
          stop
       end if
       grid%bx(i,j,k)=bx; grid%by(i,j,k)=by; grid%bz(i,j,k)=bz !Lee en Teslas
       grid%vplasx(i,j,k)=vplasx; grid%vplasy(i,j,k)=vplasy; grid%vplasz(i,j,k)=vplasz !Lee en m/s
       filled(i,j,k) = .true.
       !grid%ex(i,j,k)=ex; grid%ey(i,j,k)=ey; grid%ez(i,j,k)=ez
    end do
    close(unit)
    if (n /= ntot) then
       write(*,*) "ERROR: wrong number of rows in TXT file."
       write(*,*) " Read rows:     ", n
       write(*,*) " Expected rows: ", ntot
       stop
    end if
    if (count(filled) /= ntot) then
       write(*,*) "ERROR: TXT file leaves grid nodes unfilled."
       stop
    end if
    deallocate(filled)
    write(*,*) "Read TXT field file: ", trim(cfg%field_file)
    write(*,*) "Rows read: ", n
  end subroutine read_fields_txt

end module mod_reader_txt
