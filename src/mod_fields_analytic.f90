!=====================================================
! The module contains fields analytic
! Update  : 03/06/2026
! Authors: R. Sandez and M. Cécere
!=====================================================

module mod_fields_analytic
  use mod_precision
  use mod_config
  use mod_grid
  implicit none

contains

  subroutine build_analytic_fields(cfg, grid)

    type(config_t), intent(in) :: cfg
    type(grid_t), intent(out) :: grid
    integer :: i, j, k

    call allocate_base_grid(grid, cfg%nx, cfg%ny, cfg%nz)
    call set_uniform_coordinates(grid, cfg%xmin, cfg%xmax, cfg%ymin, cfg%ymax, cfg%zmin, cfg%zmax)

    do k=1,grid%nz
      do j=1,grid%ny
        do i=1,grid%nx

          grid%bx(i,j,k)=cfg%bx0; grid%by(i,j,k)=cfg%by0; grid%bz(i,j,k)=cfg%bz0
          grid%ex(i,j,k)=cfg%ex0; grid%ey(i,j,k)=cfg%ey0; grid%ez(i,j,k)=cfg%ez0

        end do
      end do
    end do

  end subroutine build_analytic_fields

  subroutine build_dipole_fields (cfg, grid)
    type(config_t), intent(in) :: cfg
    type(grid_t), intent(out) :: grid
    integer   :: i, j, k
    real(dp)  :: xx, yy, zz, rr, factor
    real(dp)  :: xc, yc, zc
    real (dp) :: B0 ! Intensidad
    real(dp)  :: r_T ! Radio característico del dipolo

    ! Inicializar parámetros del dipolo
    B0 = cfg%dipole_B0
    r_T = cfg%dipole_rT

    ! Memoria y definición coordenadas uniformes de la grilla
    call allocate_base_grid(grid, cfg%nx, cfg%ny, cfg%nz)
    call set_uniform_coordinates(grid, cfg%xmin, cfg%xmax, cfg%ymin, cfg%ymax, cfg%zmin, cfg%zmax)

    ! Calcular el centro del dipolo
    xc = 0.5_dp * (cfg%xmin + cfg%xmax)
    yc = 0.5_dp * (cfg%ymin + cfg%ymax)
    zc = 0.5_dp * (cfg%zmin + cfg%zmax)

    ! Calcular el campo punto a punto

    do k=1, grid%nz
        do j=1, grid%ny
            do i=1, grid%nx
                ! Coordenadas relativas al centro del dominio
                xx = grid%x(i) - xc
                yy = grid%y(j) - yc
                zz = grid%z(k) - zc
                rr = sqrt(xx**2 + yy**2 + zz**2)
                !print*, xx, yy, zz, rr

              if (rr > 1.0d0-10) then ! Evito dividir por cero

                ! Factor com[un de escala del dipolo> -B0*r_T**3/rr**5
                factor = -B0 * r_T**3 / rr**5
                !Print*,B0, r_T, rr

                ! Componentes del campo dipolar

                grid%bx(i,j,k) = factor * 3.0_dp * xx * zz
                grid%by(i,j,k) = factor * 3.0_dp * yy * zz
                grid%bz(i,j,k) = factor * (2.0_dp * zz**2 - xx**2 - yy**2)
                ! print*, xx, yy, zz, 2*zz*zz - xx*xx - yy*yy
              else
                grid%bx(i,j,k) = 0.0_dp
                grid%by(i,j,k) = 0.0_dp
                grid%bz(i,j,k) = 0.0_dp
              end if

              ! Campo Eléctrico nulo
              grid%ex(i,j,k) = cfg%ex0
              grid%ey(i,j,k) = cfg%ey0
              grid%ez(i,j,k) = cfg%ez0
            end do
        end do
    end do
  end subroutine build_dipole_fields

 subroutine build_loop(cfg, grid)

  use mod_derived_fields
  
  type(config_t), intent(in)  :: cfg
  type(grid_t),   intent(out) :: grid

  integer :: i, j, k
  real(dp) :: xx, yy, zz, rho
  real(dp) :: B0_loop, L0
  real(dp) :: zmin_1, zmax_1, zmin_2, zmax_2
  real(dp) :: azimuthal_factor
  logical  :: electric_loop, in_azimuthal_region

  ! Nuevas variables para almacenar las derivadas espaciales
  real(dp) :: dbzdy, dbydz, dbxdz, dbzdx, dbydx, dbxdy
  real(dp) :: curl_bx, curl_by, curl_bz
  real(dp) :: eta_mag

  call allocate_base_grid(grid, cfg%nx, cfg%ny, cfg%nz)
  call set_uniform_coordinates(grid, cfg%xmin, cfg%xmax, cfg%ymin, cfg%ymax, cfg%zmin, cfg%zmax)

  B0_loop = cfg%B0_loop
  L0      = cfg%L0
  electric_loop = cfg%electric_loop

  ! Valor de la difusividad magnética (eta) en m^2/s.
  ! Puedes ajustar este valor o vincularlo a una variable en tu input.nml.
  eta_mag = cfg%eta_magnetic

  zmin_1 = cfg%loop_azimuthal_zmin_1 * L0
  zmax_1 = cfg%loop_azimuthal_zmax_1 * L0
  zmin_2 = cfg%loop_azimuthal_zmin_2 * L0
  zmax_2 = cfg%loop_azimuthal_zmax_2 * L0

  ! =========================================================================
  ! BUCLE 1: POBLAR TODA LA GRILLA CON EL CAMPO MAGNÉTICO
  ! =========================================================================
  do k = 1, grid%nz
    do j = 1, grid%ny
      do i = 1, grid%nx
        xx = grid%x(i)
        yy = grid%y(j)
        zz = grid%z(k)
        rho = sqrt(xx**2 + yy**2)

        ! 1. Campo magnético axial Bz
        if (rho <= L0) then
          grid%bz(i,j,k) = B0_loop
        else
          grid%bz(i,j,k) = 0.75_dp * B0_loop
        end if

        ! 2. Factor azimutal según la posición z
        if (zz >= zmin_1 .and. zz <= zmax_1) then
          azimuthal_factor = cfg%loop_azimuthal_factor_1
        else if (zz >= zmin_2 .and. zz <= zmax_2) then
          azimuthal_factor = cfg%loop_azimuthal_factor_2
        else
          azimuthal_factor = 0.0_dp
        end if
        
        in_azimuthal_region = abs(azimuthal_factor) > 1.0e-10_dp .and. rho < 0.75_dp * L0
        
        ! 3. Campo magnético azimutal Bx, By
        if (in_azimuthal_region) then
          grid%bx(i,j,k) = -azimuthal_factor * B0_loop * (yy / L0)
          grid%by(i,j,k) =  azimuthal_factor * B0_loop * (xx / L0)
        else
          grid%bx(i,j,k) = 0.0_dp
          grid%by(i,j,k) = 0.0_dp
        end if
      end do
    end do
  end do

  ! =========================================================================
  ! BUCLE 2: CALCULAR EL ROTOR DE B Y ASIGNAR EL CAMPO ELÉCTRICO
  ! =========================================================================
  do k = 1, grid%nz
    do j = 1, grid%ny
      do i = 1, grid%nx
        
        if (electric_loop) then
          ! Calculamos las derivadas usando las funciones intrínsecas de GURIS
          dbzdy = derivative_y(grid%bz, grid, i, j, k)
          dbydz = derivative_z(grid%by, grid, i, j, k)
          
          dbxdz = derivative_z(grid%bx, grid, i, j, k)
          dbzdx = derivative_x(grid%bz, grid, i, j, k)
          
          dbydx = derivative_x(grid%by, grid, i, j, k)
          dbxdy = derivative_y(grid%bx, grid, i, j, k)

          ! Construimos las componentes del rotor
          curl_bx = dbzdy - dbydz
          curl_by = dbxdz - dbzdx
          curl_bz = dbydx - dbxdy

          ! Aplicamos la Ley de Ohm resistiva: E = eta * rot(B)
          grid%ex(i,j,k) = eta_mag * curl_bx
          grid%ey(i,j,k) = eta_mag * curl_by
          grid%ez(i,j,k) = eta_mag * curl_bz
        else
          grid%ex(i,j,k) = cfg%ex0
          grid%ey(i,j,k) = cfg%ey0
          grid%ez(i,j,k) = cfg%ez0
        end if
        
      end do
    end do
  end do

end subroutine build_loop

end module mod_fields_analytic
