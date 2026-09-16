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

  type(config_t), intent(in)  :: cfg
  type(grid_t),   intent(out) :: grid

  integer :: i, j, k

  real(dp) :: xx, yy, zz
  real(dp) :: rho, bmag_local
  real(dp) :: B0_loop, L0, E0_loop
  real(dp) :: zmin_1, zmax_1
  real(dp) :: zmin_2, zmax_2
  real(dp) :: azimuthal_factor
  real(dp) :: radial_profile, r_c

  logical :: electric_loop
  logical :: in_azimuthal_region


  call allocate_base_grid(grid, cfg%nx, cfg%ny, cfg%nz)

  call set_uniform_coordinates( &
       grid, cfg%xmin, cfg%xmax, &
       cfg%ymin, cfg%ymax, &
       cfg%zmin, cfg%zmax)


  B0_loop = cfg%B0_loop
  L0      = cfg%L0
  E0_loop = cfg%E0_loop
  r_c     = 0.05_dp*L0  ! Radio característico para el perfil radial del campo azimutal

  zmin_1 = cfg%loop_azimuthal_zmin_1 * L0
  zmax_1 = cfg%loop_azimuthal_zmax_1 * L0
  zmin_2 = cfg%loop_azimuthal_zmin_2 * L0
  zmax_2 = cfg%loop_azimuthal_zmax_2 * L0

  electric_loop = cfg%electric_loop


  do k = 1, grid%nz
    do j = 1, grid%ny
      do i = 1, grid%nx

        xx = grid%x(i)
        yy = grid%y(j)
        zz = grid%z(k)

        rho = sqrt(xx**2 + yy**2)

        ! Campo magnetico axial Bz.
        if (rho <= L0) then
          grid%bz(i,j,k) = B0_loop
        else
          grid%bz(i,j,k) = 0.75_dp * B0_loop
        end if

        ! Determinar el factor azimutal segun z/L0.
        if (zz >= zmin_1 .and. zz <= zmax_1) then
          azimuthal_factor = cfg%loop_azimuthal_factor_1
        else if (zz >= zmin_2 .and. zz <= zmax_2) then
          azimuthal_factor = cfg%loop_azimuthal_factor_2
        else
          azimuthal_factor = 0.0_dp
        end if
        ! Region donde existe el campo magnetico azimutal.
        in_azimuthal_region = abs(azimuthal_factor) > 1.0e-10_dp .and. rho < 0.75_dp * L0
      
        ! Campo magnetico azimutal Bx, By.
        if (in_azimuthal_region) then
          grid%bx(i,j,k) = -azimuthal_factor * B0_loop * (yy / L0)
          grid%by(i,j,k) =  azimuthal_factor * B0_loop * (xx / L0)
        else
          grid%bx(i,j,k) = 0.0_dp
          grid%by(i,j,k) = 0.0_dp
        end if
        ! Campo electrico paralelo a B.
        if (electric_loop .eqv. .true.) then
          ! 1. Calculamos la magnitud de B local para proyectar paralelamente
          bmag_local = sqrt(grid%bx(i,j,k)**2 + grid%by(i,j,k)**2 + grid%bz(i,j,k)**2)
          
          ! 2. Calculamos el perfil gaussiano en función de rho
          !Sin perfil radial
          radial_profile = 1.0_dp
          !Perfil Gaussiano
          !radial_profile = exp( -(rho / r_c)**2 )
          !Nuevo perfil para forzar una ley de potencias con índice delta = 4
          !radial_profile = (1.0_dp + (rho / r_c)**2)**(-1.0_dp / 3.0_dp) 

          if (bmag_local > 0.0_dp .and. rho < 0.75_dp * L0) then
            ! 3. Modulamos la amplitud con el perfil radial Y el factor azimutal (signo de la corriente)
            grid%ex(i,j,k) = azimuthal_factor * (E0_loop * radial_profile) * (grid%bx(i,j,k) / bmag_local)
            grid%ey(i,j,k) = azimuthal_factor * (E0_loop * radial_profile) * (grid%by(i,j,k) / bmag_local)
            grid%ez(i,j,k) = azimuthal_factor * (E0_loop * radial_profile) * (grid%bz(i,j,k) / bmag_local)
          else
            grid%ex(i,j,k) = cfg%ex0
            grid%ey(i,j,k) = cfg%ey0
            grid%ez(i,j,k) = cfg%ez0
          end if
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
