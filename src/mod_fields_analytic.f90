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
    type(config_t), intent(in) :: cfg
    type(grid_t), intent(out) :: grid
    integer   :: i, j, k
    real(dp)  :: xx, yy, zz, rho
    real(dp)  :: B0_loop, L0
    
    ! Memoria y definición coordenadas uniformes de la grilla
    call allocate_base_grid(grid, cfg%nx, cfg%ny, cfg%nz)
    call set_uniform_coordinates(grid, cfg%xmin, cfg%xmax, cfg%ymin, cfg%ymax, cfg%zmin, cfg%zmax)

    B0_loop = cfg%B0_loop
    ! Define la escala espacial L0. Si trabajas adimensionalizado, asume 1.0_dp.
    ! De lo contrario, asegúrate de leerlo de la configuración (ej. cfg%L0)
    L0 = cfg%L0

    ! Loop
    do k=1, grid%nz
        do j=1, grid%ny
            do i=1, grid%nx
            xx = grid%x(i)
            yy = grid%y(j)
            zz = grid%z(k)

            ! Coordenada radial
            rho = sqrt(xx**2 + yy**2)

            ! Asignación de campos proyectada desde el gráfico r/L0
            if (rho < 0.75_dp * L0) then
              grid%bx(i,j,k) = -B0_loop * (yy / L0)
              grid%by(i,j,k) =  B0_loop * (xx / L0)
              grid%bz(i,j,k) =  B0_loop
            else if (rho <= 1.0_dp * L0) then
              grid%bx(i,j,k) = 0.0_dp
              grid%by(i,j,k) = 0.0_dp
              grid%bz(i,j,k) = B0_loop
            else 
              grid%bx(i,j,k) = 0.0_dp
              grid%by(i,j,k) = 0.0_dp
              grid%bz(i,j,k) = 0.75_dp * B0_loop
            end if

            ! Campo Eléctrico nulo
            grid%ex(i,j,k) = cfg%ex0
            grid%ey(i,j,k) = cfg%ey0
            grid%ez(i,j,k) = cfg%ez0

            end do
        end do
    end do
  end subroutine build_loop

end module mod_fields_analytic
