!=====================================================
! The subroutine initialize_particles calculates particles position xp, vpar and mu
! Update  : 03/06/2026
! Authors: R. Sandez and M. Cécere
!=====================================================

module mod_particles
  use mod_precision
  use mod_config
  use mod_grid
  use mod_cic
  use mod_random

  implicit none

  type :: particles_t
     integer                :: np=0
     real(dp), allocatable  :: x(:), y(:), z(:)
     real(dp), allocatable  :: vpar(:), mu(:)
     real(dp), allocatable  :: ekin_initial(:), ekin_final(:)
    real(dp), allocatable  :: speed_final(:)
     logical, allocatable   :: active(:)
  end type particles_t

contains

  subroutine allocate_particles(part,np)
    type(particles_t), intent(inout)  :: part
    integer, intent(in)               :: np
    part%np=np
    allocate(part%x(np), part%y(np), part%z(np), part%vpar(np), part%mu(np))
    allocate(part%ekin_initial(np), part%ekin_final(np), part%speed_final(np), part%active(np))
    part%ekin_initial=0.0_dp; part%ekin_final=0.0_dp; part%speed_final=0.0_dp; part%active=.true.
  end subroutine allocate_particles

  subroutine initialize_particles(cfg,grid,part)
    type(config_t), intent(in)        :: cfg
    type(grid_t), intent(in)          :: grid
    type(particles_t), intent(inout)  :: part
    integer                           :: ip
    real(dp)                          :: sigma_v, rx, ry, rz, vperp1, vperp2, vperp2_tot, eps
    real(dp)                          :: cylinder_radius = 0.0_dp
    real(dp)                          :: cylinder_zmin = 0.0_dp, cylinder_zmax = 0.0_dp
    real(dp)                          :: cylinder_cx = 0.0_dp, cylinder_cy = 0.0_dp
    real(dp)                          :: theta = 0.0_dp, radial_distance = 0.0_dp
    type(field_sample_t)              :: fs
    logical                           :: inside

    ! Conversión angular
    real (dp) :: pi = 4.0_dp*atan(1.0_dp)
    real (dp) :: v0, pitch_rad, v_perp

    call allocate_particles(part,cfg%npart)

    ! sigma_v = sqrt(2*kb * T / m)
    sigma_v = sqrt(2.0_dp*cfg%kb*cfg%temperature/cfg%m_particle)
    eps = 1.0e-12_dp

     ! Los parámetros del cilindro sólo se necesitan para una distribución
     ! cilíndrica. Los modos determinista y cartesiano no deben validarlos.
     if (cfg%npart > 1 .and. cfg%particle_position_mode == 2) then
       cylinder_cx = 0.5_dp*(cfg%xmin + cfg%xmax)
       cylinder_cy = 0.5_dp*(cfg%ymin + cfg%ymax)
       cylinder_radius = cfg%particle_cylinder_radius
       cylinder_zmin = cfg%particle_cylinder_zmin
       cylinder_zmax = cfg%particle_cylinder_zmax

       if (cylinder_zmax <= cylinder_zmin) then
         cylinder_zmin = cfg%zmin
         cylinder_zmax = cfg%zmax
       end if
       if (cylinder_radius <= 0.0_dp .or. cylinder_radius > &
          0.5_dp*min(cfg%xmax-cfg%xmin, cfg%ymax-cfg%ymin)) then
         stop "ERROR: invalid particle cylinder radius"
       end if
       if (cylinder_zmin < cfg%zmin .or. cylinder_zmax > cfg%zmax .or. &
          cylinder_zmax <= cylinder_zmin) then
         stop "ERROR: invalid particle cylinder z limits"
       end if
     end if
    
    ! MAIN LOOP DE PARTÍCULAS
    
    do ip=1, part%np
    !print*, "Entramos al loop"
      if (cfg%npart == 1) then
        ! ====================================================================
        ! CASO A: INYECCIÓN DETERMINISTA (TESIS VALE SIEYRA)
        ! ====================================================================
        ! 1. Posición inicial: x = 4 radios terrestres, y y z en el plano ecuatorial

        if (trim(cfg%field_source) == "dipole") then
        ! Inyectamos el protón en el plano ecuatorial a 4 Radios Terrestres (en metros)
        part%x(ip) = 4.0_dp*cfg%dipole_rT
        part%y(ip) = 0.0_dp
        part%z(ip) = 0.0_dp
        else
        ! Caso uniforme clásico de prueba (caja pequeña)
        part%x(ip) = 0.5_dp
        part%y(ip) = 0.0_dp
        part%z(ip) = 0.0_dp
        end if

        ! 2. Interpolar el campo B en la posición exacta de inyección usando CIC
        call cic_sample_fields(grid, cfg, part%x(ip), part%y(ip), part%z(ip), fs, inside)

        if (inside) then
           ! 3. Velocidad inicial de la tesis: v0 = 30780 km/s (3.078d7 m/s)
           v0        = 3.078e7_dp
           pitch_rad = 30.0_dp * pi / 180.0_dp

           ! Velocidad paralela: v_par = v0 * cos(pitch)
           part%vpar(ip) = v0 * cos(pitch_rad)

           ! Velocidad perpendicular: v_perp = v0 * sin(pitch)
           v_perp        = v0 * sin(pitch_rad)

           ! Momento magnético adiabático exacto: mu = m * v_perp^2 / (2 * B)
           part%mu(ip)   = 0.5_dp * cfg%m_particle * (v_perp**2) / fs%bmag
        else
           write(*,*) "ERROR: ¡La partícula de calibración se inicializó fuera de la grilla!"
           stop
        end if

      else
        ! ====================================================================
        ! CASO B: DISTRIBUCIÓN ESTÁNDAR (ENSAMBLE TÉRMICO ORIGINAL)
        ! ====================================================================
        
        ! --- Bloque 1: POSICIONES ---

          select case (cfg%particle_position_mode)
          case (1)
            ! Posicion original: uniforme en todo el dominio cartesiano.
            rx = uniform_random(); ry = uniform_random(); rz = uniform_random()
            part%x(ip) = cfg%xmin + rx * (cfg%xmax - cfg%xmin)
            part%y(ip) = cfg%ymin + ry * (cfg%ymax - cfg%ymin)
            part%z(ip) = cfg%zmin + rz * (cfg%zmax - cfg%zmin)
          case (2)
            ! Cilindro uniforme en volumen: r=sqrt(U) evita concentrar puntos en el eje.
            rx = uniform_random()
            ry = uniform_random()
            radial_distance = cylinder_radius * sqrt(rx)
            theta = 2.0_dp * 4.0_dp * atan(1.0_dp) * ry
            part%x(ip) = cylinder_cx + radial_distance * cos(theta)
            part%y(ip) = cylinder_cy + radial_distance * sin(theta)
            part%z(ip) = cylinder_zmin + uniform_random() * &
                    (cylinder_zmax - cylinder_zmin)
          case default
            stop "ERROR: particle_position_mode must be 1 or 2"
          end select

        ! Control de bordes para evitar fugas en el paso cero
        if (part%x(ip) >= grid%xmax) part%x(ip) = grid%xmax - eps * (grid%xmax - grid%xmin)
        if (part%y(ip) >= grid%ymax) part%y(ip) = grid%ymax - eps * (grid%ymax - grid%ymin)
        if (part%z(ip) >= grid%zmax) part%z(ip) = grid%zmax - eps * (grid%zmax - grid%zmin)

        ! --- Bloque 2: Velocidades Térmicas ---
        
        ! Velocidad paralela (distribución normal)
        part%vpar(ip) = sigma_v * gaussian_random()

        ! Velocidades perpendiculares para el cálculo aleatorio de mu
        vperp1 = gaussian_random() * sigma_v
        vperp2 = gaussian_random() * sigma_v
        vperp2_tot = vperp1**2 + vperp2**2

        ! Obtener el campo magnético local para definir mu
        call cic_sample_fields(grid, cfg, part%x(ip), part%y(ip), part%z(ip), fs, inside)
        if (inside) then
           part%mu(ip) = 0.5_dp * cfg%m_particle * vperp2_tot / fs%bmag
        else
           part%mu(ip) = 0.0_dp
           part%active(ip) = .false.
        end if

      end if

    part%active(ip) = .true. ! Inicialmente todas las partículas están activas 

    end do
  end subroutine initialize_particles
end module mod_particles
