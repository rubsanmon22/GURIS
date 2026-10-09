!=====================================================
! The module contains the configuration values obtained
! from ../input.nml
! Update  : 03/06/2026
! Authors: R. Sandez and M. Cécere
!=====================================================

module mod_config
  use mod_precision
  implicit none

  type :: config_t
     character(len=256) :: field_source = "file"
     character(len=256) :: file_type    = "txt"
     character(len=256) :: field_file   = "fields_uniform.txt"

     integer :: nx = 32, ny = 32, nz = 32
     real(dp) :: xmin = 0.0_dp, xmax = 1.0e1_dp ! 1km
     real(dp) :: ymin = 0.0_dp, ymax = 1.0e1_dp ! 1km
     real(dp) :: zmin = 0.0_dp, zmax = 1.0e0_dp ! 1km

     real(dp) :: bx0 = 0.0_dp, by0 = 0.0_dp, bz0 = 1.0_dp ! campo magnético uniforme [tesla]
     real(dp) :: ex0 = 0.1_dp, ey0 = 0.0_dp, ez0 = 0.0_dp ! campo eléctrico uniforme [volt/m]

     real(dp) :: dipole_B0 = 1.0_dp
     real(dp) :: dipole_rT = 0.2_dp
     real(dp) :: B0_loop = 4.0d-3 ! Campo Magnético característico del loop [T]
     real(dp) :: rho = 0.5_dp ! Radio del loop [m]
     real(dp) :: phi = 0.0_dp ! Ángulo del loop [rad]
     real(dp) :: L0 = 1.0_dp ! Longitud característica [m]
     real(dp) :: E0_loop = 7.8d3 ! Campo Eléctrico característico del loop [V/m]
     real(dp) :: loop_azimuthal_zmin_1 = -9.5_dp ! limites en unidades de L0
     real(dp) :: loop_azimuthal_zmax_1 = -8.5_dp
     real(dp) :: loop_azimuthal_zmin_2 = 8.5_dp
     real(dp) :: loop_azimuthal_zmax_2 = 9.5_dp
     real(dp) :: loop_azimuthal_factor_1 = 1.0_dp
     real(dp) :: loop_azimuthal_factor_2 = -1.0_dp
     real(dp) :: eta_magnetic = 5.0e11_dp ! Difusividad magnética [m^2/s]

     integer :: npart = 10000, nsteps = 200
     real(dp) :: dt = 1.0e-3_dp ! paso de tiempo en segundos
     real(dp) :: temperature = 1.0_dp
     integer  :: particle_position_mode = 2
     real(dp) :: particle_cylinder_radius = 0.5_dp
     real(dp) :: particle_cylinder_zmin = 0.0_dp
     real(dp) :: particle_cylinder_zmax = -1.0_dp
     real(dp) :: q_particle = -1.602e-19_dp ! carga de e en SI
     real(dp) :: m_particle = 9.109e-31_dp ! masa de e en SI
     real(dp) :: kb = 1.381e-23_dp ! constante de Boltzmann en SI

     logical :: use_parallel_motion = .true. ! Flag to enable/disable parallel motion
     logical :: use_exb_drift = .true.
     logical :: use_gradb_drift = .true.
     logical :: use_curvature_drift = .true.
     logical :: use_mirror_force = .true.
     logical :: electric_loop = .false. ! Flag to enable/disable the electric field in the loop configuration
     real(dp) :: exb_factor = 1.0_dp ! factor de escala para el drift ExB 

     character(len=256) :: boundary_condition = "periodic"
     character(len=256) :: output_dir = "output"
     character(len=256) :: output_prefix = "gc_txt"
     integer :: nbins_energy = 80
     integer :: random_seed = 12345

     logical :: write_trajectories = .false.
     integer :: trajectory_stride = 1
     integer :: trajectory_npart = 0
     integer:: trajectory_nids = 0
     integer, dimension(100) :: trajectory_ids = 0

     
  end type config_t

contains

  subroutine read_config(filename, cfg)
    character(len=*), intent(in) :: filename
    type(config_t), intent(inout) :: cfg

    character(len=256)      :: field_source, file_type, field_file
    integer   :: nx, ny, nz
    real(dp)  :: xmin, xmax, ymin, ymax, zmin, zmax
    real(dp)  :: bx0, by0, bz0, ex0, ey0, ez0
    integer   :: npart, nsteps
    real(dp)  :: dt, temperature, q_particle, m_particle, kb
    integer   :: particle_position_mode
    real(dp)  :: particle_cylinder_radius, particle_cylinder_zmin
    real(dp)  :: particle_cylinder_zmax
    real (dp) :: dipole_B0, dipole_rT
    real(dp)  :: B0_loop, rho, phi, L0, E0_loop
    real(dp)  :: loop_azimuthal_zmin_1, loop_azimuthal_zmax_1
    real(dp)  :: loop_azimuthal_zmin_2, loop_azimuthal_zmax_2
    real(dp)  :: loop_azimuthal_factor_1, loop_azimuthal_factor_2
    real(dp)  :: eta_magnetic
    logical   :: use_parallel_motion, use_exb_drift, use_gradb_drift, use_curvature_drift, use_mirror_force
    real(dp)  :: exb_factor
    character(len=256)      :: boundary_condition, output_dir, output_prefix
    integer   :: nbins_energy, random_seed
    integer   :: unit, ios
    logical   :: exists
    logical   :: write_trajectories
    logical   :: electric_loop 
    integer   :: trajectory_npart, trajectory_stride, trajectory_nids
    integer, dimension(100) :: trajectory_ids

    namelist /run_config/ field_source, file_type, field_file, &
         nx, ny, nz, xmin, xmax, ymin, ymax, zmin, zmax, &
         bx0, by0, bz0, ex0, ey0, ez0, &
         npart, nsteps, dt, temperature, particle_position_mode, &
         particle_cylinder_radius, &
         particle_cylinder_zmin, particle_cylinder_zmax, &
         q_particle, m_particle, kb, &
         use_parallel_motion, use_exb_drift, use_gradb_drift, use_curvature_drift, use_mirror_force, &
         exb_factor, boundary_condition, output_dir, output_prefix, &
         nbins_energy, random_seed, &
         dipole_B0, dipole_rT, B0_loop, rho, phi, L0, &
         E0_loop, electric_loop, &
         loop_azimuthal_zmin_1, loop_azimuthal_zmax_1, &
         loop_azimuthal_zmin_2, loop_azimuthal_zmax_2, &
         loop_azimuthal_factor_1, loop_azimuthal_factor_2, &
         eta_magnetic, &
         write_trajectories, trajectory_npart, trajectory_stride, &
         trajectory_nids, trajectory_ids

    field_source = cfg%field_source
    file_type = cfg%file_type
    field_file = cfg%field_file
    nx = cfg%nx; ny = cfg%ny; nz = cfg%nz
    xmin = cfg%xmin; xmax = cfg%xmax
    ymin = cfg%ymin; ymax = cfg%ymax
    zmin = cfg%zmin; zmax = cfg%zmax
    bx0 = cfg%bx0; by0 = cfg%by0; bz0 = cfg%bz0
    ex0 = cfg%ex0; ey0 = cfg%ey0; ez0 = cfg%ez0
    npart = cfg%npart; nsteps = cfg%nsteps; dt = cfg%dt
    temperature = cfg%temperature
    particle_position_mode = cfg%particle_position_mode
    particle_cylinder_radius = cfg%particle_cylinder_radius
    particle_cylinder_zmin = cfg%particle_cylinder_zmin
    particle_cylinder_zmax = cfg%particle_cylinder_zmax
    q_particle = cfg%q_particle
    m_particle = cfg%m_particle
    kb = cfg%kb
    use_parallel_motion = cfg%use_parallel_motion
    use_exb_drift = cfg%use_exb_drift
    use_gradb_drift = cfg%use_gradb_drift
    use_curvature_drift = cfg%use_curvature_drift
    use_mirror_force = cfg%use_mirror_force
    exb_factor = cfg%exb_factor
    boundary_condition = cfg%boundary_condition
    output_dir = cfg%output_dir
    output_prefix = cfg%output_prefix
    nbins_energy = cfg%nbins_energy
    random_seed = cfg%random_seed
    write_trajectories = cfg%write_trajectories
    trajectory_stride = cfg%trajectory_stride
    trajectory_npart = cfg%trajectory_npart
    trajectory_nids = cfg%trajectory_nids
    trajectory_ids = cfg%trajectory_ids
    dipole_B0 = cfg%dipole_B0
    dipole_rT = cfg%dipole_rT
    B0_loop = cfg%B0_loop
    eta_magnetic = cfg%eta_magnetic
    rho = cfg%rho
    phi = cfg%phi
    L0 = cfg%L0
    E0_loop = cfg%E0_loop
    electric_loop = cfg%electric_loop
    loop_azimuthal_zmin_1 = cfg%loop_azimuthal_zmin_1
    loop_azimuthal_zmax_1 = cfg%loop_azimuthal_zmax_1
    loop_azimuthal_zmin_2 = cfg%loop_azimuthal_zmin_2
    loop_azimuthal_zmax_2 = cfg%loop_azimuthal_zmax_2
    loop_azimuthal_factor_1 = cfg%loop_azimuthal_factor_1
    loop_azimuthal_factor_2 = cfg%loop_azimuthal_factor_2

    inquire(file=trim(filename), exist=exists)
    if (.not. exists) then
       write(*,*) "WARNING: input file not found, using defaults: ", trim(filename)
       return
    end if

    open(newunit=unit, file=trim(filename), status="old", action="read", iostat=ios)
    if (ios /= 0) stop "ERROR: could not open input.nml"
    read(unit, nml=run_config, iostat=ios)
    if (ios /= 0) then
       write(*,*) "ERROR while reading namelist. iostat=", ios
       stop
    end if
    close(unit)

    cfg%field_source = adjustl(field_source)
    cfg%file_type = adjustl(file_type)
    cfg%field_file = adjustl(field_file)
    cfg%nx = nx; cfg%ny = ny; cfg%nz = nz
    cfg%xmin = xmin; cfg%xmax = xmax
    cfg%ymin = ymin; cfg%ymax = ymax
    cfg%zmin = zmin; cfg%zmax = zmax
    cfg%bx0 = bx0; cfg%by0 = by0; cfg%bz0 = bz0
    cfg%ex0 = ex0; cfg%ey0 = ey0; cfg%ez0 = ez0
    cfg%npart = npart; cfg%nsteps = nsteps; cfg%dt = dt
    cfg%temperature = temperature
    cfg%particle_position_mode = particle_position_mode
    cfg%particle_cylinder_radius = particle_cylinder_radius
    cfg%particle_cylinder_zmin = particle_cylinder_zmin
    cfg%particle_cylinder_zmax = particle_cylinder_zmax
    cfg%q_particle = q_particle
    cfg%m_particle = m_particle
    cfg%kb = kb
    cfg%use_parallel_motion = use_parallel_motion
    cfg%use_exb_drift = use_exb_drift
    cfg%use_gradb_drift = use_gradb_drift
    cfg%use_curvature_drift = use_curvature_drift
    cfg%use_mirror_force = use_mirror_force
    cfg%exb_factor = exb_factor
    cfg%boundary_condition = adjustl(boundary_condition)
    cfg%output_dir = adjustl(output_dir)
    cfg%output_prefix = adjustl(output_prefix)
    cfg%nbins_energy = nbins_energy
    cfg%random_seed = random_seed
    cfg%write_trajectories = write_trajectories
    cfg%trajectory_stride = trajectory_stride
    cfg%trajectory_npart = trajectory_npart
    cfg%trajectory_nids = trajectory_nids
    cfg%trajectory_ids = trajectory_ids
    cfg%dipole_B0 = dipole_B0
    cfg%dipole_rT = dipole_rT
    cfg%B0_loop = B0_loop
    cfg%rho = rho
    cfg%phi = phi
    cfg%L0 = L0
    cfg%E0_loop = E0_loop
    cfg%loop_azimuthal_zmin_1 = loop_azimuthal_zmin_1
    cfg%loop_azimuthal_zmax_1 = loop_azimuthal_zmax_1
    cfg%loop_azimuthal_zmin_2 = loop_azimuthal_zmin_2
    cfg%loop_azimuthal_zmax_2 = loop_azimuthal_zmax_2
    cfg%loop_azimuthal_factor_1 = loop_azimuthal_factor_1
    cfg%loop_azimuthal_factor_2 = loop_azimuthal_factor_2
    cfg%electric_loop = electric_loop
    cfg%eta_magnetic = eta_magnetic

  end subroutine read_config

  subroutine print_config(cfg)
    type(config_t), intent(in) :: cfg
    write(*,*) "Configuration"
    write(*,*) " field_source = ", trim(cfg%field_source)
    write(*,*) " file_type    = ", trim(cfg%file_type)
    write(*,*) " field_file   = ", trim(cfg%field_file)
    write(*,*) " grid         = ", cfg%nx, cfg%ny, cfg%nz
    write(*,*) " npart        = ", cfg%npart
    write(*,*) " nsteps, dt   = ", cfg%nsteps, cfg%dt
    write(*,*) " cylinder R,z = ", cfg%particle_cylinder_radius, &
           cfg%particle_cylinder_zmin, cfg%particle_cylinder_zmax
    write(*,*) " position mode = ", cfg%particle_position_mode
    write(*,*) " boundary     = ", trim(cfg%boundary_condition)
    write(*,*) " write_trajectories = ", cfg%write_trajectories
    write(*,*) " trajectory_npart = ", cfg%trajectory_npart
    write(*,*) " trajectory_stride = ", cfg%trajectory_stride
    write(*,*) " trajectory_nids = ", cfg%trajectory_nids
    write(*,*) " dipole_B0 = ", cfg%dipole_B0
    write(*,*) " dipole_rT = ", cfg%dipole_rT
    write(*,*) " B0_loop = ", cfg%B0_loop
    write(*,*) " E0_loop = ", cfg%E0_loop
    write(*,*) " eta_magnetic = ", cfg%eta_magnetic
  end subroutine print_config
end module mod_config
