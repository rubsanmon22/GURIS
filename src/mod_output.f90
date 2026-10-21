!=====================================================
! The module contains different outputs
! Update  : 03/06/2026
! Authors: R. Sandez and M. Cécere
!=====================================================

module mod_output
  use mod_precision
  use mod_config
  use mod_grid
  use mod_particles
  use mod_cic
  use mod_evolution_guiding_center
  implicit none

contains

  subroutine ensure_output_dir(cfg)
    type(config_t), intent(in) :: cfg
    call execute_command_line('mkdir -p '//trim(cfg%output_dir))
  end subroutine ensure_output_dir

   logical function particle_is_in_domain(cfg, part, ip)
      type(config_t), intent(in) :: cfg
      type(particles_t), intent(in) :: part
      integer, intent(in) :: ip

      particle_is_in_domain = &
             part%x(ip) >= cfg%xmin .and. part%x(ip) < cfg%xmax .and. &
             part%y(ip) >= cfg%ymin .and. part%y(ip) < cfg%ymax .and. &
             part%z(ip) >= cfg%zmin .and. part%z(ip) < cfg%zmax
   end function particle_is_in_domain

  subroutine write_outputs(cfg,part)
    type(config_t), intent(in) :: cfg
    type(particles_t), intent(in) :: part
    call ensure_output_dir(cfg)
    call write_particle_table(cfg,part)
    call write_energy_table(cfg,part)
    call write_energy_histogram(cfg,part)
   call write_velocity_table(cfg,part)
  end subroutine write_outputs

  subroutine write_particle_table(cfg,part)
    type(config_t), intent(in) :: cfg
    type(particles_t), intent(in) :: part
    character(len=1024) :: filename
    integer :: unit, ip
    filename=trim(cfg%output_dir)//'/'//trim(cfg%output_prefix)//'_particles_final.dat'
    open(newunit=unit,file=trim(filename),status='replace',action='write')
    write(unit,'(A)') '# id x y z vpar mu active'
    do ip=1,part%np
      if (.not. part%active(ip) .or. &
          .not. particle_is_in_domain(cfg, part, ip)) cycle
       write(unit,'(I10,1X,5(ES24.15,1X),L1)') ip,part%x(ip),part%y(ip),part%z(ip),part%vpar(ip),part%mu(ip),part%active(ip)
    end do
    close(unit)
  end subroutine write_particle_table

  subroutine write_energy_table(cfg,part)
    type(config_t), intent(in) :: cfg
    type(particles_t), intent(in) :: part
    character(len=1024) :: filename
    integer :: unit, ip
    filename=trim(cfg%output_dir)//'/'//trim(cfg%output_prefix)//'_energy_table.dat'
    open(newunit=unit,file=trim(filename),status='replace',action='write')
    write(unit,'(A)') '# id E_initial E_final active'
    do ip=1,part%np
   !   if (.not. part%active(ip) .or. &
   !       .not. particle_is_in_domain(cfg, part, ip)) cycle
       write(unit,'(I10,1X,2(ES24.15,1X),L1)') ip,part%ekin_initial(ip),part%ekin_final(ip),part%active(ip)
    end do
    close(unit)
  end subroutine write_energy_table

   subroutine write_velocity_table(cfg,part)
      type(config_t), intent(in) :: cfg
      type(particles_t), intent(in) :: part
      character(len=1024) :: filename
      integer :: unit, ip
      real(dp), parameter :: c_light=2.99792458e8_dp

      filename=trim(cfg%output_dir)//'/'//trim(cfg%output_prefix)//'_velocity_final.dat'
      open(newunit=unit,file=trim(filename),status='replace',action='write')
      write(unit,'(A)') '# id speed_final speed_over_c superluminal active'
      do ip=1,part%np
          write(unit,'(I10,1X,2(ES24.15,1X),L1,1X,L1)') ip,part%speed_final(ip), &
                  part%speed_final(ip)/c_light,part%speed_final(ip)>c_light,part%active(ip)
      end do
      close(unit)
   end subroutine write_velocity_table

  subroutine write_energy_histogram(cfg,part)
    type(config_t), intent(in) :: cfg
    type(particles_t), intent(in) :: part
    character(len=1024) :: filename
    integer :: unit, ip, ibin, nbins
    integer, allocatable :: hi(:), hf(:)
   real(dp) :: emin, emax, log_emin, log_emax, dlog
   real(dp) :: ecenter, ei, ef
    logical :: first
    nbins=cfg%nbins_energy
    allocate(hi(nbins),hf(nbins)); hi=0; hf=0
   first=.true.; emin=0.0_dp; emax=0.0_dp
    do ip=1,part%np
      !   if(.not. part%active(ip) .or. &
      !       .not. particle_is_in_domain(cfg, part, ip)) cycle
       ei=part%ekin_initial(ip); ef=part%ekin_final(ip)
       if (ei > 0.0_dp) then
          if (first) then
             emin=ei; emax=ei; first=.false.
          else
             emin=min(emin,ei); emax=max(emax,ei)
          end if
       end if
       if (ef > 0.0_dp) then
          if (first) then
             emin=ef; emax=ef; first=.false.
          else
             emin=min(emin,ef); emax=max(emax,ef)
          end if
       end if
    end do
    if (first) then
       emin=1.0e-30_dp; emax=1.0_dp
    else if (emax <= emin) then
       emin=emin/2.0_dp; emax=emax*2.0_dp
    end if
    log_emin=log(emin)
    log_emax=log(emax)
    dlog=(log_emax-log_emin)/real(nbins,dp)
    do ip=1,part%np
   ! if(.not. part%active(ip) .or. &
   !    .not. particle_is_in_domain(cfg, part, ip)) cycle
       ei=part%ekin_initial(ip); ef=part%ekin_final(ip)
       if (ei > 0.0_dp) then
          ibin=int((log(ei)-log_emin)/dlog)+1
          ibin=min(max(ibin,1),nbins); hi(ibin)=hi(ibin)+1
       end if
       if (ef > 0.0_dp) then
          ibin=int((log(ef)-log_emin)/dlog)+1
          ibin=min(max(ibin,1),nbins); hf(ibin)=hf(ibin)+1
       end if
    end do
    filename=trim(cfg%output_dir)//'/'//trim(cfg%output_prefix)//'_energy_histogram.dat'
    open(newunit=unit,file=trim(filename),status='replace',action='write')
    write(unit,'(A)') '# E_center(log) N_initial N_final'
    do ibin=1,nbins
       ecenter=exp(log_emin+(real(ibin,dp)-0.5_dp)*dlog)
       write(unit,'(ES24.15,1X,I12,1X,I12)') ecenter,hi(ibin),hf(ibin)
    end do
    close(unit)
    deallocate(hi,hf)
  end subroutine write_energy_histogram

  subroutine open_trajectory_file(cfg,unit)

      type(config_t), intent(in) :: cfg
      integer, intent(out) :: unit
      character(1024) :: filename

      call ensure_output_dir(cfg)
      filename=trim(cfg%output_dir)//'/'//trim(cfg%output_prefix)//'_trajectories.dat'
      open(newunit=unit, file=trim(filename), status='replace', action='write')
      write(unit, '(A)') '# step time id x y z vpar mu active'
      
  end subroutine open_trajectory_file

  subroutine write_trajectory(cfg, unit, istep, time, part)
      type(config_t), intent(in) :: cfg
      type(particles_t), intent(in) :: part
      real(dp), intent(in) :: time
      integer, intent(in) :: istep, unit
      integer :: ip, idx

      if (cfg%trajectory_nids >0) then
         do ip=1, cfg%trajectory_nids
            idx = cfg%trajectory_ids(ip)
            if (idx >= 1 .and. idx <= part%np) then
               ! Cambiamos el formato a 5 reales (x, y, z, vpar, mu) antes del lógico L1
               write(unit, '(I8, 1X, ES24.15, 1X, I10, 1X, 5(ES24.15, 1X), L1)') &
                  istep, time, idx, part%x(idx), part%y(idx), part%z(idx), &
                  part%vpar(idx), part%mu(idx), part%active(idx)
            end if
         end do
      else
         do idx = 1, min(cfg%trajectory_npart, part%np)          
            write(unit, '(I8, 1X, ES24.15, 1X, I10, 1X, 5(ES24.15, 1X), L1)') &
               istep, time, idx, part%x(idx), part%y(idx), part%z(idx), &
               part%vpar(idx), part%mu(idx), part%active(idx)
         end do
      end if
   end subroutine write_trajectory

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!ENERGY EVOLUTION!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!KINETIC ENERGY!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   subroutine open_energy_evolution_file(cfg, unit)
      type(config_t), intent(in) :: cfg
      integer, intent(out)       :: unit
      character(1024)            :: filename

      call ensure_output_dir(cfg)
      filename = trim(cfg%output_dir)//'/'//trim(cfg%output_prefix)//'_energy_v_time.dat'
      open(newunit=unit, file=trim(filename), status='replace', action='write')

      ! Cabecera generalizada con desglose de componentes
      write(unit, '(A)') '# id step time E_kin E_par E_perp E_drift'
   end subroutine open_energy_evolution_file


  subroutine write_energy_evolution(cfg, grid, unit, istep, time, part)
      type(config_t), intent(in)     :: cfg
      type(grid_t), intent(in)       :: grid
      integer, intent(in)            :: unit, istep
      real(dp), intent(in)           :: time
      type(particles_t), intent(inout) :: part

      integer                        :: ip, idx
      real(dp)                       :: epar, eperp, ekin, edrift
      real(dp)                       :: dxdt, dydt, dzdt, dvpardt
      type(field_sample_t)           :: fs
      logical                        :: inside

      if (cfg%trajectory_nids > 0) then
         do ip = 1, cfg%trajectory_nids 
            idx = cfg%trajectory_ids(ip)
            if (idx >= 1 .and. idx <= part%np) then
               call cic_sample_fields(grid, cfg, part%x(idx), part%y(idx), part%z(idx), fs, inside)
               if (part%active(idx) .and. inside) then
                  epar  = 0.5_dp * cfg%m_particle * part%vpar(idx)**2
                  eperp = part%mu(idx) * fs%bmag
                  ekin  = epar + eperp
                  call guiding_center_rhs(cfg, part%x(idx), part%y(idx), part%z(idx), &
                                          part%vpar(idx), part%mu(idx), fs, &
                                          dxdt, dydt, dzdt, dvpardt)
                  edrift = 0.5_dp * cfg%m_particle * (dxdt**2 + dydt**2 + dzdt**2) - epar
                  part%ekin_final(idx) = ekin
               else
                  ekin = part%ekin_final(idx)
                  epar = 0.0_dp; eperp = 0.0_dp; edrift = 0.0_dp
               end if

               write(unit, '(I10, 1X, I8, 1X, 4(ES24.15, 1X))') &
                  idx, istep, time, ekin, epar, eperp, edrift
            end if
         end do
      else
         do idx = 1, min(cfg%trajectory_npart, part%np)
            call cic_sample_fields(grid, cfg,part%x(idx), part%y(idx), part%z(idx), fs, inside)
            if (part%active(idx) .and. inside) then
               epar  = 0.5_dp * cfg%m_particle * part%vpar(idx)**2
               eperp = part%mu(idx) * fs%bmag
               ekin  = epar + eperp
               call guiding_center_rhs(cfg, part%x(idx), part%y(idx), part%z(idx), &
                                       part%vpar(idx), part%mu(idx), fs, &
                                       dxdt, dydt, dzdt, dvpardt)
               edrift = 0.5_dp * cfg%m_particle * (dxdt**2 + dydt**2 + dzdt**2) - epar
               part%ekin_final(idx) = ekin
            else
               ekin = part%ekin_final(idx)
               epar = 0.0_dp; eperp = 0.0_dp; edrift = 0.0_dp
            end if

            write(unit, '(I10, 1X, I8, 1X, 4(ES24.15, 1X))') &
               idx, istep, time, ekin, epar, eperp, edrift
         end do
      end if
  end subroutine write_energy_evolution

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!KINETIC ENERGY!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!ENERGY EVOLUTION!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! VELOCITY EVOLUTION !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  subroutine open_velocity_evolution_file(cfg, unit)
    type(config_t), intent(in) :: cfg
    integer, intent(out) :: unit
    character(1024) :: filename

    call ensure_output_dir(cfg)
    filename=trim(cfg%output_dir)//'/'//trim(cfg%output_prefix)//'_velocity_v_time.dat'
    open(newunit=unit,file=trim(filename),status='replace',action='write')
    write(unit,'(A)') '# id step time vpar vexb vgradb vcurv vdrift vtotal'
  end subroutine open_velocity_evolution_file

  subroutine write_velocity_evolution(cfg,grid,unit,istep,time,part)
    type(config_t), intent(in) :: cfg
    type(grid_t), intent(in) :: grid
    integer, intent(in) :: unit, istep
    real(dp), intent(in) :: time
    type(particles_t), intent(in) :: part
    integer :: ip, idx

    if (cfg%trajectory_nids > 0) then
       do ip=1,cfg%trajectory_nids
          idx=cfg%trajectory_ids(ip)
          if (idx >= 1 .and. idx <= part%np) then
             call write_one_velocity(cfg,grid,unit,istep,time,part,idx)
          end if
       end do
    else
       do idx=1,min(cfg%trajectory_npart,part%np)
          call write_one_velocity(cfg,grid,unit,istep,time,part,idx)
       end do
    end if
  end subroutine write_velocity_evolution

  subroutine write_one_velocity(cfg,grid,unit,istep,time,part,idx)
    type(config_t), intent(in) :: cfg
    type(grid_t), intent(in) :: grid
    integer, intent(in) :: unit,istep,idx
    real(dp), intent(in) :: time
    type(particles_t), intent(in) :: part
    real(dp) :: vparx,vpary,vparz,vex,vey,vez,vgbx,vgby,vgbz,vcx,vcy,vcz
    real(dp) :: vpar_out,vexb,vgradb,vcurv,vperp,vtotal,vx,vy,vz
    type(field_sample_t) :: fs
    logical :: inside

    vpar_out=0.0_dp; vexb=0.0_dp; vgradb=0.0_dp; vcurv=0.0_dp
    vperp=0.0_dp; vtotal=0.0_dp
    call cic_sample_fields(grid,cfg,part%x(idx),part%y(idx),part%z(idx),fs,inside)
    if (part%active(idx) .and. inside) then
       call guiding_center_velocity_components(cfg,part%vpar(idx),part%mu(idx),fs, &
            vparx,vpary,vparz,vex,vey,vez,vgbx,vgby,vgbz,vcx,vcy,vcz)
       vpar_out=part%vpar(idx)
       vexb=sqrt(vex**2+vey**2+vez**2)
       vgradb=sqrt(vgbx**2+vgby**2+vgbz**2)
       vcurv=sqrt(vcx**2+vcy**2+vcz**2)
       vx=vparx+vex+vgbx+vcx
       vy=vpary+vey+vgby+vcy
       vz=vparz+vez+vgbz+vcz
       vperp=sqrt((vex+vgbx+vcx)**2+(vey+vgby+vcy)**2+(vez+vgbz+vcz)**2)
       vtotal=sqrt(vx**2+vy**2+vz**2)
    end if
    write(unit,'(I10,1X,I8,1X,7(ES24.15,1X))') &
         idx,istep,time,vpar_out,vexb,vgradb,vcurv,vperp,vtotal
  end subroutine write_one_velocity
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! VELOCITY EVOLUTION !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


   subroutine write_fields(cfg, grid)
      type(config_t), intent(in) :: cfg
      type(grid_t), intent(in) :: grid
      integer :: unit, i, j, k
      character(len=1024) :: filename
      real(dp) :: bmag, emag

      ! Abrir archivo para escribir los campos
      call ensure_output_dir(cfg)
      filename = trim(cfg%output_dir)//'/'//trim(cfg%output_prefix)//'_fields.dat'

      open(newunit=unit, file=trim(filename), status='replace', action='write')

      ! Header
      write(unit, '(A)') '# CAMPOS ELECTROMAGNETICOS'
      write(unit, '(A)') '# x y z Bx By Bz Ex Ey Ez'

      ! Loop sobre la malla en el plano xz
      do k = 1, grid%nz
         do j = 1, grid%ny
            do i = 1, grid%nx
               bmag = sqrt(grid%bx(i,j,k)**2 + grid%by(i,j,k)**2 + grid%bz(i,j,k)**2)
               emag = sqrt(grid%ex(i,j,k)**2 + grid%ey(i,j,k)**2 + grid%ez(i,j,k)**2)
               write(unit, '(ES24.15, 1X, ES24.15, 1X, ES24.15, 1X, ES24.15, 1X, ES24.15, 1X, ES24.15, 1X, ES24.15, 1X, ES24.15, 1X, ES24.15)') &
               grid%x(i), grid%y(j), grid%z(k), grid%bx(i,j,k), grid%by(i,j,k), grid%bz(i,j,k), grid%ex(i,j,k), grid%ey(i,j,k), grid%ez(i,j,k)
            end do
            write(unit, *)  ! Línea en blanco para separar cada fila de la malla            
         end do
      end do   

      
   end subroutine write_fields



end module mod_output
