!=====================================================
! The subroutine guiding_center_rhs calculates dx/dt, dy/dt, dz/dt and dvpar/dt
! The subroutine advance_guiding_center_rk2 calculates the evolution of x, y, t and vpar
! Update  : 03/06/2026
! Authors: R. Sandez and M. Cécere
!=====================================================


module mod_evolution_guiding_center
  use mod_precision
  use mod_config
  use mod_grid
  use mod_particles
  use mod_cic
  use mod_boundary
  implicit none

contains

  subroutine guiding_center_velocity_components(cfg,vpar,mu,fs, &
                                                vparx,vpary,vparz, &
                                                vex,vey,vez, &
                                                vgbx,vgby,vgbz, &
                                                vcx,vcy,vcz)
    type(config_t), intent(in) :: cfg
    real(dp), intent(in) :: vpar, mu
    type(field_sample_t), intent(in) :: fs
    real(dp), intent(out) :: vparx,vpary,vparz
    real(dp), intent(out) :: vex,vey,vez
    real(dp), intent(out) :: vgbx,vgby,vgbz
    real(dp), intent(out) :: vcx,vcy,vcz
    real(dp) :: b2, inv_b2, bxg,byg,bzg, bxk,byk,bzk
    real(dp) :: q,m

    vparx=0.0_dp; vpary=0.0_dp; vparz=0.0_dp
    vex=0.0_dp; vey=0.0_dp; vez=0.0_dp
    vgbx=0.0_dp; vgby=0.0_dp; vgbz=0.0_dp
    vcx=0.0_dp; vcy=0.0_dp; vcz=0.0_dp

    if (fs%bmag <= 0.0_dp) return

    q=cfg%q_particle
    m=cfg%m_particle
    b2=fs%bmag*fs%bmag
    inv_b2=1.0_dp/b2

    if (cfg%use_parallel_motion) then
       vparx=vpar*fs%bhx
       vpary=vpar*fs%bhy
       vparz=vpar*fs%bhz
    end if

    if (cfg%use_exb_drift) then
       vex=cfg%exb_factor*(fs%ey*fs%bz-fs%ez*fs%by)*inv_b2
       vey=cfg%exb_factor*(fs%ez*fs%bx-fs%ex*fs%bz)*inv_b2
       vez=cfg%exb_factor*(fs%ex*fs%by-fs%ey*fs%bx)*inv_b2
    end if

    if (cfg%use_gradb_drift) then
       bxg=fs%bhy*fs%gradb_z-fs%bhz*fs%gradb_y
       byg=fs%bhz*fs%gradb_x-fs%bhx*fs%gradb_z
       bzg=fs%bhx*fs%gradb_y-fs%bhy*fs%gradb_x
       vgbx=(mu*m/(q*fs%bmag))*bxg
       vgby=(mu*m/(q*fs%bmag))*byg
       vgbz=(mu*m/(q*fs%bmag))*bzg
    end if

    if (cfg%use_curvature_drift) then
       bxk=fs%bhy*fs%kappa_z-fs%bhz*fs%kappa_y
       byk=fs%bhz*fs%kappa_x-fs%bhx*fs%kappa_z
       bzk=fs%bhx*fs%kappa_y-fs%bhy*fs%kappa_x
       vcx=(m*vpar*vpar/(q*fs%bmag))*bxk
       vcy=(m*vpar*vpar/(q*fs%bmag))*byk
       vcz=(m*vpar*vpar/(q*fs%bmag))*bzk
    end if
  end subroutine guiding_center_velocity_components

  subroutine guiding_center_rhs(cfg,x,y,z,vpar,mu,fs,dxdt,dydt,dzdt,dvpardt)
    type(config_t), intent(in)        :: cfg
    real(dp), intent(in)              :: x,y,z,vpar,mu
    type(field_sample_t), intent(in)  :: fs
    real(dp), intent(out)             :: dxdt,dydt,dzdt,dvpardt
    real(dp)                          :: epar, vex,vey,vez, vgbx,vgby,vgbz, vcx,vcy,vcz
    real(dp)                          :: bdgradb, q,m
    real(dp)                          :: vparx, vpary, vparz

    ! particle charge and mass
    q=cfg%q_particle; m=cfg%m_particle

    dxdt=0.0_dp; dydt=0.0_dp; dzdt=0.0_dp; dvpardt=0.0_dp
   ! velocidades iniciales de los drifts y aceleración paralela

    if (fs%bmag <= 0.0_dp) return
    ! parallel vecE
    epar=fs%ex*fs%bhx + fs%ey*fs%bhy + fs%ez*fs%bhz
   !if (epar .ne. 0.0_dp) then
   !   print*, x, y, z, epar, "Error: epar no nulo"
   !   stop
   !end if 

    call guiding_center_velocity_components(cfg,vpar,mu,fs, &
         vparx,vpary,vparz,vex,vey,vez,vgbx,vgby,vgbz,vcx,vcy,vcz)

   ! Velocidad total: movimiento paralelo + drifts
   dxdt = vparx + vex + vgbx + vcx
   dydt = vpary + vey + vgby + vcy
   dzdt = vparz + vez + vgbz + vcz


 ! dr/dt = vpar b + vdrift; vdrift = ve + vgb + vc (electric, gradient of B and curvature)
    ! dvpar/dt = q/m epar - mu/m bgradb
    if (cfg%use_mirror_force) then
       ! bdgradb = vecb . grad vecb
       bdgradb=fs%bhx*fs%gradb_x + fs%bhy*fs%gradb_y + fs%bhz*fs%gradb_z
       dvpardt=(q/(m))*epar - (mu/(m))*bdgradb 
    else
       dvpardt=(q/(m))*epar
    end if

  end subroutine guiding_center_rhs

  subroutine advance_guiding_center_rk2(cfg,grid,part,ip)
    type(config_t), intent(in)        :: cfg
    type(grid_t), intent(in)          :: grid
    type(particles_t), intent(inout)  :: part
    integer, intent(in)               :: ip
    type(field_sample_t)              :: fs
    logical                           :: inside, ok
    real(dp)                          :: kx1,ky1,kz1,kv1, kx2,ky2,kz2,kv2, xm,ym,zm,vpm

    if (.not. part%active(ip)) return
    call apply_boundary_particle(cfg,grid,part,ip)

    if (.not. part%active(ip)) return
    call cic_sample_fields(grid, cfg, part%x(ip), part%y(ip), part%z(ip), fs, inside)

    if (.not. inside) then; part%active(ip)=.false.; return; end if
    part%ekin_final(ip)=0.5_dp*cfg%m_particle*part%vpar(ip)**2 + part%mu(ip)*fs%bmag
    call guiding_center_rhs(cfg,part%x(ip),part%y(ip),part%z(ip),part%vpar(ip),part%mu(ip),fs,kx1,ky1,kz1,kv1)

    ! first step of RK2
    xm=part%x(ip)+0.5_dp*cfg%dt*kx1
    ym=part%y(ip)+0.5_dp*cfg%dt*ky1
    zm=part%z(ip)+0.5_dp*cfg%dt*kz1
    vpm=part%vpar(ip)+0.5_dp*cfg%dt*kv1

    call apply_boundary_position(cfg,grid,xm,ym,zm,ok)

    if (.not. ok) then; part%active(ip)=.false.; return; end if
    call cic_sample_fields(grid, cfg, xm, ym, zm, fs, inside)

    if (.not. inside) then; part%active(ip)=.false.; return; end if
    call guiding_center_rhs(cfg,xm,ym,zm,vpm,part%mu(ip),fs,kx2,ky2,kz2,kv2)
    part%speed_final(ip)=sqrt(kx2**2+ky2**2+kz2**2)

    ! last step of RK2
    part%x(ip)=part%x(ip)+cfg%dt*kx2
    part%y(ip)=part%y(ip)+cfg%dt*ky2
    part%z(ip)=part%z(ip)+cfg%dt*kz2
    part%vpar(ip)=part%vpar(ip)+cfg%dt*kv2
    call apply_boundary_particle(cfg,grid,part,ip)
  end subroutine advance_guiding_center_rk2
end module mod_evolution_guiding_center
