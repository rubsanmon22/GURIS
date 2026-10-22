!=====================================================
! The subroutine cic_sample_field calculates the vecE, vecB, Bmag, vecb, grad B, vecb . grab vecb
! in the particle position
! The function cic_scalar uses the cloud in cell aproximation to interpolate a value in the particle position
! Update  : 03/06/2026
! Authors: R. Sandez and M. Cécere
!=====================================================

module mod_cic
  use mod_precision
  use mod_grid
  use mod_config
  implicit none
  
  type :: field_sample_t
     real(dp) :: x=0.0_dp, y=0.0_dp, z=0.0_dp
     real(dp) :: bx=0.0_dp, by=0.0_dp, bz=0.0_dp
     real(dp) :: vplasx=0.0_dp, vplasy=0.0_dp, vplasz=0.0_dp
     real(dp) :: bmag=0.0_dp
     real(dp) :: vplasxB_x=0.0_dp, vplasxB_y=0.0_dp, vplasxB_z=0.0_dp
     real(dp) :: ex_ideal=0.0_dp, ey_ideal=0.0_dp, ez_ideal=0.0_dp
     real(dp) :: ex_res=0.0_dp, ey_res=0.0_dp, ez_res=0.0_dp
     real(dp) :: ex=0.0_dp, ey=0.0_dp, ez=0.0_dp
     real(dp) :: bhx=0.0_dp, bhy=0.0_dp, bhz=0.0_dp
     real(dp) :: curlbx=0.0_dp, curlby=0.0_dp, curlbz=0.0_dp
     real(dp) :: dbxdx=0.0_dp, dbxdy=0.0_dp, dbxdz=0.0_dp
     real(dp) :: dbydx=0.0_dp, dbydy=0.0_dp, dbydz=0.0_dp
     real(dp) :: dbzdx=0.0_dp, dbzdy=0.0_dp, dbzdz=0.0_dp
     real(dp) :: eta=0.0_dp
     real(dp) :: gradb_x=0.0_dp, gradb_y=0.0_dp, gradb_z=0.0_dp
     real(dp) :: kappa_x=0.0_dp, kappa_y=0.0_dp, kappa_z=0.0_dp
  end type field_sample_t

contains

  subroutine cic_sample_fields(grid,cfg,xp,yp,zp,fs,inside)
    type(grid_t), intent(in)          :: grid
    type(config_t), intent(in)        :: cfg
    real(dp), intent(in)              :: xp, yp, zp
    type(field_sample_t), intent(out) :: fs
    logical, intent(out)              :: inside
    integer                           :: i,j,k
    real(dp)                          :: fx,fy,fz
    real(dp)                          :: bfloor 
    real(dp)                          :: eta

    bfloor = 1.0e-30_dp

    inside = .true.
    if (xp < grid%xmin .or. xp >= grid%xmax .or. yp < grid%ymin .or. yp >= grid%ymax .or. zp < grid%zmin .or. zp >= grid%zmax) then
       inside=.false.; fs=field_sample_t(); return
    end if

    ! finding cell indexes for the particle inside the grid
    i=int((xp-grid%xmin)/grid%dx)+1
    j=int((yp-grid%ymin)/grid%dy)+1
    k=int((zp-grid%zmin)/grid%dz)+1
    if (i < 1 .or. i >= grid%nx .or. j < 1 .or. j >= grid%ny .or. k < 1 .or. k >= grid%nz) then
       inside=.false.; fs=field_sample_t(); return
    end if

    ! Pesos de distancia dentro de la celda
    fx=(xp-grid%x(i))/grid%dx; fy=(yp-grid%y(j))/grid%dy; fz=(zp-grid%z(k))/grid%dz

    ! Posición de la partícula
    fs%x=xp; fs%y=yp; fs%z=zp
    
    ! Defino eta como la resistividad del plasma (en unidades de Ohm.m)
      eta = cfg%eta_magnetic

    ! 1. Interpolar componentes vectoriales del campo magnético B
    fs%bx=cic_scalar(grid%bx,i,j,k,fx,fy,fz)
    fs%by=cic_scalar(grid%by,i,j,k,fx,fy,fz)
    fs%bz=cic_scalar(grid%bz,i,j,k,fx,fy,fz)

    ! 2. Calular la magnitud de B EXACTA en el punto de la partícula
    fs%bmag = sqrt(fs%bx**2 + fs%by**2 + fs%bz**2)

    ! 3. Calcular el versor unitario bh EXACTO en la posición de la partícula
    if (fs%bmag > bfloor) then
       fs%bhx = fs%bx / fs%bmag
       fs%bhy = fs%by / fs%bmag
       fs%bhz = fs%bz / fs%bmag
    else
       fs%bhx = 0.0_dp; fs%bhy = 0.0_dp; fs%bhz = 0.0_dp
    end if

    ! 4. Calculo derivada componente a componente
    fs%dbxdx = cic_deriv_x(grid%bx,i,j,k,fy,fz, grid%dx)
    fs%dbxdy = cic_deriv_y(grid%bx,i,j,k,fx,fz, grid%dy)
    fs%dbxdz = cic_deriv_z(grid%bx,i,j,k,fx,fy, grid%dz)
    fs%dbydx = cic_deriv_x(grid%by,i,j,k,fy,fz, grid%dx)
    fs%dbydy = cic_deriv_y(grid%by,i,j,k,fx,fz, grid%dy)
    fs%dbydz = cic_deriv_z(grid%by,i,j,k,fx,fy, grid%dz)
    fs%dbzdx = cic_deriv_x(grid%bz,i,j,k,fy,fz, grid%dx)
    fs%dbzdy = cic_deriv_y(grid%bz,i,j,k,fx,fz, grid%dy)
    fs%dbzdz = cic_deriv_z(grid%bz,i,j,k,fx,fy, grid%dz)

    ! 5. Calculo rotor del campo magnetico (curl B) EXACTO en el punto de la partícula
    fs%curlbx = fs%dbzdy - fs%dbydz
    fs%curlby = fs%dbxdz - fs%dbzdx
    fs%curlbz = fs%dbydz - fs%dbxdy

    !6. Calculo gradiente de la magnitud del campo magnetico (grad B) EXACTO en el punto de la partícula
    if (fs%bmag > bfloor) then
          fs%gradb_x = (fs%bhx*fs%dbxdx + fs%bhy*fs%dbydx + fs%bhz*fs%dbzdx)
          fs%gradb_y = (fs%bhx*fs%dbxdy + fs%bhy*fs%dbydy + fs%bhz*fs%dbzdy)
          fs%gradb_z = (fs%bhx*fs%dbxdz + fs%bhy*fs%dbydz + fs%bhz*fs%dbzdz)
    else
       fs%gradb_x = 0.0_dp; fs%gradb_y = 0.0_dp; fs%gradb_z = 0.0_dp
    end if

    ! 7. Calculo de la curvatura del campo magnetico (kappa) EXACTO en el punto de la partícula
    if (fs%bmag > bfloor) then
       fs%kappa_x = ((fs%bhx*fs%dbxdx + fs%bhy*fs%dbxdy + fs%bhz*fs%dbxdz) - fs%bhx*(fs%bhx*fs%gradb_x + fs%bhy*fs%gradb_y + fs%bhz*fs%gradb_z) ) / fs%bmag
       fs%kappa_y = ((fs%bhx*fs%dbydx + fs%bhy*fs%dbydy + fs%bhz*fs%dbydz) - fs%bhy*(fs%bhx*fs%gradb_x + fs%bhy*fs%gradb_y + fs%bhz*fs%gradb_z) ) / fs%bmag
       fs%kappa_z = ((fs%bhx*fs%dbzdx + fs%bhy*fs%dbzdy + fs%bhz*fs%dbzdz) - fs%bhz*(fs%bhx*fs%gradb_x + fs%bhy*fs%gradb_y + fs%bhz*fs%gradb_z) ) / fs%bmag
    else
       fs%kappa_x = 0.0_dp
       fs%kappa_y = 0.0_dp
       fs%kappa_z = 0.0_dp
    end if

    ! 8. Interpolar componentes vectoriales de la velocidad de plasma Vplas el punto de la particula
   fs%vplasx=cic_scalar(grid%vplasx,i,j,k,fx,fy,fz)
   fs%vplasy=cic_scalar(grid%vplasy,i,j,k,fx,fy,fz)
   fs%vplasz=cic_scalar(grid%vplasz,i,j,k,fx,fy,fz)

    ! 9. Defino el campo electrico ideal como -VplasxB (Componente ideal del campo Eléctrico) EXACTO en el punto de la partícula
    fs%ex_ideal = fs%vplasz*fs%by - fs%vplasy*fs%bz
    fs%ey_ideal = fs%vplasx*fs%bz - fs%vplasz*fs%bx
    fs%ez_ideal = fs%vplasy*fs%bx - fs%vplasx*fs%by

    ! 10. Defino el campo electrico resistivo como eta * (curl B) 
    fs%ex_res = eta * fs%curlbx
    fs%ey_res = eta * fs%curlby
    fs%ez_res = eta * fs%curlbz
   
    ! 11. Campo eléctrico total
    fs%ex= fs%ex_ideal + fs%ex_res
    fs%ey= fs%ey_ideal + fs%ey_res
    fs%ez= fs%ez_ideal + fs%ez_res


  end subroutine cic_sample_fields

  function cic_scalar(f,i,j,k,wx,wy,wz) result(val)
    real(dp), intent(in)  :: f(:,:,:)
    integer, intent(in)   :: i,j,k
    real(dp), intent(in)  :: wx,wy,wz
    real(dp)              :: val
    val = &
      f(i  ,j  ,k  ) *(1.0_dp-wx) *(1.0_dp-wy) *(1.0_dp-wz)  + &
      f(i+1,j  ,k  ) *wx          *(1.0_dp-wy) *(1.0_dp-wz)  + &
      f(i  ,j+1,k  ) *(1.0_dp-wx) *wy          *(1.0_dp-wz)  + &
      f(i+1,j+1,k  ) *wx          *wy          *(1.0_dp-wz)  + &
      f(i  ,j  ,k+1) *(1.0_dp-wx) *(1.0_dp-wy) *wz           + &
      f(i+1,j  ,k+1) *wx          *(1.0_dp-wy) *wz           + &
      f(i  ,j+1,k+1) *(1.0_dp-wx) *wy          *wz           + &
      f(i+1,j+1,k+1) *wx          *wy          *wz
  end function cic_scalar

   function cic_deriv_x(f,i,j,k,fy,fz,dx) result(deriv)
    real(dp), intent(in) :: f(:,:,:)
    integer, intent(in)  :: i,j,k
    real(dp), intent(in) :: fy,fz,dx
    real(dp)             :: deriv

    deriv = ( &
      (f(i+1,j  ,k  )-f(i,j  ,k  ))*(1.0_dp-fy)*(1.0_dp-fz) + &
      (f(i+1,j+1,k  )-f(i,j+1,k  ))*fy         *(1.0_dp-fz) + &
      (f(i+1,j  ,k+1)-f(i,j  ,k+1))*(1.0_dp-fy)*fz          + &
      (f(i+1,j+1,k+1)-f(i,j+1,k+1))*fy         *fz          &
      ) / dx

  end function cic_deriv_x


  function cic_deriv_y(f,i,j,k,fx,fz,dy) result(deriv)
    real(dp), intent(in) :: f(:,:,:)
    integer, intent(in)  :: i,j,k
    real(dp), intent(in) :: fx,fz,dy
    real(dp)             :: deriv

    deriv = ( &
      (f(i  ,j+1,k  )-f(i  ,j,k  ))*(1.0_dp-fx)*(1.0_dp-fz) + &
      (f(i+1,j+1,k  )-f(i+1,j,k  ))*fx         *(1.0_dp-fz) + &
      (f(i  ,j+1,k+1)-f(i  ,j,k+1))*(1.0_dp-fx)*fz          + &
      (f(i+1,j+1,k+1)-f(i+1,j,k+1))*fx         *fz          &
      ) / dy

  end function cic_deriv_y


  function cic_deriv_z(f,i,j,k,fx,fy,dz) result(deriv)
    real(dp), intent(in) :: f(:,:,:)
    integer, intent(in)  :: i,j,k
    real(dp), intent(in) :: fx,fy,dz
    real(dp)             :: deriv

    deriv = ( &
      (f(i  ,j  ,k+1)-f(i  ,j  ,k))*(1.0_dp-fx)*(1.0_dp-fy) + &
      (f(i+1,j  ,k+1)-f(i+1,j  ,k))*fx         *(1.0_dp-fy) + &
      (f(i  ,j+1,k+1)-f(i  ,j+1,k))*(1.0_dp-fx)*fy          + &
      (f(i+1,j+1,k+1)-f(i+1,j+1,k))*fx         *fy          &
      ) / dz

  end function cic_deriv_z

end module mod_cic
