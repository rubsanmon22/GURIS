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
  implicit none
  
  type :: field_sample_t
     
     real(dp) :: bx=0.0_dp, by=0.0_dp, bz=0.0_dp
     real(dp) :: vplasx=0.0_dp, vplasy=0.0_dp, vplasz=0.0_dp
     !real(dp) :: jx=0.0_dp, jy=0.0_dp, jz=0.0_dp
     real(dp) :: bmag=0.0_dp
     real(dp) :: vplasxB_x=0.0_dp, vplasxB_y=0.0_dp, vplasxB_z=0.0_dp
     real(dp) :: ex_ideal=0.0_dp, ey_ideal=0.0_dp, ez_ideal=0.0_dp
     real(dp) :: ex_res=0.0_dp, ey_res=0.0_dp, ez_res=0.0_dp
     real(dp) :: ex=0.0_dp, ey=0.0_dp, ez=0.0_dp
     real(dp) :: bhx=0.0_dp, bhy=0.0_dp, bhz=0.0_dp
     real(dp) :: gradb_x=0.0_dp, gradb_y=0.0_dp, gradb_z=0.0_dp
     real(dp) :: kappa_x=0.0_dp, kappa_y=0.0_dp, kappa_z=0.0_dp
  end type field_sample_t

contains

  subroutine cic_sample_fields(grid,xp,yp,zp,fs,inside)
    type(grid_t), intent(in)          :: grid
    real(dp), intent(in)              :: xp, yp, zp
    type(field_sample_t), intent(out) :: fs
    logical, intent(out)              :: inside
    integer                           :: i,j,k
    real(dp)                          :: fx,fy,fz
    real(dp)                          :: bfloor 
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


    ! Interpolar componentes vectoriales del campo magnético B
    fs%bx=cic_scalar(grid%bx,i,j,k,fx,fy,fz)
    fs%by=cic_scalar(grid%by,i,j,k,fx,fy,fz)
    fs%bz=cic_scalar(grid%bz,i,j,k,fx,fy,fz)

    ! Interpolar componentes vectoriales de la velocidad de plasma Vplas
   fs%vplasx=cic_scalar(grid%vplasx,i,j,k,fx,fy,fz)
   fs%vplasy=cic_scalar(grid%vplasy,i,j,k,fx,fy,fz)
   fs%vplasz=cic_scalar(grid%vplasz,i,j,k,fx,fy,fz)

   !  Interpolar componentes vectoriales de la corriente J (Pensar si calcular j o interpolar de los datos)
   !fs%jx=cic_scalar(grid%jx,i,j,k,fx,fy,fz)
   !fs%jy=cic_scalar(grid%jy,i,j,k,fx,fy,fz)
   !fs%jz=cic_scalar(grid%jz,i,j,k,fx,fy,fz)

    ! 3. Calular la magnitud de B EXACTA en el punto de la partícula
    fs%bmag = sqrt(fs%bx**2 + fs%by**2 + fs%bz**2)


   ! 3.1 Calcular -VplasxB (Componente ideal del campo Eléctrico) EXACTO en el punto de la partícula
   fs%vplasxB_x = fs%vplasz*fs%by - fs%vplasy*fs%bz
   fs%vplasxB_y = fs%vplasx*fs%bz - fs%vplasz*fs%bx
   fs%vplasxB_z = fs%vplasy*fs%bx - fs%vplasx*fs%by 

   fs%ex_ideal = fs%vplasxB_x
   fs%ey_ideal = fs%vplasxB_y
   fs%ez_ideal = fs%vplasxB_z

   ! Acá construir resistivo como eta * (curl B) y sumarlo a ideal para obtener total. Por ahora lo dejo en cero.

   fs%ex_res = 0.0_dp
   fs%ey_res = 0.0_dp
   fs%ez_res = 0.0_dp


    ! 1. Campo eléctrico total
    fs%ex= fs%ex_ideal + fs%ex_res
    fs%ey= fs%ey_ideal + fs%ey_res
    fs%ez= fs%ez_ideal + fs%ez_res

    ! 4. Calcular el versor unitario bh EXACTO en la posición de la partícula
    if (fs%bmag > bfloor) then
       fs%bhx = fs%bx / fs%bmag
       fs%bhy = fs%by / fs%bmag
       fs%bhz = fs%bz / fs%bmag
    else
       fs%bhx = 0.0_dp; fs%bhy = 0.0_dp; fs%bhz = 0.0_dp
    end if

    ! 5. Interpolar gradientes y curvatura espacial (grad B y kappa)
    fs%gradb_x=cic_derive_x(fs%bmag,i,j,k,fy,fz, grid%dx)
    fs%gradb_y=cic_derive_y(fs%bmag,i,j,k,fx,fz, grid%dy)
    fs%gradb_z=cic_derive_z(fs%bmag,i,j,k,fx,fy, grid%dz)

    fs%kappa_x=cic_scalar(grid%kappa_x,i,j,k,fx,fy,fz)
    fs%kappa_y=cic_scalar(grid%kappa_y,i,j,k,fx,fy,fz)
    fs%kappa_z=cic_scalar(grid%kappa_z,i,j,k,fx,fy,fz)


    dbhxdx = cic_derive_x(fs%bhx,i, j ,k, fy,fz, grid%dx)
    dbhxdy = cic_derive_y(fs%bhx,i, j ,k, fx,fz, grid%dy)
    dbhxdz = cic_derive_z(fs%bhx,i, j ,k, fx,fy, grid%dz)

    fs%kappa_x(i,j,k)=fs%bhx(i,j,k)*dbhxdx + fs%bhy(i,j,k)*dbhxdy + fs%bhz(i,j,k)*dbhxdz
    fs%kappa_y(i,j,k)=fs%bhx(i,j,k)*dbhydx + fs%bhy(i,j,k)*dbhydy + fs%bhz(i,j,k)*dbhydz
    fs%kappa_z(i,j,k)=fs%bhx(i,j,k)*dbhzdx + fs%bhy(i,j,k)*dbhzdy + fs%bhz(i,j,k)*dbhzdz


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

end module mod_cic
