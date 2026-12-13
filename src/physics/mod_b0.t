module mod_b0
  implicit none
  private
  public :: set_B0_grid, rebuild_split_background
  public :: b1_add_background, b1_remove_background, b1_frozen_center, b1_rebuild_from_faces

contains

  ! Rebuild the common frozen face trace from the two adjacent cell samples,
  ! with the native staggered field supplying the normal CT component.
  subroutine rebuild_split_background(s)
    use mod_global_parameters
    type(state), intent(inout) :: s
    integer :: idir, ixF^L, jxF^L

    s%B0(:^D&,:,0)=s%B00(:^D&,:,0)+s%B01
    do idir=1,ndim
      ixFmin^D=ixGlo^D; ixFmax^D=ixGhi^D-kr(idir,^D);
      jxF^L=ixF^L+kr(idir,^D);
      s%B0(ixF^S,:,idir)=s%B00(ixF^S,:,idir)+half*(s%B01(ixF^S,:)+s%B01(jxF^S,:))
      if(stagger_grid) s%B0(ixG^T,idir,idir)=s%B00(ixG^T,idir,idir)+s%B01s(ixG^T,idir)
    end do
  end subroutine rebuild_split_background

  ! The solver energy contains only the evolved magnetic energy. Transfer
  ! uses physical total energy, with the same kinetic and thermal terms.
  subroutine b1_add_background(ixI^L,ixO^L,w,background)
    use mod_global_parameters
    use mod_physics, only: phys_total_energy
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(inout) :: w(ixI^S,nw)
    double precision,intent(in) :: background(ixI^S,ndir)
    if(phys_total_energy) w(ixO^S,iw_e)=w(ixO^S,iw_e)+ &
      sum(background(ixO^S,:)*(w(ixO^S,iw_mag(:))+half*background(ixO^S,:)),dim=ndim+1)
    w(ixO^S,iw_mag(:))=w(ixO^S,iw_mag(:))+background(ixO^S,:)
  end subroutine b1_add_background

  subroutine b1_remove_background(ixI^L,ixO^L,w,background)
    use mod_global_parameters
    use mod_physics, only: phys_total_energy
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(inout) :: w(ixI^S,nw)
    double precision,intent(in) :: background(ixI^S,ndir)
    if(phys_total_energy) w(ixO^S,iw_e)=w(ixO^S,iw_e)- &
      sum(background(ixO^S,:)*(w(ixO^S,iw_mag(:))-half*background(ixO^S,:)),dim=ndim+1)
    w(ixO^S,iw_mag(:))=w(ixO^S,iw_mag(:))-background(ixO^S,:)
  end subroutine b1_remove_background

  subroutine b1_frozen_center(s,ixO^L,center)
    use mod_global_parameters
    type(state),intent(in) :: s
    integer,intent(in) :: ixO^L
    double precision,intent(out) :: center(ixO^S,ndir)
    integer :: c,hx^L
    do c=1,ndim
      hx^L=ixO^L-kr(c,^D);
      center(ixO^S,c)=half/s%surface(ixO^S,c)*(s%B01s(ixO^S,c)*s%surfaceC(ixO^S,c) &
        +s%B01s(hx^S,c)*s%surfaceC(hx^S,c))
    end do
  end subroutine b1_frozen_center

  subroutine b1_rebuild_from_faces(s,old_faces)
    use mod_global_parameters
    type(state),intent(inout) :: s
    double precision,intent(in),optional :: old_faces(ixMlo^D-1:ixMhi^D,nws)
    double precision :: center(ixG^T,ndir)
    integer :: c,hx^L
    call b1_frozen_center(s,ixG^LL,center)
    if(present(old_faces)) then
      do c=1,ndim
        hx^L=ixM^LL-kr(c,^D);
        where(s%B01s(ixM^T,c)==old_faces(ixM^T,c).and.s%B01s(hx^S,c)==old_faces(hx^S,c))
          center(ixM^T,c)=s%B01(ixM^T,c)
        end where
      end do
    end if
    s%B01=center
    call rebuild_split_background(s)
  end subroutine b1_rebuild_from_faces

  subroutine set_B0_grid(igrid)
    use mod_global_parameters
    use mod_physics, only: phys_check_b0_samples
    integer, intent(in) :: igrid
    integer :: ixCoG^L

    {^IFTHREED
    if(yinyang_enabled.and.yy_ct_experimental) then
      if(b1_split_zero_potential) then
        ps(igrid)%B0=zero
        ps(igrid)%J0=zero
      else
        call set_yy_potential_B0(igrid)
      end if
      return
    end if
    }

    ixCoGmin^D=1;
    ixCoGmax^D=(ixGhi^D-2*nghostcells)/2+2*nghostcells;

    call set_B0_cell(ps(igrid)%B0(ixG^T,:,0),ps(igrid)%x,ixG^LL,ixG^LL)
    if (associated(phys_check_b0_samples)) &
      call phys_check_b0_samples(ixG^LL,ixM^LL,ps(igrid)%B0(ixG^T,:,0))
    if(B0fieldAllocCoarse) call set_B0_cell(psc(igrid)%B0(ixCoG^S,:,0),psc(igrid)%x,ixCoG^L,ixCoG^L)
    call set_J0_cell(igrid,ps(igrid)%J0,ixG^LL,ixM^LL^LADD1)
    call set_B0_face(igrid,ps(igrid)%x,ixG^LL,ixM^LL)
  end subroutine set_B0_grid

  {^IFTHREED
  subroutine set_yy_potential_B0(igrid)
    use mod_global_parameters
    use mod_comm_lib, only: mpistop
    use mod_usr_methods, only: usr_set_B0,usr_set_ct_potential_B0
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    integer, intent(in) :: igrid
    integer :: i,j,k
    double precision :: lo(3),hi(3),center_flux(3),flux_norm

    associate(s=>ps(igrid))
      s%B0=zero
      ! Analytic setups may supply the tangential face components via the point callback.
      if(associated(usr_set_B0)) call set_B0_face(igrid,s%x,ixG^LL,ixM^LL)
      call usr_set_ct_potential_B0(s)
      call set_J0_cell(igrid,s%J0,ixG^LL,ixM^LL^LADD1)
      if(any(s%J0(ixM^T,:)/=zero).or..not.all(ieee_is_finite(s%B0))) &
        call mpistop('Yin-Yang potential B0 requires finite fields and analytic J0=0')
      do k=ixMlo3,ixMhi3
        do j=ixMlo2,ixMhi2
          do i=ixMlo1,ixMhi1
            hi=[s%B0(i,j,k,1,1)*s%surfaceC(i,j,k,1),s%B0(i,j,k,2,2)*s%surfaceC(i,j,k,2), &
                s%B0(i,j,k,3,3)*s%surfaceC(i,j,k,3)]
            lo=[s%B0(i-1,j,k,1,1)*s%surfaceC(i-1,j,k,1),s%B0(i,j-1,k,2,2)*s%surfaceC(i,j-1,k,2), &
                s%B0(i,j,k-1,3,3)*s%surfaceC(i,j,k-1,3)]
            flux_norm=sum(abs(lo))+sum(abs(hi))
            if(abs(sum(hi-lo))>1.d-11*flux_norm) call mpistop('B0 native face fluxes do not close')
            center_flux=two*s%surface(i,j,k,:)*s%B0(i,j,k,:,0)
            if(any(abs(center_flux-(lo+hi))>1.d-11*(abs(lo)+abs(hi)))) &
              call mpistop('Yin-Yang B0 center is inconsistent with the native face fluxes')
          end do
        end do
      end do
    end associate
  end subroutine set_yy_potential_B0
  }

  subroutine set_B0_cell(wB0,x,ixI^L,ix^L)
    use mod_usr_methods, only: usr_set_B0
    use mod_global_parameters
    use mod_geometry
    
    integer, intent(in):: ixI^L,ix^L
    double precision, intent(inout) :: wB0(ixI^S,1:ndir)
    double precision, intent(in)    :: x(ixI^S,1:ndim)
  
    wB0(ix^S,1:ndir)=zero
  
    ! approximate cell-averaged B0 as cell-centered B0
    select case (coordinate)
    case (spherical)
       {^NOONED
       if (dabs(Bdip)>smalldouble) then
          wB0(ix^S,1)=2.0d0*Bdip*dcos(x(ix^S,2))/x(ix^S,1)**3
          wB0(ix^S,2)=Bdip*dsin(x(ix^S,2))/x(ix^S,1)**3
       end if
    
       if (abs(Bquad)>smalldouble) then
          wB0(ix^S,1)=wB0(ix^S,1) &
               +Bquad*0.5d0*(1.0d0+3.0d0*dcos(2.0d0*x(ix^S,2)))/x(ix^S,1)**4
          wB0(ix^S,2)=wB0(ix^S,2)+Bquad*dsin(2.0d0*x(ix^S,2))/x(ix^S,1)**4
       end if
       if (abs(Boct)>smalldouble) then
          wB0(ix^S,1)=wB0(ix^S,1) &
                       +Boct*(10.0d0*dcos(2.0d0*x(ix^S,2))-2.0d0) &
                            *dcos(x(ix^S,2))/x(ix^S,1)**5
          wB0(ix^S,2)=wB0(ix^S,2) &
                       +Boct*1.5d0*(3.0d0+5.0d0*dcos(2.0d0*x(ix^S,2))) &
                            *dsin(x(ix^S,2))/x(ix^S,1)**5
       end if
       }
    end select
    if (associated(usr_set_B0)) call usr_set_B0(ixI^L,ix^L,x,wB0)
  end subroutine set_B0_cell
  
  subroutine set_J0_cell(igrid,wJ0,ixI^L,ix^L)
    use mod_usr_methods, only: usr_set_J0
    use mod_global_parameters
    use mod_geometry
  
    integer, intent(in):: igrid,ixI^L,ix^L
    double precision, intent(inout) :: wJ0(ixI^S,7-2*ndir:3)
    integer :: idirmin0, idirmin
  
    if(associated(usr_set_J0)) then
      call usr_set_J0(ixI^L,ix^L,ps(igrid)%x,wJ0)
    else
      idirmin0 = 7-2*ndir
      call curlvector(ps(igrid)%B0(ixI^S,:,0),ixI^L,ix^L,wJ0,idirmin,idirmin0,ndir)
    end if
  end subroutine set_J0_cell
  
  subroutine set_B0_face(igrid,x,ixI^L,ixO^L)
    use mod_global_parameters
    use mod_physics, only: phys_check_b0_samples
  
    integer, intent(in) :: igrid, ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S,1:ndim)
  
    double precision :: delx(ixI^S,1:ndim)
    double precision :: xC(ixI^S,1:ndim),xshift^D
    integer :: idims, ixC^L, hxO^L, ix, idims2
  
    if(slab_uniform)then
      ^D&delx(ixI^S,^D)=rnode(rpdx^D_,igrid)\
    else
      ! for all non-cartesian and stretched cartesian coordinates
      delx(ixI^S,1:ndim)=ps(igrid)%dx(ixI^S,1:ndim)
    endif
  
    do idims=1,ndim
      hxO^L=ixO^L-kr(idims,^D);
      if(stagger_grid) then
        ! ct needs all transverse cells
        ixCmax^D=ixOmax^D+nghostcells-nghostcells*kr(idims,^D); ixCmin^D=hxOmin^D-nghostcells+nghostcells*kr(idims,^D);
      else
        ! ixC is centered index in the idims direction from ixOmin-1/2 to ixOmax+1/2
        ixCmax^D=ixOmax^D; ixCmin^D=hxOmin^D;
      end if
      ! always xshift=0 or 1/2
      xshift^D=half*(one-kr(^D,idims));
      do idims2=1,ndim
        select case(idims2)
        {case(^D)
          do ix = ixC^LIM^D
            ! xshift=half: this is the cell center coordinate
            ! xshift=0: this is the cell edge i+1/2 coordinate
            xC(ix^D%ixC^S,^D)=x(ix^D%ixC^S,^D)+(half-xshift^D)*delx(ix^D%ixC^S,^D)
          end do\}
        end select
      end do
      call set_B0_cell(ps(igrid)%B0(ixI^S,:,idims),xC,ixI^L,ixC^L)
      if (associated(phys_check_b0_samples)) &
        call phys_check_b0_samples(ixI^L,ixC^L,ps(igrid)%B0(ixI^S,:,idims))
    end do
  end subroutine set_B0_face
end module mod_b0

