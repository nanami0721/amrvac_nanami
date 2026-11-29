module mod_usr
  use mod_mhd
  use mod_yinyang, only: yy_basis
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: usr_init
  double precision, allocatable :: B_init(:,:,:,:)
  integer :: nth,nph,nrr
  double precision :: dth,dph,grav_surface,mass_flux,p_join
  double precision, parameter :: t_cold=0.02d0,t_hot=2.01d0
  ! Heights in solar radii, corresponding to 1.8 and 2.7 Mm.
  double precision, parameter :: r_cold=1.d0+1.8d8/6.955d10,r_join=1.d0+2.7d8/6.955d10
  double precision, parameter :: rc=3.45d0,vs=117.54d0

contains
  subroutine usr_init()
    unit_length=6.955d10
    unit_temperature=1.d6
    unit_numberdensity=1.d9
    call set_coordinate_system('yinyang')
    usr_set_parameters=>load_atmosphere
    usr_init_one_grid=>initial
    usr_special_bc=>wall
    usr_gravity=>gravity
    usr_process_global=>thermal_report
    call mhd_activate()
  end subroutine

  subroutine load_atmosphere()
    integer :: u,dims(4)
    double precision :: v
    if (.not.mhd_internal_e.or..not.mhd_glm) call mpistop('This case requires GLM and internal energy')
    grav_surface=-2.74d4*unit_length/unit_velocity**2
    call cal_parker_solar_wind(1.d0,rc,vs,v)
    mass_flux=0.2d0*v
    call cal_parker_solar_wind(r_join,rc,vs,v)
    p_join=t_hot*mass_flux/(r_join*r_join*v)
    open(newunit=u,file='off/OFF_hmi_synchronic_0502_v140_Rss_3.5_lmax10.bin', &
         form='unformatted',access='stream',status='old',action='read')
    read(u) dims
    if(any(dims/=[3,500,180,360])) call mpistop('Unexpected May 2 OFF dimensions')
    nrr=dims(2)
    nth=dims(3)
    nph=dims(4)
    allocate(B_init(3,nrr,nth,nph))
    read(u) B_init
    close(u)
    B_init=B_init/unit_magneticfield
    dth=dpi/(nth-1)
    dph=2.d0*dpi/(nph-1)
  end subroutine

  pure double precision function temperature(r) result(t)
    double precision,intent(in) :: r
    double precision :: u
    u=max(0.d0,min(1.d0,(r-r_cold)/(r_join-r_cold)))
    t=t_cold*exp(log(t_hot/t_cold)*u*u*(3.d0-2.d0*u))
  end function

  subroutine plasma(r,rho,momentum,ei)
    double precision,intent(in) :: r
    double precision,intent(out) :: rho,momentum,ei
    double precision :: p,dr,rq,v,integral,lower
    integer :: n
    momentum=mass_flux/r**2
    if(r>=r_join) then
      call cal_parker_solar_wind(r,rc,vs,v)
      rho=momentum/v
      p=rho*t_hot
    else
      ! Integrate d log(p)/dr = g/T inward from the Parker atmosphere.
      lower=max(r,r_cold)
      dr=(r_join-lower)/64
      integral=0.d0
      do n=1,64
        rq=lower+(n-0.5d0)*dr
        integral=integral+dr/(rq**2*temperature(rq))
      end do
      if(r<r_cold) integral=integral+(1.d0/r-1.d0/r_cold)/t_cold
      p=p_join*exp(-grav_surface*integral)
      rho=p/temperature(r)
    end if
    ei=p*eos%inv_gamma_minus_1
  end subroutine

  subroutine initial(ixI^L,ixO^L,w,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    integer :: i,j,k,ir
    double precision :: r,rho,pr,ei
    w(ixO^S,:)=0.d0
    do i=ixOmin1,ixOmax1
      r=x(i,ixOmin2,ixOmin3,1)
      call plasma(r,rho,pr,ei)
      w(i,ixOmin2:ixOmax2,ixOmin3:ixOmax3,rho_)=rho
      w(i,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mom(1))=pr
      w(i,ixOmin2:ixOmax2,ixOmin3:ixOmax3,e_)=ei
      ir=max(1,min(nrr,ceiling((r-1.d0)*nrr/2.5d0)))
      do k=ixOmin3,ixOmax3
        do j=ixOmin2,ixOmax2
          w(i,j,k,mag(:))=patch_field(ir,x(i,j,k,2),x(i,j,k,3))
        end do
      end do
    end do
  end subroutine

  subroutine wall(qdt,qt,ixI^L,ixO^L,iB,w,x)
    integer,intent(in) :: ixI^L,ixO^L,iB
    double precision,intent(in) :: qdt,qt,x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    integer :: i,j,k,anchor
    double precision :: rho,pr,ei
    select case(iB)
    case(1)
      w(ixO^S,:)=0.d0
      do i=ixOmin1,ixOmax1
        call plasma(x(i,ixOmin2,ixOmin3,1),rho,pr,ei)
        w(i,ixOmin2:ixOmax2,ixOmin3:ixOmax3,rho_)=rho
        w(i,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mom(1))=pr
        w(i,ixOmin2:ixOmax2,ixOmin3:ixOmax3,e_)=ei
      end do
      do k=ixOmin3,ixOmax3
        do j=ixOmin2,ixOmax2
          do i=ixOmin1,ixOmax1
            w(i,j,k,mag(:))=patch_field(1,x(i,j,k,2),x(i,j,k,3))
          end do
        end do
      end do
    case(2)
      anchor=ixOmin1-1
      do i=ixOmin1,ixOmax1
        w(i,ixOmin2:ixOmax2,ixOmin3:ixOmax3,:)=w(anchor,ixOmin2:ixOmax2,ixOmin3:ixOmax3,:)
        w(i,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mag(1))=w(anchor,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mag(1))* &
          (x(anchor,ixOmin2,ixOmin3,1)/x(i,ixOmin2,ixOmin3,1))**2
      end do
      w(ixO^S,mom(1))=max(0.d0,w(ixO^S,mom(1)))
      w(ixO^S,mom(2:3))=0.d0
      w(ixO^S,mag(2:3))=0.d0
    case default
      call mpistop('Unexpected special boundary')
    end select
  end subroutine

  subroutine gravity(ixI^L,ixO^L,wCT,x,gravity_field)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: wCT(ixI^S,nw),x(ixI^S,ndim)
    double precision,intent(out) :: gravity_field(ixI^S,ndim)
    gravity_field=0.d0
    gravity_field(ixO^S,1)=grav_surface/x(ixO^S,1)**2
  end subroutine

  subroutine thermal_report(iit,qt)
    integer,intent(in) :: iit
    double precision,intent(in) :: qt
    integer :: n,g,ntr,counttr
    double precision :: temp(ixG^T),a(3),bounds(3)
    if(.not.time_advance) return
    if(iit>12.and.mod(iit,100)/=0) return
    a=huge(1.d0)
    ntr=0
    do n=1,igridstail
      g=igrids(n)
      if(.not.all(ieee_is_finite(ps(g)%w(ixM^T,:)))) call mpistop('Nonfinite active MHD state')
      if(any(ps(g)%w(ixM^T,rho_)<=0.d0).or.any(ps(g)%w(ixM^T,e_)<=0.d0)) call mpistop('Nonpositive thermal state')
      temp(ixM^T)=ps(g)%w(ixM^T,e_)*(eos%gamma-1.d0)/ps(g)%w(ixM^T,rho_)
      a(1)=min(a(1),minval(temp(ixM^T)))
      a(2)=min(a(2),-maxval(temp(ixM^T)))
      a(3)=min(a(3),minval(ps(g)%w(ixM^T,rho_)))
      ntr=ntr+count(ps(g)%wextra(ixM^T,Tcoff_)>1.01d0*temp(ixM^T).and.ps(g)%x(ixM^T,1)<=r_join)
    end do
    call MPI_ALLREDUCE(a,bounds,3,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierrmpi)
    call MPI_ALLREDUCE(ntr,counttr,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierrmpi)
    if(yy_world_rank==0) write(*,'(a,i8,4es17.8,i12)') 'CHROM step,t(s),Tmin(K),Tmax(K),min_nH,TR_enhanced_cells ', &
       iit,qt*unit_time,bounds(1)*unit_temperature,-bounds(2)*unit_temperature,bounds(3)*unit_numberdensity,counttr
  end subroutine
  function patch_field(irr,theta,phi) result(field)
    use mod_global_parameters, only: dpi, yy_patch
    integer, intent(in) :: irr
    double precision, intent(in) :: theta,phi
    double precision :: field(3),local(3,3),global(3,3),t,p
    integer :: it,ip
    t=theta
    p=phi
    if (yy_patch==1) then
      call yy_basis(theta,phi,1,local)
      t=atan2(hypot(local(1,1),local(2,1)),local(3,1))
      p=atan2(local(2,1),local(1,1))
    end if
    ! Match the author's endpoint spacing and ceiling convention.
    it=max(1,min(nth,ceiling(t/dth)))
    ip=max(1,min(nph,ceiling(modulo(p,2.d0*dpi)/dph)))
    field=B_init(:,irr,nth+1-it,ip)
    if (yy_patch==1) then
      call yy_basis(t,p,0,global)
      field=matmul(transpose(local),matmul(global,field))
    end if
  end function patch_field

  subroutine cal_parker_solar_wind(ra_pksw, rc_pksw, vs_pksw, v_pksw)
  use mod_global_parameters
  real*8, intent(in)  :: ra_pksw, rc_pksw, vs_pksw
  real*8, intent(out) :: v_pksw
  real*8              :: W0_pksw, Wn1_pksw, Dr_pksw, nDr_pksw, plw, L_pksw, M_pksw

   Dr_pksw = ((ra_pksw/rc_pksw)**(-4.0d0))*dexp(4.0d0*(1.0d0-(rc_pksw/ra_pksw))-1.0d0)
   nDr_pksw = -1.0d0*Dr_pksw
   if (ra_pksw .le. rc_pksw-0.05d0) then
       if (nDr_pksw .gt. -0.25) then
            W0_pksw = nDr_pksw-nDr_pksw**2.0d0 + 1.5d0*nDr_pksw*nDr_pksw*nDr_pksw
       endif
       if (nDr_pksw .le. -0.25) then
           plw=sqrt(2.0d0*(exp(1.0d0)*nDr_pksw+1.0d0))
           W0_pksw=-1.0d0+plw-(1.0d0/3.0d0)*plw**2.0d0+(11.0d0/72.0d0)*plw*plw*plw
       endif
     v_pksw = dsqrt(-1.0d0*vs_pksw*vs_pksw*W0_pksw)
   endif

    if (ra_pksw .ge. rc_pksw-0.05d0 .and. ra_pksw .le. rc_pksw+0.05d0) then
     v_pksw = vs_pksw*sqrt(3.0d0-2.0d0*rc_pksw/ra_pksw)
    endif

   if (ra_pksw .gt. rc_pksw+0.05d0) then
      L_pksw=log(abs(nDr_pksw))
      M_pksw=log(abs(L_pksw))
      Wn1_pksw = L_pksw - M_pksw + (M_pksw/L_pksw) + &
                 M_pksw*(M_pksw-2.0d0)/(2.0d0*L_pksw*L_pksw)+&
                 M_pksw*(6.0d0-9.0d0*M_pksw+2.0d0*M_pksw*M_pksw)/(6.0d0*L_pksw*L_pksw*L_pksw)
      if (abs(nDr_pksw) .ge. 0.28796090d0) then
         plw=-sqrt(2.0d0*(exp(1.0d0)*nDr_pksw+1.0d0))
         Wn1_pksw=-1.0d0+plw-(1.0d0/3.0d0)*plw*plw+(11.0d0/72.0d0)*plw*plw*plw
      endif
     v_pksw = dsqrt(-1.0d0*vs_pksw*vs_pksw*Wn1_pksw)
   endif

     v_pksw = v_pksw*1.0d5/unit_velocity  ! Km/s -> normalized velocity

  end subroutine

end module mod_usr
