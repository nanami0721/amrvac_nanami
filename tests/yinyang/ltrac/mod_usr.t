module mod_usr
  use mod_mhd
  use mod_thermal_conduction, only: get_tc_dt_mhd
  use mod_physics, only: phys_to_conserved
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: usr_init
contains
  subroutine usr_init()
    unit_length=1.d9
    unit_temperature=1.d6
    unit_numberdensity=1.d9
    call set_coordinate_system('yinyang')
    call mhd_activate()
    usr_refine_grid=>refine_after_step
    usr_init_one_grid=>initial
    usr_process_grid=>check_cutoff
  end subroutine

  subroutine initial(ixI^L,ixO^L,w,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    double precision :: rf(ixI^S)
    w(ixO^S,:)=0.d0
    w(ixO^S,rho_)=1.d0
    call eos%get_Rfactor(w,x,ixI^L,ixO^L,rf)
    w(ixO^S,p_)=rf(ixO^S)
    where(x(ixO^S,1)<1.5d0)
      w(ixO^S,p_)=0.04d0*rf(ixO^S)
      w(ixO^S,mag(1))=1.d-3
    end where
    call phys_to_conserved(ixI^L,ixO^L,w,x)
  end subroutine

  subroutine refine_after_step(igrid,level,ixI^L,ixO^L,qt,w,x,refine,coarsen)
    integer,intent(in) :: igrid,level,ixI^L,ixO^L
    double precision,intent(in) :: qt,w(ixI^S,nw),x(ixI^S,ndim)
    integer,intent(inout) :: refine,coarsen
    if(it<1.or.yy_patch/=0) return
    if(level==1.and.node(pig1_,igrid)==1.and.node(pig2_,igrid)==2.and.node(pig3_,igrid)==5) refine=1
    if(level==2) coarsen=-1
  end subroutine

  subroutine check_cutoff(igrid,level,ixI^L,ixO^L,qt,w,x)
    integer,intent(in) :: igrid,level,ixI^L,ixO^L
    double precision,intent(in) :: qt,x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    double precision :: expected,cutoff,r
    double precision :: gas(ixI^S),measured,analytic
    integer :: i,j,k
    if(.not.mhd_trac) return
    ! Independent radial stability limit in a cold block adjacent to the jump.
    ! These cells initially have rho=1 and Br=1e-3, and the wider cold-side
    ! cutoff sets the shortest Spitzer conduction timestep.
    if(mhd_thermal_conduction.and.it==0.and.level==1.and.x(ixOmax1,ixOmin2,ixOmin3,1)<1.5d0) then
      if(.not.tc_fl%tc_constant) then
        call eos%get_Rfactor(w,x,ixI^L,ixO^L,gas)
        analytic=minval(block%ds(ixO^S,1)**2*gas(ixO^S) / &
          ((eos%gamma-1.d0)*tc_fl%tc_k_para*block%wextra(ixO^S,iw_tcoff)**2.5d0))/3.d0
        ! The existing diffusivity bound normalizes Br with |B|+smalldouble
        ! and adds smalldouble to its inverse timescale.
        analytic=1.d0/((1.d-3/(1.d-3+smalldouble))**2/analytic+3.d0*smalldouble)
        measured=get_tc_dt_mhd(w,ixI^L,ixO^L,dxlevel(1),dxlevel(2),dxlevel(3),x,tc_fl)
        if(abs(measured/analytic-1.d0)>1.d-10) call mpistop('incorrect enhanced conductivity in STS timestep')
      end if
    end if
    do k=ixOmin3,ixOmax3
      do j=ixOmin2,ixOmax2
        do i=ixOmin1,ixOmax1
          cutoff=block%wextra(i,j,k,iw_tcoff)
          if(.not.ieee_is_finite(cutoff).or.cutoff<=0.d0) call mpistop('invalid LTRAC cutoff')
          if(it/=0.or.level/=1) cycle
          r=x(i,j,k,1)
          ! At the initial jump both cold radial cells touched by the
          ! three-point smoothing reach the global 0.2*T_peak ceiling.
          expected=0.04d0
          if(r>1.5d0-2.d0*dxlevel(1)) expected=0.2d0
          if(abs(cutoff-expected)>1.d-10) call mpistop('incorrect shell cutoff')
        end do
      end do
    end do
  end subroutine
end module
