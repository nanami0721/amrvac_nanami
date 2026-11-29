module mod_usr
  use mod_mhd
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_eos, only: eos
  use mod_mhd_phys, only: tc_fl
  use mod_thermal_conduction, only: get_tc_dt_mhd
  use mod_physics, only: phys_to_conserved
  use mod_yinyang, only: yy_basis
  implicit none
  private
  public :: usr_init

  logical :: native=.false., radial=.false., isothermal=.false., transition=.false.
  double precision :: test_dt=1.d-4
  integer :: refine_start=-1, coarsen_start=-1

contains

  subroutine usr_init()
    integer :: n
    namelist /sts_test/ native,radial,isothermal,transition,test_dt,refine_start,coarsen_start

    do n=1,size(par_files)
      open(unitpar,file=trim(par_files(n)),status='old')
      read(unitpar,sts_test,end=10)
10    close(unitpar)
    end do
    unit_length=1.d9
    unit_temperature=1.d6
    unit_numberdensity=1.d9
    if(native) then
      call set_coordinate_system('spherical')
    else
      call set_coordinate_system('yinyang')
    end if
    usr_init_one_grid=>initial
    usr_refine_grid=>refine_one_side
    usr_process_global=>steps
    usr_get_dt=>limit_dt
    call mhd_activate()
  end subroutine

  subroutine initial(ixI^L,ixO^L,w,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    double precision :: gas_constant(ixI^S),frame(3,3),direction(3),field(3)
    double precision :: r,temp,radial_shape,projection
    integer :: i,j,k

    direction=[1.d0,0.7d0,-1.d0]/sqrt(2.49d0)
    w(ixO^S,:)=0.d0
    w(ixO^S,rho_)=1.d0
    call eos%get_Rfactor(w,x,ixI^L,ixO^L,gas_constant)
    do k=ixOmin3,ixOmax3
      do j=ixOmin2,ixOmax2
        field=0.d0
        projection=0.d0
        if(.not.radial) then
          call yy_basis(x(ixOmin1,j,k,2),x(ixOmin1,j,k,3),yy_patch,frame)
          field=1.d-5*matmul(transpose(frame),direction)
          projection=dot_product(direction,frame(:,1))
        end if
        do i=ixOmin1,ixOmax1
          r=x(i,j,k,1)
          radial_shape=sin(dpi*(r-1.d0))**2
          temp=1.d0
          if(.not.isothermal) then
            if(radial) then
              temp=temp+0.1d0*radial_shape
            else
              temp=temp+0.1d0*radial_shape*exp(-8.d0*projection**2)
            end if
          end if
          if(transition) temp=0.04d0+0.48d0*(1.d0+tanh((r-1.48d0-0.18d0*projection)/0.025d0))
          w(i,j,k,p_)=gas_constant(i,j,k)*temp
          w(i,j,k,mag(:))=field
          if(radial) w(i,j,k,mag(1))=1.d-5/r**2
        end do
      end do
    end do
    call phys_to_conserved(ixI^L,ixO^L,w,x)
  end subroutine

  subroutine refine_one_side(igrid,level,ixI^L,ixO^L,qt,w,x,refine,coarsen)
    integer,intent(in) :: igrid,level,ixI^L,ixO^L
    double precision,intent(in) :: qt,w(ixI^S,nw),x(ixI^S,ndim)
    integer,intent(inout) :: refine,coarsen

    if(coarsen_start>=0.and.it>=coarsen_start) then
      if(level>1) coarsen=1
      return
    end if
    if(refine_start<0.or.it<refine_start) return
    if(level>1) coarsen=-1
    if(yy_patch/=0.or.level/=1) return
    if(node(pig2_,igrid)/=1) return
    if(rnode(rpxmin3_,igrid)<=0.d0.and.rnode(rpxmax3_,igrid)>0.d0) refine=1
  end subroutine
  ! Keep the normal CFL path active to initialize GLM wave speeds.
  subroutine limit_dt(w,ixI^L,ixO^L,dtnew,dx^D,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: dx^D,x(ixI^S,ndim),w(ixI^S,nw)
    double precision,intent(inout) :: dtnew

    dtnew=min(dtnew,test_dt)
  end subroutine

  ! Measure each patch's explicit limit before any split source is applied.
  ! The runner uses the two independent limits to check the global schedule.
  subroutine steps(iit,qt)
    integer,intent(in) :: iit
    double precision,intent(in) :: qt
    double precision :: local_limit(2),limits(2),temperature(ixG^T)
    integer :: local_counts(4),counts(4),n,g,patch

    if(.not.time_advance) return
    local_limit=huge(1.d0)
    local_counts=0
    patch=1
    if(yinyang_enabled) patch=yy_patch+1
    do n=1,igridstail_active
      g=igrids_active(n)
      block=>ps(g)
      if(node(plevel_,g)>1) local_counts(patch)=local_counts(patch)+1
      if(.not.allocated(tc_fl)) cycle
      ^D&dxlevel(^D)=rnode(rpdx^D_,g);
      local_limit(patch)=min(local_limit(patch), &
        get_tc_dt_mhd(block%w,ixG^LL,ixM^LL,dxlevel(1),dxlevel(2),dxlevel(3),block%x,tc_fl))
      if(.not.mhd_trac) cycle
      if(.not.all(ieee_is_finite(block%wextra(ixM^T,iw_tcoff)))) call mpistop('nonfinite LTRAC cutoff')
      if(minval(block%wextra(ixM^T,iw_tcoff))<=0.d0) call mpistop('nonpositive LTRAC cutoff')
      call tc_fl%get_temperature_from_conserved(block%w,block%x,ixG^LL,ixM^LL,temperature)
      local_counts(patch+2)=local_counts(patch+2)+ &
        count(block%wextra(ixM^T,iw_tcoff)>temperature(ixM^T)*(1.d0+1.d-8))
    end do
    call MPI_ALLREDUCE(local_limit,limits,2,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierrmpi)
    call MPI_ALLREDUCE(local_counts,counts,4,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierrmpi)
    if((yinyang_enabled.and.yy_world_rank==0).or.(.not.yinyang_enabled.and.mype==0)) &
      write(*,'(a,i0,4(1x,es24.16e3),4(1x,i0))') 'STS TEST ',iit,qt,dt,limits,counts
  end subroutine

end module
