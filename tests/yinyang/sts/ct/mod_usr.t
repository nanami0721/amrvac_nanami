module mod_usr
  use mod_mhd
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_eos, only: eos
  use mod_functions_bfield, only: get_divb
  use mod_mhd_phys, only: tc_fl
  use mod_thermal_conduction, only: get_tc_dt_mhd
  use mod_physics, only: phys_to_conserved
  use mod_yinyang, only: yy_basis
  implicit none
  private
  public :: usr_init

  double precision, parameter :: direction(3)=[1.d0,0.7d0,-1.d0]/sqrt(2.49d0)
  double precision :: test_dt=1.d-4, max_edge=0.d0
  integer :: refine_start=-1, coarsen_start=-1, stage_calls=0

contains

  subroutine usr_init()
    integer :: n
    namelist /ct_sts_test/ test_dt,refine_start,coarsen_start

    do n=1,size(par_files)
      open(unitpar,file=trim(par_files(n)),status='old')
      read(unitpar,ct_sts_test,end=10)
10    close(unitpar)
    end do
    unit_length=1.d9
    unit_temperature=1.d6
    unit_numberdensity=1.d9
    call set_coordinate_system('yinyang')
    usr_init_one_grid=>initial
    usr_init_vector_potential=>potential
    usr_refine_grid=>refine_one_side
    usr_process_global=>steps
    usr_ct_stage=>inspect_ct_stage
    usr_get_dt=>limit_dt
    call mhd_activate()
  end subroutine

  subroutine initial(ixI^L,ixO^L,w,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    double precision :: gas_constant(ixI^S),frame(3,3),projection,r
    integer :: i,j,k

    w(ixO^S,:)=0.d0
    w(ixO^S,rho_)=1.d0
    call eos%get_Rfactor(w,x,ixI^L,ixO^L,gas_constant)
    do k=ixOmin3,ixOmax3
      do j=ixOmin2,ixOmax2
        call yy_basis(x(ixOmin1,j,k,2),x(ixOmin1,j,k,3),yy_patch,frame)
        projection=dot_product(direction,frame(:,1))
        do i=ixOmin1,ixOmax1
          r=x(i,j,k,1)
          w(i,j,k,p_)=gas_constant(i,j,k)*(1.d0+0.1d0*sin(dpi*(r-1.d0))**2*exp(-8.d0*projection**2))
        end do
      end do
    end do
    call b_from_vector_potential(block%ixGs^L,ixI^L,ixO^L,block%ws,x)
    call mhd_face_to_center(ixO^L,block)
    call phys_to_conserved(ixI^L,ixO^L,w,x)
  end subroutine

  subroutine potential(ixI^L,ixO^L,x,a,idir)
    integer,intent(in) :: ixI^L,ixO^L,idir
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(out) :: a(ixI^S)
    double precision :: frame(3,3),r(3),cart(3)
    integer :: ix^D

    {do ix^DB=ixOmin^DB,ixOmax^DB\}
      call yy_basis(x(ix^D,2),x(ix^D,3),yy_patch,frame)
      r=x(ix^D,1)*frame(:,1)
      ! A = B cross r / 2 gives a constant Cartesian B before discretization.
      cart=0.015d0*[direction(2)*r(3)-direction(3)*r(2), &
        direction(3)*r(1)-direction(1)*r(3),direction(1)*r(2)-direction(2)*r(1)]
      a(ix^D)=dot_product(cart,frame(:,idir))
    {end do\}
  end subroutine

  subroutine refine_one_side(igrid,level,ixI^L,ixO^L,qt,w,x,refine,coarsen)
    integer,intent(in) :: igrid,level,ixI^L,ixO^L
    double precision,intent(in) :: qt,w(ixI^S,nw),x(ixI^S,ndim)
    integer,intent(inout) :: refine,coarsen

    refine=-1
    coarsen=-1
    if(coarsen_start>=0.and.it>=coarsen_start) then
      if(level>1) coarsen=1
      return
    end if
    if(refine_start<0.or.it<refine_start) return
    if(yy_patch/=0.or.level/=1.or.node(pig2_,igrid)/=1) return
    if(rnode(rpxmin3_,igrid)<=0.015d0.and.rnode(rpxmax3_,igrid)>0.015d0) refine=1
  end subroutine

  subroutine limit_dt(w,ixI^L,ixO^L,dtnew,dx^D,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: dx^D,x(ixI^S,ndim),w(ixI^S,nw)
    double precision,intent(inout) :: dtnew

    dtnew=min(dtnew,test_dt)
  end subroutine

  subroutine inspect_ct_stage(qt,qdt,sct,s,fluxes)
    double precision,intent(in) :: qt,qdt
    type(state),intent(in) :: sct(max_blocks),s(max_blocks)
    type(ct_stage_flux),intent(inout) :: fluxes(:)
    integer :: n,g

    stage_calls=stage_calls+1
    do n=1,igridstail_active
      g=igrids_active(n)
      if(.not.all(ieee_is_finite(fluxes(g)%edge))) call mpistop('nonfinite CT edge integral')
      max_edge=max(max_edge,maxval(abs(fluxes(g)%edge)))
    end do
  end subroutine

  subroutine steps(iit,qt)
    integer,intent(in) :: iit
    double precision,intent(in) :: qt
    double precision :: local_limit(2),limits(2),divb(ixG^T),local_max(2),maxima(2)
    integer :: local_counts(2),counts(2),n,g,patch,stage_min,stage_max

    if(.not.time_advance) return
    local_limit=huge(1.d0)
    local_counts=0
    local_max=[0.d0,max_edge]
    patch=yy_patch+1
    do n=1,igridstail_active
      g=igrids_active(n)
      block=>ps(g)
      call get_divb(block%w,ixG^LL,ixM^LL,divb)
      if(.not.all(ieee_is_finite(divb(ixM^T)))) call mpistop('nonfinite CT divergence')
      local_max(1)=max(local_max(1),maxval(abs(divb(ixM^T))))
      if(node(plevel_,g)>1) local_counts(patch)=local_counts(patch)+1
      if(.not.allocated(tc_fl)) cycle
      ^D&dxlevel(^D)=rnode(rpdx^D_,g);
      local_limit(patch)=min(local_limit(patch), &
        get_tc_dt_mhd(block%w,ixG^LL,ixM^LL,dxlevel(1),dxlevel(2),dxlevel(3),block%x,tc_fl))
    end do
    call MPI_ALLREDUCE(local_limit,limits,2,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierrmpi)
    call MPI_ALLREDUCE(local_counts,counts,2,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierrmpi)
    call MPI_ALLREDUCE(local_max,maxima,2,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierrmpi)
    call MPI_ALLREDUCE(stage_calls,stage_min,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,ierrmpi)
    call MPI_ALLREDUCE(stage_calls,stage_max,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierrmpi)
    if(yy_world_rank==0) then
      write(*,'(a,i0,4(1x,es24.16e3),4(1x,i0))') 'STS TEST ',iit,qt,dt,limits,counts,0,0
      write(*,'(a,i0,2(1x,es24.16e3),2(1x,i0))') 'CT STS ',iit,maxima,stage_min,stage_max
    end if
  end subroutine
end module
