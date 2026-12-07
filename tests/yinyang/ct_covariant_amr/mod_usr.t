module mod_usr
  use mod_mhd
  use mod_physics, only: phys_to_conserved
  use mod_yinyang, only: yy_basis,yy_ct_stage_plan,yy_prepare_ct_edges,yy_exchange_ct_edges
  implicit none
  private
  public :: usr_init
  logical :: matched=.false.,covariant=.true.
  ! Common physical sampling surface: lower theta, r=1.18..1.32,
  ! longitude=0.165..0.225 turns on each patch.
  double precision,parameter :: rmin=1.18d0,rmax=1.32d0,pmin=0.165d0,pmax=0.225d0
  double precision,parameter :: nodes(8)=[-.9602898564975363d0,-.7966664774136267d0, &
    -.5255324099163290d0,-.1834346424956498d0,.1834346424956498d0,.5255324099163290d0, &
     .7966664774136267d0,.9602898564975363d0]
  double precision,parameter :: gauss(8)=[.1012285362903763d0,.2223810344533745d0, &
    .3137066458778873d0,.3626837833783620d0,.3626837833783620d0,.3137066458778873d0, &
    .2223810344533745d0,.1012285362903763d0]
contains
  subroutine usr_init()
    integer :: n
    namelist /ct_edge_test/ matched,covariant
    do n=1,size(par_files)
      open(unitpar,file=trim(par_files(n)),status='old')
      read(unitpar,ct_edge_test,end=10)
10    close(unitpar)
    end do
    call set_coordinate_system('yinyang')
    call mhd_activate()
    usr_init_one_grid=>initial
    usr_refine_grid=>flags
    usr_before_main_loop=>measure
  end subroutine

  subroutine initial(ixI^L,ixO^L,w,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    w(ixO^S,:)=0.d0
    w(ixO^S,rho_)=1.d0
    w(ixO^S,p_)=1.d0
    call phys_to_conserved(ixI^L,ixO^L,w,x)
  end subroutine

  subroutine flags(g,level,ixI^L,ixO^L,qt,w,x,refine,coarsen)
    integer,intent(in) :: g,level,ixI^L,ixO^L
    double precision,intent(in) :: qt,x(ixI^S,ndim),w(ixI^S,nw)
    integer,intent(inout) :: refine,coarsen
    refine=-1;coarsen=-1
    if(level/=1) return
    ! The Yang strip spans the sampled support and ends in the patch
    ! interior, creating coincident coarse and fine seam radial edges.
    if(matched.or.yy_patch/=1.or.node(pig1_,g)/=1) return
    if(rnode(rpxmin2_,g)>0.15d0*2.d0*dpi) return
    if(rnode(rpxmax3_,g)<=0.131d0*2.d0*dpi) return
    refine=1
  end subroutine

  subroutine native_edge(s,index,c,center,width)
    type(state),intent(in) :: s
    integer,intent(in) :: index(3),c
    double precision,intent(out) :: center(3),width
    double precision :: offset(3)
    integer :: i,j,k
    i=index(1);j=index(2);k=index(3)
    offset=half;offset(c)=zero
    center=s%x(i,j,k,:)+offset*s%dx(i,j,k,:)
    width=s%dx(i,j,k,c)
  end subroutine

  double precision function integral(center,width,c) result(value)
    double precision,intent(in) :: center(3),width
    integer,intent(in) :: c
    double precision :: at(3),frame(3,3),pos(3),e(3),x,y,z,length
    integer :: n
    value=zero
    do n=1,size(nodes)
      at=center;at(c)=at(c)+half*width*nodes(n)
      call yy_basis(at(2),at(3),yy_patch,frame)
      pos=at(1)*frame(:,1)
      x=pos(1);y=pos(2);z=pos(3)
      e=[0.2d0*y*y+0.1d0*z*x,-0.3d0*z*z+0.15d0*x*y,0.4d0*x*x-0.12d0*y*z]
      length=one
      if(c>=2) length=at(1)
      if(c==3) length=length*sin(at(2))
      value=value+half*width*gauss(n)*length*dot_product(e,frame(:,c))
    end do
  end function

  subroutine measure()
    use mod_yinyang, only: yy_ct_edge_is_owner
    type(ct_stage_flux),allocatable :: fluxes(:)
    type(yy_ct_stage_plan),allocatable :: plans(:)
    integer,allocatable :: receivers(:,:)
    integer :: n,g,c,i,j,k,lo(3),hi(3),l,u,pass,num,bn(3),nn(3),origin(3),site(3),bounds(2)
    double precision :: center(3),width,value
    character(len=64) :: name
    allocate(fluxes(max_blocks),plans(refine_max_level))
    hi=[ixMhi1,ixMhi2,ixMhi3]
    bn=[block_nx1,block_nx2,block_nx3]
    do n=1,igridstail
      g=igrids(n)
      allocate(fluxes(g)%edge(ixG^T,3),source=zero)
      do c=1,3
        lo=[ixMlo1,ixMlo2,ixMlo3]-1;lo(c)=lo(c)+1
        do k=lo(3),hi(3)
          do j=lo(2),hi(2)
            do i=lo(1),hi(1)
              call native_edge(ps(g),[i,j,k],c,center,width)
              fluxes(g)%edge(i,j,k,c)=integral(center,width,c)
            end do
          end do
        end do
      end do
    end do
    do l=1,refine_max_level
      nn=bn*[ng1(l),ng2(l),ng3(l)]
      do pass=1,2
        num=0
        do n=1,igridstail
          g=igrids(n)
          if(ps(g)%level/=l) cycle
          origin=([node(pig1_,g),node(pig2_,g),node(pig3_,g)]-1)*bn
          ! The lower-theta seam is enough to cover the common comparison
          ! surface and also provides shared coarse and fine edge tests.
          if(origin(2)/=0) cycle
          j=ixMlo2-1
          do c=1,3,2
            lo=[ixMlo1,ixMlo2,ixMlo3]-1;lo(c)=lo(c)+1
            do k=lo(3),hi(3)
              do i=lo(1),hi(1)
                site=[i,j,k]
                if(.not.yy_ct_edge_is_owner(g,site,c)) cycle
                num=num+1
                if(pass==2) receivers(:,num)=[g,site,c]
              end do
            end do
          end do
        end do
        if(pass==1) allocate(receivers(5,num))
      end do
      call yy_prepare_ct_edges(plans(l),ps,receivers,level=l,covariant=covariant,radial_extrapolate=.true.)
      call yy_exchange_ct_edges(plans(l),fluxes,defer_write=.true.)
      deallocate(receivers)
    end do

    write(name,'(a,i0,a)') 'edges-rank-',yy_world_rank,'.txt'
    open(newunit=u,file=name,status='replace')
    write(u,'(2a)') '# patch level c ix iy iz donor_lo donor_hi ', &
      'r theta phi width transferred exact'
    do l=1,refine_max_level
      do n=1,size(plans(l)%receivers,2)
        g=plans(l)%receivers(1,n);site=plans(l)%receivers(2:4,n);c=plans(l)%receivers(5,n)
        origin=([node(pig1_,g),node(pig2_,g),node(pig3_,g)]-1)*bn
        call native_edge(ps(g),site,c,center,width)
        value=plans(l)%received(n)
        bounds=plans(l)%donor_level_range(:,n)
        write(u,'(8(i0,1x),6(es25.16,1x))') yy_patch,l,c,origin+site-[ixMlo1,ixMlo2,ixMlo3], &
          bounds,center,width,value,integral(center,width,c)
      end do
    end do
    close(u)
  end subroutine
end module
