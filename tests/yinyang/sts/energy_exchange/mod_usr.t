module mod_usr
  use, intrinsic :: iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_mhd
  use mod_eos, only: eos
  use mod_physics, only: phys_to_conserved,phys_e_to_ei
  use mod_ghostcells_update, only: getbc,bcphys,create_bc_mpi_datatype, &
    type_send_srl,type_recv_srl,type_send_r,type_recv_r,type_send_p,type_recv_p, &
    type_send_srl_f,type_recv_srl_f,type_send_r_f,type_recv_r_f,type_send_p_f,type_recv_p_f, &
    type_send_srl_p1,type_recv_srl_p1,type_send_r_p1,type_recv_r_p1,type_send_p_p1,type_recv_p_p1
  implicit none
  private
  public :: usr_init

contains

  subroutine usr_init()
    call set_coordinate_system('yinyang')
    call mhd_activate()
    usr_init_one_grid=>seed_state
    usr_refine_grid=>seed_refinement
    usr_before_main_loop=>check_exchange
  end subroutine

  pure function energy(position,patch,stage) result(value)
    integer,intent(in) :: patch,stage
    double precision,intent(in) :: position(:)
    double precision :: value
    value=2.d0+0.31d0*patch+0.19d0*stage+dot_product([0.23d0,-0.17d0,0.37d0],position)
  end function

  subroutine seed_state(ixI^L,ixO^L,w,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    integer :: i,j,k
    do k=ixOmin3,ixOmax3
      do j=ixOmin2,ixOmax2
        do i=ixOmin1,ixOmax1
          w(i,j,k,rho_)=1.d0+0.12d0*yy_patch+0.1d0*x(i,j,k,1)
          w(i,j,k,p_)=eos%gamma_minus_1*energy(x(i,j,k,:),yy_patch,0)
          w(i,j,k,mom(:))=[0.31d0,-0.17d0,0.29d0]+0.015d0*x(i,j,k,:)
          w(i,j,k,mag(:))=[0.37d0,0.19d0,-0.23d0]-0.01d0*x(i,j,k,:)
          w(i,j,k,psi_)=0.004d0*x(i,j,k,2)
        end do
      end do
    end do
    call phys_to_conserved(ixI^L,ixO^L,w,x)
  end subroutine

  subroutine seed_refinement(igrid,level,ixI^L,ixO^L,qt,w,x,refine,coarsen)
    integer,intent(in) :: igrid,level,ixI^L,ixO^L
    double precision,intent(in) :: qt,w(ixI^S,nw),x(ixI^S,ndim)
    integer,intent(inout) :: refine,coarsen
    double precision,parameter :: phi_anchor=0.015d0
    if(yy_patch/=0.or.level>=refine_max_level) return
    if(node(pig1_,igrid)/=1.or.node(pig2_,igrid)/=1) return
    if(rnode(rpxmin3_,igrid)<=phi_anchor.and.rnode(rpxmax3_,igrid)>phi_anchor) refine=1
  end subroutine

  subroutine check_exchange()
    integer :: n,g,l,factor,lo(3),hi(3),width(3),bn(3),high,stage
    ! Counts track sibling cells, seam cells, coarse/same/fine seam donors,
    ! frozen radial cells, and the subset that also belongs to the angular seam.
    integer :: counts(7),total(7)
    integer,allocatable :: owned(:,:,:,:),map(:,:,:,:)
    double precision :: error,max_error
    double precision,allocatable :: saved(:,:,:,:,:),before(:,:,:,:,:)
    logical :: saved_prolong,saved_coarsen

    bn=[block_nx1,block_nx2,block_nx3]
    call MPI_ALLREDUCE(levmax,high,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierrmpi)
    if(high/=refine_max_level) call mpistop('STS energy test: missing requested AMR level')
    width=[ng1(high),ng2(high),ng3(high)]
    allocate(owned(width(1),width(2),width(3),0:1),map(width(1),width(2),width(3),0:1))
    allocate(saved(ixG^T,nw,igridstail),before(ixG^T,nw,igridstail))
    owned=0
    do n=1,igridstail
      g=igrids(n)
      block=>ps(g)
      call seed_state(ixG^LL,ixM^LL,ps(g)%w,ps(g)%x)
      l=node(plevel_,g)
      factor=2**(high-l)
      lo=([node(pig1_,g),node(pig2_,g),node(pig3_,g)]-1)*factor+1
      hi=lo+factor-1
      owned(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3),yy_patch)=l
    end do
    call MPI_ALLREDUCE(owned,map,size(map),MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierrmpi)
    if(minval(map)==0) call mpistop('STS energy test: missing leaf in reference map')
    call getbc(global_time,0.d0,ps,iwstart,nwgc)
    do n=1,igridstail
      g=igrids(n)
      block=>ps(g)
      saved(:,:,:,:,n)=ps(g)%w
      call phys_e_to_ei(ixG^LL,ixG^LL,ps(g)%w,ps(g)%x)
      if(minval(saved(ixM^T,e_,n)-ps(g)%w(ixM^T,e_))<0.1d0) &
        call mpistop('STS energy test: weak mechanical energy contribution')
    end do

    ! Mirror STS while its energy slot holds internal energy.
    saved_prolong=prolongprimitive
    saved_coarsen=coarsenprimitive
    prolongprimitive=.false.
    coarsenprimitive=.false.
    bcphys=.false.
    type_send_srl=>type_send_srl_p1
    type_recv_srl=>type_recv_srl_p1
    type_send_r=>type_send_r_p1
    type_recv_r=>type_recv_r_p1
    type_send_p=>type_send_p_p1
    type_recv_p=>type_recv_p_p1
    call create_bc_mpi_datatype(e_,1)
    do stage=1,2
      do n=1,igridstail
        g=igrids(n)
        call prepare_stage(g,stage)
        before(:,:,:,:,n)=ps(g)%w
      end do
      call getbc(global_time,0.d0,ps,e_,1,yy_sts_energy=.true.)
      counts=0
      error=0.d0
      do n=1,igridstail
        call compare_block(igrids(n),high,map,stage,before(:,:,:,:,n),counts,error)
      end do
      call MPI_ALLREDUCE(counts,total,size(total),MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierrmpi)
      call MPI_ALLREDUCE(error,max_error,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierrmpi)
      if(yy_world_rank==0) write(*,'(a,9(1x,i0),1x,es13.5)') 'STS ENERGY',stage,high,total,max_error
      if(any(total([1,2,4,6,7])==0).or.max_error>2.d-12) call mpistop('STS energy test: ghost comparison failed')
      if(high>1.and.any(total([3,5])==0)) call mpistop('STS energy test: missing mixed-level donor coverage')
    end do
    type_send_srl=>type_send_srl_f
    type_recv_srl=>type_recv_srl_f
    type_send_r=>type_send_r_f
    type_recv_r=>type_recv_r_f
    type_send_p=>type_send_p_f
    type_recv_p=>type_recv_p_f
    bcphys=.true.
    prolongprimitive=saved_prolong
    coarsenprimitive=saved_coarsen
    do n=1,igridstail
      ps(igrids(n))%w=saved(:,:,:,:,n)
    end do
  end subroutine

  subroutine prepare_stage(g,stage)
    integer,intent(in) :: g,stage
    integer :: l,nn(3),root(3),i,j,k,cell(3)
    l=node(plevel_,g)
    nn=[ng1(l)*block_nx1,ng2(l)*block_nx2,ng3(l)*block_nx3]
    root=([node(pig1_,g),node(pig2_,g),node(pig3_,g)]-1)*[block_nx1,block_nx2,block_nx3]
    do k=ixGlo3,ixGhi3
      do j=ixGlo2,ixGhi2
        do i=ixGlo1,ixGhi1
          cell=root+[i-ixMlo1,j-ixMlo2,k-ixMlo3]
          if(cell(1)<0.or.cell(1)>=nn(1)) cycle
          if(any(cell(2:3)<0).or.any(cell(2:3)>=nn(2:3))) then
            ps(g)%w(i,j,k,e_)=-9.d0
          else if(i>=ixMlo1.and.i<=ixMhi1.and.j>=ixMlo2.and.j<=ixMhi2.and.k>=ixMlo3.and.k<=ixMhi3) then
            ps(g)%w(i,j,k,e_)=ps(g)%w(i,j,k,e_)+0.19d0
          end if
        end do
      end do
    end do
  end subroutine

  subroutine compare_block(g,high,map,stage,before,counts,error)
    integer,intent(in) :: g,high,map(:,:,:,0:),stage
    double precision,intent(in) :: before(ixG^T,nw)
    integer,intent(inout) :: counts(:)
    double precision,intent(inout) :: error
    integer :: l,nn(3),root(3),bn(3),i,j,k,iw,cell(3),bn_site(3),factor,base(2),a,b,site(3),donor
    double precision :: h(3),lower(3),theta,phi,other(3),frac(2),expected,wgt,actual
    logical :: radial_wall,angular_wall,active

    l=node(plevel_,g)
    bn=[block_nx1,block_nx2,block_nx3]
    nn=[ng1(l),ng2(l),ng3(l)]*bn
    root=([node(pig1_,g),node(pig2_,g),node(pig3_,g)]-1)*bn
    factor=2**(high-l)
    lower=[xprobmin1,xprobmin2,xprobmin3]
    h=([xprobmax1,xprobmax2,xprobmax3]-lower)/nn
    do iw=1,nw
      if(iw==e_) cycle
      if(any(transfer(ps(g)%w(:,:,:,iw),0_int64,size(before(:,:,:,iw)))/= &
        transfer(before(:,:,:,iw),0_int64,size(before(:,:,:,iw))))) call mpistop('STS energy test: non-energy field changed')
    end do
    do k=ixGlo3,ixGhi3
      do j=ixGlo2,ixGhi2
        cell(2:3)=root(2:3)+[j-ixMlo2,k-ixMlo3]
        angular_wall=any(cell(2:3)<0).or.any(cell(2:3)>=nn(2:3))
        if(angular_wall) then
          theta=ps(g)%x(ixMlo1,j,k,2)
          phi=ps(g)%x(ixMlo1,j,k,3)
          other=[-sin(theta)*cos(phi),cos(theta),sin(theta)*sin(phi)]
          frac=([acos(other(3)),atan2(other(2),other(1))]-lower(2:3))/h(2:3)-0.5d0
          base=floor(frac)
          frac=frac-base
          if(any(base<0).or.any(base+1>=nn(2:3))) call mpistop('STS energy test: stencil outside donor patch')
        end if
        do i=ixGlo1,ixGhi1
          cell(1)=root(1)+i-ixMlo1
          radial_wall=cell(1)<0.or.cell(1)>=nn(1)
          active=i>=ixMlo1.and.i<=ixMhi1.and.j>=ixMlo2.and.j<=ixMhi2.and.k>=ixMlo3.and.k<=ixMhi3
          actual=ps(g)%w(i,j,k,e_)
          if(.not.ieee_is_finite(actual)) call mpistop('STS energy test: nonfinite energy')
          if(active.or.radial_wall) then
            if(transfer(actual,0_int64)/=transfer(before(i,j,k,e_),0_int64)) &
              call mpistop('STS energy test: active or frozen radial energy changed')
            if(radial_wall) counts(6)=counts(6)+1
            if(radial_wall.and.angular_wall) counts(7)=counts(7)+1
          else if(angular_wall) then
            expected=0.d0
            do b=0,1
              do a=0,1
                site=[cell(1),base(1)+a,base(2)+b]
                bn_site=(site*factor)/bn+1
                donor=map(bn_site(1),bn_site(2),bn_site(3),1-yy_patch)
                if(abs(donor-l)>1) call mpistop('STS energy test: stencil violates 2:1')
                wgt=merge(frac(1),1.d0-frac(1),a==1)*merge(frac(2),1.d0-frac(2),b==1)
                expected=expected+wgt*expected_donor(lower,h,site,1-yy_patch,stage,donor>l)
                counts(donor-l+4)=counts(donor-l+4)+1
              end do
            end do
            counts(2)=counts(2)+1
            error=max(error,abs(expected-actual))
          else
            ! For same-level intra-patch neighbors the ghost is an exact copy of a native center.
            bn_site=(cell*factor)/bn+1
            if(map(bn_site(1),bn_site(2),bn_site(3),yy_patch)==l) then
              expected=energy(lower+h*(cell+0.5d0),yy_patch,stage)
              counts(1)=counts(1)+1
              error=max(error,abs(expected-actual))
            end if
          end if
        end do
      end do
    end do
  end subroutine

  pure function expected_donor(lower,h,cell,patch,stage,finer) result(value)
    double precision,intent(in) :: lower(3),h(3)
    integer,intent(in) :: cell(3),patch,stage
    logical,intent(in) :: finer
    double precision :: value,rlo,rhi,theta,dv,volume,site(3)
    integer :: a,b,c
    ! An affine profile is exact under limited linear reconstruction.
    if(.not.finer) then
      value=energy(lower+h*(cell+0.5d0),patch,stage)
      return
    end if
    ! Integrate each of the eight native child cell volumes in spherical coordinates.
    volume=0.d0
    value=0.d0
    do c=0,1
      do b=0,1
        do a=0,1
          site=lower+h*(cell+0.5d0*[a,b,c])
          rlo=site(1)
          rhi=rlo+0.5d0*h(1)
          theta=site(2)
          dv=(rhi**3-rlo**3)*(cos(theta)-cos(theta+0.5d0*h(2)))
          value=value+dv*energy(site+0.25d0*h,patch,stage)
          volume=volume+dv
        end do
      end do
    end do
    value=value/volume
  end function

end module mod_usr
