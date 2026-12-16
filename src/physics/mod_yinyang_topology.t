! Offline, single-node Yin-Yang tracing. The field lives in a single MPI
! shared window, indexed by the globally replicated native leaf directory.
module mod_yinyang_topology
  use, intrinsic :: iso_c_binding, only: c_ptr,c_f_pointer
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_global_parameters
  use mod_comm_lib, only: mpistop
  {^IFTHREED
  use mod_yinyang_glm_amr, only: leaf_directory,build_directory,domain_cells,find_leaf,radial_edge, &
    key_rank,key_level,key_grid,yy_basis=>yy_glm_basis
  use mod_trace_field, only: trace_status_invalid_input,trace_status_boundary,trace_status_weak_field, &
    trace_status_max_steps,trace_status_bad_face_limit_sample,trace_status_seed_outside,trace_make_perp_basis, &
    trace_spherical_radial_q_face_pair_admitted,trace_spherical_q_from_endpoint_matrices
  }
  implicit none
  private
  {^IFTHREED
  public :: yy_topo_init,yy_topo_close,yy_topo_trace,yy_options,yy_names,yy_cols
  public :: yy_topo_results_open,yy_topo_results_sync,yy_topo_results_close
  type yy_options
    logical :: rk45,twist,tangent,fast
    integer :: steps
    character(32) :: control
    double precision :: factor,cap,floor,frac,domain,atol,rtol,ttol,tfloor,safety,shrink,grow,bmin,blend
  end type
  type(yy_options),save :: opt
  type(leaf_directory),save :: dir
  integer,save :: win,shm,bn(3),nbase(3),result_win
  integer(kind=8),save :: refined_lines,corrected_same_face
  double precision,save :: lower(3),upper(3),hmin,root_inv_dr
  double precision,save :: angular_dx(2),angular_inv_dx(2),inv_blend_dx(2),angular_mid(2),cos_bound(2),phi_slope(2)
  logical,save :: uniform_r,direct_phi
  integer,allocatable,save :: root_leaf(:,:,:,:),base_block(:,:),base_cell(:,:)
  double precision,allocatable,save :: root_r(:),root_dr_inv(:)
  double precision,pointer,contiguous,save :: field(:,:,:,:,:)
  type diagnostic
    double precision :: h,delta,div,weight
    integer :: level
  end type
  type tip
    double precision :: x(3),b(3),t(3,2),length,twist,overlap,delta,div
    integer :: status,face,steps,crossings,level
    double precision :: cell_arclength,min_incidence
  end type
  integer,parameter :: yy_cols=44
  character(32),parameter :: yy_names(yy_cols)=[character(32) :: &
    'seed_r','seed_theta','seed_phi','length_total','twist_total','logQ','logQperp', &
    'valid','valid_twist','valid_Q','valid_Qperp','status_Q','status_Qperp', &
    'face_backward','face_forward','status_backward','status_forward','connection_type_spherical', &
    'nstep_backward','nstep_forward','length_backward','length_forward','twist_backward','twist_forward', &
    'r_b','theta_b','phi_b','r_f','theta_f','phi_f','Br_seed','crossings','overlap_length', &
    'max_patch_delta','max_divB_scaled','max_level','Bx_b','By_b','Bz_b','Bx_f','By_f','Bz_f','q','qperp']
  }
contains
  {^IFTHREED
  subroutine yy_topo_init(settings)
    type(yy_options),intent(in) :: settings
    type(c_ptr) :: addr
    integer(kind=MPI_ADDRESS_KIND) :: bytes
    integer :: p,n,disp,l,i,j,k,g,ix(3),off(3),base(3),a,b,c,cell(3),s,patch
    double precision :: h,u(3),v(3),w(3),f(3),sumB(3),sample(3)
    integer :: neighbor,idx(3),lo(3),centres_win
    double precision :: budget
    double precision,pointer,contiguous :: centres(:,:,:,:,:)
    logical :: fixed_split
    opt=settings
    refined_lines=0
    corrected_same_face=0
    if(.not.allocated(iw_mag)) call mpistop('Yin-Yang topology requires magnetic variables')
    if(size(iw_mag)/=3) call mpistop('Yin-Yang topology requires 3D3V')
    call MPI_Comm_split_type(MPI_COMM_WORLD,MPI_COMM_TYPE_SHARED,yy_world_rank,MPI_INFO_NULL,shm,ierrmpi)
    call MPI_Comm_size(shm,p,ierrmpi)
    if(p/=yy_world_size) call mpistop('Yin-Yang topology requires one shared-memory node')
    call build_directory(dir)
    n=size(dir%leaf,2)
    bn=[block_nx1,block_nx2,block_nx3]
    nbase=[domain_nx1,domain_nx2,domain_nx3]
    lower=[xprobmin1,xprobmin2,xprobmin3]
    upper=[xprobmax1,xprobmax2,xprobmax3]
    if(lower(2)>=dpi/4.or.upper(2)<=3*dpi/4.or.lower(3)>=-3*dpi/4.or.upper(3)<=3*dpi/4) &
      call mpistop('Yin-Yang topology requires positive overlap around both nominal patches')
    angular_dx=(upper(2:3)-lower(2:3))/nbase(2:3)
    angular_inv_dx=one/angular_dx
    inv_blend_dx=angular_inv_dx/opt%blend
    angular_mid=half*(upper(2:3)+lower(2:3))
    cos_bound=cos([lower(2),upper(2)])
    direct_phi=lower(3)>=-dpi.and.upper(3)<=dpi
    if(direct_phi) phi_slope=tan([dpi-upper(3),dpi+lower(3)])
    uniform_r=stretch_type(1)/=stretch_uni.and.stretch_type(1)/=stretch_symm
    root_inv_dr=one/dx(1,1)
    off=nbase/bn
    allocate(root_leaf(off(1),off(2),off(3),0:1))
    root_leaf=0
    do p=1,n
      if(dir%leaf(key_level,p)/=1) cycle
      ix=dir%leaf(2:4,p)
      patch=dir%leaf(key_rank,p)/(yy_world_size/2)
      root_leaf(ix(1),ix(2),ix(3),patch)=p
    end do
    allocate(base_block(0:maxval(nbase)-1,3),base_cell(0:maxval(nbase)-1,3))
    do j=1,3
      do i=0,nbase(j)-1
        base_block(i,j)=i/bn(j)+1
        base_cell(i,j)=mod(i,bn(j))+1
      end do
    end do
    allocate(root_r(0:nbase(1)),root_dr_inv(0:nbase(1)-1))
    do i=0,nbase(1)
      root_r(i)=radial_edge(1,int(i,8))
    end do
    root_dr_inv=one/(root_r(1:)-root_r(:nbase(1)-1))
    bytes=24_8*product(int(bn+1,8))*n
    if(yy_world_rank==0) write(*,*) 'YY topology leaves, shared bytes',n,bytes
    if(yy_world_rank/=0) bytes=0
    call MPI_Win_allocate_shared(bytes,8,MPI_INFO_NULL,shm,addr,win,ierrmpi)
    call MPI_Win_shared_query(win,0,bytes,disp,addr,ierrmpi)
    call c_f_pointer(addr,field,[3,bn+1,n])
    call MPI_Win_lock_all(0,win,ierrmpi)
    ! Fixed CT restarts may not refresh the frozen B1 halo. Read the
    ! adjacent active cell instead. Never modify the live solver state.
    fixed_split=mhd_b1_split.and.dir%deepest==1
    if(fixed_split) then
      bytes=24_8*product(int(bn,8))*n
      if(yy_world_rank/=0) bytes=0
      call MPI_Win_allocate_shared(bytes,8,MPI_INFO_NULL,shm,addr,centres_win,ierrmpi)
      call MPI_Win_shared_query(centres_win,0,bytes,disp,addr,ierrmpi)
      call c_f_pointer(addr,centres,[3,bn,n])
      call MPI_Win_lock_all(0,centres_win,ierrmpi)
      do p=1,n
        if(dir%leaf(key_rank,p)/=yy_world_rank) cycle
        g=dir%leaf(key_grid,p)
        do k=1,bn(3)
          do j=1,bn(2)
            do i=1,bn(1)
              cell=[ixMlo1,ixMlo2,ixMlo3]+[i,j,k]-1
              centres(:,i,j,k,p)=ps(g)%w(cell(1),cell(2),cell(3),iw_mag(1:3)) &
                +ps(g)%B0(cell(1),cell(2),cell(3),1:3,0)
            end do
          end do
        end do
      end do
      call publish(centres_win)
    end if
    h=huge(one)
    ! Reconstruct the physical spherical components at vertices. Interpolate
    ! from active centres and internal halos, using one-sided linear limits
    ! at radial and angular domain faces (no synthetic wall ghost field).
    do p=1,n
      if(dir%leaf(key_rank,p)/=yy_world_rank) cycle
      g=dir%leaf(key_grid,p)
      l=dir%leaf(key_level,p)
      off=(dir%leaf(2:4,p)-1)*bn
      do k=0,bn(3)
        do j=0,bn(2)
          do i=0,bn(1)
            ix=[i,j,k]
            base=ix-1
            where(off+ix==0) base=0
            where(off+ix==domain_cells(l)) base=bn-2
            base=base+[ixMlo1,ixMlo2,ixMlo3]
            cell=ix+[ixMlo1,ixMlo2,ixMlo3]
            v=ps(g)%x(cell(1),cell(2),cell(3),:)-half*ps(g)%dx(cell(1),cell(2),cell(3),:)
            u=ps(g)%x(base(1),base(2),base(3),:)
            w=ps(g)%x(base(1)+1,base(2)+1,base(3)+1,:)
            f=(v-u)/(w-u)
            if(i<bn(1).and.j<bn(2).and.k<bn(3)) then
              w=ps(g)%dx(cell(1),cell(2),cell(3),:)
              h=min(h,w(1),v(1)*w(2),v(1)*sin(v(2))*w(3))
            end if
            sumB=zero
            do c=0,1
              do b=0,1
                do a=0,1
                  cell=base+[a,b,c]
                  if(fixed_split) then
                    lo=cell-[ixMlo1,ixMlo2,ixMlo3]+1
                    neighbor=p
                    if(any(lo<1.or.lo>bn)) then
                      idx=off+lo-1
                      neighbor=find_leaf(dir,1,idx/bn+1,yy_patch)
                      if(neighbor==0) call mpistop('Missing fixed topology neighbor')
                      lo=mod(idx,bn)+1
                    end if
                    sample=centres(:,lo(1),lo(2),lo(3),neighbor)
                  else
                    sample=ps(g)%w(cell(1),cell(2),cell(3),iw_mag(1:3))
                    if(B0field) sample=sample+ps(g)%B0(cell(1),cell(2),cell(3),1:3,0)
                  end if
                  sumB=sumB+sample*merge(f(1),one-f(1),a==1)*merge(f(2),one-f(2),b==1)* &
                    merge(f(3),one-f(3),c==1)
                end do
              end do
            end do
            if(.not.all(ieee_is_finite(sumB))) call mpistop('Nonfinite total B at topology vertex')
            field(:,i+1,j+1,k+1,p)=sumB
          end do
        end do
      end do
    end do
    call MPI_Allreduce(h,hmin,1,MPI_DOUBLE_PRECISION,MPI_MIN,shm,ierrmpi)
    call publish(win)
    if(fixed_split) then
      nullify(centres)
      call MPI_Win_unlock_all(centres_win,ierrmpi)
      call MPI_Win_free(centres_win,ierrmpi)
    end if
    do l=1,dir%deepest
      call constrain_vertices(l)
      call publish(win)
    end do
    h=hmin*opt%frac
    if(opt%control=='domain_fraction') h=hmin*min(one,opt%domain*minval(nbase))
    if(opt%control=='fixed') h=opt%cap
    if(opt%cap>zero) h=min(h,opt%cap)
    if(h<=zero) call mpistop('Invalid topology step size')
    if(opt%steps<=0) then
      ! Tight adaptive tolerances require extra steps at cell interfaces
      ! where the interpolated field is continuous but its gradient jumps.
      budget=2*opt%factor*xprobmax1/h
      if(opt%rk45) budget=8*max(budget,2*opt%factor*xprobmax1/(hmin*0.25d0))
      if(budget>huge(s)-1.d0) call mpistop('Invalid topology step budget')
      opt%steps=max(1,ceiling(budget))
    end if
    if(yy_world_rank==0) then
      write(*,'(a,a,a,a,a,i0)') 'YY topology integrator=', &
        trim(merge('rk45_spherical','rk2           ',opt%rk45)), ', step control=',trim(opt%control), &
        ', max steps per direction=',opt%steps
      if(opt%fast) then
        write(*,'(a,a)') 'YY topology RK45 method=Dormand-Prince 5(4)', &
          ', with Cash-Karp 5(4) accuracy refinement'
        if(opt%tangent) write(*,'(a,a)') 'YY topology same-face RK45 step fraction/atol/rtol/tangent rtol ', &
          '0.75 / 1e-11 / 1e-9 / 1e-7'
      else if(opt%rk45) then
        write(*,'(a)') 'YY topology RK45 method=Cash-Karp 5(4)'
      end if
      write(*,'(a,7(1x,es12.4))') 'YY topology min cell/step fraction/domain fraction/cap/floor/blend/budget ds', &
        hmin,opt%frac,opt%domain,opt%cap,opt%floor,opt%blend,h
      if(opt%rk45) write(*,'(a,7(1x,es12.4))') &
        'YY topology RK45 atol/rtol/tangent rtol/tangent floor/safety/shrink/grow', &
        opt%atol,opt%rtol,opt%ttol,opt%tfloor,opt%safety,opt%shrink,opt%grow
    end if
  end subroutine yy_topo_init

  subroutine publish(window)
    integer,intent(in) :: window
    call MPI_Win_sync(window,ierrmpi)
    call MPI_Barrier(shm,ierrmpi)
    call MPI_Win_sync(window,ierrmpi)
  end subroutine publish

  subroutine yy_topo_results_open(n,rows)
    integer,intent(in) :: n
    double precision,pointer,contiguous,intent(out) :: rows(:,:)
    type(c_ptr) :: addr
    integer(kind=MPI_ADDRESS_KIND) :: bytes
    integer :: disp
    bytes=0
    if(yy_world_rank==0) bytes=8_8*yy_cols*n
    call MPI_Win_allocate_shared(bytes,8,MPI_INFO_NULL,shm,addr,result_win,ierrmpi)
    call MPI_Win_shared_query(result_win,0,bytes,disp,addr,ierrmpi)
    call c_f_pointer(addr,rows,[yy_cols,n])
    call MPI_Win_lock_all(0,result_win,ierrmpi)
  end subroutine yy_topo_results_open

  subroutine yy_topo_results_sync()
    call publish(result_win)
  end subroutine yy_topo_results_sync

  subroutine yy_topo_results_close(rows)
    double precision,pointer,contiguous,intent(inout) :: rows(:,:)
    nullify(rows)
    call MPI_Win_unlock_all(result_win,ierrmpi)
    call MPI_Win_free(result_win,ierrmpi)
  end subroutine yy_topo_results_close

  subroutine yy_topo_close()
    integer(kind=8) :: counts(2),total(2)
    if(opt%fast) then
      counts=[refined_lines,corrected_same_face]
      call MPI_Reduce(counts,total,2,MPI_INTEGER8,MPI_SUM,0,shm,ierrmpi)
      if(yy_world_rank==0) then
        write(*,'(a,i0)') 'YY topology lines refined at strict tolerances=',total(1)
        write(*,'(a,i0)') 'YY topology same-face lines rechecked=',total(2)
      end if
    end if
    nullify(field)
    call MPI_Win_unlock_all(win,ierrmpi)
    call MPI_Win_free(win,ierrmpi)
    call MPI_Comm_free(shm,ierrmpi)
    deallocate(dir%leaf,dir%bucket,root_r,root_dr_inv,root_leaf,base_block,base_cell)
  end subroutine yy_topo_close

  ! Each common vertex has exactly one owner, chosen by level and then
  ! geometrical octant (never rank). A hanging node evaluates the already
  ! published coarser interpolant at its actual stretched-grid position.
  subroutine constrain_vertices(l)
    integer,intent(in) :: l
    integer :: p,q,i,j,k,off(3),idx(3),m,t,patch,adj(3),start(3),lo(3)
    double precision :: f(3),r,dxr,v(3),grad(3,3)
    do p=1,size(dir%leaf,2)
      if(dir%leaf(key_rank,p)/=yy_world_rank.or.dir%leaf(key_level,p)/=l) cycle
      off=(dir%leaf(2:4,p)-1)*bn
      patch=yy_patch
      do k=0,bn(3)
        do j=0,bn(2)
          do i=0,bn(1)
            idx=[i,j,k]
            if(all(idx>0.and.idx<bn)) cycle
            idx=idx+off
            q=0
            search: do m=1,l
              do t=0,7
                adj=idx-[ibits(t,0,1),ibits(t,1,1),ibits(t,2,1)]
                if(any(adj<0.or.adj>=domain_cells(l))) cycle
                start=adj/2**(l-m)
                q=find_leaf(dir,m,start/bn+1,patch)
                if(q>0) exit search
              end do
            end do search
            if(q==0) call mpistop('Missing topology vertex owner')
            if(q==p) cycle
            lo=mod(start,bn)+1
            f=dble(idx)/2**(l-m)-start
            if(m==l) then
              lo=lo+nint(f)
              v=field(:,lo(1),lo(2),lo(3),q)
            else
              r=radial_edge(m,int(start(1),8))
              dxr=radial_edge(m,int(start(1)+1,8))-r
              f(1)=(radial_edge(l,int(idx(1),8))-r)/dxr
              call interpolate(q,lo,f,v,grad)
            end if
            field(:,i+1,j+1,k+1,p)=v
          end do
        end do
      end do
    end do
  end subroutine constrain_vertices

  subroutine interpolate(p,lo,f,v,d,derivatives)
    integer,intent(in) :: p,lo(3)
    double precision,intent(in) :: f(3)
    double precision,intent(out) :: v(3),d(3,3)
    logical,intent(in),optional :: derivatives
    double precision :: u(3,0:1,0:1),w(3,0:1),s(3,0:1,0:1),a(3),dz(3)
    integer :: i,j,k
    i=lo(1)
    do k=0,1
      do j=0,1
        a=field(:,i,lo(2)+j,lo(3)+k,p)
        s(:,j,k)=field(:,i+1,lo(2)+j,lo(3)+k,p)-a
        u(:,j,k)=a+f(1)*s(:,j,k)
      end do
      w(:,k)=u(:,0,k)+f(2)*(u(:,1,k)-u(:,0,k))
    end do
    dz=w(:,1)-w(:,0)
    v=w(:,0)+f(3)*dz
    if(present(derivatives)) then
      if(.not.derivatives) return
    end if
    w(:,0)=s(:,0,0)+f(2)*(s(:,1,0)-s(:,0,0))
    w(:,1)=s(:,0,1)+f(2)*(s(:,1,1)-s(:,0,1))
    d(:,1)=w(:,0)+f(3)*(w(:,1)-w(:,0))
    d(:,2)=(one-f(3))*(u(:,1,0)-u(:,0,0))+f(3)*(u(:,1,1)-u(:,0,1))
    d(:,3)=dz
  end subroutine interpolate

  ! Local basis vectors are columns in the world frame. Weight derivatives
  ! are physical gradients, including both angular metric coefficients.
  subroutine patch_sample(x,r,rinv,ir,patch,b,local_b,basis,g,div,weight,dw,h,level,derivatives,need_jac)
    integer,intent(in) :: ir,patch
    double precision,intent(in) :: x(3),r,rinv
    double precision,intent(out) :: b(3),local_b(3),basis(3,3),g(3,3),div,weight,dw(3),h
    integer,intent(out) :: level
    logical,intent(in) :: derivatives,need_jac
    integer :: l,p,idx(3),lo(3),nang(2)
    double precision :: q(2),xyz(3),f(3),dinv(2),a(3),u(2),du(2)
    double precision :: mid,r0,r1,s,c,xy,cs,sp,cp,t(2),rinv_metric,dr_inv
    weight=zero
    xyz=x
    if(patch==1) xyz=[-x(1),x(3),x(2)]
    ! Exclude the far side of the patch before either angular conversion.
    ! A small guard leaves all edge ties to the exact angle test.
    c=xyz(3)*rinv
    if(c>cos_bound(1)+16*epsilon(one).or.c<cos_bound(2)-16*epsilon(one)) return
    if(direct_phi.and.xyz(1)<zero) then
      cs=phi_slope(merge(1,2,xyz(2)>=zero))
      if(abs(xyz(2))<-xyz(1)*(cs-16*epsilon(one))) return
    end if
    xy=sqrt(xyz(1)**2+xyz(2)**2)
    q(1)=atan2(xy,xyz(3))
    if(q(1)<=lower(2).or.q(1)>=upper(2)) return
    q(2)=atan2(xyz(2),xyz(1))
    if(.not.direct_phi) q(2)=q(2)+2*dpi*anint((angular_mid(2)-q(2))/(2*dpi))
    if(q(2)<=lower(3).or.q(2)>=upper(3)) return
    s=xy*rinv
    cs=one/xy
    sp=xyz(2)*cs
    cp=xyz(1)*cs
    basis(:,1)=x*rinv
    basis(:,2)=[c*cp,c*sp,-s]
    basis(:,3)=[-sp,cp,zero]
    if(patch==1) then
      basis(:,2)=[-c*cp,-s,c*sp]
      basis(:,3)=[sp,zero,cp]
    end if
    t=min(one,min(q-lower(2:3),upper(2:3)-q)*inv_blend_dx)
    u=t*t*(3-2*t)
    weight=u(1)*u(2)
    rinv_metric=one/r
    if(derivatives) then
      du=sign(6*t*(one-t)*inv_blend_dx,angular_mid-q)
      dw=(basis(:,2)*(du(1)*u(2))+basis(:,3)*(du(2)*u(1)/s))*rinv_metric
    end if
    r0=root_r(ir)
    r1=root_r(ir+1)
    idx(1)=ir
    dinv=angular_inv_dx
    nang=nbase(2:3)
    f(2:3)=(q-lower(2:3))*dinv
    idx(2:3)=min(int(f(2:3)),nang-1)
    p=root_leaf(base_block(idx(1),1),base_block(idx(2),2),base_block(idx(3),3),patch)
    l=1
    do while(p==0.and.l<dir%deepest)
      l=l+1
      idx(1)=2*idx(1)
      mid=radial_edge(l,int(idx(1)+1,8))
      if(r>=mid) then
        idx(1)=idx(1)+1
        r0=mid
      else
        r1=mid
      end if
      dinv=2*dinv
      nang=2*nang
      f(2:3)=(q-lower(2:3))*dinv
      idx(2:3)=min(int(f(2:3)),nang-1)
      p=find_leaf(dir,l,idx/bn+1,patch)
    end do
    if(p==0) call mpistop('Yin-Yang topology leaf lookup failed')
    level=l
    if(l==1) then
      dr_inv=root_dr_inv(ir)
      lo=[base_cell(idx(1),1),base_cell(idx(2),2),base_cell(idx(3),3)]
    else
      dr_inv=one/(r1-r0)
      lo=mod(idx,bn)+1
    end if
    f(1)=(r-r0)*dr_inv
    f(2:3)=f(2:3)-idx(2:3)
    call interpolate(p,lo,f,a,g,derivatives)
    local_b=a
    b=matmul(basis,a)
    h=min(r1-r0,r/dinv(1),r*s/dinv(2))
    if(.not.derivatives) return
    if(need_jac) then
      g(:,1)=g(:,1)*dr_inv
      g(:,2)=(g(:,2)*dinv(1)+[-a(2),a(1),zero])*rinv_metric
      g(:,3)=(g(:,3)*dinv(2)+[-s*a(3),-c*a(3),s*a(1)+c*a(2)])*(rinv_metric/s)
      div=g(1,1)+g(2,2)+g(3,3)
    else
      div=g(1,1)*dr_inv+((g(2,2)*dinv(1)+2*a(1))+(g(3,3)*dinv(2)+c*a(2))/s)*rinv_metric
    end if
  end subroutine patch_sample

  subroutine evaluate(x,b,local_b,basis,jac,info,need_jac,collect,mixed)
    double precision,intent(in) :: x(3)
    double precision,intent(out) :: b(3),local_b(3),basis(3,3),jac(3,3)
    type(diagnostic),intent(out) :: info
    logical,intent(out) :: mixed
    logical,intent(in) :: need_jac,collect
    double precision :: r,rinv,v(3,2),a(3,3,2),w(2),dw(3,2),h(2),grad(3),f,div(2),divb,invsum
    double precision :: native_b(3,2),frame(3,3,2)
    integer :: i,j,m,d,lev(2)
    logical :: derivatives
    r=sqrt(dot_product(x,x))
    if(r<=tiny(one)) then
      b=zero
      mixed=.false.
      if(collect) info=diagnostic(huge(one),zero,zero,zero,0)
      return
    end if
    rinv=one/r
    r=min(upper(1),max(lower(1),r))
    if(uniform_r) then
      i=min(nbase(1)-1,max(0,int((r-lower(1))*root_inv_dr)))
      ! Respect the same half-open interval rule on measured radial faces.
      if(root_r(i)>r) i=i-1
      if(i<nbase(1)-1) then
        if(root_r(i+1)<=r) i=i+1
      end if
    else
      i=0
      j=nbase(1)
      do while(j-i>1)
        m=(j+i)/2
        if(root_r(m)>r) then
          j=m
        else
          i=m
        end if
      end do
    end if
    derivatives=need_jac.or.collect
    do d=1,2
      call patch_sample(x,r,rinv,i,d-1,v(:,d),native_b(:,d),frame(:,:,d),a(:,:,d),div(d), &
        w(d),dw(:,d),h(d),lev(d),derivatives,need_jac)
    end do
    mixed=w(1)>zero.and.w(2)>zero
    if(.not.mixed) then
      if(w(1)==zero.and.w(2)==zero) call mpistop('No angular coverage for topology')
      d=merge(1,2,w(1)>zero)
      b=v(:,d)
      if(need_jac) then
        jac=a(:,:,d)
        local_b=native_b(:,d)
        basis=frame(:,:,d)
      end if
      if(collect) then
        info%weight=merge(one,zero,d==1)
        info%h=h(d)
        info%level=lev(d)
        info%delta=zero
        info%div=abs(div(d))*h(d)/max(tiny(one),norm2(b))
      end if
      return
    end if
    invsum=one/(w(1)+w(2))
    f=w(1)*invsum
    b=f*v(:,1)+(one-f)*v(:,2)
    if(derivatives) grad=((one-f)*dw(:,1)-f*dw(:,2))*invsum
    if(need_jac) then
      do d=1,2
        a(:,:,d)=matmul(matmul(frame(:,:,d),a(:,:,d)),transpose(frame(:,:,d)))
      end do
      do d=1,3
        jac(:,d)=f*a(:,d,1)+(one-f)*a(:,d,2)+(v(:,1)-v(:,2))*grad(d)
      end do
    end if
    if(collect) then
      info%weight=f
      info%h=minval(h)
      info%level=maxval(lev)
      info%delta=norm2(v(:,1)-v(:,2))/max(tiny(one),norm2(v(:,1)),norm2(v(:,2)))
      divb=f*div(1)+(one-f)*div(2)+dot_product(v(:,1)-v(:,2),grad)
      info%div=abs(divb)*info%h/max(tiny(one),norm2(b))
    end if
  end subroutine evaluate

  pure function field_norm(b) result(mag)
    double precision,intent(in) :: b(3)
    double precision :: mag,b2
    if(maxval(abs(b))>0.5d0*sqrt(huge(one))) then
      mag=norm2(b)
    else
      b2=dot_product(b,b)
      if(b2<tiny(one)) then
        mag=norm2(b)
      else
        mag=sqrt(b2)
      end if
    end if
  end function field_norm

  ! State columns are world position, two Jacobi vectors and signed twist.
  ! The independent variable is positive arclength in both directions.
  subroutine rhs(y,sgn,k,b,info,ok,collect)
    double precision,intent(in) :: y(3,4),sgn
    double precision,intent(out) :: k(3,4),b(3)
    type(diagnostic),intent(out) :: info
    logical,intent(out) :: ok
    logical,intent(in) :: collect
    double precision :: a(3,3),basis(3,3),local_b(3),mag
    logical :: mixed
    call evaluate(y(:,1),b,local_b,basis,a,info,opt%tangent.or.opt%twist,collect,mixed)
    mag=field_norm(b)
    ok=ieee_is_finite(mag).and.mag>zero.and.mag>=opt%bmin
    k=zero
    if(ok) call rhs_from_field(y,sgn,k,b,local_b,basis,a,mag,mixed)
  end subroutine rhs

  subroutine rhs_from_field(y,sgn,k,b,local_b,basis,a,mag,mixed)
    double precision,intent(in) :: y(3,4),sgn,b(3),local_b(3),basis(3,3),a(3,3),mag
    double precision,intent(inout) :: k(3,4)
    logical,intent(in) :: mixed
    double precision :: u(3),g(3),t(3),invmag,factor,current
    logical :: tiny_field
    integer :: j
    tiny_field=mag<tiny(one)
    if(tiny_field) then
      invmag=zero
      k(:,1)=sgn*(b/mag)
    else
      invmag=one/mag
      k(:,1)=(sgn*invmag)*b
    end if
    if(.not.(opt%tangent.or.opt%twist)) return
    if(mixed) then
      if(tiny_field) then
        u=b/mag
      else
        u=b*invmag
      end if
    else
      if(tiny_field) then
        u=local_b/mag
      else
        u=local_b*invmag
      end if
    end if
    if(opt%tangent) then
      factor=sgn*invmag
      if(mixed) then
        do j=2,3
          g=matmul(a,y(:,j))
          g=g-u*dot_product(u,g)
          if(tiny_field) then
            k(:,j)=sgn*(g/mag)
          else
            k(:,j)=factor*g
          end if
        end do
      else
        do j=2,3
          t=matmul(transpose(basis),y(:,j))
          g=matmul(a,t)
          g=matmul(basis,g-u*dot_product(u,g))
          if(tiny_field) then
            k(:,j)=sgn*(g/mag)
          else
            k(:,j)=factor*g
          end if
        end do
      end if
    end if
    if(opt%twist) then
      current=dot_product(u,[a(3,2)-a(2,3),a(1,3)-a(3,1),a(2,1)-a(1,2)])
      if(tiny_field) then
        k(1,4)=(current/mag)/(4*dpi)
      else
        k(1,4)=current*(invmag/(4*dpi))
      end if
    end if
  end subroutine rhs_from_field

  ! Embedded Cash-Karp 5(4) for user-controlled and strict traces.
  subroutine trial_cash_karp(y,sgn,h,k1,z,err,ok)
    double precision,intent(in) :: y(3,4),sgn,h,k1(3,4)
    double precision,intent(out) :: z(3,4),err
    logical,intent(out) :: ok
    double precision :: k2(3,4),k3(3,4),k4(3,4),k5(3,4),k6(3,4),low(3,4),b(3),scale
    integer :: j
    type(diagnostic) :: info
    err=zero
    call rhs(y+h*k1/5,sgn,k2,b,info,ok,.false.)
    if(.not.ok) return
    call rhs(y+h*(3*k1+9*k2)/40,sgn,k3,b,info,ok,.false.)
    if(.not.ok) return
    call rhs(y+h*(3*k1-9*k2+12*k3)/10,sgn,k4,b,info,ok,.false.)
    if(.not.ok) return
    call rhs(y+h*(-11*k1/54+5*k2/2-70*k3/27+35*k4/27),sgn,k5,b,info,ok,.false.)
    if(.not.ok) return
    call rhs(y+h*(1631*k1/55296+175*k2/512+575*k3/13824+44275*k4/110592+253*k5/4096),sgn,k6,b,info,ok,.false.)
    if(.not.ok) return
    z=y+h*(37*k1/378+250*k3/621+125*k4/594+512*k6/1771)
    low=y+h*(2825*k1/27648+18575*k3/48384+13525*k4/55296+277*k5/14336+k6/4)
    scale=opt%atol+opt%rtol*max(norm2(y(:,1)),norm2(z(:,1)))
    err=norm2(z(:,1)-low(:,1))/scale
    if(opt%tangent) then
      do j=2,3
        scale=opt%atol+opt%ttol*max(opt%tfloor,norm2(y(:,j)),norm2(z(:,j)))
        err=max(err,norm2(z(:,j)-low(:,j))/scale)
      end do
    end if
  end subroutine trial_cash_karp

  ! Dormand-Prince 5(4). The final stage is the derivative and
  ! diagnostics at the next accepted point, ready for the following step.
  subroutine trial45(y,sgn,h,k,z,err,b,info,stage,ok)
    double precision,intent(in) :: y(3,4),sgn,h,k(3,4)
    double precision,intent(out) :: z(3,4),err,b(3),stage(3,4,7)
    type(diagnostic),intent(out) :: info
    logical,intent(out) :: ok
    double precision :: change(3,4),scale,error_norm
    integer :: j
    stage(:,:,1)=k
    call rhs(y+h*((one/5)*stage(:,:,1)),sgn,stage(:,:,2),b,info,ok,.false.)
    if(.not.ok) return
    call rhs(y+h*((3*one/40)*stage(:,:,1)+(9*one/40)*stage(:,:,2)),sgn,stage(:,:,3),b,info,ok,.false.)
    if(.not.ok) return
    call rhs(y+h*((44*one/45)*stage(:,:,1)-(56*one/15)*stage(:,:,2)+(32*one/9)*stage(:,:,3)), &
      sgn,stage(:,:,4),b,info,ok,.false.)
    if(.not.ok) return
    call rhs(y+h*((19372*one/6561)*stage(:,:,1)-(25360*one/2187)*stage(:,:,2)+(64448*one/6561)*stage(:,:,3) &
      -(212*one/729)*stage(:,:,4)),sgn,stage(:,:,5),b,info,ok,.false.)
    if(.not.ok) return
    call rhs(y+h*((9017*one/3168)*stage(:,:,1)-(355*one/33)*stage(:,:,2)+(46732*one/5247)*stage(:,:,3) &
      +(49*one/176)*stage(:,:,4)-(5103*one/18656)*stage(:,:,5)),sgn,stage(:,:,6),b,info,ok,.false.)
    if(.not.ok) return
    z=y+h*((35*one/384)*stage(:,:,1)+(500*one/1113)*stage(:,:,3)+(125*one/192)*stage(:,:,4) &
      -(2187*one/6784)*stage(:,:,5)+(11*one/84)*stage(:,:,6))
    call rhs(z,sgn,stage(:,:,7),b,info,ok,.true.)
    if(.not.ok) return
    change=h*(-(71*one/57600)*stage(:,:,1)+(71*one/16695)*stage(:,:,3)-(71*one/1920)*stage(:,:,4) &
      +(17253*one/339200)*stage(:,:,5)-(22*one/525)*stage(:,:,6)+(one/40)*stage(:,:,7))
    scale=opt%atol+opt%rtol*sqrt(max(dot_product(y(:,1),y(:,1)),dot_product(z(:,1),z(:,1))))
    err=field_norm(change(:,1)/scale)
    if(opt%tangent) then
      do j=2,3
        scale=opt%atol+opt%ttol*max(opt%tfloor,norm2(y(:,j)),norm2(z(:,j)))
        error_norm=field_norm(change(:,j)/scale)
        err=max(err,error_norm)
      end do
    end if
  end subroutine trial45

  ! Shampine's quartic continuous extension of Dormand-Prince. Evaluate
  ! position, both tangent vectors and twist at one common event arclength.
  subroutine dense_boundary(y,stage,h,rend,rwall,eps,z,fraction,ok)
    double precision,intent(in) :: y(3,4),stage(3,4,7),h,rend,rwall,eps
    double precision,intent(out) :: z(3,4),fraction
    logical,intent(out) :: ok
    double precision,parameter :: weights(7,4)=reshape([ &
      one,zero,zero,zero,zero,zero,zero, &
      -8048581381.d0/2820520608.d0,zero,131558114200.d0/32700410799.d0,-1754552775.d0/470086768.d0, &
      127303824393.d0/49829197408.d0,-282668133.d0/205662961.d0,40617522.d0/29380423.d0, &
      8663915743.d0/2820520608.d0,zero,-68118460800.d0/10900136933.d0,14199869525.d0/1410260304.d0, &
      -318862633887.d0/49829197408.d0,2019193451.d0/616988883.d0,-110615467.d0/29380423.d0, &
      -12715105075.d0/11282082432.d0,zero,87487479700.d0/32700410799.d0,-10690763975.d0/1880347072.d0, &
      701980252875.d0/199316789632.d0,-1453857185.d0/822651844.d0,69997945.d0/29380423.d0],[7,4])
    double precision :: coeff(3,4,4),a(3),x(3),v(3),slo,shi,plo,phi,t,r,p,dr,next_t
    integer :: j
    coeff=h*reshape(matmul(reshape(stage,[12,7]),weights),[3,4,4])
    slo=zero
    shi=one
    plo=norm2(y(:,1))-rwall
    phi=rend-rwall
    t=plo/(plo-phi)
    if(t<=slo.or.t>=shi) t=half
    ok=.false.
    do j=1,80
      a=coeff(:,1,1)+t*(coeff(:,1,2)+t*(coeff(:,1,3)+t*coeff(:,1,4)))
      x=y(:,1)+t*a
      r=norm2(x)
      p=r-rwall
      if(abs(p)<=eps) then
        fraction=t
        z=y+t*(coeff(:,:,1)+t*(coeff(:,:,2)+t*(coeff(:,:,3)+t*coeff(:,:,4))))
        ok=.true.
        return
      end if
      if((p>zero).eqv.(phi>zero)) then
        shi=t
      else
        slo=t
      end if
      next_t=half*(slo+shi)
      if(j<=8) then
        v=coeff(:,1,1)+t*(2*coeff(:,1,2)+t*(3*coeff(:,1,3)+t*4*coeff(:,1,4)))
        dr=dot_product(x,v)
        if(abs(dr)>tiny(one)) then
          dr=t-r*p/dr
          if(dr>slo.and.dr<shi) next_t=dr
        end if
      end if
      t=next_t
    end do
  end subroutine dense_boundary

  subroutine advance(start,k0,b0,info0,sgn,res)
    double precision,intent(in) :: start(3,4),k0(3,4),b0(3),sgn
    type(diagnostic),intent(in) :: info0
    type(tip),intent(out) :: res
    type(diagnostic) :: info,info_end
    double precision :: y(3,4),z(3,4),k(3,4),b(3),h,next_h,err,r,dr,eps,hlo,hhi,previous,limit,disc
    double precision :: rstart,rwall,glo,ghi,g,chord(3),chordsq,fraction,b_end(3),stage(3,4,7),grow_threshold,drend,estimate
    logical :: ok,reuse
    integer :: itry,face,wall,boundary_trials
    res=tip(start(:,1),[zero,zero,zero],start(:,2:3),zero,zero,zero,zero,zero,0,0,0,0,0,zero,one)
    eps=100*epsilon(one)*upper(1)
    y=start
    next_h=huge(one)
    previous=zero
    reuse=.false.
    grow_threshold=(opt%safety/opt%grow)**5
    do
      if(res%steps==0) then
        k=k0
        k(:,1:3)=sgn*k(:,1:3)
        b=b0
        info=info0
        ok=.true.
      else if(reuse) then
        k=stage(:,:,7)
        b=b_end
        info=info_end
      else
        call rhs(y,sgn,k,b,info,ok,.true.)
      end if
      res%b=b
      res%x=y(:,1)
      res%t=y(:,2:3)
      res%twist=y(1,4)
      res%level=max(res%level,info%level)
      res%delta=max(res%delta,info%delta)
      res%div=max(res%div,info%div)
      ! Match the nominal seam used by the radiative transfer geometry.
      disc=y(1,1)*abs(y(1,1))+y(2,1)**2-y(3,1)**2
      if(res%steps>0.and.((previous>=zero).neqv.(disc>=zero))) res%crossings=res%crossings+1
      previous=disc
      if(.not.ok) then
        res%status=trace_status_weak_field
        return
      end if
      r=norm2(y(:,1))
      dr=dot_product(y(:,1),k(:,1))/r
      res%min_incidence=min(res%min_incidence,abs(dr))
      if((r<=lower(1)+eps.or.r>=upper(1)-eps).and.abs(dr)<1.d-10) then
        res%status=trace_status_bad_face_limit_sample
        return
      end if
      if((r<=lower(1)+eps.and.dr<=zero).or.(r>=upper(1)-eps.and.dr>=zero)) then
        res%face=merge(1,2,r<=lower(1)+eps)
        res%status=trace_status_boundary
        return
      end if
      if(res%steps>=opt%steps) then
        res%status=trace_status_max_steps
        return
      end if
      select case(opt%control)
      case('global_cell_fraction')
        limit=hmin*opt%frac
      case('domain_fraction')
        limit=info%h*minval(nbase)*opt%domain
      case('fixed')
        limit=opt%cap
      case default
        limit=info%h*opt%frac
      end select
      if(opt%cap>0) limit=min(limit,opt%cap)
      h=min(limit,next_h)
      if(opt%rk45.and.res%steps==0) h=min(h,info%h)
      ! Limit excursions outside the shell and refine any exit by solving
      ! for arclength using the same integrator, including tangent and Tw.
      if(dr<zero.and.r>lower(1)+eps) h=min(h,1.01d0*(r-lower(1))/abs(dr))
      if(dr>zero.and.r<upper(1)-eps) h=min(h,1.01d0*(upper(1)-r)/dr)
      rstart=r
      hlo=zero
      face=0
      boundary_trials=0
      do itry=1,80
        if(opt%fast) then
          call trial45(y,sgn,h,k,z,err,b_end,info_end,stage,ok)
          reuse=.true.
        else if(opt%rk45) then
          call trial_cash_karp(y,sgn,h,k,z,err,ok)
        else
          call rhs(y+half*h*k,sgn,stage(:,:,2),b_end,info_end,ok,.false.)
          z=y+h*stage(:,:,2)
          err=zero
        end if
        if(.not.ok) then
          res%status=trace_status_weak_field
          return
        end if
        if(err>one) then
          h=h*max(opt%shrink,opt%safety*err**(-0.2d0))
          hlo=zero
          face=0
          boundary_trials=0
          if(h<max(eps,opt%floor)) exit
          cycle
        end if
        r=norm2(z(:,1))
        if(abs(r-lower(1))<=eps.or.abs(r-upper(1))<=eps) exit
        wall=0
        if(r<lower(1)) wall=1
        if(r>upper(1)) wall=2
        if(wall>0) then
          if(opt%fast) then
            rwall=merge(lower(1),upper(1),wall==1)
            call dense_boundary(y,stage,h,r,rwall,eps,z,fraction,ok)
            if(.not.ok) then
              res%status=trace_status_invalid_input
              return
            end if
            h=h*fraction
            r=norm2(z(:,1))
            reuse=.false.
            exit
          end if
          if(face/=wall) then
            rwall=merge(lower(1),upper(1),wall==1)
            face=wall
            hlo=zero
            glo=rstart-rwall
          end if
          hhi=h
          ghi=r-rwall
        else if(face>0) then
          hlo=h
          glo=r-rwall
        else
          ! A long step can graze the inner sphere and return to the shell
          ! even when both endpoints remain inside. Probe such a step at
          ! half length before accepting it.
          if((rstart-lower(1))+(r-lower(1))<h) then
            chord=z(:,1)-y(:,1)
            chordsq=dot_product(chord,chord)
            if(chordsq>zero) then
              fraction=-dot_product(y(:,1),chord)/chordsq
              if(fraction>zero.and.fraction<one) then
                if(norm2(y(:,1)+fraction*chord)<lower(1)-eps) then
                  h=half*h
                  if(h<max(eps,opt%floor)) then
                    res%status=trace_status_invalid_input
                    return
                  end if
                  cycle
                end if
              end if
            end if
          end if
          if(opt%fast.and.dr>zero.and.(upper(1)-rstart)+(upper(1)-r)<h) then
            drend=dot_product(z(:,1),stage(:,1,7))/r
            if(drend<zero) then
              ! A radial turning point can cross the outer sphere even
              ! though the Cartesian chord stays entirely inside it.
              fraction=dr/(dr-drend)
              estimate=rstart+fraction*(r-rstart)+fraction*(1-fraction)* &
                ((1-fraction)*(h*dr-(r-rstart))+fraction*((r-rstart)-h*drend))
              if(estimate>upper(1)+eps) then
                h=half*h
                if(h<max(eps,opt%floor)) then
                  res%status=trace_status_invalid_input
                  return
                end if
                cycle
              end if
            end if
          end if
          exit
        end if
        ! Refine the arclength to this sphere. A secant trial is usually
        ! enough near a transverse crossing. Switch to bisection if the
        ! first few secant trials do not converge at a grazing crossing.
        boundary_trials=boundary_trials+1
        if(boundary_trials>8) then
          h=half*(hlo+hhi)
        else
          g=glo/(glo-ghi)
          h=hlo+g*(hhi-hlo)
          if(h<=hlo.or.h>=hhi) h=half*(hlo+hhi)
        end if
      end do
      if(itry>80.or.err>one.or.h<=zero) then
        res%status=trace_status_invalid_input
        return
      end if
      if(abs(r-lower(1))<=eps) then
        z(:,1)=z(:,1)*(lower(1)/r)
        reuse=.false.
      end if
      if(abs(r-upper(1))<=eps) then
        z(:,1)=z(:,1)*(upper(1)/r)
        reuse=.false.
      end if
      res%length=res%length+h
      if(opt%fast) res%cell_arclength=res%cell_arclength+h/info%h
      if(info%weight>zero.and.info%weight<one) res%overlap=res%overlap+h
      res%steps=res%steps+1
      y=z
      if(opt%rk45) then
        next_h=h*opt%grow
        if(max(err,1.d-18)>grow_threshold) &
          next_h=h*max(opt%shrink,opt%safety*max(err,1.d-18)**(-0.2d0))
      end if
    end do
  end subroutine advance


  function spherical_point(x) result(q)
    double precision,intent(in) :: x(3)
    double precision :: q(3)
    q=[norm2(x),atan2(norm2(x(1:2)),x(3)),zero]
    if(any(x(1:2)/=zero)) q(3)=modulo(atan2(x(2),x(1)),2*dpi)
  end function spherical_point

  subroutine section(e,perp,a,ok)
    type(tip),intent(in) :: e
    logical,intent(in) :: perp
    double precision,intent(out) :: a(2,2)
    logical,intent(out) :: ok
    double precision :: normal(3),frame(3,2),b(3),cosine,v(3)
    integer :: s,j
    b=e%b/norm2(e%b)
    normal=e%x/norm2(e%x)
    if(perp) normal=b
    cosine=dot_product(b,normal)
    ok=abs(cosine)>=1.d-10
    if(.not.ok) return
    call trace_make_perp_basis(normal,frame(:,1),frame(:,2),s)
    do j=1,2
      v=e%t(:,j)-b*(dot_product(normal,e%t(:,j))/cosine)
      a(:,j)=matmul(transpose(frame),v)
    end do
  end subroutine section

  subroutine yy_topo_trace(seed,row)
    double precision,intent(in) :: seed(3)
    double precision,intent(out) :: row(yy_cols)
    type(yy_options) :: first_pass
    double precision :: q_first(2),valid_first(2),faces_first(2)
    logical :: refine,same_face
    call trace_products(seed,row,refine)
    same_face=opt%fast.and.opt%tangent.and.row(8)==one.and.row(14)==row(15)
    if(.not.refine.and..not.same_face) return
    first_pass=opt
    if(.not.refine) then
      ! A line connecting one sphere to itself has a radial turning point.
      ! Recheck its Q with subcell steps to resolve curvature and shear on
      ! the return leg. Agreement of both passes avoids a strict rerun for
      ! lines whose endpoint map is stable at the plotting scale.
      q_first=row(6:7)
      valid_first=row(10:11)
      faces_first=row(14:15)
      opt%frac=0.75d0
      opt%atol=1.d-11
      opt%rtol=1.d-9
      opt%ttol=1.d-7
      call trace_products(seed,row,refine)
      corrected_same_face=corrected_same_face+1
      refine=refine.or.any(row(14:15)/=faces_first).or.any(row(10:11)/=valid_first) &
        .or.maxval(abs(row(6:7)-q_first))>0.08d0
    end if
    if(refine) then
      opt%fast=.false.
      opt%frac=0.25d0
      opt%atol=1.d-13
      opt%rtol=1.d-12
      opt%ttol=1.d-9
      call trace_products(seed,row,refine)
      refined_lines=refined_lines+1
    end if
    opt=first_pass
  end subroutine yy_topo_trace

  ! Pack a trace in yy_names order. Keep invalid values distinguishable via status and validity columns.
  subroutine trace_products(seed,row,refine)
    double precision,intent(in) :: seed(3)
    double precision,intent(out) :: row(yy_cols)
    logical,intent(out) :: refine
    type(tip) :: f,b
    type(diagnostic) :: info
    double precision :: start(3,4),frame(3,3),v(3),jac(3,3),af(2,2),ab(2,2),q,logq,n2,bfactor
    double precision :: local_b(3),basis(3,3),k0(3,4),mag
    logical :: ok,okf,okb,mixed
    integer :: j,status
    refine=.false.
    row=zero
    row(1:3)=seed
    row(12:13)=trace_status_seed_outside
    row(16:17)=trace_status_seed_outside
    if(.not.all(ieee_is_finite(seed))) return
    if(seed(1)<lower(1).or.seed(1)>upper(1).or.seed(2)<0.or.seed(2)>dpi) return
    call yy_basis(seed(2),modulo(seed(3),2*dpi),0,frame)
    if(seed(2)==zero.or.seed(2)==dpi) frame(:,1)=[zero,zero,sign(one,half*dpi-seed(2))]
    start=zero
    start(:,1)=seed(1)*frame(:,1)
    call evaluate(start(:,1),v,local_b,basis,jac,info,opt%tangent.or.opt%twist,.true.,mixed)
    row(31)=dot_product(v,frame(:,1))
    mag=field_norm(v)
    if(.not.ieee_is_finite(mag).or.mag<=zero.or.mag<opt%bmin) then
      row(12:13)=trace_status_weak_field
      row(16:17)=trace_status_weak_field
      return
    end if
    if(opt%tangent) call trace_make_perp_basis(v/mag,start(:,2),start(:,3),status)
    k0=zero
    call rhs_from_field(start,one,k0,v,local_b,basis,jac,mag,mixed)
    call advance(start,k0,v,info,-one,b)
    call advance(start,k0,v,info,one,f)
    row(4:5)=[b%length+f%length,b%twist+f%twist]
    row(14:17)=[b%face,f%face,b%status,f%status]
    row(19:20)=[b%steps,f%steps]
    row(21:24)=[b%length,f%length,b%twist,f%twist]
    row(25:30)=[spherical_point(b%x),spherical_point(f%x)]
    row(32:36)=[dble(b%crossings+f%crossings),b%overlap+f%overlap,max(b%delta,f%delta), &
      max(b%div,f%div),dble(max(b%level,f%level))]
    row(37:42)=[b%b,f%b]
    row(12:13)=merge(f%status,b%status,f%status/=trace_status_boundary)
    if(b%status/=trace_status_boundary.or.f%status/=trace_status_boundary) then
      refine=opt%fast
      return
    end if
    row(8)=one
    if(opt%twist) row(9)=one
    row(18)=merge(4,b%face+f%face-1,b%face+f%face==4)
    if(opt%fast.and.b%cell_arclength+f%cell_arclength>128.d0) then
      refine=min(b%min_incidence,f%min_incidence)<0.15d0.or.row(34)>=0.1d0
    end if
    if(.not.opt%tangent) return
    do j=0,1
      row(12+j)=trace_status_invalid_input
      if(j==0.and..not.trace_spherical_radial_q_face_pair_admitted(f%face,b%face)) cycle
      call section(f,j==1,af,okf)
      call section(b,j==1,ab,okb)
      if(.not.(okf.and.okb)) then
        row(12+j)=trace_status_weak_field
        cycle
      end if
      call trace_spherical_q_from_endpoint_matrices(af,ab,q,logq,n2,bfactor,ok,status)
      row(12+j)=status
      if(.not.ok) cycle
      row(6+j)=logq
      row(10+j)=one
      row(43+j)=q
    end do
    if(opt%fast) then
      ! Large mapped shear magnifies variations accumulated through many
      ! native cells. Well-conditioned short traces retain the fast result.
      q=max(row(6),row(7))
      if(q>=2.d0) refine=.true.
      if(b%cell_arclength+f%cell_arclength>128.d0.and.q>=0.65d0) refine=.true.
    end if
  end subroutine trace_products
  }
end module mod_yinyang_topology
