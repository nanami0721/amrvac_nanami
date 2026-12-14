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
  type yy_options
    logical :: rk45,twist,tangent
    integer :: steps
    character(32) :: control
    double precision :: factor,cap,floor,frac,domain,atol,rtol,ttol,tfloor,safety,shrink,grow,bmin,blend
  end type
  type(yy_options),save :: opt
  type(leaf_directory),save :: dir
  integer,save :: win,shm,bn(3),nbase(3)
  double precision,save :: lower(3),upper(3),hmin
  double precision,allocatable,save :: root_r(:)
  double precision,pointer,contiguous,save :: field(:,:,:,:,:)
  type diagnostic
    double precision :: h,delta,div,weight
    integer :: level
  end type
  type tip
    double precision :: x(3),b(3),t(3,2),length,twist,overlap,delta,div
    integer :: status,face,steps,crossings,level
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
    integer :: p,n,disp,l,i,j,k,g,ix(3),off(3),base(3),a,b,c,cell(3),s
    double precision :: h,u(3),v(3),w(3),f(3),sumB(3),sample(3)
    integer :: neighbor,idx(3),lo(3),centres_win
    double precision :: budget
    double precision,pointer,contiguous :: centres(:,:,:,:,:)
    logical :: fixed_split
    opt=settings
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
    allocate(root_r(0:nbase(1)))
    do i=0,nbase(1)
      root_r(i)=radial_edge(1,int(i,8))
    end do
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
    if(opt%steps<=0) then
      h=hmin*opt%frac
      if(opt%control=='domain_fraction') h=hmin*min(one,opt%domain*minval(nbase))
      if(opt%control=='fixed') h=opt%cap
      if(opt%cap>zero) h=min(h,opt%cap)
      if(h<=zero) call mpistop('Invalid topology step size')
      ! Tight adaptive tolerances require extra steps at cell interfaces
      ! where the interpolated field is continuous but its gradient jumps.
      budget=2*opt%factor*xprobmax1/h
      if(opt%rk45) budget=8*budget
      if(budget>huge(s)-1.d0) call mpistop('Invalid topology step budget')
      opt%steps=max(1,ceiling(budget))
    end if
    if(yy_world_rank==0) write(*,*) 'YY topology min ds, max steps, blend',hmin,opt%steps,opt%blend
  end subroutine yy_topo_init

  subroutine publish(window)
    integer,intent(in) :: window
    call MPI_Win_sync(window,ierrmpi)
    call MPI_Barrier(shm,ierrmpi)
    call MPI_Win_sync(window,ierrmpi)
  end subroutine publish

  subroutine yy_topo_close()
    nullify(field)
    call MPI_Win_unlock_all(win,ierrmpi)
    call MPI_Win_free(win,ierrmpi)
    call MPI_Comm_free(shm,ierrmpi)
    deallocate(dir%leaf,dir%bucket,root_r)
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

  subroutine interpolate(p,lo,f,v,d)
    integer,intent(in) :: p,lo(3)
    double precision,intent(in) :: f(3)
    double precision,intent(out) :: v(3),d(3,3)
    double precision :: u(3,0:1,0:1),w(3,0:1),s(3,0:1),a(3),b(3)
    integer :: i,j,k
    i=lo(1)
    do k=0,1
      do j=0,1
        a=field(:,i,lo(2)+j,lo(3)+k,p)
        b=field(:,i+1,lo(2)+j,lo(3)+k,p)
        u(:,j,k)=a+f(1)*(b-a)
        s(:,j)=(b-a)
      end do
      w(:,k)=u(:,0,k)+f(2)*(u(:,1,k)-u(:,0,k))
      a=s(:,0)+f(2)*(s(:,1)-s(:,0))
      if(k==0) d(:,1)=a
      if(k==1) d(:,1)=d(:,1)+f(3)*(a-d(:,1))
    end do
    d(:,2)=(one-f(3))*(u(:,1,0)-u(:,0,0))+f(3)*(u(:,1,1)-u(:,0,1))
    d(:,3)=w(:,1)-w(:,0)
    v=w(:,0)+f(3)*d(:,3)
  end subroutine interpolate


  ! Local basis vectors are columns in the world frame. Weight derivatives
  ! are physical gradients, including both angular metric coefficients.
  subroutine patch_sample(x,r,ir,patch,b,jac,weight,dw,h,level)
    integer,intent(in) :: ir,patch
    double precision,intent(in) :: x(3),r
    double precision,intent(out) :: b(3),jac(3,3),weight,dw(3),h
    integer,intent(out) :: level
    integer :: d,l,p,idx(3),lo(3)
    double precision :: q(3),xyz(3),basis(3,3),f(3),dc(3),a(3),g(3,3),u(3),du(3),z,t,mid,r0,r1,s,c
    weight=zero
    dw=zero
    b=zero
    jac=zero
    level=0
    h=huge(one)
    xyz=x
    if(patch==1) xyz=[-x(1),x(3),x(2)]
    q(1)=r
    q(2)=atan2(sqrt(xyz(1)**2+xyz(2)**2),xyz(3))
    if(q(2)<=lower(2).or.q(2)>=upper(2)) return
    q(3)=atan2(xyz(2),xyz(1))
    q(3)=q(3)+2*dpi*anint((half*(lower(3)+upper(3))-q(3))/(2*dpi))
    if(q(3)<=lower(3).or.q(3)>=upper(3)) return
    call yy_basis(q(2),q(3),patch,basis)
    s=sin(q(2))
    c=cos(q(2))
    dc=(upper-lower)/nbase
    do d=2,3
      z=min(q(d)-lower(d),upper(d)-q(d))/(dc(d)*opt%blend)
      t=min(one,z)
      u(d)=t*t*(3-2*t)
      du(d)=sign(6*t*(one-t)/(dc(d)*opt%blend),half*(lower(d)+upper(d))-q(d))
    end do
    weight=u(2)*u(3)
    dw=(basis(:,2)*du(2)*u(3)+basis(:,3)*du(3)*u(2)/s)/r
    r0=root_r(ir)
    r1=root_r(ir+1)
    idx(1)=ir
    do l=1,dir%deepest
      if(l>1) then
        idx(1)=2*idx(1)
        mid=radial_edge(l,int(idx(1)+1,8))
        if(r>=mid) then
          idx(1)=idx(1)+1
          r0=mid
        else
          r1=mid
        end if
        dc(2:3)=half*dc(2:3)
      end if
      f(2:3)=(q(2:3)-lower(2:3))/dc(2:3)
      idx(2:3)=min(int(f(2:3)),nbase(2:3)*2**(l-1)-1)
      p=find_leaf(dir,l,idx/bn+1,patch)
      if(p>0) exit
    end do
    if(p==0) call mpistop('Yin-Yang topology leaf lookup failed')
    level=l
    dc(1)=r1-r0
    f(1)=(r-r0)/dc(1)
    f(2:3)=f(2:3)-idx(2:3)
    lo=mod(idx,bn)+1
    call interpolate(p,lo,f,a,g)
    g(:,1)=g(:,1)/dc(1)
    g(:,2)=(g(:,2)/dc(2)+[-a(2),a(1),zero])/r
    g(:,3)=(g(:,3)/dc(3)+[-s*a(3),-c*a(3),s*a(1)+c*a(2)])/(r*s)
    b=matmul(basis,a)
    jac=matmul(matmul(basis,g),transpose(basis))
    h=min(dc(1),r*dc(2),r*s*dc(3))
  end subroutine patch_sample

  subroutine evaluate(x,b,jac,info)
    double precision,intent(in) :: x(3)
    double precision,intent(out) :: b(3),jac(3,3)
    type(diagnostic),intent(out) :: info
    double precision :: r,v(3,2),a(3,3,2),w(2),dw(3,2),h(2),grad(3),f
    integer :: i,j,m,d,lev(2)
    r=min(upper(1),max(lower(1),norm2(x)))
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
    do d=1,2
      call patch_sample(x,r,i,d-1,v(:,d),a(:,:,d),w(d),dw(:,d),h(d),lev(d))
    end do
    if(sum(w)<=zero) call mpistop('No angular coverage for topology')
    f=w(1)/sum(w)
    grad=((one-f)*dw(:,1)-f*dw(:,2))/sum(w)
    b=f*v(:,1)+(one-f)*v(:,2)
    do d=1,3
      jac(:,d)=f*a(:,d,1)+(one-f)*a(:,d,2)+(v(:,1)-v(:,2))*grad(d)
    end do
    info%weight=f
    info%h=minval(h)
    info%level=maxval(lev)
    info%delta=zero
    if(all(w>zero)) info%delta=norm2(v(:,1)-v(:,2))/max(tiny(one),norm2(v(:,1)),norm2(v(:,2)))
    info%div=abs(jac(1,1)+jac(2,2)+jac(3,3))*info%h/max(tiny(one),norm2(b))
  end subroutine evaluate

  ! State columns are world position, two Jacobi vectors and signed twist.
  ! The independent variable is positive arclength in both directions.
  subroutine rhs(y,sgn,k,b,info,ok)
    double precision,intent(in) :: y(3,4),sgn
    double precision,intent(out) :: k(3,4),b(3)
    type(diagnostic),intent(out) :: info
    logical,intent(out) :: ok
    double precision :: a(3,3),u(3),g(3),mag
    integer :: j
    call evaluate(y(:,1),b,a,info)
    mag=norm2(b)
    ok=mag>zero.and.mag>=opt%bmin
    k=zero
    if(.not.ok) return
    u=b/mag
    k(:,1)=sgn*u
    if(opt%tangent) then
      do j=2,3
        g=matmul(a,y(:,j))
        k(:,j)=sgn*(g-u*dot_product(u,g))/mag
      end do
    end if
    if(opt%twist) k(1,4)=dot_product(u,[a(3,2)-a(2,3),a(1,3)-a(3,1),a(2,1)-a(1,2)])/(4*dpi*mag)
  end subroutine rhs

  ! Embedded Cash-Karp 5(4), or explicit midpoint for the RK2 option.
  subroutine trial(y,sgn,h,k1,z,err,ok)
    double precision,intent(in) :: y(3,4),sgn,h,k1(3,4)
    double precision,intent(out) :: z(3,4),err
    logical,intent(out) :: ok
    double precision :: k2(3,4),k3(3,4),k4(3,4),k5(3,4),k6(3,4),low(3,4),b(3),scale
    integer :: j
    type(diagnostic) :: info
    err=zero
    if(.not.opt%rk45) then
      call rhs(y+half*h*k1,sgn,k2,b,info,ok)
      z=y+h*k2
      return
    end if
    call rhs(y+h*k1/5,sgn,k2,b,info,ok)
    if(.not.ok) return
    call rhs(y+h*(3*k1+9*k2)/40,sgn,k3,b,info,ok)
    if(.not.ok) return
    call rhs(y+h*(3*k1-9*k2+12*k3)/10,sgn,k4,b,info,ok)
    if(.not.ok) return
    call rhs(y+h*(-11*k1/54+5*k2/2-70*k3/27+35*k4/27),sgn,k5,b,info,ok)
    if(.not.ok) return
    call rhs(y+h*(1631*k1/55296+175*k2/512+575*k3/13824+44275*k4/110592+253*k5/4096),sgn,k6,b,info,ok)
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
  end subroutine trial

  subroutine advance(start,sgn,res)
    double precision,intent(in) :: start(3,4),sgn
    type(tip),intent(out) :: res
    type(diagnostic) :: info
    double precision :: y(3,4),z(3,4),k(3,4),b(3),h,next_h,err,r,dr,eps,hlo,hhi,previous,limit,disc
    logical :: ok
    integer :: itry
    res=tip(start(:,1),[zero,zero,zero],start(:,2:3),zero,zero,zero,zero,zero,0,0,0,0,0)
    eps=100*epsilon(one)*upper(1)
    y=start
    next_h=huge(one)
    previous=zero
    do
      call rhs(y,sgn,k,b,info,ok)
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
      hlo=zero
      hhi=huge(one)
      do itry=1,80
        call trial(y,sgn,h,k,z,err,ok)
        if(.not.ok) then
          res%status=trace_status_weak_field
          return
        end if
        if(err>one) then
          h=h*max(opt%shrink,opt%safety*err**(-0.2d0))
          hlo=zero
          hhi=huge(one)
          if(h<max(eps,opt%floor)) exit
          cycle
        end if
        r=norm2(z(:,1))
        if(r>upper(1)+eps.or.r<lower(1)-eps) then
          hhi=h
        else if(hhi<huge(one).and.r>lower(1)+eps.and.r<upper(1)-eps) then
          hlo=h
        else
          exit
        end if
        h=half*(hlo+hhi)
      end do
      if(itry>80.or.err>one.or.h<=zero) then
        res%status=trace_status_invalid_input
        return
      end if
      if(abs(r-lower(1))<=eps) z(:,1)=z(:,1)*(lower(1)/r)
      if(abs(r-upper(1))<=eps) z(:,1)=z(:,1)*(upper(1)/r)
      res%length=res%length+h
      if(info%weight>zero.and.info%weight<one) res%overlap=res%overlap+h
      res%steps=res%steps+1
      y=z
      if(opt%rk45) next_h=h*min(opt%grow,max(opt%shrink,opt%safety*max(err,1.d-18)**(-0.2d0)))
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

  ! Pack a trace in yy_names order. Keep invalid values distinguishable via status and validity columns.
  subroutine yy_topo_trace(seed,row)
    double precision,intent(in) :: seed(3)
    double precision,intent(out) :: row(yy_cols)
    type(tip) :: f,b
    type(diagnostic) :: info
    double precision :: start(3,4),frame(3,3),v(3),jac(3,3),af(2,2),ab(2,2),q,logq,n2,bfactor
    logical :: ok,okf,okb
    integer :: j,status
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
    call evaluate(start(:,1),v,jac,info)
    row(31)=dot_product(v,frame(:,1))
    if(norm2(v)<=zero.or.norm2(v)<opt%bmin) then
      row(12:13)=trace_status_weak_field
      row(16:17)=trace_status_weak_field
      return
    end if
    call trace_make_perp_basis(v/norm2(v),start(:,2),start(:,3),status)
    call advance(start,-one,b)
    call advance(start,one,f)
    row(4:5)=[b%length+f%length,b%twist+f%twist]
    row(14:17)=[b%face,f%face,b%status,f%status]
    row(19:20)=[b%steps,f%steps]
    row(21:24)=[b%length,f%length,b%twist,f%twist]
    row(25:30)=[spherical_point(b%x),spherical_point(f%x)]
    row(32:36)=[dble(b%crossings+f%crossings),b%overlap+f%overlap,max(b%delta,f%delta), &
      max(b%div,f%div),dble(max(b%level,f%level))]
    row(37:42)=[b%b,f%b]
    row(12:13)=merge(f%status,b%status,f%status/=trace_status_boundary)
    if(b%status/=trace_status_boundary.or.f%status/=trace_status_boundary) return
    row(8)=one
    if(opt%twist) row(9)=one
    row(18)=merge(4,b%face+f%face-1,b%face+f%face==4)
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
  end subroutine yy_topo_trace
  }
end module mod_yinyang_topology
