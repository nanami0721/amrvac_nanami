! Native spherical leaf intersections for an orthographic Yin-Yang camera.
! t increases away from the observer. Both charts use the same t and impact
! parameter. The Yang rotation is its own inverse and negates the seam test.
module mod_yinyang_rays
  use mod_constants, only: zero,one,half,dpi
  implicit none
  private
  public :: yy_ray_cell, yy_ray_trace, yy_project, yy_local
  double precision, parameter :: tol=64*epsilon(one)
  type yy_ray_cell
    integer :: index(3)
    double precision :: first,last
  end type
contains
  pure function yy_local(v,patch) result(w)
    double precision,intent(in) :: v(3)
    integer,intent(in) :: patch
    double precision :: w(3)
    w=v
    if(patch==1) w=[-v(1),v(3),v(2)]
  end function yy_local

  ! Bilinear interpolation of a unit radial vector has component error at
  ! most (dtheta**2+dphi**2)/8 on each subrectangle (bounded second derivatives).
  ! Projection is linear in radius, so bounding its two ends is sufficient.
  subroutine yy_project(r,theta,phi,axes,lo,hi)
    double precision,intent(in) :: r(:),theta(:),phi(:),axes(3,2)
    double precision,intent(out) :: lo(2),hi(2)
    double precision :: dt,dp,t,p,v(3),u(2),pad
    integer :: j,k
    dt=(theta(size(theta))-theta(1))/4
    dp=(phi(size(phi))-phi(1))/4
    lo=huge(one)
    hi=-huge(one)
    do j=0,4
      t=theta(1)+j*dt
      do k=0,4
        p=phi(1)+k*dp
        v=[sin(t)*cos(p),sin(t)*sin(p),cos(t)]
        u=matmul(v,axes)
        lo=min(lo,r(1)*u,r(size(r))*u)
        hi=max(hi,r(1)*u,r(size(r))*u)
      end do
    end do
    pad=r(size(r))*((dt*dt+dp*dp)/8+tol)
    lo=lo-pad
    hi=hi+pad
  end subroutine yy_project

  ! Solve (o+t*d)**2 = mu**2*(b2+t**2). Camera vectors are orthonormal.
  ! The conjugate root avoids cancellation near a nearly parallel cone.
  pure subroutine cone(o,d,b2,mu,roots,n)
    double precision,intent(in) :: o,d,b2,mu
    double precision,intent(inout) :: roots(:)
    integer,intent(inout) :: n
    double precision :: a,b,c,disc,q
    if(abs(mu)<tol) then
      if(abs(d)>tol) then
        n=n+1
        roots(n)=-o/d
      end if
      return
    end if
    a=d*d-mu*mu
    b=o*d
    c=o*o-mu*mu*b2
    if(abs(a)<tol) then
      if(abs(b)>tol*sqrt(b2)) then
        n=n+1
        roots(n)=-half*c/b
      end if
      return
    end if
    disc=b*b-a*c
    ! A double root cannot change cells. In particular the diagonal of
    ! an axial image touches the 45-degree cone at the seam. Cancellation
    ! in c otherwise creates spurious segments of order sqrt(epsilon).
    if(disc<=tol*(b*b+abs(a)*(o*o+mu*mu*b2))) return
    q=-b-sign(sqrt(disc),b)
    roots(n+1:n+2)=[q/a,c/q]
    n=n+2
  end subroutine cone

  pure subroutine cuts(o,d,b2,r,mu,sn,cs,lower,upper,roots,n)
    double precision,intent(in) :: o(3),d(3),b2,r(:),mu(:),sn(:),cs(:)
    integer,intent(in) :: lower(3),upper(3)
    double precision,intent(inout) :: roots(:)
    integer,intent(inout) :: n
    double precision :: den,t
    integer :: i
    do i=lower(1),upper(1),max(1,upper(1)-lower(1))
      if(r(i)**2<=b2) cycle
      t=sqrt(r(i)**2-b2)
      roots(n+1:n+2)=[-t,t]
      n=n+2
    end do
    do i=lower(2),upper(2),max(1,upper(2)-lower(2))
      call cone(o(3),d(3),b2,mu(i),roots,n)
    end do
    do i=lower(3),upper(3),max(1,upper(3)-lower(3))
      den=cs(i)*d(2)-sn(i)*d(1)
      if(abs(den)<tol) cycle
      n=n+1
      roots(n)=(sn(i)*o(1)-cs(i)*o(2))/den
    end do
  end subroutine cuts

  ! Half-open angular intervals assign a ray lying on a shared face to
  ! exactly one leaf, including coarse/fine interfaces.
  pure integer function locate(x,face,delta) result(k)
    double precision,intent(in) :: x,face(:),delta
    integer :: hi,m
    k=0
    if(x+delta<face(1).or.x+delta>=face(size(face))) return
    k=1
    hi=size(face)
    do while(hi-k>1)
      m=(hi+k)/2
      if(x+delta>=face(m)) then
        k=m
      else
        hi=m
      end if
    end do
  end function locate

  pure function cell_at(pos,r,theta,phi,phi_origin) result(idx)
    double precision,intent(in) :: pos(3),r(:),theta(:),phi(:)
    double precision,optional,intent(in) :: phi_origin
    double precision :: radius,colat,azimuth
    integer :: idx(3)
    idx=0
    radius=sqrt(sum(pos**2))
    idx(1)=locate(radius,r,zero)
    if(idx(1)==0) return
    colat=acos(min(one,max(-one,pos(3)/radius)))
    azimuth=atan2(pos(2),pos(1))
    if(present(phi_origin)) colat=min(colat,dpi-2*tol)
    idx(2)=locate(colat,theta,tol)
    if(idx(2)==0) return
    if(present(phi_origin)) then
      ! Use the same periodic origin for all leaves and ranks.
      azimuth=phi_origin+modulo(azimuth-phi_origin+tol,2*dpi)
      idx(3)=locate(azimuth,phi,zero)
    else
      idx(3)=locate(azimuth,phi,tol)
    end if
  end function cell_at

  pure subroutine add_cell(cell,n,idx,a,b,eps)
    type(yy_ray_cell),intent(inout) :: cell(:)
    integer,intent(inout) :: n
    integer,intent(in) :: idx(3)
    double precision,intent(in) :: a,b,eps
    ! Extraneous cone roots and tangencies must not split a foreground step.
    if(n>0) then
      if(all(idx==cell(n)%index).and.abs(a-cell(n)%last)<=eps) then
        cell(n)%last=b
        return
      end if
    end if
    n=n+1
    cell(n)=yy_ray_cell(idx,a,b)
  end subroutine add_cell

  ! Supplying phi_origin selects a single full-sphere chart with periodic
  ! longitude. Omit it for Yin or Yang with their disjoint ownership seam.
  subroutine yy_ray_trace(o,d,patch,r,theta,phi,mu,sn,cs,opaque,dda,cell,n,fallback,phi_origin)
    double precision,intent(in) :: o(3),d(3),r(:),theta(:),phi(:),mu(:),sn(:),cs(:),opaque
    integer,intent(in) :: patch
    logical,intent(in) :: dda
    type(yy_ray_cell),intent(out) :: cell(:)
    integer,intent(out) :: n
    logical,intent(out) :: fallback
    double precision,optional,intent(in) :: phi_origin
    double precision :: roots(size(cell)),trial(10),v(3),b2,a,b,t,eps,tend,front,disc,den
    double precision :: world_o(3),world_d(3),coefficient(3,2)
    logical :: on_seam(2)
    integer :: i,j,m,k,idx(3),edge(3),last(3),nc,steps
    logical :: walk
    n=0
    fallback=.false.
    b2=sum(o**2)
    if(b2>=r(size(r))**2) return
    eps=tol*r(size(r))
    front=sqrt(r(size(r))**2-b2)
    if(b2<opaque**2) front=-sqrt(opaque**2-b2)
    if(front<=-sqrt(r(size(r))**2-b2)) return
    last=[size(r),size(theta),size(phi)]
    ! Decide a coincident ray once per half-space. A finite-width
    ! tolerance on D at each midpoint would depend on the local mesh.
    if(.not.present(phi_origin)) then
      world_o=yy_local(o,patch)
      world_d=yy_local(d,patch)
      do i=1,2
        j=4-i
        coefficient(:,i)=[world_d(j)**2-half,world_o(j)*world_d(j),world_o(j)**2-half*b2]
        on_seam(i)=all(abs(coefficient(:,i))<=tol*[one,sqrt(b2),b2])
      end do
    end if
    walk=dda
    retry: do
      n=0
      m=0
      call cuts(o,d,b2,r,mu,sn,cs,[1,1,1],last,roots,m)
      if(.not.walk) then
        do i=2,last(1)-1
          if(r(i)**2<=b2) cycle
          t=sqrt(r(i)**2-b2)
          roots(m+1:m+2)=[-t,t]
          m=m+2
        end do
        do i=2,last(2)-1
          call cone(o(3),d(3),b2,mu(i),roots,m)
        end do
        do i=2,last(3)-1
          den=cs(i)*d(2)-sn(i)*d(1)
          if(abs(den)<tol) cycle
          m=m+1
          roots(m)=(sn(i)*o(1)-cs(i)*o(2))/den
        end do
      end if
      ! D=x|x|+y**2-z**2. Its zeros occur at 2*z**2=r**2 for
      ! x>=0 and 2*y**2=r**2 for x<0. Clip before assigning the cell.
      if(.not.present(phi_origin)) then
        call cone(o(3),d(3),b2,sqrt(half),roots,m)
        call cone(o(2),d(2),b2,sqrt(half),roots,m)
        if(abs(d(1))>tol) then
          m=m+1
          roots(m)=-o(1)/d(1)
        end if
      end if
      do i=2,m
        t=roots(i)
        j=i-1
        do while(j>=1)
          if(roots(j)<=t) exit
          roots(j+1)=roots(j)
          j=j-1
        end do
        roots(j+1)=t
      end do
      steps=0
      do i=1,m-1
        a=roots(i)
        b=min(front,roots(i+1))
        if(b-a<=eps) cycle
        if(.not.present(phi_origin)) then
          ! Evaluate ties in a common world frame, even for a ray on the seam.
          v=yy_local(o+half*(a+b)*d,patch)
          disc=v(1)*abs(v(1))+(v(2)**2-v(3)**2)
          if(on_seam(merge(1,2,v(1)>=zero))) disc=zero
          if((disc>=zero).neqv.(patch==0)) cycle
        end if
        idx=cell_at(o+half*(a+b)*d,r,theta,phi,phi_origin)
        if(any(idx==0)) cycle
        if(.not.walk) then
          call add_cell(cell,n,idx,a,b,eps)
          cycle
        end if
        ! DDA: intersect just the current cell's six faces. Retry the whole
        ! leaf with all face intersections if a probe cannot be certified.
        do while(b-a>eps)
          steps=steps+1
          idx=cell_at(o+min(a+32*eps,half*(a+b))*d,r,theta,phi,phi_origin)
          if(any(idx==0).or.steps>size(cell)) then
            walk=.false.
            fallback=.true.
            cycle retry
          end if
          edge=idx+1
          nc=0
          call cuts(o,d,b2,r,mu,sn,cs,idx,edge,trial,nc)
          tend=b
          do k=1,nc
            if(trial(k)>a+eps) tend=min(tend,trial(k))
          end do
          if(any(cell_at(o+half*(a+tend)*d,r,theta,phi,phi_origin)/=idx)) then
            walk=.false.
            fallback=.true.
            cycle retry
          end if
          call add_cell(cell,n,idx,a,tend,eps)
          a=tend
        end do
      end do
      exit retry
    end do retry
  end subroutine yy_ray_trace
end module mod_yinyang_rays
