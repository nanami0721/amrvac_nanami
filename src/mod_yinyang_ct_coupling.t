! CT coupling kernels. No implicit registration or change to CT enablement.
module mod_yinyang_ct_coupling
  use mpi
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_yinyang_staggered, only: yy_staggered_table, yy_staggered_build, &
    yy_staggered_exchange, yy_staggered_basis, yy_edge_location, yy_face_location, yy_staggered_sources, &
    yy_staggered_scalar_build, yy_staggered_scalar_exchange
  implicit none
  private
  public :: yy_ct_edge_plan, yy_ct_edge_build, yy_ct_edge_exchange, yy_ct_edge_clear
  public :: yy_ct_edge_quadrature, yy_ct_close_ghosts
  public :: yy_ct_covariant_cuts, yy_ct_covariant_weights, yy_ct_covariant_point
  public :: yy_ct_face_plan, yy_ct_face_build, yy_ct_face_exchange
  type yy_ct_face_plan
    type(yy_staggered_table) :: radial, tangent
    integer,allocatable :: rslot(:),tslot(:)
    double precision,allocatable :: normals(:,:),rvector(:,:),tvector(:,:)
    logical,allocatable :: covered(:)
  end type
  type yy_ct_edge_plan
    type(yy_staggered_table) :: samples
    logical :: covariant=.false.
    double precision,allocatable :: line_weights(:,:,:), donor_length(:), scaled(:), vectors(:,:)
    logical,allocatable :: covered(:)
  end type
    double precision,parameter :: nodes(8)=[-.9602898564975363d0,-.7966664774136267d0, &
      -.5255324099163290d0,-.1834346424956498d0,.1834346424956498d0,.5255324099163290d0, &
       .7966664774136267d0,.9602898564975363d0]
    double precision,parameter :: gauss(8)=[.1012285362903763d0,.2223810344533745d0, &
       .3137066458778873d0,.3626837833783620d0,.3626837833783620d0,.3137066458778873d0, &
       .2223810344533745d0,.1012285362903763d0]
contains
  ! Br is patch-invariant as a scalar; tangential components require rotation.
  ! This split permits radial wall faces without borrowing physical ghost data.
  subroutine yy_ct_face_build(plan,comm,patch,bn,nn,radial,angular,directory,centers,directions,widths,sources)
    type(yy_ct_face_plan),intent(out) :: plan
    integer,intent(in) :: comm,patch,bn(3),nn(3),directory(:,:),directions(:)
    double precision,intent(in) :: radial(0:),angular(2,2),centers(:,:)
    double precision,optional,intent(in) :: widths(:,:)
    procedure(yy_staggered_sources),optional :: sources
    double precision,allocatable :: rp(:,:),tp(:,:)
    double precision :: frame(3,3)
    integer :: n,nr,nt,ir,it,c
    if(size(centers,1)/=3.or.size(centers,2)/=size(directions)) &
      call edge_error(comm,'invalid face receiver shapes')
    if(any(directions<1).or.any(directions>3)) call edge_error(comm,'invalid face direction')
    nr=count(directions==1);nt=size(directions)-nr
    allocate(rp(3,nr),tp(3,nt),plan%rslot(nr),plan%tslot(nt))
    allocate(plan%normals(3,size(directions)),plan%covered(size(directions)))
    allocate(plan%rvector(3,nr),plan%tvector(3,nt))
    ir=0;it=0
    do n=1,size(directions)
      c=directions(n)
      call yy_staggered_basis(centers(2,n),centers(3,n),patch,frame)
      plan%normals(:,n)=frame(:,c)
      if(c==1) then
        ir=ir+1;rp(:,ir)=centers(:,n);plan%rslot(ir)=n
      else
        it=it+1;tp(:,it)=centers(:,n);plan%tslot(it)=n
      end if
    end do
    if(present(widths))then
      call yy_staggered_build(plan%radial,comm,patch,yy_face_location,bn,nn,radial,angular,directory,rp, &
        face_widths=widths(:,plan%rslot),face_directions=directions(plan%rslot),sources=sources)
      call yy_staggered_build(plan%tangent,comm,patch,yy_face_location,bn,nn,radial,angular,directory,tp, &
        face_widths=widths(:,plan%tslot),face_directions=directions(plan%tslot),sources=sources)
    else
      call yy_staggered_build(plan%radial,comm,patch,yy_face_location,bn,nn,radial,angular,directory,rp, &
        radial_scalar=.true.,sources=sources)
      call yy_staggered_build(plan%tangent,comm,patch,yy_face_location,bn,nn,radial,angular,directory,tp,sources=sources)
    end if
    plan%covered(plan%rslot)=plan%radial%covered
    plan%covered(plan%tslot)=plan%tangent%covered
  end subroutine

  subroutine yy_ct_face_exchange(plan,radial_samples,tangent_samples,values)
    type(yy_ct_face_plan),intent(inout) :: plan
    double precision,intent(in) :: radial_samples(:),tangent_samples(:)
    double precision,intent(out) :: values(:)
    integer :: n,t
    if(size(values)/=size(plan%covered)) call edge_error(plan%radial%comm,'invalid face output size')
    call yy_staggered_exchange(plan%radial,radial_samples,plan%rvector)
    call yy_staggered_exchange(plan%tangent,tangent_samples,plan%tvector)
    values=0.d0
    do n=1,size(plan%rslot)
      t=plan%rslot(n)
      if(plan%covered(t)) values(t)=dot_product(plan%normals(:,t),plan%rvector(:,n))
    end do
    do n=1,size(plan%tslot)
      t=plan%tslot(n)
      if(plan%covered(t)) values(t)=dot_product(plan%normals(:,t),plan%tvector(:,n))
    end do
  end subroutine

  subroutine edge_error(comm,message)
    integer,intent(in) :: comm
    character(len=*),intent(in) :: message
    integer :: rank,ierr
    call MPI_COMM_RANK(comm,rank,ierr)
    write(*,'(a,i0,2a)') 'Yin-Yang CT coupling rank ',rank,': ',message
    call MPI_ABORT(comm,31,ierr)
  end subroutine

  subroutine yy_ct_edge_clear(plan)
    type(yy_ct_edge_plan),intent(inout) :: plan
    type(yy_ct_edge_plan) :: empty
    plan=empty
  end subroutine

  ! Positive-coordinate oriented edge, centered at position. Width is the
  ! coordinate width along direction (dr, dtheta or dphi), not arc length.
  pure subroutine yy_ct_edge_quadrature(patch,direction,position,width,points,weights)
    integer,intent(in) :: patch,direction
    double precision,intent(in) :: position(3),width
    double precision,intent(out) :: points(3,2),weights(3,2)
    double precision :: frame(3,3),jacobian
    integer :: q
    do q=1,2
      points(:,q)=position
      points(direction,q)=position(direction)+(2*q-3)*width/(2.d0*sqrt(3.d0))
      call yy_staggered_basis(points(2,q),points(3,q),patch,frame)
      jacobian=1.d0
      if(direction==2) jacobian=points(1,q)
      if(direction==3) jacobian=points(1,q)*sin(points(2,q))
      weights(:,q)=0.5d0*width*jacobian*frame(:,direction)
    end do
  end subroutine

  subroutine yy_ct_edge_build(plan,comm,patch,bn,nn,radial,angular,directory,centers,widths,directions, &
      radial_extrapolate,native_midpoint,sources,covariant_indices)
    type(yy_ct_edge_plan),intent(inout) :: plan
    integer,intent(in) :: comm,patch,bn(3),nn(3),directory(:,:),directions(:)
    double precision,intent(in) :: radial(0:),angular(2,2),centers(:,:),widths(:)
    logical,optional,intent(in) :: radial_extrapolate,native_midpoint
    procedure(yy_staggered_sources),optional :: sources
    integer,intent(in),optional :: covariant_indices(:,:)
    double precision,allocatable :: points(:,:)
    integer,allocatable :: idmap(:)
    double precision :: pos(3,2),weights(3,2),r,step(2),frame(3,3),jacobian
    integer :: n,nt,c,rank,ierr,g,ig,idx,ns,nq
    logical :: midpoint
    call yy_ct_edge_clear(plan)
    nt=size(directions)
    if(size(centers,1)/=3.or.size(centers,2)/=nt.or.size(widths)/=nt) &
      call edge_error(comm,'invalid receiver array shapes')
    if(any(directions<1).or.any(directions>3).or.any(widths<=0.d0).or. &
      .not.all(ieee_is_finite(widths))) call edge_error(comm,'invalid edge direction or width')
    if(present(covariant_indices)) then
      if(size(covariant_indices,1)/=3.or.size(covariant_indices,2)/=nt.or.present(sources)) &
        call edge_error(comm,'invalid fixed-grid covariant edge map')
      call yy_ct_covariant_build(plan%samples,comm,patch,bn,nn,angular,directory,covariant_indices,directions)
      allocate(plan%covered(nt));plan%covered=.true.;plan%covariant=.true.
      return
    end if
    ! Native UCT supplies midpoint approximations, not exact line averages.
    ! Select quadrature once at plan construction; the exchange kernel is shared.
    midpoint=.false.;if(present(native_midpoint))midpoint=native_midpoint
    nq=2;if(midpoint)nq=1
    allocate(points(3,nq*nt),plan%line_weights(3,nq,nt),plan%covered(nt))
    do n=1,nt
      if(midpoint)then
        c=directions(n)
        call yy_staggered_basis(centers(2,n),centers(3,n),patch,frame)
        jacobian=1.d0
        if(c==2)jacobian=centers(1,n)
        if(c==3)jacobian=centers(1,n)*sin(centers(2,n))
        points(:,n)=centers(:,n)
        plan%line_weights(:,1,n)=widths(n)*jacobian*frame(:,c)
      else
        call yy_ct_edge_quadrature(patch,directions(n),centers(:,n),widths(n),pos,weights)
        points(:,2*n-1:2*n)=pos;plan%line_weights(:,:,n)=weights
      end if
    end do
    call yy_staggered_build(plan%samples,comm,patch,yy_edge_location,bn,nn,radial,angular,directory,points, &
      edge_radial_extrapolate=radial_extrapolate,sources=sources)
    ns=size(plan%samples%request,2)
    allocate(plan%donor_length(ns),plan%scaled(ns),plan%vectors(3,nq*nt))
    if(present(sources)) then
      plan%donor_length=1.d0
    else
      call MPI_COMM_RANK(comm,rank,ierr)
      allocate(idmap(maxval(directory(4,:))));idmap=0
      do n=1,size(directory,2)
        if(directory(5,n)==rank) idmap(directory(4,n))=n
      end do
      step=(angular(:,2)-angular(:,1))/nn(2:3)
      do n=1,ns
        g=plan%samples%request(1,n);ig=idmap(g);c=plan%samples%request(5,n)
        idx=directory(1,ig)*bn(1)+plan%samples%request(2,n)
        if(c==1) then
          plan%donor_length(n)=radial(idx+1)-radial(idx)
        else
          r=radial(idx+1)
          if(c==2) then
            plan%donor_length(n)=r*step(1)
          else
            ! xy magnitude is invariant under Yin-Yang rotation only after
            ! converting back to the donor patch; use its angular index instead.
            idx=directory(2,ig)*bn(2)+plan%samples%request(3,n)
            plan%donor_length(n)=r*sin(angular(1,1)+(idx+1)*step(1))*step(2)
          end if
        end if
      end do
    end if
    if(any(plan%donor_length<=0.d0)) call edge_error(comm,'nonpositive donor edge length')
    do n=1,nt
      plan%covered(n)=all(plan%samples%covered(nq*(n-1)+1:nq*n))
    end do
  end subroutine

  ! Donor input is the native dt*length*E_tangent. Divide only by length,
  ! reconstruct dt*E, then apply the plan quadrature. Runtime UCT uses midpoint
  ! quadrature on BOTH donors and receivers. Zero dt is safe.
  ! All ranks call, including those with zero receivers. No runtime allocation.
  subroutine yy_ct_edge_exchange(plan,donor_integrals,receiver_integrals)
    type(yy_ct_edge_plan),intent(inout) :: plan
    double precision,intent(in) :: donor_integrals(:)
    double precision,intent(out) :: receiver_integrals(:)
    integer :: n,q,nq
    if(plan%covariant) then
      call yy_staggered_scalar_exchange(plan%samples,donor_integrals,receiver_integrals)
      return
    end if
    nq=size(plan%line_weights,2)
    if(size(donor_integrals)/=size(plan%scaled).or.size(receiver_integrals)/=size(plan%covered)) &
      call edge_error(plan%samples%comm,'edge exchange shapes disagree with plan')
    plan%scaled=donor_integrals/plan%donor_length
    call yy_staggered_exchange(plan%samples,plan%scaled,plan%vectors)
    receiver_integrals=0.d0
    do n=1,size(plan%covered)
      if(.not.plan%covered(n)) cycle
      do q=1,nq
        receiver_integrals(n)=receiver_integrals(n)+ &
          dot_product(plan%line_weights(:,q,n),plan%vectors(:,nq*(n-1)+q))
      end do
    end do
  end subroutine

  ! Lowest-order tensor-product edge 1-form on the donor chart. The charts
  ! share radial faces. A receiving radial edge only needs a bilinear average;
  ! an angular arc lies on one donor radial node and may cross donor cells.
  subroutine yy_ct_covariant_build(samples,comm,patch,bn,nn,angular,directory,indices,directions)
    type(yy_staggered_table),intent(out) :: samples
    integer,intent(in) :: comm,patch,bn(3),nn(3),directory(:,:),indices(:,:),directions(:)
    double precision,intent(in) :: angular(2,2)
    type angular_stencil
      integer,allocatable :: sites(:,:)
      double precision,allocatable :: weights(:)
    end type
    type(angular_stencil),allocatable :: cache(:,:,:)
    integer,allocatable :: ends(:),sites(:,:),side(:),pos(:)
    double precision,allocatable :: weights(:)
    integer :: n,i,j,k,c,s,q,first,last
    allocate(cache(3,4,0:maxval(nn(2:3))),ends(0:size(directions)),side(size(directions)),pos(size(directions)))
    ends(0)=0
    do n=1,size(directions)
      c=directions(n);j=indices(2,n);k=indices(3,n)
      if(c/=2.and.(j==0.or.j==nn(2))) then
        s=merge(1,2,j==0);q=k
      else if(c/=3.and.(k==0.or.k==nn(3))) then
        s=merge(3,4,k==0);q=j
      else
        call edge_error(comm,'covariant edge is outside an angular seam')
      end if
      side(n)=s;pos(n)=q
      associate(slot=>cache(c,s,q))
      if(.not.allocated(slot%sites)) call covariant_angular_weights(comm,nn(2:3),angular,c,j,k,slot%sites,slot%weights)
      ends(n)=ends(n-1)+size(slot%weights)
      end associate
    end do
    allocate(sites(4,ends(size(directions))),weights(ends(size(directions))))
    do n=1,size(directions)
      c=directions(n);i=indices(1,n)
      first=ends(n-1)+1;last=ends(n)
      sites(1,first:last)=i-1
      sites(2:4,first:last)=cache(c,side(n),pos(n))%sites
      sites(2:3,first:last)=sites(2:3,first:last)-1
      weights(first:last)=cache(c,side(n),pos(n))%weights
    end do
    call yy_staggered_scalar_build(samples,comm,patch,bn,nn,directory,ends,sites,weights)
  end subroutine

  subroutine covariant_angular_weights(comm,nn,angular,c,j,k,sites,weights)
    integer,intent(in) :: comm,nn(2),c,j,k
    double precision,intent(in) :: angular(2,2)
    integer,allocatable,intent(out) :: sites(:,:)
    double precision,allocatable,intent(out) :: weights(:)
    double precision,parameter :: tie=1.d-12
    double precision :: dx(2),location(2),angles(2),sph(2),deriv(2),fraction(2),left,right,fixed
    double precision :: start,finish,center,halfwidth,target,sf,cf,potential(2),work(4),value
    double precision :: cut(2*sum(nn)+2)
    integer :: d,n,m,h,count,unique,p,offset,b(2),a,slot
    dx=(angular(:,2)-angular(:,1))/nn
    location=angular(:,1)+[j,k]*dx
    if(c==1) then
      call covariant_map(location,0,sph,deriv)
      call donor_cell(comm,nn,angular(:,1),dx,sph,b,fraction)
      allocate(sites(3,4),weights(4))
      do h=0,3
        a=mod(h,2);d=h/2
        sites(:,h+1)=[b(1)+a,b(2)+d,1]
        weights(h+1)=merge(fraction(1),1.d0-fraction(1),a==1)*merge(fraction(2),1.d0-fraction(2),d==1)
      end do
      return
    end if
    d=c-1
    left=location(d)-dx(d);right=location(d);fixed=location(3-d)
    cut(1:2)=[left,right];count=2
    do n=1,nn(1)-1
      ! Donor cos(theta) is sin(theta_receiver)*sin(phi_receiver).
      target=angular(1,1)+n*dx(1)
      call covariant_roots(0.d0,sin(fixed),-cos(target),left,right,potential,m)
      do h=1,m
        count=count+1;cut(count)=potential(h)
      end do
    end do
    do n=1,nn(2)-1
      target=angular(2,1)+n*dx(2);sf=sin(target);cf=cos(target)
      if(d==1) then
        call covariant_roots(-cf,-cos(fixed)*sf,0.d0,left,right,potential,m)
      else
        call covariant_roots(-sin(fixed)*sf,0.d0,-cos(fixed)*cf,left,right,potential,m)
      end if
      do h=1,m
        angles=location;angles(d)=potential(h)
        call covariant_map(angles,d,sph,deriv)
        if(abs(sph(2)-target)>1.d-10) cycle
        count=count+1;cut(count)=potential(h)
      end do
    end do
    do n=2,count
      value=cut(n);m=n-1
      do while(m>=1)
        if(cut(m)<=value) exit
        cut(m+1)=cut(m);m=m-1
      end do
      cut(m+1)=value
    end do
    unique=1
    do n=2,count
      if(cut(n)-cut(unique)<=tie) cycle
      unique=unique+1;cut(unique)=cut(n)
    end do
    allocate(sites(3,4*(unique-1)),weights(4*(unique-1)))
    do n=1,unique-1
      start=cut(n);finish=cut(n+1);center=.5d0*(start+finish);halfwidth=.5d0*(finish-start)
      angles=location;angles(d)=center
      call covariant_map(angles,d,sph,deriv)
      call donor_cell(comm,nn,angular(:,1),dx,sph,b,fraction)
      work=0.d0
      do p=1,size(nodes)
        angles(d)=center+halfwidth*nodes(p)
        call covariant_map(angles,d,sph,deriv)
        fraction=(sph-angular(:,1))/dx-b
        if(any(fraction< -1.d-9).or.any(fraction>1.d0+1.d-9)) call edge_error(comm,'unresolved covariant edge crossing')
        deriv=halfwidth*gauss(p)*deriv/dx
        work=work+[deriv(1)*(1.d0-fraction(2)),deriv(1)*fraction(2), &
          deriv(2)*(1.d0-fraction(1)),deriv(2)*fraction(1)]
      end do
      offset=4*(n-1)
      sites(:,offset+1)=[b(1)+1,b(2),2]
      sites(:,offset+2)=[b(1)+1,b(2)+1,2]
      sites(:,offset+3)=[b(1),b(2)+1,3]
      sites(:,offset+4)=[b(1)+1,b(2)+1,3]
      weights(offset+1:offset+4)=work
    end do
  end subroutine

  ! Exact arc crossings on a uniform angular lattice. The spherical arc
  ! length bounds its theta range, and the donor chart excludes either pole.
  ! Restrict candidate grid lines to this local neighborhood.
  subroutine yy_ct_covariant_cuts(comm,angles,d,left,right,nn,angular,cuts)
    integer,intent(in) :: comm,d,nn(2)
    double precision,intent(in) :: angles(2),left,right,angular(2,2)
    double precision,allocatable,intent(out) :: cuts(:)
    double precision :: dx(2),at(2),sph(2),deriv(2),span(2),fixed
    double precision :: target,sf,cf,roots(2),value
    double precision,allocatable :: work(:)
    integer :: low(2),high(2),axis,i,j,n,m,last,count
    dx=(angular(:,2)-angular(:,1))/nn
    at=angles
    at(d)=0.5d0*(left+right)
    fixed=angles(3-d)
    call covariant_map(at,d,sph,deriv)
    span(1)=0.5d0*(right-left)
    span(2)=span(1)/minval(sin(angular(1,:)))
    low=max(1,floor((sph-span-angular(:,1))/dx))
    high=min(nn-1,ceiling((sph+span-angular(:,1))/dx))
    allocate(work(2+2*sum(max(0,high-low+1))))
    work(1:2)=[left,right];count=2
    do axis=1,2
      do i=low(axis),high(axis)
        target=angular(axis,1)+i*dx(axis)
        if(axis==1) then
          call covariant_roots(0.d0,sin(fixed),-cos(target),left,right,roots,m)
        else
          sf=sin(target);cf=cos(target)
          if(d==1) then
            call covariant_roots(-cf,-cos(fixed)*sf,0.d0,left,right,roots,m)
          else
            call covariant_roots(-sin(fixed)*sf,0.d0,-cos(fixed)*cf,left,right,roots,m)
          end if
        end if
        do j=1,m
          at(d)=roots(j)
          call covariant_map(at,d,sph,deriv)
          if(abs(sph(axis)-target)>1.d-10) cycle
          count=count+1;work(count)=roots(j)
        end do
      end do
    end do
    do n=2,count
      value=work(n);m=n-1
      do while(m>=1)
        if(work(m)<=value) exit
        work(m+1)=work(m);m=m-1
      end do
      work(m+1)=value
    end do
    last=1
    do n=2,count-1
      if(work(n)-work(last)<=1.d-12.or.right-work(n)<=1.d-12) cycle
      last=last+1;work(last)=work(n)
    end do
    if(right<=left) call edge_error(comm,'invalid receiving covariant arc')
    cuts=[work(:last),right]
  end subroutine

  pure subroutine yy_ct_covariant_point(c,point,t,donor,tangent)
    integer,intent(in) :: c
    double precision,intent(in) :: point(3),t
    double precision,intent(out) :: donor(3),tangent(3)
    double precision :: at(3)
    at=point;at(c)=t
    call covariant_map(at(2:3),c-1,donor(2:3),tangent(2:3))
    donor(1)=at(1)
    tangent(1)=merge(1.d0,0.d0,c==1)
  end subroutine

  ! One oriented receiving segment inside one actual donor cell. Eight
  ! tensor-product weights per donor direction are unnecessary: each
  ! component has four incident edges, one per pair of transverse sides.
  subroutine yy_ct_covariant_weights(comm,c,point,left,right,lo,hi,w)
    integer,intent(in) :: comm,c
    double precision,intent(in) :: point(3),left,right,lo(3),hi(3)
    double precision,intent(out) :: w(4,3)
    double precision :: xyz(3),vel(3),q(3),factor(3),mid,halfwidth
    integer :: n,d,a,b,h,t1,t2
    w=0.d0;mid=0.5d0*(left+right);halfwidth=0.5d0*(right-left)
    do n=1,size(nodes)
      call yy_ct_covariant_point(c,point,mid+halfwidth*nodes(n),xyz,vel)
      q=(xyz-lo)/(hi-lo)
      if(any(q< -1.d-8).or.any(q>1.d0+1.d-8)) call edge_error(comm,'unresolved adaptive covariant edge crossing')
      q=max(0.d0,min(1.d0,q))
      factor=halfwidth*gauss(n)*vel/(hi-lo)
      do d=1,3
        if(factor(d)==0.d0) cycle
        t1=mod(d,3)+1;t2=mod(d+1,3)+1
        do h=0,3
          a=mod(h,2);b=h/2
          w(h+1,d)=w(h+1,d)+factor(d)*merge(q(t1),1.d0-q(t1),a==1)*merge(q(t2),1.d0-q(t2),b==1)
        end do
      end do
    end do
  end subroutine

  subroutine donor_cell(comm,nn,first,dx,sph,b,fraction)
    integer,intent(in) :: comm,nn(2)
    double precision,intent(in) :: first(2),dx(2),sph(2)
    integer,intent(out) :: b(2)
    double precision,intent(out) :: fraction(2)
    double precision :: t(2)
    t=(sph-first)/dx
    if(any(t< -1.d-9).or.any(t>nn+1.d-9)) call edge_error(comm,'covariant edge lies outside the donor chart')
    t=max(0.d0,min(dble(nn),t));b=min(floor(t),nn-1)
    fraction=t-b
  end subroutine

  pure subroutine covariant_map(angles,d,sph,deriv)
    integer,intent(in) :: d
    double precision,intent(in) :: angles(2)
    double precision,intent(out) :: sph(2),deriv(2)
    double precision :: st,ct,sp,cp,x,y,z,xd,yd,zd,h2
    st=sin(angles(1));ct=cos(angles(1));sp=sin(angles(2));cp=cos(angles(2))
    x=-st*cp;y=ct;z=st*sp;h2=x*x+y*y
    sph=[atan2(sqrt(h2),z),atan2(y,x)]
    deriv=0.d0
    select case(d)
    case(1)
      xd=-ct*cp;yd=-st;zd=ct*sp
    case(2)
      xd=st*sp;yd=0.d0;zd=st*cp
    case default
      return
    end select
    deriv=[-zd/sqrt(h2),(x*yd-y*xd)/h2]
  end subroutine

  pure subroutine covariant_roots(a,b,c,left,right,roots,n)
    double precision,intent(in) :: a,b,c,left,right
    double precision,intent(out) :: roots(2)
    integer,intent(out) :: n
    double precision,parameter :: pi=acos(-1.d0)
    double precision :: radius,phase,turn,q0,q
    integer :: s,m
    radius=sqrt(a*a+b*b);n=0
    if(radius<1.d-14.or.abs(c)>radius+1.d-14) return
    phase=atan2(b,a);turn=acos(max(-1.d0,min(1.d0,-c/radius)))
    do s=-1,1,2
      q0=phase+s*turn
      do m=-1,1
        q=q0+2.d0*pi*m
        if(q<=left+1.d-13.or.q>=right-1.d-13) cycle
        n=n+1;roots(n)=q
      end do
    end do
  end subroutine

  ! Face-index convention: face(i,j,k,c) is the upper c-face of cell(i,j,k).
  ! Only angular ghost cells at selected physical patch sides are constrained.
  ! theta slabs first (phi interior), then phi slabs including theta corners.
  ! Existing tangential ghost faces and active-boundary normal faces are inputs.
  ! Radial physical ghosts and same-patch inter-block ghosts are not modified.
  subroutine yy_ct_close_ghosts(array_lo,active_lo,active_hi,ghost_lo,ghost_hi,sides,faces,area,status)
    integer,intent(in) :: array_lo(3),active_lo(3),active_hi(3),ghost_lo(3),ghost_hi(3)
    logical,intent(in) :: sides(2,2)
    double precision,intent(inout) :: faces(array_lo(1):,array_lo(2):,array_lo(3):,:)
    double precision,intent(in) :: area(array_lo(1):,array_lo(2):,array_lo(3):,:)
    integer,intent(out) :: status
    integer :: i,j,k,side,jlo,jhi,start,finish,stride,lo(3),hi(3),upper(4),pass
    double precision :: transverse,flux
    status=1
    lo=ghost_lo;hi=ghost_hi
    if(any(active_lo>active_hi).or.any(lo>active_lo).or.any(hi<active_hi)) return
    if(any(array_lo>lo-1).or.any(shape(faces)/=shape(area))) return
    upper=ubound(faces)
    if(any(hi>upper(1:3))) return
    if(size(faces,4)/=3) return
    ! Validate the complete input footprint before any writes (atomic failure).
    do pass=1,2
    do side=1,2
      if(.not.sides(side,1)) cycle
      start=active_lo(2)-1;finish=lo(2);stride=-1
      if(side==2) then
        start=active_hi(2)+1;finish=hi(2);stride=1
      end if
      do j=start,finish,stride
        do k=active_lo(3),active_hi(3)
          do i=active_lo(1),active_hi(1)
            if(pass==1) then
              if(.not.valid_cell(i,j,k)) return
              cycle
            end if
            transverse=area(i,j,k,1)*faces(i,j,k,1)-area(i-1,j,k,1)*faces(i-1,j,k,1) &
              +area(i,j,k,3)*faces(i,j,k,3)-area(i,j,k-1,3)*faces(i,j,k-1,3)
            if(side==1) then
              flux=area(i,j,k,2)*faces(i,j,k,2)+transverse
              faces(i,j-1,k,2)=flux/area(i,j-1,k,2)
            else
              flux=area(i,j-1,k,2)*faces(i,j-1,k,2)-transverse
              faces(i,j,k,2)=flux/area(i,j,k,2)
            end if
          end do
        end do
      end do
    end do
    jlo=active_lo(2);jhi=active_hi(2)
    if(sides(1,1)) jlo=lo(2)
    if(sides(2,1)) jhi=hi(2)
    do side=1,2
      if(.not.sides(side,2)) cycle
      start=active_lo(3)-1;finish=lo(3);stride=-1
      if(side==2) then
        start=active_hi(3)+1;finish=hi(3);stride=1
      end if
      do k=start,finish,stride
        do j=jlo,jhi
          do i=active_lo(1),active_hi(1)
            if(pass==1) then
              if(.not.valid_cell(i,j,k)) return
              cycle
            end if
            transverse=area(i,j,k,1)*faces(i,j,k,1)-area(i-1,j,k,1)*faces(i-1,j,k,1) &
              +area(i,j,k,2)*faces(i,j,k,2)-area(i,j-1,k,2)*faces(i,j-1,k,2)
            if(side==1) then
              flux=area(i,j,k,3)*faces(i,j,k,3)+transverse
              faces(i,j,k-1,3)=flux/area(i,j,k-1,3)
            else
              flux=area(i,j,k-1,3)*faces(i,j,k-1,3)-transverse
              faces(i,j,k,3)=flux/area(i,j,k,3)
            end if
          end do
        end do
      end do
    end do
    end do ! validation pass, then correction pass
    status=0
  contains
    logical function valid_cell(i,j,k) result(valid)
      integer,intent(in) :: i,j,k
      double precision :: areas(6),values(6)
      areas=[area(i,j,k,1),area(i-1,j,k,1),area(i,j,k,2), &
        area(i,j-1,k,2),area(i,j,k,3),area(i,j,k-1,3)]
      values=[faces(i,j,k,1),faces(i-1,j,k,1),faces(i,j,k,2), &
        faces(i,j-1,k,2),faces(i,j,k,3),faces(i,j,k-1,3)]
      valid=all(ieee_is_finite(areas)).and.all(ieee_is_finite(values)).and.all(areas>0.d0)
    end function
  end subroutine
end module
