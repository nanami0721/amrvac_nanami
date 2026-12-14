! Orthographic white-light synoptic maps from rings sampled on one snapshot.
module mod_synoptic_white
  use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_is_finite
  use mod_global_parameters
  use mod_comm_lib, only: mpistop
  implicit none
  private
  public :: synoptic_white

  {^IFTHREED
  double precision, parameter :: angle_step=dpi/180.d0, turn=2*dpi
  double precision, parameter :: roundoff=64*epsilon(one)
  double precision, parameter :: thomson_tol=1.d-9, nrgf_floor=1.d-8

  type white_leaf
    double precision,allocatable :: r(:),theta(:),phi(:),mu(:),sn(:),cs(:),ne(:,:,:)
    double precision :: center(3),extent
  end type white_leaf
  }

contains

  subroutine synoptic_white(radius,lon,lat,observer_lat,nviews,npa,nrgf,window,values)
    {^IFTHREED
    use mod_geometry, only: coordinate,spherical,yinyang
    use mod_physics, only: physics_type
    use mod_yinyang_rays, only: yy_ray_cell
    }
    double precision,intent(in) :: radius,lon(:),lat(:),observer_lat,window
    integer,intent(in) :: nviews,npa
    logical,intent(in) :: nrgf
    double precision,intent(out) :: values(:,:,:)
    {^IFTHREED
    type(white_leaf),allocatable :: cache(:)
    type(yy_ray_cell),allocatable :: cells(:)
    double precision,allocatable :: offset(:,:),local(:,:,:),total(:,:,:),rings(:,:,:)
    double precision,allocatable :: pa_lon(:),pa_lat(:)
    logical,allocatable :: has_longitude(:)
    double precision :: scale,tilt,pa,phase,center,spread,area
    double precision :: tangent(3)
    integer :: rank,patch,ch,nc,first,nbatch,count_views,slot,v,p,i

    if((coordinate/=spherical.and.coordinate/=yinyang).or.physics_type/='mhd') &
      call mpistop('white synoptic requires 3D spherical MHD')
    if(.not.yinyang_enabled) then
      if(abs(xprobmin2)>roundoff.or.abs(xprobmax2-dpi)>roundoff.or. &
         abs(xprobmax3-xprobmin3-turn)>roundoff) call mpistop('white synoptic requires a full spherical domain')
    end if
    scale=unit_length*merge(100.d0,one,SI_unit)
    if(.not.ieee_is_finite(radius).or.radius<=const_Rsun/scale.or.radius>=xprobmax1) &
      call mpistop('white synoptic radius must be above 1 Rsun and below the outer boundary')
    if(.not.ieee_is_finite(observer_lat).or.abs(observer_lat)>90.d0) call mpistop('white synoptic observer latitude')
    if(.not.ieee_is_finite(window).or.window<zero.or.window>180.d0) call mpistop('white synoptic window width')
    if(nviews<1.or.npa<1.or.2_8*nviews*npa>=huge(1)) call mpistop('white synoptic ring sampling size')
    if(size(lon)<1.or.size(lat)<1.or.int(size(lon),8)*size(lat)>=huge(1)) call mpistop('white synoptic map size')
    nc=merge(4,2,nrgf)
    if(any(shape(values)/=[size(lon),size(lat),nc+1])) call mpistop('white synoptic output shape')
    do i=1,size(lon)
      if(abs(lon(i)-360.d0*(i-half)/size(lon))>360*roundoff) call mpistop('white synoptic longitude centers')
    end do
    do i=1,size(lat)
      if(abs(lat(i)-180.d0*(i-half)/size(lat)+90.d0)>360*roundoff) call mpistop('white synoptic latitude centers')
    end do
    tilt=observer_lat*angle_step
    patch=merge(yy_patch,0,yinyang_enabled)
    call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierrmpi)
    allocate(cache(igridstail),cells(2*(block_nx1+block_nx2+block_nx3)+24))
    do i=1,igridstail
      call load_leaf(cache(i),igrids(i))
    end do
    allocate(offset(2,npa),pa_lon(npa),pa_lat(npa),has_longitude(npa))
    do p=1,npa
      pa=turn*(p-half)/npa
      offset(:,p)=radius*[-sin(pa),cos(pa)]
      ! World unit tangent at the observer's zero longitude. Rotation
      ! by the view azimuth adds that angle to longitude only.
      tangent=[-sin(tilt)*cos(pa),-sin(pa),cos(tilt)*cos(pa)]
      area=hypot(tangent(1),tangent(2))
      has_longitude(p)=area>roundoff
      pa_lon(p)=zero
      if(has_longitude(p)) pa_lon(p)=atan2(tangent(2),tangent(1))/angle_step
      pa_lat(p)=atan2(tangent(3),area)/angle_step
    end do

    ! Reduce whole rings in batches. NRGF must see the global ring from
    ! both patches before either channel is normalized.
    nbatch=min(nviews,max(1,32768/npa))
    allocate(local(2,npa,nbatch),total(2,npa,nbatch))
    if(rank==0) allocate(rings(nc,npa,nviews))
    do first=1,nviews,nbatch
      count_views=min(nbatch,nviews-first+1)
      do slot=1,count_views
        v=first+slot-1
        phase=turn*(v-1)/nviews
        if(yinyang_enabled) then
          call trace_view(cache,patch,radius,phase,tilt,offset,scale,cells=cells,brightness=local(:,:,slot))
        else
          call trace_view(cache,patch,radius,phase,tilt,offset,scale,xprobmin3,cells,local(:,:,slot))
        end if
      end do
      call MPI_REDUCE(local,total,2*npa*count_views,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierrmpi)
      if(rank/=0) cycle
      if(any(.not.ieee_is_finite(total(:,:,1:count_views)))) call mpistop('white synoptic: nonfinite brightness')
      rings(1:2,:,first:first+count_views-1)=total(:,:,1:count_views)
      if(.not.nrgf) cycle
      do slot=1,count_views
        v=first+slot-1
        do ch=1,2
          center=sum(total(ch,:,slot))/npa
          spread=sqrt(sum((total(ch,:,slot)-center)**2)/npa)
          rings(ch+2,:,v)=zero
          if(spread>nrgf_floor*maxval(abs(total(ch,:,slot)))) rings(ch+2,:,v)=(total(ch,:,slot)-center)/spread
        end do
      end do
    end do
    if(rank==0) call map_rings(rings,lon,lat,pa_lon,pa_lat,has_longitude,window,values)
    }
    {^IFONED
    call mpistop('white synoptic requires 3D spherical MHD')
    }
    {^IFTWOD
    call mpistop('white synoptic requires 3D spherical MHD')
    }
  end subroutine synoptic_white

  {^IFTHREED

  subroutine load_leaf(cache,g)
    use mod_eos, only: eos
    use mod_thermal_emission, only: build_sph_intersection_faces
    type(white_leaf),intent(out) :: cache
    integer,intent(in) :: g
    integer :: ixI^L,ixO^L
    double precision :: ne(ixG^T),nh(ixG^T)
    double precision :: rlo,rhi,rmid,t,p,width

    ^D&ixImin^D=ixglo^D\
    ^D&ixImax^D=ixghi^D\
    ^D&ixOmin^D=ixmlo^D\
    ^D&ixOmax^D=ixmhi^D\
    call build_sph_intersection_faces(ixI^L,ixO^L,ps(g)%x,ps(g)%dx(ixI^S,1:3),cache%r,cache%theta,cache%phi)
    cache%mu=cos(cache%theta)
    cache%sn=sin(cache%phi)
    cache%cs=cos(cache%phi)
    block=>ps(g)
    call eos%get_ne_nH(ixI^L,ixO^L,ps(g)%w,ps(g)%x,ne,nh)
    if(any(.not.ieee_is_finite(ne(ixO^S)))) call mpistop('white synoptic: nonfinite electron density')
    cache%ne=max(zero,ne(ixO^S))*unit_numberdensity*merge(1.d-6,one,SI_unit)

    ! Bound the whole leaf by a sphere. The angular distance from the
    ! center is at most the straight path in (theta,phi) coordinates.
    rlo=cache%r(ixOmin1)
    rhi=cache%r(ixOmax1+1)
    rmid=half*(rlo+rhi)
    t=half*(cache%theta(ixOmin2)+cache%theta(ixOmax2+1))
    p=half*(cache%phi(ixOmin3)+cache%phi(ixOmax3+1))
    width=min(dpi,half*hypot(cache%theta(ixOmax2+1)-cache%theta(ixOmin2), &
                             cache%phi(ixOmax3+1)-cache%phi(ixOmin3)))
    cache%center=rmid*[sin(t)*cos(p),sin(t)*sin(p),cos(t)]
    cache%extent=sqrt((rhi-rmid)**2+4*rhi*rmid*sin(half*width)**2)+roundoff*rhi
  end subroutine load_leaf

  subroutine trace_view(cache,patch,radius,phase,tilt,offset,scale,first_phi,cells,brightness)
    use mod_thermal_emission, only: yy_thomson
    use mod_yinyang_rays, only: yy_local,yy_ray_cell,yy_ray_trace
    type(white_leaf),intent(in) :: cache(:)
    integer,intent(in) :: patch
    double precision,intent(in) :: radius,phase,tilt,offset(:,:),scale
    double precision,optional,intent(in) :: first_phi
    type(yy_ray_cell),intent(out) :: cells(:)
    double precision,intent(out) :: brightness(:,:)
    double precision :: axes(3,2),direction(3),origin(3),xy(2)
    double precision :: center_distance,angle,arc,step,extent,a,b,ne,coarse(2)
    integer :: npa,leaf,first,last,j,p,n,k,i1,i2,i3
    logical :: fallback

    npa=size(offset,2)
    step=turn/npa
    axes(:,1)=yy_local([-sin(phase),cos(phase),zero],patch)
    axes(:,2)=yy_local([-sin(tilt)*cos(phase),-sin(tilt)*sin(phase),cos(tilt)],patch)
    direction=yy_local(-[cos(tilt)*cos(phase),cos(tilt)*sin(phase),sin(tilt)],patch)
    ! The first axis above is heliographic west. Tangent PA starts at
    ! north and increases toward east, so offset(1,:) is -r*sin(PA).
    brightness=zero
    do leaf=1,size(cache)
      associate(c=>cache(leaf))
      xy=matmul(c%center,axes)
      extent=c%extent
      center_distance=hypot(xy(1),xy(2))
      if(abs(radius-center_distance)>extent) cycle
      first=1
      last=npa
      if(radius+center_distance>extent.and.center_distance>roundoff*radius) then
        ! Orthographic projection of the bounding sphere is a disk.
        ! Intersect it with the sampled ring to bound the PA indices.
        angle=atan2(-xy(1),xy(2))
        arc=acos(max(-one,min(one,(radius**2+center_distance**2-extent**2)/(2*radius*center_distance))))
        first=ceiling((angle-arc-roundoff)/step+half)
        last=floor((angle+arc+roundoff)/step+half)
        last=min(last,first+npa-1)
      end if
      do j=first,last
        p=1+modulo(j-1,npa)
        origin=matmul(axes,offset(:,p))
        call yy_ray_trace(origin,direction,patch,c%r,c%theta,c%phi,c%mu,c%sn,c%cs, &
                          zero,.true.,cells,n,fallback,first_phi)
        do k=1,n
          i1=cells(k)%index(1)
          i2=cells(k)%index(2)
          i3=cells(k)%index(3)
          ne=c%ne(i1,i2,i3)
          if(ne<=zero) cycle
          a=cells(k)%first
          b=cells(k)%last
          coarse=zero
          call yy_thomson(a,b,radius,ne,scale,coarse)
          call refine_thomson(a,b,radius,ne,scale,coarse,0,brightness(:,p))
        end do
      end do
      end associate
    end do
  end subroutine trace_view

  ! Different PA rays can split the same uniform medium at different
  ! angular faces. Control the kernel quadrature error before normalizing
  ! by what can be a very small physical variation around the ring.
  recursive subroutine refine_thomson(a,b,radius,ne,scale,coarse,depth,brightness)
    use mod_thermal_emission, only: yy_thomson
    double precision,intent(in) :: a,b,radius,ne,scale,coarse(2)
    integer,intent(in) :: depth
    double precision,intent(inout) :: brightness(2)
    double precision :: mid,left(2),right(2),fine(2),delta(2)

    mid=half*(a+b)
    left=zero
    right=zero
    call yy_thomson(a,mid,radius,ne,scale,left)
    call yy_thomson(mid,b,radius,ne,scale,right)
    fine=left+right
    delta=fine-coarse
    if(depth>=20.or.all(abs(delta)<=thomson_tol*abs(fine))) then
      brightness=brightness+fine+delta/15.d0
    else
      call refine_thomson(a,mid,radius,ne,scale,left,depth+1,brightness)
      call refine_thomson(mid,b,radius,ne,scale,right,depth+1,brightness)
    end if
  end subroutine refine_thomson

  subroutine map_rings(rings,lon,lat,pa_lon,pa_lat,has_longitude,window,values)
    double precision,intent(in) :: rings(:,:,:),lon(:),lat(:),pa_lon(:),pa_lat(:),window
    logical,intent(in) :: has_longitude(:)
    double precision,intent(out) :: values(:,:,:)
    integer,allocatable :: counts(:),starts(:),members(:)
    double precision,allocatable :: work(:)
    double precision :: dlon,dlat,azimuth,edge_tol,ulon,ulat
    integer :: nx,ny,nviews,npa,nc,pass,v,p,i,j,b,isample,l1,l2,b1,b2,n,m,k,q

    nx=size(lon)
    ny=size(lat)
    nc=size(rings,1)
    npa=size(rings,2)
    nviews=size(rings,3)
    dlon=360.d0/nx
    dlat=180.d0/ny
    edge_tol=360*roundoff
    allocate(counts(nx*ny),starts(nx*ny))
    ! Two passes over samples build the bin lists with one entry for every
    ! actual sample-to-bin assignment, including periodic window overlaps.
    do pass=1,2
      counts=0
      do v=1,nviews
        do p=1,npa
          if(.not.has_longitude(p)) cycle
          isample=(v-1)*npa+p
          azimuth=modulo(pa_lon(p)+360.d0*(v-1)/nviews,360.d0)
          if(window>zero) then
            l1=ceiling((azimuth-window-edge_tol-lon(1))/dlon)+1
            l2=floor((azimuth+window+edge_tol-lon(1))/dlon)+1
            l2=min(l2,l1+nx-1)
            b1=max(1,ceiling((pa_lat(p)-window-edge_tol-lat(1))/dlat)+1)
            b2=min(ny,floor((pa_lat(p)+window+edge_tol-lat(1))/dlat)+1)
          else
            ulon=azimuth/dlon
            ulat=(pa_lat(p)+90.d0)/dlat
            if(abs(ulon-nint(ulon))<=edge_tol/dlon) ulon=dble(nint(ulon))
            if(abs(ulat-nint(ulat))<=edge_tol/dlat) ulat=dble(nint(ulat))
            l1=1+modulo(floor(ulon),nx)
            l2=l1
            b1=min(ny,1+floor(ulat))
            b2=b1
          end if
          do j=b1,b2
            do i=l1,l2
              b=(j-1)*nx+1+modulo(i-1,nx)
              if(pass==2) members(starts(b)+counts(b))=isample
              counts(b)=counts(b)+1
            end do
          end do
        end do
      end do
      if(pass==1) then
        if(sum(int(counts,8))>=huge(1)) call mpistop('white synoptic: too many bin assignments')
        allocate(members(sum(counts)))
        starts(1)=1
        do b=2,size(starts)
          starts(b)=starts(b-1)+counts(b-1)
        end do
      end if
    end do
    allocate(work(maxval(counts)))
    values(:,:,1:nc)=ieee_value(zero,ieee_quiet_nan)
    do j=1,ny
      do i=1,nx
        b=(j-1)*nx+i
        n=counts(b)
        values(i,j,nc+1)=dble(n)
        if(n==0) cycle
        do k=1,nc
          do m=1,n
            q=members(starts(b)+m-1)-1
            work(m)=rings(k,1+mod(q,npa),1+q/npa)
          end do
          values(i,j,k)=median(work(:n))
        end do
      end do
    end do
  end subroutine map_rings

  double precision function median(work)
    double precision,intent(inout) :: work(:)
    integer :: n,m
    n=size(work)
    m=(n+1)/2
    median=select_value(work,m)
    if(mod(n,2)==0) median=half*median+half*select_value(work,m+1)
  end function median

  ! Partition only on the side containing the desired order statistic.
  double precision function select_value(work,k) result(value)
    double precision,intent(inout) :: work(:)
    integer,intent(in) :: k
    double precision :: pivot,temp
    integer :: lo,hi,i,j

    lo=1
    hi=size(work)
    do while(lo<hi)
      pivot=work(lo+(hi-lo)/2)
      i=lo
      j=hi
      do
        do while(work(i)<pivot)
          i=i+1
        end do
        do while(work(j)>pivot)
          j=j-1
        end do
        if(i>j) exit
        temp=work(i)
        work(i)=work(j)
        work(j)=temp
        i=i+1
        j=j-1
        if(i>j) exit
      end do
      if(k<=j) then
        hi=j
      else if(k>=i) then
        lo=i
      else
        exit
      end if
    end do
    value=work(k)
  end function select_value
  }

end module mod_synoptic_white
