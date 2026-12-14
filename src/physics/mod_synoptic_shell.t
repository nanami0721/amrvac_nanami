module mod_synoptic_shell
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
  use mod_global_parameters
  use mod_geometry, only: coordinate, spherical, yinyang
  use mod_comm_lib, only: mpistop
  use mod_physics, only: physics_type, phys_get_rho, phys_get_v, phys_get_ei, phys_get_pthermal
  use mod_eos, only: eos
  use mod_yinyang_rays, only: yy_local
  use mod_yinyang, only: yy_synoptic_frozen_halos
  use mod_b0, only: b1_frozen_center
  implicit none
  private
  public :: synoptic_shell, shell_names, shell_units

  integer, parameter :: frho=1, fne=2, fnh=3, fvr=4, fvt=5, fvp=6, ft=7, fp=8, fe=9
  integer, parameter :: fbr=10, fbt=11, fbp=12, fbmag=13, fbeta=14, fmass=15, nf=fmass
  ! The namelist reader resolves these names once, before sampling any radius.
  character(len=9), parameter :: shell_names(nf)=[character(len=9) :: &
       'rho','ne','nH','vr','vtheta','vphi','T','pth','eint','Br','Btheta','Bphi','Bmag','beta','mass_flux']
  character(len=12), parameter :: shell_units(nf)=[character(12) :: &
       'g cm^-3','cm^-3','cm^-3','km s^-1','km s^-1','km s^-1','K','dyn cm^-2','erg cm^-3', &
       'G','G','G','G','1','g cm^-2 s^-1']
  double precision, parameter :: shell_tol=128.d0*epsilon(1.d0)

contains

  ! All ranks participate. The caller supplies synchronized conserved cell states and their
  ! ghosts. Longitude and latitude are in degrees, radius is in simulation units, and only
  ! the output on MPI_COMM_WORLD rank zero contains the complete shell.
  subroutine synoptic_shell(radius,lon,lat,fids,values)
    double precision,intent(in) :: radius,lon(:),lat(:)
    integer,intent(in) :: fids(:)
    double precision,intent(out),contiguous :: values(:,:,:)

    if(ndim/=3) call mpistop('synoptic shells require three spatial dimensions')
    {^IFTHREED
    call sample_shell_3d(radius,lon,lat,fids,values)
    }
  end subroutine synoptic_shell

  {^IFTHREED
  subroutine sample_shell_3d(radius,lon,lat,fids,values)
    double precision,intent(in) :: radius,lon(:),lat(:)
    integer,intent(in) :: fids(:)
    double precision,intent(out),contiguous :: values(:,:,:)
    integer :: nlon,nlat,npoint,rank,n,k,g,i,j,p,patch,idx(2),nang(2),a,b,owner
    integer,allocatable :: counts(:),received(:),bins(:,:),next_leaf(:),first(:),next_point(:)
    double precision,allocatable :: lower(:,:),upper(:,:),theta(:),phi(:),angles(:,:),reduced(:,:)
    double precision :: dmin(3),dmax(3),eps(3),extent(3),local(3),basis(3,3),probe(3)
    double precision :: r,radial_probe,seam,width(2),largest(2)
    logical :: need(nf),is_yy
    type(state),allocatable,target :: frozen(:)

    nlon=size(lon)
    nlat=size(lat)
    if(any(shape(values)/=[nlon,nlat,size(fids)]).or.size(values,kind=8)==0_8) &
      call mpistop('synoptic shell: invalid output shape')
    if(size(values,kind=8)>int(huge(1),8)) call mpistop('synoptic shell: MPI count overflow')
    npoint=nlon*nlat
    if(physics_type/='mhd'.or.ndir/=3.or.(coordinate/=spherical.and.coordinate/=yinyang)) &
      call mpistop('synoptic shells require 3D MHD spherical or Yin-Yang coordinates')
    if(.not.ieee_is_finite(radius).or..not.all(ieee_is_finite(lon)).or..not.all(ieee_is_finite(lat))) &
      call mpistop('synoptic shell: nonfinite radius or angle')
    if(any(abs(lat)>90.d0)) call mpistop('synoptic shell: latitude outside [-90,90] degrees')

    if(any(fids<1).or.any(fids>nf)) call mpistop('synoptic shell: invalid field index')
    need=.false.
    do n=1,size(fids)
      need(fids(n))=.true.
    end do
    if(need(fe).and..not.associated(phys_get_ei)) call mpistop('synoptic shell: internal energy is unavailable')
    is_yy=coordinate==yinyang
    patch=merge(yy_patch,0,is_yy)
    dmin=[xprobmin1,xprobmin2,xprobmin3]
    dmax=[xprobmax1,xprobmax2,xprobmax3]
    extent=dmax-dmin
    eps=shell_tol*max(1.d0,abs(dmin),abs(dmax))
    if(radius<dmin(1)-eps(1).or.radius>dmax(1)+eps(1).or.radius<=0.d0) &
      call mpistop('synoptic shell: radius outside the radial domain')
    if(.not.is_yy) then
      if(abs(dmin(2))>eps(2).or.abs(dmax(2)-dpi)>eps(2).or.abs(extent(3)-2*dpi)>eps(3).or..not.periodB(3)) &
        call mpistop('synoptic shells require full latitude and periodic 360-degree longitude')
    end if
    r=min(dmax(1),max(dmin(1),radius))
    radial_probe=min(r+eps(1),dmax(1)-eps(1))
    call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierrmpi)

    ! Form a rank-local angular index of leaves crossing this shell. Insert each leaf once at
    ! the midpoint of its angular rectangle. A bucket at least as wide as the largest leaf
    ! then needs only its immediate neighbors to find every possible containing leaf.
    allocate(lower(3,igridstail_active),upper(3,igridstail_active))
    allocate(next_leaf(igridstail_active),first(igridstail_active),source=0)
    largest=0.d0
    do k=1,igridstail_active
      g=igrids_active(k)
      lower(:,k)=rnode(rpxmin1_:rpxmin3_,g)
      upper(:,k)=rnode(rpxmax1_:rpxmax3_,g)
      if(radial_probe<lower(1,k).or.radial_probe>=upper(1,k)) cycle
      largest=max(largest,upper(2:3,k)-lower(2:3,k))
    end do
    nang=1
    if(all(largest>0.d0)) nang=max(1,min([nlat,nlon],int(extent(2:3)/largest)))
    width=extent(2:3)/dble(nang)
    allocate(bins(nang(1),nang(2)),source=0)
    do k=1,igridstail_active
      if(radial_probe<lower(1,k).or.radial_probe>=upper(1,k)) cycle
      idx=angular_bin(0.5d0*(lower(2:3,k)+upper(2:3,k)),dmin(2:3),width,nang)
      next_leaf(k)=bins(idx(1),idx(2))
      bins(idx(1),idx(2))=k
    end do

    allocate(counts(npoint),received(npoint),next_point(npoint),source=0)
    allocate(angles(2,npoint),theta(nlat),phi(nlon))
    theta=(90.d0-lat)*(dpi/180.d0)
    phi=modulo(lon,360.d0)*(dpi/180.d0)
    do j=1,nlat
      do i=1,nlon
        p=i+(j-1)*nlon
        if(is_yy) then
          basis=spherical_basis(theta(j),phi(i))
          local=basis(:,1)
          seam=local(1)*abs(local(1))+(local(2)**2-local(3)**2)
          if((seam>=-shell_tol).neqv.(patch==0)) cycle
          local=yy_local(local,patch)
          angles(:,p)=[atan2(norm2(local(1:2)),local(3)),atan2(local(2),local(1))]
        else
          angles(:,p)=[theta(j),dmin(3)+modulo(phi(i)-dmin(3),extent(3))]
        end if
        if(any(angles(:,p)<dmin(2:3)-eps(2:3)).or.any(angles(:,p)>dmax(2:3)+eps(2:3))) cycle
        angles(:,p)=min(dmax(2:3),max(dmin(2:3),angles(:,p)))
        ! One half-open convention at all internal faces, with a roundoff margin that
        ! is shared by both ranks and levels. Keep the outer physical face inclusive.
        probe=[radial_probe,min(angles(:,p)+eps(2:3),dmax(2:3)-eps(2:3))]
        idx=angular_bin(probe(2:3),dmin(2:3),width,nang)
        owner=0
        do b=max(1,idx(2)-1),min(nang(2),idx(2)+1)
          do a=max(1,idx(1)-1),min(nang(1),idx(1)+1)
            k=bins(a,b)
            do while(k/=0)
              if(all(probe>=lower(:,k)).and.all(probe<upper(:,k))) then
                owner=k
                counts(p)=counts(p)+1
              end if
              k=next_leaf(k)
            end do
          end do
        end do
        if(owner==0) cycle
        next_point(p)=first(owner)
        first(owner)=p
      end do
    end do

    call MPI_REDUCE(counts,received,npoint,MPI_INTEGER,MPI_SUM,0,MPI_COMM_WORLD,ierrmpi)
    if(rank==0) then
      do p=1,npoint
        if(received(p)==1) cycle
        i=1+mod(p-1,nlon)
        j=1+(p-1)/nlon
        write(*,*) 'synoptic shell radius, longitude, latitude, owners: ',radius,lon(i),lat(j),received(p)
        call mpistop('synoptic shell: each sample must have exactly one active leaf owner')
      end do
    end if

    if(is_yy.and.yy_ct_experimental.and.stagger_grid.and.mhd_b1_split.and..not.b1_split_amr.and. &
       any(need(fbr:fbeta))) call yy_synoptic_frozen_halos(ps,frozen)
    values=0.d0
    do k=1,igridstail_active
      if(first(k)==0) cycle
      g=igrids_active(k)
      call sample_leaf(g,patch,is_yy,r,dmin,dmax,eps,lower(:,k),upper(:,k),need,fids, &
           theta,phi,angles,first(k),next_point,frozen,values)
    end do
    ! Keep the MPI send and receive buffers separate. Reuse one receive plane
    ! for all fields so the extra memory is independent of the field count.
    allocate(reduced(nlon,nlat))
    do n=1,size(fids)
      if(fids(n)/=fbeta) call check_finite(values(:,:,n),shell_names(fids(n)),lon,lat,radius,'before reduction')
      call MPI_REDUCE(values(:,:,n),reduced,npoint,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierrmpi)
      if(ierrmpi/=MPI_SUCCESS) call mpistop('synoptic shell: field reduction failed')
      if(rank==0) then
        if(fids(n)/=fbeta) call check_finite(reduced,shell_names(fids(n)),lon,lat,radius,'after reduction')
        values(:,:,n)=reduced
      end if
    end do
  end subroutine sample_shell_3d


  subroutine check_finite(plane,name,lon,lat,radius,stage)
    double precision,intent(in) :: plane(:,:),lon(:),lat(:),radius
    character(len=*),intent(in) :: name,stage
    integer :: i,j
    do j=1,size(plane,2)
      do i=1,size(plane,1)
        if(ieee_is_finite(plane(i,j))) cycle
        write(*,*) 'synoptic shell radius, longitude, latitude: ',radius,lon(i),lat(j)
        call mpistop('synoptic shell: nonfinite '//trim(name)//' '//stage)
      end do
    end do
  end subroutine check_finite

  pure function angular_bin(x,origin,width,nang) result(idx)
    double precision,intent(in) :: x(2),origin(2),width(2)
    integer,intent(in) :: nang(2)
    integer :: idx(2)
    idx=max(1,min(nang,1+int((x-origin)/width)))
  end function angular_bin

  subroutine sample_leaf(g,patch,is_yy,r,dmin,dmax,eps,lower,upper,need,fids, &
       theta,phi,angles,head,next_point,frozen,values)
    integer,intent(in) :: g,patch,fids(:),head,next_point(:)
    logical,intent(in) :: is_yy,need(nf)
    double precision,intent(in) :: r,dmin(3),dmax(3),eps(3),lower(3),upper(3)
    double precision,intent(in) :: theta(:),phi(:),angles(:,:)
    type(state),allocatable,intent(in) :: frozen(:)
    double precision,intent(inout) :: values(:,:,:)
    integer :: ixI^L,ixO^L,hx^L
    integer :: lo(3),hi(3),b0save,p,i,j,a,b,c,ia,ib,ic,ii(2,3)
    double precision :: frac(2,3),obs_basis(3,3),basis(3,3),f(nf),v(3),mag(3),vtan(3),btan(3)
    double precision :: rr,pressure,velocity,field,densitynum
    double precision :: rho(ixG^T),ne(ixG^T),nh(ixG^T),temp(ixG^T),pth(ixG^T),ei(ixG^T),vel(ixG^T,ndir)
    double precision,allocatable :: frozen_center(:,:,:,:)
    logical :: physical(3),need_b,need_v
    type(state),pointer :: saved_block

    ixImin1=ixGlo1
    ixImin2=ixGlo2
    ixImin3=ixGlo3
    ixImax1=ixGhi1
    ixImax2=ixGhi2
    ixImax3=ixGhi3
    lo=[ixMlo1,ixMlo2,ixMlo3]
    hi=[ixMhi1,ixMhi2,ixMhi3]
    ! Pole faces and radial walls use one-sided linear stencils. Longitude
    ! is periodic on a full sphere, and Yin-Yang angular ghosts are exchanged.
    physical=[.not.periodB(1),.not.is_yy,.false.]
    where (.not.physical.or.lower>dmin+eps) lo=max([ixGlo1,ixGlo2,ixGlo3],lo-1)
    where (.not.physical.or.upper<dmax-eps) hi=min([ixGhi1,ixGhi2,ixGhi3],hi+1)
    ixOmin1=lo(1)
    ixOmin2=lo(2)
    ixOmin3=lo(3)
    ixOmax1=hi(1)
    ixOmax2=hi(2)
    ixOmax3=hi(3)

    saved_block=>block
    b0save=b0i
    block=>ps(g)
    b0i=0
    need_v=any(need(fvr:fvp)).or.need(fmass)
    need_b=any(need(fbr:fbeta))
    if(need(frho).or.need(fmass)) call phys_get_rho(block%w,block%x,ixI^L,ixO^L,rho)
    if(need(fne).or.need(fnh)) call eos%get_ne_nH(ixI^L,ixO^L,block%w,block%x,ne,nh)
    if(need_v) call phys_get_v(block%w,block%x,ixI^L,ixO^L,vel)
    ! FI computes T from the thermal pressure. PI/LTE read synchronized EOS
    ! cell values through the same read-only interface used for diagnostics.
    if(need(ft)) call eos%get_Te(block%w,block%x,ixI^L,ixO^L,temp)
    if(need(fp).or.need(fbeta)) call phys_get_pthermal(block%w,block%x,ixI^L,ixO^L,pth)
    if(need(fe)) ei(ixO^S)=phys_get_ei(block%w,ixI^L,ixO^L)
    if(allocated(frozen)) then
      allocate(frozen_center(ixO^S,3))
      call b1_frozen_center(frozen(g),ixO^L,frozen_center)
      ! Keep checkpoint centers when the bordering frozen faces already
      ! match the exchanged representation, including valid saved halos.
      do c=1,3
        hx^L=ixO^L-kr(c,^D);
        where(frozen(g)%ws(ixO^S,c)==block%B01s(ixO^S,c).and. &
              frozen(g)%ws(hx^S,c)==block%B01s(hx^S,c))
          frozen_center(ixO^S,c)=block%B01(ixO^S,c)
        end where
      end do
    end if

    ! Normalize after interpolation. SI input units convert to the same cgs output.
    rr=unit_density*merge(1.d-3,1.d0,SI_unit)
    pressure=unit_pressure*merge(1.d1,1.d0,SI_unit)
    velocity=unit_velocity*merge(1.d-3,1.d-5,SI_unit)
    field=unit_magneticfield*merge(1.d4,1.d0,SI_unit)
    densitynum=unit_numberdensity*merge(1.d-6,1.d0,SI_unit)
    call bracket(r,block%x(lo(1):hi(1),ixMlo2,ixMlo3,1),lo(1),ii(:,1),frac(:,1))
    p=head
    do while(p/=0)
      i=1+mod(p-1,size(phi))
      j=1+(p-1)/size(phi)
      obs_basis=spherical_basis(theta(j),phi(i))
      call bracket(angles(1,p),block%x(ixMlo1,lo(2):hi(2),ixMlo3,2),lo(2),ii(:,2),frac(:,2))
      call bracket(angles(2,p),block%x(ixMlo1,ixMlo2,lo(3):hi(3),3),lo(3),ii(:,3),frac(:,3))
      f=0.d0
      vtan=0.d0
      btan=0.d0
      do c=1,2
        ic=ii(c,3)
        do b=1,2
          ib=ii(b,2)
          basis=spherical_basis(block%x(ixMlo1,ib,ic,2),block%x(ixMlo1,ib,ic,3))
          do a=1,2
            ia=ii(a,1)
            call accumulate(frac(a,1)*frac(b,2)*frac(c,3),ia,ib,ic,basis)
          end do
        end do
      end do
      f(fvt)=dot_product(yy_local(vtan,patch),obs_basis(:,2))
      f(fvp)=dot_product(yy_local(vtan,patch),obs_basis(:,3))
      f(fbt)=dot_product(yy_local(btan,patch),obs_basis(:,2))
      f(fbp)=dot_product(yy_local(btan,patch),obs_basis(:,3))
      f(fbmag)=norm2(f(fbr:fbp))
      if(need(fbeta)) then
        if(f(fbmag)==0.d0) then
          f(fbeta)=ieee_value(0.d0,ieee_quiet_nan)
        else
          f(fbeta)=(2.d0*f(fp)/f(fbmag))/f(fbmag)
        end if
      end if

      f(frho)=f(frho)*rr
      f(fne:fnh)=f(fne:fnh)*densitynum
      f(fvr:fvp)=f(fvr:fvp)*velocity
      f(ft)=f(ft)*unit_temperature
      f(fp:fe)=f(fp:fe)*pressure
      f(fbr:fbmag)=f(fbr:fbmag)*field
      f(fmass)=f(frho)*f(fvr)*1.d5
      values(i,j,:)=f(fids)
      p=next_point(p)
    end do
    block=>saved_block
    b0i=b0save

  contains

    subroutine accumulate(weight,ix,iy,iz,cell_basis)
      double precision,intent(in) :: weight,cell_basis(3,3)
      integer,intent(in) :: ix,iy,iz
      if(weight==0.d0) return
      if(need(frho).or.need(fmass)) f(frho)=f(frho)+weight*rho(ix,iy,iz)
      if(need(fne)) f(fne)=f(fne)+weight*ne(ix,iy,iz)
      if(need(fnh)) f(fnh)=f(fnh)+weight*nh(ix,iy,iz)
      if(need(ft)) f(ft)=f(ft)+weight*temp(ix,iy,iz)
      if(need(fp).or.need(fbeta)) f(fp)=f(fp)+weight*pth(ix,iy,iz)
      if(need(fe)) f(fe)=f(fe)+weight*ei(ix,iy,iz)
      ! Radial components are scalar fields on the sphere. Interpolate the
      ! tangential vectors in Cartesian coordinates to avoid basis jumps.
      if(need_v) then
        v=vel(ix,iy,iz,:)
        f(fvr)=f(fvr)+weight*v(1)
        vtan=vtan+weight*(v(2)*cell_basis(:,2)+v(3)*cell_basis(:,3))
      end if
      if(need_b) then
        mag=block%w(ix,iy,iz,iw_mag(1:3))
        if(B0field) then
          if(allocated(frozen_center).and. &
             (ix<ixMlo1.or.ix>ixMhi1.or.iy<ixMlo2.or.iy>ixMhi2.or.iz<ixMlo3.or.iz>ixMhi3)) then
            mag=mag+block%B00(ix,iy,iz,1:3,0)+frozen_center(ix,iy,iz,:)
          else
            mag=mag+block%B0(ix,iy,iz,1:3,0)
          end if
        end if
        f(fbr)=f(fbr)+weight*mag(1)
        btan=btan+weight*(mag(2)*cell_basis(:,2)+mag(3)*cell_basis(:,3))
      end if
    end subroutine accumulate
  end subroutine sample_leaf

  pure subroutine bracket(at,centers,offset,ix,w)
    double precision,intent(in) :: at,centers(:)
    integer,intent(in) :: offset
    integer,intent(out) :: ix(2)
    double precision,intent(out) :: w(2)
    integer :: left,right,mid
    if(size(centers)==1) then
      ix=offset
      w=[1.d0,0.d0]
      return
    end if
    left=1
    right=size(centers)
    do while(right-left>1)
      mid=(left+right)/2
      if(at>=centers(mid)) then
        left=mid
      else
        right=mid
      end if
    end do
    ix=[left,right]+offset-1
    w(2)=(at-centers(left))/(centers(right)-centers(left))
    w(1)=1.d0-w(2)
  end subroutine bracket

  pure function spherical_basis(theta,phi) result(basis)
    double precision,intent(in) :: theta,phi
    double precision :: basis(3,3),s,c,sp,cp
    s=sin(theta)
    c=cos(theta)
    sp=sin(phi)
    cp=cos(phi)
    basis(:,1)=[s*cp,s*sp,c]
    basis(:,2)=[c*cp,c*sp,-s]
    basis(:,3)=[-sp,cp,0.d0]
  end function spherical_basis
  }

end module mod_synoptic_shell
