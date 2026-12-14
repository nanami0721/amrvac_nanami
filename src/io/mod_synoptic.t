!> Offline global longitude-latitude maps from a spherical or Yin-Yang MHD snapshot.
module mod_synoptic
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_comm_lib, only: mpistop
  use mod_constants, only: const_RSun, dpi
  use mod_geometry, only: coordinate, spherical, yinyang
  use mod_global_parameters
  use mod_physics, only: physics_type
  use mod_synoptic_shell, only: synoptic_shell, shell_names, shell_units
  use mod_synoptic_white, only: synoptic_white

  implicit none
  private
  public :: synoptic_prepare, synoptic_run

  integer, parameter :: max_radii=128, num_fields=size(shell_names)
  double precision, parameter :: unset_radius=-huge(1.d0)
  character(len=12), parameter :: white_names(5)=[character(len=12) :: 'B','pB','B_nrgf','pB_nrgf','sample_count']
  character(len=32), parameter :: white_units(5)=[character(len=32) :: &
       'mean solar disk brightness','mean solar disk brightness','1','1','1']

  character(len=std_len) :: map_mode='shell', map_prefix='synoptic_', map_radius_unit='Rsun'
  character(len=std_len) :: map_variables(num_fields)=''
  double precision :: map_radii(max_radii)=unset_radius, map_observer_lat=0.d0, map_median_window=0.d0
  integer :: map_nlon=360, map_nlat=180, map_nviews=360, map_npa=720
  logical :: map_nrgf=.true.

  double precision, allocatable :: radii_code(:), radii_sun(:)
  integer, allocatable :: shell_ids(:)
  logical :: want_shell, want_white
  namelist /synopticlist/ map_mode,map_prefix,map_radii,map_radius_unit,map_variables,map_nlon,map_nlat, &
       map_observer_lat,map_nviews,map_npa,map_nrgf,map_median_window

contains

  !> Read overlays after the base parameters and the snapshot's unit system have been loaded.
  subroutine synoptic_prepare()
    integer :: u, ios, i, j, nr, nv
    integer(kind=8) :: ncell
    double precision :: solar_radius_code, tol
    character(len=std_len) :: message

    if(.not.convert.or.restart_from_file==undefined) call mpistop('synoptic_mpi requires offline snapshot conversion')
    if(ndim/=3.or.ndir/=3.or.physics_type/='mhd'.or.(coordinate/=spherical.and.coordinate/=yinyang)) &
      call mpistop('synoptic_mpi requires 3D spherical or Yin-Yang MHD')
    if(firstprocess.or.reset_grid.or.reset_time.or.reset_it.or.level_io>0.or. &
         level_io_min/=1.or.level_io_max/=nlevelshi) &
      call mpistop('synoptic_mpi requires the original snapshot time and AMR tree')
    {^IFTHREED
    if(coordinate==spherical) then
      tol=128.d0*epsilon(1.d0)*max(2.d0*dpi,abs(xprobmin3),abs(xprobmax3))
      if(abs(xprobmin2)>tol.or.abs(xprobmax2-dpi)>tol.or. &
           abs(xprobmax3-xprobmin3-2.d0*dpi)>tol.or..not.periodB(3)) &
        call mpistop('synoptic_mpi requires full latitude and periodic 360-degree longitude')
    else
      tol=128.d0*epsilon(1.d0)*dpi
      if(xprobmin2>0.25d0*dpi+tol.or.xprobmax2<0.75d0*dpi-tol.or. &
           xprobmin3> -0.75d0*dpi+tol.or.xprobmax3<0.75d0*dpi-tol) &
        call mpistop('synoptic_mpi requires whole-sphere coverage from the Yin-Yang pair')
    end if
    }

    do i=1,size(par_files)
      open(newunit=u,file=trim(par_files(i)),status='old',action='read',iostat=ios,iomsg=message)
      if(ios/=0) call mpistop('synoptic_mpi: '//trim(par_files(i))//' '//trim(message))
      read(u,synopticlist,iostat=ios,iomsg=message)
      close(u)
      if(ios>0) call mpistop('synopticlist: '//trim(par_files(i))//' '//trim(message))
    end do

    map_mode=lowercase(map_mode)
    want_shell=map_mode=='shell'.or.map_mode=='both'
    want_white=map_mode=='whitelight'.or.map_mode=='both'
    if(.not.(want_shell.or.want_white)) call mpistop('synopticlist: map_mode must be shell, whitelight or both')
    if(len_trim(map_prefix)==0) call mpistop('synopticlist: map_prefix must not be empty')
    if(map_nlon<1.or.map_nlat<1) call mpistop('synopticlist: map_nlon and map_nlat must be positive')
    ncell=int(map_nlon,8)*int(map_nlat,8)

    nr=count(map_radii/=unset_radius)
    if(nr==0) call mpistop('synopticlist: set one or more positive map_radii')
    if(any(.not.ieee_is_finite(map_radii(:nr))).or.any(map_radii(:nr)<=0.d0)) &
      call mpistop('synopticlist: specify contiguous positive, finite map_radii')
    do i=2,nr
      if(any(map_radii(:i-1)==map_radii(i))) call mpistop('synopticlist: duplicate map_radii')
    end do
    if(.not.ieee_is_finite(unit_length).or.unit_length<=0.d0) call mpistop('synoptic_mpi: invalid unit_length')
    if(.not.ieee_is_finite(unit_time).or.unit_time<=0.d0) call mpistop('synoptic_mpi: invalid unit_time')
    solar_radius_code=const_RSun/(unit_length*merge(100.d0,1.d0,SI_unit))
    select case(lowercase(map_radius_unit))
    case('rsun')
      radii_sun=map_radii(:nr)
      radii_code=radii_sun*solar_radius_code
    case('code')
      radii_code=map_radii(:nr)
      radii_sun=radii_code/solar_radius_code
    case default
      call mpistop('synopticlist: map_radius_unit must be Rsun or code')
    end select
    if(any(.not.ieee_is_finite(radii_code)).or.any(.not.ieee_is_finite(radii_sun)).or. &
         any(radii_code<=0.d0).or.any(radii_sun<=0.d0)) call mpistop('synopticlist: map_radii exceed representable range')
    if(want_shell) then
      tol=128.d0*epsilon(1.d0)*max(1.d0,abs(xprobmin1),abs(xprobmax1))
      if(any(radii_code<xprobmin1-tol).or.any(radii_code>xprobmax1+tol)) &
        call mpistop('synopticlist: shell radii must lie inside the radial domain')
      if(all(map_variables=='')) map_variables(:4)=[character(len=9) :: 'ne','vr','T','Br']
      nv=count(map_variables/='')
      allocate(shell_ids(nv))
      do i=1,nv
        do j=1,num_fields
          if(lowercase(map_variables(i))==lowercase(shell_names(j))) exit
        end do
        if(j>num_fields) call mpistop('synopticlist: invalid map_variables entry '//trim(map_variables(i)))
        if(any(shell_ids(:i-1)==j)) call mpistop('synopticlist: duplicate map_variables entry '//trim(map_variables(i)))
        shell_ids(i)=j
      end do
      if(ncell>int(huge(1),8)/nv) call mpistop('synopticlist: shell map exceeds MPI element count')
    end if

    if(want_white) then
      if(any(radii_code<=solar_radius_code).or.any(radii_code>=xprobmax1)) &
        call mpistop('synopticlist: white-light radii must be between 1 Rsun and outer face')
      if(.not.ieee_is_finite(map_observer_lat).or.abs(map_observer_lat)>90.d0) &
        call mpistop('synopticlist: map_observer_lat must be within [-90,90] degrees')
      if(map_nviews<1.or.map_npa<1) call mpistop('synopticlist: map_nviews and map_npa must be positive')
      if(.not.ieee_is_finite(map_median_window).or.map_median_window<0.d0.or.map_median_window>180.d0) &
        call mpistop('synopticlist: map_median_window must be within [0,180] degrees')
      if(ncell>int(huge(1),8)/merge(5,3,map_nrgf)) call mpistop('synopticlist: white-light map exceeds MPI element count')
      if(int(map_nviews,8)*int(map_npa,8)>=int(huge(1),8)) call mpistop('synopticlist: white-light ray index exceeds range')
    end if
  end subroutine synoptic_prepare

  !> Run both collective samplers for each requested radius. Only world rank zero serializes maps.
  subroutine synoptic_run()
    double precision, allocatable :: lon(:),lat(:),values(:,:,:)
    character(len=12) :: names(5)
    character(len=32) :: units(5)
    integer :: i, ir, rank, nv, ios

    if(.not.allocated(radii_code)) call mpistop('synoptic_mpi requires offline snapshot conversion')
    call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierrmpi)
    allocate(lon(map_nlon),lat(map_nlat),stat=ios)
    if(ios/=0) call mpistop('synoptic_mpi: cannot allocate angular coordinates')
    lon=[((dble(i)-0.5d0)*(360.d0/map_nlon),i=1,map_nlon)]
    lat=[(-90.d0+(dble(i)-0.5d0)*(180.d0/map_nlat),i=1,map_nlat)]

    if(want_shell) then
      allocate(values(map_nlon,map_nlat,size(shell_ids)),stat=ios)
      if(ios/=0) call mpistop('synoptic_mpi: cannot allocate shell map')
      do ir=1,size(radii_code)
        call synoptic_shell(radii_code(ir),lon,lat,shell_ids,values)
        if(rank==0) call write_map('shell',ir,shell_names(shell_ids),shell_units(shell_ids),values)
      end do
      deallocate(values)
    end if

    if(want_white) then
      nv=merge(5,3,map_nrgf)
      names=white_names
      units=white_units
      names(nv)=white_names(5)
      units(nv)=white_units(5)
      allocate(values(map_nlon,map_nlat,nv),stat=ios)
      if(ios/=0) call mpistop('synoptic_mpi: cannot allocate white-light map')
      do ir=1,size(radii_code)
        call synoptic_white(radii_code(ir),lon,lat,map_observer_lat,map_nviews,map_npa,map_nrgf,map_median_window,values)
        if(rank==0) call write_map('whitelight',ir,names(:nv),units(:nv),values)
      end do
    end if
  end subroutine synoptic_run

  subroutine write_map(map_kind,ir,names,units,values)
    character(len=*), intent(in) :: map_kind, names(:), units(:)
    integer, intent(in) :: ir
    double precision, intent(in) :: values(:,:,:)
    character(len=std_len+64) :: filename
    character(len=32) :: snapshot
    character(len=3) :: radius_index
    integer :: u, ios, extent(6), j, n
    double precision :: spacing(3)

    if(snapshotini>=0.and.snapshotini<=9999) then
      write(snapshot,'(i4.4)') snapshotini
    else
      write(snapshot,'(i0)') snapshotini
    end if
    write(radius_index,'(i3.3)') ir
    filename=trim(map_prefix)//trim(snapshot)//'_'//map_kind//'_r'//radius_index//'.vti'
    open(newunit=u,file=trim(filename),status='replace',action='write',iostat=ios)
    if(ios/=0) call mpistop('synoptic_mpi: cannot open '//trim(filename))

    extent=[0,map_nlon,0,map_nlat,0,0]
    spacing=[360.d0/map_nlon,180.d0/map_nlat,1.d0]
    write(u,'(a)',err=900) '<?xml version="1.0"?>'
    write(u,'(a)',err=900) '<VTKFile type="ImageData" version="0.1" byte_order="LittleEndian">'
    write(u,'(a,6(1x,i0),a,3(1x,es24.16e3),a)',err=900) &
         '<ImageData Origin="0 -90 0" WholeExtent="',extent,'" Spacing="',spacing,'">'
    write(u,'(a)',err=900) '<FieldData>'
    call real_metadata(u,'time_code',global_time)
    call real_metadata(u,'time_seconds',global_time*unit_time)
    call real_metadata(u,'radius_code',radii_code(ir))
    call real_metadata(u,'radius_Rsun',radii_sun(ir))
    call string_metadata(u,'map_kind',map_kind)
    call string_metadata(u,'source_geometry',trim(geometry_name))
    call string_metadata(u,'coordinates','global longitude, latitude')
    call string_metadata(u,'longitude_units','degree')
    call string_metadata(u,'latitude_units','degree')
    if(map_kind=='whitelight') then
      call real_metadata(u,'observer_lat_deg',map_observer_lat)
      call integer_metadata(u,'nviews',map_nviews)
      call integer_metadata(u,'npa',map_npa)
      call integer_metadata(u,'nrgf',merge(1,0,map_nrgf))
      call real_metadata(u,'median_window_deg',map_median_window)
      call string_metadata(u,'position_angle','north through east')
      call string_metadata(u,'white_sample_geometry','plane-of-sky tangent coordinates')
      call string_metadata(u,'white_aggregation','median over rays from both limbs')
    end if
    do n=1,size(names)
      call string_metadata(u,'units_'//trim(names(n)),trim(units(n)))
    end do
    write(u,'(a)',err=900) '</FieldData>'
    write(u,'(a,6(1x,i0),a)',err=900) '<Piece Extent="',extent,'">'
    write(u,'(a)',err=900) '<CellData>'
    do n=1,size(names)
      write(u,'(a,a,a)',err=900) '<DataArray type="Float64" Name="',trim(names(n)),'" format="ascii">'
      do j=1,map_nlat
        write(u,'(*(1x,es24.16e3))',err=900) values(:,j,n)
      end do
      write(u,'(a)',err=900) '</DataArray>'
    end do
    write(u,'(a)',err=900) '</CellData>','</Piece>','</ImageData>','</VTKFile>'
    close(u,iostat=ios)
    if(ios/=0) call mpistop('synoptic_mpi: cannot close '//trim(filename))
    write(*,'(a)') 'Synoptic map: '//trim(filename)
    return
900 call mpistop('synoptic_mpi: cannot write '//trim(filename))
  end subroutine write_map

  subroutine real_metadata(u,name,value)
    integer, intent(in) :: u
    character(len=*), intent(in) :: name
    double precision, intent(in) :: value
    write(u,'(a,a,a)',err=900) '<DataArray type="Float64" Name="',name,'" NumberOfTuples="1" format="ascii">'
    write(u,'(es24.16e3)',err=900) value
    write(u,'(a)',err=900) '</DataArray>'
    return
900 call mpistop('synoptic_mpi: cannot write metadata '//name)
  end subroutine real_metadata

  subroutine integer_metadata(u,name,value)
    integer, intent(in) :: u, value
    character(len=*), intent(in) :: name
    write(u,'(a,a,a)',err=900) '<DataArray type="Int32" Name="',name,'" NumberOfTuples="1" format="ascii">'
    write(u,'(i0)',err=900) value
    write(u,'(a)',err=900) '</DataArray>'
    return
900 call mpistop('synoptic_mpi: cannot write metadata '//name)
  end subroutine integer_metadata

  subroutine string_metadata(u,name,value)
    integer, intent(in) :: u
    character(len=*), intent(in) :: name, value
    integer :: i
    ! VTK XML stores ASCII string arrays as zero-terminated byte sequences.
    write(u,'(a,a,a)',err=900) '<Array type="String" Name="',name,'" NumberOfTuples="1" format="ascii">'
    write(u,'(*(1x,i0))',err=900) (iachar(value(i:i)),i=1,len(value)),0
    write(u,'(a)',err=900) '</Array>'
    return
900 call mpistop('synoptic_mpi: cannot write metadata '//name)
  end subroutine string_metadata

  pure function lowercase(input) result(output)
    character(len=*), intent(in) :: input
    character(len=len(input)) :: output
    integer :: i, ch
    output=input
    do i=1,len_trim(input)
      ch=iachar(input(i:i))
      if(ch>=iachar('A').and.ch<=iachar('Z')) output(i:i)=achar(ch+iachar('a')-iachar('A'))
    end do
  end function lowercase

end module mod_synoptic
