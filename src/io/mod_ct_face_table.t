! Random access to native spherical CT face tables and their inner-wall data.
! The input contains face-normal field values in the simulation's code units.
module mod_ct_face_table
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_comm_lib, only: mpistop
  use mod_global_parameters
  implicit none
  private

{^IFTHREED
  public :: ct_face_table
  integer,parameter :: wall_padding=6
  integer(kind=8),parameter :: header_bytes=60_8, real_bytes=8_8

  type ct_face_level
    integer :: file_unit=0, origin(3), shape(3)
    double precision,allocatable :: wall(:,:,:)
  end type

  type ct_face_table
    private
    type(ct_face_level),allocatable :: levels(:)
    logical :: multilevel
    double precision :: bounds(6)
    character(len=:),allocatable :: fixed_face_path
  contains
    procedure :: load
    procedure :: read_block
    procedure :: read_inner_radial
    procedure :: wall_value
  end type
}

contains

{^IFTHREED
  subroutine load(self,directory,patch,multilevel,need_wall,legacy_source_shape,legacy_source_q)
    class(ct_face_table),intent(inout) :: self
    character(len=*),intent(in) :: directory,patch
    logical,intent(in) :: multilevel,need_wall
    integer,optional,intent(in) :: legacy_source_shape(3)
    double precision,optional,intent(in) :: legacy_source_q
    character(len=:),allocatable :: prefix,name
    character(len=24) :: suffix
    integer :: root(3),expected_shape(3),metadata_root(3),metadata_version
    integer :: l,n,u,status,scale,nlevels
    double precision :: bounds(6),metadata_bounds(6),expected_q,runtime_q
    logical :: has_geometry

    if(allocated(self%levels)) then
      do l=1,size(self%levels)
        if(self%levels(l)%file_unit/=0) close(self%levels(l)%file_unit)
      end do
      deallocate(self%levels)
    end if
    self%multilevel=multilevel
    prefix=trim(directory)//'/'//trim(patch)
    root=[domain_nx1,domain_nx2,domain_nx3]
    bounds=[xprobmin1,xprobmax1,xprobmin2,xprobmax2,xprobmin3,xprobmax3]
    self%bounds=bounds
    inquire(file=prefix//'-geometry.txt',exist=has_geometry)
    if(has_geometry) then
      open(newunit=u,file=prefix//'-geometry.txt',status='old',action='read',iostat=status)
      if(status/=0) call mpistop('Cannot open CT face-table geometry: '//prefix)
      read(u,*,iostat=status) metadata_version,metadata_root,expected_q,metadata_bounds
      close(u)
      if(status/=0) call mpistop('Cannot read CT face-table geometry: '//prefix)
      if(metadata_version/=1) call mpistop('Unsupported CT face-table geometry version: '//prefix)
      if(any(metadata_root/=root)) call mpistop('CT face-table geometry root differs from the runtime mesh')
      call check_bounds(metadata_bounds,bounds)
    else if(multilevel) then
      if(.not.present(legacy_source_shape).or..not.present(legacy_source_q)) &
        call mpistop('Missing CT face-table geometry for a multilevel dataset: '//prefix)
      if(any(modulo(legacy_source_shape,root)/=0)) call mpistop('CT face-table root must align with the legacy source grid')
      expected_q=legacy_source_q**(legacy_source_shape(1)/root(1))
    end if
    if(has_geometry.or.multilevel) then
      if(.not.ieee_is_finite(expected_q).or.expected_q<1.d0) call mpistop('Invalid CT face-table radial stretch')
      if(any(stretch_type(2:3)/=stretch_none)) call mpistop('CT face tables require uniform angular coordinates')
      select case(stretch_type(1))
      case(stretch_uni)
        runtime_q=qstretch_baselevel(1)
      case(stretch_none)
        runtime_q=1.d0
      case default
        call mpistop('Unsupported CT face-table radial stretching')
      end select
      if(.not.ieee_is_finite(runtime_q)) call mpistop('CT face-table runtime radial stretch must be finite')
      if(abs(runtime_q-expected_q)>32*epsilon(one)*expected_q) &
        call mpistop('CT face-table radial stretch differs from the prepared geometry')
    end if

    nlevels=1
    if(multilevel) then
      nlevels=refine_max_level
    else if(refine_max_level>1) then
      call mpistop('CT face-table refinement needs multilevel data')
    end if
    allocate(self%levels(nlevels))
    if(multilevel) then
      open(newunit=u,file=prefix//'-layout.txt',status='old',action='read',iostat=status)
      if(status/=0) call mpistop('Cannot open CT face-table layout: '//prefix)
      do l=1,nlevels
        associate(level=>self%levels(l))
          read(u,*,iostat=status) n,level%origin,level%shape
          if(status/=0) call mpistop('Cannot read CT face-table layout: '//prefix)
          if(n/=l) call mpistop('CT face-table layout level mismatch')
          scale=2**(l-1)
          expected_shape=root*scale
          if(any(level%origin<0).or.any(level%shape<=0).or.any(level%shape>expected_shape-level%origin)) &
            call mpistop('CT face-table prepared box lies outside the runtime mesh')
          if(l==1.and.(any(level%origin/=0).or.any(level%shape/=root))) &
            call mpistop('CT face-table prepared root differs from the runtime mesh')
        end associate
      end do
      close(u)
    else
      self%levels(1)%origin=0
      self%levels(1)%shape=root
    end if

    do l=1,nlevels
      suffix=''
      if(multilevel) write(suffix,'(a,i0)') '-l',l
      name=prefix//trim(suffix)//'.bin'
      if(multilevel) then
        call open_faces(self%levels(l),name,bounds)
      else
        ! A restart can restore all fixed native faces from its checkpoint.
        self%fixed_face_path=name
      end if
      if(need_wall) then
        name=prefix//'-wall'//trim(suffix)//'.bin'
        call load_wall(self%levels(l),name,root(2:3)*2**(l-1))
      end if
    end do
  end subroutine

  subroutine check_bounds(actual,expected)
    double precision,intent(in) :: actual(6),expected(6)
    if(.not.all(ieee_is_finite(actual))) call mpistop('Nonfinite CT face-table coordinates')
    if(maxval(abs(actual-expected))>1.d-12) call mpistop('CT face-table coordinates differ from the runtime mesh')
  end subroutine

  subroutine open_faces(level,name,bounds)
    type(ct_face_level),intent(inout) :: level
    character(len=*),intent(in) :: name
    double precision,intent(in) :: bounds(6)
    integer :: status,actual(3),c,shape(3)
    integer(kind=8) :: bytes,expected_bytes
    double precision :: header(6)
    open(newunit=level%file_unit,file=name,status='old',action='read',access='stream',form='unformatted',iostat=status)
    if(status/=0) call mpistop('Cannot open CT face table: '//name)
    read(level%file_unit,iostat=status) actual,header
    if(status/=0) call mpistop('Cannot read CT face-table header: '//name)
    if(any(actual/=level%shape)) call mpistop('CT face binary shape differs from its layout: '//name)
    call check_bounds(header,bounds)
    expected_bytes=header_bytes
    do c=1,3
      shape=level%shape
      shape(c)=shape(c)+1
      expected_bytes=expected_bytes+real_bytes*product(int(shape,8))
    end do
    inquire(unit=level%file_unit,size=bytes)
    if(bytes/=expected_bytes) call mpistop('CT face binary size differs from its layout: '//name)
  end subroutine

  subroutine load_wall(level,name,dims)
    type(ct_face_level),intent(inout) :: level
    character(len=*),intent(in) :: name
    integer,intent(in) :: dims(2)
    integer :: u,status
    integer(kind=8) :: bytes,expected_bytes
    open(newunit=u,file=name,status='old',action='read',access='stream',form='unformatted',iostat=status)
    if(status/=0) call mpistop('Cannot open CT tangential wall table: '//name)
    inquire(unit=u,size=bytes)
    expected_bytes=2*real_bytes*product(int(dims+2*wall_padding+1,8))
    if(bytes/=expected_bytes) call mpistop('CT tangential wall size differs from its geometry: '//name)
    allocate(level%wall(-wall_padding:dims(1)+wall_padding,-wall_padding:dims(2)+wall_padding,2:3))
    read(u,iostat=status) level%wall
    close(u)
    if(status/=0) call mpistop('Cannot read CT tangential wall table: '//name)
    if(.not.all(ieee_is_finite(level%wall))) call mpistop('Nonfinite CT tangential wall table: '//name)
  end subroutine

  subroutine block_start(level,s,start)
    type(ct_face_level),intent(in) :: level
    type(state),intent(in) :: s
    integer,intent(out) :: start(3)
    integer :: block_shape(3)
    block_shape=[block_nx1,block_nx2,block_nx3]
    start=([node(pig1_,s%igrid),node(pig2_,s%igrid),node(pig3_,s%igrid)]-1)*block_shape-level%origin
    if(any(start<0).or.any(start+block_shape>level%shape)) &
      call mpistop('CT face-table leaf outside the prepared physical region')
  end subroutine

  subroutine read_block(self,s)
    class(ct_face_table),intent(inout) :: self
    type(state),intent(inout) :: s
    integer :: c,j,k,start(3),shape(3),lo(3),hi(3),status
    integer(kind=8) :: offset,pos

    if(.not.self%multilevel.and.self%levels(1)%file_unit==0) &
      call open_faces(self%levels(1),self%fixed_face_path,self%bounds)
    associate(level=>self%levels(s%level))
      call block_start(level,s,start)
      offset=header_bytes+1
      s%ws=zero
      do c=1,3
        shape=level%shape
        shape(c)=shape(c)+1
        lo=[ixMlo1,ixMlo2,ixMlo3];hi=[ixMhi1,ixMhi2,ixMhi3];lo(c)=lo(c)-1
        do k=lo(3),hi(3)
          do j=lo(2),hi(2)
            pos=offset+real_bytes*(start(1)+int(shape(1),8)*(start(2)+j-lo(2)+int(shape(2),8)*(start(3)+k-lo(3))))
            read(level%file_unit,pos=pos,iostat=status) s%ws(lo(1):hi(1),j,k,c)
            if(status/=0) call mpistop('Cannot read CT face-table block')
          end do
        end do
        offset=offset+real_bytes*product(int(shape,8))
      end do
    end associate
  end subroutine

  subroutine read_inner_radial(self,s,radial)
    class(ct_face_table),intent(in) :: self
    type(state),intent(in) :: s
    double precision,intent(out) :: radial(ixMlo2:ixMhi2,ixMlo3:ixMhi3)
    integer :: j,k,start(3),shape(3),status
    integer(kind=8) :: pos
    associate(level=>self%levels(s%level))
      call block_start(level,s,start)
      shape=level%shape
      shape(1)=shape(1)+1
      do k=ixMlo3,ixMhi3
        do j=ixMlo2,ixMhi2
          pos=header_bytes+1 &
            +real_bytes*(start(1)+int(shape(1),8)*(start(2)+j-ixMlo2+int(shape(2),8)*(start(3)+k-ixMlo3)))
          read(level%file_unit,pos=pos,iostat=status) radial(j,k)
          if(status/=0) call mpistop('Cannot read CT face-table inner radial field')
        end do
      end do
    end associate
  end subroutine

  double precision function wall_value(self,s,j,k,c) result(value)
    class(ct_face_table),intent(in) :: self
    type(state),intent(in) :: s
    integer,intent(in) :: j,k,c
    double precision :: point(2),step(2),offset(2)
    integer :: ij(2)
    if(self%multilevel) then
      step=s%dx(ixMlo1,ixMlo2,ixMlo3,2:3)
      offset=[dble(j-ixMlo2),dble(k-ixMlo3)]
      offset(c-1)=offset(c-1)+half
      point=s%x(ixMlo1,ixMlo2,ixMlo3,2:3)+offset*step
      offset=half
      offset(c-1)=one
      ij=nint((point-[xprobmin2,xprobmin3])/step-offset)
    else
      ij=([node(pig2_,s%igrid),node(pig3_,s%igrid)]-1)*[block_nx2,block_nx3]+[j-ixMlo2,k-ixMlo3]
    end if
    if(.not.allocated(self%levels(s%level)%wall)) call mpistop('CT tangential wall table was not requested')
    associate(values=>self%levels(s%level)%wall)
      if(ij(1)<lbound(values,1).or.ij(1)>ubound(values,1).or.ij(2)<lbound(values,2).or.ij(2)>ubound(values,2)) &
        call mpistop('CT tangential wall interpolation lies outside the prepared halo')
      value=values(ij(1),ij(2),c)
    end associate
  end function
}
end module
