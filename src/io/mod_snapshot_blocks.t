!> Random-access snapshot payload reader, independent of simulation states.
!> The caller validates the header and supplies its block-data offset. Each
!> instance owns an MPI_COMM_SELF file handle; reads require no collectives.
module mod_snapshot_blocks
  use mpi
  use iso_fortran_env, only: int64, real64
  implicit none
  private
  public :: snapshot_blocks

  type :: snapshot_blocks
    private
    integer :: fh=MPI_FILE_NULL
    integer :: dimensions=0, variables=0, stagger_variables=0
    integer :: integer_bytes=0, real_bytes=0
    integer, allocatable :: interior(:)
    integer(MPI_OFFSET_KIND), allocatable :: offsets(:)
    integer(int64) :: bytes_read=0, blocks_read=0
  contains
    procedure :: open => blocks_open
    procedure :: read => blocks_read_payload
    procedure :: close => blocks_close
    procedure :: counters => blocks_counters
  end type snapshot_blocks

contains

  subroutine blocks_open(this,filename,block_data,nleaf,block_shape,nw,nws,ierr)
    class(snapshot_blocks), intent(inout) :: this
    character(len=*), intent(in) :: filename
    integer(MPI_OFFSET_KIND), intent(in) :: block_data
    integer, intent(in) :: nleaf,block_shape(:),nw,nws
    integer, intent(out) :: ierr
    integer :: st(MPI_STATUS_SIZE), offset_bytes, got, i, close_error
    integer(MPI_OFFSET_KIND) :: table_start,file_size,minimum_record

    call this%close(close_error)
    ierr=MPI_ERR_ARG
    if(nleaf<1.or.size(block_shape)<1.or.size(block_shape)>3) return
    if(any(block_shape<1).or.nw<1.or.nws<0) return
    call MPI_TYPE_SIZE(MPI_INTEGER,this%integer_bytes,ierr)
    if(ierr/=MPI_SUCCESS) return
    call MPI_TYPE_SIZE(MPI_DOUBLE_PRECISION,this%real_bytes,ierr)
    if(ierr/=MPI_SUCCESS) return
    call MPI_TYPE_SIZE(MPI_OFFSET,offset_bytes,ierr)
    if(ierr/=MPI_SUCCESS) return
    table_start=block_data-int(nleaf,MPI_OFFSET_KIND)*offset_bytes
    ierr=MPI_ERR_ARG
    if(table_start<0) return
    call MPI_FILE_OPEN(MPI_COMM_SELF,filename,MPI_MODE_RDONLY,MPI_INFO_NULL,this%fh,ierr)
    if(ierr/=MPI_SUCCESS) return
    call MPI_FILE_SET_ERRHANDLER(this%fh,MPI_ERRORS_RETURN,ierr)
    if(ierr/=MPI_SUCCESS) goto 900
    call MPI_FILE_GET_SIZE(this%fh,file_size,ierr)
    if(ierr/=MPI_SUCCESS) goto 900
    ierr=MPI_ERR_TRUNCATE
    if(block_data>=file_size) goto 900
    allocate(this%offsets(nleaf),this%interior(size(block_shape)))
    this%interior=block_shape
    this%dimensions=size(block_shape)
    this%variables=nw
    this%stagger_variables=nws
    call MPI_FILE_READ_AT(this%fh,table_start,this%offsets,nleaf,MPI_OFFSET,st,ierr)
    if(ierr/=MPI_SUCCESS) goto 900
    call MPI_GET_COUNT(st,MPI_OFFSET,got,ierr)
    if(ierr/=MPI_SUCCESS) goto 900
    ierr=MPI_ERR_TRUNCATE
    if(got/=nleaf) goto 900
    minimum_record=int(2*this%dimensions,MPI_OFFSET_KIND)*this%integer_bytes
    ierr=MPI_ERR_ARG
    if(this%offsets(1)/=block_data) goto 900
    do i=1,nleaf
      if(this%offsets(i)<block_data.or.this%offsets(i)>file_size-minimum_record) goto 900
      if(i>1) then
        if(this%offsets(i)<=this%offsets(i-1)) goto 900
      endif
    enddo
    this%bytes_read=int(nleaf,int64)*offset_bytes
    this%blocks_read=0
    ierr=MPI_SUCCESS
    return
900 call this%close(close_error)
  end subroutine blocks_open

  !> Read one complete record. Return flattened cell and staggered payloads
  !> in disk order. Validate sizes BEFORE allocating; the supplied limit covers
  !> both output arrays, not metadata or the caller's state/reshape workspace.
  subroutine blocks_read_payload(this,leaf,max_bytes,ghost,payload,staggered,ierr)
    class(snapshot_blocks), intent(inout) :: this
    integer, intent(in) :: leaf
    integer(int64), intent(in) :: max_bytes
    integer, intent(out) :: ghost(:)
    real(real64), allocatable, intent(out) :: payload(:),staggered(:)
    integer, intent(out) :: ierr
    integer :: st(MPI_STATUS_SIZE),got,d
    integer(int64) :: cells,faces,extent,ncell,nface,total,limit
    integer(MPI_OFFSET_KIND) :: pos,record_end,file_size

    ierr=MPI_ERR_ARG
    if(this%fh==MPI_FILE_NULL) return
    if(leaf<1.or.leaf>size(this%offsets)) return
    if(size(ghost)/=2*this%dimensions.or.max_bytes<0) return
    call MPI_FILE_READ_AT(this%fh,this%offsets(leaf),ghost,size(ghost),MPI_INTEGER,st,ierr)
    if(ierr/=MPI_SUCCESS) return
    call MPI_GET_COUNT(st,MPI_INTEGER,got,ierr)
    if(ierr/=MPI_SUCCESS) return
    ierr=MPI_ERR_TRUNCATE
    if(got/=size(ghost)) return
    ierr=MPI_ERR_ARG
    if(any(ghost<0)) return
    cells=1; faces=1
    limit=min(int(huge(got),int64),max_bytes/int(this%real_bytes,int64))
    do d=1,this%dimensions
      extent=int(this%interior(d),int64)+int(ghost(d),int64)+int(ghost(d+this%dimensions),int64)
      if(cells>limit/extent) return
      cells=cells*extent
      if(this%stagger_variables>0) then
        if(faces>limit/(extent+1)) return
        faces=faces*(extent+1)
      endif
    enddo
    if(cells>limit/this%variables) return
    ncell=cells*this%variables
    nface=0
    if(this%stagger_variables>0) then
      if(faces>limit/this%stagger_variables) return
      nface=faces*this%stagger_variables
    endif
    if(nface>limit-ncell) return
    total=ncell+nface
    pos=this%offsets(leaf)+int(size(ghost),MPI_OFFSET_KIND)*this%integer_bytes
    if(leaf<size(this%offsets)) then
      record_end=this%offsets(leaf+1)
    else
      call MPI_FILE_GET_SIZE(this%fh,file_size,ierr)
      if(ierr/=MPI_SUCCESS) return
      record_end=file_size
    endif
    ierr=MPI_ERR_TRUNCATE
    if(total>(record_end-pos)/this%real_bytes) return
    allocate(payload(int(ncell)),staggered(int(nface)))
    call MPI_FILE_READ_AT(this%fh,pos,payload,int(ncell),MPI_DOUBLE_PRECISION,st,ierr)
    if(ierr/=MPI_SUCCESS) goto 900
    call MPI_GET_COUNT(st,MPI_DOUBLE_PRECISION,got,ierr)
    if(ierr/=MPI_SUCCESS) goto 900
    ierr=MPI_ERR_TRUNCATE
    if(got/=ncell) goto 900
    if(nface>0) then
      pos=pos+int(ncell,MPI_OFFSET_KIND)*this%real_bytes
      call MPI_FILE_READ_AT(this%fh,pos,staggered,int(nface),MPI_DOUBLE_PRECISION,st,ierr)
      if(ierr/=MPI_SUCCESS) goto 900
      call MPI_GET_COUNT(st,MPI_DOUBLE_PRECISION,got,ierr)
      if(ierr/=MPI_SUCCESS) goto 900
      ierr=MPI_ERR_TRUNCATE
      if(got/=nface) goto 900
    endif
    this%bytes_read=this%bytes_read+total*this%real_bytes+int(size(ghost),int64)*this%integer_bytes
    this%blocks_read=this%blocks_read+1
    ierr=MPI_SUCCESS
    return
900 deallocate(payload,staggered)
  end subroutine blocks_read_payload

  subroutine blocks_close(this,ierr)
    class(snapshot_blocks), intent(inout) :: this
    integer, intent(out) :: ierr
    ierr=MPI_SUCCESS
    if(this%fh/=MPI_FILE_NULL) call MPI_FILE_CLOSE(this%fh,ierr)
    if(allocated(this%offsets)) deallocate(this%offsets)
    if(allocated(this%interior)) deallocate(this%interior)
    this%dimensions=0
    this%bytes_read=0; this%blocks_read=0
  end subroutine blocks_close

  subroutine blocks_counters(this,bytes,blocks)
    class(snapshot_blocks), intent(in) :: this
    integer(int64), intent(out) :: bytes,blocks
    bytes=this%bytes_read; blocks=this%blocks_read
  end subroutine blocks_counters
end module mod_snapshot_blocks
