!> Bounded, single-block adapter for offline postprocessing.
!> Geometry uses the normal alloc_node formulas, including stretched meshes;
!> at most one fine/coarse pair exists, never a full resident simulation.
module mod_snapshot_stream
  use mod_global_parameters
  use mod_snapshot_blocks
  use iso_fortran_env, only: int64,real64
  use mod_amr_solution_node, only: alloc_node,dealloc_node
  use mod_comm_lib, only: mpistop
  implicit none
  private
  public :: stream_open,stream_close,stream_geometry,stream_load,stream_release
  public :: stream_validate,stream_active,stream_budget,stream_state_reserve
  type(snapshot_blocks) :: reader
  logical :: stream_active=.false.,stream_lte=.false.
  integer :: current_grid=0
  integer, allocatable :: leaf_for_grid(:)
  integer(int64) :: stream_budget=0,stream_state_reserve=0
contains
  subroutine stream_validate()
    use mod_usr_methods
    use mod_physics, only: phys_special_advance
    use mod_geometry, only: coordinate,spherical
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    if (.not.convert.or.restart_from_file==undefined) call mpistop('stream requires offline conversion')
    if (convert_type/='EIvtiCCmpi'.and.convert_type/='EIvtuCCmpi') &
      call mpistop('stream supports native thick EUV/radio images only')
    if (ndim/=3.or.radiation_transfer/='thick') call mpistop('stream requires 3D thick images')
    if (slab) then
      if (.not.dat_resolution) call mpistop('Cartesian stream requires dat_resolution')
      select case(trim(ray_method))
      case('auto','','cart','cart_dda')
      case default
        call mpistop('Cartesian stream requires native DDA')
      end select
    else if (coordinate==spherical) then
      select case(trim(ray_method))
      case('auto','','spherical','sph_intersection','sph_dda','spherical_dda')
      case default
        call mpistop('spherical stream requires native DDA/intersection')
      end select
    else
      call mpistop('stream requires Cartesian or spherical coordinates')
    endif
    if(firstprocess.or.reset_grid.or.reset_time.or.reset_it.or.level_io>0.or. &
       level_io_min/=1.or.level_io_max/=nlevelshi) &
      call mpistop('stream does not support state modification or output regridding')
    if(use_particles.or.phys_trac.or.number_equi_vars>0) &
      call mpistop('stream does not support particles, TRAC or equilibrium-state hooks')
    if(associated(usr_process_grid).or.associated(usr_process_global).or.associated(usr_transform_w)) &
      call mpistop('stream does not support snapshot processing/transform hooks')
    if(associated(phys_special_advance).or.associated(usr_set_surface)) &
      call mpistop('stream does not support special advance or custom surface hooks')
    if(allow_ndir_change) call mpistop('stream requires unchanged vector dimensions')
    if(.not.ieee_is_finite(radsyn_work_memory_mb)) call mpistop('nonfinite stream memory budget')
    if(radsyn_work_memory_mb<=0.d0.or.radsyn_work_memory_mb>1.d9) &
      call mpistop('invalid stream memory budget in MiB')
  end subroutine stream_validate

  subroutine stream_open(block_offset,nleaf,staggered)
    use mod_eos, only: eos
    use mod_forest, only: Morton_start,Morton_stop,sfc_to_igrid
    integer(MPI_OFFSET_KIND), intent(in) :: block_offset
    integer, intent(in) :: nleaf
    logical, intent(in) :: staggered
    integer :: error,m,nstagger
    integer(int64) :: extended_cells
    stream_lte=eos%eos_type=='LTE'
    stream_budget=int(radsyn_work_memory_mb*1048576.d0,int64)
    ! Conservative reservation for fine/coarse states, payload, reshaping,
    ! geometry, EOS and derived-value temporaries. Includes face-sized arrays.
    extended_cells=product(int([ {^D&ixGhi^D-ixGlo^D+3|,} ],int64))
    stream_state_reserve=8_int64*extended_cells*(6_int64*nw+256_int64+8_int64*nw_extra)
    if(stream_state_reserve>stream_budget/2) then
      if(mype==0) write(*,'(a,i0)') 'stream minimum work budget bytes: ',2*stream_state_reserve
      call mpistop('stream budget too small for one block; increase radsyn_work_memory_mb')
    endif
    allocate(leaf_for_grid(max_blocks))
    leaf_for_grid=0
    do m=Morton_start(mype),Morton_stop(mype)
      leaf_for_grid(sfc_to_igrid(m))=m
    enddo
    nstagger=0
    if(staggered) nstagger=ndim
    call reader%open(trim(restart_from_file),block_offset,nleaf,[ block_nx^D ],nw,nstagger,error)
    if(error/=MPI_SUCCESS) call mpistop('could not open indexed stream snapshot')
    stream_active=.true.
    if(mype==0) write(*,'(a,2(i0,1x))') 'stream budget/state reserve bytes: ', &
      stream_budget,stream_state_reserve
  end subroutine stream_open

  subroutine stream_geometry(igrid)
    integer, intent(in) :: igrid
    if(.not.stream_active) return
    if(current_grid==igrid) return
    call stream_release()
    if(igrid<1.or.igrid>size(leaf_for_grid)) call mpistop('invalid stream grid')
    if(leaf_for_grid(igrid)==0) call mpistop('stream grid is not locally owned')
    call alloc_node(igrid)
    current_grid=igrid
  end subroutine stream_geometry

  subroutine stream_load(igrid)
    use mod_eos, only: eos
    integer, intent(in) :: igrid
    integer :: ghost(2*ndim),error,ixO^L
    real(real64), allocatable :: values(:),faces(:)
    if(.not.stream_active) return
    call stream_geometry(igrid)
    call reader%read(leaf_for_grid(igrid),stream_state_reserve/2,ghost,values,faces,error)
    if(error/=MPI_SUCCESS) call mpistop('stream block read failed: malformed record or insufficient budget')
    if(any(ghost>nghostcells)) call mpistop('stream snapshot ghost width exceeds runtime width')
    {ixOmin^D=ixMlo^D-ghost(^D)\}
    {ixOmax^D=ixMhi^D+ghost(ndim+^D)\}
    ps(igrid)%w(ixO^S,1:nw)=reshape(values,shape(ps(igrid)%w(ixO^S,1:nw)))
    deallocate(values,faces)
    block=>ps(igrid)
    if(stream_lte) call eos%update_eos(ixG^LL,ixM^LL,ps(igrid)%w,ps(igrid)%x)
  end subroutine stream_load

  subroutine stream_release()
    if(.not.stream_active.or.current_grid==0) return
    call dealloc_node(current_grid)
    nullify(block)
    current_grid=0
  end subroutine stream_release

  subroutine stream_close()
    integer :: error
    integer(int64) :: bytes,blocks,totals(2),global_totals(2)
    call stream_release()
    call reader%counters(bytes,blocks)
    totals=[bytes,blocks]
    call MPI_REDUCE(totals,global_totals,2,MPI_INTEGER8,MPI_SUM,0,icomm,ierrmpi)
    if(mype==0) write(*,'(a,2(i0,1x))') 'stream bytes/block reads: ',global_totals
    call reader%close(error)
    if(allocated(leaf_for_grid)) deallocate(leaf_for_grid)
    stream_active=.false.
  end subroutine stream_close
end module mod_snapshot_stream
