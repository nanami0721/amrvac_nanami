!> Module to coarsen and refine grids for AMR
module mod_coarsen_refine
  implicit none
  private
  !> MPI recv send variables for AMR
  integer :: itag, irecv, isend
  integer, dimension(:), allocatable :: recvrequest, sendrequest
  integer, dimension(:,:), allocatable :: recvstatus, sendstatus
  !> MPI recv send variables for staggered-variable AMR
  integer :: itag_stg
  integer, dimension(:), allocatable :: recvrequest_stg, sendrequest_stg
  integer, dimension(:,:), allocatable :: recvstatus_stg, sendstatus_stg

  ! Public subroutines
  public :: amr_coarsen_refine
  public :: amr_rebalance

contains

  !> coarsen and refine blocks to update AMR grid
  subroutine amr_coarsen_refine
    use mod_forest
    use mod_global_parameters
    use mod_ghostcells_update
    use mod_usr_methods, only: usr_after_refine
    use mod_amr_fct
    use mod_space_filling_curve
    use mod_load_balance
    use mod_functions_connectivity, only: get_level_range,getigrids,build_connectivity
    use mod_amr_solution_node, only: getnode, putnode
    use mod_functions_forest, only: coarsen_tree_leaf,refine_tree_leaf
    use mod_selectgrids, only: selectgrids
    use mod_refine, only: refine_grids
    use mod_b0, only: b1_rebuild_from_faces, b1_remove_background
    use mod_yinyang, only: yy_invalidate_after_regrid
    {^IFTHREED
    use mod_yinyang, only: yy_ct_balance
    }
    use mod_yinyang_glm_amr, only: yy_glm_balance


    use mod_multigrid_coupling

    integer :: iigrid, igrid, ipe, igridCo, ipeCo, level, ic^D
    integer, dimension(2^D&) :: igridFi, ipeFi
    integer :: n_coarsen, n_refine, n_deferred, nface_send, nface_recv, capacity
    type(tree_node_ptr) :: tree, sibling
    logical             :: active, changed
    logical,allocatable :: deferred(:,:),coarsened_local(:)

    if(yinyang_enabled.and.refine_max_level>1) then
      allocate(deferred(max_blocks,0:npe-1))
      deferred=.false.
      do
        do
          n_deferred=count(deferred)
          call proper_nesting(deferred)
          if(count(deferred)==n_deferred) exit
        end do
        {^IFTHREED
        if(yy_ct_experimental) then
          call yy_glm_balance(changed,deferred,yy_ct_balance)
        else
          call yy_glm_balance(changed,deferred)
        end if
        }
        {^NOONED
        {^IFTWOD call yy_glm_balance(changed,deferred) }
        }
        {^IFONED call yy_glm_balance(changed,deferred) }
        if(.not.changed) exit
      end do
    else
      call proper_nesting
    end if

    if(stagger_grid) then
      call store_faces
      call comm_faces
    end if

    n_coarsen = count(coarsen(:, :))
    n_refine = count(refine(:, :))

    ! to save memory: first coarsen then refine
    irecv=0
    isend=0
    allocate(recvstatus(MPI_STATUS_SIZE,max_blocks),recvrequest(max_blocks), &
             sendstatus(MPI_STATUS_SIZE,max_blocks),sendrequest(max_blocks))
    recvrequest=MPI_REQUEST_NULL
    sendrequest=MPI_REQUEST_NULL

    if(stagger_grid) then
      capacity=max_blocks*^ND*merge(2,1,b1_split_amr)
      allocate(recvstatus_stg(MPI_STATUS_SIZE,capacity),recvrequest_stg(capacity), &
             sendstatus_stg(MPI_STATUS_SIZE,capacity),sendrequest_stg(capacity))
      recvrequest_stg=MPI_REQUEST_NULL
      sendrequest_stg=MPI_REQUEST_NULL
    end if

    if(b1_split_amr) allocate(coarsened_local(max_blocks),source=.false.)
    nface_send=0
    nface_recv=0
    do ipe=0,npe-1
       do igrid=1,max_blocks
          if (coarsen(igrid,ipe)) then
             if (.not.associated(igrid_to_node(igrid,ipe)%node)) cycle

             tree%node => igrid_to_node(igrid,ipe)%node%parent%node
             {do ic^DB=1,2\}
                sibling%node => tree%node%child(ic^D)%node
                ipeFi(ic^D)=sibling%node%ipe
                igridFi(ic^D)=sibling%node%igrid
             {end do\}

             ipeCo=ipeFi(1^D&)
             igridCo=getnode(ipeCo)

             call coarsen_tree_leaf(igridCo,ipeCo,igridFi,ipeFi,active)

             call coarsen_grid_siblings(igridCo,ipeCo,igridFi,ipeFi,active,nface_send,nface_recv)
             if(b1_split_amr.and.ipeCo==mype.and.active) coarsened_local(igridCo)=.true.

             ! local coarsening done
             {do ic^DB=1,2\}
                if (ipeFi(ic^D)==ipeCo) then
                   call putnode(igridFi(ic^D),ipeFi(ic^D))
                   coarsen(igridFi(ic^D),ipeFi(ic^D))=.false.
                end if
             {end do\}
          end if
       end do
    end do

    if (irecv>0) then
      call MPI_WAITALL(irecv,recvrequest,recvstatus,ierrmpi)
    end if
    if (isend>0) call MPI_WAITALL(isend,sendrequest,sendstatus,ierrmpi)
    if(nface_recv>0) call MPI_WAITALL(nface_recv,recvrequest_stg,recvstatus_stg,ierrmpi)
    if(nface_send>0) call MPI_WAITALL(nface_send,sendrequest_stg,sendstatus_stg,ierrmpi)

    deallocate(recvstatus,recvrequest,sendstatus,sendrequest)
    if(stagger_grid) deallocate(recvstatus_stg,recvrequest_stg,sendstatus_stg,sendrequest_stg)

    ! Finish newly coarsened physical states before ordinary split-state migration.
    if(b1_split_amr) then
      do iigrid=1,size(coarsened_local)
        if(.not.coarsened_local(iigrid)) cycle
        call b1_rebuild_from_faces(ps(iigrid))
        call b1_remove_background(ixG^LL,ixM^LL,ps(iigrid)%w,ps(iigrid)%B01)
        ps(iigrid)%ws=ps(iigrid)%ws-ps(iigrid)%B01s
      end do
    end if

    ! non-local coarsening done
    do ipe=0,npe-1
       do igrid=1,max_blocks
          if (coarsen(igrid,ipe)) then
             !if (ipe==mype) call dealloc_node(igrid) ! do not deallocate node
             ! memory preventing fragmentization of system memory as a result
             ! of frequent allocating and deallocating memory

             ! put the node (igrid number) into unused.
             call putnode(igrid,ipe)
             coarsen(igrid,ipe)=.false.
          end if
       end do
    end do

    do ipe=0,npe-1
       do igrid=1,max_blocks
          if (refine(igrid,ipe)) then

             {do ic^DB=1,2\}
                igridFi(ic^D)=getnode(ipe)
                ipeFi(ic^D)=ipe
             {end do\}

             call refine_tree_leaf(igridFi,ipeFi,igrid,ipe,active)

             if (ipe==mype) call refine_grids(igridFi,ipeFi,igrid,ipe,active)

             ! refinement done
             call putnode(igrid,ipe)
             refine(igrid,ipe)=.false.
          end if
       end do
    end do

    ! A crash occurs in later MPI_WAITALL when initial condition comsumes too 
    ! much time to filling new blocks with both gfortran and intel fortran compiler.
    ! This barrier cure this problem
    !TODO to find the reason
    if(.not.time_advance) call MPI_BARRIER(icomm,ierrmpi)

    if(stagger_grid) call end_comm_faces

    call get_level_range

    ! Update sfc array: igrid and ipe info in space filling curve
    call amr_Morton_order()

    call load_balance

    ! Rebuild tree connectivity
    call getigrids
    call build_connectivity

    ! Update the list of active grids
    call selectgrids
    !  grid structure now complete again.

    ! Both patches reach this point even when one patch had no tree changes.
    if(yinyang_enabled.and.refine_max_level>1) call yy_invalidate_after_regrid()

    ! since we only filled mesh values, and advance assumes filled
    ! ghost cells, do boundary filling for the new levels
    call getbc(global_time,0.d0,ps,iwstart,nwgc)

    if (use_multigrid) call mg_update_refinement(n_coarsen, n_refine)

    if (associated(usr_after_refine)) then
       call usr_after_refine(n_coarsen, n_refine)
    end if

  end subroutine amr_coarsen_refine

  !> Cost-weighted rebalance without refine/coarsen. For static/uniform grids (refine_max_level=1)
  !> amr_coarsen_refine never runs, so the cost-weighted load_balance has no invocation point and the
  !> partition stays at the initial equal-block (cell-count) split -> photosphere EoS-heavy ranks stall
  !> the rest. This migrates blocks to equalise the measured per-block cost (block_cost, populated when
  !> lb_automatic is on) then rebuilds connectivity + ghosts, mirroring the tail of amr_coarsen_refine.
  subroutine amr_rebalance
    use mod_forest
    use mod_global_parameters
    use mod_ghostcells_update, only: getbc
    use mod_amr_fct, only: end_comm_faces
    use mod_space_filling_curve, only: amr_Morton_order
    use mod_load_balance, only: load_balance
    use mod_functions_connectivity, only: get_level_range, getigrids, build_connectivity
    use mod_selectgrids, only: selectgrids
    use mod_eos, only: prepare_eos_w_fields

    if (npe==1) return
    if (stagger_grid) call end_comm_faces
    call get_level_range
    call amr_Morton_order()
    call load_balance
    ! rebuild tree connectivity + active-grid list, then refill ghosts (advance assumes filled ghosts)
    call getigrids
    call build_connectivity
    call selectgrids
    call getbc(global_time, 0.d0, ps, iwstart, nwgc)
    ! after getbc, eos variables of ghost cells are zero for new blocks
    ! update the additional w state eos variables including ghost cells
    call prepare_eos_w_fields(ps)
  end subroutine amr_rebalance

  !> For all grids on all processors, do a check on refinement flags. Make
  !> sure that neighbors will not differ more than one level of refinement.
  subroutine proper_nesting(deferred)
    use mod_forest
    use mod_global_parameters
    use mod_amr_neighbors, only: find_neighbor

    logical,intent(inout),optional :: deferred(max_blocks,0:npe-1)
    logical, dimension(:,:), allocatable :: refine2
    integer :: iigrid, igrid, level, ic^D, inp^D, i^D, my_neighbor_type,ipe
    logical :: coarsening, pole(ndim), sendbuf(max_blocks)
    type(tree_node_ptr) :: tree, p_neighbor, my_parent, sibling, my_neighbor, &
                           neighborchild

    if (nbufferx^D/=0|.or.) then
       allocate(refine2(max_blocks,npe))
       call MPI_ALLREDUCE(refine,refine2,max_blocks*npe,MPI_LOGICAL,MPI_LOR, &
                          icomm,ierrmpi)
       refine=refine2
    else
       sendbuf(:)=refine(:,mype)
       call MPI_ALLGATHER(sendbuf,max_blocks,MPI_LOGICAL,refine,max_blocks, &
                          MPI_LOGICAL,icomm,ierrmpi)
    end if

    if(present(deferred)) where(deferred) refine=.false.

    do level=min(levmax,refine_max_level-1),levmin+1,-1
       tree%node => level_head(level)%node
       do
          if (.not.associated(tree%node)) exit

          if (refine(tree%node%igrid,tree%node%ipe)) then
             ic^D=1+modulo(tree%node%ig^D-1,2);
             {do inp^DB=ic^DB-2,ic^DB-1\}
                if (inp^D==0|.and.) cycle
                p_neighbor%node => tree%node%parent%node
                {if (inp^D/=0) then
                   p_neighbor%node => p_neighbor%node%neighbor(ic^D,^D)%node
                   if (.not.associated(p_neighbor%node)) cycle
                end if\}
                if (p_neighbor%node%leaf) then
                   if(present(deferred)) then
                     if(deferred(p_neighbor%node%igrid,p_neighbor%node%ipe)) then
                       refine(tree%node%igrid,tree%node%ipe)=.false.
                       deferred(tree%node%igrid,tree%node%ipe)=.true.
                     end if
                   end if
                   if(refine(tree%node%igrid,tree%node%ipe)) refine(p_neighbor%node%igrid,p_neighbor%node%ipe)=.true.
                end if
             {end do\}
          end if

          tree%node => tree%node%next%node
       end do
    end do

    ! On each processor locally, check if grids set for coarsening are already
    ! set for refinement.

    do iigrid=1,igridstail; igrid=igrids(iigrid);
       if (refine(igrid,mype).and.coarsen(igrid,mype)) coarsen(igrid,mype)=.false.
    end do

    ! For all grids on all processors, do a check on coarse refinement flags
    sendbuf(:)=coarsen(:,mype)
    call MPI_ALLGATHER(sendbuf,max_blocks,MPI_LOGICAL,coarsen,max_blocks, &
                       MPI_LOGICAL,icomm,ierrmpi)

    do level=levmax,max(2,levmin),-1
       tree%node => level_head(level)%node
       do
          if (.not.associated(tree%node)) exit

          if (coarsen(tree%node%igrid,tree%node%ipe)) then
             coarsening=.true.
             my_parent%node => tree%node%parent%node

             ! are all siblings flagged for coarsen ?
    check1:  {do ic^DB=1,2\}
                sibling%node => my_parent%node%child(ic^D)%node
                if (sibling%node%leaf) then
                   if (coarsen(sibling%node%igrid,sibling%node%ipe)) cycle
                end if
                call unflag_coarsen_siblings
                exit check1
             {end do\} check1

             ! Make sure that neighbors will not differ more than one level of
             ! refinement, otherwise unflag all siblings
             if (coarsening) then
    check2:     {do ic^DB=1,2\}
                   sibling%node => my_parent%node%child(ic^D)%node
                   {do i^DB=ic^DB-2,ic^DB-1\}
                      if (i^D==0|.and.) cycle
                      call find_neighbor(my_neighbor,my_neighbor_type, &
                                         sibling,i^D,pole)
                      select case (my_neighbor_type)
                      case (neighbor_sibling)
                         if (refine(my_neighbor%node%igrid, &
                                    my_neighbor%node%ipe)) then
                            call unflag_coarsen_siblings
                            exit check2
                         else
                            cycle
                         end if
                      case (neighbor_fine)
                         neighborchild%node=>my_neighbor%node%child(1^D&)%node
                         if (neighborchild%node%leaf) then
                            if (coarsen(neighborchild%node%igrid, &
                                        neighborchild%node%ipe)) then
                               cycle
                            end if
                         end if
                         call unflag_coarsen_siblings
                         exit check2
                      end select
                   {end do\}
                {end do\} check2
             end if

          end if

          tree%node => tree%node%next%node
       end do
    end do

    contains

      subroutine unflag_coarsen_siblings

      integer :: ic^D
      type(tree_node_ptr) :: sibling

      {do ic^DB=1,2\}
         sibling%node => my_parent%node%child(ic^D)%node
         if (sibling%node%leaf) then
            coarsen(sibling%node%igrid,sibling%node%ipe)=.false.
         end if
      {end do\}
      coarsening=.false.

      end subroutine unflag_coarsen_siblings

  end subroutine proper_nesting

  !> coarsen sibling blocks into one block
  subroutine coarsen_grid_siblings(igrid,ipe,child_igrid,child_ipe,active,nface_send,nface_recv)
    use mod_global_parameters
    use mod_coarsen, only: coarsen_grid
    use mod_initialize_amr, only: initial_condition
    use mod_amr_solution_node, only: alloc_node

    integer, intent(in) :: igrid, ipe
    integer, dimension(2^D&), intent(in) :: child_igrid, child_ipe
    logical, intent(in) :: active

    integer,intent(inout) :: nface_send,nface_recv
    integer :: igridFi, ipeFi, ixCo^L, ixCoG^L, ixCoM^L, ic^D, idir

    if (ipe==mype) call alloc_node(igrid)

    ! New passive cell, coarsen from initial condition:
    if (.not. active) then
       if (ipe == mype) then
          call initial_condition(igrid)
          {do ic^DB=1,2\}
          igridFi=child_igrid(ic^D)
          ipeFi=child_ipe(ic^D)
          !if (ipeFi==mype) then
          !   ! remove solution space of child      
          !   call dealloc_node(igridFi)
          !end if
          {end do\}
       end if
       return
    end if

    {do ic^DB=1,2\}
       igridFi=child_igrid(ic^D)
       ipeFi=child_ipe(ic^D)

       if (ipeFi==mype) then
          ^D&dxlevel(^D)=rnode(rpdx^D_,igridFi);
          if (ipe==mype) then
             ixComin^D=ixMlo^D+(ic^D-1)*(ixMhi^D-ixMlo^D+1)/2;
             ixComax^D=ixMhi^D+(ic^D-2)*(ixMhi^D-ixMlo^D+1)/2;

             call coarsen_grid(ps(igridFi),ixG^LL,ixM^LL,ps(igrid),ixG^LL,ixCo^L,split_regrid=b1_split_amr)
             ! remove solution space of child
             !call dealloc_node(igridFi)
          else
             ixCoGmin^D=1;
             ixCoGmax^D=ixGhi^D/2+nghostcells;
             ixCoM^L=ixCoG^L^LSUBnghostcells;
             call coarsen_grid(ps(igridFi),ixG^LL,ixM^LL,psc(igridFi), &
                               ixCoG^L,ixCoM^L,split_regrid=b1_split_amr)

             !itag=ipeFi*max_blocks+igridFi
             itag=ipeFi+igridFi
             isend=isend+1
             call MPI_ISEND(psc(igridFi)%w,1,type_coarse_block,ipe,itag, &
                            icomm,sendrequest(isend),ierrmpi)
             if(stagger_grid) then
               do idir=1,ndim
                 !itag_stg=(npe+ipeFi+1)*max_blocks+igridFi*(ndir-1+idir)
                 itag_stg=(npe+ipeFi+1)+igridFi*(ndir-1+idir)
                 if(b1_split_amr) itag_stg=itag
                 nface_send=nface_send+1
                 call MPI_ISEND(psc(igridFi)%ws,1,type_coarse_block_stg(idir,ic^D),ipe,itag_stg, &
                              icomm,sendrequest_stg(nface_send),ierrmpi)
                 if(b1_split_amr) then
                   nface_send=nface_send+1
                   call MPI_ISEND(psc(igridFi)%B01s,1,type_coarse_block_stg(idir,ic^D),ipe,itag_stg, &
                                icomm,sendrequest_stg(nface_send),ierrmpi)
                 end if
               end do
             end if
          end if
       else
          if (ipe==mype) then
             !itag=ipeFi*max_blocks+igridFi
             itag=ipeFi+igridFi
             irecv=irecv+1
             call MPI_IRECV(ps(igrid)%w,1,type_sub_block(ic^D),ipeFi,itag, &
                            icomm,recvrequest(irecv),ierrmpi)
             if(stagger_grid) then
               do idir=1,ndim
                 !itag_stg=(npe+ipeFi+1)*max_blocks+igridFi*(ndir-1+idir)
                 itag_stg=(npe+ipeFi+1)+igridFi*(ndir-1+idir)
                 if(b1_split_amr) itag_stg=itag
                 nface_recv=nface_recv+1
                 call MPI_IRECV(ps(igrid)%ws,1,type_sub_block_stg(idir,ic^D),ipeFi,itag_stg, &
                                icomm,recvrequest_stg(nface_recv),ierrmpi)
                 if(b1_split_amr) then
                   nface_recv=nface_recv+1
                   call MPI_IRECV(ps(igrid)%B01s,1,type_sub_block_stg(idir,ic^D),ipeFi,itag_stg, &
                                  icomm,recvrequest_stg(nface_recv),ierrmpi)
                 end if
               end do
             end if
          end if
       end if
    {end do\}

  end subroutine coarsen_grid_siblings

end module mod_coarsen_refine
