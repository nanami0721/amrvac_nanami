module mod_coarsen

  implicit none
  private

  public :: coarsen_grid 
 
contains

  
  !> coarsen one grid to its coarser representative
  subroutine coarsen_grid(sFi,ixFiG^L,ixFi^L,sCo,ixCoG^L,ixCo^L,split_regrid,faces_only)
    use mod_global_parameters
    use mod_physics
    use mod_b0, only: b1_add_background
  
    type(state), intent(inout)      :: sFi, sCo
    integer, intent(in) :: ixFiG^L, ixFi^L, ixCoG^L, ixCo^L
  
    logical,intent(in),optional :: split_regrid,faces_only
    double precision,allocatable :: physical_w(:^D&,:),physical_faces(:^D&,:)
    logical :: transfer_split, skip_cells
    double precision :: CoFiratio
    double precision :: B_energy_change(ixCoG^S)
    integer :: ixCo^D, ixFi^D, iw
  
    transfer_split=.false.
    skip_cells=.false.
    if(present(split_regrid)) transfer_split=split_regrid
    if(present(faces_only)) skip_cells=faces_only
    if(skip_cells) then
      call restrict_faces(sFi%ws,sCo%ws)
      return
    end if
    if(transfer_split) then
      allocate(physical_w(ixFiG^S,nw))
      physical_w=sFi%w
      call b1_add_background(ixFiG^L,ixFi^L,physical_w,sFi%B01)
      allocate(physical_faces(sFi%ixGs^S,nws))
      physical_faces=sFi%ws+sFi%B01s
      call restrict_faces(physical_faces,sCo%ws)
      call restrict_faces(sFi%B01s,sCo%B01s)
      call restrict_cells(physical_w)
    else
      if(stagger_grid) call restrict_faces(sFi%ws,sCo%ws)
      call restrict_cells(sFi%w)
    end if

  contains

    subroutine restrict_cells(wFi)
    double precision,intent(inout) :: wFi(ixFiG^S,nw)
    associate(wCo=>sCo%w)
    ! Coarsen by 2 in every direction, conserving cell integrals.

    if(coarsenprimitive) call phys_to_primitive(ixFiG^L,ixFi^L,wFi,sFi%x)
  
    if(slab_uniform) then
      CoFiratio=one/dble(2**ndim)
      do iw=1,nw
         {do ixCo^DB = ixCo^LIM^DB
            ixFi^DB=2*(ixCo^DB-ixComin^DB)+ixFimin^DB\}
            wCo(ixCo^D,iw)=sum(wFi(ixFi^D:ixFi^D+1,iw))*CoFiratio
         {end do\}
      end do
    else
      do iw=1,nw
        {do ixCo^DB = ixCo^LIM^DB
           ixFi^DB=2*(ixCo^DB-ixComin^DB)+ixFimin^DB\}
           wCo(ixCo^D,iw)= &
               sum(sFi%dvolume(ixFi^D:ixFi^D+1)*wFi(ixFi^D:ixFi^D+1,iw)) &
              /sCo%dvolume(ixCo^D)
        {end do\}
      end do
    end if
  
    if(stagger_grid) then
      if(phys_total_energy.and. .not.coarsenprimitive) then
        B_energy_change(ixCo^S)=0.5d0*sum(wCo(ixCo^S,iw_mag(:))**2,dim=ndim+1)
      end if
      ! Average to fill cell-centered values. Keep thermal energy through the CT sync.
      call phys_face_to_center(ixCo^L,sCo)
      if(phys_total_energy.and. .not.coarsenprimitive) then
        wCo(ixCo^S,iw_e)=wCo(ixCo^S,iw_e)-B_energy_change(ixCo^S)+&
           0.5d0*sum(wCo(ixCo^S,iw_mag(:))**2,dim=ndim+1)
      end if
    end if

    if(coarsenprimitive) then
      call phys_to_conserved(ixFiG^L,ixFi^L,wFi,sFi%x)
      call phys_to_conserved(ixCoG^L,ixCo^L,wCo,sCo%x)
    end if
    end associate
    end subroutine restrict_cells

    subroutine restrict_faces(wFis,wCos)
      double precision,intent(in) :: wFis(sFi%ixGs^S,nws)
      double precision,intent(inout) :: wCos(sCo%ixGs^S,nws)
      do iw=1,nws
        ! Start one layer before
        {do ixCo^DB = ixComin^DB-kr(^DB,iw),ixComax^DB
           ixFi^DB=2*(ixCo^DB-ixComin^DB+kr(^DB,iw))+ixFimin^DB-kr(^DB,iw)\}
           ! This if statement catches the axis where surface is zero:
           if (sCo%surfaceC(ixCo^D,iw)>1.0d-9*sCo%dvolume(ixCo^D)) then ! Normal case
             wCos(ixCo^D,iw)=sum(sFi%surfaceC(ixFi^D:ixFi^D+1-kr(iw,^D),iw)*wFis(ixFi^D:ixFi^D+1-kr(iw,^D),iw)) &
                  /sCo%surfaceC(ixCo^D,iw)
           else ! On axis
             wCos(ixCo^D,iw)=zero
           end if
        {end do\}
      end do
    end subroutine restrict_faces
  end subroutine coarsen_grid

end module mod_coarsen
