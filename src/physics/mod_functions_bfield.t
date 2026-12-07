module mod_functions_bfield

  implicit none
  private

  public :: get_divb, get_total_bfield

  !> Indices of the magnetic field
  integer, allocatable, public :: mag(:)

contains

  !> Read cell-centered physical B for a diagnostic or refinement callback.
  !> Pass the corresponding state (block inside usr_refine_grid, for example).
  subroutine get_total_bfield(s,ixI^L,ixO^L,w,b)
    use mod_global_parameters
    type(state),intent(in) :: s
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: w(ixI^S,nw)
    double precision,intent(out) :: b(ixI^S,ndir)
    b(ixO^S,:)=w(ixO^S,iw_mag(:))
    if(B0field) b(ixO^S,:)=b(ixO^S,:)+s%B0(ixO^S,:,0)
  end subroutine get_total_bfield

  !> Calculate div B within ixO
  subroutine get_divb(w,ixI^L,ixO^L,divb,nth_in)
    use mod_global_parameters
    use mod_geometry

    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: w(ixI^S,1:nw)
    double precision, intent(inout) :: divb(ixI^S)
    integer, intent(in), optional   :: nth_in
    integer                         :: ixC^L, idir, nth
    double precision :: residual(ixI^S,ndir)

    if(present(nth_in)) then
      nth=nth_in
    else
      nth=1
    endif

    if(stagger_grid) then
      divb(ixO^S)=0.d0
      do idir=1,ndim
        ixC^L=ixO^L-kr(idir,^D);
        divb(ixO^S)=divb(ixO^S)+block%ws(ixO^S,idir)*block%surfaceC(ixO^S,idir)-&
                                block%ws(ixC^S,idir)*block%surfaceC(ixC^S,idir)
        if(mhd_b1_split) divb(ixO^S)=divb(ixO^S) &
          +block%B01s(ixO^S,idir)*block%surfaceC(ixO^S,idir) &
          -block%B01s(ixC^S,idir)*block%surfaceC(ixC^S,idir)
      end do
      divb(ixO^S)=divb(ixO^S)/block%dvolume(ixO^S)
    else
      residual=w(ixI^S,mag(1:ndir))
      if(mhd_b1_split) residual=residual+block%B01(ixI^S,:)
      select case(typediv)
      case("central")
        call divvector(residual,ixI^L,ixO^L,divb,nth)
      case("limited")
        call divvectorS(residual,ixI^L,ixO^L,divb)
      end select
    end if
  end subroutine get_divb


end module mod_functions_bfield
