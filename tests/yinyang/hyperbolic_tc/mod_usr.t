module mod_usr
  use mod_mhd
  use mod_yinyang, only: yy_basis
  use mod_physics, only: phys_to_conserved
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: usr_init
contains
  subroutine usr_init()
    unit_length=1.d9
    unit_temperature=1.d6
    unit_numberdensity=1.d9
    call set_coordinate_system('yinyang')
    call mhd_activate()
    usr_refine_grid=>refine_after_step
    usr_init_one_grid=>initial
    usr_process_grid=>check_heat_flux
  end subroutine

  subroutine initial(ixI^L,ixO^L,w,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    double precision :: rf(ixI^S)
    double precision :: basis(3,3),dir(3),z
    integer :: i,j,k
    dir=[1.d0,2.d0,3.d0]/sqrt(14.d0)
    w(ixO^S,:)=0.d0
    w(ixO^S,rho_)=1.d0
    call eos%get_Rfactor(w,x,ixI^L,ixO^L,rf)
    do k=ixOmin3,ixOmax3
      do j=ixOmin2,ixOmax2
        call yy_basis(x(ixOmin1,j,k,2),x(ixOmin1,j,k,3),yy_patch,basis)
        do i=ixOmin1,ixOmax1
          z=x(i,j,k,1)*dot_product(dir,basis(:,1))
          w(i,j,k,p_)=rf(i,j,k)*(1.d0+0.1d0*z)
          w(i,j,k,mag(:))=matmul(transpose(basis),dir)*1.d-3
        end do
      end do
    end do
    call phys_to_conserved(ixI^L,ixO^L,w,x)
  end subroutine

  subroutine refine_after_step(igrid,level,ixI^L,ixO^L,qt,w,x,refine,coarsen)
    integer,intent(in) :: igrid,level,ixI^L,ixO^L
    double precision,intent(in) :: qt,w(ixI^S,nw),x(ixI^S,ndim)
    integer,intent(inout) :: refine,coarsen
    if(it<1.or.yy_patch/=0) return
    if(level==1.and.node(pig1_,igrid)==1.and.node(pig2_,igrid)==2.and.node(pig3_,igrid)==5) refine=1
    if(level==2) coarsen=-1
  end subroutine

  subroutine check_heat_flux(igrid,level,ixI^L,ixO^L,qt,w,x)
    integer,intent(in) :: igrid,level,ixI^L,ixO^L
    double precision,intent(in) :: qt,x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    double precision :: r
    integer :: i,j,k
    if(it/=1) return
    do k=ixOmin3,ixOmax3
      do j=ixOmin2,ixOmax2
        do i=ixOmin1,ixOmax1
          r=x(i,j,k,1)
          if(r<1.2d0.or.r>1.8d0) cycle
          if(.not.ieee_is_finite(w(i,j,k,qpar_)).or.w(i,j,k,qpar_)>=0.d0) &
            call mpistop('heat flux not down the imposed field-aligned temperature gradient')
        end do
      end do
    end do
  end subroutine
end module
