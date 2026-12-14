module mod_usr
  use mod_mhd
  use mod_b0, only: b1_rebuild_from_faces,b1_remove_background
  use mod_physics, only: phys_to_conserved
  use mod_yinyang, only: yy_basis
  implicit none
  private
  public :: usr_init
  integer :: profile=0
  logical :: spherical_test=.false.
contains
  subroutine usr_init()
    integer :: n,ios
    namelist /topology_test/ profile,spherical_test
    do n=1,size(par_files)
      open(unitpar,file=trim(par_files(n)),status='old')
      read(unitpar,topology_test,iostat=ios)
      close(unitpar)
      if(ios>0) call mpistop('invalid topology_test')
    end do
    if(spherical_test) then
      call set_coordinate_system('spherical')
    else
      call set_coordinate_system('yinyang')
    end if
    usr_init_one_grid=>initial
    usr_set_parameters=>units
    usr_init_vector_potential=>potential
    usr_refine_grid=>mesh
    call mhd_activate()
  end subroutine

  subroutine units()
    unit_length=const_RSun
    unit_numberdensity=1.d9
    unit_temperature=1.d6
    unit_density=1.4d0*1.67262d-24*unit_numberdensity
    unit_pressure=2.3d0*unit_numberdensity*1.3806d-16*unit_temperature
    unit_magneticfield=sqrt(4*dpi*unit_pressure)
    unit_velocity=sqrt(unit_pressure/unit_density)
    unit_time=unit_length/unit_velocity
  end subroutine

  subroutine initial(ixI^L,ixO^L,w,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    integer :: i,j,k
    double precision :: basis(3,3),pos(3),field(3),axis(3)
    w(ixO^S,:)=zero
    do k=ixOmin3,ixOmax3
      do j=ixOmin2,ixOmax2
        call yy_basis(x(ixOmin1,j,k,2),x(ixOmin1,j,k,3),yy_patch,basis)
        do i=ixOmin1,ixOmax1
          w(i,j,k,rho_)=one
          w(i,j,k,p_)=one
          axis=[0.36d0,-0.48d0,0.8d0]
          pos=x(i,j,k,1)*basis(:,1)
          select case(profile)
          case(0)
            field=basis(:,1)/x(i,j,k,1)**2
          case(1)
            field=axis
          case(2)
            field=[-0.7d0*pos(2),0.7d0*pos(1),one]
          case(3)
            field=(3*dot_product(axis,basis(:,1))*basis(:,1)-axis)/x(i,j,k,1)**3
          case(4)
            field=zero
          case(5)
            field=[-pos(2),pos(1),zero]
          case default
            call mpistop('Invalid topology profile')
          end select
          w(i,j,k,mag(1:3))=matmul(transpose(basis),field)
        end do
      end do
    end do
    if(stagger_grid) then
      call b_from_vector_potential(block%ixGs^L,ixI^L,ixO^L,block%ws,x)
      call mhd_face_to_center(ixO^L,block)
    end if
    call phys_to_conserved(ixI^L,ixO^L,w,x)
    if(mhd_b1_split) then
      block%B01s=half*block%ws
      call b1_rebuild_from_faces(block)
      call b1_remove_background(ixI^L,ixO^L,w,block%B01)
      block%ws=block%ws-block%B01s
    end if
  end subroutine

  subroutine potential(ixI^L,ixO^L,x,a,idir)
    integer,intent(in) :: ixI^L,ixO^L,idir
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(out) :: a(ixI^S)
    integer :: ix^D
    double precision :: frame(3,3),pos(3)
    {do ix^DB=ixOmin^DB,ixOmax^DB\}
      call yy_basis(x(ix^D,2),x(ix^D,3),yy_patch,frame)
      pos=x(ix^D,1)*frame(:,1)
      a(ix^D)=0.025d0*dot_product([-pos(2),pos(1),zero],frame(:,idir))
    {end do\}
  end subroutine

  subroutine mesh(igrid,level,ixI^L,ixO^L,qt,w,x,refine,coarsen)
    integer,intent(in) :: igrid,level,ixI^L,ixO^L
    double precision,intent(in) :: qt,w(ixI^S,nw),x(ixI^S,ndim)
    integer,intent(inout) :: refine,coarsen
    if(yy_patch==0.and.level<refine_max_level) then
      if(all([node(pig1_,igrid),node(pig2_,igrid),node(pig3_,igrid)]==[1,2,5]*2**(level-1))) refine=1
    end if
  end subroutine
end module
