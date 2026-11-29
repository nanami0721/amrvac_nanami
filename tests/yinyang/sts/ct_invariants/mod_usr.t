module mod_usr
  use, intrinsic :: iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_mhd
  use mod_eos, only: eos
  use mod_ghostcells_update, only: bcphys
  use mod_mhd_phys, only: mhd_internal_e
  use mod_physics, only: phys_to_conserved,phys_total_energy
  use mod_supertimestepping, only: set_dt_sts_ncycles,sts_add_source
  use mod_yinyang, only: yy_basis
  implicit none
  private
  public :: usr_init

  integer :: wall_preparations=0

  type :: initial_state
    integer(int64),allocatable :: faces(:),centered(:)
    double precision,allocatable :: energy(:,:,:),divb(:,:,:)
  end type initial_state

contains

  subroutine usr_init()
    unit_length=1.d9
    unit_temperature=1.d6
    unit_numberdensity=1.d9
    call set_coordinate_system('yinyang')
    call mhd_activate()
    usr_init_one_grid=>initial
    usr_init_vector_potential=>potential
    usr_refine_grid=>flags
    usr_prepare_boundary=>prepare_wall
    usr_special_bc=>wall_fluid
    usr_set_electric_field=>wall_emf
    usr_process_global=>check_sts_step
  end subroutine

  subroutine initial(ixI^L,ixO^L,w,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    double precision :: gas_constant(ixI^S),frame(3,3),r,t
    integer :: i,j,k

    w(ixO^S,:)=0.d0
    w(ixO^S,rho_)=1.d0
    call eos%get_Rfactor(w,x,ixI^L,ixO^L,gas_constant)
    do k=ixOmin3,ixOmax3
      do j=ixOmin2,ixOmax2
        call yy_basis(x(ixOmin1,j,k,2),x(ixOmin1,j,k,3),yy_patch,frame)
        do i=ixOmin1,ixOmax1
          r=x(i,j,k,1)
          t=1.d0+0.2d0*sin(dpi*(r-1.d0))**2*(1.d0+0.4d0*frame(3,1))
          w(i,j,k,p_)=gas_constant(i,j,k)*t
          w(i,j,k,mom(:))=matmul(transpose(frame),[0.013d0,-0.021d0,0.034d0])
        end do
      end do
    end do
    call b_from_vector_potential(block%ixGs^L,ixI^L,ixO^L,block%ws,x)
    call mhd_face_to_center(ixO^L,block)
    call phys_to_conserved(ixI^L,ixO^L,w,x)
  end subroutine

  subroutine potential(ixI^L,ixO^L,x,a,idir)
    integer,intent(in) :: ixI^L,ixO^L,idir
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(out) :: a(ixI^S)
    double precision :: frame(3,3),r(3),cart(3)
    integer :: ix^D

    {do ix^DB=ixOmin^DB,ixOmax^DB\}
      call yy_basis(x(ix^D,2),x(ix^D,3),yy_patch,frame)
      r=x(ix^D,1)*frame(:,1)
      ! A = B x r / 2 for the constant common Cartesian field.
      cart=0.5d0*[-0.01d0*r(3)-0.03d0*r(2), &
        0.03d0*r(1)-0.02d0*r(3),0.02d0*r(2)+0.01d0*r(1)]
      a(ix^D)=dot_product(cart,frame(:,idir))
    {end do\}
  end subroutine

  subroutine flags(g,level,ixI^L,ixO^L,qt,w,x,refine,coarsen)
    integer,intent(in) :: g,level,ixI^L,ixO^L
    double precision,intent(in) :: qt,w(ixI^S,nw),x(ixI^S,ndim)
    integer,intent(inout) :: refine,coarsen

    refine=-1
    coarsen=-1
    if(it<1.and.it_max>0) return
    if(yy_patch/=0.or.level>=refine_max_level) return
    if(node(pig1_,g)/=1.or.node(pig2_,g)/=1) return
    if(rnode(rpxmin3_,g)<=0.015d0.and.rnode(rpxmax3_,g)>0.015d0) refine=1
  end subroutine

  subroutine prepare_wall(time,qdt)
    double precision,intent(in) :: time,qdt
    wall_preparations=wall_preparations+1
  end subroutine

  subroutine wall_fluid(qdt,qt,ixI^L,ixO^L,iB,w,x)
    integer,intent(in) :: ixI^L,ixO^L,iB
    double precision,intent(in) :: qdt,qt,x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)

    if(iB/=1) call mpistop('CT STS test: unexpected special boundary')
    w(ixO^S,rho_)=1.d0
    w(ixO^S,mom(:))=0.d0
    w(ixO^S,p_)=1.01d0+0.005d0*x(ixO^S,2)
    call phys_to_conserved(ixI^L,ixO^L,w,x)
  end subroutine

  subroutine wall_emf(ixI^L,ixO^L,qt,qdt,edge,s)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: qt,qdt
    double precision,intent(inout) :: edge(ixI^S,sdim:3)
    type(state) :: s
    integer :: i

    if(.not.s%is_physical_boundary(1)) return
    i=ixOmin1-1
    edge(i,ixOmin2:ixOmax2,ixOmin3-1:ixOmax3,2)=0.d0
    edge(i,ixOmin2-1:ixOmax2,ixOmin3:ixOmax3,3)=0.d0
  end subroutine

  subroutine check_sts_step(iit,qt)
    integer,intent(in) :: iit
    double precision,intent(in) :: qt
    type(initial_state),allocatable :: saved(:)
    integer :: n,g,level,cell(3),bn(3),nn(3),root(3),i,j,k
    integer :: local_count(5),total(5),preparations
    double precision :: divb(ixG^T),step,change,local_change(4),maximum(4),wall_tol
    logical :: old_total,wall,seam

    if(.not.time_advance.or.iit/=it_max) return
    if(.not.stagger_grid.or..not.yy_ct_experimental) call mpistop('CT STS test: CT must be active')
    allocate(saved(igridstail))
    bn=[block_nx1,block_nx2,block_nx3]
    do n=1,igridstail
      g=igrids(n)
      saved(n)%faces=transfer(ps(g)%ws,0_int64,size(ps(g)%ws))
      saved(n)%centered=transfer(ps(g)%w(ixG^T,mag(1):mag(3)),0_int64,product(shape(ps(g)%w(:,:,:,1)))*3)
      saved(n)%energy=ps(g)%w(:,:,:,e_)
      allocate(saved(n)%divb(ixG^T))
      call measure_divergence(ps(g),saved(n)%divb)
    end do

    step=1.d-4
    if(set_dt_sts_ncycles(step)) then
      if(step>=1.d-4) call mpistop('CT STS test: invalid conduction step reduction')
    end if
    if(step<=0.d0.or.step>1.d-4) call mpistop('CT STS test: invalid conduction time step')
    preparations=wall_preparations
    if(preparations==0) call mpistop('CT STS test: special wall was never initialized')
    old_total=phys_total_energy
    ! The time loop enables in-patch AMR refluxing for this standalone STS call.
    call sts_add_source(step)
    if(.not.bcphys) call mpistop('CT STS test: physical boundary updates stayed disabled')
    if(wall_preparations/=preparations) call mpistop('CT STS test: radial boundary callback ran during STS')
    if(.not.stagger_grid) call mpistop('CT STS test: lost staggered representation')
    if(phys_total_energy.neqv.old_total) call mpistop('CT STS test: lost energy representation')

    local_count=0
    local_change=0.d0
    do n=1,igridstail
      g=igrids(n)
      level=node(plevel_,g)
      if(level==1) local_count(1)=local_count(1)+1
      if(level>1) local_count(2)=local_count(2)+1
      if(any(transfer(ps(g)%ws,0_int64,size(ps(g)%ws))/=saved(n)%faces)) &
        call mpistop('CT STS test: staggered field changed')
      if(any(transfer(ps(g)%w(ixG^T,mag(1):mag(3)),0_int64,size(saved(n)%centered))/=saved(n)%centered)) &
        call mpistop('CT STS test: centered magnetic field changed')
      call measure_divergence(ps(g),divb)
      local_change(1)=max(local_change(1),maxval(abs(saved(n)%divb(ixM^T))))
      if(any(divb(ixM^T)/=saved(n)%divb(ixM^T))) call mpistop('CT STS test: discrete divergence changed')
      if(.not.all(ieee_is_finite(ps(g)%w(:,:,:,e_)))) call mpistop('CT STS test: nonfinite energy')
      local_change(2)=max(local_change(2),maxval(abs(ps(g)%w(ixM^T,e_)-saved(n)%energy(ixM^T))))
      nn=[ng1(level),ng2(level),ng3(level)]*bn
      root=([node(pig1_,g),node(pig2_,g),node(pig3_,g)]-1)*bn
      do k=ixGlo3,ixGhi3
        do j=ixGlo2,ixGhi2
          cell(2:3)=root(2:3)+[j-ixMlo2,k-ixMlo3]
          seam=any(cell(2:3)<0).or.any(cell(2:3)>=nn(2:3))
          do i=ixGlo1,ixGhi1
            cell(1)=root(1)+i-ixMlo1
            wall=cell(1)<0.or.cell(1)>=nn(1)
            if(.not.(wall.or.seam)) cycle
            change=abs(ps(g)%w(i,j,k,e_)-saved(n)%energy(i,j,k))
            if(wall) then
              local_count(3)=local_count(3)+1
              if(seam) local_count(4)=local_count(4)+1
              local_change(3)=max(local_change(3),change)
              ! The total to internal to total conversion may round a frozen value.
              wall_tol=0.d0
              if(old_total) wall_tol=8.d0*epsilon(1.d0)*max(1.d0,abs(saved(n)%energy(i,j,k)))
              if(change>wall_tol) call mpistop('CT STS test: frozen radial energy changed')
            else
              local_count(5)=local_count(5)+1
              local_change(4)=max(local_change(4),change)
            end if
          end do
        end do
      end do
    end do

    call MPI_ALLREDUCE(local_count,total,size(total),MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierrmpi)
    call MPI_ALLREDUCE(local_change,maximum,size(maximum),MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierrmpi)
    if(yy_world_rank==0) write(*,'(a,1x,l1,5(1x,i0),5(1x,es16.8))') 'CT STS', &
      mhd_internal_e,total,step,maximum
    if(total(1)==0.or.any(total(3:5)==0)) call mpistop('CT STS test: insufficient geometric coverage')
    if(refine_max_level>1.and.total(2)==0) call mpistop('CT STS test: missing refined leaves')
    if(maximum(1)>1.d-12) call mpistop('CT STS test: manufactured field is not discretely solenoidal')
    if(maximum(2)<1.d-8.or.maximum(4)<1.d-8) call mpistop('CT STS test: conduction signal too small')
  end subroutine

  subroutine measure_divergence(s,divb)
    type(state),intent(in) :: s
    double precision,intent(out) :: divb(ixG^T)
    double precision :: right_flux,left_flux
    integer :: i,j,k,axis,left(3)

    do k=ixMlo3,ixMhi3
      do j=ixMlo2,ixMhi2
        do i=ixMlo1,ixMhi1
          divb(i,j,k)=0.d0
          do axis=1,3
            left=[i,j,k]
            left(axis)=left(axis)-1
            right_flux=s%ws(i,j,k,axis)*s%surfaceC(i,j,k,axis)
            left_flux=s%ws(left(1),left(2),left(3),axis)*s%surfaceC(left(1),left(2),left(3),axis)
            divb(i,j,k)=divb(i,j,k)+right_flux-left_flux
          end do
          divb(i,j,k)=divb(i,j,k)/s%dvolume(i,j,k)
        end do
      end do
    end do
  end subroutine

end module mod_usr
