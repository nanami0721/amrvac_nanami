! Fixed-normal-flux radial CT wall for ideal MHD in three dimensions.
! The case provides the radial plasma reference and tangential face values.
module mod_mhd_ct_radial_wall
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_global_parameters
  use mod_comm_lib, only: mpistop
  use mod_usr_methods, only: usr_special_bc, usr_set_electric_field, usr_set_wLR
  use mod_yinyang, only: yy_case_wall_faces, yy_case_wall_fluid, yy_case_amr_wall_faces, yy_case_amr_wall_fluid
  use mod_eos, only: eos
  use mod_mhd_phys, only: mhd_internal_e,mhd_b1_split_face_background,rho_,mom,e_
  use mod_functions_bfield, only: mag,get_divb
  use mod_mhd_characteristic, only: mhd_characteristic_basis,mhd_characteristic_open
  implicit none
  private

{^IFTHREED
  public :: ct_radial_wall_configure, ct_radial_wall_use_evolved_halos
  public :: ct_radial_wall_plasma, ct_radial_wall_health
  public :: ct_wall_reference, ct_wall_total, ct_wall_characteristic_delta
  public :: ct_wall_face_calls, ct_wall_limited_calls
  integer,parameter,public :: ct_wall_radial=0, ct_wall_aligned=1, ct_wall_extrapolate=2, ct_wall_characteristic=3

  abstract interface
    subroutine radial_reference(r,v,rho,p)
      double precision,intent(in) :: r
      double precision,intent(out) :: v,rho,p
    end subroutine

    subroutine wall_reference(v,rho,p)
      double precision,intent(out) :: v,rho,p
    end subroutine

    double precision function wall_sample(s,j,k,c)
      import state
      type(state),intent(in) :: s
      integer,intent(in) :: j,k,c
    end function
  end interface

  procedure(radial_reference),pointer :: radial_state=>null()
  procedure(wall_reference),pointer :: face_state=>null()
  procedure(wall_sample),pointer :: tangent_value=>null()
  integer :: wall_mode
  logical :: has_level_tables
  integer(kind=8) :: ct_wall_face_calls=0,ct_wall_limited_calls=0
}

contains

{^IFTHREED
  subroutine ct_radial_wall_configure(mode,level_tables,at_radius,at_wall,tangent)
    integer,intent(in) :: mode
    logical,intent(in) :: level_tables
    procedure(radial_reference) :: at_radius
    procedure(wall_reference) :: at_wall
    procedure(wall_sample) :: tangent

    if(mode<ct_wall_radial.or.mode>ct_wall_characteristic) call mpistop('Unknown CT radial wall mode')
    if(mode==ct_wall_characteristic.and..not.mhd_internal_e) &
      call mpistop('Characteristic CT radial wall requires the internal-energy equation')
    wall_mode=mode
    has_level_tables=level_tables
    radial_state=>at_radius
    face_state=>at_wall
    tangent_value=>tangent
    ct_wall_face_calls=0
    ct_wall_limited_calls=0
    usr_special_bc=>radial_ghost
    usr_set_electric_field=>fixed_flux_emf
    nullify(usr_set_wLR,yy_case_wall_faces,yy_case_wall_fluid,yy_case_amr_wall_faces,yy_case_amr_wall_fluid)
    if(wall_mode==ct_wall_characteristic) usr_set_wLR=>characteristic_face
    if(level_tables) then
      if(wall_mode/=ct_wall_extrapolate) yy_case_amr_wall_faces=>total_faces
      yy_case_amr_wall_fluid=>total_fluid
    else
      call ct_radial_wall_use_evolved_halos()
    end if
  end subroutine

  ! The mesh selects whether block callbacks see total or evolved fields.
  subroutine ct_radial_wall_use_evolved_halos()
    nullify(yy_case_amr_wall_faces,yy_case_amr_wall_fluid)
    if(has_level_tables) then
      if(wall_mode/=ct_wall_extrapolate) yy_case_wall_faces=>evolved_faces
      yy_case_wall_fluid=>evolved_fluid
    else if(wall_mode==ct_wall_characteristic) then
      yy_case_wall_faces=>combined_characteristic_ghost
    else
      if(wall_mode/=ct_wall_extrapolate) yy_case_wall_faces=>evolved_faces
      if(wall_mode==ct_wall_aligned.or.wall_mode==ct_wall_extrapolate) yy_case_wall_fluid=>evolved_fluid
    end if
  end subroutine

  subroutine ct_radial_wall_plasma(ixI^L,ixO^L,w,x,background)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    double precision,intent(in),optional :: background(ixI^S,3)
    integer :: i,j,k
    double precision :: v,rho,p,b(3),bmax
    do i=ixOmin1,ixOmax1
      call radial_state(x(i,ixOmin2,ixOmin3,1),v,rho,p)
      w(i,ixOmin2:ixOmax2,ixOmin3:ixOmax3,rho_)=rho
      w(i,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mom(1))=rho*v
      w(i,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mom(2:3))=0.d0
      w(i,ixOmin2:ixOmax2,ixOmin3:ixOmax3,e_)=p*eos%inv_gamma_minus_1
      if(wall_mode/=ct_wall_radial)then
        do k=ixOmin3,ixOmax3
          do j=ixOmin2,ixOmax2
            b=w(i,j,k,mag(1:3))
            if(present(background))b=b+background(i,j,k,:)
            bmax=maxval(abs(b))
            if(bmax>tiny(one))then
              b=b/bmax
              w(i,j,k,mom(1:3))=rho*v*b(1)*b/dot_product(b,b)
            end if
          end do
        end do
      end if
    end do
    if(.not.mhd_internal_e) w(ixO^S,e_)=w(ixO^S,e_) &
      +half*sum(w(ixO^S,mom(:))**2,dim=ndim+1)/w(ixO^S,rho_) &
      +half*sum(w(ixO^S,mag(:))**2,dim=ndim+1)
  end subroutine

  subroutine radial_ghost(qdt,qt,ixI^L,ixO^L,iB,w,x)
    integer,intent(in) :: ixI^L,ixO^L,iB
    double precision,intent(in) :: qdt,qt,x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    if(iB/=1) call mpistop('CT radial wall expects the inner radial special boundary')
    call ct_radial_wall_plasma(ixI^L,ixO^L,w,x,block%B0(:,:,:,:,0))
  end subroutine

  subroutine fixed_flux_emf(ixI^L,ixO^L,qt,qdt,fE,s)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: qt,qdt
    type(state) :: s
    double precision,intent(inout) :: fE(ixI^S,sdim:3)
    if(.not.s%is_physical_boundary(1))return
    fE(ixOmin1-1,ixOmin2-1:ixOmax2,ixOmin3-1:ixOmax3,2:3)=0.d0
  end subroutine

  subroutine ct_wall_reference(s,j,k,bn,v,rho,p,q)
    type(state),intent(in) :: s
    integer,intent(in) :: j,k
    double precision,intent(in) :: bn,v,rho,p
    double precision,intent(out) :: q(7)
    double precision :: b(3),bmax
    q(1)=rho
    q(5)=p
    q(6)=half*(tangent_value(s,j-1,k,2)+tangent_value(s,j,k,2))
    q(7)=half*(tangent_value(s,j,k-1,3)+tangent_value(s,j,k,3))
    b=[bn,q(6:7)]
    bmax=maxval(abs(b))
    q(2:4)=0.d0
    if(bmax>tiny(one))then
      b=b/bmax
      q(2:4)=v*b(1)*b/dot_product(b,b)
    end if
  end subroutine

  subroutine project(qi,ref,bn,qo)
    double precision,intent(in) :: qi(7),ref(7),bn
    double precision,intent(out) :: qo(7)
    double precision :: rr(7,7),ll(7,7),lambda(7),fraction
    integer :: m
    if(.not.all(ieee_is_finite(qi)).or.qi(1)<=0.or.qi(5)<=0) call mpistop('Invalid CT radial wall donor')
    call mhd_characteristic_basis(qi,bn,eos%gamma,rr,ll,lambda)
    call mhd_characteristic_open(ref,qi-ref,rr,ll,lambda,-1.d0,qo)
    if(.not.all(ieee_is_finite(qo)))call mpistop('Invalid CT radial wall characteristic projection')
    fraction=1.d0
    do m=1,5,4
      if(qo(m)<0.01d0*ref(m))fraction=min(fraction,0.99d0*ref(m)/(ref(m)-qo(m)))
    end do
    if(fraction<1.d0)then
      qo=ref+fraction*(qo-ref)
      ct_wall_limited_calls=ct_wall_limited_calls+1
    end if
  end subroutine

  pure double precision function ct_wall_total(s,i,j,k,c,total_fields) result(value)
    type(state),intent(in) :: s
    integer,intent(in) :: i,j,k,c
    logical,intent(in) :: total_fields
    value=s%ws(i,j,k,c)
    if(.not.total_fields) value=value+s%B01s(i,j,k,c)
  end function

  ! Sample the active shell before changing any ghost cells.
  subroutine ct_wall_characteristic_delta(s,total_fields,dq)
    type(state),intent(in) :: s
    logical,intent(in) :: total_fields
    double precision,intent(out) :: dq(ixGlo2:ixGhi2,ixGlo3:ixGhi3,7)
    double precision :: qi(7),ref(7),qo(7),bn,v,rho,p
    integer :: a,j,k,c,jj,kk
    a=ixMlo1
    call radial_state(s%x(a,ixMlo2,ixMlo3,1),v,rho,p)
    do k=ixGlo3,ixGhi3
      do j=ixGlo2,ixGhi2
        bn=ct_wall_total(s,a-1,j,k,1,total_fields)
        call ct_wall_reference(s,j,k,bn,v,rho,p,ref)
        qi(1)=s%w(a,j,k,rho_)
        if(qi(1)<=zero.or..not.ieee_is_finite(qi(1))) call mpistop('Invalid CT radial wall donor density')
        qi(2:4)=s%w(a,j,k,mom(1:3))/qi(1)
        qi(5)=(eos%gamma-1.d0)*s%w(a,j,k,e_)
        do c=2,3
          jj=j-merge(1,0,c==2);kk=k-merge(1,0,c==3)
          qi(c+4)=half*(ct_wall_total(s,a,j,k,c,total_fields)*s%surfaceC(a,j,k,c) &
            +ct_wall_total(s,a,jj,kk,c,total_fields)*s%surfaceC(a,jj,kk,c))/s%surface(a,j,k,c)
        end do
        call project(qi,ref,bn,qo)
        dq(j,k,:)=qo-ref
      end do
    end do
  end subroutine

  subroutine evolved_faces(s)
    type(state),intent(inout) :: s
    call fill_faces(s,.false.)
  end subroutine

  subroutine total_faces(s)
    type(state),intent(inout) :: s
    call fill_faces(s,.true.)
  end subroutine

  subroutine evolved_fluid(s)
    type(state),intent(inout) :: s
    call fill_fluid(s,.false.)
  end subroutine

  subroutine total_fluid(s)
    type(state),intent(inout) :: s
    call fill_fluid(s,.true.)
  end subroutine

  subroutine combined_characteristic_ghost(s)
    type(state),intent(inout) :: s
    double precision :: dq(ixGlo2:ixGhi2,ixGlo3:ixGhi3,7)
    call ct_wall_characteristic_delta(s,.false.,dq)
    call characteristic_ghost_fluid(s,.false.,dq)
    call update_faces(s,.false.,dq)
  end subroutine

  subroutine fill_faces(s,total_fields)
    type(state),intent(inout) :: s
    logical,intent(in) :: total_fields
    double precision :: dq(ixGlo2:ixGhi2,ixGlo3:ixGhi3,7)
    if(wall_mode==ct_wall_characteristic) then
      call ct_wall_characteristic_delta(s,total_fields,dq)
      call update_faces(s,total_fields,dq)
    else
      call update_faces(s,total_fields)
    end if
  end subroutine

  subroutine update_faces(s,total_fields,dq)
    type(state),intent(inout) :: s
    logical,intent(in) :: total_fields
    double precision,optional,intent(in) :: dq(ixGlo2:ixGhi2,ixGlo3:ixGhi3,7)
    double precision :: value,q,a0,a1,a2,a3
    integer :: i,j,k,c,near
    near=ixMlo1-1
    q=one
    if(stretch_type(1)/=stretch_none) q=qstretch(s%level,1)
    a0=-1-1/(1+q)-1/(1+q+q*q)
    a1=1+2/q**2
    a2=-(1+q+q*q)/(q**3+q**4)
    a3=1/(q**3+q**4+q**5)
    do c=2,3
      do k=ixGlo3-merge(1,0,c==3),ixGhi3
        do j=ixGlo2-merge(1,0,c==2),ixGhi2
          do i=near,ixGlo1,-1
            if(present(dq)) then
              value=tangent_value(s,j,k,c)
              ! The combined fixed-grid hook adds the perturbation to the evolved reference.
              if(.not.has_level_tables) value=value-s%B01s(i,j,k,c)
              value=value+half*(dq(max(j,ixGlo2),max(k,ixGlo3),c+4) &
                +dq(min(j+merge(1,0,c==2),ixGhi2),min(k+merge(1,0,c==3),ixGhi3),c+4))
            else if(i==near) then
              value=tangent_value(s,j,k,c)
            else
              value=((a0-a1)*ct_wall_total(s,i+1,j,k,c,total_fields) &
                +(a1-a2)*ct_wall_total(s,i+2,j,k,c,total_fields) &
                +(a2-a3)*ct_wall_total(s,i+3,j,k,c,total_fields)+a3*ct_wall_total(s,i+4,j,k,c,total_fields))/a0
            end if
            s%ws(i,j,k,c)=value
            if(.not.total_fields.and.(has_level_tables.or..not.present(dq))) s%ws(i,j,k,c)=value-s%B01s(i,j,k,c)
          end do
        end do
      end do
    end do
  end subroutine

  subroutine fill_fluid(s,total_fields)
    type(state),intent(inout) :: s
    logical,intent(in) :: total_fields
    double precision :: dq(ixGlo2:ixGhi2,ixGlo3:ixGhi3,7)
    integer :: ixO^L
    ixO^L=ixG^LL;ixOmax1=ixMlo1-1
    if(wall_mode==ct_wall_characteristic) then
      call ct_wall_characteristic_delta(s,total_fields,dq)
      call characteristic_ghost_fluid(s,total_fields,dq)
    else if(total_fields) then
      call ct_radial_wall_plasma(ixG^LL,ixO^L,s%w,s%x)
    else
      call ct_radial_wall_plasma(ixG^LL,ixO^L,s%w,s%x,s%B0(:,:,:,:,0))
    end if
  end subroutine

  subroutine characteristic_ghost_fluid(s,total_fields,dq)
    type(state),intent(inout) :: s
    logical,intent(in) :: total_fields
    double precision,intent(in) :: dq(ixGlo2:ixGhi2,ixGlo3:ixGhi3,7)
    double precision :: ref(7),qo(7),bn,v,rho,p
    integer :: i,j,k
    do i=ixGlo1,ixMlo1-1
      call radial_state(s%x(i,ixMlo2,ixMlo3,1),v,rho,p)
      do k=ixGlo3,ixGhi3
        do j=ixGlo2,ixGhi2
          bn=ct_wall_total(s,ixMlo1-1,j,k,1,total_fields)
          call ct_wall_reference(s,j,k,bn,v,rho,p,ref)
          qo=ref+dq(j,k,:)
          if(qo(1)<=0.or.qo(5)<=0) call mpistop('Invalid CT radial wall ghost density or pressure')
          s%w(i,j,k,rho_)=qo(1)
          s%w(i,j,k,mom(1:3))=qo(1)*qo(2:4)
          if(has_level_tables) then
            s%w(i,j,k,e_)=qo(5)*eos%inv_gamma_minus_1
          else
            s%w(i,j,k,e_)=qo(5)/(eos%gamma-1.d0)
          end if
        end do
      end do
    end do
  end subroutine

  subroutine characteristic_face(ixI^L,ixO^L,qt,wLC,wRC,wLp,wRp,s,idir)
    type(state) :: s
    integer,intent(in) :: ixI^L,ixO^L,idir
    double precision,intent(in) :: qt
    double precision,intent(inout) :: wLC(ixI^S,nw),wRC(ixI^S,nw),wLp(ixI^S,nw),wRp(ixI^S,nw)
    integer :: i,j,k
    double precision :: static(3),bgl(3),bgr(3),bn,ref(7),qi(7),qo(7),v,rho,p
    if(idir/=1.or.node(pig1_,block%igrid)/=1)return
    i=ixMlo1-1
    if(i<ixOmin1.or.i>ixOmax1)return
    call face_state(v,rho,p)
    do k=ixOmin3,ixOmax3
      do j=ixOmin2,ixOmax2
        call mhd_b1_split_face_background(i,j,k,1,+1,static,bgr)
        call mhd_b1_split_face_background(i,j,k,1,-1,static,bgl)
        bn=wRp(i,j,k,mag(1))+bgr(1)
        call ct_wall_reference(block,j,k,bn,v,rho,p,ref)
        qi=[wRp(i,j,k,rho_),wRp(i,j,k,mom(1:3)),wRp(i,j,k,e_),wRp(i,j,k,mag(2:3))+bgr(2:3)]
        call project(qi,ref,bn,qo)
        wLp(i,j,k,rho_)=qo(1);wLC(i,j,k,rho_)=qo(1)
        wLp(i,j,k,mom(1:3))=qo(2:4);wLC(i,j,k,mom(1:3))=qo(1)*qo(2:4)
        wLp(i,j,k,e_)=qo(5);wLC(i,j,k,e_)=qo(5)/(eos%gamma-1.d0)
        wLp(i,j,k,mag(2:3))=qo(6:7)-bgl(2:3)
        wLC(i,j,k,mag(2:3))=wLp(i,j,k,mag(2:3))
        ct_wall_face_calls=ct_wall_face_calls+1
      end do
    end do
  end subroutine
  subroutine ct_radial_wall_health(it,characteristic_label,divb_label)
    integer,intent(in) :: it
    character(len=*),optional,intent(in) :: characteristic_label,divb_label
    integer :: n,g,rank
    double precision :: divb(ixG^T),local,maximum
    integer(kind=8) :: totals(2)
    character(len=:),allocatable :: label
    if(wall_mode==ct_wall_characteristic)then
      call MPI_ALLREDUCE([ct_wall_face_calls,ct_wall_limited_calls],totals,2,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,ierrmpi)
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierrmpi)
      if(rank==0) then
        label='CT radial wall characteristic face calls, positivity limits '
        if(present(characteristic_label)) label=characteristic_label
        write(*,*) label,totals
      end if
    end if
    local=0.d0
    do n=1,igridstail
      g=igrids(n);block=>ps(g)
      if(.not.all(ieee_is_finite(block%w(ixM^T,1:nw))))call mpistop('nonfinite active field')
      if(minval(block%w(ixM^T,rho_))<=0.or.minval(block%w(ixM^T,e_))<=0)call mpistop('nonpositive plasma')
      call get_divb(block%w,ixG^LL,ixM^LL,divb)
      if(.not.all(ieee_is_finite(divb(ixM^T))))call mpistop('Nonfinite CT divB')
      local=max(local,maxval(abs(divb(ixM^T))))
    end do
    call MPI_ALLREDUCE(local,maximum,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierrmpi)
    call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierrmpi)
    if(rank==0) then
      label='CT_RADIAL_WALL_ACTIVE_DIVB '
      if(present(divb_label)) label=divb_label
      write(*,'(a,es24.15)') label,maximum
    end if
    if(it==0.and.maximum>1.d-8)call mpistop('CT wind active divergence failed')
  end subroutine
}
end module
