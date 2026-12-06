module mod_usr
  use mod_mhd
  use mod_yinyang, only: yy_case_wall_faces, yy_case_wall_fluid
  use mod_physics, only: phys_get_pthermal
  use mod_functions_bfield, only: get_divb
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  logical :: native=.false.
  integer(kind=8) :: char_faces=0, char_limited=0
  character(len=24) :: wind_inner_bc="legacy"
  integer :: variant=0
  double precision,allocatable :: wall(:,:,:)
  double precision :: base_speed, parker_u0, critical_radius
  double precision, parameter :: gam=1.05d0, temp=2.01d0, rb=1.8d0, rhob=6.9289614722927535d-3
  double precision, parameter :: gas_r=1.653d4, tc_kelvin=2.01d6
  double precision, parameter :: solar_gm=6.6726d-11 * 1.989d30
  double precision, parameter :: hpar=solar_gm/(6.963d8*gas_r*tc_kelvin)
  double precision, parameter :: mupar=5.d0-3.d0*gam, epar=(gam-1.d0)/mupar
  integer :: field_unit,dims(3)
  double precision :: bounds(6)
contains
  subroutine usr_init()
    integer  ::  n
    namelist /off_init/ variant,wind_inner_bc
    do n=1,size(par_files)
      open(unitpar,file=trim(par_files(n)),status='old')
      read(unitpar,off_init,end=10)
10    close(unitpar)
    end do
    if(native)then
      call set_coordinate_system('spherical')
    else
      call set_coordinate_system('yinyang')
    end if
    usr_set_parameters=>parameters
    usr_init_one_grid=>initial
    usr_special_bc=>inner
    usr_set_electric_field=>boundary_emf
    usr_gravity=>gravity
    usr_process_global=>check

    if(variant==3)then
      if(wind_inner_bc/='char_reference')call mpistop('Y3 requires char_reference')
      yy_case_wall_faces=>characteristic_halos
      usr_set_wLR=>characteristic_face
    else
      if(wind_inner_bc/='legacy')call mpistop('unexpected inner boundary mode')
      if(variant/=2)yy_case_wall_faces=>fixed_tangent
      if(variant>0)yy_case_wall_fluid=>aligned_ghost
    end if
    call mhd_activate()
  end subroutine

  subroutine parameters()
    integer :: i
    double precision :: lo,hi,x0,fval
    if(.not.mhd_b1_split.or..not.b1_split_zero_potential)call mpistop('0415 requires B1 split with zero B00')
    if(variant<0.or.variant>3)call mpistop('unknown boundary variant')
    unit_length=6.955d10
    unit_numberdensity=1.d9
    unit_temperature=1.d6
    unit_density=1.4d0*1.67262d-24*unit_numberdensity
    unit_pressure=2.3d0*unit_numberdensity*1.3806d-16*unit_temperature
    unit_magneticfield=sqrt(4*dpi*unit_pressure)
    unit_velocity=sqrt(unit_pressure/unit_density)
    unit_time=unit_length/unit_velocity
    lo=0.d0
    hi=2.d0
    do i=1,64
      x0=(lo+hi)/2
      fval=x0+gam/(gam-1)-hpar-(4/hpar)**(4*epar)*(gam/2)**(2/mupar)*x0**epar/epar
      if(fval>0)then
        lo=x0
      else
        hi=x0
      end if
    end do
    parker_u0=sqrt((lo+hi)/2)
    critical_radius=(hpar/4)**((gam+1)/mupar)*(2/(gam*parker_u0**(gam-1)))**(2/mupar)
    base_speed=speed(rb)
    if(abs(base_speed*unit_velocity/1.d5-72.091d0)>.02d0)call mpistop('Parker base velocity mismatch')
    if(mype==0)write(*,*)'0415 variant, base km/s, time unit s ',variant,base_speed*unit_velocity/1.d5,unit_time
  end subroutine

  subroutine load_wall()
    integer :: iu
    character(len=16) :: file
    if(allocated(wall))return
    file='yin-wall.bin'
    if(yy_patch==1)file='yang-wall.bin'
    allocate(wall(-6:domain_nx2+6,-6:domain_nx3+6,2:3))
    open(newunit=iu,file=trim(file),action='read',status='old',access='stream',form='unformatted')
    read(iu)wall
    close(iu)
  end subroutine

  double precision function speed(r)
    double precision,intent(in) :: r
    double precision :: lo,hi,x,fval,amin,coef
    integer :: i
    coef=gam/(gam-1)*(parker_u0/r**2)**(gam-1)
    amin=(coef*(gam-1)/2)**(2/(gam+1))
    if(r<critical_radius)then
      lo=1.d-14
      hi=amin
    else
      lo=amin
      hi=100.d0
    end if
    do i=1,55
      x=(lo+hi)/2
      fval=x+coef*x**((1-gam)/2)-hpar/r-(parker_u0**2+gam/(gam-1)-hpar)
      if((r<critical_radius).eqv.(fval>0.d0))then
        lo=x
      else
        hi=x
      end if
    end do
    speed=sqrt(2*gas_r*tc_kelvin*(lo+hi)/2)*100/unit_velocity
  end function

  subroutine plasma(ixI^L,ixO^L,w,x,background)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    double precision,intent(in),optional :: background(ixI^S,3)
    integer :: i,j,k
    double precision :: r,v,rho,b(3),bmax
    do i=ixOmin1,ixOmax1
      r=x(i,ixOmin2,ixOmin3,1);v=speed(r)
      rho=rhob*base_speed*rb**2/(r*r*v)
      w(i,ixOmin2:ixOmax2,ixOmin3:ixOmax3,rho_)=rho
      w(i,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mom(1))=rho*v
      w(i,ixOmin2:ixOmax2,ixOmin3:ixOmax3,mom(2:3))=0.d0
      w(i,ixOmin2:ixOmax2,ixOmin3:ixOmax3,e_)=rhob*temp*(rho/rhob)**gam*eos%inv_gamma_minus_1
      if(variant>0)then
        do k=ixOmin3,ixOmax3
          do j=ixOmin2,ixOmax2
            b=w(i,j,k,mag(1:3))
            if(present(background))b=b+background(i,j,k,:)
            bmax=maxval(abs(b))
            if(bmax>tiny(1.d0))then
              b=b/bmax
              w(i,j,k,mom(1:3))=rho*v*b(1)*b/dot_product(b,b)
            end if
          end do
        end do
      end if
    end do
  end subroutine

  subroutine initial(ixI^L,ixO^L,w,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    integer :: j,k,c,shape(3),start(3),lo(3),hi(3)
    integer(kind=8) :: offset,pos
    logical,save :: opened=.false.
    character(len=32) :: file
    if(.not.stagger_grid.or..not.mhd_internal_e) &
      call mpistop('OFF diagnostic requires CT, internal energy')
    if(.not.opened)then
      file='sphere.bin'
      if(.not.native)then
        file='yin.bin'
        if(yy_patch==1)file='yang.bin'
      end if
      open(newunit=field_unit,file=trim(file),status='old',action='read',access='stream',form='unformatted')
      read(field_unit) dims,bounds
      if(any(dims/=[domain_nx1,domain_nx2,domain_nx3]))call mpistop('OFF face grid size mismatch')
      if(maxval(abs(bounds-[xprobmin1,xprobmax1,xprobmin2,xprobmax2,xprobmin3,xprobmax3]))>1.d-12) &
        call mpistop('OFF face grid coordinates mismatch')
      opened=.true.
    end if
    start=([node(pig1_,block%igrid),node(pig2_,block%igrid),node(pig3_,block%igrid)]-1)*[block_nx1,block_nx2,block_nx3]
    offset=61_8
    block%ws=0.d0
    do c=1,3
      shape=dims;shape(c)=shape(c)+1
      lo=[ixOmin1,ixOmin2,ixOmin3];hi=[ixOmax1,ixOmax2,ixOmax3];lo(c)=lo(c)-1
      do k=lo(3),hi(3)
        do j=lo(2),hi(2)
          pos=offset+8_8*(start(1)+int(shape(1),8)*(start(2)+j-lo(2)+int(shape(2),8)*(start(3)+k-lo(3))))
          read(field_unit,pos=pos) block%ws(lo(1):hi(1),j,k,c)
        end do
      end do
      offset=offset+8_8*int(shape(1),8)*shape(2)*shape(3)
    end do
    call mhd_face_to_center(ixO^L,block)
    call plasma(ixI^L,ixO^L,w,x)
  end subroutine

  subroutine inner(qdt,qt,ixI^L,ixO^L,iB,w,x)
    integer,intent(in) :: ixI^L,ixO^L,iB
    double precision,intent(in) :: qdt,qt,x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    if(iB/=1)call mpistop('0415 unexpected special boundary')
    call plasma(ixI^L,ixO^L,w,x,block%B0(:,:,:,:,0))
  end subroutine

  subroutine aligned_ghost(s)
    type(state),intent(inout) :: s
    integer :: ixO^L
    ixOmin^D=ixGlo^D; ixOmax^D=ixGhi^D;
    ixOmax1=ixMlo1-1
    call plasma(ixG^LL,ixO^L,s%w,s%x,s%B0(:,:,:,:,0))
  end subroutine

  subroutine fixed_tangent(s)
    type(state),intent(inout) :: s
    integer :: i,j,k,c,j0,k0,jj,kk,near,ixI^L,ixO^L
    double precision :: q,a0,a1,a2,a3,delta
    ixImin^D=ixGlo^D; ixImax^D=ixGhi^D;
    ixOmin^D=ixGlo^D; ixOmax^D=ixGhi^D;
    ixOmax1=ixMlo1-1
    call load_wall()
    q=qstretch_baselevel(1)
    a0=-1-1/(1+q)-1/(1+q+q*q)
    a1=1+2/q**2
    a2=-(1+q+q*q)/(q**3+q**4)
    a3=1/(q**3+q**4+q**5)
    delta=(xprobmax2-xprobmin2)/domain_nx2
    j0=nint((s%x(ixImin1,ixImin2,ixImin3,2)-xprobmin2)/delta-.5d0)-ixImin2
    delta=(xprobmax3-xprobmin3)/domain_nx3
    k0=nint((s%x(ixImin1,ixImin2,ixImin3,3)-xprobmin3)/delta-.5d0)-ixImin3
    near=ixOmax1
    do c=2,3
      do k=ixOmin3-merge(1,0,c==3),ixOmax3
        kk=k+k0
        do j=ixOmin2-merge(1,0,c==2),ixOmax2
          jj=j+j0
          s%ws(near,j,k,c)=wall(jj,kk,c)-s%B01s(near,j,k,c)
          do i=near-1,ixOmin1,-1
            s%ws(i,j,k,c)=((a0-a1)*(s%ws(i+1,j,k,c)+s%B01s(i+1,j,k,c)) &
                +(a1-a2)*(s%ws(i+2,j,k,c)+s%B01s(i+2,j,k,c)) &
                +(a2-a3)*(s%ws(i+3,j,k,c)+s%B01s(i+3,j,k,c)) &
                +a3*(s%ws(i+4,j,k,c)+s%B01s(i+4,j,k,c)))/a0-s%B01s(i,j,k,c)
          end do
        end do
      end do
    end do
  end subroutine

  subroutine parker_state(r,v,rho,p)
    double precision,intent(in) :: r
    double precision,intent(out) :: v,rho,p
    v=speed(r)
    rho=rhob*base_speed*rb**2/(r*r*v)
    p=rhob*temp*(rho/rhob)**gam
  end subroutine

  subroutine reference_q(s,j,k,bn,v,rho,p,q)
    type(state),intent(in) :: s
    integer,intent(in) :: j,k
    double precision,intent(in) :: bn,v,rho,p
    double precision,intent(out) :: q(7)
    integer :: jj,kk
    double precision :: b(3)
    jj=(node(pig2_,s%igrid)-1)*block_nx2+j-ixMlo2
    kk=(node(pig3_,s%igrid)-1)*block_nx3+k-ixMlo3
    q(1)=rho; q(5)=p
    q(6)=half*(wall(jj-1,kk,2)+wall(jj,kk,2))
    q(7)=half*(wall(jj,kk-1,3)+wall(jj,kk,3))
    b=[bn,q(6:7)]
    q(2:4)=0.d0
    if(maxval(abs(b))>tiny(1.d0))then
      b=b/maxval(abs(b))
      q(2:4)=v*b(1)*b/dot_product(b,b)
    end if
  end subroutine

  subroutine project_q(qi,ref,bn,qo)
    use mod_mhd_characteristic, only: mhd_characteristic_basis,mhd_characteristic_open
    double precision,intent(in) :: qi(7),ref(7),bn
    double precision,intent(out) :: qo(7)
    double precision :: rr(7,7),ll(7,7),lambda(7),fraction
    integer :: m
    if(.not.all(ieee_is_finite(qi)).or.qi(1)<=0.or.qi(5)<=0) call mpistop('Y3 invalid coronal donor')
    call mhd_characteristic_basis(qi,bn,gam,rr,ll,lambda)
    call mhd_characteristic_open(ref,qi-ref,rr,ll,lambda,-1.d0,qo)
    if(.not.all(ieee_is_finite(qo)))call mpistop('Y3 invalid characteristic projection')
    fraction=1.d0
    do m=1,5,4
      if(qo(m)<0.01d0*ref(m))fraction=min(fraction,0.99d0*ref(m)/(ref(m)-qo(m)))
    end do
    if(fraction<1.d0)then
      qo=ref+fraction*(qo-ref)
      char_limited=char_limited+1
    end if
  end subroutine

  ! Compute from the active shell before altering radial halos. Add outgoing
  ! deviations to the Parker stratification at each ghost radius separately.
  subroutine characteristic_halos(s)
    type(state),intent(inout) :: s
    double precision :: dq(ixGlo2:ixGhi2,ixGlo3:ixGhi3,7),qi(7),ref(7),qo(7)
    double precision :: bn,v,rho,p
    integer :: a,i,j,k,jj,kk,c
    a=ixMlo1
    call load_wall()
    call parker_state(s%x(a,ixMlo2,ixMlo3,1),v,rho,p)
    do k=ixGlo3,ixGhi3
      do j=ixGlo2,ixGhi2
        bn=s%ws(a-1,j,k,1)+s%B01s(a-1,j,k,1)
        call reference_q(s,j,k,bn,v,rho,p,ref)
        qi(1)=s%w(a,j,k,rho_)
        qi(2:4)=s%w(a,j,k,mom(1:3))/qi(1)
        qi(5)=(gam-1.d0)*s%w(a,j,k,e_)
        do c=2,3
          jj=j-merge(1,0,c==2);kk=k-merge(1,0,c==3)
          qi(c+4)=half*((s%ws(a,j,k,c)+s%B01s(a,j,k,c))*s%surfaceC(a,j,k,c) &
                    +(s%ws(a,jj,kk,c)+s%B01s(a,jj,kk,c))*s%surfaceC(a,jj,kk,c))/s%surface(a,j,k,c)
        end do
        call project_q(qi,ref,bn,qo)
        dq(j,k,:)=qo-ref
      end do
    end do
    do i=ixGlo1,a-1
      call parker_state(s%x(i,ixMlo2,ixMlo3,1),v,rho,p)
      do k=ixGlo3,ixGhi3
        do j=ixGlo2,ixGhi2
          bn=s%ws(a-1,j,k,1)+s%B01s(a-1,j,k,1)
          call reference_q(s,j,k,bn,v,rho,p,ref)
          qo=ref+dq(j,k,:)
          if(qo(1)<=0.or.qo(5)<=0)call mpistop('Y3 invalid ghost extrapolation')
          s%w(i,j,k,rho_)=qo(1)
          s%w(i,j,k,mom(1:3))=qo(1)*qo(2:4)
          s%w(i,j,k,e_)=qo(5)/(gam-1.d0)
        end do
      end do
      do c=2,3
        do k=ixGlo3-merge(1,0,c==3),ixGhi3
          do j=ixGlo2-merge(1,0,c==2),ixGhi2
            jj=(node(pig2_,s%igrid)-1)*block_nx2+j-ixMlo2
            kk=(node(pig3_,s%igrid)-1)*block_nx3+k-ixMlo3
            s%ws(i,j,k,c)=wall(jj,kk,c)-s%B01s(i,j,k,c) &
                +half*(dq(max(j,ixGlo2),max(k,ixGlo3),c+4) &
                      +dq(min(j+merge(1,0,c==2),ixGhi2),min(k+merge(1,0,c==3),ixGhi3),c+4))
          end do
        end do
      end do
    end do
  end subroutine

  subroutine characteristic_face(ixI^L,ixO^L,qt,wLC,wRC,wLp,wRp,s,idir)
    use mod_mhd_phys, only: mhd_b1_split_face_background
    type(state) :: s
    integer,intent(in) :: ixI^L,ixO^L,idir
    double precision,intent(in) :: qt
    double precision,intent(inout) :: wLC(ixI^S,nw),wRC(ixI^S,nw),wLp(ixI^S,nw),wRp(ixI^S,nw)
    integer :: i,j,k
    double precision :: static(3),bgl(3),bgr(3),bn,ref(7),qi(7),qo(7)
    if(idir/=1.or.node(pig1_,block%igrid)/=1)return
    i=ixMlo1-1
    if(i<ixOmin1.or.i>ixOmax1)return
    call load_wall()
    do k=ixOmin3,ixOmax3
      do j=ixOmin2,ixOmax2
        call mhd_b1_split_face_background(i,j,k,1,+1,static,bgr)
        call mhd_b1_split_face_background(i,j,k,1,-1,static,bgl)
        bn=wRp(i,j,k,mag(1))+bgr(1)
        call reference_q(block,j,k,bn,base_speed,rhob,rhob*temp,ref)
        qi=[wRp(i,j,k,rho_),wRp(i,j,k,mom(1:3)),wRp(i,j,k,e_),wRp(i,j,k,mag(2:3))+bgr(2:3)]
        call project_q(qi,ref,bn,qo)
        wLp(i,j,k,rho_)=qo(1);wLC(i,j,k,rho_)=qo(1)
        wLp(i,j,k,mom(1:3))=qo(2:4);wLC(i,j,k,mom(1:3))=qo(1)*qo(2:4)
        wLp(i,j,k,e_)=qo(5);wLC(i,j,k,e_)=qo(5)/(gam-1.d0)
        wLp(i,j,k,mag(2:3))=qo(6:7)-bgl(2:3)
        wLC(i,j,k,mag(2:3))=wLp(i,j,k,mag(2:3))
        char_faces=char_faces+1
      end do
    end do
  end subroutine

  subroutine gravity(ixI^L,ixO^L,w,x,grav)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: w(ixI^S,nw),x(ixI^S,ndim)
    double precision,intent(out) :: grav(ixI^S,ndim)
    grav=0.d0
    grav(ixO^S,1)=-2.74d4*unit_length/unit_velocity**2/x(ixO^S,1)**2
  end subroutine

  subroutine boundary_emf(ixI^L,ixO^L,qt,qdt,fE,s)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: qt,qdt
    type(state) :: s
    double precision,intent(inout) :: fE(ixI^S,sdim:3)
    if(.not.s%is_physical_boundary(1))return
    fE(ixOmin1-1,ixOmin2-1:ixOmax2,ixOmin3-1:ixOmax3,2:3)=0.d0
  end subroutine

  subroutine check(it,qt)
    integer,intent(in) :: it
    double precision,intent(in) :: qt
    integer :: n,g,rank
    double precision :: divb(ixG^T),local,maximum
    integer(kind=8) :: totals(2)
    if(it>3.and.mod(it,100)/=0)return
    if(variant==3)then
      call MPI_ALLREDUCE([char_faces,char_limited],totals,2,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,ierrmpi)
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierrmpi)
      if(rank==0)write(*,*) "Y3 char_reference face calls, positivity limits ",totals
    end if
    local=0.d0
    do n=1,igridstail
      g=igrids(n);block=>ps(g)
      if(.not.all(ieee_is_finite(block%w(ixM^T,1:nw))))call mpistop('nonfinite active field')
      if(minval(block%w(ixM^T,rho_))<=0.or.minval(block%w(ixM^T,e_))<=0)call mpistop('nonpositive plasma')
      call get_divb(block%w,ixG^LL,ixM^LL,divb)
      if(.not.all(ieee_is_finite(divb(ixM^T))))call mpistop('nonfinite OFF divB')
      local=max(local,maxval(abs(divb(ixM^T))))
    end do
    call MPI_ALLREDUCE(local,maximum,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierrmpi)
    call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierrmpi)
    if(rank==0)write(*,'(a,es24.15)')'OFF_CT_ACTIVE_DIVB ',maximum
    if(it==0.and.maximum>1.d-8)call mpistop('OFF active divergence failed')
  end subroutine
end module
