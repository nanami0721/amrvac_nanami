! Full EQ Peg A loop. Coordinate s is arclength in Mm (unit_length=1 Mm).
module mod_usr
  use mod_hd
  use mod_eos, only: eos
  implicit none
  double precision, parameter :: loop_mm=6.846314655340105d0, radius_cm=0.409d0*6.957d10
  double precision, parameter :: gm=0.43599d0*1.3271244d26
  character(len=512) :: profile_file='../inputs/compact_leg.csv'
  double precision, allocatable :: arc(:),logrho(:),logp(:),logt(:)
  double precision, allocatable :: rf_cell(:),heat_cell(:)
  double precision :: mesh_dx, perturbation=0.d0
contains

  subroutine usr_init()
    use mod_radloss_tables, only: n_cl_solar, t_cl_solar, l_cl_solar
    integer :: u, i
    ! Case-local table loaded before the cooling solver constructs its integral.
    open(newunit=u,file='../inputs/eqpeg_loss.dat',status='old',action='read')
    read(u,*) n_cl_solar
    if(n_cl_solar>size(t_cl_solar)) error stop 'loss table too large'
    do i=1,n_cl_solar
      read(u,*) t_cl_solar(i),l_cl_solar(i)
    enddo
    close(u)
    print *, 'Using EQ Peg A case table in cloudy_solar storage'
    unit_length=1.d8
    unit_temperature=1.d6
    unit_numberdensity=1.d11
    usr_set_parameters=>read_profile
    usr_init_one_grid=>init_grid
    usr_special_bc=>footpoint_bc
    usr_source=>background_heat
    usr_gravity=>loop_gravity
    usr_Rfactor=>initial_rfactor
    call set_coordinate_system("Cartesian_1D")
    call hd_activate()
  end subroutine

  subroutine read_profile()
    integer :: i,n,u,ios
    character(len=1024) :: line
    double precision :: s,z,t,p,rho,ne,nh,flux
    namelist /usr_list/ profile_file, perturbation
    do i=1,size(par_files)
      open(newunit=u,file=par_files(i),status='old')
      read(u,nml=usr_list,iostat=ios)
      close(u)
      if(ios>0) call mpistop('invalid usr_list')
    end do

    open(newunit=u,file=profile_file,status='old',action='read',iostat=ios)
    if(ios/=0) call mpistop('cannot open profile_file')
    read(u,'(A)') line
    n=0
    do
      read(u,'(A)',iostat=ios) line
      if(ios<0) exit
      if(ios>0) call mpistop('error reading profile')
      n=n+1
    end do
    if(n<2) call mpistop('empty loop profile')
    allocate(arc(n),logrho(n),logp(n),logt(n))
    rewind(u)
    read(u,'(A)') line
    do i=1,n
      read(u,*,iostat=ios) s,z,t,p,rho,ne,nh,flux
      if(ios/=0) call mpistop('bad profile row')
      if(min(t,p,rho)<=0.d0) call mpistop('nonpositive profile')
      arc(i)=s
      logrho(i)=log(rho/unit_density)
      logp(i)=log(p/unit_pressure)
      logt(i)=log(t/unit_temperature)
    end do
    close(u)
    if(any(arc(2:)<=arc(:n-1))) call mpistop('profile arclength must increase')
    if(abs(arc(1))>1.d-10.or.abs(arc(n)-loop_mm/2)>1.d-10) call mpistop('incorrect profile endpoints')
    call prepare_sources()
  end subroutine

  subroutine prepare_sources()
    tc_fl%tc_k_para=1.d-6*unit_temperature**3.5d0/(unit_length*unit_density*unit_velocity**3)
  end subroutine

  subroutine background_heat(qdt,ixI^L,ixO^L,iw^LIM,qtC,wCT,qt,w,x)
    integer,intent(in) :: ixI^L,ixO^L,iw^LIM
    double precision,intent(in) :: qdt,qtC,qt,x(ixI^S,1:ndim),wCT(ixI^S,1:nw)
    double precision,intent(inout) :: w(ixI^S,1:nw)
    w(ixO^S,e_)=w(ixO^S,e_)+qdt*0.7675014576191561d0*unit_time/unit_pressure
  end subroutine

  pure double precision function gravity_cgs(s)
    double precision, intent(in) :: s
    double precision :: a,center,r,theta
    a=loop_mm*1.d8/acos(-1.d0)
    center=sqrt(radius_cm**2-a**2)
    theta=s*1.d8/a
    r=sqrt(radius_cm**2+2.d0*center*a*sin(theta))
    gravity_cgs=-gm*center*cos(theta)/r**3
  end function

  subroutine profile_at(s,rho,p,t)
    double precision, intent(in) :: s
    double precision, intent(out) :: rho,p,t
    double precision :: leg,f
    integer :: lo,hi,mid
    leg=min(s,loop_mm-s)
    if(leg<0.d0) then
      ! Isothermal hydrostatic extension below the photospheric face.
      f=gravity_cgs(0.d0)*leg*unit_length/unit_velocity**2*exp(logrho(1)-logp(1))
      rho=exp(logrho(1)+f)
      p=exp(logp(1)+f)
      t=exp(logt(1))
      return
    endif
    lo=1
    hi=size(arc)
    do while(hi-lo>1)
      mid=(lo+hi)/2
      if(leg<arc(mid)) then
        hi=mid
      else
        lo=mid
      endif
    enddo
    f=(leg-arc(lo))/(arc(hi)-arc(lo))
    rho=exp((1-f)*logrho(lo)+f*logrho(hi))
    p=exp((1-f)*logp(lo)+f*logp(hi))
    t=exp((1-f)*logt(lo)+f*logt(hi))
  end subroutine

  subroutine init_grid(ixI^L,ixO^L,w,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,1:ndim)
    double precision,intent(inout) :: w(ixI^S,1:nw)
    double precision :: t
    integer :: i
    do i=ixOmin1,ixOmax1
      call profile_at(x(i,1),w(i,rho_),w(i,p_),t)
      w(i,p_)=w(i,p_)*(1.d0+perturbation*sin(acos(-1.d0)*(x(i,1)-xprobmin1)/(xprobmax1-xprobmin1))**2)
      w(i,mom(1))=0.d0
    enddo
    call eos%to_conserved(ixI^L,ixO^L,w,x)
  end subroutine

  subroutine footpoint_bc(qdt,qt,ixI^L,ixO^L,iB,w,x)
    integer,intent(in) :: ixI^L,ixO^L,iB
    double precision,intent(in) :: qdt,qt,x(ixI^S,1:ndim)
    double precision,intent(inout) :: w(ixI^S,1:nw)
    integer :: i,inside
    double precision :: t
    do i=ixOmin1,ixOmax1
      if(iB==1) then
        inside=2*ixOmax1+1-i
      else
        inside=2*ixOmin1-1-i
      endif
      call profile_at(x(i,1),w(i,rho_),w(i,p_),t)
      w(i,mom(1))=-w(inside,mom(1))/w(inside,rho_)
    enddo
    call eos%to_conserved(ixI^L,ixO^L,w,x)
  end subroutine

  subroutine loop_gravity(ixI^L,ixO^L,w,x,g)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: w(ixI^S,1:nw),x(ixI^S,1:ndim)
    double precision,intent(out) :: g(ixI^S,ndim)
    integer :: i
    do i=ixOmin1,ixOmax1
      g(i,1)=gravity_cgs(x(i,1))*unit_length/unit_velocity**2
    enddo
  end subroutine

  ! Initial charge prescription frozen in space for this mechanical test.
  subroutine initial_rfactor(w,x,ixI^L,ixO^L,rf)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: w(ixI^S,1:nw),x(ixI^S,1:ndim)
    double precision,intent(out) :: rf(ixI^S)
    integer :: i
    double precision :: rho,p,t
    rf(ixO^S)=exp(logp(1)-logrho(1)-logt(1))
  end subroutine
end module
