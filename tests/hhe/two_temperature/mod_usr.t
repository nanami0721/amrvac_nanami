! Smooth-flow acceptance driver for the 1T and 2T H-He modes.
module mod_usr
  use mod_hhe, only: hhe_activate,hhe_energy,hhe_two_ion,hhe_two_temperature,rho_p_,mom_p_,rho_a_,mom_a_,e_,ee_, &
                     hhe_cap_count,hhe_temperatures,hhe_probe_budget,hhe_work_budget,hhe_delta_work, &
                     hhe_closure,qp_,qa_,qe_
  use mod_hhe_heat, only: hhe_user_heating,hhe_sts_stats,hhe_heat_budget,hhe_electron_budget
  use mod_physics, only: phys_to_conserved,phys_to_primitive
  use mod_geometry, only: set_coordinate_system
  use mod_comm_lib, only: mpistop
  use mod_usr_methods, only: usr_init_one_grid,usr_process_global,usr_before_main_loop,usr_get_dt
  use mod_global_parameters
  implicit none
  private
  public :: usr_init
  double precision, parameter :: kb0=1.380649d-23,mp0=1.67262192369d-27,y0=8.d0/33.d0
  double precision :: eps_mode=1.d-3,sample_s=5.d-3,step_s=2.5d-3,ti0=1.d6,te0=1.d6,drift0=0.d0
  double precision :: previous=0.d0,smallest=huge(1.d0),largest=0.d0
  integer :: prev_it=-1,next_save=0,io
  logical :: ready=.false.
  double precision :: tau_s=1.d0, pulse_energy=0.d0
  character(len=16) :: problem='periodic'
contains
  subroutine usr_init()
    integer :: n,fd,status
    namelist /mode_test/ problem,eps_mode,sample_s,step_s,ti0,te0,drift0,tau_s,pulse_energy
    do n=1,size(par_files)
      open(newunit=fd,file=trim(par_files(n)),status='old',action='read')
      read(fd,nml=mode_test,iostat=status)
      close(fd)
      if (status>0) call mpistop('Invalid mode_test')
    end do
    call set_coordinate_system('Cartesian')
    if (problem=='pulse') then
      if (tau_s<=0.d0.or.pulse_energy<0.d0) call mpistop('Invalid pulse')
      hhe_user_heating=>pulse
    end if
    call hhe_activate()
    usr_init_one_grid=>initialize_mode
    usr_before_main_loop=>prepare
    usr_process_global=>sample_fields
    usr_get_dt=>cap_step
  end subroutine usr_init

  subroutine initialize_mode(ixG^L,ix^L,w,x)
    integer,intent(in):: ixG^L,ix^L
    double precision,intent(in):: x(ixG^S,1:ndim)
    double precision,intent(inout):: w(ixG^S,1:nw)
    integer :: i
    double precision :: dens,ti,te,phi,fac,pe,cf,ang,q0(3),u0,dr
    cf=kb0/(mp0*unit_velocity**2)
    do i=ixmin1,ixmax1
      ang=2.d0*acos(-1.d0)*x(i,1)/xprobmax1
      u0=0.d0
      q0=0.d0
      dr=drift0
      select case(problem)
      case('periodic')
        ti=1.d6*(1.d0-eps_mode*cos(2.d0*acos(-1.d0)*x(i,1)/xprobmax1))
        te=ti
        dens=1.d6/ti
      case('box','pulse','prepared','flux','wave','compress')
        ti=ti0
        te=te0
        dens=1.d0
      case('column')
        fac=30000.d0/985000.d0
        phi=274.d0*unit_length*mp0/(kb0*985000.d0)
        dens=(1.d0+fac*x(i,1))**(-1.d0-phi/(fac*(2.d0-1.25d0*y0)))
        ti=985000.d0+30000.d0*x(i,1)
        te=ti
      case default
        call mpistop('Invalid 2T test')
      end select
      w(i,rho_p_)=dens*(1.d0-y0)
      w(i,rho_a_)=dens*y0
      select case(problem)
      case('prepared')
        ! Background 1 MK, np=1e15, r=0.08, lnLambda=20.
        q0=drift0*[-0.008726496690398494d0,0.0001555843365030366d0,-0.004214144032309551d0]
      case('flux')
        q0=[1.d0,-0.025d0,-5.d0]
      case('wave')
        te=te+eps_mode*te*cos(ang)
      case('compress')
        u0=2500.d0+900.d0*sin(ang)
        dr=450.d0*cos(ang)
        q0=[2.d0,-0.04d0,-12.d0]*(1.d0+0.4d0*cos(ang))
      end select
      if (qp_>0) w(i,qp_:nw)=q0(1:nw-6)/(unit_pressure*unit_velocity)
      w(i,mom_p_)=(u0-y0*dr)/unit_velocity
      w(i,mom_a_)=(u0+(1.d0-y0)*dr)/unit_velocity
      pe=cf*dens*(1.d0-0.5d0*y0)*te
      w(i,e_)=cf*dens*(1.d0-0.75d0*y0)*ti+pe
      if (hhe_two_temperature) w(i,ee_)=pe
    end do
    call phys_to_conserved(ixG^L,ix^L,w,x)
  end subroutine initialize_mode

  double precision function pulse(x,t,dt)
    double precision, intent(in) :: x,t,dt
    double precision, parameter :: pi0=acos(-1.d0)
    double precision :: a,b,z,sinc0,g
    pulse=0.d0
    if (t>=tau_s.or.t+dt<0.d0) return
    a=max(0.d0,t)/tau_s
    b=min(tau_s,t+dt)/tau_s
    if (dt==0.d0) then
      g=2.d0*sin(pi0*a)**2/tau_s
    else
      ! Midpoint form of the exact integral, including clipped steps.
      z=pi0*(b-a)
      sinc0=1.d0
      if (z>0.d0) sinc0=sin(z)/z
      g=(b-a)*max(0.d0,1.d0-cos(pi0*(a+b))*sinc0)/dt
    end if
    pulse=pulse_energy*(1.d0-cos(2.d0*pi0*(x/unit_length-xprobmin1)/(xprobmax1-xprobmin1)))*g
  end function pulse

  subroutine prepare()
    character(40) :: fname
    double precision :: test(1,nw),original(1,nw),pos(1,1),t(2)
    if (.not.hhe_two_ion.or..not.hhe_energy.or. &
        nw/=merge(9,merge(8,merge(6,5,hhe_two_temperature),hhe_closure=="I"),hhe_closure=="D").or. &
        any([rho_p_,mom_p_,rho_a_,mom_a_,e_]/=[1,2,3,4,5])) call mpistop('Check HHe layout')
    if (abs(unit_length-1.d6)>1.d-8.or.abs(unit_velocity-1.d5)>1.d-8.or. &
        sample_s<=0.d0.or.step_s<=0.d0) call mpistop('Check test units')
    if (hhe_two_temperature) then
      if (ee_/=6) call mpistop('Unexpected ee slot')
      pos=0.d0
      test=0.d0
      if (nw>6) test(1,7:nw)=0.025d0
      test(1,1:6)=[0.7d0,-0.3d0,0.3d0,0.4d0,2.1d0,0.6d0]
      original=test
      call phys_to_conserved(1,1,1,1,test,pos)
      t=hhe_temperatures(test(1,:),.false.)
      if (abs(test(1,e_)-3.2055d0)>1.d-12.or.abs(test(1,ee_)-0.9d0)>1.d-12.or. &
        maxval(abs(t*kb0/(mp0*unit_velocity**2)-[1.5d0/0.775d0,0.6d0/0.85d0]))>1.d-12) &
        call mpistop('2T energy normalization')
      call phys_to_primitive(1,1,1,1,test,pos)
      if (maxval(abs(original-test))>1.d-12) call mpistop('2T roundtrip')
    end if
    write(fname,'("fields_",i4.4,".bin")') mype
    open(newunit=io,file=trim(fname),form='unformatted',access='stream',action='write',status='new')
    next_save=nint(global_time*unit_time/sample_s)
    ready=.true.
  end subroutine prepare

  subroutine cap_step(w,ixI^L,ixO^L,dtnew,dx^D,x)
    integer,intent(in):: ixI^L,ixO^L
    double precision,intent(in):: w(ixI^S,1:nw),dx^D,x(ixI^S,1:ndim)
    double precision,intent(inout):: dtnew
    double precision :: ts,target
    ts=unit_time*global_time
    if (problem=='pulse'.and.ts<tau_s) dtnew=min(dtnew,tau_s/(64.d0*unit_time))
    target=sample_s*(floor((ts+1.d-9)/sample_s)+1)
    dtnew=min(dtnew,step_s/unit_time,(target-ts)/unit_time)
  end subroutine cap_step

  subroutine sample_fields(iit,qt)
    integer,intent(in):: iit
    double precision,intent(in):: qt
    integer :: n,ig,i,cycles,stages
    double precision :: t,stage_min,dat(max(7,nw+1),ixMlo1:ixMhi1),face(8),heat(5),walls(2),ex,work(4)
    if (.not.ready.or.prev_it==iit) return
    t=qt*unit_time
    if (prev_it>=0) then
      smallest=min(smallest,t-previous)
      largest=max(largest,t-previous)
    end if
    prev_it=iit
    previous=t
    if (t+1.d-9<next_save*sample_s) return
    if (abs(t-next_save*sample_s)>1.d-7) call mpistop('Missing requested sample')
    next_save=next_save+1
    call hhe_sts_stats(cycles,stages,stage_min)
    call hhe_probe_budget(face(1),face(2),face(3),face(4),face(5),face(6),face(7),face(8))
    call hhe_heat_budget(heat(1),heat(2),heat(3),heat(4),heat(5))
    call hhe_electron_budget(walls,ex)
    call hhe_work_budget(work)
    write(io) t,dble(iit),merge(smallest,0.d0,t>0.d0.and.smallest<1.d50),largest,dble(hhe_cap_count), &
              dble(cycles),dble(stages),stage_min,dble(igridstail*(ixMhi1-ixMlo1+1)),face,heat,walls,ex,work,hhe_delta_work
    do n=1,igridstail
      ig=igrids(n)
      do i=ixMlo1,ixMhi1
        dat(1,i)=ps(ig)%x(i,1)
        dat(2:1+nw,i)=ps(ig)%w(i,1:nw)
        if (nw==5) dat(7,i)=0.d0
      end do
      write(io) dat
    end do
    if (mod(next_save,100)==1.or.qt>=time_max-1.d-11) flush(io)
  end subroutine sample_fields
end module mod_usr
