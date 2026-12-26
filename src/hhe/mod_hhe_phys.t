module mod_hhe_phys
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_global_parameters
  use mod_physics
  use mod_comm_lib, only: mpistop
  use mod_limiter, only: limiter_minmod
  use mod_hhe_transport, only: hhe_coulomb_drag, hhe_k04_closure, hhe_pressure_drive
  implicit none
  private

  public :: hhe_activate, hhe_temperature_at, hhe_reference_state, hhe_thermodynamics
  public :: rho_, mom_, rho_p_, mom_p_, rho_a_, mom_a_, hhe_two_ion

  integer :: rho_=-1, mom_=-1, rho_p_=-1, mom_p_=-1, rho_a_=-1, mom_a_=-1
  logical :: hhe_two_ion=.false.
  integer, public, protected :: hhe_cap_count=0

  double precision, parameter :: proton_mass=1.67262192369d-27, boltzmann=1.380649d-23
  double precision, parameter :: gas_constant=boltzmann/proton_mass
  double precision, parameter :: no_probe=huge(1.d0)
  character(len=16) :: hhe_model='diffusion', hhe_transport='coulomb', hhe_balance='none'
  double precision :: hhe_length_unit=1.d0, hhe_density_unit=1.d0, hhe_velocity_unit=1.d0
  double precision :: hhe_temperature=1.d6, hhe_temperature_gradient=0.d0
  double precision :: hhe_gravity=0.d0, hhe_delta_acceleration=0.d0, hhe_ln_lambda=20.d0
  double precision :: hhe_diffusivity=0.d0, hhe_collision_frequency=0.d0
  double precision :: hhe_fixed_eos_y=-1.d0, hhe_reference_density=1.d0, hhe_reference_y=0.24242424242424242d0
  double precision :: hhe_probe_face=no_probe
  logical :: hhe_thermal_force=.false., hhe_probe_boundaries=.false., hhe_probe_all_faces=.false.
  double precision :: time_unit, velocity_sq, acceleration_unit, gravity
  double precision :: cell_width=0.d0

contains

  subroutine hhe_activate()
    if (ndim/=1.or.ndir/=1) call mpistop('HHe requires setup.pl -d=1 -v=1')
    {^IFONED
    call hhe_read_params
    hhe_two_ion = hhe_model=='two_ion'
    if (hhe_two_ion) then
      physics_type='hhe_two_ion'
      rho_p_=var_set_fluxvar('rhop','rhop')
      mom_p_=var_set_fluxvar('mp','vp')
      rho_a_=var_set_fluxvar('rhoa','rhoa')
      mom_a_=var_set_fluxvar('ma','va')
      iw_rho=rho_p_
      allocate(iw_mom(1))
      iw_mom(1)=mom_p_
    else
      physics_type='hhe_diffusion'
      rho_=var_set_rho()
      block
        integer :: momentum(1)
        momentum=var_set_momentum(1)
        mom_=momentum(1)
      end block
      rho_a_=var_set_fluxvar('rhoa','rhoa')
    end if
    phys_energy=.false.
    phys_total_energy=.false.
    nwgc=nwflux
    allocate(start_indices(1),stop_indices(1),flux_type(ndir,nw))
    start_indices=1
    stop_indices=nwflux
    flux_type=flux_default

    phys_check_params => hhe_check_params
    phys_to_conserved => hhe_to_conserved
    phys_to_primitive => hhe_to_primitive
    phys_get_rho => hhe_get_rho
    phys_get_v => hhe_get_v
    phys_get_pthermal => hhe_get_pressure
    phys_get_tgas => hhe_get_temperature
    phys_get_cmax => hhe_get_cmax
    phys_get_cbounds => hhe_get_cbounds
    phys_get_dt => hhe_get_dt
    phys_get_flux => hhe_get_flux
    phys_modify_fv_flux => hhe_modify_fv_flux
    if (.not.hhe_two_ion) then
      phys_wb_transform => hhe_reconstruct_species
      phys_wb_inverse => hhe_restore_mixture
    end if
    if (hhe_balance/='none') phys_modify_wLR => hhe_reconstruct_balance
    phys_add_source => hhe_add_source
    phys_write_info => hhe_write_info
    }
  end subroutine hhe_activate

  !> Prescribed local temperature in kelvin. The argument is the code coordinate.
  pure double precision function hhe_temperature_at(s) result(temperature)
    double precision, intent(in) :: s
    temperature=hhe_temperature+hhe_temperature_gradient*hhe_length_unit*s
  end function hhe_temperature_at

  !> SI number densities in p, alpha, electron order and code-unit total pressure.
  pure subroutine hhe_thermodynamics(rhop,rhoa,s,n,pressure)
    double precision, intent(in) :: rhop,rhoa,s
    double precision, intent(out) :: n(3),pressure
    n(1)=rhop*hhe_density_unit/proton_mass
    n(2)=rhoa*hhe_density_unit/(4.d0*proton_mass)
    n(3)=n(1)+2.d0*n(2)
    pressure=sound_factor(hhe_temperature_at(s))*(2.d0*rhop+0.75d0*rhoa)
  end subroutine hhe_thermodynamics

  pure double precision function sound_factor(temperature)
    double precision, intent(in) :: temperature
    sound_factor=gas_constant*temperature/hhe_velocity_unit**2
  end function sound_factor

  !> A physically defined static column with parameters referenced to s=0.
  subroutine hhe_reference_state(s,rhop,rhoa)
    double precision, intent(in) :: s
    double precision, intent(out) :: rhop,rhoa
    double precision :: c2, psi, lo, hi, y, proton, alpha, electron, density_ratio, z, log_slope
    integer :: k
    proton=hhe_reference_density*(1.d0-hhe_reference_y)
    alpha=hhe_reference_density*hhe_reference_y
    c2=sound_factor(hhe_temperature)
    psi=-gravity*s/c2
    select case(hhe_balance)
    case('uniform_y')
      c2=c2*(2.d0-1.25d0*eos_fraction(hhe_reference_y))
      if (hhe_temperature_gradient==0.d0) then
        density_ratio=exp(gravity*s/c2)
      else
        z=hhe_temperature_gradient*hhe_length_unit*s/hhe_temperature
        if (abs(z)<1.d-4) then
          log_slope=1.d0-z*(0.5d0-z*(1.d0/3.d0-z*(0.25d0-z/5.d0)))
        else
          log_slope=log(1.d0+z)/z
        end if
        density_ratio=exp((gravity*s/c2-z)*log_slope)
      end if
      rhop=proton*density_ratio
      rhoa=alpha*density_ratio
    case('diffusive')
      ! The root is bracketed by the pure proton and pure alpha potentials.
      lo=min(-0.5d0*psi,-4.d0*psi/3.d0)
      hi=max(-0.5d0*psi,-4.d0*psi/3.d0)
      do k=1,55
        y=0.5d0*(lo+hi)
        electron=(proton+0.5d0*alpha)*exp(y)
        if (electron>proton*exp(-psi-y)+0.5d0*alpha*exp(-4.d0*psi-2.d0*y)) then
          hi=y
        else
          lo=y
        end if
      end do
      y=0.5d0*(lo+hi)
      rhop=proton*exp(-psi-y)
      rhoa=alpha*exp(-4.d0*psi-2.d0*y)
    case default
      rhop=proton
      rhoa=alpha
    end select
  end subroutine hhe_reference_state

  pure double precision function eos_fraction(y)
    double precision, intent(in) :: y
    eos_fraction=y
    if (hhe_fixed_eos_y>=0.d0) eos_fraction=hhe_fixed_eos_y
  end function eos_fraction

  pure double precision function mixture_pressure(rhop,rhoa,temperature)
    double precision, intent(in) :: rhop,rhoa,temperature
    mixture_pressure=sound_factor(temperature)*(rhop+rhoa)*(2.d0-1.25d0*eos_fraction(rhoa/(rhop+rhoa)))
  end function mixture_pressure

  {^IFONED
  subroutine hhe_read_params
    integer :: j, ierr
    namelist /hhe_list/ hhe_model, hhe_transport, hhe_balance, hhe_length_unit, hhe_density_unit, &
        hhe_velocity_unit, hhe_temperature, hhe_temperature_gradient, hhe_gravity, hhe_delta_acceleration, &
        hhe_ln_lambda, hhe_diffusivity, hhe_collision_frequency, hhe_thermal_force, hhe_fixed_eos_y, &
        hhe_reference_density, hhe_reference_y, hhe_probe_face, hhe_probe_boundaries, hhe_probe_all_faces

    do j=1,size(par_files)
      open(unitpar,file=trim(par_files(j)),status='old',action='read',iostat=ierr)
      if (ierr/=0) call mpistop('HHe cannot open '//trim(par_files(j)))
      read(unitpar,nml=hhe_list,iostat=ierr)
      if (ierr>0) call mpistop('Invalid &hhe_list in '//trim(par_files(j)))
      close(unitpar)
    end do

    if (hhe_model/='diffusion'.and.hhe_model/='two_ion') call mpistop('Unknown hhe_model')
    select case(hhe_transport)
    case('coulomb','none','constant_d','constant_nu')
    case default
      call mpistop('Unknown hhe_transport')
    end select
    select case(hhe_balance)
    case('none','uniform_y','diffusive')
    case default
      call mpistop('Unknown hhe_balance')
    end select
    if (.not.all(ieee_is_finite([hhe_length_unit,hhe_density_unit,hhe_velocity_unit,hhe_temperature, &
        hhe_temperature_gradient,hhe_gravity,hhe_delta_acceleration,hhe_ln_lambda,hhe_diffusivity, &
        hhe_collision_frequency,hhe_fixed_eos_y,hhe_reference_density,hhe_reference_y,hhe_probe_face]))) &
      call mpistop('HHe parameters must be finite')
    if (min(hhe_length_unit,hhe_density_unit,hhe_velocity_unit,hhe_temperature,hhe_ln_lambda)<=0.d0) &
      call mpistop('HHe units, base temperature and Coulomb logarithm must be positive')
    if (min(hhe_diffusivity,hhe_collision_frequency)<0.d0) call mpistop('HHe transport coefficients must be nonnegative')
    if (hhe_model=='diffusion'.and.hhe_transport=='constant_nu'.and.hhe_collision_frequency<=0.d0) &
      call mpistop('HHe terminal drift requires a positive collision frequency')
    if (hhe_model=='two_ion'.and.(hhe_transport=='constant_d'.or.hhe_fixed_eos_y>=0.d0)) &
      call mpistop('HHe constant D and frozen EOS composition support only diffusion mode')
    if (hhe_thermal_force.and.hhe_transport/='coulomb') call mpistop('HHe K04 requires Coulomb transport')
    if (hhe_fixed_eos_y>=0.d0.and.hhe_transport/='none'.and.hhe_transport/='constant_d') &
      call mpistop('HHe frozen EOS is for prescribed composition transport')
    if (hhe_fixed_eos_y>1.d0) call mpistop('HHe fixed EOS mass fraction exceeds one')
    if (hhe_reference_y<0.d0.or.hhe_reference_y>1.d0.or.hhe_reference_density<=0.d0) &
      call mpistop('Invalid HHe reference density or mass fraction')
    if (hhe_balance=='diffusive'.and.(hhe_temperature_gradient/=0.d0.or.hhe_delta_acceleration/=0.d0.or. &
        hhe_fixed_eos_y>=0.d0.or.hhe_transport=='constant_d')) &
      call mpistop('HHe diffusive reference requires isothermal mixture EOS')

    time_unit=hhe_length_unit/hhe_velocity_unit
    velocity_sq=hhe_velocity_unit**2
    acceleration_unit=velocity_sq/hhe_length_unit
    gravity=hhe_gravity/acceleration_unit
    call hhe_set_units
  end subroutine hhe_read_params

  subroutine hhe_check_params
    integer :: side
    integer :: normal_momentum
    double precision :: xmin, xmax, dx
    if (.not.slab_uniform.or.refine_max_level/=1.or.stagger_grid.or.yinyang_enabled.or.local_timestep) &
      call mpistop('HHe requires a uniform fixed Cartesian grid and a global timestep')
    if (t_stepper/=onestep.or.t_integrator/=Forward_Euler) &
      call mpistop('HHe requires onestep Forward_Euler')
    if (flux_method(1)/=fs_hll.and.flux_method(1)/=fs_tvdlf) call mpistop('HHe requires HLL or TVDLF')
    if (type_limiter(1)/=limiter_minmod.or.any(loglimit(1:nw)).or.H_correction.or.fix_small_values.or. &
        ppm_avisc>0.d0.or.flux_adaptive_diffusion) &
      call mpistop('HHe requires minmod and default FV options')
    if (courantpar>0.5d0) call mpistop('HHe requires courantpar <= 0.5')
    if (aperiodB(1)) call mpistop('HHe does not support antiperiodic boundaries')
    if (periodB(1).and.(hhe_temperature_gradient/=0.d0.or.hhe_balance/='none')) &
      call mpistop('HHe periodic domains require constant temperature and no column reference')
    if (.not.periodB(1)) then
      normal_momentum=mom_
      if (hhe_two_ion) normal_momentum=mom_p_
      do side=1,2
        if (all(typeboundary(1:nwflux,side)==bc_special)) cycle
        if (typeboundary(normal_momentum,side)/=bc_asymm.or.typeboundary(rho_a_,side)/=bc_symm) &
          call mpistop('HHe sealed boundaries require reflecting flux variables or all special')
        if (hhe_two_ion) then
          if (typeboundary(rho_p_,side)/=bc_symm.or.typeboundary(mom_a_,side)/=bc_asymm) &
            call mpistop('HHe requires even densities and odd momenta at walls')
        else
          if (typeboundary(rho_,side)/=bc_symm) call mpistop('HHe reflecting boundary requires symmetric density')
        end if
      end do
    end if

    xmin=xprobmin1
    xmax=xprobmax1
    dx=(xmax-xmin)/dble(domain_nx1)
    cell_width=dx
    if (min(hhe_temperature_at(xmin-nghostcells*dx),hhe_temperature_at(xmax+nghostcells*dx))<=0.d0) &
      call mpistop('HHe requires positive prescribed temperature through the ghost layers')
    if (hhe_probe_face/=no_probe) then
      if (hhe_probe_face<xmin.or.hhe_probe_face>xmax.or. &
          abs((hhe_probe_face-xmin)/dx-anint((hhe_probe_face-xmin)/dx))>1.d-8) &
        call mpistop('hhe_probe_face must be a coordinate of a grid face')
    end if

    call hhe_set_units
  end subroutine hhe_check_params

  subroutine hhe_set_units
    SI_unit=.true.
    unit_length=hhe_length_unit
    unit_density=hhe_density_unit
    unit_numberdensity=hhe_density_unit/proton_mass
    unit_velocity=hhe_velocity_unit
    unit_time=time_unit
    unit_pressure=hhe_density_unit*velocity_sq
    unit_temperature=hhe_temperature
  end subroutine hhe_set_units

  subroutine hhe_write_info(file_handle)
    integer, intent(in) :: file_handle
    integer, parameter :: npar=9
    integer :: status(MPI_STATUS_SIZE),ierr
    character(len=name_len) :: names(npar)
    double precision :: values(npar)
    names=[character(len=name_len) :: 'unit_length','unit_density','unit_velocity','unit_time', &
        'unit_pressure','unit_temperature','hhe_T_gradient','hhe_gravity','hhe_delta_a']
    values=[unit_length,unit_density,unit_velocity,unit_time,unit_pressure,unit_temperature, &
        hhe_temperature_gradient,hhe_gravity,hhe_delta_acceleration]
    call MPI_FILE_WRITE(file_handle,npar,1,MPI_INTEGER,status,ierr)
    call MPI_FILE_WRITE(file_handle,values,npar,MPI_DOUBLE_PRECISION,status,ierr)
    call MPI_FILE_WRITE(file_handle,names,name_len*npar,MPI_CHARACTER,status,ierr)
  end subroutine hhe_write_info

  pure subroutine densities(w, rhop, rhoa)
    double precision, intent(in) :: w(:)
    double precision, intent(out) :: rhop,rhoa
    rhoa=w(rho_a_)
    if (hhe_two_ion) then
      rhop=w(rho_p_)
    else
      rhop=w(rho_)-rhoa
    end if
  end subroutine densities

  pure subroutine velocities(w, up, ua)
    double precision, intent(in) :: w(:)
    double precision, intent(out) :: up,ua
    if (hhe_two_ion) then
      up=w(mom_p_)
      ua=w(mom_a_)
    else
      up=w(mom_)
      ua=up
    end if
  end subroutine velocities

  subroutine check_densities(rhop,rhoa)
    double precision, intent(in) :: rhop,rhoa
    if (.not.all(ieee_is_finite([rhop,rhoa])).or.min(rhop,rhoa)<0.d0.or.rhop+rhoa<=0.d0) &
      call mpistop('HHe requires finite, positive total and nonnegative ion densities')
  end subroutine check_densities

  subroutine hhe_to_conserved(ixImin1,ixImax1,ixOmin1,ixOmax1,w,x)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(inout) :: w(ixImin1:ixImax1,nw)
    double precision, intent(in) :: x(ixImin1:ixImax1,1)
    integer :: i
    double precision :: rhop,rhoa
    do i=ixOmin1,ixOmax1
      call densities(w(i,:),rhop,rhoa)
      call check_densities(rhop,rhoa)
      if (hhe_two_ion) then
        w(i,mom_p_)=w(i,mom_p_)*rhop
        w(i,mom_a_)=w(i,mom_a_)*rhoa
      else
        w(i,mom_)=w(i,mom_)*(rhop+rhoa)
      end if
    end do
  end subroutine hhe_to_conserved

  subroutine hhe_to_primitive(ixImin1,ixImax1,ixOmin1,ixOmax1,w,x)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(inout) :: w(ixImin1:ixImax1,nw)
    double precision, intent(in) :: x(ixImin1:ixImax1,1)
    integer :: i
    double precision :: rhop,rhoa
    do i=ixOmin1,ixOmax1
      call densities(w(i,:),rhop,rhoa)
      call check_densities(rhop,rhoa)
      if (hhe_two_ion) then
        if (rhop>0.d0) w(i,mom_p_)=w(i,mom_p_)/rhop
        if (rhoa>0.d0) w(i,mom_a_)=w(i,mom_a_)/rhoa
        if (rhop==0.d0) w(i,mom_p_)=w(i,mom_a_)
        if (rhoa==0.d0) w(i,mom_a_)=w(i,mom_p_)
      else
        w(i,mom_)=w(i,mom_)/(rhop+rhoa)
      end if
    end do
  end subroutine hhe_to_primitive

  subroutine hhe_get_rho(w,x,ixImin1,ixImax1,ixOmin1,ixOmax1,rho)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in) :: w(ixImin1:ixImax1,nw),x(ixImin1:ixImax1,1)
    double precision, intent(out) :: rho(ixImin1:ixImax1)
    integer :: i
    double precision :: rhop,rhoa
    do i=ixOmin1,ixOmax1
      call densities(w(i,:),rhop,rhoa)
      rho(i)=rhop+rhoa
    end do
  end subroutine hhe_get_rho

  subroutine hhe_get_v(w,x,ixImin1,ixImax1,ixOmin1,ixOmax1,v)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in) :: w(ixImin1:ixImax1,nw),x(ixImin1:ixImax1,1)
    double precision, intent(out) :: v(ixImin1:ixImax1,1:ndir)
    integer :: i
    double precision :: rhop,rhoa
    do i=ixOmin1,ixOmax1
      call densities(w(i,:),rhop,rhoa)
      if (hhe_two_ion) then
        v(i,1)=(w(i,mom_p_)+w(i,mom_a_))/(rhop+rhoa)
      else
        v(i,1)=w(i,mom_)/(rhop+rhoa)
      end if
    end do
  end subroutine hhe_get_v

  subroutine hhe_get_pressure(w,x,ixImin1,ixImax1,ixOmin1,ixOmax1,pth)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in) :: w(ixImin1:ixImax1,nw),x(ixImin1:ixImax1,1)
    double precision, intent(out) :: pth(ixImin1:ixImax1)
    integer :: i
    double precision :: rhop,rhoa
    do i=ixOmin1,ixOmax1
      call densities(w(i,:),rhop,rhoa)
      pth(i)=mixture_pressure(rhop,rhoa,hhe_temperature_at(x(i,1)))
    end do
  end subroutine hhe_get_pressure

  subroutine hhe_get_temperature(w,x,ixImin1,ixImax1,ixOmin1,ixOmax1,tgas)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in) :: w(ixImin1:ixImax1,nw),x(ixImin1:ixImax1,1)
    double precision, intent(out) :: tgas(ixImin1:ixImax1)
    integer :: i
    do i=ixOmin1,ixOmax1
      tgas(i)=hhe_temperature_at(x(i,1))/unit_temperature
    end do
  end subroutine hhe_get_temperature

  pure subroutine wave_bounds(w,temperature,lower,upper)
    double precision, intent(in) :: w(:),temperature
    double precision, intent(out) :: lower,upper
    double precision :: up,ua,c,rhop,rhoa
    call velocities(w,up,ua)
    call densities(w,rhop,rhoa)
    if (hhe_two_ion) then
      ! Diagonal row sum of the ion/electron pressure Jacobian in charge density.
      ! Quasineutral electron coupling adds at most kT/m_p to the proton row.
      c=sqrt(3.d0*sound_factor(temperature))
    else
      c=sqrt(sound_factor(temperature)*(2.d0-1.25d0*eos_fraction(rhoa/(rhop+rhoa))))
    end if
    lower=min(up,ua)-c
    upper=max(up,ua)+c
  end subroutine wave_bounds

  subroutine hhe_get_cmax(w,x,ixImin1,ixImax1,ixOmin1,ixOmax1,idim,cmax)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1,idim
    double precision, intent(in) :: w(ixImin1:ixImax1,nw),x(ixImin1:ixImax1,1)
    double precision, intent(inout) :: cmax(ixImin1:ixImax1)
    integer :: i
    double precision :: lower,upper,temperature
    do i=ixOmin1,ixOmax1
      temperature=hhe_temperature_at(x(i,1))
      temperature=temperature+0.5d0*abs(hhe_temperature_gradient)*hhe_length_unit*cell_width
      call wave_bounds(w(i,:),temperature,lower,upper)
      cmax(i)=max(-lower,upper)
    end do
  end subroutine hhe_get_cmax

  subroutine hhe_get_cbounds(wLC,wRC,wLp,wRp,x,ixImin1,ixImax1,ixOmin1,ixOmax1,idim,Hspeed,cmax,cmin)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1,idim
    double precision, intent(in) :: wLC(ixImin1:ixImax1,nw),wRC(ixImin1:ixImax1,nw)
    double precision, intent(in) :: wLp(ixImin1:ixImax1,nw),wRp(ixImin1:ixImax1,nw)
    double precision, intent(in) :: x(ixImin1:ixImax1,1),Hspeed(ixImin1:ixImax1,number_species)
    double precision, intent(inout) :: cmax(ixImin1:ixImax1,number_species)
    double precision, optional, intent(inout) :: cmin(ixImin1:ixImax1,number_species)
    integer :: i
    double precision :: temperature,ll,lr,ul,ur
    do i=ixOmin1,ixOmax1
      temperature=hhe_temperature_at(0.5d0*(x(i,1)+x(i+1,1)))
      call wave_bounds(wLp(i,:),temperature,ll,ul)
      call wave_bounds(wRp(i,:),temperature,lr,ur)
      if (present(cmin)) then
        cmin(i,1)=min(ll,lr,0.d0)
        cmax(i,1)=max(ul,ur,0.d0)
      else
        cmax(i,1)=max(-ll,-lr,ul,ur)
      end if
    end do
  end subroutine hhe_get_cbounds

  subroutine hhe_get_flux(wC,w,x,ixImin1,ixImax1,ixOmin1,ixOmax1,idim,f)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1,idim
    double precision, intent(in) :: wC(ixImin1:ixImax1,nw),w(ixImin1:ixImax1,nw),x(ixImin1:ixImax1,1)
    double precision, intent(out) :: f(ixImin1:ixImax1,nwflux)
    integer :: i
    double precision :: temperature,theta,rhop,rhoa,up,ua
    do i=ixOmin1,ixOmax1
      temperature=hhe_temperature_at(0.5d0*(x(i,1)+x(i+1,1)))
      call densities(w(i,:),rhop,rhoa)
      call velocities(w(i,:),up,ua)
      if (hhe_two_ion) then
        theta=sound_factor(temperature)
        f(i,rho_p_)=wC(i,mom_p_)
        f(i,mom_p_)=wC(i,mom_p_)*up+2.d0*rhop*theta
        f(i,rho_a_)=wC(i,mom_a_)
        f(i,mom_a_)=wC(i,mom_a_)*ua+0.75d0*rhoa*theta
      else
        f(i,rho_)=wC(i,mom_)
        f(i,mom_)=wC(i,mom_)*up+mixture_pressure(rhop,rhoa,temperature)
        f(i,rho_a_)=rhoa*up
      end if
    end do
  end subroutine hhe_get_flux

  !> Limit the two partial densities so the reconstructed contact stays within 0<=Y<=1.
  subroutine hhe_reconstruct_species(ixImin1,ixImax1,ixOmin1,ixOmax1,idir,w,x,wb_phi,wb_phi_face,wb_T)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1,idir
    double precision, intent(inout) :: w(ixImin1:ixImax1,nw)
    double precision, intent(in) :: x(ixImin1:ixImax1,1)
    double precision, intent(out) :: wb_phi(ixImin1:ixImax1),wb_phi_face(ixImin1:ixImax1),wb_T(ixImin1:ixImax1)
    wb_phi=w(:,rho_)
    wb_phi_face=0.d0
    wb_T=0.d0
    w(:,rho_)=w(:,rho_)-w(:,rho_a_)
  end subroutine hhe_reconstruct_species

  subroutine hhe_restore_mixture(ixImin1,ixImax1,ixLmin1,ixLmax1,ixRmin1,ixRmax1,idir,wLp,wRp,w, &
      wb_phi,wb_phi_face,wb_T)
    integer, intent(in) :: ixImin1,ixImax1,ixLmin1,ixLmax1,ixRmin1,ixRmax1,idir
    double precision, intent(inout) :: wLp(ixImin1:ixImax1,nw),wRp(ixImin1:ixImax1,nw),w(ixImin1:ixImax1,nw)
    double precision, intent(in) :: wb_phi(ixImin1:ixImax1),wb_phi_face(ixImin1:ixImax1),wb_T(ixImin1:ixImax1)
    w(:,rho_)=wb_phi
    wLp(ixLmin1:ixLmax1,rho_)=wLp(ixLmin1:ixLmax1,rho_)+wLp(ixLmin1:ixLmax1,rho_a_)
    wRp(ixRmin1:ixRmax1,rho_)=wRp(ixRmin1:ixRmax1,rho_)+wRp(ixRmin1:ixRmax1,rho_a_)
  end subroutine hhe_restore_mixture

  pure double precision function hhe_minmod(a,b)
    double precision, intent(in) :: a,b
    hhe_minmod=0.d0
    if (sign(1.d0,a)==sign(1.d0,b)) hhe_minmod=sign(min(abs(a),abs(b)),a)
  end function hhe_minmod

  subroutine hhe_reconstruct_balance(ixImin1,ixImax1,ixOmin1,ixOmax1,qt,wLC,wRC,wLp,wRp,s,idir)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1,idir
    double precision, intent(in) :: qt
    double precision, intent(inout) :: wLC(ixImin1:ixImax1,nw),wRC(ixImin1:ixImax1,nw)
    double precision, intent(inout) :: wLp(ixImin1:ixImax1,nw),wRp(ixImin1:ixImax1,nw)
    type(state) :: s
    double precision :: dp(ixImin1:ixImax1), da(ixImin1:ixImax1)
    double precision :: dx,rp,ra,rpl,ral,rpr,rar,xf
    integer :: i, j, n
    dx=s%x(ixOmin1+1,1)-s%x(ixOmin1,1)
    do i=ixOmin1-1,ixOmax1+2
      j=i
      ! Reflect the perturbation at a reflecting wall. Special BCs already supply full ghost states.
      if (s%x(i,1)<xprobmin1.and.typeboundary(rho_a_,1)==bc_symm) then
        n=nint((xprobmin1-s%x(i,1))/dx+0.5d0)
        j=i+2*n-1
      else if (s%x(i,1)>xprobmax1.and.typeboundary(rho_a_,2)==bc_symm) then
        n=nint((s%x(i,1)-xprobmax1)/dx+0.5d0)
        j=i-2*n+1
      end if
      call hhe_reference_state(s%x(j,1),rp,ra)
      call densities(s%w(j,:),rpl,ral)
      dp(i)=rpl-rp
      da(i)=ral-ra
    end do
    do i=ixOmin1,ixOmax1
      xf=0.5d0*(s%x(i,1)+s%x(i+1,1))
      call hhe_reference_state(xf,rp,ra)
      rpl=rp+dp(i)+0.5d0*hhe_minmod(dp(i)-dp(i-1),dp(i+1)-dp(i))
      rpr=rp+dp(i+1)-0.5d0*hhe_minmod(dp(i+1)-dp(i),dp(i+2)-dp(i+1))
      ral=ra+da(i)+0.5d0*hhe_minmod(da(i)-da(i-1),da(i+1)-da(i))
      rar=ra+da(i+1)-0.5d0*hhe_minmod(da(i+1)-da(i),da(i+2)-da(i+1))
      if (min(rpl,ral)<0.d0.or.rpl+ral<=0.d0) call densities(s%w(i,:),rpl,ral)
      if (min(rpr,rar)<0.d0.or.rpr+rar<=0.d0) call densities(s%w(i+1,:),rpr,rar)
      wLp(i,rho_a_)=ral
      wRp(i,rho_a_)=rar
      if (hhe_two_ion) then
        wLp(i,rho_p_)=rpl
        wRp(i,rho_p_)=rpr
      else
        wLp(i,rho_)=rpl+ral
        wRp(i,rho_)=rpr+rar
      end if
    end do
    wLC(ixOmin1:ixOmax1,:)=wLp(ixOmin1:ixOmax1,:)
    wRC(ixOmin1:ixOmax1,:)=wRp(ixOmin1:ixOmax1,:)
    call hhe_to_conserved(ixImin1,ixImax1,ixOmin1,ixOmax1,wLC,s%x)
    call hhe_to_conserved(ixImin1,ixImax1,ixOmin1,ixOmax1,wRC,s%x)
  end subroutine hhe_reconstruct_balance

  pure function partial_pressure(rhop,rhoa,temperature) result(p)
    double precision, intent(in) :: rhop,rhoa,temperature
    double precision :: p(3)
    p=sound_factor(temperature)*[rhop,0.25d0*rhoa,rhop+0.5d0*rhoa]
  end function partial_pressure

  subroutine drag_rates(rho,y,temperature,nu,thermal)
    double precision, intent(in) :: rho,y,temperature
    double precision, intent(out) :: nu,thermal
    double precision :: rho_si,kstar,keff,force_si,q_t(3),q_w(3)
    logical :: ok
    nu=0.d0
    thermal=0.d0
    if (y<=0.d0.or.y>=1.d0) return
    select case(hhe_transport)
    case('coulomb')
      rho_si=rho*hhe_density_unit
      if (hhe_thermal_force) then
        call hhe_k04_closure(temperature,rho_si,y,hhe_ln_lambda,hhe_temperature_gradient, &
            kstar,keff,force_si,q_t,q_w,ok)
        thermal=force_si/(hhe_density_unit*acceleration_unit)
      else
        call hhe_coulomb_drag(temperature,rho_si,y,hhe_ln_lambda,keff,ok)
      end if
      if (.not.ok) call mpistop('HHe Coulomb/K04 closure failed')
      nu=(keff/rho_si)/(y*(1.d0-y))*time_unit
      if (nu<=0.d0.or..not.ieee_is_finite(nu)) call mpistop('Invalid HHe Coulomb relaxation rate')
    case('constant_nu')
      nu=hhe_collision_frequency*time_unit
    end select
  end subroutine drag_rates

  subroutine projected_pressure(pl,pr,spacing,y,force)
    double precision, intent(in) :: pl(3),pr(3),spacing,y
    double precision, intent(out) :: force
    logical :: ok
    call hhe_pressure_drive(y,(pr-pl)/spacing,force,ok)
    if (.not.ok) call mpistop('HHe pressure force evaluation failed')
  end subroutine projected_pressure

  !> Coefficients of the exact solution and its mean over a frozen step.
  pure subroutine relaxation_coefficients(step,nu,decay,mean_decay,end_gain,mean_gain)
    double precision, intent(in) :: step,nu
    double precision, intent(out) :: decay,mean_decay,end_gain,mean_gain
    double precision :: z
    z=step*nu
    decay=exp(-z)
    if (z<1.d-3) then
      mean_decay=1.d0-z*(0.5d0-z*(1.d0/6.d0-z*(1.d0/24.d0-z/120.d0)))
      mean_gain=step*(0.5d0-z*(1.d0/6.d0-z*(1.d0/24.d0-z*(1.d0/120.d0-z/720.d0))))
    else
      mean_decay=(1.d0-decay)/z
      mean_gain=(1.d0-mean_decay)/nu
    end if
    end_gain=step*mean_decay
  end subroutine relaxation_coefficients

  subroutine face_rates(left,right,xl,xr,nu,drive,c,j_diff)
    double precision, intent(in) :: left(:),right(:),xl,xr
    double precision, intent(out) :: nu,drive,c,j_diff
    double precision :: pl,pr,al,ar,rho,y,thermal,force,pref,temperature,yr
    double precision :: rp_l,rp_r,ra_l,ra_r
    call densities(left,pl,al)
    call densities(right,pr,ar)
    rho=0.5d0*(pl+al+pr+ar)
    y=0.5d0*(al+ar)/rho
    c=y*(1.d0-y)*rho
    nu=0.d0
    drive=0.d0
    j_diff=0.d0
    if (c<=0.d0) return
    if (.not.hhe_two_ion) then
      select case(hhe_transport)
      case('none')
        return
      case('constant_d')
        j_diff=-rho*hhe_diffusivity*time_unit/hhe_length_unit**2*(ar/(pr+ar)-al/(pl+al))/(xr-xl)
        return
      end select
    end if
    temperature=hhe_temperature_at(0.5d0*(xl+xr))
    call drag_rates(rho,y,temperature,nu,thermal)
    call projected_pressure(partial_pressure(pl,al,hhe_temperature_at(xl)), &
        partial_pressure(pr,ar,hhe_temperature_at(xr)),xr-xl,y,force)
    if (hhe_balance=='diffusive') then
      call hhe_reference_state(xl,rp_l,ra_l)
      call hhe_reference_state(xr,rp_r,ra_r)
      yr=(ra_l+ra_r)/(rp_l+rp_r+ra_l+ra_r)
      call projected_pressure(partial_pressure(rp_l,ra_l,hhe_temperature_at(xl)), &
          partial_pressure(rp_r,ra_r,hhe_temperature_at(xr)),xr-xl,yr,pref)
      force=force-pref
    end if
    drive=(force+thermal)/c+hhe_delta_acceleration/acceleration_unit
    if (.not.hhe_two_ion) j_diff=c*drive/nu
  end subroutine face_rates

  subroutine hhe_get_dt(w,ixImin1,ixImax1,ixOmin1,ixOmax1,dtnew,ds,x)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in) :: w(ixImin1:ixImax1,nw),ds,x(ixImin1:ixImax1,1)
    double precision, intent(inout) :: dtnew
    double precision :: pl,pr,al,ar,rho,y,c,nu,drive,j_diff,dmax,vmax
    integer :: i
    dtnew=bigdouble
    if (hhe_two_ion.or.hhe_transport=='none') return
    if (hhe_transport=='constant_d') then
      dmax=hhe_diffusivity*time_unit/hhe_length_unit**2
    else
      dmax=0.d0
    end if
    vmax=0.d0
    do i=ixOmin1-1,ixOmax1
      if (wall_face(0.5d0*(x(i,1)+x(i+1,1)),ds)) cycle
      call face_rates(w(i,:),w(i+1,:),x(i,1),x(i+1,1),nu,drive,c,j_diff)
      if (nu>0.d0) dmax=max(dmax,1.5d0*sound_factor(hhe_temperature_at(0.5d0*(x(i,1)+x(i+1,1))))/nu)
      if (j_diff==0.d0.or.hhe_transport=='constant_d') cycle
      call densities(w(i,:),pl,al)
      call densities(w(i+1,:),pr,ar)
      ! Drift CFL uses face mass fractions so trace abundances do not force a singular step.
      rho=0.5d0*(pl+pr+al+ar)
      y=0.5d0*(al+ar)/rho
      if (y>0.d0.and.y<1.d0) vmax=max(vmax,abs(j_diff)/(rho*min(y,1.d0-y)))
    end do
    if (dmax>0.d0) dtnew=min(dtnew,0.24d0*ds**2/dmax)
    if (vmax>0.d0) dtnew=min(dtnew,0.4d0*ds/vmax)
  end subroutine hhe_get_dt

  logical function wall_face(xf,ds)
    double precision, intent(in) :: xf,ds
    wall_face=.false.
    if (periodB(1)) return
    wall_face=min(abs(xf-xprobmin1),abs(xf-xprobmax1))<=1.d-8*abs(ds)
  end function wall_face

  subroutine hhe_modify_fv_flux(ixImin1,ixImax1,ixFmin1,ixFmax1,idir,qt,qdt,ds,x,wprim,wLp,wRp,f)
    integer, intent(in) :: ixImin1,ixImax1,ixFmin1,ixFmax1,idir
    double precision, intent(in) :: qt,qdt,ds,x(ixImin1:ixImax1,1)
    double precision, intent(in) :: wprim(ixImin1:ixImax1,nw),wLp(ixImin1:ixImax1,nw),wRp(ixImin1:ixImax1,nw)
    double precision, intent(inout) :: f(ixImin1:ixImax1,nwflux)
    integer :: i,cap_active
    double precision :: xf,fmass,fhe,adv,jrel,wmean,nu,drive,c,up,ua,wold,decay,mean_decay,end_gain,mean_gain
    double precision :: j_riemann
    double precision :: pl,al,pr,ar,yup,theta,min_he,max_he,j_uncapped
    logical :: wall

    if (.not.ieee_is_finite(qdt).or.qdt<=0.d0) call mpistop('HHe requires a positive finite step')
    do i=ixFmin1,ixFmax1
      cap_active=0
      xf=0.5d0*(x(i,1)+x(i+1,1))
      wall=wall_face(xf,ds)
      call densities(wLp(i,:),pl,al)
      call densities(wRp(i,:),pr,ar)
      if (hhe_two_ion) then
        fmass=f(i,rho_p_)+f(i,rho_a_)
      else
        fmass=f(i,rho_)
      end if
      if (fmass>=0.d0) then
        yup=al/(pl+al)
      else
        yup=ar/(pr+ar)
      end if
      adv=yup*fmass
      jrel=0.d0
      wmean=0.d0
      if (wall) then
        fmass=0.d0
        adv=0.d0
        ! Evaluate the wall stress using the incident trace and zero wall speed.
        if (abs(xf-xprobmin1)<abs(xf-xprobmax1)) then
          pl=pr
          al=ar
        end if
        theta=sound_factor(hhe_temperature_at(xf))
        if (hhe_two_ion) then
          f(i,mom_p_)=2.d0*pl*theta
          f(i,mom_a_)=0.75d0*al*theta
        else
          f(i,mom_)=mixture_pressure(pl,al,hhe_temperature_at(xf))
        end if
      else
        call face_rates(wprim(i,:),wprim(i+1,:),x(i,1),x(i+1,1),nu,drive,c,jrel)
        if (c>0.d0) then
          if (hhe_two_ion) then
            call velocities(wLp(i,:),up,ua)
            wold=ua-up
            call velocities(wRp(i,:),up,ua)
            wold=0.5d0*(wold+ua-up)
            call relaxation_coefficients(qdt,nu,decay,mean_decay,end_gain,mean_gain)
            wmean=mean_decay*wold+mean_gain*drive
            ! Recover the relative HLL transport when collisions are weak, and
            ! suppress its numerical diffusion beyond first order in 1/nu.
            j_riemann=f(i,rho_a_)-adv
            jrel=c*wmean+decay*(j_riemann-c*wold)
            wmean=jrel/c
          else
            wmean=jrel/c
          end if
        end if
        ! Cap the outgoing relative correction by the donor's mass left after advection.
        ! The two faces may each use at most one half of the cell's pre-step reservoir.
        if (jrel/=0.d0) then
          call densities(wprim(i,:),pl,al)
          call densities(wprim(i+1,:),pr,ar)
          min_he=max(-0.5d0*ds/qdt*ar,fmass-0.5d0*ds/qdt*pl)
          max_he=min(0.5d0*ds/qdt*al,fmass+0.5d0*ds/qdt*pr)
          j_uncapped=jrel
          jrel=min(max(jrel,min(0.d0,min_he-adv)),max(0.d0,max_he-adv))
          if (jrel/=j_uncapped) then
            cap_active=1
            wmean=jrel/c
          end if
        end if
      end if
      fhe=adv+jrel
      f(i,rho_a_)=fhe
      if (hhe_two_ion) then
        f(i,rho_p_)=fmass-fhe
      else
        f(i,rho_)=fmass
      end if
      if (cap_active/=0.or.hhe_probe_face/=no_probe.or.hhe_probe_boundaries.or.hhe_probe_all_faces) then
        ! The lower-coordinate cell owns the face, except at the lower domain end.
        if (i>ixFmin1.or.abs(xf-xprobmin1)<=1.d-8*ds) then
          if (cap_active/=0) then
            !$OMP ATOMIC UPDATE
            hhe_cap_count=hhe_cap_count+1
          end if
          if (hhe_probe_all_faces.or.abs(xf-hhe_probe_face)<=1.d-8*ds.or. &
              (hhe_probe_boundaries.and.min(abs(xf-xprobmin1),abs(xf-xprobmax1))<=1.d-8*ds)) &
            call record_face(qt,qdt,xf,fmass,fhe,jrel,wmean,cap_active)
        end if
      end if
    end do
  end subroutine hhe_modify_fv_flux

  subroutine record_face(qt,qdt,x,fmass,fhe,jrel,wmean,cap_active)
    double precision, intent(in) :: qt,qdt,x,fmass,fhe,jrel,wmean
    integer, intent(in) :: cap_active
    character(len=6) :: rank_string
    integer :: handle,ierr
    logical :: exists
    character(len=std_len+40) :: filename
    write(rank_string,'(i6.6)') mype
    filename=trim(base_filename)//'_hheflux_'//rank_string//'.csv'
    !$OMP CRITICAL(hhe_face_log)
    inquire(file=filename,exist=exists)
    open(newunit=handle,file=filename,status='unknown',position='append',action='write',iostat=ierr)
    if (ierr/=0) call mpistop('HHe cannot open face log '//trim(filename))
    if (.not.exists) write(handle,'(a)') 'time,dt,x,mass_flux,he_flux,he_relative_flux,w_mean,cap_active'
    write(handle,'(es25.16e3,6(a,es25.16e3),a,i1)') qt,',',qdt,',',x,',',fmass,',',fhe,',',jrel,',',wmean,',',cap_active
    close(handle)
    !$OMP END CRITICAL(hhe_face_log)
  end subroutine record_face

  pure double precision function alpha_charge_fraction(rhop,rhoa)
    double precision, intent(in) :: rhop,rhoa
    alpha_charge_fraction=0.5d0*rhoa/(rhop+0.5d0*rhoa)
  end function alpha_charge_fraction

  !> A centered evaluation of p_e times the gradient of the alpha charge fraction.
  !> The opposite sign in the proton equation makes this a momentum exchange.
  double precision function electron_path(pl,al,pr,ar,xl,xr) result(path)
    double precision, intent(in) :: pl,al,pr,ar,xl,xr
    double precision :: pe
    pe=sound_factor(0.5d0*(hhe_temperature_at(xl)+hhe_temperature_at(xr)))* &
        (0.5d0*(pl+pr)+0.25d0*(al+ar))
    path=pe*(alpha_charge_fraction(pr,ar)-alpha_charge_fraction(pl,al))/(xr-xl)
  end function electron_path

  subroutine hhe_add_source(qdt,dtfactor,ixImin1,ixImax1,ixOmin1,ixOmax1,wCT,wCTprim,w,x,qsourcesplit,active)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in) :: qdt,dtfactor, wCT(ixImin1:ixImax1,nw),wCTprim(ixImin1:ixImax1,nw),x(ixImin1:ixImax1,1)
    double precision, intent(inout) :: w(ixImin1:ixImax1,nw)
    logical, intent(in) :: qsourcesplit
    logical, intent(inout) :: active
    integer :: i
    double precision :: pl,al,pr,ar,rp,ra,rho,y,c,rpnew,ranew,rnew,unew,mnew,wold,wfree,wfinal
    double precision :: xl,xr,ds,force_g,charge_correction,nu,thermal,pressure_ref,alpha_ref,theta_l,theta_r
    double precision :: rp_ref,ra_ref,pl_ref,al_ref,pr_ref,ar_ref,yr,relative_ref
    double precision :: decay,mean_decay,end_gain,mean_gain

    if (qsourcesplit.or.qdt==0.d0) return
    active=.true.
    do i=ixOmin1,ixOmax1
      call densities(wCTprim(i,:),rp,ra)
      call densities(w(i,:),rpnew,ranew)
      call check_densities(rpnew,ranew)
      rho=rp+ra
      y=ra/rho
      c=rho*y*(1.d0-y)
      rnew=rpnew+ranew
      force_g=rho*gravity
      xl=0.5d0*(x(i-1,1)+x(i,1))
      xr=0.5d0*(x(i,1)+x(i+1,1))
      ds=xr-xl
      pressure_ref=0.d0
      alpha_ref=0.d0
      yr=0.d0
      if (hhe_balance/='none') then
        call hhe_reference_state(xl,pl_ref,al_ref)
        call hhe_reference_state(xr,pr_ref,ar_ref)
        call hhe_reference_state(x(i,1),rp_ref,ra_ref)
        theta_l=sound_factor(hhe_temperature_at(xl))
        theta_r=sound_factor(hhe_temperature_at(xr))
        pressure_ref=(mixture_pressure(pr_ref,ar_ref,hhe_temperature_at(xr))- &
            mixture_pressure(pl_ref,al_ref,hhe_temperature_at(xl)))/ds
        alpha_ref=0.75d0*(ar_ref*theta_r-al_ref*theta_l)/ds
        force_g=pressure_ref+(rho-rp_ref-ra_ref)*gravity
        yr=ra_ref/(rp_ref+ra_ref)
      end if

      if (.not.hhe_two_ion) then
        w(i,mom_)=w(i,mom_)+qdt*force_g
        cycle
      end if

      mnew=w(i,mom_p_)+w(i,mom_a_)+qdt*force_g
      unew=mnew/rnew
      if (min(rpnew,ranew)<=0.d0) then
        w(i,mom_a_)=ranew*unew
        w(i,mom_p_)=mnew-w(i,mom_a_)
        cycle
      end if

      call densities(wCTprim(i-1,:),pl,al)
      call densities(wCTprim(i+1,:),pr,ar)
      ! Reflect the reference perturbation for the electron path at sealed end cells.
      if (hhe_balance/='none') then
        if (wall_face(xl,ds).and.typeboundary(rho_a_,1)==bc_symm) then
          call hhe_reference_state(x(i-1,1),pl_ref,al_ref)
          pl=pl_ref+rp-rp_ref
          al=al_ref+ra-ra_ref
        end if
        if (wall_face(xr,ds).and.typeboundary(rho_a_,2)==bc_symm) then
          call hhe_reference_state(x(i+1,1),pr_ref,ar_ref)
          pr=pr_ref+rp-rp_ref
          ar=ar_ref+ra-ra_ref
        end if
      end if
      charge_correction=electron_path(pl,al,pr,ar,x(i-1,1),x(i+1,1))
      if (hhe_balance=='diffusive') then
        call hhe_reference_state(x(i-1,1),pl_ref,al_ref)
        call hhe_reference_state(x(i+1,1),pr_ref,ar_ref)
        relative_ref=electron_path(pl_ref,al_ref,pr_ref,ar_ref,x(i-1,1),x(i+1,1))
        charge_correction=charge_correction-relative_ref+alpha_ref-yr*pressure_ref
      end if
      call drag_rates(rho,y,hhe_temperature_at(x(i,1)),nu,thermal)
      wold=wCTprim(i,mom_a_)-wCTprim(i,mom_p_)
      ! Freeze the non-drag relative impulse of the FV update and force over this step.
      ! The conservative pressure split above includes f*p_e; +p_e grad(f) completes
      ! the nonconservative electron force, with the equal and opposite proton term.
      wfree=(w(i,mom_a_)+qdt*(y*force_g+charge_correction+thermal+ &
          c*hhe_delta_acceleration/acceleration_unit)-ranew*unew)*(1.d0/ranew+1.d0/rpnew)
      call relaxation_coefficients(qdt,nu,decay,mean_decay,end_gain,mean_gain)
      wfinal=decay*wold+mean_decay*(wfree-wold)
      w(i,mom_a_)=ranew*unew+(ranew/rnew)*rpnew*wfinal
      w(i,mom_p_)=mnew-w(i,mom_a_)
    end do
  end subroutine hhe_add_source
  }

end module mod_hhe_phys
