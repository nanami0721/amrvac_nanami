module mod_hhe_phys
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_global_parameters
  use mod_physics
  use mod_comm_lib, only: mpistop
  use mod_limiter, only: limiter_minmod
  use mod_hhe_transport, only: hhe_coulomb_drag, hhe_k04_closure, hhe_pressure_drive, &
      hhe_response, hhe_k04_2t, hhe_electron_work, hhe_moments, hhe_dynamic_rhs
  {^IFONED
  use mod_hhe_heat, only: hhe_heat_activate, hhe_heat_check_params, hhe_heat_set_reference, &
      hhe_heat_face, hhe_heat_get_dt, hhe_heat_check_explicit_step, hhe_heat_source, hhe_heat_record_explicit, &
      hhe_conduction, hhe_wall, hhe_t_left, hhe_t_right, hhe_te_left, hhe_te_right, hhe_temperatures, &
      hhe_heat_face_2t, hhe_save_difference, hhe_relax_after, hhe_ion_only, hhe_heating, hhe_cooling, &
      hhe_exchange_scale, hhe_electron_fraction, hhe_user_heating
  }
  implicit none
  private

  public :: hhe_activate, hhe_temperature_at, hhe_reference_state, hhe_thermodynamics
  {^IFONED
  public :: hhe_state_temperature, hhe_probe_budget, hhe_temperatures, hhe_work_budget
  }
  public :: rho_, mom_, rho_p_, mom_p_, rho_a_, mom_a_, hhe_two_ion
  integer, public, protected :: e_=-1, ee_=-1
  logical, public, protected :: hhe_energy=.false., hhe_two_temperature=.false.
  character(len=16), public, protected :: hhe_work_mode='kinetic'
  integer, public, protected :: qp_=-1,qa_=-1,qe_=-1
  character(len=1), public, protected :: hhe_closure='C'
  logical :: dynamic=.false., hhe_full_hll=.false.
  double precision :: hhe_q_inertia=1.d0
  double precision :: collision_budget(4)=0.d0

  integer :: rho_=-1, mom_=-1, rho_p_=-1, mom_p_=-1, rho_a_=-1, mom_a_=-1
  logical :: hhe_two_ion=.false.
  integer, public, protected :: hhe_cap_count=0
  double precision, public, protected :: hhe_delta_work=0.d0
  double precision :: h_total_integral=0.d0, he_total_integral=0.d0, he_relative_integral=0.d0
  double precision :: wall_mass_integral(2)=0.d0, wall_he_integral(2)=0.d0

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
  logical :: hhe_thermal_force=.false., hhe_probe_boundaries=.false., hhe_probe_all_faces=.false., hhe_probe_write=.true.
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
      if (hhe_energy) then
        physics_type='hhe_two_ion_e'
        e_=var_set_energy()
        if (hhe_two_temperature) then
          physics_type='hhe_two_ion_2t'
          ee_=var_set_fluxvar('ee','pe')
          dynamic=hhe_closure/='C'
          hhe_ion_only=hhe_closure=='I'
          if (dynamic) then
            physics_type='hhe_2t_'//hhe_closure
            qp_=var_set_fluxvar('qp','qp')
            qa_=var_set_fluxvar('qa','qa')
            if (.not.hhe_ion_only) qe_=var_set_fluxvar('qe','qe')
          else
            phys_global_source_after=>hhe_relax_after
          end if
        end if
      end if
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
    phys_energy=hhe_energy
    phys_total_energy=hhe_energy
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
    call hhe_heat_activate(e_,rho_p_,mom_p_,rho_a_,mom_a_,hhe_ln_lambda,ee_)
    call hhe_heat_set_reference(hhe_reference_state,hhe_temperature_at)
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
        hhe_reference_density, hhe_reference_y, hhe_probe_face, hhe_probe_boundaries, hhe_probe_all_faces, &
        hhe_probe_write, hhe_energy, hhe_two_temperature, hhe_work_mode, &
        hhe_closure, hhe_full_hll, hhe_q_inertia

    do j=1,size(par_files)
      open(unitpar,file=trim(par_files(j)),status='old',action='read',iostat=ierr)
      if (ierr/=0) call mpistop('HHe cannot open '//trim(par_files(j)))
      read(unitpar,nml=hhe_list,iostat=ierr)
      if (ierr>0) call mpistop('Invalid &hhe_list in '//trim(par_files(j)))
      close(unitpar)
    end do

    if (hhe_closure/='C'.and.hhe_closure/='D'.and.hhe_closure/='I') call mpistop('Unknown HHe closure')
    if (hhe_closure/='C'.and..not.hhe_two_temperature) call mpistop('Dynamic q requires HHe 2T')
    if (.not.ieee_is_finite(hhe_q_inertia).or.hhe_q_inertia<=0.d0.or.hhe_q_inertia>1.d0) &
      call mpistop('Bad diagnostic inertia')
    if (hhe_model/='diffusion'.and.hhe_model/='two_ion') call mpistop('Unknown hhe_model')
    if (hhe_energy.and.hhe_model/='two_ion') call mpistop('HHe common energy requires two_ion')
    if (hhe_two_temperature) then
      if (.not.hhe_energy.or.hhe_transport/='coulomb'.or..not.hhe_thermal_force) &
        call mpistop('2T requires two_ion energy and full K04 Coulomb transport')
      select case(hhe_work_mode)
      case('kinetic','mass','capacity','ions')
      case default
        call mpistop('Invalid HHe work mode')
      end select
    end if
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
    if (dynamic) then
      if (t_stepper/=threestep.or.t_integrator/=ssprk3.or.dtpar>0.d0) call mpistop('Use adaptive SSPRK3')
      if (.not.periodB(1).or.nghostcells<2.or.hhe_delta_acceleration/=0.d0.or.hhe_work_mode/='kinetic') &
        call mpistop('Dynamic HHe needs periodic kinetic setup')
      if (hhe_cooling.or.(hhe_heating/='off'.and.hhe_heating/='user').or.hhe_exchange_scale/=1.d0) &
        call mpistop('Bad dynamic HHe heat options')
      if ((hhe_ion_only.and.hhe_conduction/='sts').or.(.not.hhe_ion_only.and.hhe_conduction/='off')) &
        call mpistop('Use STS for I only')
      if (hhe_full_hll.and.(hhe_ion_only.or.flux_method(1)/=fs_hll)) call mpistop('Full HLL test only with D+HLL')
    else if (t_stepper/=onestep.or.t_integrator/=Forward_Euler) then
      call mpistop('HHe requires onestep Forward_Euler')
    end if
    if (flux_method(1)/=fs_hll.and.flux_method(1)/=fs_tvdlf) call mpistop('HHe requires HLL or TVDLF')
    if (type_limiter(1)/=limiter_minmod.or.any(loglimit(1:nw)).or.H_correction.or.fix_small_values.or. &
        ppm_avisc>0.d0.or.flux_adaptive_diffusion) &
      call mpistop('HHe requires minmod and default FV options')
    if (courantpar>0.5d0) call mpistop('HHe requires courantpar <= 0.5')
    if (aperiodB(1)) call mpistop('HHe does not support antiperiodic boundaries')
    if (hhe_energy.and.periodB(1).and.hhe_gravity/=0.d0) &
      call mpistop('HHe common energy requires a nonperiodic domain for constant gravity')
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
          if (hhe_energy) then
            if (hhe_two_temperature) then
              if (typeboundary(ee_,side)/=bc_symm) call mpistop('HHe requires even electron energy')
            end if
            if (typeboundary(e_,side)/=bc_symm) call mpistop('HHe requires even energy at reflecting walls')
          end if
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
    call hhe_heat_check_params(hhe_energy,hhe_transport)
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
    if (hhe_two_temperature.and.min(rhop,rhoa)<=0.d0) call mpistop('HHe 2T needs both ion species')
  end subroutine check_densities

  subroutine check_pressure(pressure)
    double precision, intent(in) :: pressure
    if (.not.ieee_is_finite(pressure).or.pressure<=0.d0) &
      call mpistop('HHe requires positive finite thermal pressure')
  end subroutine check_pressure

  pure double precision function ion_kinetic(rhop,rhoa,up,ua) result(kinetic)
    double precision, intent(in) :: rhop,rhoa,up,ua
    kinetic=0.5d0*(rhop*up**2+rhoa*ua**2)
  end function ion_kinetic

  double precision function state_pressure(w) result(pressure)
    double precision, intent(in) :: w(:)
    double precision :: rp,ra,up,ua
    call densities(w,rp,ra)
    call check_densities(rp,ra)
    up=0.d0
    ua=0.d0
    if (rp>0.d0) up=w(mom_p_)/rp
    if (ra>0.d0) ua=w(mom_a_)/ra
    pressure=(2.d0/3.d0)*(w(e_)-ion_kinetic(rp,ra,up,ua))
    call check_pressure(pressure)
  end function state_pressure

  pure double precision function pressure_temperature(rp,ra,pressure) result(temperature)
    double precision, intent(in) :: rp,ra,pressure
    temperature=pressure*velocity_sq/(gas_constant*(2.d0*rp+0.75d0*ra))
  end function pressure_temperature

  !> Kelvin from a conservative state, including the kinetic energies of both ions.
  double precision function hhe_state_temperature(w) result(temperature)
    double precision, intent(in) :: w(:)
    double precision :: pressure
    pressure=state_pressure(w)
    temperature=pressure_temperature(w(rho_p_),w(rho_a_),pressure)
  end function hhe_state_temperature

  pure double precision function primitive_temperature(w,s) result(temperature)
    double precision, intent(in) :: w(:),s
    if (hhe_energy) then
      temperature=pressure_temperature(w(rho_p_),w(rho_a_),w(e_))
    else
      temperature=hhe_temperature_at(s)
    end if
  end function primitive_temperature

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
        if (hhe_energy) then
          call check_pressure(w(i,e_))
          if (hhe_two_temperature) then
            call check_pressure(w(i,ee_))
            call check_pressure(w(i,e_)-w(i,ee_))
            w(i,ee_)=1.5d0*w(i,ee_)
          end if
          w(i,e_)=1.5d0*w(i,e_)+ion_kinetic(rhop,rhoa,w(i,mom_p_),w(i,mom_a_))
        end if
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
        if (hhe_energy) then
          w(i,e_)=(2.d0/3.d0)*(w(i,e_)-ion_kinetic(rhop,rhoa,w(i,mom_p_),w(i,mom_a_)))
          call check_pressure(w(i,e_))
          if (hhe_two_temperature) then
            w(i,ee_)=(2.d0/3.d0)*w(i,ee_)
            call check_pressure(w(i,ee_))
            call check_pressure(w(i,e_)-w(i,ee_))
          end if
        end if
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
      if (hhe_energy) then
        pth(i)=state_pressure(w(i,:))
      else
        call densities(w(i,:),rhop,rhoa)
        pth(i)=mixture_pressure(rhop,rhoa,hhe_temperature_at(x(i,1)))
      end if
    end do
  end subroutine hhe_get_pressure

  subroutine hhe_get_temperature(w,x,ixImin1,ixImax1,ixOmin1,ixOmax1,tgas)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in) :: w(ixImin1:ixImax1,nw),x(ixImin1:ixImax1,1)
    double precision, intent(out) :: tgas(ixImin1:ixImax1)
    integer :: i
    do i=ixOmin1,ixOmax1
      if (hhe_energy) then
        tgas(i)=hhe_state_temperature(w(i,:))/unit_temperature
      else
        tgas(i)=hhe_temperature_at(x(i,1))/unit_temperature
      end if
    end do
  end subroutine hhe_get_temperature

  subroutine wave_bounds(w,temperature,lower,upper)
    double precision, intent(in) :: w(:),temperature
    double precision, intent(out) :: lower,upper
    double precision :: up,ua,c,rhop,rhoa
    call velocities(w,up,ua)
    call densities(w,rhop,rhoa)
    if (hhe_energy) then
      ! Gershgorin bound in fractional density and temperature perturbations
      ! and velocity perturbations scaled by 2 sqrt(kT/m_p). The electron
      ! velocity gradient contributes drift terms in the temperature row.
      ! Their row sum fits within the range of the two ion advection speeds.
      if (hhe_two_temperature) then
        c=2.d0*sqrt(sound_factor(maxval(hhe_temperatures(w,.true.))))
      else
        c=2.d0*sqrt(sound_factor(temperature))
      end if
    else if (hhe_two_ion) then
      ! Diagonal row sum of the ion/electron pressure Jacobian in charge density.
      ! Quasineutral electron coupling adds at most kT/m_p to the proton row.
      c=sqrt(3.d0*sound_factor(temperature))
    else
      c=sqrt(sound_factor(temperature)*(2.d0-1.25d0*eos_fraction(rhoa/(rhop+rhoa))))
    end if
    if (dynamic) then
      if (.not.hhe_ion_only) &
        c=max(c,1.45d0*sqrt(1836.153d0*sound_factor(maxval(hhe_temperatures(w,.true.)))))
      c=(c+abs(ua-up))/sqrt(hhe_q_inertia)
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
      temperature=primitive_temperature(w(i,:),x(i,1))
      if (.not.hhe_energy) &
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
    double precision :: xf,ll,lr,ul,ur
    do i=ixOmin1,ixOmax1
      xf=0.5d0*(x(i,1)+x(i+1,1))
      call wave_bounds(wLp(i,:),primitive_temperature(wLp(i,:),xf),ll,ul)
      call wave_bounds(wRp(i,:),primitive_temperature(wRp(i,:),xf),lr,ur)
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
    double precision :: temperature,theta,rhop,rhoa,up,ua,t(2),ue
    if (dynamic) then
      if (hhe_full_hll) then
        do i=ixOmin1,ixOmax1
          call moment_flux(w(i,:),f(i,:))
        end do
      else
        ! Replaced at every face by hhe_modify_fv_flux after the Riemann step.
        f(ixOmin1:ixOmax1,:)=0.d0
      end if
      return
    end if
    do i=ixOmin1,ixOmax1
      temperature=primitive_temperature(w(i,:),0.5d0*(x(i,1)+x(i+1,1)))
      call densities(w(i,:),rhop,rhoa)
      call velocities(w(i,:),up,ua)
      if (hhe_two_ion) then
        if (hhe_two_temperature) then
          t=hhe_temperatures(w(i,:),.true.)*(gas_constant/velocity_sq)
          ue=up+alpha_charge_fraction(rhop,rhoa)*(ua-up)
          f(i,rho_p_)=wC(i,mom_p_)
          f(i,rho_a_)=wC(i,mom_a_)
          f(i,mom_p_)=wC(i,mom_p_)*up+rhop*sum(t)
          f(i,mom_a_)=wC(i,mom_a_)*ua+0.25d0*rhoa*(t(1)+2*t(2))
          f(i,e_)=specific_energy(up,2.5d0*sum(t))*f(i,rho_p_)+ &
              specific_energy(ua,0.625d0*(t(1)+2*t(2)))*f(i,rho_a_)
          f(i,ee_)=wC(i,ee_)*ue
          cycle
        end if
        theta=sound_factor(temperature)
        f(i,rho_p_)=wC(i,mom_p_)
        f(i,mom_p_)=wC(i,mom_p_)*up+2.d0*rhop*theta
        f(i,rho_a_)=wC(i,mom_a_)
        f(i,mom_a_)=wC(i,mom_a_)*ua+0.75d0*rhoa*theta
        if (hhe_energy) f(i,e_)=specific_energy(up,5.d0*theta)*f(i,rho_p_)+ &
            specific_energy(ua,1.875d0*theta)*f(i,rho_a_)
      else
        f(i,rho_)=wC(i,mom_)
        f(i,mom_)=wC(i,mom_)*up+mixture_pressure(rhop,rhoa,temperature)
        f(i,rho_a_)=rhoa*up
      end if
    end do
  end subroutine hhe_get_flux

  pure double precision function specific_energy(velocity,enthalpy) result(value)
    double precision, intent(in) :: velocity,enthalpy
    value=0.5d0*velocity**2+enthalpy
  end function specific_energy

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
    double precision :: dpressure(ixImin1:ixImax1),dpe(ixImin1:ixImax1),pe_ref
    double precision :: dx,rp,ra,rpl,ral,rpr,rar,xf,pressure_ref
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
      if (hhe_two_temperature) dpe(i)=(2.d0/3.d0)*s%w(j,ee_)- &
          sound_factor(hhe_temperature_at(s%x(j,1)))*(rp+0.5d0*ra)
      if (hhe_energy) dpressure(i)=state_pressure(s%w(j,:))- &
          mixture_pressure(rp,ra,hhe_temperature_at(s%x(j,1)))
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
        if (hhe_energy) then
          pressure_ref=mixture_pressure(rp,ra,hhe_temperature_at(xf))
          wLp(i,e_)=pressure_ref+dpressure(i)+ &
              0.5d0*hhe_minmod(dpressure(i)-dpressure(i-1),dpressure(i+1)-dpressure(i))
          wRp(i,e_)=pressure_ref+dpressure(i+1)- &
              0.5d0*hhe_minmod(dpressure(i+1)-dpressure(i),dpressure(i+2)-dpressure(i+1))
          if (wLp(i,e_)<=0.d0) wLp(i,e_)=state_pressure(s%w(i,:))
          if (wRp(i,e_)<=0.d0) wRp(i,e_)=state_pressure(s%w(i+1,:))
          if (hhe_two_temperature) then
            pe_ref=sound_factor(hhe_temperature_at(xf))*(rp+0.5d0*ra)
            wLp(i,ee_)=pe_ref+dpe(i)+0.5d0*hhe_minmod(dpe(i)-dpe(i-1),dpe(i+1)-dpe(i))
            wRp(i,ee_)=pe_ref+dpe(i+1)-0.5d0*hhe_minmod(dpe(i+1)-dpe(i),dpe(i+2)-dpe(i+1))
          end if
        end if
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

  subroutine drag_rates(rho,y,temperature,nu,thermal,gradient,q_drift,thermal_gradient)
    double precision, intent(in) :: rho,y,temperature
    double precision, intent(out) :: nu,thermal
    double precision, optional, intent(in) :: gradient
    double precision, optional, intent(out) :: q_drift,thermal_gradient
    double precision :: rho_si,kstar,keff,force_si,q_t(3),q_w(3),dtds
    logical :: ok
    nu=0.d0
    thermal=0.d0
    if (present(q_drift)) q_drift=0.d0
    if (present(thermal_gradient)) thermal_gradient=0.d0
    if (y<=0.d0.or.y>=1.d0) return
    select case(hhe_transport)
    case('coulomb')
      rho_si=rho*hhe_density_unit
      if (hhe_thermal_force.or.(hhe_energy.and.hhe_conduction/='off')) then
        dtds=hhe_temperature_gradient
        if (present(gradient)) dtds=gradient
        if (present(thermal_gradient)) then
          call hhe_k04_closure(temperature,rho_si,y,hhe_ln_lambda,1.d0,kstar,keff,force_si,q_t,q_w,ok)
          thermal_gradient=force_si/unit_pressure
          thermal=thermal_gradient*hhe_length_unit*dtds
        else
          call hhe_k04_closure(temperature,rho_si,y,hhe_ln_lambda,dtds,kstar,keff,force_si,q_t,q_w,ok)
          thermal=force_si/(hhe_density_unit*acceleration_unit)
        end if
        if (present(q_drift)) q_drift=sum(q_w)/unit_pressure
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

  subroutine rates_2t(rho,y,t,grad,nu,thermal,res)
    double precision, intent(in) :: rho,y,t(2),grad(2)
    double precision, intent(out) :: nu,thermal
    type(hhe_response), intent(out) :: res
    logical :: ok
    call hhe_k04_2t(t(1),t(2),rho*unit_density,y,hhe_ln_lambda,res,ok)
    if (.not.ok) call mpistop('Invalid HHe 2T response')
    nu=res%keff*unit_time/(rho*unit_density*y*(1.d0-y))
    thermal=dot_product(res%ft,grad)*unit_length/unit_pressure
  end subroutine rates_2t

  subroutine face_rates(left,right,xl,xr,nu,drive,c,j_diff,q_drift,thermal_gradient,qe_drift)
    double precision, intent(in) :: left(:),right(:),xl,xr
    double precision, intent(out) :: nu,drive,c,j_diff
    double precision, optional, intent(out) :: q_drift,thermal_gradient
    double precision :: pl,pr,al,ar,rho,y,thermal,force,pref,temperature,yr
    double precision, optional, intent(out) :: qe_drift
    double precision :: rp_l,rp_r,ra_l,ra_r,tl,tr,tleft(2),tright(2),left_p(3),right_p(3)
    type(hhe_response) :: res
    if (present(qe_drift)) qe_drift=0.d0
    call densities(left,pl,al)
    call densities(right,pr,ar)
    rho=0.5d0*(pl+al+pr+ar)
    y=0.5d0*(al+ar)/rho
    c=y*(1.d0-y)*rho
    nu=0.d0
    drive=0.d0
    j_diff=0.d0
    if (present(q_drift)) q_drift=0.d0
    if (present(thermal_gradient)) thermal_gradient=0.d0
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
    tl=primitive_temperature(left,xl)
    tr=primitive_temperature(right,xr)
    if (hhe_two_temperature) then
      tleft=hhe_temperatures(left,.true.)
      tright=hhe_temperatures(right,.true.)
      call rates_2t(rho,y,0.5d0*(tleft+tright),(tright-tleft)/((xr-xl)*unit_length),nu,thermal,res)
      if (present(q_drift)) q_drift=sum(res%flow(:,3))/unit_pressure
      if (present(qe_drift)) qe_drift=res%flow(3,3)/unit_pressure
      if (present(thermal_gradient)) thermal_gradient=sum(abs(res%ft))/unit_pressure
      left_p=partial_pressure(pl,al,tleft(1))
      right_p=partial_pressure(pr,ar,tright(1))
      left_p(3)=left(ee_)
      right_p(3)=right(ee_)
    else if (hhe_energy) then
      temperature=0.5d0*(tl+tr)
      call drag_rates(rho,y,temperature,nu,thermal,(tr-tl)/((xr-xl)*unit_length),q_drift,thermal_gradient)
    else
      call drag_rates(rho,y,temperature,nu,thermal)
    end if
    if (hhe_two_temperature) then
      call projected_pressure(left_p,right_p,xr-xl,y,force)
    else
      call projected_pressure(partial_pressure(pl,al,tl),partial_pressure(pr,ar,tr),xr-xl,y,force)
    end if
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
    if (dynamic) then
      do i=ixOmin1,ixOmax1
        dtnew=min(dtnew,moment_step(w(i,:)))
      end do
      return
    end if
    if (hhe_energy) then
      call hhe_heat_get_dt(w,ixImin1,ixImax1,ixOmin1,ixOmax1,ds,x,dtnew)
      do i=ixOmin1-1,ixOmax1
        if (wall_face(0.5d0*(x(i,1)+x(i+1,1)),ds)) cycle
        dtnew=min(dtnew,relative_step_bound(w(i,:),w(i+1,:),x(i,1),x(i+1,1),ds))
      end do
      return
    end if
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

  double precision function relative_step_bound(left,right,xl,xr,ds) result(step)
    double precision, intent(in) :: left(:),right(:),xl,xr,ds
    double precision :: nu,drive,c,j_diff,q_drift,thermal_gradient,temperature,theta
    double precision :: rp,ra,y,internal,pressure_drive,relative_diffusion,displacement_rate,drift
    double precision :: qe_drift

    step=bigdouble
    call face_rates(left,right,xl,xr,nu,drive,c,j_diff,q_drift,thermal_gradient,qe_drift)
    if (c<=0.d0) return
    if (hhe_conduction=='off') q_drift=0.d0
    rp=0.5d0*(left(rho_p_)+right(rho_p_))
    ra=0.5d0*(left(rho_a_)+right(rho_a_))
    y=ra/(rp+ra)
    temperature=0.5d0*(primitive_temperature(left,xl)+primitive_temperature(right,xr))
    theta=sound_factor(temperature)
    internal=1.5d0*theta*(2.d0*rp+0.75d0*ra)
    if (hhe_two_temperature) then
      temperature=maxval(0.5d0*(hhe_temperatures(left,.true.)+hhe_temperatures(right,.true.)))
      theta=sound_factor(temperature)
      internal=0.75d0*min(left(ee_)+right(ee_),left(e_)+right(e_)-left(ee_)-right(ee_))
      if (hhe_conduction/='off') q_drift=-max(abs(q_drift),abs(qe_drift),abs(q_drift-qe_drift))
    end if
    pressure_drive=1.25d0*c*theta+temperature*thermal_gradient
    ! Frozen-coefficient composition and thermal transport from the driven
    ! part of the step-mean drift. Subtract the internal-energy change
    ! accompanying the composition flux when estimating temperature diffusion.
    relative_diffusion=theta*(0.25d0+0.75d0*y+0.5d0*y*(1.d0-y)/(2.d0-y)) + &
        abs((q_drift/c-1.25d0*theta)*pressure_drive/internal)
    step=driven_step_bound(0.24d0*ds**2,relative_diffusion,nu)

    ! Bound the fractional transport by the initial and driven drift over
    ! the step, including the relative enthalpy and q_w contributions.
    displacement_rate=max(y,1.d0-y)+abs(q_drift-3.125d0*c*theta)/internal
    drift=abs(0.5d0*((left(mom_a_)-left(mom_p_))+(right(mom_a_)-right(mom_p_)))) + &
        0.25d0*(abs(left(mom_p_)-right(mom_p_))+abs(left(mom_a_)-right(mom_a_)))
    if (drift>0.d0) step=min(step,0.25d0*ds/(displacement_rate*drift))
    if (drive/=0.d0) step=min(step,driven_step_bound(0.25d0*ds,displacement_rate*abs(drive),nu))
  end function relative_step_bound

  pure double precision function driven_step_bound(reservoir,coefficient,nu) result(step)
    double precision, intent(in) :: reservoir,coefficient,nu
    ! The step-mean response to a constant drive is at most min(dt/2,1/nu).
    ! Each branch bounds its own product with dt, so either bound suffices.
    step=max(sqrt(2.d0*reservoir/coefficient),reservoir*nu/coefficient)
  end function driven_step_bound

  logical function wall_face(xf,ds)
    double precision, intent(in) :: xf,ds
    wall_face=.false.
    if (periodB(1)) return
    wall_face=min(abs(xf-xprobmin1),abs(xf-xprobmax1))<=1.d-8*abs(ds)
  end function wall_face

  pure double precision function gravity_potential(x) result(phi)
    double precision, intent(in) :: x
    phi=-gravity*(x-xprobmin1)
  end function gravity_potential

  subroutine hhe_modify_fv_flux(ixImin1,ixImax1,ixFmin1,ixFmax1,idir,qt,qdt,ds,x,wprim,wLp,wRp,f)
    integer, intent(in) :: ixImin1,ixImax1,ixFmin1,ixFmax1,idir
    double precision, intent(in) :: qt,qdt,ds,x(ixImin1:ixImax1,1)
    double precision, intent(in) :: wprim(ixImin1:ixImax1,nw),wLp(ixImin1:ixImax1,nw),wRp(ixImin1:ixImax1,nw)
    double precision, intent(inout) :: f(ixImin1:ixImax1,nwflux)
    integer :: i,cap_active
    double precision :: xf,fmass,fhe,adv,jrel,wmean,nu,drive,c,up,ua,wold,decay,mean_decay,end_gain,mean_gain
    double precision :: j_riemann,wphys,q_drift,q_t,tl,tr,upl,ual,upr,uar,dfhe,energy_flux
    double precision :: pl,al,pr,ar,yup,theta,min_he,max_he,j_uncapped
    double precision :: t(2),qe_drift,eflux,flux(2),bound(2)
    logical :: wall

    if (dynamic) then
      if (.not.hhe_full_hll) call smooth_flux(ixImin1,ixImax1,ixFmin1,ixFmax1,wprim,f)
      return
    end if
    if (.not.ieee_is_finite(qdt).or.qdt<=0.d0) call mpistop('HHe requires a positive finite step')
    if (hhe_energy.and.hhe_conduction=='explicit'.and.dtpar>0.d0) &
      call hhe_heat_check_explicit_step(wprim,ixImin1,ixImax1,ixFmin1+1,ixFmax1,ds,x,qdt)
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
      wphys=0.d0
      q_drift=0.d0
      energy_flux=0.d0
      eflux=0.d0
      if (wall) then
        fmass=0.d0
        adv=0.d0
        ! Evaluate the wall stress using the incident trace and zero wall speed.
        if (abs(xf-xprobmin1)<abs(xf-xprobmax1)) then
          pl=pr
          al=ar
        end if
        theta=sound_factor(hhe_temperature_at(xf))
        if (hhe_energy) then
          if (abs(xf-xprobmin1)<abs(xf-xprobmax1)) then
            theta=sound_factor(primitive_temperature(wRp(i,:),xf))
          else
            theta=sound_factor(primitive_temperature(wLp(i,:),xf))
          end if
        end if
        if (hhe_two_temperature) then
          if (abs(xf-xprobmin1)<abs(xf-xprobmax1)) then
            t=hhe_temperatures(wRp(i,:),.true.)
          else
            t=hhe_temperatures(wLp(i,:),.true.)
          end if
          f(i,mom_p_)=pl*sound_factor(sum(t))
          f(i,mom_a_)=0.25d0*al*sound_factor(t(1)+2*t(2))
        else if (hhe_two_ion) then
          f(i,mom_p_)=2.d0*pl*theta
          f(i,mom_a_)=0.75d0*al*theta
        else
          f(i,mom_)=mixture_pressure(pl,al,hhe_temperature_at(xf))
        end if
      else
        call face_rates(wprim(i,:),wprim(i+1,:),x(i,1),x(i+1,1),nu,drive,c,jrel,q_drift,qe_drift=qe_drift)
        if (c>0.d0) then
          if (hhe_two_ion) then
            call velocities(wLp(i,:),up,ua)
            wold=ua-up
            call velocities(wRp(i,:),up,ua)
            wold=0.5d0*(wold+ua-up)
            call relaxation_coefficients(qdt,nu,decay,mean_decay,end_gain,mean_gain)
            wphys=mean_decay*wold+mean_gain*drive
            ! Recover the relative HLL transport when collisions are weak, and
            ! suppress its numerical diffusion beyond first order in 1/nu.
            j_riemann=f(i,rho_a_)-adv
            jrel=c*wphys+decay*(j_riemann-c*wold)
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
      if (hhe_energy) then
        if (.not.wall) then
          call velocities(wLp(i,:),upl,ual)
          call velocities(wRp(i,:),upr,uar)
          up=0.5d0*(upl+upr)
          ua=0.5d0*(ual+uar)
          theta=sound_factor(0.5d0*(primitive_temperature(wLp(i,:),xf)+primitive_temperature(wRp(i,:),xf)))
          dfhe=fhe-f(i,rho_a_)
          ! The correction redistributes mass between the ion fluxes. Carry the
          ! same corrected mass in the advective momenta, kinetic energies and
          ! enthalpies. Zero current allocates electron enthalpy by charge flux.
          f(i,mom_p_)=f(i,mom_p_)-dfhe*up
          f(i,mom_a_)=f(i,mom_a_)+dfhe*ua
          if (hhe_two_temperature) then
            t=0.5d0*(hhe_temperatures(wLp(i,:),.true.)+hhe_temperatures(wRp(i,:),.true.))*(gas_constant/velocity_sq)
            energy_flux=f(i,e_)+dfhe*(specific_energy(ua,0.625d0*(t(1)+2*t(2)))-specific_energy(up,2.5d0*sum(t)))
            ! d(ne*ue) = -dfHe/(2 mp). The electron equation advects 3/2 p_e.
            eflux=f(i,ee_)-0.75d0*t(2)*dfhe
            if (hhe_conduction/='off') eflux=eflux+qe_drift*wphys
          else
            energy_flux=f(i,e_)+dfhe*(specific_energy(ua,1.875d0*theta)-specific_energy(up,5.d0*theta))
          end if
          if (hhe_conduction/='off') energy_flux=energy_flux+q_drift*wphys
        end if
        if (hhe_two_temperature.and.hhe_conduction=='explicit') then
          call hhe_heat_face_2t(wprim(i,:),wprim(i+1,:),.true.,xf,ds,flux,bound)
          energy_flux=energy_flux+sum(flux)
          eflux=eflux+flux(2)
          if (wall) call hhe_heat_record_explicit(qt,qdt,xf,sum(flux),flux(2))
        else if (hhe_conduction=='explicit') then
          tl=primitive_temperature(wprim(i,:),x(i,1))
          tr=primitive_temperature(wprim(i+1,:),x(i+1,1))
          call densities(wprim(i,:),pl,al)
          call densities(wprim(i+1,:),pr,ar)
          q_t=hhe_heat_face(tl,tr,pl,al,pr,ar,xf,ds)
          energy_flux=energy_flux+q_t
          if (wall) call hhe_heat_record_explicit(qt,qdt,xf,q_t)
        end if
        ! Advance E+rho*phi conservatively. hhe_add_source converts the
        ! increment back to E using the density change from these same faces.
        f(i,e_)=energy_flux+gravity_potential(xf)*fmass
        if (hhe_two_temperature) f(i,ee_)=eflux
      end if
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
              (hhe_probe_boundaries.and.min(abs(xf-xprobmin1),abs(xf-xprobmax1))<=1.d-8*ds)) then
            call accumulate_face(qdt,xf,ds,fmass,fhe,jrel)
            if (hhe_probe_write) call record_face(qt,qdt,xf,fmass,fhe,jrel,wmean,cap_active,wphys,energy_flux)
          end if
        end if
      end if
    end do
  end subroutine hhe_modify_fv_flux

  subroutine accumulate_face(qdt,x,ds,fmass,fhe,jrel)
    double precision, intent(in) :: qdt,x,ds,fmass,fhe,jrel
    integer :: side
    if (abs(x-hhe_probe_face)<=1.d-8*ds) then
      !$OMP ATOMIC UPDATE
      h_total_integral=h_total_integral+qdt*(fmass-fhe)
      !$OMP ATOMIC UPDATE
      he_total_integral=he_total_integral+qdt*fhe
      !$OMP ATOMIC UPDATE
      he_relative_integral=he_relative_integral+qdt*jrel
    end if
    if (.not.hhe_probe_boundaries) return
    side=0
    if (abs(x-xprobmin1)<=1.d-8*ds) side=1
    if (abs(x-xprobmax1)<=1.d-8*ds) side=2
    if (side==0) return
    !$OMP ATOMIC UPDATE
    wall_mass_integral(side)=wall_mass_integral(side)+qdt*fmass
    !$OMP ATOMIC UPDATE
    wall_he_integral(side)=wall_he_integral(side)+qdt*fhe
  end subroutine accumulate_face

  !> Rank-local integrals since initialization. Both ends use the +x orientation.
  subroutine hhe_probe_budget(he_total,he_relative,mass_left,mass_right,he_left,he_right,h_total,h_relative)
    double precision, intent(out) :: he_total,he_relative,mass_left,mass_right,he_left,he_right
    double precision, optional, intent(out) :: h_total,h_relative
    he_total=he_total_integral
    he_relative=he_relative_integral
    mass_left=wall_mass_integral(1)
    mass_right=wall_mass_integral(2)
    he_left=wall_he_integral(1)
    he_right=wall_he_integral(2)
    if (present(h_total)) h_total=h_total_integral
    if (present(h_relative)) h_relative=-he_relative_integral
  end subroutine hhe_probe_budget

  subroutine record_face(qt,qdt,x,fmass,fhe,jrel,wmean,cap_active,wphys,energy_flux)
    double precision, intent(in) :: qt,qdt,x,fmass,fhe,jrel,wmean,wphys,energy_flux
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
    if (hhe_energy) then
      if (.not.exists) then
        write(handle,'(a)',advance='no') 'time,dt,x,mass_flux,he_flux,he_relative_flux,w_mean,cap_active,'
        write(handle,'(a)') 'w_physical,energy_flux'
      end if
      write(handle,'(es25.16e3,6(a,es25.16e3),a,i1,2(a,es25.16e3))') &
          qt,',',qdt,',',x,',',fmass,',',fhe,',',jrel,',',wmean,',',cap_active,',',wphys,',',energy_flux
    else
      if (.not.exists) write(handle,'(a)') 'time,dt,x,mass_flux,he_flux,he_relative_flux,w_mean,cap_active'
      write(handle,'(es25.16e3,6(a,es25.16e3),a,i1)') qt,',',qdt,',',x,',',fmass,',',fhe,',',jrel,',',wmean,',',cap_active
    end if
    close(handle)
    !$OMP END CRITICAL(hhe_face_log)
  end subroutine record_face

  pure double precision function alpha_charge_fraction(rhop,rhoa)
    double precision, intent(in) :: rhop,rhoa
    alpha_charge_fraction=0.5d0*rhoa/(rhop+0.5d0*rhoa)
  end function alpha_charge_fraction

  !> A centered evaluation of p_e times the gradient of the alpha charge fraction.
  !> The opposite sign in the proton equation makes this a momentum exchange.
  double precision function electron_path(pl,al,pr,ar,xl,xr,tl,tr) result(path)
    double precision, intent(in) :: pl,al,pr,ar,xl,xr,tl,tr
    double precision :: pe
    pe=sound_factor(0.5d0*(tl+tr))*(0.5d0*(pl+pr)+0.25d0*(al+ar))
    path=pe*(alpha_charge_fraction(pr,ar)-alpha_charge_fraction(pl,al))/(xr-xl)
  end function electron_path

  pure double precision function electron_speed(cell) result(ue)
    double precision, intent(in) :: cell(:)
    ue=cell(mom_p_)+alpha_charge_fraction(cell(rho_p_),cell(rho_a_))*(cell(mom_a_)-cell(mom_p_))
  end function electron_speed

  !> Variance of the forced exponential drift, given its two endpoints.
  pure double precision function drift_variance(z,dw) result(variance)
    double precision, intent(in) :: z,dw
    if (z<0.02d0) then
      variance=dw**2*(1.d0/12.d0-z**2/720.d0+z**4/30240.d0)
    else
      variance=dw**2*(0.5d0/tanh(0.5d0*z)-1.d0/z)/z
    end if
  end function drift_variance

  !> Integrated electron compression, electron work, total collision work,
  !> and the change in kinetic energy due to the actual momentum correction.
  ! Smooth, uniform periodic dynamics. Primitive pressures are p_tot and p_e.
  ! Heat variables are q/(unit_pressure*unit_velocity) in both representations.
  subroutine local_kernel(z,t,res,k)
    double precision, intent(in) :: z(:),t(2)
    type(hhe_response), intent(out) :: res
    type(hhe_moments), intent(out) :: k
    double precision :: rho
    logical :: valid
    rho=z(rho_p_)+z(rho_a_)
    call hhe_k04_2t(t(1),t(2),rho*unit_density,z(rho_a_)/rho,hhe_ln_lambda,res,valid,k)
    if (.not.valid) call mpistop('Invalid dynamic K04 state')
  end subroutine local_kernel

  double precision function moment_step(z) result(step)
    double precision, intent(in) :: z(:)
    double precision :: t(2),rate,c,rel,nu
    type(hhe_response) :: res
    type(hhe_moments) :: k
    integer :: n
    t=hhe_temperatures(z,.true.)
    call local_kernel(z,t,res,k)
    n=nw-6
    rate=maxval(sum(abs(k%mat(1:n,:)),dim=2))/hhe_q_inertia
    c=unit_density*z(rho_p_)*z(rho_a_)/(z(rho_p_)+z(rho_a_))
    rel=(res%pair(1,2)+res%pair(1,3)*(res%b(1)-res%b(3))**2+res%pair(2,3)*(res%b(2)-res%b(3))**2)/c
    nu=res%exchange*(t(1)/sum(res%pressure(1:2))+t(2)/res%pressure(3))/1.5d0
    ! Accuracy margin for coupled relaxation. The hyperbolic CFL is imposed separately.
    step=0.60d0/(unit_time*max(rate,rel,nu))
  end function moment_step

  subroutine moment_flux(z,flux)
    double precision, intent(in) :: z(:)
    double precision, intent(out) :: flux(:)
    double precision :: vel(3),q(3),pi_i,pp,pa,pe,rp,ra,scale,t(2)
    type(hhe_response) :: res
    type(hhe_moments) :: k
    rp=z(rho_p_)
    ra=z(rho_a_)
    vel(1:2)=[z(mom_p_),z(mom_a_)]
    vel(3)=vel(1)+alpha_charge_fraction(rp,ra)*(vel(2)-vel(1))
    pe=z(ee_)
    pi_i=z(e_)-pe
    pa=pi_i*ra/(4*rp+ra)
    pp=pi_i-pa
    q(1:nw-6)=z(7:nw)
    if (hhe_ion_only) then
      t=hhe_temperatures(z,.true.)
      call local_kernel(z,t,res,k)
      ! The gradient part is already in both STS energy fluxes.
      q(3)=(k%s(3)*(vel(2)-vel(1))/unit_pressure-dot_product(k%mat(3,1:2),q(1:2)))/k%mat(3,3)
    end if
    flux(rho_p_)=rp*vel(1)
    flux(rho_a_)=ra*vel(2)
    flux(mom_p_)=rp*vel(1)**2+pp+pe
    flux(mom_a_)=ra*vel(2)**2+pa
    flux(e_)=(0.5d0*rp*vel(1)**2+2.5d0*pp)*vel(1)+(0.5d0*ra*vel(2)**2+2.5d0*pa)*vel(2)+ &
             2.5d0*pe*vel(3)+sum(q)
    flux(ee_)=1.5d0*pe*vel(3)+q(3)
    flux(7:nw)=q(1:nw-6)*vel(1:nw-6)
  end subroutine moment_flux

  subroutine smooth_flux(lo,hi,first,last,z,f)
    integer, intent(in) :: lo,hi,first,last
    double precision, intent(in) :: z(lo:hi,nw)
    double precision, intent(inout) :: f(lo:hi,nwflux)
    double precision :: fc(first-1:last+2,nw),u(first-1:last+2,nw),damp
    integer :: i
    do i=first-1,last+2
      call moment_flux(z(i,:),fc(i,:))
      u(i,:)=z(i,:)
      u(i,mom_p_)=fc(i,rho_p_)
      u(i,mom_a_)=fc(i,rho_a_)
      u(i,e_)=1.5d0*z(i,e_)+ion_kinetic(z(i,rho_p_),z(i,rho_a_),z(i,mom_p_),z(i,mom_a_))
      u(i,ee_)=1.5d0*z(i,ee_)
    end do
    ! Fourth-order face derivative, weak fourth-difference filter at the ION speed.
    do i=first,last
      damp=0.015d0*sqrt((z(i,e_)+z(i+1,e_))/(z(i,rho_p_)+z(i,rho_a_)+z(i+1,rho_p_)+z(i+1,rho_a_)))
      f(i,:)=(7*(fc(i,:)+fc(i+1,:))-(fc(i-1,:)+fc(i+2,:)))/12.d0+ &
        damp*((u(i+2,:)-u(i-1,:))-3*(u(i+1,:)-u(i,:)))
    end do
  end subroutine smooth_flux

  subroutine moment_source(lo,hi,first,last,z,w,x,step)
    integer, intent(in) :: lo,hi,first,last
    double precision, intent(in) :: z(lo:hi,nw),x(lo:hi,1),step
    double precision, intent(inout) :: w(lo:hi,nw)
    double precision :: field(first-2:last+2,6),g(6),drift,q(3),dq(3),dv(3),pe,force,work,heat,f
    double precision :: grad(2),temp(2),factor,source,charge
    type(hhe_response) :: res
    type(hhe_moments) :: k
    integer :: i,n
    n=nw-6
    factor=unit_pressure*unit_velocity
    do i=first-2,last+2
      field(i,1:2)=hhe_temperatures(z(i,:),.true.)
      field(i,3:4)=[z(i,mom_p_),z(i,mom_a_)]
      field(i,5)=electron_speed(z(i,:))
      field(i,6)=z(i,ee_)
    end do
    do i=first,last
      g=(8*(field(i+1,:)-field(i-1,:))-(field(i+2,:)-field(i-2,:)))/(12*cell_width)
      grad=g(1:2)/unit_length
      temp=field(i,1:2)
      dv=g(3:5)
      drift=(field(i,4)-field(i,3))*unit_velocity
      q=0.d0
      q(1:n)=factor*z(i,7:nw)
      call local_kernel(z(i,:),temp,res,k)
      call hhe_dynamic_rhs(res,k,grad,drift,q,hhe_ion_only,dq,force,work)
      ! Proton momentum flux contains all pe. Redistribute only its derivative.
      charge=alpha_charge_fraction(z(i,rho_p_),z(i,rho_a_))
      source=unit_length*force/unit_pressure-charge*g(6)
      w(i,mom_p_)=w(i,mom_p_)-step*source
      w(i,mom_a_)=w(i,mom_a_)+step*source
      heat=0.d0
      if (hhe_heating=='user') heat=hhe_user_heating(x(i,1)*unit_length,global_time*unit_time,dt*unit_time)
      work=work+res%exchange*(temp(1)-temp(2))
      w(i,e_)=w(i,e_)+step*unit_time*heat/unit_pressure
      w(i,ee_)=w(i,ee_)+step*(unit_time*(work+hhe_electron_fraction*heat)/unit_pressure-z(i,ee_)*dv(3))
      w(i,7:nw)=w(i,7:nw)+step*(unit_time*dq(1:n)/(hhe_q_inertia*factor)-2.2d0*z(i,7:nw)*dv(1:n))
    end do
  end subroutine moment_source

  subroutine hhe_work_budget(budget)
    double precision, intent(out) :: budget(4)
    call MPI_ALLREDUCE(collision_budget,budget,4,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierrmpi)
  end subroutine hhe_work_budget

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
    double precision :: decay,mean_decay,end_gain,mean_gain,tl,tr,temperature,grad_l,grad_r
    double precision :: a_delta,wbar,work_delta,work_integral,rho_flux_change
    double precision :: t(2),tleft(2),tright(2),gl(2),gr(2),grad(2),ec,ew,tw,vw,dk,local_work(4)
    type(hhe_response) :: res

    if (qsourcesplit.or.qdt==0.d0) return
    active=.true.
    if (dynamic) then
      call moment_source(ixImin1,ixImax1,ixOmin1,ixOmax1,wCTprim,w,x,qdt)
      return
    end if
    work_integral=0.d0
    local_work=0.d0
    if (hhe_two_temperature) call hhe_save_difference(ixImin1,ixImax1,ixOmin1,ixOmax1,wCTprim)
    a_delta=hhe_delta_acceleration/acceleration_unit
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

      if (hhe_energy) then
        if (gravity/=0.d0) then
          rho_flux_change=(rpnew-wCT(i,rho_p_))+(ranew-wCT(i,rho_a_))
          w(i,e_)=w(i,e_)-gravity_potential(x(i,1))*rho_flux_change
        end if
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
      tl=primitive_temperature(wCTprim(i-1,:),x(i-1,1))
      tr=primitive_temperature(wCTprim(i+1,:),x(i+1,1))
      if (hhe_two_temperature) then
        tleft=hhe_temperatures(wCTprim(i-1,:),.true.)
        tright=hhe_temperatures(wCTprim(i+1,:),.true.)
        tl=tleft(2)
        tr=tright(2)
      end if
      charge_correction=electron_path(pl,al,pr,ar,x(i-1,1),x(i+1,1),tl,tr)
      if (hhe_balance=='diffusive') then
        call hhe_reference_state(x(i-1,1),pl_ref,al_ref)
        call hhe_reference_state(x(i+1,1),pr_ref,ar_ref)
        relative_ref=electron_path(pl_ref,al_ref,pr_ref,ar_ref,x(i-1,1),x(i+1,1), &
            hhe_temperature_at(x(i-1,1)),hhe_temperature_at(x(i+1,1)))
        charge_correction=charge_correction-relative_ref+alpha_ref-yr*pressure_ref
      end if
      temperature=primitive_temperature(wCTprim(i,:),x(i,1))
      if (hhe_two_temperature) then
        t=hhe_temperatures(wCTprim(i,:),.true.)
        gl=(t-tleft)/(ds*unit_length)
        gr=(tright-t)/(ds*unit_length)
        if (wall_face(xl,ds)) then
          gl=0.d0
          if (hhe_wall=='fixed') gl=2.d0*(t-[hhe_t_left,hhe_te_left])/(ds*unit_length)
        end if
        if (wall_face(xr,ds)) then
          gr=0.d0
          if (hhe_wall=='fixed') gr=2.d0*([hhe_t_right,hhe_te_right]-t)/(ds*unit_length)
        end if
        grad=0.5d0*(gl+gr)
        call rates_2t(rho,y,t,grad,nu,thermal,res)
      else if (hhe_energy) then
        grad_l=(temperature-tl)/(ds*unit_length)
        grad_r=(tr-temperature)/(ds*unit_length)
        if (wall_face(xl,ds)) then
          grad_l=0.d0
          if (hhe_wall=='fixed') grad_l=2.d0*(temperature-hhe_t_left)/(ds*unit_length)
        end if
        if (wall_face(xr,ds)) then
          grad_r=0.d0
          if (hhe_wall=='fixed') grad_r=2.d0*(hhe_t_right-temperature)/(ds*unit_length)
        end if
        call drag_rates(rho,y,temperature,nu,thermal,0.5d0*(grad_l+grad_r))
      else
        call drag_rates(rho,y,temperature,nu,thermal)
      end if
      wold=wCTprim(i,mom_a_)-wCTprim(i,mom_p_)
      ! Freeze the non-drag relative impulse of the FV update and force over this step.
      ! The conservative pressure split above includes f*p_e; +p_e grad(f) completes
      ! the nonconservative electron force, with the equal and opposite proton term.
      wfree=(w(i,mom_a_)+qdt*(y*force_g+charge_correction+thermal+ &
          c*hhe_delta_acceleration/acceleration_unit)-ranew*unew)*(1.d0/ranew+1.d0/rpnew)
      ! Use the same endpoint inertia for the frozen drive and the drag.
      if (hhe_two_temperature) nu=nu*c*rnew/(rpnew*ranew)
      call relaxation_coefficients(qdt,nu,decay,mean_decay,end_gain,mean_gain)
      wfinal=decay*wold+mean_decay*(wfree-wold)
      w(i,mom_a_)=ranew*unew+(ranew/rnew)*rpnew*wfinal
      w(i,mom_p_)=mnew-w(i,mom_a_)
      if (hhe_two_temperature) then
        wbar=mean_decay*wold+(mean_gain/qdt)*(wfree-wold)
        vw=drift_variance(qdt*nu,wfinal-wold)
        call hhe_electron_work(res,grad,unit_velocity*wbar,velocity_sq*vw,hhe_work_mode,ew,tw)
        ew=ew*qdt*unit_time/unit_pressure
        tw=tw*qdt*unit_time/unit_pressure
        ec=-wCTprim(i,ee_)*qdt*(electron_speed(wCTprim(i+1,:))-electron_speed(wCTprim(i-1,:)))/(2*ds)
        w(i,ee_)=w(i,ee_)+ec+ew
        ! Difference vs the no-collision endpoint at the same advected density.
        ! This diagnostic includes cross terms with the FV impulse.
        dk=0.5d0*(ranew*rpnew/rnew)*((wfree-qdt*thermal*rnew/(ranew*rpnew))**2-wfinal**2)
        local_work=local_work+ds*[ec,ew,tw,dk]
      end if
      ! Drag and thermal force exchange kinetic and internal energy within E.
      ! Only the imposed differential acceleration supplies external work.
      if (hhe_energy.and.a_delta/=0.d0) then
        wbar=mean_decay*wold+(mean_gain/qdt)*(wfree-wold)
        work_delta=qdt*c*a_delta*wbar
        w(i,e_)=w(i,e_)+work_delta
        work_integral=work_integral+work_delta*ds
      end if
    end do
    if (hhe_energy) then
      if (hhe_two_temperature) then
        !$OMP CRITICAL(hhe_collision_update)
        collision_budget=collision_budget+local_work
        !$OMP END CRITICAL(hhe_collision_update)
      end if
      if (work_integral/=0.d0) then
        !$OMP ATOMIC UPDATE
        hhe_delta_work=hhe_delta_work+work_integral
      end if
      call hhe_heat_source(qdt,ixImin1,ixImax1,ixOmin1,ixOmax1,w,x,qsourcesplit,active)
    end if
  end subroutine hhe_add_source
  }

end module mod_hhe_phys
