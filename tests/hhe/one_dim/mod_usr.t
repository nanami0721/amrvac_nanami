! Fixed-grid initial states and independent cell-mass diagnostics for H-He.
module mod_usr
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_hhe_heat, only: hhe_heat_budget, hhe_heat_cell_rates, hhe_sts_stats, hhe_wall, hhe_t_left, hhe_t_right
  use mod_hhe_transport, only: hhe_k04_closure
  use mod_hhe, only: hhe_activate, hhe_two_ion, hhe_thermodynamics, hhe_cap_count, &
                     rho_, mom_, rho_p_, mom_p_, rho_a_, mom_a_, e_, hhe_energy, &
                     hhe_state_temperature, hhe_probe_budget, hhe_delta_work
  use mod_physics, only: phys_to_conserved, phys_to_primitive, phys_get_pthermal, phys_get_cmax, &
                         phys_energy, phys_total_energy
  use mod_geometry, only: set_coordinate_system
  use mod_comm_lib, only: mpistop
  use mod_usr_methods, only: usr_init_one_grid, usr_process_global, usr_before_main_loop, usr_get_dt
  use mod_global_parameters

  implicit none
  private
  public :: usr_init

  character(len=32) :: problem = 'compression'
  double precision :: abundance = 8.d0/33.d0, bulk_speed = 0.d0
  double precision :: density_amp = 0.2d0, velocity_amp = 0.1d0, tracer_amp = 0.025d0
  double precision :: drift = 0.d0, potential = 0.d0, temp_contrast = 0.d0
  double precision :: case_density_unit = 1.d0, case_temperature = 1.d6
  double precision, parameter :: case_length = 1.d6, case_speed = 1.d5
  double precision, parameter :: test_mp = 1.67262192369d-27, test_kb = 1.380649d-23
  double precision, parameter :: wave_number = 2.d0 * acos(-1.d0)
  integer :: diagnostic_iteration = -huge(1), phase2_unit
  logical :: phase2_ready = .false.
  double precision :: temperature_amp = 0.d0, phase2_max_dt = 0.d0, phase2_sample_dt = 0.1d0
  double precision :: phase2_dt_factor = 1.d0
  double precision :: last_time = 0.d0, next_sample = 0.d0
  double precision :: min_step = huge(1.d0), max_step = 0.d0
  double precision, parameter :: output_seconds(*) = [0.05d0,0.1d0,0.2d0,0.3d0,0.4d0,0.5d0, &
    0.6d0,0.7d0,0.8d0,0.9d0,1.d0,1.2d0,1.4d0,1.6d0,1.8d0,2.d0,5.d0,10.d0,20.d0,40.d0, &
    80.d0,100.d0,120.d0,140.d0,160.d0,180.d0,200.d0]
  integer :: next_profile = 1

contains

  subroutine usr_init()
    integer :: n, unit, ios
    namelist /hhe_case/ problem, abundance, bulk_speed, density_amp, velocity_amp, tracer_amp, &
                        drift, potential, temp_contrast, case_density_unit, case_temperature, &
                        temperature_amp, phase2_max_dt, phase2_sample_dt, phase2_dt_factor

    do n = 1, size(par_files)
      open(newunit=unit, file=trim(par_files(n)), status='old', action='read')
      read(unit, nml=hhe_case, iostat=ios)
      close(unit)
      if (ios > 0) call mpistop('Invalid hhe_case namelist')
    end do

    call set_coordinate_system('Cartesian')
    call hhe_activate()
    usr_init_one_grid => initial_conditions
    if (hhe_energy) then
      if (phase2_sample_dt<=0.d0.or.phase2_max_dt<0.d0.or.phase2_dt_factor<=0.d0.or.phase2_dt_factor>1.d0) &
        call mpistop('Invalid Phase 2 diagnostic timestep')
      usr_process_global => record_energy_state
      usr_get_dt => limit_test_dt
    else
      usr_process_global => record_state
    end if
    usr_before_main_loop => check_thermodynamics
  end subroutine usr_init

  subroutine check_thermodynamics()
    ! Include pure H, trace He, r=0.08, r=0.5, and pure He.
    double precision, parameter :: y(*) = [0.d0, 4.d0/1000004.d0, 8.d0/33.d0, 2.d0/3.d0, 1.d0]
    integer, parameter :: ntest = size(y)
    double precision :: sample(ntest,nw), primitive(ntest,nw), positions(ntest,1)
    double precision :: expected_pressure(ntest), pressure(ntest), speed(ntest), expected_speed(ntest)
    double precision :: rho, rp, ra, up, ua, thermal_speed_sq, temperature, actual_n(3), n(3), actual_p
    type(state), pointer :: previous_block
    integer :: i

    if (hhe_energy) then
      call check_energy_conversion()
      phase2_ready=.true.
      return
    end if
    if (phys_energy.or.phys_total_energy.or.nw/=merge(4,3,hhe_two_ion).or.nwflux/=nw) &
      call mpistop('H-He EOS test: unexpected flux layout or energy slot')
    if (hhe_two_ion) then
      if (any([rho_p_,mom_p_,rho_a_,mom_a_]/=[1,2,3,4])) call mpistop('H-He EOS test: two-ion slot order')
    else
      if (any([rho_,mom_,rho_a_]/=[1,2,3])) call mpistop('H-He EOS test: diffusion slot order')
    end if
    if (abs(unit_density/case_density_unit-1.d0)>1.d-12.or. &
        abs(unit_length/case_length-1.d0)>1.d-12.or. &
        abs(unit_velocity/case_speed-1.d0)>1.d-12.or. &
        abs(unit_temperature/case_temperature-1.d0)>1.d-12) call mpistop('H-He EOS test: unit scales')

    do i = 1, ntest
      positions(i,1) = 0.1d0*i
      rho = 0.2d0*i
      rp = rho*(1.d0-y(i))
      ra = rho*y(i)
      up = 0.11d0
      ua = up
      if (i>1.and.i<ntest) ua = -0.23d0
      if (hhe_two_ion) then
        sample(i,:) = [rp,up,ra,ua]
      else
        sample(i,:) = [rho,up,ra]
        ua = up
      end if
      n(1) = rp*case_density_unit/test_mp
      n(2) = ra*case_density_unit/(4.d0*test_mp)
      n(3) = n(1)+2.d0*n(2)
      temperature = case_temperature*(1.d0+temp_contrast*positions(i,1))
      expected_pressure(i) = sum(n)*test_kb*temperature/(case_density_unit*case_speed**2)
      call hhe_thermodynamics(rp,ra,positions(i,1),actual_n,actual_p)
      if (maxval(abs(actual_n-n))/maxval(n)>1.d-12.or. &
          abs(actual_p-expected_pressure(i))>1.d-12) call mpistop('H-He EOS test: composition or pressure')

      thermal_speed_sq = test_kb*temperature/(test_mp*case_speed**2)
      if (igridstail>0) then
        thermal_speed_sq = thermal_speed_sq + (test_kb*case_temperature/(test_mp*case_speed**2))* &
                           0.5d0*abs(temp_contrast)*ps(igrids(1))%dx(i,1)
      end if
      if (hhe_two_ion) then
        expected_speed(i) = max(abs(up),abs(ua)) + sqrt(3.d0*thermal_speed_sq)
      else if (problem=='sine') then
        ! The manufactured transport problem freezes EOS composition.
        expected_pressure(i) = rho*(2.d0-1.25d0*abundance)*test_kb*temperature/(test_mp*case_speed**2)
        expected_speed(i) = abs(up) + sqrt((2.d0-1.25d0*abundance)*thermal_speed_sq)
      else
        expected_speed(i) = abs(up) + sqrt((2.d0-1.25d0*y(i))*thermal_speed_sq)
      end if
    end do

    primitive = sample
    call phys_to_conserved(1,ntest,1,ntest,sample,positions)
    if (hhe_two_ion) then
      if (maxval(abs(sample(:,mom_p_)-primitive(:,rho_p_)*primitive(:,mom_p_)))>1.d-12.or. &
          maxval(abs(sample(:,mom_a_)-primitive(:,rho_a_)*primitive(:,mom_a_)))>1.d-12) &
        call mpistop('H-He EOS test: species momenta')
    else
      if (maxval(abs(sample(:,mom_)-primitive(:,rho_)*primitive(:,mom_)))>1.d-12) &
        call mpistop('H-He EOS test: bulk momentum')
    end if
    call phys_get_pthermal(sample,positions,1,ntest,1,ntest,pressure)
    if (maxval(abs(pressure-expected_pressure))>1.d-12) call mpistop('H-He EOS test: mixture pressure')
    call phys_to_primitive(1,ntest,1,ntest,sample,positions)
    if (maxval(abs(sample-primitive))>1.d-12) call mpistop('H-He EOS test: primitive roundtrip')
    if (igridstail>0) then
      previous_block=>block
      block=>ps(igrids(1))
      call phys_get_cmax(sample,positions,1,ntest,1,ntest,1,speed)
      block=>previous_block
      if (maxval(abs(speed-expected_speed))>1.d-12) call mpistop('H-He EOS test: wave speed bound')
    end if
  end subroutine check_thermodynamics

  subroutine initial_conditions(ixG^L,ix^L,w,x)
    integer, intent(in) :: ixG^L,ix^L
    double precision, intent(in) :: x(ixG^S,1:ndim)
    double precision, intent(inout) :: w(ixG^S,1:nw)
    double precision :: pos, rp, ra, dens, y, u, du, cs_factor, tt, amplitude, sound_speed
    integer :: i^D

    {do i^D=ixmin^D,ixmax^D\}
      pos = x(i^D,1)
      dens = 1.d0
      y = abundance
      u = bulk_speed
      du = drift
      tt = case_temperature*(1.d0+temp_contrast*pos)
      select case (problem)
      case ('compression')
        dens = 1.d0 + density_amp*cos(wave_number*pos)
        u = bulk_speed + velocity_amp*sin(wave_number*pos)
      case ('sine')
        y = abundance + tracer_amp*sin(wave_number*pos)
      case ('homogeneous')
        continue
      case ('adiabatic_mode')
        tt = tt*(1.d0+temperature_amp*cos(0.5d0*wave_number*pos))
      case ('conduction_steady')
        tt = case_temperature*((1.d0-pos)+pos*(1.d0+temp_contrast)**3.5d0)**(1.d0/3.5d0)
        dens = case_temperature/tt
      case ('acoustic')
        cs_factor = 2.d0-1.25d0*y
        sound_speed = sqrt((5.d0/3.d0)*cs_factor*test_kb*tt/(test_mp*case_speed**2))
        amplitude = density_amp*cos(wave_number*pos)
        dens = 1.d0 + amplitude
        u = u + sound_speed*amplitude
        tt = tt*(1.d0+(2.d0/3.d0)*amplitude)
      case ('contact')
        y = abundance + tracer_amp*sin(wave_number*pos)
        dens = (2.d0-1.25d0*abundance)/(2.d0-1.25d0*y)
      case ('equilibrium')
        call independent_equilibrium(potential*pos, rp, ra)
        dens = rp + ra
        y = ra/dens
      case ('hydrostatic')
        cs_factor = 2.d0 - 1.25d0*y
        if (temp_contrast == 0.d0) then
          dens = exp(-potential*pos/cs_factor)
        else
          dens = (1.d0 + temp_contrast*pos)**(-1.d0 - potential/(temp_contrast*cs_factor))
        end if
      case default
        call mpistop('Unknown H-He validation problem')
      end select

      if (hhe_two_ion) then
        w(i^D,rho_p_) = dens*(1.d0-y)
        w(i^D,rho_a_) = dens*y
        w(i^D,mom_p_) = u - y*du
        w(i^D,mom_a_) = u + (1.d0-y)*du
        if (hhe_energy) w(i^D,e_) = dens*(2.d0-1.25d0*y)*test_kb*tt/(test_mp*case_speed**2)
      else
        w(i^D,rho_) = dens
        w(i^D,rho_a_) = dens*y
        w(i^D,mom_) = u
      end if
    {end do\}
    call phys_to_conserved(ixG^L,ix^L,w,x)
  end subroutine initial_conditions

  ! Solve charge neutrality for the electron potential y_e by bisection.
  ! Use mass-density units with the base heavy density normalized to one.
  subroutine independent_equilibrium(potential_at_cell, rp, ra)
    double precision, intent(in) :: potential_at_cell
    double precision, intent(out) :: rp, ra
    double precision :: lo, hi, ephi, net_charge
    integer :: n

    lo = -1.d0 - 4.d0*abs(potential_at_cell)
    hi = -lo
    do n = 1, 70
      ephi = 0.5d0*(lo+hi)
      rp = (1.d0-abundance)*exp(-potential_at_cell-ephi)
      ra = abundance*exp(-4.d0*potential_at_cell-2.d0*ephi)
      net_charge = rp + 0.5d0*ra - (1.d0-0.5d0*abundance)*exp(ephi)
      if (net_charge > 0.d0) then
        lo = ephi
      else
        hi = ephi
      end if
    end do
  end subroutine independent_equilibrium

  subroutine check_energy_conversion()
    double precision :: cells(1,nw), primitive(1,nw), positions(1,1), pressure(1)
    double precision :: expected_p, expected_energy, temperature
    integer :: i
    double precision, parameter :: mixtures(*) = [0.d0, 1.d-8, 8.d0/33.d0, 0.5d0, 1.d0]

    if (.not.phys_energy.or..not.phys_total_energy.or.nw/=5.or.nwflux/=5) &
      call mpistop('H-He energy test: unexpected energy flags or layout')
    if (any([rho_p_,mom_p_,rho_a_,mom_a_,e_]/=[1,2,3,4,5])) &
      call mpistop('H-He energy test: unexpected slot order')
    positions=0.4d0
    temperature=8.17d5
    do i=1,size(mixtures)
      expected_p=test_kb*temperature/(test_mp*case_speed**2)*(2.d0-1.25d0*mixtures(i))
      primitive(1,:)=[1.d0-mixtures(i),0.23d0,mixtures(i),-0.19d0,expected_p]
      if (mixtures(i)==0.d0) primitive(1,mom_a_)=primitive(1,mom_p_)
      if (mixtures(i)==1.d0) primitive(1,mom_p_)=primitive(1,mom_a_)
      expected_energy=1.5d0*expected_p+0.5d0*(primitive(1,rho_p_)*primitive(1,mom_p_)**2+ &
                                            primitive(1,rho_a_)*primitive(1,mom_a_)**2)
      cells=primitive
      call phys_to_conserved(1,1,1,1,cells,positions)
      call phys_get_pthermal(cells,positions,1,1,1,1,pressure)
      if (abs(cells(1,e_)-expected_energy)>1.d-12.or.abs(pressure(1)-expected_p)>1.d-12.or. &
          abs(hhe_state_temperature(cells(1,:))/temperature-1.d0)>1.d-12) &
        call mpistop('H-He energy test: independent EOS check')
      call phys_to_primitive(1,1,1,1,cells,positions)
      if (maxval(abs(cells-primitive))>1.d-12) call mpistop('H-He energy test: primitive roundtrip')
    end do
  end subroutine check_energy_conversion

  subroutine limit_test_dt(w,ixI^L,ixO^L,dtnew,dx^D,x)
    integer, intent(in) :: ixI^L,ixO^L
    double precision, intent(in) :: w(ixI^S,1:nw),dx^D,x(ixI^S,1:ndim)
    double precision, intent(inout) :: dtnew
    double precision, parameter :: time_scale=case_length/case_speed
    double precision :: next_dt
    integer :: k

    dtnew=phase2_dt_factor*dtnew
    if (phase2_max_dt>0.d0) dtnew=min(dtnew,phase2_max_dt/time_scale)
    do k=1,size(output_seconds)
      next_dt=output_seconds(k)/time_scale-global_time
      if (next_dt<=max(2.d0*dtmin,1.d-13)) cycle
      dtnew=min(dtnew,next_dt)
      exit
    end do
  end subroutine limit_test_dt

  ! Independent instantaneous wall flux from an adjacent conserved cell.
  ! A time integral from sampled values can be compared to the stage-weighted budget.
  double precision function test_wall_power(twall,temp,rp,ra,vol) result(power)
    double precision, intent(in) :: twall,temp,rp,ra,vol
    double precision :: kstar,keff,f_therm,q_t(3),q_w(3),dtds
    logical :: ok

    dtds=(twall-temp)/(0.5d0*vol*case_length)
    call hhe_k04_closure(0.5d0*(twall+temp),(rp+ra)*case_density_unit, &
      ra/(rp+ra),20.d0,dtds,kstar,keff,f_therm,q_t,q_w,ok)
    if (.not.ok) call mpistop('H-He energy diagnostic: K04 wall reference failure')
    power=-sum(q_t)/(case_density_unit*case_speed**3)
  end function test_wall_power

  subroutine record_energy_state(iit,qt)
    integer, intent(in) :: iit
    double precision, intent(in) :: qt
    double precision :: local_sum(23), global_sum(23), local_min(4), global_min(4), local_max(3), global_max(3)
    double precision :: rp,ra,mp,ma,up,ua,pos,vol,eng,kin,eint,press,temp,du,rho,grav,pe
    double precision :: tv, previous_step, left_heat, right_heat, heating, cooling, floor_added, heat_rate, cool_rate
    double precision :: ls_t, rs_t, dtds, kstar, keff, f_therm, q_t(3), q_w(3), stage_min
    integer :: n, ig, i^D, out, ierr, count, sts_cycles, sts_stages
    logical :: initial, final, profile, need_sample, ok
    character(len=24) :: suffix
    double precision, parameter :: time_scale=case_length/case_speed

    ! AMRVAC first processes a restart before its ghost cells are available.
    if (.not.phase2_ready.or.iit==diagnostic_iteration) return
    initial=diagnostic_iteration==-huge(1)
    diagnostic_iteration=iit
    tv=qt*time_scale
    previous_step=0.d0
    if (.not.initial) then
      previous_step=(qt-last_time)*time_scale
      min_step=min(min_step,previous_step)
      max_step=max(max_step,previous_step)
    end if
    last_time=qt

    final=qt>=time_max.or.final_dt_exit
    profile=initial.or.final
    do while (next_profile<=size(output_seconds))
      if (tv+1.d-12<output_seconds(next_profile)) exit
      if (time_max-qt>1.d-13) profile=.true.
      next_profile=next_profile+1
    end do
    need_sample=profile.or.tv+1.d-12>=next_sample
    if (.not.need_sample) return
    if (tv+1.d-12>=next_sample) next_sample=(floor((tv+1.d-12)/phase2_sample_dt)+1)*phase2_sample_dt

    if (profile) then
      write(suffix,'(i8.8,a,i6.6)') iit,'_',mype
      open(newunit=out,file=trim(base_filename)//'_energy_profile_'//trim(suffix)//'.csv', &
           status='replace',action='write')
      write(out,'(a)') 'x,volume,rho_p,rho_a,mom_p,mom_a,energy,potential_energy,temperature_K,'// &
                       'u_p_code,u_a_code,pressure,drift_code,grad_T_K_m,thermal_force_N_m3,'// &
                       'q_T_W_m2,q_w_coefficient,effective_drag_SI,'// &
                       'heat_rate,cool_rate'
    end if

    ! Recover all cell quantities from the conserved fields independently of the physics EOS.
    local_sum=0.d0
    local_min=huge(1.d0)
    local_max=0.d0
    grav=potential*test_kb*case_temperature/(test_mp*case_speed**2)
    do n=1,igridstail
      ig=igrids(n)
      {do i^D=ixMlo^D,ixMhi^D\}
        pos=ps(ig)%x(i^D,1)
        vol=ps(ig)%dvolume(i^D)
        rp=ps(ig)%w(i^D,rho_p_)
        ra=ps(ig)%w(i^D,rho_a_)
        mp=ps(ig)%w(i^D,mom_p_)
        ma=ps(ig)%w(i^D,mom_a_)
        eng=ps(ig)%w(i^D,e_)
        rho=rp+ra
        up=0.d0
        ua=0.d0
        if (rp>0.d0) up=mp/rp
        if (ra>0.d0) ua=ma/ra
        du=0.d0
        if (min(rp,ra)>0.d0) du=ua-up
        kin=0.5d0*(mp*up+ma*ua)
        eint=eng-kin
        press=(2.d0/3.d0)*eint
        temp=press*test_mp*case_speed**2/(test_kb*(2.d0*rp+0.75d0*ra))
        pe=rho*grav*(pos-xprobmin1)
        if (.not.all(ieee_is_finite([rp,ra,up,ua,eng,temp])).or.min(rp,ra)<0.d0.or.temp<=0.d0) &
          call mpistop('H-He energy diagnostic: invalid cell state')
        call hhe_heat_cell_rates(press,rp,ra,pos,heat_rate,cool_rate)
        local_sum(1:5)=local_sum(1:5)+vol*[rp,ra,eng,pe,kin]
        if (pos<0.5d0*(xprobmin1+xprobmax1)) local_sum(6)=local_sum(6)+vol*ra
        local_sum(7:12)=local_sum(7:12)+vol*[mp+ma,temp,du,2.d0*temp*cos(0.5d0*wave_number*pos),heat_rate,cool_rate]
        if (hhe_wall=='fixed') then
          if (pos<xprobmin1+vol) local_sum(22)=test_wall_power(hhe_t_left,temp,rp,ra,vol)
          if (pos>xprobmax1-vol) local_sum(23)=test_wall_power(hhe_t_right,temp,rp,ra,vol)
        end if
        local_min=min(local_min,[rp,ra,temp,eint])
        local_max=max(local_max,[temp,abs(du),max(abs(up),abs(ua))])
        if (profile) then
          ls_t=temp
          rs_t=temp
          if (pos>xprobmin1+vol.or.periodB(1)) ls_t=hhe_state_temperature(ps(ig)%w(i^D-1,:))
          if (pos<xprobmax1-vol.or.periodB(1)) rs_t=hhe_state_temperature(ps(ig)%w(i^D+1,:))
          dtds=(rs_t-ls_t)/(2.d0*vol*case_length)
          if (.not.periodB(1).and.min(pos-xprobmin1,xprobmax1-pos)<vol) dtds=2.d0*dtds
          call hhe_k04_closure(temp,rho*case_density_unit,ra/rho,20.d0,dtds,kstar,keff,f_therm,q_t,q_w,ok)
          if (.not.ok) call mpistop('H-He energy diagnostic: K04 sample failure')
          write(out,'(es25.16e3,19(",",es25.16e3))') pos,vol,rp,ra,mp,ma,eng,pe,temp,up,ua,press,du,dtds, &
                                                     f_therm,sum(q_t),sum(q_w),keff,heat_rate,cool_rate
        end if
      {end do\}
    end do
    if (profile) close(out)

    call hhe_probe_budget(local_sum(13),local_sum(14),local_sum(15),local_sum(16),local_sum(17),local_sum(18), &
                          local_sum(20),local_sum(21))
    local_sum(19)=hhe_delta_work
    call MPI_REDUCE(local_sum,global_sum,size(local_sum),MPI_DOUBLE_PRECISION,MPI_SUM,0,icomm,ierr)
    call MPI_REDUCE(local_min,global_min,size(local_min),MPI_DOUBLE_PRECISION,MPI_MIN,0,icomm,ierr)
    call MPI_REDUCE(local_max,global_max,size(local_max),MPI_DOUBLE_PRECISION,MPI_MAX,0,icomm,ierr)
    call MPI_REDUCE(hhe_cap_count,count,1,MPI_INTEGER,MPI_SUM,0,icomm,ierr)
    call hhe_heat_budget(left_heat,right_heat,heating,cooling,floor_added)
    call hhe_sts_stats(sts_cycles,sts_stages,stage_min)
    if (mype/=0) return

    if (initial) then
      open(newunit=phase2_unit,file=trim(base_filename)//'_energy_state.csv',status='replace',action='write')
      write(phase2_unit,'(a)') 'it,time_s,previous_dt_s,min_dt_s,max_dt_s,mass_p,mass_a,energy,potential_energy,'// &
        'kinetic_energy,he_left_half,momentum,temperature_integral_K,w_integral_code,temperature_mode_K,'// &
        'heating_rate,cooling_rate,he_mid,he_relative_mid,mass_wall_left,mass_wall_right,he_wall_left,he_wall_right,'// &
        'extra_work,h_mid,h_relative_mid,wall_rate_left,wall_rate_right,'// &
        'rho_p_min,rho_a_min,T_min_K,eint_min,T_max_K,w_max_code,u_max_code,wall_heat_left,wall_heat_right,'// &
        'heating,cooling,radiation_limited,sts_min_K,cap_count,'// &
        'sts_cycles,sts_stages,profile'
    end if
    write(phase2_unit,'(i0,40(",",es25.16e3),4(",",i0))') iit,tv,previous_step,merge(0.d0,min_step,initial),max_step, &
      global_sum,global_min,global_max,left_heat,right_heat,heating,cooling,floor_added,stage_min, &
      count,sts_cycles,sts_stages,merge(1,0,profile)
    if (profile) flush(phase2_unit)
    if (final) close(phase2_unit)
  end subroutine record_energy_state

  subroutine record_state(iit,qt)
    integer, intent(in) :: iit
    double precision, intent(in) :: qt
    double precision :: local_sum(8), global_sum(8), local_max(3), global_max(3)
    double precision :: local_min(2), global_min(2)
    double precision :: rp, ra, mp, ma, dens, y, u, du, pos, vol
    integer :: n, igrid, i^D, unit, profile_unit, ierr, global_cap_count
    logical :: initial, profile
    character(len=16) :: suffix

    ! The restart path calls process before the integration loop as well.
    if (iit == diagnostic_iteration) return
    initial = diagnostic_iteration == -huge(1)
    diagnostic_iteration = iit
    profile = initial .or. abs(qt-time_max) < 1.d-12
    local_sum = 0.d0
    local_max = 0.d0
    local_min = huge(1.d0)

    if (profile) then
      write(suffix,'(i6.6,a,i6.6)') iit, '_', mype
      open(newunit=profile_unit,file=trim(base_filename)//'_profile_'//trim(suffix)//'.csv', &
           status='replace', action='write')
      write(profile_unit,'(a)') 'x,rho_p,rho_a,mom_p,mom_a'
    end if

    do n = 1, igridstail
      igrid = igrids(n)
      {do i^D=ixMlo^D,ixMhi^D\}
        pos = ps(igrid)%x(i^D,1)
        vol = ps(igrid)%dvolume(i^D)
        ra = ps(igrid)%w(i^D,rho_a_)
        if (hhe_two_ion) then
          rp = ps(igrid)%w(i^D,rho_p_)
          mp = ps(igrid)%w(i^D,mom_p_)
          ma = ps(igrid)%w(i^D,mom_a_)
          du = ma/ra - mp/rp
        else
          rp = ps(igrid)%w(i^D,rho_) - ra
          ma = ra*ps(igrid)%w(i^D,mom_)/(rp+ra)
          mp = ps(igrid)%w(i^D,mom_) - ma
          du = 0.d0
        end if
        dens = rp+ra
        y = ra/dens
        u = (mp+ma)/dens
        local_sum(1) = local_sum(1) + vol*dens
        local_sum(2) = local_sum(2) + vol*ra
        if (pos < 0.5d0) local_sum(3) = local_sum(3) + vol*ra
        local_sum(4) = local_sum(4) + vol*(mp+ma)
        local_sum(5) = local_sum(5) + 2.d0*vol*(y-abundance)*sin(wave_number*pos)
        local_sum(6) = local_sum(6) + 2.d0*vol*(y-abundance)*cos(wave_number*pos)
        local_sum(7) = local_sum(7) + vol*du
        local_sum(8) = local_sum(8) + vol*dens*dens
        local_max(1) = max(local_max(1),abs(y-abundance))
        local_max(2) = max(local_max(2),abs(u))
        local_max(3) = max(local_max(3),abs(du))
        local_min(1) = min(local_min(1),rp)
        local_min(2) = min(local_min(2),ra)
        if (profile) write(profile_unit,'(es25.16e3,4(",",es25.16e3))') pos, rp, ra, mp, ma
      {end do\}
    end do

    if (profile) close(profile_unit)
    call MPI_REDUCE(local_sum,global_sum,size(local_sum),MPI_DOUBLE_PRECISION,MPI_SUM,0,icomm,ierr)
    call MPI_REDUCE(local_max,global_max,size(local_max),MPI_DOUBLE_PRECISION,MPI_MAX,0,icomm,ierr)
    call MPI_REDUCE(local_min,global_min,size(local_min),MPI_DOUBLE_PRECISION,MPI_MIN,0,icomm,ierr)
    call MPI_REDUCE(hhe_cap_count,global_cap_count,1,MPI_INTEGER,MPI_SUM,0,icomm,ierr)
    if (mype /= 0) return

    if (initial) then
      open(newunit=unit,file=trim(base_filename)//'_state.csv',status='replace',action='write')
      write(unit,'(a)') 'it,time,mass,he,he_left,momentum,sin_y,cos_y,w_mean,rho2,y_error,u_max,w_max'// &
                       ',rho_p_min,rho_a_min,cap_count'
    else
      open(newunit=unit,file=trim(base_filename)//'_state.csv',status='old',position='append',action='write')
    end if
    write(unit,'(i0,14(",",es25.16e3),",",i0)') iit, qt, global_sum, global_max, global_min, global_cap_count
    close(unit)
  end subroutine record_state
end module mod_usr
