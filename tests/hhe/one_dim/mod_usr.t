! Fixed-grid initial states and independent cell-mass diagnostics for H-He.
module mod_usr
  use mod_hhe, only: hhe_activate, hhe_two_ion, hhe_thermodynamics, hhe_cap_count, &
                     rho_, mom_, rho_p_, mom_p_, rho_a_, mom_a_
  use mod_physics, only: phys_to_conserved, phys_to_primitive, phys_get_pthermal, phys_get_cmax, &
                         phys_energy, phys_total_energy
  use mod_geometry, only: set_coordinate_system
  use mod_comm_lib, only: mpistop
  use mod_usr_methods, only: usr_init_one_grid, usr_process_global, usr_before_main_loop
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
  integer :: diagnostic_iteration = -huge(1)

contains

  subroutine usr_init()
    integer :: n, unit, ios
    namelist /hhe_case/ problem, abundance, bulk_speed, density_amp, velocity_amp, tracer_amp, &
                        drift, potential, temp_contrast, case_density_unit, case_temperature

    do n = 1, size(par_files)
      open(newunit=unit, file=trim(par_files(n)), status='old', action='read')
      read(unit, nml=hhe_case, iostat=ios)
      close(unit)
      if (ios > 0) call mpistop('Invalid hhe_case namelist')
    end do

    call set_coordinate_system('Cartesian')
    call hhe_activate()
    usr_init_one_grid => initial_conditions
    usr_process_global => record_state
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
    double precision :: pos, rp, ra, dens, y, u, du, cs_factor
    integer :: i^D

    {do i^D=ixmin^D,ixmax^D\}
      pos = x(i^D,1)
      dens = 1.d0
      y = abundance
      u = bulk_speed
      du = drift
      select case (problem)
      case ('compression')
        dens = 1.d0 + density_amp*cos(wave_number*pos)
        u = bulk_speed + velocity_amp*sin(wave_number*pos)
      case ('sine')
        y = abundance + tracer_amp*sin(wave_number*pos)
      case ('homogeneous')
        continue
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
