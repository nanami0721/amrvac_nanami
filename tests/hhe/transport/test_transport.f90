program test_transport
  use, intrinsic :: iso_fortran_env, only: real64, error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
  use mod_hhe_transport, only: hhe_coulomb_drag, hhe_pressure_drive, hhe_k04_closure
  implicit none

  real(real64), parameter :: mp = 1.67262192369e-27_real64, me = 9.1093837015e-31_real64
  real(real64), parameter :: kb = 1.380649e-23_real64, elem = 1.602176634e-19_real64
  real(real64), parameter :: eps = 8.8541878128e-12_real64, pi = acos(-1.0_real64)
  real(real64), parameter :: temperature = 1.0e6_real64, coulomb_log = 20.0_real64, gravity = 274.0_real64
  real(real64), parameter :: number_ratio = 0.08_real64, np = 1.0e15_real64, na = number_ratio*np
  real(real64), parameter :: ne = np+2.0_real64*na, rho = mp*(np+4.0_real64*na)
  real(real64), parameter :: y = 4.0_real64*mp*na/rho
  real(real64), parameter :: relative_tolerance = 1.0e-12_real64

  call test_pressure()
  call test_drag()
  call test_pure_limits()
  call test_mixed_heat_flow()
  call test_validity()
  print '(a)', 'H-He transport checks passed.'

contains

  subroutine test_pressure()
    real(real64) :: dpds(3), electric_force, drive, exact_drive
    logical :: ok

    call check_close('He mass fraction', y, 0.2424242424242424_real64, relative_tolerance)
    call check_close('electron fraction', ne/np, 1.16_real64, relative_tolerance)
    call check_close('mixture pressure', (np+na+ne)*kb*temperature, 0.0309265376_real64, relative_tolerance)

    ! Analytic neutral, finite-abundance electrostatic equilibrium.
    electric_force = mp*gravity*(1.0_real64+8.0_real64*number_ratio)/(2.0_real64+6.0_real64*number_ratio)
    dpds = [np*(-mp*gravity+electric_force), na*(-4.0_real64*mp*gravity+2.0_real64*electric_force), &
      -ne*electric_force]
    call check_close('hydrostatic total pressure gradient', sum(dpds), -rho*gravity, relative_tolerance)
    call hhe_pressure_drive(y, dpds, drive, ok)
    call require(ok .and. abs(drive) < 1.0e-25_real64, 'zero projected force in finite-abundance equilibrium')

    ! The same hydrostatic total pressure with uniform composition drives sedimentation.
    dpds = -rho*gravity*[np, na, ne]/(np+na+ne)
    exact_drive = -rho*gravity*(y-3.0_real64*number_ratio/(2.0_real64+3.0_real64*number_ratio))
    call hhe_pressure_drive(y, dpds, drive, ok)
    call require(ok, 'uniform-composition projection accepted')
    call check_close('uniform-composition pressure drive', drive, exact_drive, relative_tolerance)
    call check_close('sedimentation pressure drive', drive, -8.184e-11_real64, 2.0e-4_real64)
  end subroutine test_pressure

  subroutine test_drag()
    real(real64) :: drag, expected, scaled, fraction
    logical :: ok

    fraction = 2.0_real64*na/ne
    expected = pair_drag(np,na,mp,4.0_real64*mp,2.0_real64) + fraction**2*pair_drag(np,ne,mp,me,1.0_real64) &
      + (1.0_real64-fraction)**2*pair_drag(na,ne,4.0_real64*mp,me,2.0_real64)
    call hhe_coulomb_drag(temperature, rho, y, coulomb_log, drag, ok)
    call require(ok .and. drag > 0.0_real64, 'bare drag is positive')
    call check_close('bare drag analytic pair projection', drag, expected, relative_tolerance)

    call hhe_coulomb_drag(4.0_real64*temperature, 2.0_real64*rho, y, 2.0_real64*coulomb_log, scaled, ok)
    call require(ok, 'scaled bare drag accepted')
    call check_close('bare drag density, temperature and Coulomb logarithm scaling', scaled, drag, relative_tolerance)
  end subroutine test_drag

  subroutine test_pure_limits()
    real(real64) :: k_star, k_eff, force, q_t(3), q_w(3), kappa(3), drag
    real(real64), parameter :: gradient = 0.03_real64
    logical :: ok

    call hhe_k04_closure(temperature, mp*np, 0.0_real64, coulomb_log, gradient, k_star, k_eff, force, q_t, q_w, ok)
    call require(ok, 'pure hydrogen closure accepted')
    call require(max(abs(k_star),abs(k_eff),abs(force),maxval(abs(q_w))) <= 0.0_real64, 'pure H has no relative drift')
    call hhe_coulomb_drag(temperature, mp*np, 0.0_real64, coulomb_log, drag, ok)
    call require(ok .and. abs(drag) <= 0.0_real64, 'pure H bare drag is zero')
    call require(abs(q_t(2)) <= 0.0_real64, 'absent helium carries no heat')
    kappa = -q_t*coulomb_log/(temperature**2.5_real64*gradient)
    call check_close('K04 pure H proton conductivity', kappa(1), 8.56e-12_real64, 1.0e-2_real64)
    call check_close('K04 pure H electron conductivity', kappa(3), 2.27e-10_real64, 1.0e-2_real64)
    print '(a,2es14.5)', 'Pure H conductivity prefactors (p, e): ', kappa(1), kappa(3)

    call hhe_k04_closure(temperature, rho, 1.0_real64, coulomb_log, gradient, k_star, k_eff, force, q_t, q_w, ok)
    call require(ok, 'pure helium closure accepted')
    call require(max(abs(k_star),abs(k_eff),abs(force),maxval(abs(q_w))) <= 0.0_real64, 'pure He has no relative drift')
    call hhe_coulomb_drag(temperature, rho, 1.0_real64, coulomb_log, drag, ok)
    call require(ok .and. abs(drag) <= 0.0_real64, 'pure He bare drag is zero')
    call require(abs(q_t(1)) <= 0.0_real64 .and. q_t(2) < 0.0_real64 .and. q_t(3) < 0.0_real64, 'pure He heat flux')
  end subroutine test_pure_limits

  subroutine test_mixed_heat_flow()
    real(real64), parameter :: gradient = 0.03_real64
    real(real64) :: k_star, k_eff, force, q_t(3), q_w(3), q_expected(3), thermal_slope, reversed_q_t(3), reversed_q_w(3)
    real(real64) :: k_star2, k_eff2, force2, pressure, w_cold, w_hot, zero_gradient
    logical :: ok

    call hhe_k04_closure(temperature, rho, y, coulomb_log, gradient, k_star, k_eff, force, q_t, q_w, ok)
    call require(ok .and. k_eff > 0.0_real64 .and. k_eff < k_star, 'mixed state effective drag')
    q_expected = [-326.2_real64, -2.107_real64, -10571.0_real64]
    call require(all(abs(q_t/gradient-q_expected) < 1.0e-3_real64*abs(q_expected)), 'K04 mixed unit-gradient heat fluxes')
    call check_close('K04 mixed effective drag', k_eff, 7.137e-13_real64, 2.0e-4_real64)
    thermal_slope = force/gradient
    call check_close('K04 mixed thermal force slope', thermal_slope, 4.985e-9_real64, 2.0e-4_real64)
    call check_close('thermal projection from q_t', force, projected_heat_force(q_t), relative_tolerance)
    call check_close('thermal drag correction from q_w', k_star-k_eff, projected_heat_force(q_w), relative_tolerance)

    call hhe_k04_closure(temperature, rho, y, coulomb_log, -gradient, k_star2, k_eff2, force2, &
      reversed_q_t, reversed_q_w, ok)
    call require(ok, 'negative temperature gradient accepted')
    call check_close('thermal force reverses with temperature gradient', force2, -force, relative_tolerance)
    call require(all(abs(reversed_q_t+q_t) <= 0.0_real64), 'heat flow reverses with temperature gradient')
    call require(all(abs(reversed_q_w-q_w) <= 0.0_real64), 'temperature gradient does not change drift response')

    call hhe_k04_closure(temperature, rho, y, coulomb_log, 0.0_real64, k_star2, k_eff2, force2, &
      reversed_q_t, reversed_q_w, ok)
    call require(ok, 'zero temperature gradient accepted')
    call require(max(abs(force2),maxval(abs(reversed_q_t))) <= 0.0_real64, 'zero gradient thermal drive')
    call require(maxval(abs(reversed_q_w)) > 0.0_real64, 'zero gradient still has heat flow due to drift')
    call check_close('effective drag at zero gradient', k_eff2, k_eff, relative_tolerance)

    pressure = -rho*gravity*(y-3.0_real64*number_ratio/(2.0_real64+3.0_real64*number_ratio))
    w_cold = pressure/k_eff2
    w_hot = (pressure+force)/k_eff
    zero_gradient = -pressure/thermal_slope
    call check_close('K04 sedimentation speed', w_cold, -114.7_real64, 1.0e-3_real64)
    call check_close('K04 thermal reversal speed', w_hot, 94.9_real64, 1.0e-3_real64)
    call check_close('K04 gradient at reversal', zero_gradient, 0.0164_real64, 2.0e-3_real64)
    print '(a,2es14.5)', 'Mixed K_star and K_eff: ', k_star, k_eff
    print '(a,3es14.5)', 'Mixed drift at G=0, at G=0.03, and gradient at reversal: ', w_cold, w_hot, zero_gradient
  end subroutine test_mixed_heat_flow

  subroutine test_validity()
    real(real64), parameter :: abundances(5) = [1.0e-14_real64, 1.0e-9_real64, 0.08_real64, &
      0.5_real64, 1.0_real64-1.0e-14_real64]
    real(real64) :: k_star, k_eff, force, q_t(3), q_w(3), bad_gradient
    integer :: i
    logical :: ok

    do i = 1, size(abundances)
      call hhe_k04_closure(temperature, rho, abundances(i), coulomb_log, 0.03_real64, k_star, k_eff, force, q_t, q_w, ok)
      call require(ok .and. k_star > 0.0_real64 .and. k_eff > 0.0_real64, 'positive trace-to-rich drag')
      call require(all(ieee_is_finite(q_t)) .and. all(ieee_is_finite(q_w)), 'finite trace-to-rich heat flow')
      call require(sum(q_t) < 0.0_real64, 'heat flux conducts down the temperature gradient')
    end do

    call hhe_coulomb_drag(0.0_real64, rho, y, coulomb_log, k_eff, ok)
    call require(.not. ok .and. abs(k_eff) <= 0.0_real64, 'zero temperature rejected')
    call hhe_coulomb_drag(temperature, -rho, y, coulomb_log, k_eff, ok)
    call require(.not. ok, 'negative density rejected')
    call hhe_coulomb_drag(temperature, rho, y, 0.0_real64, k_eff, ok)
    call require(.not. ok, 'zero Coulomb logarithm rejected')
    call hhe_coulomb_drag(huge(temperature), rho, y, coulomb_log, k_eff, ok)
    call require(.not. ok, 'out-of-range finite temperature rejected before overflow')
    call hhe_pressure_drive(1.01_real64, [1.0_real64, 1.0_real64, 1.0_real64], force, ok)
    call require(.not. ok, 'out-of-range abundance rejected')
    bad_gradient = ieee_value(temperature, ieee_quiet_nan)
    call hhe_pressure_drive(y, [bad_gradient, 1.0_real64, 1.0_real64], force, ok)
    call require(.not. ok, 'nonfinite pressure gradient rejected')
    bad_gradient = ieee_value(temperature, ieee_positive_inf)
    call hhe_k04_closure(temperature, rho, y, coulomb_log, bad_gradient, k_star, k_eff, force, q_t, q_w, ok)
    call require(.not. ok .and. max(abs(k_star),abs(k_eff),abs(force),maxval(abs(q_t)),maxval(abs(q_w))) &
      <= 0.0_real64, 'infinite temperature gradient rejected with zero outputs')
  end subroutine test_validity

  real(real64) function pair_drag(ni, nj, mi, mj, charge_product) result(k)
    real(real64), intent(in) :: ni, nj, mi, mj, charge_product
    real(real64) :: reduced_mass, thermal_speed, collision_length

    reduced_mass = 1.0_real64/(1.0_real64/mi+1.0_real64/mj)
    thermal_speed = sqrt(kb*temperature/reduced_mass)
    collision_length = charge_product*elem*elem/(4.0_real64*pi*eps*kb*temperature)
    k = reduced_mass*ni*nj*(4.0_real64*sqrt(2.0_real64*pi)/3.0_real64) &
      *thermal_speed*collision_length**2*coulomb_log
  end function pair_drag

  real(real64) function projected_heat_force(q) result(projected)
    real(real64), intent(in) :: q(3)
    real(real64), parameter :: number(3) = [np, na, ne], mass(3) = [mp, 4.0_real64*mp, me]
    real(real64), parameter :: weight(3) = [-y, 1.0_real64-y, 2.0_real64*na/ne-y]
    real(real64), parameter :: charge(3) = [1.0_real64, 2.0_real64, 1.0_real64]
    real(real64) :: reduced_mass, ratio, coefficient, local_force(3), exchange
    integer :: i, j

    local_force = 0.0_real64
    do i = 1, 2
      do j = i+1, 3
        reduced_mass = 1.0_real64/(1.0_real64/mass(i)+1.0_real64/mass(j))
        ratio = mass(i)/(mass(i)+mass(j))
        coefficient = pair_drag(number(i),number(j),mass(i),mass(j),charge(i)*charge(j)) &
          *3.0_real64*reduced_mass/(5.0_real64*kb*temperature)
        exchange = coefficient*((2.0_real64+5.0_real64*ratio)*q(i)/(7.0_real64*mass(i)*number(i)) &
          - (7.0_real64-5.0_real64*ratio)*q(j)/(7.0_real64*mass(j)*number(j)))
        local_force(i) = local_force(i)+exchange
        local_force(j) = local_force(j)-exchange
      end do
    end do
    call require(abs(sum(local_force)) <= relative_tolerance*maxval(abs(local_force)), 'pair thermal momentum conservation')
    projected = dot_product(weight,local_force)
  end function projected_heat_force

  subroutine check_close(label, actual, expected, tolerance)
    character(len=*), intent(in) :: label
    real(real64), intent(in) :: actual, expected, tolerance

    call require(ieee_is_finite(actual), label//' is finite')
    if (abs(actual-expected) > tolerance*abs(expected)) then
      write(error_unit,'(a,2es22.13)') label//': actual, expected ', actual, expected
      error stop 1
    end if
  end subroutine check_close

  subroutine require(condition, label)
    logical, intent(in) :: condition
    character(len=*), intent(in) :: label

    if (.not. condition) then
      write(error_unit,'(a)') 'FAIL: '//label
      error stop 1
    end if
  end subroutine require
end program test_transport
