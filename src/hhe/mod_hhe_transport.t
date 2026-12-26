!> Local transport for a fully ionized, common-temperature H-He mixture.
!> Inputs and outputs are SI. Species arrays are ordered p, alpha, e.
module mod_hhe_transport
  use, intrinsic :: iso_fortran_env, only: real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  public :: hhe_coulomb_drag, hhe_pressure_drive, hhe_k04_closure

  integer, parameter :: p = 1, alpha = 2, e = 3, ns = 3
  real(real64), parameter :: k_b = 1.380649e-23_real64
  real(real64), parameter :: e_charge = 1.602176634e-19_real64
  real(real64), parameter :: eps_0 = 8.8541878128e-12_real64
  real(real64), parameter :: m_p = 1.67262192369e-27_real64
  real(real64), parameter :: m_e = 9.1093837015e-31_real64
  real(real64), parameter :: mass(ns) = [m_p, 4.0_real64*m_p, m_e]
  real(real64), parameter :: abs_charge(ns) = [1.0_real64, 2.0_real64, 1.0_real64]
  real(real64), parameter :: pi = acos(-1.0_real64)
  real(real64), parameter :: coulomb_prefactor = (4.0_real64/3.0_real64)*sqrt(2.0_real64*pi) &
    *(e_charge**2/(4.0_real64*pi*eps_0))**2
  ! Leave exponent headroom for products, quotients and the moment solve.
  ! This envelope is numerical, not a criterion for the validity of K04.
  integer, parameter :: input_exponent_limit = 120

contains

  !> Bare projected Coulomb drag K_star [kg m^-3 s^-1]. Y is the He mass fraction.
  pure subroutine hhe_coulomb_drag(temperature, rho, y, ln_lambda, k_star, ok)
    real(real64), intent(in) :: temperature, rho, y, ln_lambda
    real(real64), intent(out) :: k_star
    logical, intent(out) :: ok
    real(real64) :: species_rho(ns), delta_b(ns,ns), frequency(ns,ns), pair_k(ns,ns)

    k_star = 0.0_real64
    ok = valid_state(temperature, rho, y, ln_lambda)
    if (.not. ok) return
    call collision_data(temperature, rho, y, ln_lambda, species_rho, delta_b, frequency, pair_k)
    k_star = projected_drag(delta_b, pair_k)
    ok = valid_drag(y, k_star)
    if (.not. ok) k_star = 0.0_real64
  end subroutine hhe_coulomb_drag

  !> Project pressure gradients [Pa/m] onto alpha-proton drift [N/m^3].
  pure subroutine hhe_pressure_drive(y, dpds, f_pressure, ok)
    real(real64), intent(in) :: y, dpds(ns)
    real(real64), intent(out) :: f_pressure
    logical, intent(out) :: ok

    f_pressure = 0.0_real64
    ok = .false.
    if (.not. valid_abundance(y)) return
    if (.not. all(ieee_is_finite(dpds))) return
    if (any(exponent(dpds) > input_exponent_limit)) return

    ! -sum(b_i * dp_i/ds), using a cancellation-free electron weight.
    f_pressure = y*dpds(p) - (1.0_real64-y)*dpds(alpha) &
      + (y*(1.0_real64-y)/(2.0_real64-y))*dpds(e)
    ok = .true.
  end subroutine hhe_pressure_drive

  !> Solve steady K04 heat-flow moments at a common temperature.
  !> q = q_t + q_w*w [W/m^2], with w = u_alpha-u_p [m/s].
  !> The projected collision force is f_thermal - k_eff*w [N/m^3].
  !> k_eff already contains the drag correction from q_w. The caller adds
  !> pressure and other driving forces, with no second thermal drag term.
  !> At either pure-ion endpoint, relative drag and force are zero while
  !> the surviving ion and electrons still conduct heat.
  pure subroutine hhe_k04_closure(temperature, rho, y, ln_lambda, dtds, k_star, k_eff, f_thermal, q_t, q_w, ok)
    real(real64), intent(in) :: temperature, rho, y, ln_lambda, dtds
    real(real64), intent(out) :: k_star, k_eff, f_thermal, q_t(ns), q_w(ns)
    logical, intent(out) :: ok
    real(real64) :: species_rho(ns), delta_b(ns,ns), frequency(ns,ns), pair_k(ns,ns)
    real(real64) :: thermal_speed2(ns), matrix(ns,ns), rhs(ns,2), flow(ns,2), force(2)
    real(real64) :: a, b, b1, b4, central, pair_projection, bare_drag, effective_drag
    integer :: i, j
    logical :: solved

    k_star = 0.0_real64
    k_eff = 0.0_real64
    f_thermal = 0.0_real64
    q_t = 0.0_real64
    q_w = 0.0_real64
    ok = .false.
    if (.not. valid_state(temperature, rho, y, ln_lambda)) return
    if (.not. ieee_is_finite(dtds)) return
    if (exponent(dtds) > input_exponent_limit) return

    call collision_data(temperature, rho, y, ln_lambda, species_rho, delta_b, frequency, pair_k)
    bare_drag = projected_drag(delta_b, pair_k)
    if (.not. valid_drag(y, bare_drag)) return

    ! K04 (27)-(30) with the central-moment correction to C_i^q. Use q_i/rho_i
    ! as unknowns so that the system does not divide by trace abundances.
    ! Solve for the responses to a unit temperature gradient and unit drift.
    thermal_speed2 = k_b*temperature/mass
    matrix = 0.0_real64
    rhs = 0.0_real64
    do i = 1, ns
      if (species_rho(i) <= 0.0_real64) then
        matrix(i,i) = 1.0_real64
        cycle
      end if
      matrix(i,i) = (16.0_real64/35.0_real64)*frequency(i,i)
      rhs(i,1) = -2.5_real64*thermal_speed2(i)*(k_b/mass(i))
      do j = 1, ns
        if (j == i .or. species_rho(j) <= 0.0_real64) cycle
        a = mass(i)/(mass(i)+mass(j))
        b = mass(j)/(mass(i)+mass(j))
        b1 = 3.0_real64*a**3 - 0.5_real64*a*a*b - (2.0_real64/5.0_real64)*a*b*b &
          - (4.0_real64/35.0_real64)*b**3
        b4 = (6.0_real64/5.0_real64)*b**3 - (171.0_real64/70.0_real64)*b*b*a &
          - (3.0_real64/7.0_real64)*b*a*a
        central = 1.5_real64*b
        matrix(i,i) = matrix(i,i) + frequency(i,j)*(b1 + central*(1.0_real64-(5.0_real64/7.0_real64)*b))
        matrix(i,j) = -frequency(i,j)*(b4 + central*(1.0_real64-(5.0_real64/7.0_real64)*a))
        rhs(i,2) = rhs(i,2) + frequency(i,j)*central*thermal_speed2(i)*delta_b(i,j)
      end do
    end do
    call solve_moments(matrix, rhs, solved)
    if (.not. solved) return

    flow(:,1) = species_rho*rhs(:,1)
    flow(:,2) = species_rho*rhs(:,2)
    if (.not. all(ieee_is_finite(flow))) return
    if (sum(flow(:,1)) >= 0.0_real64) return

    ! Each pair contributes once. The equal and opposite thermal forces
    ! combine to (b_i-b_j)*R^T_ij, including the electron contribution.
    force = 0.0_real64
    do i = 1, ns-1
      do j = i+1, ns
        a = mass(i)/(mass(i)+mass(j))
        b = mass(j)/(mass(i)+mass(j))
        pair_projection = delta_b(i,j)*pair_k(i,j)*(3.0_real64/5.0_real64)*a*mass(j)/(k_b*temperature)
        force = force + pair_projection*((1.0_real64-(5.0_real64/7.0_real64)*b)*rhs(i,:) &
          - (1.0_real64-(5.0_real64/7.0_real64)*a)*rhs(j,:))
      end do
    end do
    effective_drag = bare_drag - force(2)
    if (.not. valid_drag(y, effective_drag)) return

    k_star = bare_drag
    k_eff = effective_drag
    f_thermal = force(1)*dtds
    q_t = flow(:,1)*dtds
    q_w = flow(:,2)
    ok = .true.
  end subroutine hhe_k04_closure

  pure logical function valid_abundance(y)
    real(real64), intent(in) :: y

    valid_abundance = ieee_is_finite(y)
    if (valid_abundance) valid_abundance = y >= 0.0_real64 .and. y <= 1.0_real64
  end function valid_abundance

  pure logical function valid_state(temperature, rho, y, ln_lambda)
    real(real64), intent(in) :: temperature, rho, y, ln_lambda
    real(real64) :: positive_inputs(3)

    positive_inputs = [temperature, rho, ln_lambda]
    valid_state = .false.
    if (.not. valid_abundance(y)) return
    if (.not. all(ieee_is_finite(positive_inputs))) return
    if (any(positive_inputs <= 0.0_real64)) return
    if (any(abs(exponent(positive_inputs)) > input_exponent_limit)) return
    valid_state = .true.
  end function valid_state

  pure logical function valid_drag(y, drag)
    real(real64), intent(in) :: y, drag

    valid_drag = ieee_is_finite(drag)
    if (.not. valid_drag) return
    if (y > 0.0_real64 .and. y < 1.0_real64) then
      valid_drag = drag > 0.0_real64
    else
      valid_drag = drag >= 0.0_real64
    end if
  end function valid_drag

  !> Compute each momentum-exchange pair once, using the symmetric
  !> K_ij = rho_i*nu_ij = rho_j*nu_ji. Include self collisions for q.
  pure subroutine collision_data(temperature, rho, y, ln_lambda, species_rho, delta_b, frequency, pair_k)
    real(real64), intent(in) :: temperature, rho, y, ln_lambda
    real(real64), intent(out) :: species_rho(ns), delta_b(ns,ns), frequency(ns,ns), pair_k(ns,ns)
    real(real64) :: number(ns), reduced_mass, rate, common, kt
    integer :: i, j

    species_rho(p) = rho*(1.0_real64-y)
    species_rho(alpha) = rho*y
    number(p) = species_rho(p)/mass(p)
    number(alpha) = species_rho(alpha)/mass(alpha)
    number(e) = number(p) + 2.0_real64*number(alpha)
    species_rho(e) = mass(e)*number(e)

    ! u_i-u_j = (b_i-b_j)*w under the zero-current constraint. Evaluate
    ! the small charge fractions without subtracting a nearly unit value.
    delta_b = 0.0_real64
    delta_b(p,alpha) = -1.0_real64
    delta_b(p,e) = -y/(2.0_real64-y)
    delta_b(alpha,e) = 2.0_real64*(1.0_real64-y)/(2.0_real64-y)
    delta_b = delta_b - transpose(delta_b)

    kt = k_b*temperature
    common = coulomb_prefactor*ln_lambda/(kt*sqrt(kt))
    do i = 1, ns
      do j = i, ns
        reduced_mass = mass(i)*(mass(j)/(mass(i)+mass(j)))
        rate = common*sqrt(reduced_mass)*(abs_charge(i)*abs_charge(j))**2
        frequency(i,j) = (rate/mass(i))*number(j)
        frequency(j,i) = (rate/mass(j))*number(i)
        pair_k(i,j) = (rate*number(i))*number(j)
        pair_k(j,i) = pair_k(i,j)
      end do
    end do
  end subroutine collision_data

  pure real(real64) function projected_drag(delta_b, pair_k) result(drag)
    real(real64), intent(in) :: delta_b(ns,ns), pair_k(ns,ns)

    drag = pair_k(p,alpha) + delta_b(p,e)**2*pair_k(p,e) + delta_b(alpha,e)**2*pair_k(alpha,e)
  end function projected_drag

  !> Row equilibration and partial pivoting for two right-hand sides.
  pure subroutine solve_moments(matrix, rhs, ok)
    real(real64), intent(inout) :: matrix(ns,ns), rhs(ns,2)
    logical, intent(out) :: ok
    real(real64) :: row_scale, factor, matrix_row(ns), rhs_row(2)
    integer :: i, k, pivot

    ok = .false.
    do i = 1, ns
      row_scale = maxval(abs(matrix(i,:)))
      if (row_scale <= 0.0_real64) return
      matrix(i,:) = matrix(i,:)/row_scale
      rhs(i,:) = rhs(i,:)/row_scale
    end do

    do k = 1, ns
      pivot = maxloc(abs(matrix(k:ns,k)), dim=1) + k - 1
      if (abs(matrix(pivot,k)) <= 64.0_real64*epsilon(1.0_real64)) return
      if (pivot /= k) then
        matrix_row = matrix(k,:)
        matrix(k,:) = matrix(pivot,:)
        matrix(pivot,:) = matrix_row
        rhs_row = rhs(k,:)
        rhs(k,:) = rhs(pivot,:)
        rhs(pivot,:) = rhs_row
      end if
      do i = k+1, ns
        factor = matrix(i,k)/matrix(k,k)
        matrix(i,k+1:ns) = matrix(i,k+1:ns) - factor*matrix(k,k+1:ns)
        rhs(i,:) = rhs(i,:) - factor*rhs(k,:)
      end do
    end do

    do k = ns, 1, -1
      rhs(k,:) = (rhs(k,:) - matmul(matrix(k,k+1:ns), rhs(k+1:ns,:)))/matrix(k,k)
    end do
    ok = all(ieee_is_finite(rhs))
  end subroutine solve_moments
end module mod_hhe_transport
