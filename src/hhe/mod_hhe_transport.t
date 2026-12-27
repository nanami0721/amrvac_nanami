!> Local transport for a fully ionized, one- or two-temperature H-He mixture.
!> Inputs and outputs are SI. Species arrays are ordered p, alpha, e.
module mod_hhe_transport
  use, intrinsic :: iso_fortran_env, only: real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  public :: hhe_coulomb_drag, hhe_pressure_drive, hhe_k04_closure

  public :: hhe_response, hhe_k04_2t, hhe_electron_work, hhe_exchange
  ! Columns correspond to (grad Ti,grad Te,w), with signs already included.
  type, public :: hhe_moments
    real(real64) :: mat(3,3), s(3), beta(3)
  end type hhe_moments
  public :: hhe_dynamic_rhs
  type hhe_response
    real(real64) :: flow(3,3), ft(2), kstar, keff, pair(3,3), force(3,3,3)
    real(real64) :: b(3), speed2(3), pressure(3), exchange
  end type hhe_response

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

  !> SI coefficients for finite positive abundances. K04 (14),(20)-(26).
  !> Assemble in q/rho and scale columns to q. Keep the 1T endpoint
  !> implementation separate as an independent common-temperature limit.
  pure subroutine hhe_k04_2t(ti,te,rho,y,ln_lambda,res,ok,kernel)
    type(hhe_moments), intent(out), optional :: kernel
    real(real64), intent(in) :: ti,te,rho,y,ln_lambda
    type(hhe_response), intent(out) :: res
    logical, intent(out) :: ok
    real(real64) :: den(ns),n(ns),temp(ns),nu(ns,ns),mat(ns,ns),rhs(ns,3),proj(3)
    real(real64) :: a,h,tr,x1,x2,z,mu,rate,coef,cen,db,e1,e4,drive,kt
    integer :: i,j
    logical :: solved

    ok=.false.
    if (.not.valid_state(ti,rho,y,ln_lambda).or..not.valid_state(te,rho,y,ln_lambda)) return
    if (y<=0.d0.or.y>=1.d0) return
    temp=[ti,ti,te]
    n(1:2)=rho*[1.d0-y,y]/mass(1:2)
    n(e)=n(p)+2.d0*n(alpha)
    den=mass*n
    res%b=[-y,1.d0-y,-y*(1.d0-y)/(2.d0-y)]
    res%speed2=k_b*temp/mass
    res%pressure=k_b*temp*n
    do i=1,ns
      do j=i,ns
        a=mass(i)/(mass(i)+mass(j))
        h=mass(j)/(mass(i)+mass(j))
        mu=mass(i)*h
        kt=k_b*(h*temp(i)+a*temp(j))
        rate=coulomb_prefactor*ln_lambda*sqrt(mu)*(abs_charge(i)*abs_charge(j))**2/(kt*sqrt(kt))
        res%pair(i,j)=rate*n(i)*n(j)
        res%pair(j,i)=res%pair(i,j)
        nu(i,j)=rate*n(j)/mass(i)
        nu(j,i)=rate*n(i)/mass(j)
      end do
    end do
    res%exchange=sum(3.d0*k_b*res%pair(e,1:2)/(mass(e)+mass(1:2)))
    mat=0.d0
    rhs=0.d0
    do i=1,ns
      mat(i,i)=16.d0*nu(i,i)/35.d0
      rhs(i,merge(2,1,i==e))=-2.5d0*res%speed2(i)*k_b/mass(i)
      do j=1,ns
        if (i==j) cycle
        a=mass(i)/(mass(i)+mass(j))
        h=mass(j)/(mass(i)+mass(j))
        tr=h*temp(i)+a*temp(j)
        x1=h*temp(i)/tr
        x2=a*temp(j)/tr
        z=a*temp(j)/temp(i)
        e1=-12.d0/35-18*x2/35-9*x2**2/14+4.5d0*x2**3+8*h/35+z*(24.d0/35+0.6d0*x2-9*x2**2/7)
        ! E4 + (3/2)X[1-5(1-X)/7]. Cancel the two low powers
        ! analytically, especially important for the ion <- electron entry.
        e4=x1*(4.5d0*x1**2-h*(18.d0/35.d0+9*x1/7))
        cen=1.5d0*x1
        mat(i,i)=mat(i,i)+nu(i,j)*(e1+cen*(1.d0-5*x1/7))
        mat(i,j)=-nu(i,j)*e4
        drive=-3*h*(1.d0-1.5d0*temp(i)/tr)*res%speed2(i)
        rhs(i,3)=rhs(i,3)+nu(i,j)*drive*(res%b(i)-res%b(j))
      end do
    end do
    ! Switch to physical fluxes before pivoting. This removes the large
    ! q_e/rho_e to q_alpha/rho_alpha dynamic range of cross responses.
    do j=1,ns
      mat(:,j)=mat(:,j)/den(j)
    end do
    if (present(kernel)) then
      do i=1,ns
        kernel%mat(i,:)=mat(i,:)*den(i)
      end do
      kernel%s=rhs(:,3)*den
      kernel%beta= -sum(rhs(:,1:2),dim=2)*den
      ok=all(ieee_is_finite(kernel%mat)).and.all(ieee_is_finite(kernel%s)).and. &
          all(ieee_is_finite(kernel%beta)).and.kernel%mat(3,3)>0.d0
      return
    end if
    call solve_moments(mat,rhs,solved)
    if (.not.solved) return
    res%flow=rhs
    do j=1,ns
      rhs(j,:)=res%flow(j,:)/den(j)
    end do
    res%force=0.d0
    res%kstar=0.d0
    proj=0.d0
    do i=1,ns-1
      do j=i+1,ns
        db=res%b(i)-res%b(j)
        coef=1.d0/(res%speed2(i)+res%speed2(j))
        x1=coef*res%speed2(i)
        x2=coef*res%speed2(j)
        res%force(i,j,:)=res%pair(i,j)*0.6d0*coef*((1.d0-5*x1/7)*rhs(i,:)-(1.d0-5*x2/7)*rhs(j,:))
        res%force(i,j,3)=res%force(i,j,3)-res%pair(i,j)*db
        res%force(j,i,:)=-res%force(i,j,:)
        proj=proj+db*res%force(i,j,:)
        res%kstar=res%kstar+db**2*res%pair(i,j)
      end do
    end do
    res%keff=-proj(3)
    res%ft=proj(1:2)
    ok=valid_drag(y,res%keff).and.all(ieee_is_finite(res%flow)).and.all(ieee_is_finite(res%ft))
  end subroutine hhe_k04_2t

  ! Actual local central moments in SI. No steady response or effective drag.
  pure subroutine hhe_dynamic_rhs(res,kernel,grad,w,q,ion_only,dq,force,power)
    type(hhe_response), intent(in) :: res
    type(hhe_moments), intent(in) :: kernel
    real(real64), intent(in) :: grad(2),w
    real(real64), intent(inout) :: q(3)
    logical, intent(in) :: ion_only
    real(real64), intent(out) :: dq(3),force,power
    real(real64) :: v(3),df,x,y,du,r,h,cs,ct,cross
    integer :: i,j
    dq=kernel%s*w-kernel%beta*[grad(1),grad(1),grad(2)]
    if (ion_only) q(3)=(dq(3)-dot_product(kernel%mat(3,1:2),q(1:2)))/kernel%mat(3,3)
    dq=dq-matmul(kernel%mat,q)
    force=0.d0
    power=0.d0
    v=q/res%pressure
    do i=2,3
      do j=1,i-1
        df=res%b(i)-res%b(j)
        du=df*w
        x=res%speed2(i)/(res%speed2(i)+res%speed2(j))
        y=res%speed2(j)/(res%speed2(i)+res%speed2(j))
        r=-du+0.6d0*((1-5*x/7)*x*v(i)-(1-5*y/7)*y*v(j))
        force=force+res%pair(i,j)*df*r
        if (i/=e) cycle
        ! Degree-two kinetic electron work. Thermal exchange added separately.
        h=mass(j)/(mass(i)+mass(j))
        cs=3*x*(35*x**2-10*h*x-60*x+14*h+21)/35
        ct=3*y*(35*x**2-10*h*x-4*h)/35
        cross=27*x*x*y*y*(5+h-11*x)/35
        power=power+res%pair(i,j)*(-h*du*r+1.5d0*(x-h)*du**2+ &
              du*(cs*v(i)+ct*v(j))+cross*v(i)*v(j))
      end do
    end do
  end subroutine hhe_dynamic_rhs

  !> SI electron-ion thermal exchange per K, for nonlinear relaxation only.
  pure real(real64) function hhe_exchange(ti,te,np,na,ln_lambda) result(exchange)
    real(real64), intent(in) :: ti,te,np,na,ln_lambda
    real(real64) :: n(2),s,kt
    integer :: j
    n=[np,na]
    exchange=0.d0
    do j=1,2
      s=mass(e)+mass(j)
      kt=k_b*(mass(j)*te+mass(e)*ti)/s
      exchange=exchange+3*k_b*coulomb_prefactor*ln_lambda*(np+2*na)*n(j)*abs_charge(j)**2 &
           *sqrt(mass(e)*mass(j)/s)/(s*kt*sqrt(kt))
    end do
  end function hhe_exchange

  !> Electron share, excluding the zeroth order temperature exchange.
  !> Hunana (2025) C6,C28 with the K04 (5) VDF expanded through degree
  !> two in drift and heat flux. Time average each quadratic with Var(w).
  pure subroutine hhe_electron_work(res,grad,wm,varw,mode,qe,total)
    type(hhe_response), intent(in) :: res
    real(real64), intent(in) :: grad(2),wm,varw
    character(len=*), intent(in) :: mode
    real(real64), intent(out) :: qe,total
    real(real64), parameter :: coeff(4)=[-3.d0,15.d0,-105.d0,945.d0]
    real(real64) :: a,h,x,y,beta,ls(2),lt(2),db,avg(3),qw(3),dq1,dq2,qq,d2,cross
    integer :: j,l,k

    total=res%keff*(wm**2+varw)-dot_product(res%ft,grad)*wm
    qe=0.d0
    if (mode=='ions') return
    if (mode=='capacity') then
      qe=total*(res%pressure(e)/res%speed2(e)/m_e)/sum(res%pressure/res%speed2/mass)
      return
    end if
    avg=matmul(res%flow,[grad,wm])/res%pressure
    qw=res%flow(:,3)/res%pressure
    do j=1,2
      a=m_e/(m_e+mass(j))
      h=mass(j)/(m_e+mass(j))
      db=res%b(e)-res%b(j)
      qe=qe-h*db*(wm*dot_product(res%force(e,j,:),[grad,wm])+varw*res%force(e,j,3))
      if (mode=='mass') cycle
      x=res%speed2(e)/(res%speed2(e)+res%speed2(j))
      y=res%speed2(j)/(res%speed2(e)+res%speed2(j))
      beta=a*x-h*y
      ls=[x/5,x*x/35]
      lt=[y/5,y*y/35]
      d2=db**2*(wm*wm+varw)
      dq1=db*(wm*avg(e)+varw*qw(e))
      dq2=db*(wm*avg(j)+varw*qw(j))
      qq=avg(e)*avg(j)+varw*qw(e)*qw(j)
      cross=1.5d0*beta*d2
      do l=1,2
        cross=cross-coeff(l)*(ls(l)*dq1*((2*l+1)*a-(2*l+3)*beta)+lt(l)*dq2*((2*l+1)*h+(2*l+3)*beta))
        do k=1,2
          cross=cross-qq*ls(l)*lt(k)*coeff(l+k)*((2*(l+k)+3)*beta-a*(2*l+1)+h*(2*k+1))
        end do
      end do
      qe=qe+res%pair(e,j)*cross
    end do
  end subroutine hhe_electron_work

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

  !> Row equilibration and partial pivoting for multiple right-hand sides.
  pure subroutine solve_moments(matrix, rhs, ok)
    real(real64), intent(inout) :: matrix(ns,ns), rhs(:,:)
    logical, intent(out) :: ok
    real(real64) :: row_scale, factor, matrix_row(ns), rhs_row(size(rhs,2))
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
