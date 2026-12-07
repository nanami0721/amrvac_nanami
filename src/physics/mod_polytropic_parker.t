! A transonic polytropic Parker solution. Radii and plasma states are in
! code units; the Bernoulli equation uses the supplied SI constants.
module mod_polytropic_parker
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_comm_lib, only: mpistop
  implicit none
  private
  public :: polytropic_parker

  type polytropic_parker
    private
    double precision :: gamma, radius, density, temperature, thermal_speed2, velocity_unit
    double precision :: h, u0, critical_radius, reference_speed
  contains
    procedure :: initialize
    procedure :: state_at
    procedure :: reference_state
    procedure, private :: speed
  end type

contains

  recursive subroutine initialize(self,gamma,radius,density,temperature,temperature_unit,velocity_unit,radius_m,gm,gas_r)
    class(polytropic_parker),intent(out) :: self
    double precision,intent(in) :: gamma,radius,density,temperature,temperature_unit,velocity_unit,radius_m,gm,gas_r
    double precision :: mu,e,lo,hi,x,f,coef
    integer :: i

    if(.not.all(ieee_is_finite([gamma,radius,density,temperature,temperature_unit,velocity_unit,radius_m,gm,gas_r]))) &
      call mpistop('Parker reference parameters must be finite')
    if(gamma<=1.d0.or.gamma>=5.d0/3.d0) call mpistop('Polytropic Parker requires 1 < EOS gamma < 5/3')
    if(min(radius,density,temperature,temperature_unit,velocity_unit,radius_m,gm,gas_r)<=0.d0) &
      call mpistop('Parker reference parameters must be positive')

    self%gamma=gamma
    self%radius=radius
    self%density=density
    self%temperature=temperature/temperature_unit
    self%thermal_speed2=2*gas_r*temperature
    self%velocity_unit=velocity_unit
    self%h=gm/(radius_m*gas_r*temperature)
    mu=5.d0-3.d0*gamma
    e=(gamma-1.d0)/mu
    if(gamma/(gamma-1.d0)<=self%h.or.e>=1.d0) &
      call mpistop('Parker parameters do not admit the accelerating transonic branch')
    coef=(4/self%h)**(4*e)*(gamma/2)**(2/mu)
    lo=0.d0
    hi=2.d0
    ! The smaller positive zero sets the subsonic velocity normalization.
    ! Keep the historical bracket when it contains that zero.
    if(normalization_residual(hi,gamma,self%h,coef,e)>=0.d0) hi=coef**(1.d0/(1.d0-e))
    if(.not.ieee_is_finite(hi).or.normalization_residual(hi,gamma,self%h,coef,e)>=0.d0) &
      call mpistop('Parker parameters do not bracket the subsonic normalization')
    do i=1,64
      x=(lo+hi)/2
      f=normalization_residual(x,gamma,self%h,coef,e)
      if(f>0.d0)then
        lo=x
      else
        hi=x
      end if
    end do
    self%u0=sqrt((lo+hi)/2)
    self%critical_radius=(self%h/4)**((gamma+1)/mu)*(2/(gamma*self%u0**(gamma-1)))**(2/mu)
    self%reference_speed=self%speed(radius)
  end subroutine

  pure recursive double precision function normalization_residual(x,gamma,h,coef,e) result(value)
    double precision,intent(in) :: x,gamma,h,coef,e
    value=x+gamma/(gamma-1)-h-coef*x**e/e
  end function

  recursive double precision function speed(self,r) result(v)
    class(polytropic_parker),intent(in) :: self
    double precision,intent(in) :: r
    double precision :: lo,hi,x,fval,amin,coef,gamma
    integer :: i
    if(.not.ieee_is_finite(r).or.r<=0.d0) call mpistop('Parker radius must be finite and positive')
    gamma=self%gamma
    coef=gamma/(gamma-1)*(self%u0/r**2)**(gamma-1)
    amin=(coef*(gamma-1)/2)**(2/(gamma+1))
    if(r<self%critical_radius)then
      lo=1.d-14
      hi=amin
    else
      lo=amin
      hi=max(100.d0,2*amin)
      do while(wind_residual(self,r,hi,coef)<0.d0)
        hi=2*hi
      end do
    end if
    do i=1,55
      x=(lo+hi)/2
      fval=wind_residual(self,r,x,coef)
      if((r<self%critical_radius).eqv.(fval>0.d0))then
        lo=x
      else
        hi=x
      end if
    end do
    ! The simulation speed unit is in cm/s.
    v=sqrt(self%thermal_speed2*(lo+hi)/2)*100/self%velocity_unit
  end function

  pure recursive double precision function wind_residual(self,r,x,coef) result(value)
    class(polytropic_parker),intent(in) :: self
    double precision,intent(in) :: r,x,coef
    double precision :: gamma
    gamma=self%gamma
    value=x+coef*x**((1-gamma)/2)-self%h/r-(self%u0**2+gamma/(gamma-1)-self%h)
  end function

  subroutine state_at(self,r,v,rho,p)
    class(polytropic_parker),intent(in) :: self
    double precision,intent(in) :: r
    double precision,intent(out) :: v,rho,p
    v=self%speed(r)
    rho=self%density*self%reference_speed*self%radius**2/(r*r*v)
    p=self%density*self%temperature*(rho/self%density)**self%gamma
  end subroutine

  subroutine reference_state(self,v,rho,p)
    class(polytropic_parker),intent(in) :: self
    double precision,intent(out) :: v,rho,p
    v=self%reference_speed
    rho=self%density
    p=self%density*self%temperature
  end subroutine
end module
