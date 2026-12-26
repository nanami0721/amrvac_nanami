!> Common-temperature thermal transport for the 1D fixed-grid H-He model.
module mod_hhe_heat
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_comm_lib, only: mpistop
  use mod_global_parameters
  use mod_hhe_transport, only: hhe_k04_closure
  use mod_physics, only: phys_refresh_after_sts
  use mod_radloss_tables, only: n_Dere, t_Dere, l_Dere_corona
  use mod_supertimestepping, only: sts_init, add_sts_method, set_error_handling_to_head, sts_app_id, &
      sourcetype_sts_prior, sourcetype_sts_after, sourcetype_sts_split
  implicit none
  private

  {^IFONED
  public :: hhe_heat_activate, hhe_heat_check_params, hhe_heat_set_reference
  public :: hhe_heat_face, hhe_heat_get_dt, hhe_heat_record_explicit
  public :: hhe_heat_check_explicit_step
  public :: hhe_heat_source, hhe_heat_cell_rates, hhe_heat_budget, hhe_dere_loss, hhe_sts_stats

  character(len=24), public, protected :: hhe_conduction='off', hhe_wall='adiabatic', hhe_heating='off'
  double precision, public, protected :: hhe_t_left=0.d0, hhe_t_right=0.d0, hhe_heating_rate=0.d0
  logical, public, protected :: hhe_cooling=.false.
  double precision, parameter :: boltzmann=1.380649d-23, explicit_safety=0.8d0
  double precision :: coulomb_log, cell_width
  double precision :: wall_heat(2)=0.d0, heat_added=0.d0, rad_removed=0.d0, rad_limited=0.d0
  integer :: energy_index, rp_index, mp_index, ra_index, ma_index
  integer :: stages_checked=0
  double precision :: lowest_stage_temperature=bigdouble

  type wall_stage
    double precision :: power, step, initial, previous, current
  end type wall_stage
  type(wall_stage) :: stage_wall(2)

  abstract interface
    subroutine reference_density(x,rhop,rhoa)
      double precision, intent(in) :: x
      double precision, intent(out) :: rhop,rhoa
    end subroutine reference_density

    pure double precision function reference_temperature(x)
      double precision, intent(in) :: x
    end function reference_temperature
  end interface

  procedure(reference_density), pointer :: get_reference_density=>null()
  procedure(reference_temperature), pointer :: get_reference_temperature=>null()
  }

contains

  {^IFONED
  subroutine hhe_heat_activate(e_index,rhop_index,mp_in,rhoa_index,ma_in,ln_lambda)
    integer, intent(in) :: e_index,rhop_index,mp_in,rhoa_index,ma_in
    double precision, intent(in) :: ln_lambda
    integer :: j,ierr
    namelist /hhe_heat_list/ hhe_conduction,hhe_wall,hhe_t_left,hhe_t_right, &
        hhe_cooling,hhe_heating,hhe_heating_rate

    energy_index=e_index
    rp_index=rhop_index
    mp_index=mp_in
    ra_index=rhoa_index
    ma_index=ma_in
    coulomb_log=ln_lambda
    do j=1,size(par_files)
      open(unitpar,file=trim(par_files(j)),status='old',action='read',iostat=ierr)
      if (ierr/=0) call mpistop('HHe heat cannot open '//trim(par_files(j)))
      read(unitpar,nml=hhe_heat_list,iostat=ierr)
      if (ierr>0) call mpistop('Invalid &hhe_heat_list in '//trim(par_files(j)))
      close(unitpar)
    end do
  end subroutine hhe_heat_activate

  subroutine hhe_heat_set_reference(density_at,temperature_at)
    procedure(reference_density) :: density_at
    procedure(reference_temperature) :: temperature_at
    get_reference_density=>density_at
    get_reference_temperature=>temperature_at
  end subroutine hhe_heat_set_reference

  subroutine hhe_heat_check_params(hhe_energy,hhe_transport)
    logical, intent(in) :: hhe_energy
    character(len=*), intent(in) :: hhe_transport

    select case(hhe_conduction)
    case('off','explicit','sts')
    case default
      call mpistop('Unknown hhe_conduction')
    end select
    select case(hhe_wall)
    case('adiabatic','fixed')
    case default
      call mpistop('Unknown hhe_wall')
    end select
    select case(hhe_heating)
    case('off','constant','initial_cooling')
    case default
      call mpistop('Unknown hhe_heating')
    end select
    if (.not.all(ieee_is_finite([hhe_t_left,hhe_t_right,hhe_heating_rate]))) &
      call mpistop('HHe heat parameters must be finite')
    if (hhe_heating_rate<0.d0) call mpistop('HHe heating rate must be nonnegative')
    if (.not.hhe_energy.and.(hhe_conduction/='off'.or.hhe_cooling.or.hhe_heating/='off'.or.hhe_wall=='fixed')) &
      call mpistop('HHe heat options require hhe_energy')
    if (hhe_conduction/='off'.and.hhe_transport/='coulomb') &
      call mpistop('HHe K04 heat conduction requires Coulomb transport')
    if (hhe_wall=='fixed') then
      if (periodB(1)) call mpistop('HHe fixed temperature walls require sealed boundaries')
      if (min(hhe_t_left,hhe_t_right)<=0.d0) call mpistop('HHe fixed wall temperatures must be positive')
      if (hhe_conduction=='off') call mpistop('HHe fixed wall temperatures require heat conduction')
    end if
    if (hhe_heating=='initial_cooling'.and. &
        (.not.associated(get_reference_density).or..not.associated(get_reference_temperature))) &
      call mpistop('HHe initial_cooling requires an initial reference profile')
    if (dtpar>0.d0.and.(hhe_cooling.or.hhe_heating/='off')) &
      call mpistop('HHe heat sources require an adaptive timestep')
    cell_width=(xprobmax1-xprobmin1)/dble(domain_nx1)
    if (hhe_conduction=='sts') call hhe_heat_setup_sts()
  end subroutine hhe_heat_check_params

  subroutine hhe_heat_setup_sts()
    integer :: j,ierr,sts_method,sts_ncycles,sourcetype_sts
    double precision :: sts_dtpar
    namelist /sts_list/ sts_dtpar,sts_ncycles,sts_method,sourcetype_sts

    ! Keep the wall diagnostic paired with the RKL2 recurrence and validate the
    ! generic STS options before registering the operator.
    sts_method=1
    sts_ncycles=1000
    sts_dtpar=0.5d0
    sourcetype_sts=sourcetype_sts_split
    do j=1,size(par_files)
      open(unitpar,file=trim(par_files(j)),status='old',action='read',iostat=ierr)
      if (ierr/=0) call mpistop('HHe STS cannot open '//trim(par_files(j)))
      read(unitpar,nml=sts_list,iostat=ierr)
      if (ierr>0) call mpistop('Invalid &sts_list in '//trim(par_files(j)))
      close(unitpar)
    end do
    if (sts_method/=1) call mpistop('HHe heat conduction uses RKL2 (sts_method=1)')
    if (sts_ncycles<3) call mpistop('HHe RKL2 requires sts_ncycles >= 3')
    if (.not.ieee_is_finite(sts_dtpar).or.sts_dtpar<=0.d0.or.sts_dtpar>1.d0) &
      call mpistop('HHe RKL2 requires 0 < sts_dtpar <= 1')
    select case(sourcetype_sts)
    case(sourcetype_sts_prior,sourcetype_sts_after,sourcetype_sts_split)
    case default
      call mpistop('Invalid sourcetype_sts for HHe heat conduction')
    end select

    call sts_init()
    ! Stage values are total energy. Densities and momenta remain unchanged.
    call add_sts_method(hhe_sts_get_dt,hhe_sts_rhs,energy_index,1,energy_index,1,.false.)
    call set_error_handling_to_head(hhe_sts_check_stage)
    phys_refresh_after_sts=.true.
  end subroutine hhe_heat_setup_sts

  integer function wall_side(xf,ds) result(side)
    double precision, intent(in) :: xf,ds

    side=0
    if (periodB(1)) return
    if (abs(xf-xprobmin1)<=1.d-8*ds) side=1
    if (abs(xf-xprobmax1)<=1.d-8*ds) side=2
  end function wall_side

  !> Face conductance [code heat flux per kelvin] and the oriented temperature jump.
  !> A fixed wall's distance to the adjacent cell center is half a cell.
  subroutine heat_face_data(tl,tr,rpl,ral,rpr,rar,xf,ds,conductance,dtemp)
    double precision, intent(in) :: tl,tr,rpl,ral,rpr,rar,xf,ds
    double precision, intent(out) :: conductance,dtemp
    double precision :: t_left,t_right,rp,ra,dist,k_star,k_eff,thermal_force,q_t(3),q_w(3)
    integer :: side
    logical :: ok

    conductance=0.d0
    dtemp=0.d0
    side=wall_side(xf,ds)
    if (side/=0.and.hhe_wall=='adiabatic') return
    t_left=tl
    t_right=tr
    rp=0.5d0*(rpl+rpr)
    ra=0.5d0*(ral+rar)
    dist=ds
    select case(side)
    case(1)
      t_left=hhe_t_left
      rp=rpr
      ra=rar
      dist=0.5d0*ds
    case(2)
      t_right=hhe_t_right
      rp=rpl
      ra=ral
      dist=0.5d0*ds
    end select

    ! Solve the same K04 moments as the force and drift heat flux, using a unit
    ! gradient here to recover positive conductivity for the timestep as well.
    call hhe_k04_closure(0.5d0*(t_left+t_right),(rp+ra)*unit_density,ra/(rp+ra),coulomb_log,1.d0, &
        k_star,k_eff,thermal_force,q_t,q_w,ok)
    if (.not.ok) call mpistop('Invalid HHe face state for K04 heat conduction')
    conductance=-sum(q_t)/(dist*unit_length*unit_pressure*unit_velocity)
    dtemp=t_right-t_left
  end subroutine heat_face_data

  double precision function hhe_heat_face(tl,tr,rpl,ral,rpr,rar,xf,ds) result(q)
    double precision, intent(in) :: tl,tr,rpl,ral,rpr,rar,xf,ds
    double precision :: conductance,dtemp

    call heat_face_data(tl,tr,rpl,ral,rpr,rar,xf,ds,conductance,dtemp)
    q=-conductance*dtemp
  end function hhe_heat_face

  !> Local isochoric heat capacity [code energy density per kelvin].
  pure double precision function heat_capacity(rhop,rhoa) result(cv)
    double precision, intent(in) :: rhop,rhoa

    cv=1.5d0*boltzmann*unit_numberdensity*(2.d0*rhop+0.75d0*rhoa)/unit_pressure
  end function heat_capacity

  double precision function internal_energy(cell) result(thermal)
    double precision, intent(in) :: cell(:)
    double precision :: rp,ra,kinetic

    rp=cell(rp_index)
    ra=cell(ra_index)
    kinetic=0.d0
    if (rp>0.d0) kinetic=kinetic+0.5d0*cell(mp_index)*(cell(mp_index)/rp)
    if (ra>0.d0) kinetic=kinetic+0.5d0*cell(ma_index)*(cell(ma_index)/ra)
    thermal=cell(energy_index)-kinetic
  end function internal_energy

  double precision function cell_temperature(cell,primitive) result(temperature)
    double precision, intent(in) :: cell(:)
    logical, intent(in) :: primitive
    double precision :: cv,thermal

    cv=heat_capacity(cell(rp_index),cell(ra_index))
    if (primitive) then
      thermal=1.5d0*cell(energy_index)
    else
      thermal=internal_energy(cell)
    end if
    if (.not.all(ieee_is_finite([cv,thermal])).or.min(cv,thermal)<=0.d0) &
      call mpistop('HHe heat conduction requires positive heat capacity and thermal energy')
    temperature=thermal/cv
  end function cell_temperature

  !> Fetch only the physical neighbors at walls, since RKL2 skips physical ghosts.
  subroutine heat_stencil(w,ixImin1,ixImax1,ixOmin1,ixOmax1,ds,x,primitive,face_k,face_q)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in) :: w(ixImin1:ixImax1,nw),ds,x(ixImin1:ixImax1,1)
    logical, intent(in) :: primitive
    double precision, intent(out) :: face_k(ixOmin1-1:ixOmax1),face_q(ixOmin1-1:ixOmax1)
    double precision :: temp(ixOmin1-1:ixOmax1+1),dtemp,xf
    integer :: i,lo,hi,l,r

    lo=ixOmin1-1
    hi=ixOmax1+1
    if (wall_side(0.5d0*(x(lo,1)+x(lo+1,1)),ds)==1) lo=lo+1
    if (wall_side(0.5d0*(x(hi-1,1)+x(hi,1)),ds)==2) hi=hi-1
    do i=lo,hi
      temp(i)=cell_temperature(w(i,:),primitive)
    end do
    do i=ixOmin1-1,ixOmax1
      l=max(lo,i)
      r=min(hi,i+1)
      xf=0.5d0*(x(i,1)+x(i+1,1))
      call heat_face_data(temp(l),temp(r),w(l,rp_index),w(l,ra_index),w(r,rp_index),w(r,ra_index), &
          xf,ds,face_k(i),dtemp)
      face_q(i)=-face_k(i)*dtemp
    end do
  end subroutine heat_stencil

  double precision function conduction_dt(w,ixImin1,ixImax1,ixOmin1,ixOmax1,ds,x,primitive) result(dt_heat)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in) :: w(ixImin1:ixImax1,nw),ds,x(ixImin1:ixImax1,1)
    logical, intent(in) :: primitive
    double precision :: face_k(ixOmin1-1:ixOmax1),face_q(ixOmin1-1:ixOmax1),k_sum
    integer :: i

    call heat_stencil(w,ixImin1,ixImax1,ixOmin1,ixOmax1,ds,x,primitive,face_k,face_q)
    dt_heat=bigdouble
    do i=ixOmin1,ixOmax1
      k_sum=face_k(i-1)+face_k(i)
      if (k_sum>0.d0) dt_heat=min(dt_heat,ds*heat_capacity(w(i,rp_index),w(i,ra_index))/k_sum)
    end do
  end function conduction_dt

  double precision function hhe_sts_get_dt(w,ixImin1,ixImax1,ixOmin1,ixOmax1,ds,x) result(dt_heat)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in) :: w(ixImin1:ixImax1,nw),ds,x(ixImin1:ixImax1,1)

    dt_heat=conduction_dt(w,ixImin1,ixImax1,ixOmin1,ixOmax1,ds,x,.false.)
  end function hhe_sts_get_dt

  subroutine hhe_sts_rhs(ixImin1,ixImax1,ixOmin1,ixOmax1,w,x,wres,fix_conserve_at_step,my_dt,igrid,nflux)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1,igrid,nflux
    double precision, intent(inout) :: w(ixImin1:ixImax1,nw),wres(ixImin1:ixImax1,nw)
    double precision, intent(in) :: x(ixImin1:ixImax1,1),my_dt
    logical, intent(in) :: fix_conserve_at_step
    double precision :: face_k(ixOmin1-1:ixOmax1),face_q(ixOmin1-1:ixOmax1)
    integer :: i

    call heat_stencil(w,ixImin1,ixImax1,ixOmin1,ixOmax1,cell_width,x,.false.,face_k,face_q)
    do i=ixOmin1,ixOmax1
      wres(i,energy_index)=(face_q(i-1)-face_q(i))/cell_width
    end do
    ! Only the block abutting each physical wall can write its stage flux.
    if (wall_side(0.5d0*(x(ixOmin1-1,1)+x(ixOmin1,1)),cell_width)==1) then
      stage_wall(1)%power=face_q(ixOmin1-1)
      stage_wall(1)%step=my_dt
    end if
    if (wall_side(0.5d0*(x(ixOmax1,1)+x(ixOmax1+1,1)),cell_width)==2) then
      stage_wall(2)%power=-face_q(ixOmax1)
      stage_wall(2)%step=my_dt
    end if
  end subroutine hhe_sts_rhs

  !> Coefficient b_j in the generic RKL2 advance, also valid for j=0 and 1.
  pure double precision function rkl2_b(j) result(b)
    integer, intent(in) :: j

    b=1.d0/3.d0
    if (j>=2) b=dble(j**2+j-2)/dble(2*j*(j+1))
  end function rkl2_b

  subroutine rkl2_wall_budget(side,stage)
    integer, intent(in) :: side,stage
    double precision :: current,mu,nu,b

    associate(wall=>stage_wall(side))
      if (stage==1) then
        wall%initial=wall%step*wall%power
        wall%previous=0.d0
        wall%current=wall%initial
        wall_heat(side)=wall_heat(side)+wall%current
        return
      end if
      b=rkl2_b(stage)
      mu=dble(2*stage-1)/dble(stage)*b/rkl2_b(stage-1)
      nu=dble(1-stage)/dble(stage)*b/rkl2_b(stage-2)
      ! Apply exactly the energy recurrence to this wall's inward flux. The
      ! initial increment contains omega*h/3, including the STS split substep.
      current=mu*wall%current+nu*wall%previous+wall%step*wall%power &
          +3.d0*(rkl2_b(stage-1)-1.d0)*mu*wall%initial
      wall_heat(side)=wall_heat(side)+(current-wall%current)
      wall%previous=wall%current
      wall%current=current
    end associate
  end subroutine rkl2_wall_budget

  subroutine hhe_sts_check_stage(w,x,ixImin1,ixImax1,ixOmin1,ixOmax1,step)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1,step
    double precision, intent(inout) :: w(ixImin1:ixImax1,nw)
    double precision, intent(in) :: x(ixImin1:ixImax1,1)
    double precision :: cv,thermal,t_min
    integer :: i
    character(len=150) :: failure

    t_min=bigdouble
    do i=ixOmin1,ixOmax1
      cv=heat_capacity(w(i,rp_index),w(i,ra_index))
      thermal=internal_energy(w(i,:))
      if (.not.all(ieee_is_finite([cv,thermal])).or.min(cv,thermal)<=0.d0) then
        write(failure,'(a,i0,a,es15.6,a,es15.6)') &
            'Invalid HHe RKL2 thermal energy at stage ',step,', x=',x(i,1),', time=',global_time
        call mpistop(trim(failure))
      end if
      t_min=min(t_min,thermal/cv)
    end do
    !$OMP CRITICAL(hhe_stage_temperature)
    lowest_stage_temperature=min(lowest_stage_temperature,t_min)
    !$OMP END CRITICAL(hhe_stage_temperature)

    if (block%igrid==igrids_active(1)) stages_checked=stages_checked+1
    if (wall_side(0.5d0*(x(ixOmin1-1,1)+x(ixOmin1,1)),cell_width)==1) call rkl2_wall_budget(1,step)
    if (wall_side(0.5d0*(x(ixOmax1,1)+x(ixOmax1+1,1)),cell_width)==2) call rkl2_wall_budget(2,step)
  end subroutine hhe_sts_check_stage

  !> Cumulative RKL2 applications, stages and minimum accepted stage T (K).
  !> All MPI ranks must call together. The minimum is zero before the first stage.
  subroutine hhe_sts_stats(applications,stages,min_stage_temperature)
    integer, intent(out) :: applications,stages
    double precision, intent(out) :: min_stage_temperature

    applications=0
    stages=0
    min_stage_temperature=0.d0
    if (hhe_conduction/='sts') return
    applications=sts_app_id
    call MPI_ALLREDUCE(stages_checked,stages,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierrmpi)
    call MPI_ALLREDUCE(lowest_stage_temperature,min_stage_temperature,1,MPI_DOUBLE_PRECISION,MPI_MIN, &
        MPI_COMM_WORLD,ierrmpi)
    if (stages==0) min_stage_temperature=0.d0
  end subroutine hhe_sts_stats

  subroutine hhe_heat_get_dt(w,ixImin1,ixImax1,ixOmin1,ixOmax1,ds,x,dtnew)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in) :: w(ixImin1:ixImax1,nw),ds,x(ixImin1:ixImax1,1)
    double precision, intent(inout) :: dtnew
    double precision :: heating,cooling
    integer :: i

    if (hhe_conduction=='explicit') &
      dtnew=min(dtnew,explicit_safety*conduction_dt(w,ixImin1,ixImax1,ixOmin1,ixOmax1,ds,x,.true.))
    if (.not.hhe_cooling.and.hhe_heating=='off') return

    ! Limit fractional changes to the current thermal reservoir per step.
    do i=ixOmin1,ixOmax1
      call hhe_heat_cell_rates(w(i,energy_index),w(i,rp_index),w(i,ra_index),x(i,1),heating,cooling)
      if (max(heating,cooling)>0.d0) dtnew=min(dtnew,0.15d0*w(i,energy_index)/max(heating,cooling))
    end do
  end subroutine hhe_heat_get_dt

  subroutine hhe_heat_check_explicit_step(w,ixImin1,ixImax1,ixOmin1,ixOmax1,ds,x,qdt)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in) :: w(ixImin1:ixImax1,nw),ds,x(ixImin1:ixImax1,1),qdt
    double precision :: dt_limit

    dt_limit=explicit_safety*conduction_dt(w,ixImin1,ixImax1,ixOmin1,ixOmax1,ds,x,.true.)
    if (qdt>dt_limit*(1.d0+16.d0*epsilon(1.d0))) call mpistop('HHe fixed step exceeds explicit heat limit')
  end subroutine hhe_heat_check_explicit_step

  subroutine hhe_heat_record_explicit(qt,qdt,xf,q)
    double precision, intent(in) :: qt,qdt,xf,q
    integer :: side

    ! Forward Euler calls this once for each applied physical face flux.
    side=wall_side(xf,cell_width)
    if (side==0) return
    !$OMP ATOMIC UPDATE
    wall_heat(side)=wall_heat(side)+dble(3-2*side)*qdt*q
  end subroutine hhe_heat_record_explicit

  !> Fixed Dere_corona n_e n_p loss function in W m^3.
  !> Piecewise log-linear on the native table and free-free extrapolation above it.
  double precision function hhe_dere_loss(temperature) result(loss)
    double precision, intent(in) :: temperature
    double precision :: log_t,weight,log_loss
    integer :: j

    loss=0.d0
    if (temperature<10.d0**t_Dere(1)) return
    log_t=log10(temperature)
    if (log_t>=t_Dere(n_Dere)) then
      log_loss=l_Dere_corona(n_Dere)+0.5d0*(log_t-t_Dere(n_Dere))
    else
      j=max(1,min(n_Dere-1,1+int((log_t-t_Dere(1))/(t_Dere(2)-t_Dere(1)))))
      weight=(log_t-t_Dere(j))/(t_Dere(j+1)-t_Dere(j))
      log_loss=(1.d0-weight)*l_Dere_corona(j)+weight*l_Dere_corona(j+1)
    end if
    loss=10.d0**(log_loss-13.d0)
  end function hhe_dere_loss

  double precision function cooling_rate(temperature,rhop,rhoa) result(rate)
    double precision, intent(in) :: temperature,rhop,rhoa
    double precision :: n_p,n_e

    n_p=rhop*unit_numberdensity
    n_e=(rhop+0.5d0*rhoa)*unit_numberdensity
    rate=n_e*n_p*hhe_dere_loss(temperature)*unit_time/unit_pressure
  end function cooling_rate

  !> Instantaneous volume source rates in code units. Both rates are positive.
  subroutine hhe_heat_cell_rates(pressure,rhop,rhoa,x,heating,cooling)
    double precision, intent(in) :: pressure,rhop,rhoa,x
    double precision, intent(out) :: heating,cooling
    double precision :: ref_rp,ref_ra

    heating=0.d0
    cooling=0.d0
    if (hhe_cooling) cooling=cooling_rate(1.5d0*pressure/heat_capacity(rhop,rhoa),rhop,rhoa)
    select case(hhe_heating)
    case('constant')
      heating=hhe_heating_rate*unit_time/unit_pressure
    case('initial_cooling')
      ! The analytic initial reference is fixed in time and survives restarts.
      call get_reference_density(x,ref_rp,ref_ra)
      heating=cooling_rate(get_reference_temperature(x),ref_rp,ref_ra)
    end select
  end subroutine hhe_heat_cell_rates

  subroutine hhe_heat_source(qdt,ixImin1,ixImax1,ixOmin1,ixOmax1,w,x,qsourcesplit,active)
    integer, intent(in) :: ixImin1,ixImax1,ixOmin1,ixOmax1
    double precision, intent(in) :: qdt,x(ixImin1:ixImax1,1)
    double precision, intent(inout) :: w(ixImin1:ixImax1,nw)
    logical, intent(in) :: qsourcesplit
    logical, intent(inout) :: active
    double precision :: rp,ra,cv,thermal,t_floor,e_floor,t_mid,heating,cooling,add,loss,wanted
    double precision :: added,removed,limited
    integer :: i

    if (qsourcesplit.or.qdt==0.d0.or.(.not.hhe_cooling.and.hhe_heating=='off')) return
    added=0.d0
    removed=0.d0
    limited=0.d0
    t_floor=10.d0**t_Dere(1)
    do i=ixOmin1,ixOmax1
      rp=w(i,rp_index)
      ra=w(i,ra_index)
      cv=heat_capacity(rp,ra)
      thermal=internal_energy(w(i,:))
      if (.not.all(ieee_is_finite([cv,thermal])).or.min(cv,thermal)<=0.d0) &
        call mpistop('HHe heat sources require positive heat capacity and thermal energy')
      call hhe_heat_cell_rates((2.d0/3.d0)*thermal,rp,ra,x(i,1),heating,cooling)
      add=qdt*heating
      wanted=0.d0
      loss=0.d0
      if (hhe_cooling) then
        ! Keep densities and momenta fixed. A positive thermal floor can limit
        ! radiated energy, and cannot inject thermal energy into the cell.
        e_floor=cv*t_floor
        if (thermal+add>=e_floor) then
          t_mid=max(t_floor,(thermal+0.5d0*(add-qdt*cooling))/cv)
          wanted=qdt*cooling_rate(t_mid,rp,ra)
        end if
        loss=min(wanted,max(0.d0,(thermal-e_floor)+add))
      end if
      w(i,energy_index)=w(i,energy_index)+(add-loss)
      added=added+add
      removed=removed+loss
      limited=limited+(wanted-loss)
    end do
    active=.true.
    !$OMP ATOMIC UPDATE
    heat_added=heat_added+cell_width*added
    !$OMP ATOMIC UPDATE
    rad_removed=rad_removed+cell_width*removed
    !$OMP ATOMIC UPDATE
    rad_limited=rad_limited+cell_width*limited
  end subroutine hhe_heat_source

  !> Cumulative integrated code energies since the start of the current run.
  !> Wall flux is positive into the column, radiative loss positive out of it.
  !> The floor diagnostic is the candidate loss that the cooling cap prevented.
  !> All MPI ranks must call together.
  subroutine hhe_heat_budget(wall_left,wall_right,heating,cooling,floor)
    double precision, intent(out) :: wall_left,wall_right,heating,cooling,floor
    double precision :: local_budget(5),budget(5)

    local_budget=[wall_heat,heat_added,rad_removed,rad_limited]
    call MPI_ALLREDUCE(local_budget,budget,5,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierrmpi)
    wall_left=budget(1)
    wall_right=budget(2)
    heating=budget(3)
    cooling=budget(4)
    floor=budget(5)
  end subroutine hhe_heat_budget
  }
end module mod_hhe_heat
