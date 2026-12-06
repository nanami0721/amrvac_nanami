module mod_usr
  use mod_mhd
  use mod_mhd_characteristic, only: char_blended
  use mod_physics, only: phys_gamma,phys_check_w,sub_check_w,phys_to_conserved
  use iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_yinyang, only: yy_basis
  implicit none
  real(8), allocatable :: B_init(:,:,:,:)
  integer           :: status,readwrite,blocksize
  integer*4         :: i, j, k, ilevel, nx_ss, ny_ss
  double precision  :: k_B,miu0,mass_H,usr_grav,SRadius,rhob,Tiso,rhob1
  double precision  :: rc, Vs
  double precision  :: Vout, V_surface
  integer           :: ix^D,nth,nph,nvec,nrr
  double precision :: dth,dph,dr0,mag_divisor
  integer             :: ixg2,ixg3
  double precision    :: xlen2, xlen3
  procedure(sub_check_w), pointer :: original_check=>null()
  integer(int64) :: checked=0,flagged_rho=0,flagged_p=0
  logical :: audit_ghosts=.false.
  integer, dimension(4) :: shp
  character(len=24) :: wind_inner_bc='legacy'
  integer :: wind_mode=0, sound_history=0
  logical :: source_compat=.false., cache_static=.true.
  integer, parameter :: off_cache_slots=8
  integer, allocatable :: off_cache_layer(:,:,:)
  double precision, allocatable :: off_cache_angles(:,:,:,:),off_cache_value(:,:,:,:)
  double precision :: geom_step(3)
  logical :: synthetic=.false., fix_face_br=.true., diagnostics=.false., measure=.false.
  double precision :: parker_gm=4.d0, parker_rc=2.5d0, parker_rhoc=0.05d0, parker_br=1.5d0
  double precision :: pulse_amplitude=0.d0, pulse_center=1.3d0, pulse_width=0.20d0
  double precision :: pulse_angle=0.d0, pulse_position(3)=[1.d0,0.d0,0.d0], pulse_angular_width=0.22d0
  integer :: pulse_family=1
  double precision :: probe_radius=1.12d0, trace_interval=0.d0, trace_end=huge(1.d0)
  double precision :: ghost_ch=0.d0, ghost_seconds=0.d0, face_seconds=0.d0, mpi_wait_seconds=0.d0
  double precision :: last_wall=0.d0
  integer :: face_unit=0, sample_unit=0, perf_unit=0, last_step=-1
  integer(int64) :: face_calls(0:5)=0_int64, ghost_calls(0:5)=0_int64, ghost_layers=0_int64
  integer :: wind_vars(7), wind_order(9)
  double precision, allocatable :: parker_cache_r(:), parker_cache_v(:), parker_cache_d(:), parker_cache_p(:)
  integer :: parker_cache_count=0
  type :: wind_spectrum
    double precision :: r(7,7), l(7,7), lambda(7), side, bn
    integer :: n_in=0
    logical :: valid=.false.
  end type wind_spectrum

contains

  subroutine usr_init()
    use mod_global_parameters
    use mod_usr_methods
    character(len=16) :: coordinate
    integer :: n
    namelist /wind_case/ coordinate,audit_ghosts,wind_inner_bc,synthetic,fix_face_br, &
      diagnostics,measure,parker_gm,parker_rc,parker_rhoc,parker_br,pulse_amplitude, &
      pulse_center,pulse_width,pulse_angle,pulse_position,pulse_angular_width,pulse_family, &
      probe_radius,trace_interval,trace_end,source_compat,cache_static
    usr_set_parameters  => initglobaldata_usr
    usr_init_one_grid   => initonegrid_usr
    usr_special_bc      => specialbound_usr
    usr_gravity         => gravity

    coordinate='spherical'
    do n=1,size(par_files)
      open(unitpar,file=trim(par_files(n)),status='old')
      read(unitpar,nml=wind_case,end=10)
10    close(unitpar)
    end do
    call set_coordinate_system(trim(coordinate))
    call mhd_activate()
    select case(wind_inner_bc)
    case('legacy')
      wind_mode=0
    case('projected_ghost')
      wind_mode=1
    case('char_reference')
      wind_mode=2
    case('char_physical')
      wind_mode=3
    case default
      call mpistop('invalid wind_inner_bc')
    end select
    if (source_compat) then
      if (.not.synthetic.or.wind_mode/=2.or.abs(pulse_angle)>epsilon(1.d0)) &
        call mpistop('source_compat requires radial synthetic Parker and char_reference')
      if (mhd_n_tracer/=1) call mpistop('source_compat requires mhd_n_tracer=1')
      sound_history=tracer(1)
      usr_source=>radial_acoustic_source
      usr_record_hll=>wind_hll_post
    end if
    if (wind_mode==3.and..not.fix_face_br) &
      call mpistop('physical wind constraints require a prescribed GLM face Bn')
    if (pulse_family<1.or.pulse_family>7) call mpistop('invalid pulse family')
    if (pulse_width<=0.d0.or.pulse_angular_width<=0.d0.or.norm2(pulse_position)<=0.d0) &
      call mpistop('invalid wind pulse geometry')
    pulse_position=pulse_position/norm2(pulse_position)
    if (wind_mode>=2.or.synthetic) cmax_global=0.d0
    if (wind_mode>=2) then
      usr_pre_glm=>wind_face_pre
    else if (diagnostics) then
      usr_pre_glm=>wind_face_pre
    end if
    if(diagnostics) then
      usr_set_wLR=>wind_face_post
      usr_record_hll=>wind_hll_post
    end if
    usr_process_global=>wind_process
    usr_process_adv_global=>floor_diagnostics
  end subroutine usr_init

  subroutine initglobaldata_usr()
    use mod_global_parameters

    character(len=100)    :: filename
    double precision      :: outer_speed

    original_check=>phys_check_w
    phys_check_w=>count_floors
    k_B = 1.3806d-16          ! erg*K^-1
    miu0 = 4.d0*dpi           ! Gauss^2 cm^2 dyne^-1
    mass_H = 1.67262d-24      ! g
    unit_length        = 6.955d10 ! cm
    unit_temperature   = 1.d6 ! K
    unit_numberdensity = 1.d9 ! cm^-3
    unit_density       = 1.4d0*mass_H*unit_numberdensity               ! 2.341668000000000E-015 g*cm^-3
    unit_pressure      = 2.3d0*unit_numberdensity*k_B*unit_temperature ! 0.317538000000000 erg*cm^-3
    unit_magneticfield = dsqrt(miu0*unit_pressure)                     ! 1.99757357615242 Gauss
    unit_velocity      = unit_magneticfield/dsqrt(miu0*unit_density)   ! 1.16448846777562E007 cm/s = 116.45 km/s
    unit_time          = unit_length/unit_velocity                     ! 5972.5794 s = 99.543 min

    usr_grav=-2.74d4*unit_length/unit_velocity**2  ! solar gravity
    SRadius=6.955d10/unit_length                   ! Solar radius

    rhob = 5.0d7/unit_numberdensity
    Tiso = 2.01d0
    Vs = sqrt(Tiso)*unit_velocity/1.d5  ! Isothermal sound speed in km/s
    rc = -usr_grav*SRadius**2/(2.d0*Tiso)  ! Critical radius in code units
    mag_divisor = 1.0d0

    wind_vars=[rho_,mom(1),mom(2),mom(3),p_,mag(2),mag(3)]
    wind_order=[rho_,mom(1),mom(2),mom(3),p_,mag(1),mag(2),mag(3),psi_]
    if (.not.mhd_glm.and.(wind_mode>=1.or.diagnostics.or.synthetic)) &
      call mpistop('wind characteristic tests require GLM')
    if (wind_mode>=1.or.synthetic) then
      if (eos%eos_type/='FI'.or.stagger_grid.or.B0field.or.mhd_b1_split.or.mhd_semirelativistic.or. &
          .not.mhd_energy.or.mhd_hydrodynamic_e) &
        call mpistop('wind boundary needs classical unsplit ideal-gas MHD with energy and GLM')
      if (nw/=9+merge(1,0,source_compat).or.nwgc/=nw.or.nwaux/=0.or.nwextra/=0) &
        call mpistop('wind boundary expects only rho v E B psi and its optional source scalar')
    end if
    if (wind_mode>=2) then
      if(any(flux_method(1:refine_max_level)/=fs_hll)) call mpistop('wind characteristic boundary requires HLL')
    end if
    if (source_compat.and.(dimsplit.or.local_timestep.or.source_split_usr.or.ppm_avisc/=0.d0)) &
      call mpistop('Parker source scalar needs global RK and zero raw-state diffusion')
    if ((wind_mode>=2.and.boundary_divbfix(1)).or.(synthetic.and.any(boundary_divbfix(1:2)))) &
      call mpistop('disable boundary_divbfix on the prescribed radial face in the MHD namelist')
    call open_wind_diagnostics
    if (synthetic) then
      if (xprobmin1<=0.d0.or.parker_rc<=0.d0.or.parker_gm<=0.d0.or.parker_rhoc<=0.d0) &
        call mpistop('invalid synthetic Parker configuration')
      usr_grav=-parker_gm
      call setup_parker_cache()
      return
    end if

    filename = './off/hmi_synchronic_0408_v1_40_Rss_2.5_lmax10.bin'

    call read_initial_magnetic_field(filename, shp, B_init)

    nrr = shp(2)
    nth = shp(3)
    nph = shp(4)
    dr0 = (xprobmax1-xprobmin1)/nrr
    dth = dpi/nth
    dph = 2.d0*dpi/nph

    call cal_parker_solar_wind(SRadius,rc,vs,V_surface)
    if ((wind_mode>=2.or.diagnostics).and.cache_static) call setup_off_cache
    if (mype == 0) then
       call cal_parker_solar_wind(xprobmax1,rc,vs,outer_speed)
       print *, 'Parker sound speed (km/s), critical radius (code units): ', Vs, rc
       print *, 'Parker surface and outer speeds (code units): ', V_surface, outer_speed
    end if
  end subroutine initglobaldata_usr

  subroutine read_initial_magnetic_field(filename, shp, B_init)
      use mod_global_parameters
      character(len=*), intent(in)               :: filename
      double precision, allocatable, intent(out) :: B_init(:,:,:,:)
      integer, dimension(4), intent(out)         :: shp
      integer                                    :: ios
      integer                                    :: unit

      open(newunit=unit, file=filename, form='unformatted', access='stream', status='old')
      read(unit) shp
      if (shp(1) /= 3 .or. any(shp(2:4) <= 0)) call mpistop("Invalid OFF field dimensions")

      allocate(B_init(shp(1),shp(2),shp(3),shp(4)))
      read(unit) B_init
      close(unit)
      ! Keep native latitude order and reverse the bin index at lookup.

      if(mype==0) then
      print *,'MHD simulation initialized by OFF field'
      print *, '  Initial Data Shape: ', shp
      print *, '  Load Initial Magnetic field data from: ', filename
      print *, 'First element before normalization: ', B_init(1,1,1,1)
      print *, 'Last  element before normalization: ', B_init(size(B_init,1),size(B_init,2),size(B_init,3),size(B_init,4))
      endif

      B_init = B_init/unit_magneticfield/mag_divisor
      if(mype==0) then
      print*,'    min, max values of initial B (normalized):', minval(B_init), maxval(B_init)
      endif
  end subroutine read_initial_magnetic_field

  function off_field(irr,theta,phi) result(field)
    use mod_global_parameters, only: dpi, yinyang_enabled, yy_patch
    integer, intent(in) :: irr
    double precision, intent(in) :: theta,phi
    double precision :: field(3)
    integer :: it,ip
    logical :: across_pole
    double precision :: t,p,local(3,3),global(3,3)
    t=theta
    p=phi
    if(yinyang_enabled.and.yy_patch==1) then
      call yy_basis(theta,phi,1,local)
      t=atan2(hypot(local(1,1),local(2,1)),local(3,1))
      p=atan2(local(2,1),local(1,1))
    end if

    it = floor(t/dth)
    ip = floor(modulo(p,2.d0*dpi)/dph)
    across_pole = it < 0 .or. it >= nth
    if (across_pole) then
      if (it < 0) then
        it = -1-it
      else
        it = 2*nth-1-it
      end if
      ip = ip+nph/2
    end if
    field = B_init(:,irr,nth-it,modulo(ip,nph)+1)
    if (across_pole) field(2:3) = -field(2:3)
    if(yinyang_enabled.and.yy_patch==1) then
      call yy_basis(t,p,0,global)
      field=matmul(transpose(local),matmul(global,field))
    end if
  end function off_field

  subroutine initonegrid_usr(ixI^L,ixO^L,w,x)
    use mod_global_parameters
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)
    integer :: ix^D, irr

    if (synthetic) then
      call synthetic_initial(ixI^L,ixO^L,w,x)
      return
    end if
    call fill_parker_plasma(ixI^L,ixO^L,w,x)
    {do ix^DB=ixOmin^DB,ixOmax^DB\}
      irr = 1 + floor((x(ix^D,1)-xprobmin1)/dr0)
      w(ix^D,mag(1:3)) = off_field(irr,x(ix^D,2),x(ix^D,3))
    {end do\}

    if(mhd_glm) w(ixO^S,psi_)=0.d0

    call add_nonthermal_energy(ixI^L,ixO^L,w)
  end subroutine initonegrid_usr

  subroutine add_nonthermal_energy(ixI^L,ixO^L,w)
    use mod_global_parameters
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(inout) :: w(ixI^S,nw)
    integer :: ix^D
    if(mhd_internal_e) return
    {do ix^DB=ixOmin^DB,ixOmax^DB\}
      w(ix^D,p_)=w(ix^D,p_)+nonthermal(w(ix^D,mom(1)),w(ix^D,rho_), &
        w(ix^D,mag(1)),w(ix^D,mag(2)),w(ix^D,mag(3)))
    {end do\}
  end subroutine

  pure double precision function nonthermal(mr,rho,br,bt,bp)
    double precision,intent(in):: mr,rho,br,bt,bp
    nonthermal=0.5d0*(mr**2/rho+br**2+bt**2+bp**2)
  end function

  subroutine fill_parker_plasma(ixI^L,ixO^L,w,x)
    use mod_global_parameters
    integer, intent(in) :: ixI^L, ixO^L
    double precision, intent(in) :: x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)
    integer :: ix1
    double precision :: radius, speed, density

    w(ixO^S,mom(2:3)) = 0.d0
    do ix1=ixOmin1,ixOmax1
      radius = x(ix1,ixOmin2,ixOmin3,1)
      call cal_parker_solar_wind(radius,rc,vs,speed)
      density = rhob*V_surface*SRadius**2/(speed*radius**2)
      w(ix1^%1ixO^S,rho_) = density
      w(ix1^%1ixO^S,mom(1)) = density*speed
      w(ix1^%1ixO^S,p_) = density*Tiso/(phys_gamma-1.d0)
    end do
  end subroutine fill_parker_plasma

  subroutine cal_parker_solar_wind(radius,critical_radius,sound_kms,speed)
    use mod_global_parameters
    double precision, intent(in) :: radius, critical_radius, sound_kms
    double precision, intent(out) :: speed
    double precision :: ratio, rhs, lo, hi, y
    integer :: iteration

    ratio = radius/critical_radius
    rhs = 4.d0*(log(ratio)+1.d0/ratio)-3.d0
    if (ratio < 1.d0) then
      lo = -rhs
      hi = 0.d0
    else if (ratio > 1.d0) then
      lo = 0.d0
      hi = log(2.d0*rhs+2.d0)
    else
      speed = sound_kms*1.d5/unit_velocity
      return
    end if
    do iteration=1,54
      y = (lo+hi)*0.5d0
      if ((exp(y)-y > rhs) .eqv. (ratio < 1.d0)) then
        lo = y
      else
        hi = y
      end if
    end do
    speed = exp(0.25d0*(lo+hi))*sound_kms*1.d5/unit_velocity
  end subroutine cal_parker_solar_wind

  subroutine specialbound_usr(qdt,qt,ixI^L,ixO^L,iB,w,x)
    use mod_global_parameters
    integer, intent(in) :: ixO^L, iB, ixI^L
    double precision, intent(in) :: qdt,qt, x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)

    integer :: ix^D
    double precision :: pth(ixI^S)
    double precision :: q,q1,a0,a1,a2,a3,b0,b1,b2

    if (synthetic.or.(iB==1.and.wind_mode>=2)) then
      call wind_radial_ghost(qt,ixI^L,ixO^L,iB,w,x)
      return
    end if

    q  = 1.0d0
    q1 = 1.0d0/q
    a0 = -1.0d0-1.0d0/(1.0d0+q)-1/(1.0d0+q+q**2)
    a1 = 1.0d0+1.0d0/q**2+1.0d0/q**2
    a2 = -(1.0d0+q+q**2)/(q**3+q**4)
    a3 = 1.0d0/(q**3+q**4+q**5)
    b0 = -(2.0d0+q1)/(1.0d0+q1)
    b1 = 1.0d0+1.0d0/q1
    b2 = -1.0d0/(1.0d0+q1**2)
    if(mhd_glm) w(ixO^S,psi_)=0.d0

    select case(iB)
     case(1)
       call fill_parker_plasma(ixI^L,ixO^L,w,x)
       do ix2=ixOmin2,ixOmax2
         do ix3 = ixOmin3,ixOmax3
           w(ixOmax1,ix2,ix3,mag(1:3)) = off_field(1,x(ixOmax1,ix2,ix3,2),x(ixOmax1,ix2,ix3,3))
         end do
       end do
       do ix1=ixOmax1-1,ixOmin1,-1
         w(ix1^%1ixO^S,mag(1:3))=(a0-a1)/a0*w(ix1+1^%1ixO^S,mag(1:3))+&
                                 (a1-a2)/a0*w(ix1+2^%1ixO^S,mag(1:3))+&
                                 (a2-a3)/a0*w(ix1+3^%1ixO^S,mag(1:3))+&
                                 (a3- 0)/a0*w(ix1+4^%1ixO^S,mag(1:3))
       end do

       if(wind_mode==1) call project_legacy_ghost(ixI^L,ixO^L,w)
       call add_nonthermal_energy(ixI^L,ixO^L,w)
     case(2)
       ! Extrapolate the same internal-energy density for both formulations.
       do ix1=ixOmin1-2,ixOmin1-1
         pth(ix1^%1ixO^S)=w(ix1^%1ixO^S,p_)
         if(.not.mhd_internal_e) then
           pth(ix1^%1ixO^S)=pth(ix1^%1ixO^S)-0.5d0*( &
             sum(w(ix1^%1ixO^S,mom(:))**2,dim=3)/w(ix1^%1ixO^S,rho_)+ &
             sum(w(ix1^%1ixO^S,mag(:))**2,dim=3))
         end if
       end do
       do ix1 = ixOmin1,ixOmax1

         w(ix1^%1ixO^S,rho_) = (-b1/b0)*w(ix1-1^%1ixO^S,rho_)+&
                               (-b2/b0)*w(ix1-2^%1ixO^S,rho_)
         pth(ix1^%1ixO^S) = (-b1/b0)*pth(ix1-1^%1ixO^S)+&
                               (-b2/b0)*pth(ix1-2^%1ixO^S)
         w(ix1^%1ixO^S,p_)=pth(ix1^%1ixO^S)
         w(ix1^%1ixO^S,mom(1)) = (-b1/b0)*w(ix1-1^%1ixO^S,mom(1))+&
                                 (-b2/b0)*w(ix1-2^%1ixO^S,mom(1))
         w(ix1^%1ixO^S,mom(2:3)) = zero
         w(ix1^%1ixO^S,mag(2:3)) = zero
         w(ix1^%1ixO^S,mag(1)) = ((-b1/b0)*w(ix1-1^%1ixO^S,mag(1))*x(ix1-1^%1ixO^S,1)**2+&
                                  (-b2/b0)*w(ix1-2^%1ixO^S,mag(1))*x(ix1-2^%1ixO^S,1)**2)/x(ix1^%1ixO^S,1)**2
       end do

       call add_nonthermal_energy(ixI^L,ixO^L,w)
     case(3)

     case(4)

     case(5)

     case(6)

     case default
       call mpistop("Special boundary is not defined for this region")
    end select

  end subroutine specialbound_usr

  subroutine getggrav(ggrid,ixI^L,ixO^L,x)
    use mod_global_parameters
    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(out)   :: ggrid(ixI^S)

    ggrid(ixO^S)=usr_grav*SRadius**2/(x(ixO^S,1))**2
  end subroutine

  subroutine gravity(ixI^L,ixO^L,wCT,x,gravity_field)
    use mod_global_parameters
    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(in)    :: wCT(ixI^S,1:nw)
    double precision, intent(out)   :: gravity_field(ixI^S,ndim)
    double precision                :: ggrid(ixI^S)

    gravity_field=0.d0
    call getggrav(ggrid,ixI^L,ixO^L,x)
    gravity_field(ixO^S,1)=ggrid(ixO^S)
  end subroutine gravity

  subroutine count_floors(primitive,ixI^L,ixO^L,w,flag)
    use mod_global_parameters
    logical,intent(in) :: primitive
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: w(ixI^S,nw)
    logical,intent(inout) :: flag(ixI^S,nw)
    integer :: sample(3)
    logical,save :: recorded=.false.
    call original_check(primitive,ixI^L,ixO^L,w,flag)
    checked=checked+size(flag(ixO^S,rho_),kind=int64)
    flagged_rho=flagged_rho+count(flag(ixO^S,rho_),kind=int64)
    flagged_p=flagged_p+count(flag(ixO^S,e_),kind=int64)
    if(.not.recorded.and.flagged_p+flagged_rho>0)then
      sample=maxloc(merge(1,0,flag(ixO^S,rho_).or.flag(ixO^S,e_)))+[ixOmin1,ixOmin2,ixOmin3]-1
      write(*,*) 'WIND_FIRST_FLAG patch/rank/iteration/local index ',yy_patch,mype,it,sample
      recorded=.true.
    end if
  end subroutine

  subroutine floor_diagnostics(iit,qt)
    use mod_global_parameters
    integer,intent(in) :: iit
    double precision,intent(in) :: qt
    integer :: n,g
    double precision :: fi(ixG^T),maximum,t
    double precision,save :: next_output=0.d0
    t=qt+dt
    if(t+1.d-12<next_output.and.t+1.d-12<time_max) return
    maximum=0.d0
    do n=1,igridstail
      g=igrids(n); block=>ps(g)
      call get_normalized_divb(ps(g)%w,ixG^LL,ixM^LL,fi)
      maximum=max(maximum,maxval(abs(fi(ixM^T))))
    end do
    write(*,'(a,3(1x,i0),1x,es22.14,3(1x,i0),1x,es22.14)') &
      'WIND_DIAG',yy_patch,mype,iit+1,t,checked,flagged_rho,flagged_p,maximum
    next_output=(floor((t+1.d-12)/0.01d0)+1)*0.01d0
  end subroutine

  subroutine sample_initial_boundaries(iit,qt)
    use mod_global_parameters
    integer,intent(in) :: iit
    double precision,intent(in) :: qt
    integer :: n,g,side,layer,i,j,k,u,patch,gj,gk,first
    character(len=80) :: name
    logical,save :: written=.false.
    if(.not.audit_ghosts.or.written.or.iit/=0) return
    written=.true.
    patch=0
    if(yinyang_enabled) patch=yy_patch
    write(name,'(a,i1,a,i5.5,a)') 'ghost-p',patch,'-r',mype,'.bin'
    open(newunit=u,file=name,access='stream',form='unformatted',status='new')
    do n=1,igridstail
      g=igrids(n)
      do side=1,2
        if(.not.ps(g)%is_physical_boundary(side))cycle
        do k=ixGlo3,ixGhi3
          gk=(node(pig3_,g)-1)*block_nx3+k-ixMlo3
          if((k<ixMlo3.or.k>ixMhi3).and.gk>=0.and.gk<domain_nx3)cycle
          do j=ixGlo2,ixGhi2
            gj=(node(pig2_,g)-1)*block_nx2+j-ixMlo2
            if((j<ixMlo2.or.j>ixMhi2).and.gj>=0.and.gj<domain_nx2)cycle
            do layer=-1,1
              if(side==1)then
                i=ixMlo1-layer
              else
                i=ixMhi1+layer
              end if
              write(u) dble(side),dble(layer),dble(gj),dble(gk),ps(g)%x(i,j,k,:),ps(g)%w(i,j,k,1:nw)
            end do
          end do
        end do
      end do
    end do
    close(u)
  end subroutine
  subroutine wind_background(pos,q)
    double precision,intent(in) :: pos(:)
    double precision,intent(out) :: q(9)
    double precision :: v,d,p,field(3),field_norm
    integer :: shell

    if (synthetic) then
      call parker_primitive(pos(1),v,d,p)
      q=[d,v,0.d0,0.d0,p,parker_br/pos(1)**2,0.d0,0.d0,0.d0]
      return
    end if
    call off_parker_cached(pos(1),v,d)
    shell=min(nrr,max(1,1+floor((pos(1)-xprobmin1)/dr0)))
    field=off_field_cached(shell,pos(2),pos(3))
    q=[d,v,0.d0,0.d0,d*Tiso,field,0.d0]
    field_norm=norm2(field)
    q(2:4)=0.d0
    if (field_norm>1.d-14) q(2:4)=v*(field(1)/field_norm)*(field/field_norm)
  end subroutine wind_background

  subroutine setup_off_cache
    !$ use omp_lib, only: omp_get_max_threads
    integer :: nj,nk
    ! Exact coordinate keys preserve the legacy Parker and OFF tabulation.
    ! Cache only uniform fixed-grid geometry. Dynamic characteristic bases are per-stage.
    if (refine_max_level/=1.or.any(stretched_dim)) return
    !$ if (omp_get_max_threads()>1) return
    geom_step=([xprobmax1,xprobmax2,xprobmax3]-[xprobmin1,xprobmin2,xprobmin3])/ &
              [domain_nx1,domain_nx2,domain_nx3]
    if (allocated(parker_cache_r)) deallocate(parker_cache_r,parker_cache_v,parker_cache_d,parker_cache_p)
    parker_cache_count=2*domain_nx1+4*nghostcells+1
    allocate(parker_cache_r(parker_cache_count),parker_cache_v(parker_cache_count), &
             parker_cache_d(parker_cache_count),parker_cache_p(parker_cache_count))
    parker_cache_r=-1.d0

    if(allocated(off_cache_layer)) deallocate(off_cache_layer,off_cache_angles,off_cache_value)
    nj=domain_nx2+2*nghostcells
    nk=domain_nx3+2*nghostcells
    allocate(off_cache_layer(nj,nk,off_cache_slots),off_cache_angles(2,nj,nk,off_cache_slots), &
             off_cache_value(3,nj,nk,off_cache_slots))
    off_cache_layer=0
  end subroutine setup_off_cache

  subroutine off_parker_cached(radius,v,d)
    !$ use omp_lib, only: omp_get_num_threads
    double precision,intent(in) :: radius
    double precision,intent(out) :: v,d
    integer :: m
    logical :: use_cache
    use_cache=allocated(parker_cache_r)
    !$ if (omp_get_num_threads()>1) use_cache=.false.
    if (use_cache) then
      m=nint(2.d0*(radius-xprobmin1)/geom_step(1))+1+2*nghostcells
      if (m>=1.and.m<=parker_cache_count) then
        if (parker_cache_r(m)/=radius) then
          call cal_parker_solar_wind(radius,rc,vs,parker_cache_v(m))
          parker_cache_d(m)=rhob*V_surface*SRadius**2/(parker_cache_v(m)*radius**2)
          parker_cache_r(m)=radius
        end if
        v=parker_cache_v(m)
        d=parker_cache_d(m)
        return
      end if
    end if
    call cal_parker_solar_wind(radius,rc,vs,v)
    d=rhob*V_surface*SRadius**2/(v*radius**2)
  end subroutine off_parker_cached

  function off_field_cached(layer,theta,phi) result(field)
    !$ use omp_lib, only: omp_get_num_threads
    integer,intent(in) :: layer
    double precision,intent(in) :: theta,phi
    double precision :: field(3)
    integer :: j,k,slot
    logical :: use_cache
    use_cache=allocated(off_cache_layer)
    !$ if (omp_get_num_threads()>1) use_cache=.false.
    if (use_cache) then
      j=nint((theta-xprobmin2)/geom_step(2)-.5d0)+1+nghostcells
      k=nint((phi-xprobmin3)/geom_step(3)-.5d0)+1+nghostcells
      if (j>=1.and.j<=size(off_cache_layer,1).and.k>=1.and.k<=size(off_cache_layer,2)) then
        slot=1+modulo(layer-1,off_cache_slots)
        if (off_cache_layer(j,k,slot)==layer) then
          if (all(off_cache_angles(:,j,k,slot)==[theta,phi])) then
            field=off_cache_value(:,j,k,slot)
            return
          end if
        end if
        field=off_field(layer,theta,phi)
        off_cache_value(:,j,k,slot)=field
        off_cache_angles(:,j,k,slot)=[theta,phi]
        off_cache_layer(j,k,slot)=layer
        return
      end if
    end if
    field=off_field(layer,theta,phi)
  end function off_field_cached

  subroutine project_legacy_ghost(ixI^L,ixO^L,w)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(inout) :: w(ixI^S,nw)
    double precision :: field(3), bmag, mv
    integer :: ix^D
    {do ix^DB=ixOmin^DB,ixOmax^DB\}
      field=w(ix^D,mag(1:3))
      bmag=norm2(field)
      mv=w(ix^D,mom(1))
      if (bmag>1.d-14) then
        w(ix^D,mom)=mv*(field(1)/bmag)*(field/bmag)
      else
        w(ix^D,mom)=0.d0
      end if
      if (.not.mhd_internal_e) w(ix^D,p_)=w(ix^D,p_)+0.5d0*sum(w(ix^D,mom(2:3))**2)/w(ix^D,rho_)
    {end do\}
  end subroutine project_legacy_ghost

  logical function radial_candidate(side)
    integer,intent(in) :: side
    radial_candidate=wind_mode>=2.and.(side==1.or.synthetic)
  end function radial_candidate

  logical function angular_native(pos)
    double precision,intent(in) :: pos(:)
    ! At a Yin-Yang angular edge the physical radial closure precedes the
    ! final donor exchange. Never read an as-yet undefined angular ghost.
    angular_native=pos(2)>=xprobmin2.and.pos(2)<=xprobmax2.and.pos(3)>=xprobmin3.and.pos(3)<=xprobmax3
  end function angular_native

  logical function wind_state_valid(q)
    double precision,intent(in) :: q(9)
    wind_state_valid=.false.
    if (.not.all(ieee_is_finite(q))) return
    wind_state_valid=q(1)>small_density.and.q(5)>small_pressure
  end function wind_state_valid

  subroutine wind_read_primitive(raw, q)
    double precision,intent(in) :: raw(:)
    double precision,intent(out) :: q(9)
    double precision :: e
    q=raw(wind_order)
    if (q(1)<=0.d0) return
    q(2:4)=q(2:4)/q(1)
    e=q(5)
    if (.not.mhd_internal_e) e=e-0.5d0*(q(1)*sum(q(2:4)**2)+sum(q(6:8)**2))
    q(5)=(phys_gamma-1.d0)*e
  end subroutine wind_read_primitive

  subroutine spectral_at(qi,bn,side,spectrum)
    double precision,intent(in) :: qi(9),bn,side
    type(wind_spectrum),intent(out) :: spectrum
    double precision :: tolerance
    if (.not.wind_state_valid(qi)) return
    spectrum%side=side
    spectrum%bn=bn
    call mhd_characteristic_basis(qi([1,2,3,4,5,7,8]),bn,phys_gamma,spectrum%r,spectrum%l,spectrum%lambda)
    tolerance=1.d-7*maxval(abs(spectrum%lambda))
    spectrum%n_in=count(side*spectrum%lambda < -tolerance)
    spectrum%valid=.true.
  end subroutine spectral_at

  pure double precision function activation(value,lo,hi)
    double precision,intent(in) :: value,lo,hi
    double precision :: x
    x=max(0.d0,min(1.d0,(value-lo)/(hi-lo)))
    activation=x*x*(3.d0-2.d0*x)
  end function activation

  subroutine choose_radial(qref,qi,ri,spectrum,qo,reason,n_in,rcond,weight)
    double precision,intent(in) :: qref(9),qi(9),ri(9)
    type(wind_spectrum),intent(in) :: spectrum
    double precision,intent(out) :: qo(9),rcond,weight
    integer,intent(out) :: reason,n_in
    double precision :: delta(7),q(7),q_physical(7),q_open(7),br
    double precision :: field_norm, field_ratio, margin, tolerance, align, field(3), target_field(3)

    qo=qref
    reason=char_ok
    rcond=0.d0
    weight=0.d0
    n_in=spectrum%n_in
    if (.not.spectrum%valid) then
      reason=char_positivity
      return
    end if
    q=qref([1,2,3,4,5,7,8])
    delta=qi([1,2,3,4,5,7,8])-ri([1,2,3,4,5,7,8])
    associate(r=>spectrum%r,l=>spectrum%l,lam=>spectrum%lambda,side=>spectrum%side)
    call mhd_characteristic_open(q,delta,r,l,lam,side,q_open)
    qo([1,2,3,4,5,7,8])=q_open
    if (.not.wind_state_valid(qo)) then
      qo=qref
      reason=char_positivity
      return
    end if
    if (wind_mode/=3) return

    br=spectrum%bn
    field_norm=norm2([br,qi(7:8)])
    field_ratio=abs(br)/max(tiny(1.d0),field_norm)
    if (field_norm<=1.d-5.or.field_ratio<=1.d-4) then
      reason=char_field
      return
    end if
    tolerance=1.d-7*maxval(abs(lam))
    margin=minval(abs(lam))
    if (n_in/=4.or.margin<=tolerance) then
      reason=char_count
      return
    end if
    call mhd_characteristic_constraints(q,delta,qo(6),r,l,lam,side,small_density,small_pressure, &
      q_physical,reason,n_in,rcond)
    if (reason/=char_ok) return
    field=[qo(6),q_physical(6:7)]
    target_field=qref(6:8)
    align=abs(dot_product(target_field,field))/(norm2(target_field)*norm2(field))
    weight=min(activation(margin,tolerance,10.d0*tolerance),activation(field_norm,1.d-5,1.d-4), &
        activation(field_ratio,1.d-4,1.d-3),activation(rcond,1.d-8,1.d-7),activation(align,0.1d0,0.2d0))
    qo([1,2,3,4,5,7,8])=q_open+weight*(q_physical-q_open)
    if (weight<1.d0) reason=char_blended
    end associate
  end subroutine choose_radial

  subroutine wind_radial_ghost(qt,ixI^L,ixO^L,iB,w,x)
    integer,intent(in) :: ixI^L,ixO^L,iB
    double precision,intent(in) :: qt,x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    double precision :: qi(9),ri(9),qg(9),rg(9),rf(9),pos(3),sgn,ch,wp,wm,rcond,weight,started
    integer :: i,j,k,inside,reason,nin
    logical :: enabled,has_donor
    type(wind_spectrum) :: spectrum
    if (iB>2) return
    if (measure) started=MPI_WTIME()
    enabled=radial_candidate(iB)
    sgn=dble(2*iB-3)
    inside=ixOmax1+1
    if (iB==2) inside=ixOmin1-1
    ch=cmax_global
    if (enabled) ghost_ch=ch
    do k=ixOmin3,ixOmax3
      do j=ixOmin2,ixOmax2
        pos=x(inside,j,k,:)
        call wind_background(pos,ri)
        qi=ri
        has_donor=angular_native(pos)
        if (enabled.and.has_donor) call wind_read_primitive(w(inside,j,k,:),qi)
        pos(1)=merge(xprobmin1,xprobmax1,iB==1)
        call wind_background(pos,rf)
        if (enabled.and.has_donor) call spectral_at(qi,rf(6),sgn,spectrum)
        wp=0.d0
        if (enabled.and.ch>0.d0.and.wind_state_valid(qi)) wp=qi(9)+sgn*ch*(qi(6)-ri(6))
        wm=0.d0
        if(fix_face_br) wm=wp
        do i=ixOmin1,ixOmax1
          call wind_background(x(i,j,k,:),rg)
          qg=rg
          if (enabled.and.has_donor) then
            call choose_radial(rg,qi,ri,spectrum,qg,reason,nin,rcond,weight)
            if(diagnostics.or.measure) ghost_calls(reason)=ghost_calls(reason)+1_int64
          end if
          if(enabled.and.ch>0.d0) then
            qg(6)=rg(6)+sgn*(wp-wm)/(2.d0*ch)
            qg(9)=0.5d0*(wp+wm)
          end if
          if (source_compat.and.iB==1.and.has_donor) call apply_acoustic_memory(qg,w(inside,j,k,sound_history))
          w(i,j,k,wind_order)=qg
          if (source_compat) w(i,j,k,sound_history)=0.d0
        end do
      end do
    end do
    call phys_to_conserved(ixI^L,ixO^L,w,x)
    if (measure) then
      ghost_seconds=ghost_seconds+MPI_WTIME()-started
      ghost_layers=ghost_layers+int((ixOmax1-ixOmin1+1)*(ixOmax2-ixOmin2+1)*(ixOmax3-ixOmin3+1),int64)
    end if
  end subroutine wind_radial_ghost

  subroutine wind_face_pre(ixI^L,ixO^L,qt,wLC,wRC,wLp,wRp,s,idir)
    integer,intent(in) :: ixI^L,ixO^L,idir
    double precision,intent(in) :: qt
    double precision,intent(inout) :: wLC(ixI^S,nw),wRC(ixI^S,nw),wLp(ixI^S,nw),wRp(ixI^S,nw)
    type(state) :: s
    double precision :: pos(3), qi(9),qo(9),qtarget(9),raw(9),ch,sgn,rcond,started,weight
    integer :: i,j,k,side,reason,nin
    type(wind_spectrum) :: spectrum
    logical :: enable,trace
    ! The complete primary state, including the acoustic memory tracer,
    ! is exchanged by the overset solver and written to the checkpoint.
    ! Zero its two Riemann inputs so it has no flux or HLL diffusion.
    if (source_compat) then
      wLp(ixO^S,sound_history)=0.d0
      wRp(ixO^S,sound_history)=0.d0
      wLC(ixO^S,sound_history)=0.d0
      wRC(ixO^S,sound_history)=0.d0
    end if
    if (idir/=1) return
    ch=cmax_global
    trace=trace_step(qt)
    do side=1,2
      if (.not.s%is_physical_boundary(side)) cycle
      enable=radial_candidate(side)
      if (.not.enable.and..not.trace) cycle
      if (measure) started=MPI_WTIME()
      i=merge(ixOmin1,ixOmax1,side==1)
      sgn=dble(2*side-3)
      do k=ixOmin3,ixOmax3
        do j=ixOmin2,ixOmax2
          pos=s%x(i,j,k,:)
          pos(1)=merge(xprobmin1,xprobmax1,side==1)
          call wind_background(pos,qtarget)
          if (side==1) then
            qi=wRp(i,j,k,wind_order)
            raw=wLp(i,j,k,wind_order)
          else
            qi=wLp(i,j,k,wind_order)
            raw=wRp(i,j,k,wind_order)
          end if
          qo=raw
          reason=char_ok
          nin=0
          rcond=0.d0
          weight=0.d0
          if(trace) call write_wind_face(qt,side,0,pos,s%surfaceC(i,j,k,1),qi,qtarget,raw,[0.d0,0.d0,0.d0,0.d0, &
            0.d0,0.d0,0.d0,0.d0,0.d0],reason,nin,rcond,weight)
          if (enable) then
            call spectral_at(qi,qtarget(6),sgn,spectrum)
            call choose_radial(qtarget,qi,qtarget,spectrum,qo,reason,nin,rcond,weight)
            if(diagnostics.or.measure) face_calls(reason)=face_calls(reason)+1_int64
            if (source_compat.and.side==1) call apply_acoustic_memory(qo,s%w(i+1,j,k,sound_history))
            call mhd_glm_exterior(sgn,ch,qtarget(6),qi(6),qi(9),qo(6),qo(9),fix_face_br)
            if(side==1) then
              wLp(i,j,k,wind_order)=qo
              wLC(i,j,k,wind_order)=qo
              call phys_to_conserved(ixI^L,i,j,k,i,j,k,wLC,s%x)
            else
              wRp(i,j,k,wind_order)=qo
              wRC(i,j,k,wind_order)=qo
              call phys_to_conserved(ixI^L,i,j,k,i,j,k,wRC,s%x)
            end if
          end if
          if(trace) call write_wind_face(qt,side,1,pos,s%surfaceC(i,j,k,1),qi,qtarget,qo,[0.d0,0.d0,0.d0,0.d0, &
            0.d0,0.d0,0.d0,0.d0,0.d0],reason,nin,rcond,weight)
        end do
      end do
      if (measure) face_seconds=face_seconds+MPI_WTIME()-started
    end do
  end subroutine wind_face_pre

  subroutine wind_face_post(ixI^L,ixO^L,qt,wLC,wRC,wLp,wRp,s,idir)
    integer,intent(in) :: ixI^L,ixO^L,idir
    double precision,intent(in) :: qt
    double precision,intent(inout) :: wLC(ixI^S,nw),wRC(ixI^S,nw),wLp(ixI^S,nw),wRp(ixI^S,nw)
    type(state) :: s
    double precision :: pos(3),qi(9),qo(9),target(9)
    integer :: i,j,k,side
    if (idir/=1.or..not.trace_step(qt)) return
    do side=1,2
      if (.not.s%is_physical_boundary(side)) cycle
      i=merge(ixOmin1,ixOmax1,side==1)
      do k=ixOmin3,ixOmax3
        do j=ixOmin2,ixOmax2
          pos=s%x(i,j,k,:)
          pos(1)=merge(xprobmin1,xprobmax1,side==1)
          call wind_background(pos,target)
          if(side==1) then
            qi=wRp(i,j,k,wind_order)
            qo=wLp(i,j,k,wind_order)
          else
            qi=wLp(i,j,k,wind_order)
            qo=wRp(i,j,k,wind_order)
          end if
          call write_wind_face(qt,side,2,pos,s%surfaceC(i,j,k,1),qi,target,qo,[0.d0,0.d0,0.d0,0.d0, &
            0.d0,0.d0,0.d0,0.d0,0.d0],0,0,0.d0,0.d0)
        end do
      end do
    end do
  end subroutine wind_face_post

  subroutine wind_hll_post(ixI^L,ixO^L,qt,f,s,idir)
    integer,intent(in) :: ixI^L,ixO^L,idir
    double precision,intent(in) :: qt,f(ixI^S,nwflux)
    type(state),intent(in) :: s
    double precision :: pos(3), z(9)
    integer :: i,j,k,side
    if (source_compat) then
      if (any(f(ixO^S,sound_history)/=0.d0)) call mpistop('acoustic memory has a nonzero HLL flux')
    end if
    if (idir/=1.or..not.trace_step(qt)) return
    z=0.d0
    do side=1,2
      if (.not.s%is_physical_boundary(side)) cycle
      i=merge(ixOmin1,ixOmax1,side==1)
      do k=ixOmin3,ixOmax3
        do j=ixOmin2,ixOmax2
          pos=s%x(i,j,k,:)
          pos(1)=merge(xprobmin1,xprobmax1,side==1)
          call write_wind_face(qt,side,3,pos,s%surfaceC(i,j,k,1),z,z,z,f(i,j,k,wind_order),0,0,0.d0,0.d0)
        end do
      end do
    end do
  end subroutine wind_hll_post

  logical function trace_step(qt)
    double precision,intent(in) :: qt
    trace_step=.false.
    if (.not.diagnostics.or.qt>trace_end) return
    if (trace_interval<=0.d0) then
      trace_step=.true.
    else
      trace_step=modulo(qt+1.d-13,trace_interval)<=max(dt,1.d-13)
    end if
  end function trace_step

  subroutine write_wind_face(qt,side,phase,pos,area,qi,target,qo,flux,reason,nin,rcond,weight)
    double precision,intent(in) :: qt,pos(3),area,qi(9),target(9),qo(9),flux(9),rcond,weight
    integer,intent(in) :: side,phase,reason,nin
    write(face_unit) dble(it),qt,dble(phase),dble(side),dble(yy_patch),pos,area,cmax_global, &
      dble(nin),dble(reason),rcond,weight,qi,target,qo,flux
  end subroutine write_wind_face

  subroutine open_wind_diagnostics
    character(len=72) :: name
    if (diagnostics) then
      write(name,'(a,i1,a,i5.5,a)') 'faces-p',yy_patch,'-r',mype,'.bin'
      open(newunit=face_unit,file=name,form='unformatted',access='stream',status='replace')
      write(name,'(a,i1,a,i5.5,a)') 'probes-p',yy_patch,'-r',mype,'.bin'
      open(newunit=sample_unit,file=name,form='unformatted',access='stream',status='replace')
    end if
    if (measure.or.diagnostics) then
      write(name,'(a,i1,a,i5.5,a)') 'timing-p',yy_patch,'-r',mype,'.dat'
      open(newunit=perf_unit,file=name,status='replace')
      write(perf_unit,'(a)') '# it t whole_s ghost_s face_s waitall_s ghost_n ghost[0:5] face[0:5]'
    end if
  end subroutine open_wind_diagnostics

  subroutine wind_process(iit,qt)
    integer,intent(in) :: iit
    double precision,intent(in) :: qt
    integer :: n,g,i,j,k
    logical :: refresh
    double precision :: started,q(9),target(9),pos(3),basis(3,3),selection
    double precision :: divb(ixG^T)

    call sample_initial_boundaries(iit,qt)
    if (perf_unit/=0.and.last_step/=iit) then
      started=MPI_WTIME()
      if(last_step>=0) write(perf_unit,'(*(es24.16,1x))') dble(iit),qt,started-last_wall,ghost_seconds, &
        face_seconds,mpi_wait_seconds,dble(ghost_layers),dble(ghost_calls),dble(face_calls)
      last_wall=started
      last_step=iit
      ghost_seconds=0.d0
      face_seconds=0.d0
      mpi_wait_seconds=0.d0
      ghost_layers=0_int64
      ghost_calls=0_int64
      face_calls=0_int64
    end if
    refresh=wind_mode>=2.and.cmax_global>0.d0.and.cmax_global/=ghost_ch
    if (.not.refresh.and..not.diagnostics) return
    do n=1,igridstail
      g=igrids(n)
      block=>ps(g)
      ^D&dxlevel(^D)=rnode(rpdx^D_,g);
      if (refresh) then
        if (radial_candidate(1).and.block%is_physical_boundary(1)) &
          call wind_radial_ghost(qt,ixG^LL,ixGlo1,ixMlo2,ixMlo3,ixMlo1-1,ixMhi2,ixMhi3,1,block%w,block%x)
        if (radial_candidate(2).and.block%is_physical_boundary(2)) &
          call wind_radial_ghost(qt,ixG^LL,ixMhi1+1,ixMlo2,ixMlo3,ixGhi1,ixMhi2,ixMhi3,2,block%w,block%x)
      end if
      if (.not.diagnostics.or..not.synthetic) cycle
      if (cmax_global<=0.d0.or.probe_radius<block%x(ixMlo1,ixMlo2,ixMlo3,1)-dxlevel(1).or. &
          probe_radius>block%x(ixMhi1,ixMlo2,ixMlo3,1)+dxlevel(1)) cycle
      call get_normalized_divb(block%w,ixG^LL,ixM^LL,divb)
      selection=0.65d0*hypot(dxlevel(2),dxlevel(3))
      do k=ixMlo3,ixMhi3
        do j=ixMlo2,ixMhi2
          call spherical_basis_at(block%x(ixMlo1,j,k,:),basis)
          if (norm2(basis(:,1)-pulse_position)>selection) cycle
          do i=ixMlo1,ixMhi1
            pos=block%x(i,j,k,:)
            if (abs(pos(1)-probe_radius)>1.1d0*dxlevel(1)) cycle
            call wind_read_primitive(block%w(i,j,k,:),q)
            call wind_background(pos,target)
            write(sample_unit) dble(iit),qt,dble(yy_patch),pos,basis(:,1),q,target,divb(i,j,k),cmax_global
          end do
        end do
      end do
    end do
  end subroutine wind_process
  ! Polytropic transcritical Parker solution with p=K*rho**gamma.
  subroutine parker_once(r,velocity,density,pressure)
    double precision,intent(in) :: r
    double precision,intent(out) :: velocity,density,pressure
    double precision :: gm1,cs2,vc,scale,center,lo,hi,mid,e0
    integer :: iteration
    gm1=phys_gamma-1.d0
    cs2=0.5d0*parker_gm/parker_rc
    vc=sqrt(cs2)
    scale=vc*(parker_rc/r)**2
    center=vc*(parker_rc/r)**(2.d0*gm1/(2.d0+gm1))
    e0=(0.5d0+1.d0/gm1)*cs2-parker_gm/parker_rc
    if (abs(r-parker_rc)<=1.d-8*parker_rc) then
      velocity=vc
    else
      if (r<parker_rc) then
        hi=center
        lo=0.5d0*hi
        do while (bernoulli(lo)<0.d0)
          lo=0.5d0*lo
        end do
      else
        lo=center
        hi=2.d0*lo
        do while (bernoulli(hi)<0.d0)
          hi=2.d0*hi
        end do
      end if
      do iteration=1,56
        mid=0.5d0*(lo+hi)
        if ((bernoulli(mid)>0.d0).eqv.(r<parker_rc)) then
          lo=mid
        else
          hi=mid
        end if
      end do
      velocity=0.5d0*(lo+hi)
    end if
    density=parker_rhoc*scale/velocity
    pressure=cs2*density*(density/parker_rhoc)**gm1/phys_gamma
  contains
    double precision function bernoulli(v)
      double precision,intent(in) :: v
      bernoulli=0.5d0*v*v+cs2*(scale/v)**gm1/gm1-parker_gm/r-e0
    end function bernoulli
  end subroutine parker_once

  subroutine setup_parker_cache
    integer :: i
    double precision :: dx
    ! Uniform radial geometry in the test. Midpoints and centers share this cache.
    parker_cache_count=2*domain_nx1+4*nghostcells+1
    allocate(parker_cache_r(parker_cache_count),parker_cache_v(parker_cache_count), &
             parker_cache_d(parker_cache_count),parker_cache_p(parker_cache_count))
    dx=(xprobmax1-xprobmin1)/domain_nx1
    do i=1,parker_cache_count
      parker_cache_r(i)=xprobmin1+0.5d0*dx*(i-1-2*nghostcells)
      if(parker_cache_r(i)<=0.d0) call mpistop('radial ghost extends to invalid Parker radius')
      call parker_once(parker_cache_r(i),parker_cache_v(i),parker_cache_d(i),parker_cache_p(i))
    end do
  end subroutine setup_parker_cache

  subroutine parker_primitive(r,v,d,p)
    double precision,intent(in) :: r
    double precision,intent(out) :: v,d,p
    integer :: i
    i=nint((r-parker_cache_r(1))/(parker_cache_r(2)-parker_cache_r(1)))+1
    if(i>=1.and.i<=parker_cache_count) then
      if(abs(r-parker_cache_r(i))<=1.d-11) then
        v=parker_cache_v(i)
        d=parker_cache_d(i)
        p=parker_cache_p(i)
        return
      end if
    end if
    call parker_once(r,v,d,p)
  end subroutine parker_primitive

  subroutine spherical_basis_at(pos,basis)
    double precision,intent(in) :: pos(3)
    double precision,intent(out) :: basis(3,3)
    integer :: patch
    patch=0
    if(yinyang_enabled) patch=yy_patch
    call yy_basis(pos(2),pos(3),patch,basis)
  end subroutine spherical_basis_at

  subroutine synthetic_initial(ixI^L,ixO^L,w,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    integer :: ix^D, mode
    double precision :: base(9), q(7), rot(3,3), normal(3), patch_basis(3,3)
    double precision :: global_y(3), e1(3), z, taper, pos(3), field(3), velocity(3)
    double precision :: rw(7,7), lw(7,7), lambda(7), delta(7), background(9), bn
    double precision :: b_cart(3), orientation
    logical :: radial

    radial=abs(pulse_angle)<=epsilon(1.d0)
    e1=cross3([0.d0,0.d0,1.d0],pulse_position)
    if (norm2(e1)<1.d-8) e1=[1.d0,0.d0,0.d0]-pulse_position(1)*pulse_position
    e1=e1/norm2(e1)
    normal=cos(pulse_angle)*pulse_position+sin(pulse_angle)*e1
    global_y=cross3(normal,e1)
    global_y=global_y/norm2(global_y)
    rot(:,1)=normal
    rot(:,2)=cross3(global_y,normal)
    rot(:,3)=global_y
    {do ix^DB=ixOmin^DB,ixOmax^DB\}
      pos=x(ix^D,:)
      call wind_background(pos,base)
      if (pulse_amplitude/=0.d0) then
        if (radial) then
          z=(pos(1)-pulse_center)/pulse_width
          taper=1.d0
        else
          call spherical_basis_at(pos,patch_basis)
          z=dot_product(normal,pos(1)*patch_basis(:,1)-pulse_center*pulse_position)/pulse_width
          taper=exp(-sum((patch_basis(:,1)-pulse_position)**2)/pulse_angular_width**2)
        end if
        if (abs(z)<0.5d0.and.taper>1.d-10) then
          if (radial) then
            delta=0.d0
            delta(1)=base(1)*pulse_amplitude*cos(dpi*z)**4
            delta(2)=-sqrt(phys_gamma*base(5)/base(1))*delta(1)/base(1)
            delta(5)=phys_gamma*base(5)*delta(1)/base(1)
            base([1,2,3,4,5,7,8])=base([1,2,3,4,5,7,8])+delta
          else
            velocity=matmul(transpose(rot),matmul(patch_basis,base(2:4)))
            field=matmul(transpose(rot),matmul(patch_basis,base(6:8)))
            background=[base(1),velocity,base(5),field,0.d0]
            q=background([1,2,3,4,5,7,8])
            bn=background(6)
            call mhd_characteristic_basis(q,bn,phys_gamma,rw,lw,lambda)
            mode=pulse_family
            delta=rw(:,mode)/maxval(abs(rw(:,mode)))
            orientation=delta(1)
            if (mode==2.or.mode==6) orientation=dot_product(delta(3:4),[-field(3),field(2)])
            if (abs(orientation)<1.d-12) orientation=delta(maxloc(abs(delta),dim=1))
            delta=delta*sign(1.d0,orientation)*pulse_amplitude*taper*cos(dpi*z)**4
            base(1)=base(1)+delta(1)
            base(2:4)=base(2:4)+matmul(transpose(patch_basis),matmul(rot,delta(2:4)))
            base(5)=base(5)+delta(5)
            b_cart=matmul(rot,[0.d0,delta(6:7)])
            base(6:8)=base(6:8)+matmul(transpose(patch_basis),b_cart)
          end if
        end if
      end if
      w(ix^D,wind_order)=base
    {end do\}
    if (source_compat) w(ixO^S,sound_history)=0.d0
    call phys_to_conserved(ixI^L,ixO^L,w,x)
  end subroutine synthetic_initial

  pure function cross3(a,b) result(c)
    double precision,intent(in) :: a(3),b(3)
    double precision :: c(3)
    c=[a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1)]
  end function cross3

  ! The stored incoming acoustic amplitude evolves with the same SSPRK
  ! stages as the MHD fields and is included in a synthetic checkpoint.
  subroutine radial_acoustic_source(qdt,ixI^L,ixO^L,iw^LIM,qtC,wCT,qt,w,x)
    integer,intent(in) :: ixI^L,ixO^L,iw^LIM
    double precision,intent(in) :: qdt,qtC,qt,wCT(ixI^S,nw),x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    double precision :: q(9),q0(9),v,rho,p,a,dr,dv,da,dj,cross,cself,fraction,wminus
    integer :: i,j,k

    if (.not.block%is_physical_boundary(1)) return
    i=ixOmin1
    dr=xprobmin1
    call parker_primitive(dr,v,rho,p)
    a=sqrt(phys_gamma*p/rho)
    if (abs(v)>=a) return
    dv=v*(2.d0*a*a/dr-parker_gm/dr**2)/(v*v-a*a)
    da=0.5d0*(phys_gamma-1.d0)*a*(-2.d0/dr-dv/v)
    dj=dv+2.d0*da/(phys_gamma-1.d0)
    cross=-0.25d0*(3.d0-phys_gamma)*dj-(a-0.5d0*(phys_gamma-1.d0)*v)/dr
    cself=-0.25d0*(1.d0+phys_gamma)*dj-(a+0.5d0*(phys_gamma-1.d0)*v)/dr
    fraction=(a-v)/(2.d0*a)
    do k=ixOmin3,ixOmax3
      do j=ixOmin2,ixOmax2
        call wind_read_primitive(wCT(i,j,k,:),q)
        if (.not.wind_state_valid(q)) cycle
        call wind_background(x(i,j,k,:),q0)
        wminus=q(2)-q0(2)-(q(5)-q0(5))/sqrt(phys_gamma*q0(1)*q0(5))
        w(i,j,k,sound_history)=w(i,j,k,sound_history)+qdt*fraction* &
          (cross*wminus+cself*wCT(i,j,k,sound_history))
      end do
    end do
  end subroutine radial_acoustic_source

  subroutine apply_acoustic_memory(q,amplitude)
    double precision,intent(inout) :: q(9)
    double precision,intent(in) :: amplitude
    double precision :: a,delta_rho,delta_p
    a=sqrt(phys_gamma*q(5)/q(1))
    delta_rho=0.5d0*q(1)*amplitude/a
    delta_p=0.5d0*q(1)*a*amplitude
    if (.not.ieee_is_finite(amplitude)) return
    if (q(1)+delta_rho<=small_density.or.q(5)+delta_p<=small_pressure) return
    q(1)=q(1)+delta_rho
    q(2)=q(2)+0.5d0*amplitude
    q(5)=q(5)+delta_p
  end subroutine apply_acoustic_memory
end module mod_usr

subroutine MPI_Waitall(count,requests,statuses,ierr)
  use mpi, only: MPI_WTIME,MPI_STATUS_SIZE
  use mod_usr, only: measure,mpi_wait_seconds
  implicit none
  integer,intent(in) :: count
  integer,intent(inout) :: requests(*)
  integer,intent(out) :: statuses(MPI_STATUS_SIZE,*),ierr
  double precision :: start
  if(measure) start=MPI_WTIME()
  call PMPI_Waitall(count,requests,statuses,ierr)
  if(measure) mpi_wait_seconds=mpi_wait_seconds+MPI_WTIME()-start
end subroutine MPI_Waitall
