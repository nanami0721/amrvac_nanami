module mod_usr
  use mod_mhd
  use mod_b0, only: b1_rebuild_from_faces,b1_remove_background
  use mod_yinyang, only: yy_case_amr_wall_refine
  use mod_polytropic_parker, only: polytropic_parker
  use mod_ct_face_table, only: ct_face_table
  use mod_mhd_ct_radial_wall, only: ct_radial_wall_configure,ct_radial_wall_plasma,ct_wall_characteristic, &
    ct_radial_wall_health,ct_radial_wall_use_evolved_halos
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: usr_init, initialize_case, report_health
  public :: atmosphere, field, variant, off_layout, off_audit, off_restart_audit, off_regression

  type(polytropic_parker) :: atmosphere
  type(ct_face_table) :: field
  integer :: variant=0,off_layout=0
  logical :: off_amr=.false.,off_audit=.false.,off_restart_audit=.false.,off_regression=.false.
  character(len=24) :: wind_inner_bc='legacy'
  character(len=1024) :: face_table_dir='.'
  double precision :: frozen_fraction=0.d0
  double precision :: parker_reference_radius=1.8d0,parker_reference_temperature=2.01d6
  double precision :: parker_reference_density=6.9289614722927535d-3

contains

  subroutine usr_init()
    call initialize_case(.false.)
  end subroutine

  subroutine initialize_case(test_fixture)
    logical,intent(in) :: test_fixture
    integer :: n,status
    namelist /off_init/ variant,wind_inner_bc,off_amr,off_layout,frozen_fraction,off_audit,off_restart_audit, &
      off_regression,face_table_dir,parker_reference_radius,parker_reference_temperature,parker_reference_density
    do n=1,size(par_files)
      open(unitpar,file=trim(par_files(n)),status='old')
      read(unitpar,off_init,iostat=status)
      close(unitpar)
      if(status>0) call mpistop('Invalid off_init namelist: '//trim(par_files(n)))
    end do
    if(.not.test_fixture.and.(off_layout/=0.or.off_audit.or.off_restart_audit.or.off_regression)) &
      call mpistop('OFF refinement and audits require the wall-fixture build')
    if(off_layout<0.or.off_layout>2) call mpistop('Invalid OFF test refinement layout')
    if((off_layout/=0.or.off_audit.or.off_restart_audit).and..not.off_amr) &
      call mpistop('OFF AMR refinement and audits require off_amr=T')

    call set_coordinate_system('yinyang')
    usr_set_parameters=>parameters
    usr_init_one_grid=>initial
    usr_gravity=>gravity
    usr_process_global=>check
    call mhd_activate()
    call ct_radial_wall_configure(variant,off_amr,plasma_at_radius,plasma_at_reference,wall_sample)
    if(off_amr) yy_case_amr_wall_refine=>initialize_refined_wall
  end subroutine

  subroutine parameters()
    ! The old multilevel files supplied neither the source grid nor radial q.
    ! Keep their 0415 validation here for layout-only bundles.
    integer,parameter :: legacy_source_shape(3)=[600,96,280]
    double precision,parameter :: legacy_source_q=1.00385144640014334d0
    double precision,parameter :: gas_r=1.653d4,solar_gm=6.6726d-11*1.989d30
    double precision :: speed,density,pressure
    character(len=4) :: patch

    if(.not.stagger_grid.or..not.mhd_b1_split.or..not.b1_split_zero_potential) &
      call mpistop('OFF wind requires CT and B1 split with zero B00')
    if(variant<0.or.variant>ct_wall_characteristic) call mpistop('Unknown CT wind boundary variant')
    if(variant==ct_wall_characteristic)then
      if(wind_inner_bc/='char_reference') call mpistop('Y3 requires char_reference')
    else
      if(wind_inner_bc/='legacy') call mpistop('Unexpected CT wind inner boundary mode')
    end if
    if(.not.mhd_internal_e.and.(.not.off_amr.or.variant/=0)) &
      call mpistop('OFF wind total energy requires the multilevel Y0 boundary')
    if(.not.ieee_is_finite(frozen_fraction).or.frozen_fraction<zero.or.frozen_fraction>one) &
      call mpistop('Invalid OFF frozen field fraction')
    if(.not.off_amr.and.frozen_fraction/=zero) call mpistop('OFF frozen fraction requires multilevel input')

    unit_length=6.955d10
    unit_numberdensity=1.d9
    unit_temperature=1.d6
    unit_density=1.4d0*1.67262d-24*unit_numberdensity
    unit_pressure=2.3d0*unit_numberdensity*1.3806d-16*unit_temperature
    unit_magneticfield=sqrt(4*dpi*unit_pressure)
    unit_velocity=sqrt(unit_pressure/unit_density)
    unit_time=unit_length/unit_velocity
    call atmosphere%initialize(eos%gamma,parker_reference_radius,parker_reference_density,parker_reference_temperature, &
      unit_temperature,unit_velocity,6.963d8,solar_gm,gas_r)
    call atmosphere%reference_state(speed,density,pressure)
    if(mype==0) write(*,*) '0415 variant, base km/s, time unit s ',variant,speed*unit_velocity/1.d5,unit_time

    patch='yin'
    if(yy_patch==1) patch='yang'
    call field%load(face_table_dir,patch,off_amr,off_amr.or.variant/=2,legacy_source_shape,legacy_source_q)
    if(off_amr.and..not.b1_split_amr) call ct_radial_wall_use_evolved_halos()
  end subroutine

  subroutine initial(ixI^L,ixO^L,w,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    call field%read_block(block)
    call mhd_face_to_center(ixO^L,block)
    call ct_radial_wall_plasma(ixI^L,ixO^L,w,x)
    if(frozen_fraction>zero) then
      block%B01s=frozen_fraction*block%ws
      block%ws=block%ws-block%B01s
      call b1_rebuild_from_faces(block)
      call b1_remove_background(ixI^L,ixO^L,w,block%B01)
    end if
  end subroutine

  subroutine initialize_refined_wall(s)
    type(state),intent(inout) :: s
    double precision :: radial(ixMlo2:ixMhi2,ixMlo3:ixMhi3)
    call field%read_inner_radial(s,radial)
    s%ws(ixMlo1-1,ixMlo2:ixMhi2,ixMlo3:ixMhi3,1)=radial
  end subroutine

  subroutine plasma_at_radius(r,v,rho,p)
    double precision,intent(in) :: r
    double precision,intent(out) :: v,rho,p
    call atmosphere%state_at(r,v,rho,p)
  end subroutine

  subroutine plasma_at_reference(v,rho,p)
    double precision,intent(out) :: v,rho,p
    if(xprobmin1==parker_reference_radius) then
      call atmosphere%reference_state(v,rho,p)
    else
      call atmosphere%state_at(xprobmin1,v,rho,p)
    end if
  end subroutine

  double precision function wall_sample(s,j,k,c) result(value)
    type(state),intent(in) :: s
    integer,intent(in) :: j,k,c
    value=field%wall_value(s,j,k,c)
  end function

  subroutine check(it,qt)
    integer,intent(in) :: it
    double precision,intent(in) :: qt
    call report_health(it,.false.)
  end subroutine

  subroutine report_health(it,force)
    integer,intent(in) :: it
    logical,intent(in) :: force
    if(it>3.and.mod(it,100)/=0.and..not.force) return
    call ct_radial_wall_health(it,'Y3 char_reference face calls, positivity limits ','OFF_CT_ACTIVE_DIVB ')
  end subroutine

  subroutine gravity(ixI^L,ixO^L,w,x,grav)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: w(ixI^S,nw),x(ixI^S,ndim)
    double precision,intent(out) :: grav(ixI^S,ndim)
    grav=0.d0
    grav(ixO^S,1)=-2.74d4*unit_length/unit_velocity**2/x(ixO^S,1)**2
  end subroutine
end module mod_usr
