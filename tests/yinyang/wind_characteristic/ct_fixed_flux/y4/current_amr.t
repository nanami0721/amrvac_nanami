module mod_usr
  use mod_wind_case, only: initialize_case
  use mod_global_parameters
  use mod_comm_lib, only: mpistop
  use mod_usr_methods, only: usr_refine_grid
  use mod_functions_bfield, only: get_total_bfield
  use mod_geometry, only: curlvector
  use mod_yinyang, only: yy_basis
  implicit none
  private
  public :: usr_init
  double precision :: low_corona_radius=2.5d0
  double precision :: latitude_limit(2)=[75.d0,60.d0], latitude_z(2)
  double precision :: refine_current(2)=[1.d0,0.25d0], coarsen_current=0.125d0
contains
  subroutine usr_init()
    integer :: n,status
    namelist /current_amr/ low_corona_radius,latitude_limit,refine_current,coarsen_current
    call initialize_case(.false.)
    do n=1,size(par_files)
      open(unitpar,file=trim(par_files(n)),status='old')
      read(unitpar,current_amr,iostat=status)
      close(unitpar)
      if(status>0) call mpistop('Invalid current_amr namelist')
    end do
    if(low_corona_radius<=0.or.any(latitude_limit<=0).or.any(latitude_limit>90).or. &
       latitude_limit(1)<latitude_limit(2).or.coarsen_current<=0.or.any(refine_current<=coarsen_current)) &
       call mpistop('Invalid radius, latitude limits or current thresholds for AMR')
    latitude_z=sin(latitude_limit*acos(-1.d0)/180.d0)
    usr_refine_grid=>current_flags
  end subroutine

  subroutine current_flags(g,level,ixI^L,ixO^L,qt,w,x,want_refine,want_coarsen)
    integer,intent(in) :: g,level,ixI^L,ixO^L
    double precision,intent(in) :: qt,w(ixI^S,nw),x(ixI^S,ndim)
    integer,intent(inout) :: want_refine,want_coarsen
    double precision :: b(ixI^S,3),j(ixI^S,3),frame(3,3),width,b2,j2ds2,z
    integer :: idmin,ix^D,cap

    call get_total_bfield(block,ixI^L,ixI^L,w,b)
    ^D&dxlevel(^D)=rnode(rpdx^D_,g);
    call curlvector(b,ixI^L,ixO^L,j,idmin,1,3)
    want_refine=-1
    want_coarsen=-1
    if(level>1) want_coarsen=1
    do ix3=ixOmin3,ixOmax3
      do ix2=ixOmin2,ixOmax2
        call yy_basis(x(ixOmin1,ix2,ix3,2),x(ixOmin1,ix2,ix3,3),yy_patch,frame)
        z=abs(frame(3,1))
        do ix1=ixOmin1,ixOmax1
          cap=1
          if(z<=latitude_z(1)) cap=2
          if(z<=latitude_z(2).and.x(ix^D,1)<=low_corona_radius) cap=3
          if(level>cap) cycle
          width=minval(block%ds(ix^D,1:3))
          b2=sum(b(ix^D,:)**2)
          j2ds2=sum(j(ix^D,:)**2)*width**2
          if(j2ds2>0.d0.or.b2>0.d0) then
            if(j2ds2>=coarsen_current**2*b2) want_coarsen=-1
          end if
          if(level<min(cap,refine_max_level)) then
            if(j2ds2>refine_current(level)**2*b2) then
              want_refine=1
              want_coarsen=-1
              return
            end if
          end if
        end do
      end do
    end do
  end subroutine
end module mod_usr
