module mod_usr
  use mod_mhd
  use mod_yinyang, only: yy_basis
  use mod_physics, only: phys_get_flux,phys_to_conserved,phys_to_primitive
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: usr_init

  double precision, parameter :: alpha=1.05d0, rh=5.d0, helium=0.1d0
  double precision, parameter :: cart_v(3)=[0.04d0,-0.07d0,0.03d0]
  double precision, parameter :: cart_b(3)=[0.2d0,0.1d0,-0.3d0]
  logical :: probe=.false., localized=.false.
  double precision :: dt_cap=0.d0
contains
  subroutine usr_init()
    character(len=32) :: mode
    integer :: status
    unit_length=6.957d10
    unit_temperature=1.d6
    unit_numberdensity=1.d8
    call set_coordinate_system('yinyang')
    call mhd_activate()
    call get_environment_variable('AMRVAC_HOLLWEG_TEST',mode)
    probe=mode=='probe'
    localized=mode=='localized'
    call get_environment_variable('AMRVAC_HOLLWEG_DT_CAP',mode,status=status)
    if(status==0) read(mode,*) dt_cap
    if(dt_cap>0.d0) usr_get_dt=>cap_timestep
    usr_init_one_grid=>initial
    usr_process_global=>diagnose
    if(localized) usr_fv_stage_diagnostic=>check_first_stage
  end subroutine

  subroutine cap_timestep(w,ixI^L,ixO^L,dtnew,dx^D,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: w(ixI^S,nw),dx^D,x(ixI^S,ndim)
    double precision,intent(inout) :: dtnew
    dtnew=min(dtnew,dt_cap)
  end subroutine

  subroutine initial(ixI^L,ixO^L,w,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    integer :: i,j,k
    double precision :: frame(3,3), r, envelope
    w(ixO^S,:)=0.d0
    do k=ixOmin3,ixOmax3
      do j=ixOmin2,ixOmax2
        call yy_basis(x(ixOmin1,j,k,2),x(ixOmin1,j,k,3),yy_patch,frame)
        do i=ixOmin1,ixOmax1
          r=x(i,j,k,1)
          w(i,j,k,rho_)=1.d0
          if(localized) then
            envelope=0.d0
            if(r>3.d0.and.r<7.d0) envelope=sin(dpi*(r-3.d0)/4.d0)**4
            w(i,j,k,mom(1))=0.15d0*envelope
            w(i,j,k,mag(1))=0.2d0/r**2
            w(i,j,k,p_)=1.d0
          else
            w(i,j,k,mom(:))=matmul(transpose(frame),cart_v)
            w(i,j,k,mag(:))=matmul(transpose(frame),cart_b)
            w(i,j,k,p_)=pressure(frame(:,1),r)
            w(i,j,k,qpar_)=parallel_flux(frame(:,1))
          end if
        end do
      end do
    end do
    call phys_to_conserved(ixI^L,ixO^L,w,x)
  end subroutine

  pure function pressure(radial,r) result(p)
    double precision,intent(in) :: radial(3),r
    double precision :: p
    p=0.8d0+0.05d0*r+0.13d0*radial(1)-0.04d0*radial(3)
  end function

  pure function parallel_flux(radial) result(q)
    double precision,intent(in) :: radial(3)
    double precision :: q
    q=0.011d0*(1.d0+0.1d0*radial(2))
  end function

  pure function analytic_flux(r,p,q,bn,vn) result(f)
    double precision,intent(in) :: r,p,q,bn,vn
    double precision :: f,weight
    weight=rh**2/(r*r+rh**2)
    f=weight*q*bn+(1.d0-weight)*1.5d0*alpha*p*(1.d0+2.d0*helium)/(2.d0+3.d0*helium)*vn
  end function

  ! Independently construct physical normals of the two coordinate charts.
  pure function frame_at(theta,phi,patch) result(frame)
    double precision,intent(in) :: theta,phi
    integer,intent(in) :: patch
    double precision :: frame(3,3), local(3,3)
    local(:,1)=[sin(theta)*cos(phi),sin(theta)*sin(phi),cos(theta)]
    local(:,2)=[cos(theta)*cos(phi),cos(theta)*sin(phi),-sin(theta)]
    local(:,3)=[-sin(phi),cos(phi),0.d0]
    frame=local
    if(patch==1) then
      frame(1,:)=-local(1,:)
      frame(2,:)=local(3,:)
      frame(3,:)=local(2,:)
    end if
  end function

  subroutine check_first_stage(phase,qdt,ixI^L,ixO^L,idims^LIM,f,wold,wnew,x)
    integer,intent(in) :: phase,ixI^L,ixO^L,idims^LIM
    double precision,intent(in) :: qdt,f(ixI^S,nwflux,ndim),wold(ixI^S,nw),wnew(ixI^S,nw),x(ixI^S,ndim)
    double precision :: change, transport
    integer :: i,j,k
    if(it/=0.or.istep/=1.or.phase/=fv_before_sources) return
    if(idimsmin/=1.or.idimsmax/=3) call mpistop('Hollweg stage check requires unsplit finite volume')
    do k=ixOmin3,ixOmax3
      do j=ixOmin2,ixOmax2
        do i=ixOmin1,ixOmax1
          change=wnew(i,j,k,e_)-wold(i,j,k,e_)
          transport=(f(i,j,k,e_,1)-f(i-1,j,k,e_,1)+f(i,j,k,e_,2)-f(i,j-1,k,e_,2)+ &
                     f(i,j,k,e_,3)-f(i,j,k-1,e_,3))/block%dvolume(i,j,k)
          if(.not.ieee_is_finite(change).or.abs(change-transport)>2.d-13) &
            call mpistop('First-stage energy flux divergence mismatch')
        end do
      end do
    end do
  end subroutine

  subroutine diagnose(iit,qt)
    integer,intent(in) :: iit
    double precision,intent(in) :: qt
    integer :: g,n,i,j,k,d,lo(3),hi(3),p(3),neighbor(3),blocks(3),bi(3),face,variant,c,err
    integer :: count_local(2),count_world(2)
    double precision :: prim(ixG^T,nw),w(ixG^T,nw),wc(ixG^T,nw),flux(ixG^T,nwflux)
    double precision :: q,pth,bn,vn,coord(3),frame(3,3),r,ideal,expected,delta,rat
    double precision :: error_local(2),error_world(2),error_sum(2),world_sum(2),bvec(3),factor
    if(.not.time_advance.or.iit/=0.or..not.probe) return
    lo=[ixMlo1,ixMlo2,ixMlo3]
    hi=[ixMhi1,ixMhi2,ixMhi3]
    blocks=[domain_nx1/block_nx1,domain_nx2/block_nx2,domain_nx3/block_nx3]
    error_local=0.d0
    error_sum=0.d0
    count_local=0
    rat=(xprobmax1/xprobmin1)**(1.d0/domain_nx1)
    do n=1,igridstail
      g=igrids(n)
      block=>ps(g)
      bi=[node(pig1_,g),node(pig2_,g),node(pig3_,g)]
      prim=block%w
      call phys_to_primitive(ixG^LL,ixG^LL,prim,block%x)
      do d=1,3
        do k=lo(3)-(kr(d,3)),hi(3)
          do j=lo(2)-(kr(d,2)),hi(2)
            do i=lo(1)-(kr(d,1)),hi(1)
              p=[i,j,k]
              neighbor=p+kr(d,1:3)
              face=(bi(d)-1)*(hi(d)-lo(d)+1)+p(d)-lo(d)+1
              coord=block%x(i,j,k,:)
              if(d==1) then
                coord(1)=xprobmin1*rat**face
              else
                coord(d)=0.5d0*(coord(d)+block%x(neighbor(1),neighbor(2),neighbor(3),d))
              end if
              r=coord(1)
              frame=frame_at(coord(2),coord(3),yy_patch)
              pth=pressure(frame(:,1),r)
              q=parallel_flux(frame(:,1))
              vn=dot_product(frame(:,d),cart_v)
              bn=dot_product(frame(:,d),cart_b)/sqrt(sum(cart_b**2))

              ! One exact face sample per radial grid cell or angular block.
              if(all(p>=lo).and.all(p<=hi).and.j==lo(2).and.k==lo(3)) then
                do variant=1,6
                  factor=1.d0
                  if(variant==2) factor=-1.d0
                  if(variant==3) factor=0.d0
                  if(variant==4) factor=1.d-200
                  bvec=factor*matmul(transpose(frame),cart_b)
                  w(i,j,k,:)=0.d0
                  w(i,j,k,rho_)=1.d0
                  w(i,j,k,p_)=pth
                  w(i,j,k,mom(:))=matmul(transpose(frame),cart_v)
                  w(i,j,k,mag(:))=bvec
                  w(i,j,k,qpar_)=q
                  if(variant==2.or.variant==6) w(i,j,k,qpar_)=-q
                  if(variant==5) w(i,j,k,qpar_)=0.d0
                  wc(i,j,k,:)=w(i,j,k,:)
                  call phys_to_conserved(ixG^LL,i,j,k,i,j,k,wc,block%x)
                  call phys_get_flux(wc,w,block%x,ixG^LL,i,j,k,i,j,k,d,flux)
                  expected=analytic_flux(r,pth,q,bn,vn)
                  if(variant==3.or.variant==5) expected=analytic_flux(r,pth,0.d0,0.d0,vn)
                  if(variant==6) expected=analytic_flux(r,pth,-q,bn,vn)
                  delta=abs(flux(i,j,k,e_)-vn*wc(i,j,k,e_)-expected)
                  if(.not.ieee_is_finite(delta).or.delta>2.d-13) then
                    write(*,*) 'HOLLWEG flux mismatch',variant,d,r,expected,flux(i,j,k,e_)-vn*wc(i,j,k,e_)
                    call mpistop('analytic Hollweg face flux mismatch')
                  end if
                  if(flux(i,j,k,qpar_)/=0.d0) call mpistop('Hollweg changed qpar flux')
                end do
              end if

              if(d==1.or.face/=0.and.face/=blocks(d)*(hi(d)-lo(d)+1)) cycle
              c=yy_patch+1
              ! The seam face uses both the active state and the real exchanged
              ! donor ghost. Central interpolation isolates spatial seam accuracy.
              w(i,j,k,:)=0.5d0*(prim(i,j,k,:)+prim(neighbor(1),neighbor(2),neighbor(3),:))
              wc(i,j,k,:)=w(i,j,k,:)
              call phys_to_conserved(ixG^LL,i,j,k,i,j,k,wc,block%x)
              call phys_get_flux(wc,w,block%x,ixG^LL,i,j,k,i,j,k,d,flux)
              ideal=w(i,j,k,mom(d))*wc(i,j,k,e_)
              expected=analytic_flux(r,pth,q,bn,vn)
              delta=abs(flux(i,j,k,e_)-ideal-expected)
              if(.not.ieee_is_finite(delta)) call mpistop('nonfinite Hollweg seam-face flux')
              error_local(c)=max(error_local(c),delta)
              error_sum(c)=error_sum(c)+delta**2
              count_local(c)=count_local(c)+1
            end do
          end do
        end do
      end do
    end do
    call MPI_ALLREDUCE(error_local,error_world,2,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,err)
    call MPI_ALLREDUCE(error_sum,world_sum,2,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,err)
    call MPI_ALLREDUCE(count_local,count_world,2,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,err)
    if(any(count_world==0)) call mpistop('empty Hollweg face sample')
    if(mype==0.and.yy_patch==0) write(*,'(a,2i8,4es21.12)') 'HOLLWEG SEAM',count_world,sqrt(world_sum/count_world),error_world
  end subroutine
end module
