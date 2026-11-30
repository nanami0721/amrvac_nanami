module mod_usr
  use mod_mhd
  use mod_mhd_phys, only: mhd_hollweg_heat_flux,mhd_internal_e
  use mod_yinyang, only: yy_basis
  use mod_physics, only: phys_get_flux,phys_to_conserved,phys_to_primitive
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: usr_init

  double precision, parameter :: alpha=1.05d0, rh=5.d0, helium=0.1d0
  double precision, parameter :: cart_v(3)=[0.04d0,-0.07d0,0.03d0]
  double precision, parameter :: cart_b(3)=[0.2d0,0.1d0,-0.3d0]

contains

  subroutine usr_init()
    unit_length=6.957d10
    unit_temperature=1.d6
    unit_numberdensity=1.d8
    call set_coordinate_system('yinyang')
    call mhd_activate()
    usr_init_one_grid=>initial
    usr_init_vector_potential=>potential
    usr_ct_preserves_cell_state=.true.
    usr_set_wLR=>check_reconstructed_normal
    usr_fv_stage_diagnostic=>check_first_stage
    usr_process_global=>diagnose
  end subroutine

  subroutine initial(ixI^L,ixO^L,w,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(inout) :: w(ixI^S,nw)
    integer :: i,j,k
    double precision :: frame(3,3), r

    w(ixO^S,:)=0.d0
    do k=ixOmin3,ixOmax3
      do j=ixOmin2,ixOmax2
        call yy_basis(x(ixOmin1,j,k,2),x(ixOmin1,j,k,3),yy_patch,frame)
        do i=ixOmin1,ixOmax1
          r=x(i,j,k,1)
          w(i,j,k,rho_)=1.d0
          w(i,j,k,mom(:))=matmul(transpose(frame),cart_v)
          w(i,j,k,p_)=pressure(frame(:,1),r)
          w(i,j,k,qpar_)=parallel_flux(frame(:,1))
        end do
      end do
    end do
    call b_from_vector_potential(block%ixGs^L,ixI^L,ixO^L,block%ws,x)
    call mhd_face_to_center(ixO^L,block)
    call phys_to_conserved(ixI^L,ixO^L,w,x)
  end subroutine

  subroutine potential(ixI^L,ixO^L,x,a,idir)
    integer,intent(in) :: ixI^L,ixO^L,idir
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(out) :: a(ixI^S)
    double precision :: frame(3,3),r(3),cart(3)
    integer :: ix^D

    {do ix^DB=ixOmin^DB,ixOmax^DB\}
      call yy_basis(x(ix^D,2),x(ix^D,3),yy_patch,frame)
      r=x(ix^D,1)*frame(:,1)
      ! A = B cross r / 2 gives a constant Cartesian B before discretization.
      cart=0.5d0*[cart_b(2)*r(3)-cart_b(3)*r(2), &
        cart_b(3)*r(1)-cart_b(1)*r(3),cart_b(1)*r(2)-cart_b(2)*r(1)]
      a(ix^D)=dot_product(cart,frame(:,idir))
    {end do\}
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

  pure function analytic_flux(r,p,q,bn,vn,enabled) result(f)
    double precision,intent(in) :: r,p,q,bn,vn
    logical,intent(in) :: enabled
    double precision :: f,weight
    f=q*bn
    if(.not.enabled) return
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

  subroutine check_reconstructed_normal(ixI^L,ixO^L,qt,wLC,wRC,wLp,wRp,s,idir)
    integer,intent(in) :: ixI^L,ixO^L,idir
    double precision,intent(in) :: qt
    double precision,intent(inout) :: wLC(ixI^S,nw),wRC(ixI^S,nw),wLp(ixI^S,nw),wRp(ixI^S,nw)
    type(state) :: s

    if(any(wLp(ixO^S,mag(idir))/=s%ws(ixO^S,idir)).or. &
       any(wRp(ixO^S,mag(idir))/=s%ws(ixO^S,idir))) &
      call mpistop('CT did not supply the reconstructed normal field')
  end subroutine

  pure function ideal_energy_flux(w,wc,d,internal) result(f)
    double precision,intent(in) :: w(:),wc(:)
    integer,intent(in) :: d
    logical,intent(in) :: internal
    double precision :: f

    f=w(mom(d))*wc(e_)
    if(internal) return
    f=f+w(mom(d))*(w(p_)+0.5d0*sum(w(mag(:))**2))-w(mag(d))*sum(w(mom(:))*w(mag(:)))
  end function

  subroutine diagnose(iit,qt)
    integer,intent(in) :: iit
    double precision,intent(in) :: qt
    integer :: g,n,i,j,k,d,lo(3),hi(3),p(3),neighbor(3),bi(3),face,c
    integer :: counts(3,2),world_counts(3,2)
    double precision :: prim(ixG^T,nw),w(ixG^T,nw),wc(ixG^T,nw),flux(ixG^T,nwflux)
    double precision :: coord(3),frame(3,3),r,ideal,expected,delta,rat,bt(3),q,pth,vn,bn
    double precision :: squares(3,2),world_squares(3,2),maxima(3,2),world_maxima(3,2),normal_delta,world_normal
    logical :: enabled, seam, exact

    if(.not.time_advance.or.iit/=0) return
    enabled=mhd_hollweg_heat_flux
    lo=[ixMlo1,ixMlo2,ixMlo3]
    hi=[ixMhi1,ixMhi2,ixMhi3]
    counts=0
    squares=0.d0
    maxima=0.d0
    normal_delta=0.d0
    c=yy_patch+1
    rat=(xprobmax1/xprobmin1)**(1.d0/domain_nx1)
    do n=1,igridstail
      g=igrids(n)
      block=>ps(g)
      bi=[node(pig1_,g),node(pig2_,g),node(pig3_,g)]
      prim=block%w
      call phys_to_primitive(ixG^LL,ixG^LL,prim,block%x)
      do d=1,3
        do k=lo(3)-kr(d,3),hi(3)
          do j=lo(2)-kr(d,2),hi(2)
            do i=lo(1)-kr(d,1),hi(1)
              p=[i,j,k]
              neighbor=p+kr(d,1:3)
              face=(bi(d)-1)*(hi(d)-lo(d)+1)+p(d)-lo(d)+1
              seam=(d==2.and.(face==0.or.face==domain_nx2)).or. &
                   (d==3.and.(face==0.or.face==domain_nx3))
              exact=all(p==lo)
              if(.not.seam.and..not.exact) cycle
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
              expected=analytic_flux(r,pth,q,bn,vn,enabled)

              if(exact) then
                w(i,j,k,:)=0.d0
                w(i,j,k,rho_)=1.d0
                w(i,j,k,p_)=pth
                w(i,j,k,mom(:))=matmul(transpose(frame),cart_v)
                w(i,j,k,mag(:))=matmul(transpose(frame),cart_b)
                w(i,j,k,qpar_)=q
                wc(i,j,k,:)=w(i,j,k,:)
                call phys_to_conserved(ixG^LL,i,j,k,i,j,k,wc,block%x)
                call phys_get_flux(wc,w,block%x,ixG^LL,i,j,k,i,j,k,d,flux)
                ideal=ideal_energy_flux(w(i,j,k,:),wc(i,j,k,:),d,mhd_internal_e)
                delta=abs(flux(i,j,k,e_)-ideal-expected)
                if(.not.ieee_is_finite(delta).or.delta>2.d-13.or.flux(i,j,k,qpar_)/=0.d0) &
                  call mpistop('CT analytic oblique heat flux mismatch')
                counts(1,c)=counts(1,c)+1
                squares(1,c)=squares(1,c)+delta**2
                maxima(1,c)=max(maxima(1,c),delta)
              end if

              if(.not.seam) cycle
              ! Assemble a centered state from the active cell and actual donor ghost.
              w(i,j,k,:)=0.5d0*(prim(i,j,k,:)+prim(neighbor(1),neighbor(2),neighbor(3),:))
              normal_delta=max(normal_delta,abs(w(i,j,k,mag(d))-block%ws(i,j,k,d)))
              w(i,j,k,mag(d))=block%ws(i,j,k,d)
              bt=w(i,j,k,mag(:))
              wc(i,j,k,:)=w(i,j,k,:)
              call phys_to_conserved(ixG^LL,i,j,k,i,j,k,wc,block%x)
              call phys_get_flux(wc,w,block%x,ixG^LL,i,j,k,i,j,k,d,flux)
              ideal=ideal_energy_flux(w(i,j,k,:),wc(i,j,k,:),d,mhd_internal_e)
              delta=abs(flux(i,j,k,e_)-ideal-analytic_flux(r,w(i,j,k,p_),w(i,j,k,qpar_), &
                       bt(d)/sqrt(sum(bt**2)),w(i,j,k,mom(d)),enabled))
              if(.not.ieee_is_finite(delta).or.delta>2.d-13) call mpistop('CT seam used the wrong heat flux')
              delta=abs(flux(i,j,k,e_)-ideal-expected)
              counts(d,c)=counts(d,c)+1
              squares(d,c)=squares(d,c)+delta**2
              maxima(d,c)=max(maxima(d,c),delta)
            end do
          end do
        end do
      end do
    end do
    call MPI_ALLREDUCE(counts,world_counts,6,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierrmpi)
    call MPI_ALLREDUCE(squares,world_squares,6,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierrmpi)
    call MPI_ALLREDUCE(maxima,world_maxima,6,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierrmpi)
    call MPI_ALLREDUCE(normal_delta,world_normal,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierrmpi)
    if(any(world_counts==0)) call mpistop('empty CT Hollweg face probe')
    if(yy_world_rank==0) then
      do c=1,2
        do d=1,3
          write(*,'(a,3(1x,i0),2(1x,es24.16e3))') 'CT HOLLWEG FACE',c,d,world_counts(d,c), &
            sqrt(world_squares(d,c)/world_counts(d,c)),world_maxima(d,c)
        end do
      end do
      write(*,'(a,1x,es24.16e3)') 'CT HOLLWEG NORMAL',world_normal
    end if
  end subroutine
end module
