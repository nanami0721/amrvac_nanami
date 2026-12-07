! Test-only forced refinement, owner/readback snapshots and wall samples.
module mod_usr
  use mod_mhd
  use mod_wind_case, only: initialize_case,atmosphere,field,variant,off_layout,off_audit,off_restart_audit, &
    off_regression,report_health
  use mod_mhd_ct_radial_wall, only: ct_wall_total,ct_wall_characteristic_delta,ct_wall_reference, &
    ct_wall_limited_calls
  use mod_forest, only: Morton_start,Morton_stop,sfc_to_igrid
  use mod_input_output, only: write_snapshot
  use mod_functions_bfield, only: get_divb
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: usr_init
  logical :: readback_written=.false.
contains
  subroutine usr_init()
    call initialize_case(.true.)
    if(off_layout/=0) usr_refine_grid=>off_refinement
    if(off_audit.or.off_restart_audit) usr_after_refine=>off_after_regrid
    if(off_audit.or.off_restart_audit.or.off_regression) usr_process_global=>check
  end subroutine

  subroutine check_parker_reference()
    double precision :: speed,density,pressure
    call atmosphere%reference_state(speed,density,pressure)
    if(abs(speed*unit_velocity/1.d5-72.091d0)>.02d0) call mpistop('0415 Parker reference speed regression')
  end subroutine

  subroutine off_refinement(g,level,ixI^L,ixO^L,qt,w,x,refine,coarsen)
    integer,intent(in) :: g,level,ixI^L,ixO^L
    double precision,intent(in) :: qt,w(ixI^S,nw),x(ixI^S,ndim)
    integer,intent(inout) :: refine,coarsen
    double precision :: t,p
    refine=-1;coarsen=-1
    if(off_layout==0) return
    if(off_layout==2.and.it>=3) then
      if(level>1) coarsen=1
      return
    end if
    if(level>=refine_max_level.or.yy_patch/=0) return
    t=0.5d0*(rnode(rpxmin2_,g)+rnode(rpxmax2_,g))
    p=0.5d0*(rnode(rpxmin3_,g)+rnode(rpxmax3_,g))
    if(rnode(rpxmin1_,g)<=5.d0.and.rnode(rpxmax1_,g)>5.d0) then
      if(t>1.25d0.and.t<1.56d0.and.abs(p+0.375d0)<0.54d0) refine=1
    end if
    if(node(pig1_,g)/=1.or.node(pig2_,g)/=1.or.abs(p)>0.8d0) return
    if(off_layout==1.or.it>=1) refine=1
  end subroutine

  subroutine off_after_regrid(n_coarsen,n_refine)
    integer,intent(in) :: n_coarsen,n_refine
    if(mype==0) write(*,'(a,5(1x,i0))') 'OFF_AMR_REGRID',it,yy_patch,levmax,n_refine,n_coarsen
  end subroutine

  subroutine check_off_wall(iteration)
    integer,intent(in) :: iteration
    integer :: n,g,c,i,j,k,a,jj,kk,u,lo(2),ixO^L,counts(refine_max_level),sumcounts(refine_max_level)
    integer(kind=8) :: saved_limits
    double precision :: br(ixMlo2:ixMhi2,ixMlo3:ixMhi3),dq(ixGlo2:ixGhi2,ixGlo3:ixGhi3,7)
    double precision :: r,v,rho,p,b(3),target(3),ref(7),q(7),value,error,cell_calc(3)
    double precision :: max_local(5),max_world(5),divb(ixG^T)
    character(len=64) :: name
    counts=0;max_local=zero;saved_limits=ct_wall_limited_calls
    write(name,'(a,i0,a,i0,a)') 'off-wall-',iteration,'-rank-',yy_world_rank,'.txt'
    open(newunit=u,file=name,status='replace')
    write(u,'(2a)') '# patch level ir itheta iphi c i j k area evolved frozen ', &
      'physical expected'
    a=ixMlo1
    do n=1,igridstail
      g=igrids(n)
      if(node(pig1_,g)/=1) cycle
      block=>ps(g)
      associate(s=>ps(g))
        counts(s%level)=counts(s%level)+1
        if(variant==3) call ct_wall_characteristic_delta(s,.false.,dq)
        call field%read_inner_radial(s,br)
        do k=ixMlo3,ixMhi3
          do j=ixMlo2,ixMhi2
            value=ct_wall_total(s,a-1,j,k,1,.false.)
            max_local(1)=max(max_local(1),abs(value-br(j,k))*s%surfaceC(a-1,j,k,1))
            call sample(1,a-1,j,k,value,br(j,k))
          end do
        end do
        do c=2,3
          lo=[ixGlo2,ixGlo3];lo(c-1)=lo(c-1)-1
          do k=lo(2),ixGhi3
            do j=lo(1),ixGhi2
              do i=ixGlo1,a-1
                if(variant==2) then
                  r=ct_wall_total(s,a,j,k,c,.false.)
                else if(variant==3) then
                  r=field%wall_value(s,j,k,c)+half*(dq(max(j,ixGlo2),max(k,ixGlo3),c+4) &
                    +dq(min(j+merge(1,0,c==2),ixGhi2),min(k+merge(1,0,c==3),ixGhi3),c+4))
                else
                  if(i/=a-1) cycle
                  r=field%wall_value(s,j,k,c)
                end if
                value=ct_wall_total(s,i,j,k,c,.false.)
                max_local(2)=max(max_local(2),abs(value-r))
                call sample(c,i,j,k,value,r)
              end do
            end do
          end do
        end do
        do i=ixGlo1,a-1
          call atmosphere%state_at(s%x(i,ixMlo2,ixMlo3,1),v,rho,p)
          do k=ixGlo3,ixGhi3
            do j=ixGlo2,ixGhi2
              if(s%w(i,j,k,rho_)<=zero.or.s%w(i,j,k,e_)<=zero) &
                call mpistop('nonpositive 0415 radial ghost density or pressure')
              b=s%w(i,j,k,mag(:))+s%B01(i,j,k,:)
              target=[v,zero,zero]
              if(variant==3) then
                call ct_wall_reference(s,j,k,ct_wall_total(s,a-1,j,k,1,.false.),v,rho,p,ref)
                q=ref+dq(j,k,:)
                target=q(2:4)
              else if(variant/=0) then
                if(maxval(abs(b))>tiny(one)) target=v*b(1)*b/dot_product(b,b)
              end if
              error=maxval(abs(target-s%w(i,j,k,mom(:))/s%w(i,j,k,rho_)))
              max_local(3)=max(max_local(3),error)
              cell_calc(1)=half*(ct_wall_total(s,i,j,k,1,.false.)*s%surfaceC(i,j,k,1) &
                +ct_wall_total(s,i-1,j,k,1,.false.)*s%surfaceC(i-1,j,k,1))/s%surface(i,j,k,1)
              do c=2,3
                jj=j-merge(1,0,c==2);kk=k-merge(1,0,c==3)
                cell_calc(c)=half*(ct_wall_total(s,i,j,k,c,.false.)*s%surfaceC(i,j,k,c) &
                  +ct_wall_total(s,i,jj,kk,c,.false.)*s%surfaceC(i,jj,kk,c))/s%surface(i,j,k,c)
              end do
              max_local(4)=max(max_local(4),maxval(abs(cell_calc-b)))
            end do
          end do
        end do
        ixO^L=ixG^LL;ixOmax1=a-1
        call get_divb(s%w,ixG^LL,ixO^L,divb)
        max_local(5)=max(max_local(5),maxval(abs(divb(ixO^S))))
      end associate
    end do
    ct_wall_limited_calls=saved_limits
    close(u)
    call MPI_ALLREDUCE(max_local,max_world,5,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierrmpi)
    call MPI_ALLREDUCE(counts,sumcounts,refine_max_level,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierrmpi)
    if(yy_world_rank==0) write(*,'(a,2(1x,i0),*(1x,g0))') 'OFF_AMR_WALL',iteration,refine_max_level,sumcounts,max_world
    if(any(.not.ieee_is_finite(max_world)).or.any(max_world(1:4)>1.d-9)) &
      call mpistop('OFF AMR physical wall consistency check failed')
    if(max_world(5)>1.d-8) call mpistop('OFF AMR radial halo divergence check failed')
  contains
    subroutine sample(c,i,j,k,value,reference)
      integer,intent(in) :: c,i,j,k
      double precision,intent(in) :: value,reference
      write(u,'(9(i0,1x),5(es24.16,1x))') yy_patch,block%level,node(pig1_,g),node(pig2_,g),node(pig3_,g), &
        c,i,j,k,block%surfaceC(i,j,k,c),block%ws(i,j,k,c),block%B01s(i,j,k,c),value,reference
    end subroutine
  end subroutine

  subroutine record_owners(iteration,tag)
    integer,intent(in) :: iteration
    character(len=*),intent(in) :: tag
    integer :: u,m,g
    character(len=80) :: name
    write(name,'(a,a,a,i0,a,i0,a)') 'off-owner-',tag,'-',iteration,'-rank-',yy_world_rank,'.txt'
    open(newunit=u,file=name,status='replace',action='write')
    do m=Morton_start(mype),Morton_stop(mype)
      g=sfc_to_igrid(m)
      write(u,'(6(i0,1x))') yy_patch,node(plevel_,g),node(pig1_,g),node(pig2_,g),node(pig3_,g),yy_world_rank
    end do
    close(u)
  end subroutine

  subroutine write_restart_readback(iteration)
    integer,intent(in) :: iteration
    integer :: saved_index
    character(len=len(base_filename)) :: saved_base
    saved_base=base_filename
    saved_index=snapshotnext
    base_filename='off-readback_yin'
    if(yy_patch==1) base_filename='off-readback_yang'
    snapshotnext=iteration
    call write_snapshot
    snapshotnext=saved_index
    base_filename=saved_base
    call record_owners(iteration,'readback')
  end subroutine

  subroutine check(it,qt)
    integer,intent(in) :: it
    double precision,intent(in) :: qt
    if(it==0.and.off_regression) call check_parker_reference()
    if(off_restart_audit) then
      ! The first restart hook runs just after native read and before getbc.
      if(restart_from_file/=undefined.and..not.readback_written) then
        call write_restart_readback(it)
        readback_written=.true.
        return
      end if
      call record_owners(it,'step')
    end if
    if(off_audit) call check_off_wall(it)
    call report_health(it,off_audit)
  end subroutine
end module mod_usr
