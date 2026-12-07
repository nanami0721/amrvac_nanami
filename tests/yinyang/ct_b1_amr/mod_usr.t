module mod_usr
  use mod_mhd
  use mod_b0, only: b1_add_background, b1_remove_background, b1_rebuild_from_faces
  use mod_forest, only: refine,coarsen,sfc,Morton_stop
  use mod_errest, only: errest
  use mod_functions_bfield, only: get_total_bfield
  use mod_geometry, only: curlvector
  use mod_physics, only: phys_get_pthermal,phys_to_conserved,phys_total_energy,phys_step_boundary
  use mod_yinyang, only: yy_basis, yy_ct_ghost_plan, yy_prepare_ct_ghosts
  implicit none
  private
  public :: usr_init
  double precision :: frozen_fraction=0.d0,field_scale=1.d0,current_threshold=1.d0
  integer :: rank,layout=0,cutoff_grid=-1,flag_phase=0
  logical :: write_raw=.true.
contains
  subroutine usr_init()
    integer :: n
    namelist /b1_amr_test/ frozen_fraction,layout,field_scale,write_raw,current_threshold
    do n=1,size(par_files)
      open(unitpar,file=trim(par_files(n)),status='old')
      read(unitpar,b1_amr_test,end=10)
10    close(unitpar)
    end do
    call MPI_COMM_RANK(MPI_COMM_WORLD,rank,ierrmpi)
    call set_coordinate_system('yinyang')
    call mhd_activate()
    usr_init_one_grid=>initial
    usr_init_vector_potential=>potential
    usr_refine_grid=>flags
    usr_var_for_errest=>current_indicator
    usr_after_refine=>after_regrid
    usr_process_adv_global=>before_regrid
    usr_process_global=>initial_report
  end subroutine

  subroutine initial(ixI^L,ixO^L,w,x)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(inout) :: w(ixI^S,nw)
    double precision,intent(in) :: x(ixI^S,ndim)
    integer :: ix^D
    double precision :: frame(3,3),v(3),cart(3)
    w(ixO^S,rho_)=1.d0
    {do ix^DB=ixOmin^DB,ixOmax^DB\}
      call yy_basis(x(ix^D,2),x(ix^D,3),yy_patch,frame)
      cart=x(ix^D,1)*frame(:,1)
      w(ix^D,p_)=1.d0+0.008d0*cos(3.d0*cart(1))*sin(4.d0*cart(2))
      v=[0.01d0,-0.02d0,0.03d0]
      w(ix^D,mom(:))=matmul(transpose(frame),v)
    {end do\}
    call b_from_vector_potential(block%ixGs^L,ixI^L,ixO^L,block%ws,x)
    call mhd_face_to_center(ixO^L,block)
    call phys_to_conserved(ixI^L,ixO^L,w,x)
    if(mhd_b1_split) then
      block%B01s=frozen_fraction*block%ws
      call b1_rebuild_from_faces(block)
      call b1_remove_background(ixI^L,ixO^L,w,block%B01)
      block%ws=block%ws-block%B01s
    end if
  end subroutine

  ! A linear part plus a spatially varying component of vector potential.
  ! B=curl(A) is analytic and divergence-free. Its nonconstant current makes
  ! the extra Lohner variable informative without imposing current on w.
  subroutine potential(ixI^L,ixO^L,x,a,idir)
    integer,intent(in) :: ixI^L,ixO^L,idir
    double precision,intent(in) :: x(ixI^S,ndim)
    double precision,intent(out) :: a(ixI^S)
    integer :: ix^D
    double precision :: frame(3,3),r(3),cart(3)
    {do ix^DB=ixOmin^DB,ixOmax^DB\}
      call yy_basis(x(ix^D,2),x(ix^D,3),yy_patch,frame)
      r=x(ix^D,1)*frame(:,1)
      cart=0.5d0*[-0.01d0*r(3)-0.03d0*r(2), &
        0.03d0*r(1)-0.02d0*r(3),0.02d0*r(2)+0.01d0*r(1)]
      cart(3)=cart(3)+0.006d0*sin(3.d0*r(1))*cos(2.d0*r(2))
      a(ix^D)=field_scale*dot_product(cart,frame(:,idir))
    {end do\}
  end subroutine

  subroutine current_indicator(ixI^L,ixO^L,ivar,w,x,var)
    integer,intent(in) :: ixI^L,ixO^L,ivar
    double precision,intent(in) :: w(ixI^S,nw),x(ixI^S,ndim)
    double precision,intent(out) :: var(ixI^S)
    call current_magnitude(ixI^L,ixO^L,w,var)
  end subroutine

  subroutine current_magnitude(ixI^L,ixO^L,w,var)
    integer,intent(in) :: ixI^L,ixO^L
    double precision,intent(in) :: w(ixI^S,nw)
    double precision,intent(out) :: var(ixI^S)
    double precision :: b(ixI^S,3),j(ixI^S,3)
    integer :: ixC^L,idmin,ix^D,jx^D
    ixCmin^D=max(ixOmin^D,ixImin^D+1);
    ixCmax^D=min(ixOmax^D,ixImax^D-1);
    call get_total_bfield(block,ixI^L,ixI^L,w,b)
    ^D&dxlevel(^D)=rnode(rpdx^D_,block%igrid);
    call curlvector(b,ixI^L,ixC^L,j,idmin,1,3)
    var=0.d0
    where(sum(b(ixC^S,:)**2,dim=ndim+1)>tiny(one))
      var(ixC^S)=sqrt(sum(j(ixC^S,:)**2,dim=ndim+1)/sum(b(ixC^S,:)**2,dim=ndim+1))
    end where
    ! The outermost stored ghosts have no centered curl stencil. Extend the
    ! nearest evaluable value so the extra Lohner slot has no artificial jump.
    {do ix^DB=ixOmin^DB,ixOmax^DB\}
      jx^D=max(ixCmin^D,min(ixCmax^D,ix^D));
      if({ix^D/=jx^D|.or.}) var(ix^D)=var(jx^D)
    {end do\}
  end subroutine

  subroutine flags(g,level,ixI^L,ixO^L,qt,w,x,want_refine,want_coarsen)
    integer,intent(in) :: g,level,ixI^L,ixO^L
    double precision,intent(in) :: qt,w(ixI^S,nw),x(ixI^S,ndim)
    integer,intent(inout) :: want_refine,want_coarsen
    double precision :: j(ixI^S)
    integer :: u
    logical :: refine_here,coarsen_here
    character(len=48) :: path
    if(layout==1.or.layout==2) then
      call current_magnitude(ixI^L,ixO^L,w,j)
      refine_here=refine(g,mype)
      coarsen_here=coarsen(g,mype)
      if(layout==2) then
        refine_here=level<refine_max_level.and.maxval(j(ixO^S))>current_threshold
        coarsen_here=level>1.and.maxval(j(ixO^S))<half*current_threshold
        if(refine_here) want_refine=1
        if(coarsen_here) want_coarsen=1
      end if
      write(path,'(a,i0,a)') 'flags-rank-',rank,'.txt'
      open(newunit=u,file=path,status='unknown',position='append')
      write(u,'(8(i0,1x),2(l1,1x),es24.16)') &
        flag_phase,it,yy_patch,level,node(pig1_,g),node(pig2_,g),node(pig3_,g),rank, &
        refine_here,coarsen_here,maxval(j(ixO^S))
      close(u)
      if(it==0) then
        want_refine=-1
        want_coarsen=-1
      end if
      return
    end if
    want_refine=-1
    want_coarsen=-1
    if(it>=4) then
      if(level>1) want_coarsen=1
      return
    end if
    if(it/=1.or.yy_patch/=0.or.level>=refine_max_level) return
    ! Promote the last root leaf owned by the first patch rank and an
    ! independent angular-seam leaf. Morton balancing then moves children.
    if(npe>1.and.cutoff_grid>0.and.mype==0.and.g==cutoff_grid) want_refine=1
    if(node(pig1_,g)==1.and.node(pig2_,g)==1.and. &
       rnode(rpxmin3_,g)<=-0.015d0.and.rnode(rpxmax3_,g)>-0.015d0) want_refine=1
  end subroutine

  subroutine initial_report(iit,qt)
    integer,intent(in) :: iit
    double precision,intent(in) :: qt
    logical,save :: wrote=.false.
    if(iit/=0.or.wrote) return
    if(npe>1.and.yy_patch==0) cutoff_grid=sfc(1,Morton_stop(0)-2)
    wrote=.true.
    call dump_state('initial',0,qt)
  end subroutine

  subroutine before_regrid(iit,qt)
    integer,intent(in) :: iit
    double precision,intent(in) :: qt
    integer :: n,g
    if(layout==3.and.iit==0.and.mhd_b1_split) then
      ! Test the genuinely zero evolved face state during the regrid. Rebase
      ! the completed step at the same physical state, then call the real
      ! pressure-triggered refresh just before AMRVAC changes the topology.
      do n=1,igridstail
        g=igrids(n)
        call b1_add_background(ixG^LL,ixG^LL,ps(g)%w,ps(g)%B01)
        ps(g)%ws=ps(g)%ws+ps(g)%B01s
        ps(g)%B01s=zero
        call b1_rebuild_from_faces(ps(g))
      end do
      call phys_step_boundary()
      do n=1,igridstail
        if(any(ps(igrids(n))%ws/=zero)) call mpistop('B1 AMR fixture needs an actual refresh before promotion')
      end do
    end if
    call dump_state('before',iit+1,qt+dt)
  end subroutine

  subroutine after_regrid(n_coarsen,n_refine)
    integer,intent(in) :: n_coarsen,n_refine
    integer :: u
    character(len=48) :: path
    write(path,'(a,i0,a)') 'regrid-rank-',rank,'.txt'
    open(newunit=u,file=path,status='unknown',position='append')
    write(u,'(5(i0,1x))') it,rank,yy_patch,n_coarsen,n_refine
    close(u)
    call dump_state('after',it,global_time)
    if((layout==0.or.layout==3).and.it==1) call report_mixed_seam()
    if((layout==1.or.layout==2).and.it==0) then
      refine=.false.
      coarsen=.false.
      flag_phase=1
      call errest
      call dump_state('refresh-before',0,global_time)
      if(associated(phys_step_boundary)) call phys_step_boundary()
      refine=.false.
      coarsen=.false.
      flag_phase=2
      call errest
      call dump_state('refresh-after',0,global_time)
      flag_phase=0
      refine=.false.
      coarsen=.false.
    end if
  end subroutine

  subroutine report_mixed_seam()
    type(yy_ct_ghost_plan) :: plan
    integer :: u,t,g,l,levels(2)
    character(len=48) :: path
    write(path,'(a,i0,a)') 'seam-rank-',rank,'.txt'
    open(newunit=u,file=path,status='replace')
    write(u,'(a)') '# patch level ir itheta iphi world_rank i j k axis donor_min donor_max'
    do l=1,refine_max_level
      call yy_prepare_ct_ghosts(plan,ps,level=l)
      do t=1,size(plan%receivers,2)
        levels=plan%donor_level_range(:,t)
        if(any(levels<1).or.all(levels==l)) cycle
        g=plan%receivers(1,t)
        write(u,'(12(i0,1x))') yy_patch,l,node(pig1_,g),node(pig2_,g),node(pig3_,g),rank, &
          plan%receivers(2:5,t),levels
      end do
    end do
    close(u)
  end subroutine

  subroutine dump_state(phase,iit,qt)
    character(len=*),intent(in) :: phase
    integer,intent(in) :: iit
    double precision,intent(in) :: qt
    integer :: u,f,c,n,g,i,j,k,nface,lo(3),hi(3),key(5),ixO^L
    character(len=72) :: path
    double precision :: p(ixG^T),v(ixG^T,3),current(ixG^T),e,b,fr,area,div,frozen_b(3)
    logical :: raw
    raw=(write_raw.and.(iit==0.or.iit==1.or.iit==4)).or.index(phase,'refresh-')==1
    write(path,'(a,a,a,i0,a,i0,a)') 'leaves-',phase,'-',iit,'-rank-',rank,'.txt'
    open(newunit=u,file=path,status='replace')
    if(raw) then
      write(path,'(a,a,a,i0,a,i0,a)') 'faces-',phase,'-',iit,'-rank-',rank,'.txt'
      open(newunit=f,file=path,status='replace')
      write(path,'(a,a,a,i0,a,i0,a)') 'cells-',phase,'-',iit,'-rank-',rank,'.txt'
      open(newunit=c,file=path,status='replace')
      write(f,'(a)') '# patch level ir itheta iphi axis i j k world_rank area evolved frozen total'
      write(c,'(a)') '# patch level ir itheta iphi i j k world_rank x1 x2 x3 volume rho p e_native e_total ' // &
        'B(1:3) |J|/|B| divB frozen(1:3) evolved(1:3) momentum(1:3)'
    end if
    write(u,'(a)') '# patch level ir itheta iphi world_rank local_grid time'
    ixO^L=ixM^LL;
    do n=1,igridstail
      g=igrids(n)
      block=>ps(g)
      key=[yy_patch,node(plevel_,g),node(pig1_,g),node(pig2_,g),node(pig3_,g)]
      write(u,'(7(i0,1x),es24.16)') key,rank,g,qt
      if(.not.raw) cycle
      call phys_get_pthermal(block%w,block%x,ixG^LL,ixO^L,p)
      call get_total_bfield(block,ixG^LL,ixO^L,block%w,v)
      call current_magnitude(ixG^LL,ixO^L,block%w,current)
      do k=ixMlo3,ixMhi3
        do j=ixMlo2,ixMhi2
          do i=ixMlo1,ixMhi1
            e=block%w(i,j,k,e_)
            if(phys_total_energy) then
              e=e+half*(sum(v(i,j,k,:)**2)-sum(block%w(i,j,k,mag(:))**2))
            else
              e=e+half*sum(v(i,j,k,:)**2)+half*sum(block%w(i,j,k,mom(:))**2)/block%w(i,j,k,rho_)
            end if
            div=cell_divergence(i,j,k)
            frozen_b=0.d0
            if(mhd_b1_split) frozen_b=block%B01(i,j,k,:)
            write(c,'(9(i0,1x),22(es24.16,1x))') key,i,j,k,rank,block%x(i,j,k,:), &
              block%dvolume(i,j,k),block%w(i,j,k,rho_),p(i,j,k),block%w(i,j,k,e_),e,v(i,j,k,:),current(i,j,k),div, &
              frozen_b,block%w(i,j,k,mag(:)),block%w(i,j,k,mom(:))
          end do
        end do
      end do
      hi=[ixMhi1,ixMhi2,ixMhi3]
      do nface=1,3
        lo=[ixMlo1,ixMlo2,ixMlo3]
        lo(nface)=lo(nface)-1
        do k=lo(3),hi(3)
          do j=lo(2),hi(2)
            do i=lo(1),hi(1)
              b=block%ws(i,j,k,nface)
              fr=0.d0
              if(mhd_b1_split) fr=block%B01s(i,j,k,nface)
              area=block%surfaceC(i,j,k,nface)
              write(f,'(10(i0,1x),4(es24.16,1x))') key,nface,i,j,k,rank,area,b,fr,b+fr
            end do
          end do
        end do
      end do
    end do
    close(u)
    if(raw) then
      close(f)
      close(c)
    end if
  end subroutine

  double precision function cell_divergence(i,j,k) result(div)
    integer,intent(in) :: i,j,k
    integer :: d,q(3)
    div=0.d0
    do d=1,3
      q=[i,j,k]
      q(d)=q(d)-1
      div=div+face_flux(i,j,k,d)-face_flux(q(1),q(2),q(3),d)
    end do
    div=div/block%dvolume(i,j,k)
  end function

  double precision function face_flux(i,j,k,d) result(flux)
    integer,intent(in) :: i,j,k,d
    flux=block%ws(i,j,k,d)
    if(mhd_b1_split) flux=flux+block%B01s(i,j,k,d)
    flux=flux*block%surfaceC(i,j,k,d)
  end function
end module mod_usr
