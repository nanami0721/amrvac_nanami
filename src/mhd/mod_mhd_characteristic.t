module mod_mhd_characteristic
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_comm_lib, only: mpistop
  implicit none
  private
  public :: mhd_characteristic_basis, mhd_characteristic_open
  public :: mhd_characteristic_constraints, mhd_glm_exterior
  integer, parameter, public :: char_ok=0, char_count=1, char_condition=2, char_positivity=3, char_field=4, char_blended=5
contains
  ! Freeze the seven-wave Jacobian in the supplied uniform background.
  ! Coordinates in z are (p'/(rho*a), vx', vy', vz', By'/sqrt(rho),
  ! Bz'/sqrt(rho), (rho'-p'/a**2)/rho). In z the Jacobian is symmetric.
  subroutine mhd_characteristic_basis(q, normal_field, gamma_gas, r, l, lambda)
    double precision, intent(in) :: q(7), normal_field, gamma_gas
    double precision, intent(out) :: r(7,7), l(7,7), lambda(7)
    double precision :: a, root_rho, j(7,7), u(7,7), to_z(7,7), from_z(7,7)
    double precision :: col(7), eigenvalue
    integer :: i, k, kmin

    root_rho=sqrt(q(1))
    a=sqrt(gamma_gas*q(5)/q(1))
    j=0.d0
    j(1,2)=a
    j(2,5:6)=q(6:7)/root_rho
    j(3,5)=-normal_field/root_rho
    j(4,6)=j(3,5)
    j=j+transpose(j)
    call jacobi_symmetric(j,u)
    do i=1,7
      lambda(i)=j(i,i)+q(2)
    end do
    do i=1,6
      kmin=i-1+minloc(lambda(i:7),dim=1)
      if (kmin==i) cycle
      eigenvalue=lambda(i)
      lambda(i)=lambda(kmin)
      lambda(kmin)=eigenvalue
      col=u(:,i)
      u(:,i)=u(:,kmin)
      u(:,kmin)=col
    end do
    to_z=0.d0
    from_z=0.d0
    to_z(1,5)=1.d0/(q(1)*a)
    from_z(5,1)=q(1)*a
    do k=2,4
      to_z(k,k)=1.d0
      from_z(k,k)=1.d0
    end do
    do k=5,6
      to_z(k,k+1)=1.d0/root_rho
      from_z(k+1,k)=root_rho
    end do
    to_z(7,1)=1.d0/q(1)
    to_z(7,5)=-1.d0/(q(1)*a*a)
    from_z(1,7)=q(1)
    from_z(1,1)=q(1)/a
    r=matmul(from_z,u)
    l=matmul(transpose(u),to_z)
  end subroutine mhd_characteristic_basis

  ! Jacobi rotations operate on the symmetric, dimensionless ideal MHD wave
  ! operator. The orthogonal basis remains complete for repeated eigenvalues.
  subroutine jacobi_symmetric(j,u)
    double precision, intent(inout) :: j(7,7)
    double precision, intent(out) :: u(7,7)
    double precision :: tol, maxoff, off, diff, den, t, c, s, aip, aiq
    integer :: i, k, m, p, q

    u=0.d0
    do i=1,7
      u(i,i)=1.d0
    end do
    tol=4.d0*epsilon(1.d0)*max(1.d0,maxval(abs(j)))
    do m=1,400
      maxoff=0.d0
      p=1
      q=2
      do k=2,7
        do i=1,k-1
          if(abs(j(i,k))<=maxoff) cycle
          maxoff=abs(j(i,k))
          p=i
          q=k
        end do
      end do
      if (maxoff<=tol) return
      off=j(p,q)
      diff=0.5d0*(j(q,q)-j(p,p))
      den=abs(diff)+hypot(diff,off)
      t=sign(1.d0,diff)*off/den
      c=1.d0/sqrt(1.d0+t*t)
      s=t*c
      j(p,p)=j(p,p)-t*off
      j(q,q)=j(q,q)+t*off
      j(p,q)=0.d0
      j(q,p)=0.d0
      do i=1,7
        if (i/=p.and.i/=q) then
          aip=j(i,p)
          aiq=j(i,q)
          j(i,p)=c*aip-s*aiq
          j(p,i)=j(i,p)
          j(i,q)=s*aip+c*aiq
          j(q,i)=j(i,q)
        end if
        aip=u(i,p)
        aiq=u(i,q)
        u(i,p)=c*aip-s*aiq
        u(i,q)=s*aip+c*aiq
      end do
    end do
    call mpistop('symmetric characteristic eigensolver did not converge')
  end subroutine jacobi_symmetric

  subroutine mhd_characteristic_open(reference, defect, r, l, lambda, side, result)
    double precision, intent(in) :: reference(7), defect(7), r(7,7), l(7,7), lambda(7), side
    double precision, intent(out) :: result(7)
    double precision :: tolerance, weight(7)
    tolerance=1.d-7*maxval(abs(lambda))
    weight=max(0.d0,min(1.d0,0.5d0+side*lambda/(2.d0*tolerance)))
    result=reference+matmul(r,weight*matmul(l,defect))
  end subroutine mhd_characteristic_open

  ! For four incoming modes, impose prescribed rho and p/rho and two
  ! independent components of v parallel to B. The latter use two
  ! perpendicular directions in Cartesian components of the local frame.
  subroutine mhd_characteristic_constraints(reference, defect, bn, r, l, lambda, side, &
      floor_rho, floor_p, result, reason, n_in, rcond)
    double precision, intent(in) :: reference(7), defect(7), bn, r(7,7), l(7,7), lambda(7), side
    double precision, intent(in) :: floor_rho,floor_p
    double precision, intent(out) :: result(7), rcond
    integer, intent(out) :: reason,n_in
    double precision :: amplitude(7), basis(7,4), h(4,4), rhs(4), step(4), candidate(7), fixed(7)
    double precision :: tolerance, speed(7), bmag, field(3), tangent(3,2), residual, scale(4)
    double precision :: dv(3), db(3), unit_b(3), trial(7), target_t, vf, step_scale
    integer :: indices(7), iter,j,k,axis
    logical :: success

    reason=char_ok
    rcond=0.d0
    speed=side*lambda
    tolerance=1.d-7*maxval(abs(speed))
    n_in=count(speed< -tolerance)
    result=reference
    if (n_in/=4.or.any(abs(speed)<=tolerance)) then
      reason=char_count
      return
    end if
    field=[bn,reference(6:7)]
    bmag=norm2(field)
    if (bmag<1.d-5.or.abs(bn)<1.d-4*bmag) then
      reason=char_field
      return
    end if
    unit_b=field/bmag
    axis=minloc(abs(unit_b),dim=1)
    tangent(:,1)=-unit_b(axis)*unit_b
    tangent(axis,1)=tangent(axis,1)+1.d0
    tangent(:,1)=tangent(:,1)/norm2(tangent(:,1))
    tangent(:,2)=cross(unit_b,tangent(:,1))

    indices=pack([1,2,3,4,5,6,7],speed< -tolerance,vector=[0,0,0,0,0,0,0])
    basis=r(:,indices(:4))
    amplitude=matmul(l,defect)
    amplitude(indices(:4))=0.d0
    fixed=reference+matmul(r,amplitude)
    candidate=fixed
    target_t=reference(5)/reference(1)
    vf=max(1.d-50,maxval(abs(lambda)))
    scale=[reference(1),reference(5),bmag*vf,bmag*vf]
    do iter=1,12
      field=[bn,candidate(6:7)]
      rhs(1)=candidate(1)-reference(1)
      rhs(2)=candidate(5)-target_t*candidate(1)
      rhs(3:4)=matmul(transpose(tangent),cross(candidate(2:4),field))
      rhs=rhs/scale
      do j=1,4
        dv=basis(2:4,j)
        db=[0.d0,basis(6:7,j)]
        h(1,j)=basis(1,j)
        h(2,j)=basis(5,j)-target_t*basis(1,j)
        h(3:4,j)=matmul(transpose(tangent),cross(dv,field)+cross(candidate(2:4),db))
        h(:,j)=h(:,j)/scale
      end do
      call solve4(h,-rhs,step,rcond,success)
      if (.not.success) then
        reason=char_condition
        return
      end if
      residual=maxval(abs(rhs))
      if (residual<=2.d-12) then
        if (candidate(1)<=floor_rho.or.candidate(5)<=floor_p) then
          reason=char_positivity
        else if (norm2(cross(candidate(2:4),field))>5.d-12*scale(3).or. &
                 abs(dot_product(unit_b,field))<0.10d0*norm2(field)) then
          reason=char_condition
        else
          result=candidate
        end if
        return
      end if
      step_scale=1.d0
      do k=0,10
        trial=candidate+step_scale*matmul(basis,step)
        field=[bn,trial(6:7)]
        rhs=[trial(1)-reference(1),trial(5)-target_t*trial(1), &
             matmul(transpose(tangent),cross(trial(2:4),field))]/scale
        if (all(ieee_is_finite(trial)).and.maxval(abs(rhs))<residual) exit
        step_scale=0.5d0*step_scale
      end do
      if (k>10) then
        reason=char_condition
        return
      end if
      candidate=trial
    end do
    reason=char_condition
  end subroutine mhd_characteristic_constraints

  pure function cross(a,b) result(c)
    double precision,intent(in) :: a(3),b(3)
    double precision :: c(3)
    c=[a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1)]
  end function cross

  subroutine solve4(a,b,x,rcond,ok)
    double precision, intent(in) :: a(4,4),b(4)
    double precision, intent(out) :: x(4),rcond
    logical, intent(out) :: ok
    double precision :: aug(4,9), row(9), scale
    integer :: i,j,pivot

    aug(:,1:4)=a
    aug(:,5:8)=0.d0
    aug(:,9)=b
    do i=1,4
      aug(i,4+i)=1.d0
    end do
    scale=maxval(sum(abs(a),dim=2))
    ok=.false.
    rcond=0.d0
    x=0.d0
    do i=1,4
      pivot=i-1+maxloc(abs(aug(i:4,i)),dim=1)
      if (abs(aug(pivot,i))<=16.d0*epsilon(1.d0)*scale) return
      row=aug(pivot,:)
      aug(pivot,:)=aug(i,:)
      aug(i,:)=row/row(i)
      do j=1,4
        if (j==i) cycle
        row=aug(j,:)
        aug(j,:)=row-row(i)*aug(i,:)
      end do
    end do
    rcond=1.d0/(scale*maxval(sum(abs(aug(:,5:8)),dim=2)))
    ok=rcond>=1.d-8
    if (ok) x=aug(:,9)
  end subroutine solve4

  ! Preserve the unconstrained exterior characteristic and set the exterior
  ! incoming one to either zero or the interior outgoing one for fixed Bn.
  subroutine mhd_glm_exterior(side,ch,bg,bin,psi_in,bout,psi_out,fixed)
    double precision, intent(in) :: side,ch,bg,bin,psi_in
    double precision, intent(inout) :: bout,psi_out
    logical, intent(in) :: fixed
    double precision :: wplus,wminus
    if (ch<=0.d0) then
      bout=bg
      psi_out=0.d0
      return
    end if
    wplus=psi_out+side*ch*(bout-bg)
    wminus=0.d0
    if (fixed) wminus=psi_in+side*ch*(bin-bg)
    bout=bg+side*(wplus-wminus)/(2.d0*ch)
    psi_out=0.5d0*(wplus+wminus)
  end subroutine mhd_glm_exterior
end module mod_mhd_characteristic
