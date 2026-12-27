! Standalone machine-readable transport probe. Values are SI and species ordered p,a,e.
program probe
  use mod_hhe_transport
  implicit none
  type(hhe_response) :: c
  double precision :: ti,te,rho,y,g(2),w,drive(3),work(4),tw,mom(3),q(3),ks,ke,ft,qt(3),qw(3),varw
  character(len=8), parameter :: names(4)=[character(len=8)::'kinetic','mass','capacity','ions']
  integer :: i,j,status
  logical :: ok
  do
    read(*,*,iostat=status) ti,te,rho,y,g,w,varw
    if (status<0) exit
    if (status>0) error stop 'probe input'
    call hhe_k04_2t(ti,te,rho,y,20.d0,c,ok)
    if (.not.ok) error stop 'probe response'
    drive=[g,w]
    q=matmul(c%flow,drive)
    do i=1,3
      mom(i)=dot_product(sum(c%force(i,:,:),dim=1),drive)
    end do
    do i=1,4
      call hhe_electron_work(c,g,w,varw,names(i),work(i),tw)
    end do
    call hhe_k04_closure(ti,rho,y,20.d0,g(1),ks,ke,ft,qt,qw,ok)
    if (.not.ok) error stop '1T probe'
    write(*,'(*(es26.17e3,1x))') c%kstar,c%keff,c%exchange,hhe_exchange(ti,te,rho*(1-y)/1.67262192369d-27, &
        rho*y/6.69048769476d-27,20.d0),c%ft,c%flow,c%pair,q,mom,tw,work,ks,ke,ft,qt,qw,c%force
  end do
end program
