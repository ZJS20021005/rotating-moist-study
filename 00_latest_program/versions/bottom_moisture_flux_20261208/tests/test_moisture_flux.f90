module param
 implicit none
 integer,parameter :: n1mr=1,n2mr=1,n3mr=8,n3r=9,m3mr=8,m3m=8
 integer :: qvap_bottom_bc=1
 integer :: kmvr(8),kpvr(8),imvr(1)=[1],ipvr(1)=[1],jmvr(1)=[1],jpvr(1)=[1]
 real :: zcr(9),zmr(8),ap3sskr(8),ac3sskr(8),am3sskr(8)
 real :: Sm=.7d0,al=1.d0,dts=.01d0,ga=0.d0,ro=0.d0,kps=1.d0
 real :: dx1qr=0.d0,dx2qr=0.d0,qvapbot=.5d0,qvaptop=.03d0,qfluxbot
end module
module local_arrays
 real :: qvap(1,1,8),rhsr(1,1,8),kpa(1,1,8),hqvap(1,1,8),ruqvap(1,1,8),q2(1,1,8)
end module
module mpi_param
 integer :: kstartr=1,kendr=8,jstartr=1,jendr=1
end module
module mpih
 integer :: MPI_COMM_WORLD=0,ierr=0
end module
subroutine PackZ_UnpackR_refi(a,b)
 real :: a(1,1,8),b(8,1,1)
 b(:,1,1)=a(1,1,:)
end subroutine
subroutine PackR_UnpackZ_refi(a,b)
 real :: a(8,1,1),b(1,1,8)
 b(1,1,:)=a(:,1,1)
end subroutine
subroutine solxri_periodic(a)
 real :: a
end subroutine
subroutine solxrj_periodic(a)
 real :: a
end subroutine
subroutine MPI_ABORT(comm,code,ierr)
 integer :: comm,code,ierr
 print *, 'MPI abort',code
 stop 99
end subroutine
! Standalone Thomas LU replacement for the existing tridiagonal library API.
! The DNS uses its production library implementation; this test isolates assembly.
subroutine ddttrfb(n,l,d,u,info)
 integer :: n,info,i
 real :: l(n-1),d(n),u(n-1)
 info=0
 do i=2,n
  l(i-1)=l(i-1)/d(i-1)
  d(i)=d(i)-l(i-1)*u(i-1)
 enddo
end subroutine
subroutine ddttrsb(trans,n,nrhs,l,d,u,b,ldb,info)
 character :: trans
 integer :: n,nrhs,ldb,info,i
 real :: l(n-1),d(n),u(n-1),b(n)
 info=0
 do i=2,n
  b(i)=b(i)-l(i-1)*b(i-1)
 enddo
 b(n)=b(n)/d(n)
 do i=n-1,1,-1
  b(i)=(b(i)-u(i)*b(i+1))/d(i)
 enddo
end subroutine
program test_flux
 use param
 use local_arrays
 implicit none
 integer :: stretch,variable,fcase,i,j,count
 real :: L(8,8),A(8,8),qold(8),expected(8),forcing(8),residual(8),dz(8),face(7)
 real :: distance,cup,cdown,walltop,step_error,max_error,mass_error,max_mass,steady_error,max_steady
 max_error=0;max_mass=0;max_steady=0;count=0
 do stretch=0,1
  do i=1,9
   zcr(i)=dble(i-1)/8
   if(stretch==1)zcr(i)=(exp(2*zcr(i))-1)/(exp(2.d0)-1)
  enddo
  zmr=.5d0*(zcr(1:8)+zcr(2:9));dz=zcr(2:9)-zcr(1:8)
  do i=1,8
   kmvr(i)=max(i-1,1);kpvr(i)=min(i+1,8)
   if(i<8)ap3sskr(i)=1/(dz(i)*(zmr(i+1)-zmr(i)))
   if(i>1)am3sskr(i)=1/(dz(i)*(zmr(i)-zmr(i-1)))
  enddo
  am3sskr(1)=1/(dz(1)*(zmr(1)-zcr(1)))
  ap3sskr(8)=1/(dz(8)*(zcr(9)-zmr(8)))
  ac3sskr=-(ap3sskr+am3sskr)
  do variable=0,1
   kpa(1,1,:)=1+variable*.8d0*zmr
   do i=1,7
    face(i)=Sm*((zcr(i+1)-zmr(i))*kpa(1,1,i+1)+(zmr(i+1)-zcr(i+1))*kpa(1,1,i))/(zmr(i+1)-zmr(i))
   enddo
   L=0
   do i=1,8
    if(i<8)then
     cup=face(i)/(dz(i)*(zmr(i+1)-zmr(i)))
     L(i,i+1)=cup;L(i,i)=L(i,i)-cup
    else
     walltop=Sm*kpa(1,1,8)/(zcr(9)-zmr(8))
     L(i,i)=L(i,i)-walltop/dz(i)
    endif
    if(i>1)then
     cdown=face(i-1)/(dz(i)*(zmr(i)-zmr(i-1)))
     L(i,i-1)=cdown;L(i,i)=L(i,i)-cdown
    endif
   enddo
   do fcase=-1,1
    qfluxbot=.02d0*fcase
    qold=.2d0+.03d0*sin(3*zmr)
    forcing=0;forcing(1)=qfluxbot/dz(1);forcing(8)=walltop*qvaptop/dz(8)
    expected=dts*(matmul(L,qold)+forcing)
    A=-.5d0*dts*L
    do i=1,8
     A(i,i)=A(i,i)+1
    enddo
    call dense_solve(A,expected)
    qvap(1,1,:)=qold;hqvap=0;ruqvap=0
    call invtrqvap
    step_error=maxval(abs(qvap(1,1,:)-qold-expected))
    max_error=max(max_error,step_error)
    ! CN column balance contains fixed bottom input and trapezoidal top flux.
    mass_error=abs(sum(dz*(qvap(1,1,:)-qold))-dts*(qfluxbot+walltop*(qvaptop-.5d0*(qold(8)+qvap(1,1,8)))))
    max_mass=max(max_mass,mass_error)
    ! Constant diffusive flux is an exact discrete equilibrium on both meshes.
    qold(8)=qvaptop+qfluxbot/walltop
    do i=7,1,-1
     qold(i)=qold(i+1)+qfluxbot*(zmr(i+1)-zmr(i))/face(i)
    enddo
    qvap(1,1,:)=qold;hqvap=0;ruqvap=0
    call invtrqvap
    steady_error=maxval(abs(qvap(1,1,:)-qold))
    max_steady=max(max_steady,steady_error)
    count=count+1
   enddo
  enddo
 enddo
 print *, 'cases',count
 print *, 'max_step_error',max_error
 print *, 'max_column_balance_error',max_mass
 print *, 'max_equilibrium_error',max_steady
 if(max_error>1.d-12.or.max_mass>1.d-12.or.max_steady>1.d-12)stop 1
 print *, 'PASS'
contains
 subroutine dense_solve(a,b)
  real :: a(8,8),b(8),ratio
  integer :: i,j
  do i=1,7
   do j=i+1,8
    ratio=a(j,i)/a(i,i)
    a(j,i:)=a(j,i:)-ratio*a(i,i:)
    b(j)=b(j)-ratio*b(i)
   enddo
  enddo
  do i=8,1,-1
   b(i)=(b(i)-sum(a(i,i+1:)*b(i+1:)))/a(i,i)
  enddo
 end subroutine
end program
