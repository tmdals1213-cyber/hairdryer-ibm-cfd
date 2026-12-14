! Shared-face, wall-local dissipation for under-resolved IBM commissioning.
module mod_transport_energy
 use mod_common,only:N1M,N2M,N3M,N1,N2,N3
 use mod_flowarray,only:INOUT
 implicit none
 logical,allocatable::wall_zone(:,:,:,:)
 real*8::wall_dissipation=0D0
 logical::transport_options_loaded=.false.
contains
 subroutine prepare_transport
 integer::i,j,k,l,un,ios
 logical::exists
 namelist /transport_stencil/ wall_dissipation
 if(.not.transport_options_loaded)then
 transport_options_loaded=.true.
 inquire(file='transport_stencil.in',exist=exists)
 if(exists)then
 open(newunit=un,file='transport_stencil.in',status='old')
 read(un,nml=transport_stencil,iostat=ios);close(un)
 if(ios/=0)error stop 'Invalid transport_stencil.in'
 endif
 if(wall_dissipation<0D0.or.wall_dissipation>1D0)error stop 'wall_dissipation must be in [0,1]'
 open(newunit=un,file='transport_configuration.dat',status='replace')
 write(un,*)'wall_dissipation=',wall_dissipation
 write(un,*)'0=original skew;1=shared-face Rusanov-like dissipation in one-stencil IBM zone'
 write(un,*)'Pressure, geometry, viscosity and IBM interpolation unchanged. Coarse-grid option.'
 close(un)
 endif
 if(wall_dissipation==0D0)return
 if(.not.allocated(wall_zone))allocate(wall_zone(0:N1,0:N2,0:N3,3))
 wall_zone=.false.
 do l=1,3
 !$omp parallel do private(i,j)
 do k=1,N3M
 do j=1,N2M
 do i=1,N1M
 wall_zone(i,j,k,l)=INOUT(i,j,k,l)==0.or. &
 INOUT(max(1,i-1),j,k,l)==0.or.INOUT(min(N1M,i+1),j,k,l)==0.or. &
 INOUT(i,max(1,j-1),k,l)==0.or.INOUT(i,min(N2M,j+1),k,l)==0.or. &
 INOUT(i,j,max(1,k-1),l)==0.or.INOUT(i,j,min(N3M,k+1),l)==0
 enddo
 enddo
 enddo
 enddo
 end subroutine

 pure real*8 function skew_transport(qminus,qplus,aminus,aplus,invh) result(c)
 real*8,intent(in)::qminus(3),qplus(3),aminus(3),aplus(3),invh(3)
 c=-.5D0*sum((aplus*qplus-aminus*qminus)*invh)
 end function

 real*8 function wall_transport(qminus,qcentre,qplus,aminus,aplus,invh,i,j,k,l) result(c)
 real*8,intent(in)::qminus(3),qcentre,qplus(3),aminus(3),aplus(3),invh(3)
 integer,intent(in)::i,j,k,l
 real*8::dm(3),dp(3)
 logical::centre
 c=skew_transport(qminus,qplus,aminus,aplus,invh)
 if(wall_dissipation==0D0)return
 centre=wall_zone(i,j,k,l)
 dm=merge(1D0,0D0,[centre.or.wall_zone(i-1,j,k,l), &
 centre.or.wall_zone(i,j-1,k,l),centre.or.wall_zone(i,j,k-1,l)])
 dp=merge(1D0,0D0,[centre.or.wall_zone(i+1,j,k,l), &
 centre.or.wall_zone(i,j+1,k,l),centre.or.wall_zone(i,j,k+1,l)])
 c=c+.5D0*wall_dissipation*sum((dp*abs(aplus)*(qplus-qcentre) &
 -dm*abs(aminus)*(qcentre-qminus))*invh)
 end function
end module
