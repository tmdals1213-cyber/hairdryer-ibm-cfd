! The composite zero set is the SAME function used for IBM and exported checks.
module mod_rotor_motion
 use iso_fortran_env,only:real64
 use, intrinsic::ieee_arithmetic,only:ieee_is_finite
 use mod_stl_sdf,only:evaluate_sdf,evaluate_fixed
 implicit none
 real(real64),save::rotor_re,physical_diameter,rpm,kinematic_nu,inflow_ratio,ramp_time
 real(real64),save::reference_speed,reference_time,omega_max,omega_now=0D0,angle_now=0D0
 real(real64),save::ctheta=1D0,stheta=0D0,x_half,length_mm,motion_scale=1D0
 real(real64),parameter::axis_x_mm=-62.86D0,casing_r=10.745D0,seal_band=.0625D0
 logical,save::tip_sealed=.true.
 logical,save::has_transition=.false.
 real(real64),save::transition_start=huge(1D0),transition_angle=0D0,transition_w0=0D0,transition_w1=0D0,transition_duration=1D0

logical,save::has_next_transition=.false.
 real(real64),save::next_start=huge(1D0),next_angle=0D0,next_w0=0D0,next_w1=0D0,next_duration=1D0
 logical,save::has_third_transition=.false.
 real(real64),save::third_start=huge(1D0),third_angle=0D0,third_w0=0D0,third_w1=0D0,third_duration=1D0
contains
 subroutine load_rotor(filename)
  character(*),intent(in)::filename
  integer::u,seal_flag
  logical::has_scale
  open(newunit=u,file=filename,status='old');read(u,*)physical_diameter,rpm,kinematic_nu,inflow_ratio,ramp_time;read(u,*)x_half;close(u)
  if(physical_diameter<=0.or.abs(rpm)<1D-12.or.kinematic_nu<=0.or.ramp_time<=0)error stop 'Invalid rotor input'
  reference_speed=abs(rpm)*acos(-1D0)*physical_diameter/60D0
  reference_time=physical_diameter/reference_speed;rotor_re=reference_speed*physical_diameter/kinematic_nu
  inquire(file='rotation_scale.in',exist=has_scale)
  motion_scale=1D0
  if(has_scale)then
   open(newunit=u,file='rotation_scale.in',status='old');read(u,*)motion_scale;close(u)
  endif
  if(motion_scale<0D0.or.motion_scale>1D0)error stop 'Invalid motion control scale'
  inquire(file='tip_seal.in',exist=has_scale)
  tip_sealed=.true.
  if(has_scale)then
   open(newunit=u,file='tip_seal.in',status='old');read(u,*)seal_flag;close(u)
   if(seal_flag/=0.and.seal_flag/=1)error stop 'tip_seal must be0 or1'
   tip_sealed=seal_flag==1
  endif
  omega_max=sign(2D0,rpm)*motion_scale;length_mm=physical_diameter*1000D0
  ! Optional file uses seconds, radians and SIGNED physical RPM.
  ! Keep reference scales and Reynolds number of the restart unchanged.
  inquire(file='motion_transition.in',exist=has_transition)
  if(has_transition)then
   open(newunit=u,file='motion_transition.in',status='old')
   read(u,*)transition_start,transition_angle,transition_w0,transition_w1,transition_duration
   close(u)
   if(.not.all(ieee_is_finite([transition_start,transition_angle,transition_w0,transition_w1,transition_duration]))) &
    error stop 'Nonfinite transition input'
   if(transition_duration<=0D0.or.transition_start<ramp_time*reference_time)error stop 'Invalid transition times'
   transition_start=transition_start/reference_time
   transition_duration=transition_duration/reference_time
   transition_w0=transition_w0*acos(-1D0)/30D0*reference_time
   transition_w1=transition_w1*acos(-1D0)/30D0*reference_time
   if(abs(transition_w0-omega_max)>1D-12.or.transition_w0*transition_w1<=0D0) &
    error stop 'Transition initial speed or direction inconsistent'
   if(abs(transition_angle-omega_max*(transition_start-.5D0*ramp_time))>1D-10) &
    error stop 'Transition phase inconsistent with existing motion'
   write(*,*)'PHASE-CONTINUOUS TRANSITION start,duration,omega0,omega1=', &
    transition_start*reference_time,transition_duration*reference_time,transition_w0/reference_time,transition_w1/reference_time
  endif
  ! Optional SECOND ramp: validate against the already defined first ramp.
  ! Seconds/radians/signed RPM at file interface; reference scales unchanged.
  inquire(file='motion_transition_next.in',exist=has_next_transition)
  if(has_next_transition)then
   if(.not.has_transition)error stop 'Second transition requires first transition'
   open(newunit=u,file='motion_transition_next.in',status='old')
   read(u,*)next_start,next_angle,next_w0,next_w1,next_duration
   close(u)
   if(.not.all(ieee_is_finite([next_start,next_angle,next_w0,next_w1,next_duration]))) &
    error stop 'Nonfinite second transition input'
   if(next_duration<=0D0)error stop 'Invalid second transition duration'
   next_start=next_start/reference_time;next_duration=next_duration/reference_time
   next_w0=next_w0*acos(-1D0)/30D0*reference_time
   next_w1=next_w1*acos(-1D0)/30D0*reference_time
   if(next_start<transition_start+transition_duration)error stop 'Overlapping transitions'
   if(abs(next_w0-transition_w1)>1D-12.or.next_w0*next_w1<=0D0) &
    error stop 'Second transition initial speed or direction inconsistent'
   if(abs(next_angle-(transition_angle+.5D0*(transition_w0+transition_w1)*transition_duration+ &
      transition_w1*(next_start-transition_start-transition_duration)))>1D-10) &
    error stop 'Second transition phase inconsistent'
  endif
  ! Optional THIRD ramp: validate against the already defined second ramp.
  ! Thirds/radians/signed RPM at file interface; reference scales unchanged.
  inquire(file='motion_transition_third.in',exist=has_third_transition)
  if(has_third_transition)then
   if(.not.has_next_transition)error stop 'Third transition requires second transition'
   open(newunit=u,file='motion_transition_third.in',status='old')
   read(u,*)third_start,third_angle,third_w0,third_w1,third_duration
   close(u)
   if(.not.all(ieee_is_finite([third_start,third_angle,third_w0,third_w1,third_duration]))) &
    error stop 'Nonfinite third transition input'
   if(third_duration<=0D0)error stop 'Invalid third transition duration'
   third_start=third_start/reference_time;third_duration=third_duration/reference_time
   third_w0=third_w0*acos(-1D0)/30D0*reference_time
   third_w1=third_w1*acos(-1D0)/30D0*reference_time
   if(third_start<next_start+next_duration)error stop 'Overlapping transitions'
   if(abs(third_w0-next_w1)>1D-12.or.third_w0*third_w1<=0D0) &
    error stop 'Third transition initial speed or direction inconsistent'
   if(abs(third_angle-(next_angle+.5D0*(next_w0+next_w1)*next_duration+ &
      next_w1*(third_start-next_start-next_duration)))>1D-10) &
    error stop 'Third transition phase inconsistent'
  endif
  write(*,*)'COMPACT ROTOR D,RPM,NU,UREF,RE=',physical_diameter,rpm,kinematic_nu,reference_speed,rotor_re
 end subroutine
 subroutine update_rotor(t)
  real(real64),intent(in)::t
  real(real64)::s,pi
  pi=acos(-1D0)
  if(has_third_transition.and.t>=third_start)then
   s=t-third_start
   if(s<third_duration)then
    omega_now=third_w0+(third_w1-third_w0)*.5D0*(1D0-cos(pi*s/third_duration))
    angle_now=third_angle+third_w0*s+ &
     (third_w1-third_w0)*.5D0*(s-third_duration/pi*sin(pi*s/third_duration))
   else
    omega_now=third_w1
    angle_now=third_angle+.5D0*(third_w0+third_w1)*third_duration+third_w1*(s-third_duration)
   endif
  elseif(has_next_transition.and.t>=next_start)then
   s=t-next_start
   if(s<next_duration)then
    omega_now=next_w0+(next_w1-next_w0)*.5D0*(1D0-cos(pi*s/next_duration))
    angle_now=next_angle+next_w0*s+ &
     (next_w1-next_w0)*.5D0*(s-next_duration/pi*sin(pi*s/next_duration))
   else
    omega_now=next_w1
    angle_now=next_angle+.5D0*(next_w0+next_w1)*next_duration+next_w1*(s-next_duration)
   endif
  elseif(has_transition.and.t>=transition_start)then
   s=t-transition_start
   if(s<transition_duration)then
    omega_now=transition_w0+(transition_w1-transition_w0)*.5D0*(1D0-cos(pi*s/transition_duration))
    angle_now=transition_angle+transition_w0*s+ &
     (transition_w1-transition_w0)*.5D0*(s-transition_duration/pi*sin(pi*s/transition_duration))
   else
    omega_now=transition_w1
    angle_now=transition_angle+.5D0*(transition_w0+transition_w1)*transition_duration+ &
     transition_w1*(s-transition_duration)
   endif
  elseif(t<ramp_time)then
   s=max(0D0,t);omega_now=omega_max*.5D0*(1D0-cos(pi*s/ramp_time))
   angle_now=omega_max*.5D0*(s-ramp_time/pi*sin(pi*s/ramp_time))
  else
   omega_now=omega_max;angle_now=omega_max*(t-.5D0*ramp_time)
  endif
  ctheta=cos(angle_now);stheta=sin(angle_now)
 end subroutine
 real(real64) function smooth(s)result(w)
  real(real64),intent(in)::s
  real(real64)::v
  v=max(0D0,min(1D0,s));w=v*v*(3D0-2D0*v)
 end function
 subroutine component_functions(x,y,z,fs,fr,fh)
  real(real64),intent(in)::x,y,z
  real(real64),intent(out)::fs,fr,fh
  real(real64)::xx,yy,zz,r,qr,qy,qz,blend,dx,dr,slab
  xx=x*length_mm+axis_x_mm;yy=y*length_mm;zz=z*length_mm;r=sqrt(yy*yy+zz*zz)
  slab=max(-163.25D0-xx,xx-10.5D0)
  if(slab>1D0)then
   fs=slab
  else
   if(r>26.5D0)then
    fs=max(25D0-r,xx-7D0)
   else
    fs=evaluate_fixed(xx,yy,zz)
    blend=smooth((r-25D0)/1D0)*smooth((xx-5D0)/1D0)
    fs=(1D0-blend)*fs+blend*max(25D0-r,xx-7D0)
   endif
   blend=smooth((xx+64.89D0)/.24D0)*smooth((-58.982D0-xx)/.268D0)*smooth((r-(casing_r-.4D0))/.15D0)
   fs=(1D0-blend)*fs+blend*(casing_r-r)
   fs=max(fs,slab)
  endif
  dx=max(-66D0-xx,xx+59.7D0)
  if(dx>.1D0.or.r>11.1D0)then
   fr=max(dx,r-11.1D0)+.1D0
  else
   qr=r
   if(tip_sealed)qr=min(r,casing_r-seal_band)
   if(r>1D-12)then
    qy=(ctheta*yy+stheta*zz)*qr/r;qz=(-stheta*yy+ctheta*zz)*qr/r
   else
    qy=0;qz=0
   endif
   fr=evaluate_sdf(xx,qy,qz)
   if(tip_sealed.and.r>casing_r-seal_band)fr=max(fr,r-casing_r)
  endif
  dx=abs(xx-(-66.255D0-38.815D0)/2D0)-(66.255D0-38.815D0)/2D0;dr=r-1.05D0
  fh=sqrt(max(dx,0D0)**2+max(dr,0D0)**2)+min(max(dx,dr),0D0)
  fs=fs/length_mm;fr=fr/length_mm;fh=fh/length_mm
 end subroutine
 real(real64) function rotor_sdf(x,y,z)result(f)
  real(real64),intent(in)::x,y,z
  real(real64)::fs,fr,fh
  call component_functions(x,y,z,fs,fr,fh);f=min(fs,fr,fh)
 end function
 logical function rotating_owner(x,y,z)result(moving)
  real(real64),intent(in)::x,y,z
  real(real64)::fs,fr,fh
  call component_functions(x,y,z,fs,fr,fh)
  moving=min(fr,fh)<fs
  if(fs<=1D-10.and.min(fr,fh)<=1D-10)moving=.false.
 end function
end module
