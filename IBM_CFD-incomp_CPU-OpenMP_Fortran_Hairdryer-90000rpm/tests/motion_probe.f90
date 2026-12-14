program motion_probe
 use mod_rotor_motion
 use mod_ibm_surface_velocity,only:rigid_component
 implicit none
 integer::i,u,n
 real*8::ts,y,z
 call load_rotor('rotor.in')
 open(newunit=u,file='times.txt',status='old');read(u,*)n
 do i=1,n
 read(u,*)ts
 call update_rotor(ts/reference_time)
 y=.006D0/(length_mm*.001D0);z=.008D0/(length_mm*.001D0)
 write(*,'(A,7ES26.17)')'SAMPLE ',ts,angle_now,omega_now/reference_time, &
 rigid_component(2,y,z,.true.)*reference_speed,rigid_component(3,y,z,.true.)*reference_speed, &
 rigid_component(2,y,z,.false.),rigid_component(3,y,z,.false.)
 enddo
end program
