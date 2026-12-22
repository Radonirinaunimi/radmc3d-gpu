!=======================================================================
!  Checks the engine's crossing of a ray with a star treated as a sphere
!  against amrray_find_crossing_with_sphere: random spheres (some at the
!  origin, as with a mirror), with and without mirror symmetry, and rays
!  from near the sphere in random directions, from far away (10^2.5 to
!  10^9 radii: both sides of the 1e3 switch) aimed close to it, from on
!  its surface (exactly, or about 1e-12 in or out: the margins that decide
!  inside or outside), tangent to it (exactly or an ulp off), and moving
!  perpendicular to the centre, also on the surface (the inward/outward
!  margin), each with no
!  end distance, a random one or exactly the distance found. Compares the
!  distance and the hit flag bitwise. Argument: the number of rays
!  (default 10^6). Stops with status 1 on any mismatch.
!=======================================================================
program xcheck_sphere
  use iso_c_binding
  use rtglobal_module
  use amrray_module
  implicit none
  interface
     subroutine xcheck_sphere_crossing(p,u,c,rs,ds_end,mirror,ds,hit) bind(c)
       import :: c_int, c_double
       real(c_double) :: p(3),u(3),c(3),ds
       real(c_double), value :: rs,ds_end
       integer(c_int), value :: mirror
       integer(c_int) :: hit
     end subroutine xcheck_sphere_crossing
  end interface
  integer :: nray,iray,k,kind,hit,ihit,nbad,nhit(-1:1)
  integer, allocatable :: seed(:)
  double precision :: p(3),u(3),c(3),n(3),t(3),rs,dsend,ds,es,r,ct,st,b
  logical :: mirror
  character(len=32) :: arg
  !
  stdo = 6
  nray = 1000000
  if(command_argument_count().ge.1) then
     call get_command_argument(1,arg)
     read(arg,*) nray
  endif
  allocate(amrray_spheres_r(1),amrray_spheres_pos(3,1))
  amrray_spheres_nr = 1
  call random_seed(size=k)
  allocate(seed(k))
  seed = 12345
  call random_seed(put=seed)
  nbad = 0; nhit = 0
  do iray=1,nray
     !
     ! The sphere, the mirror, a random direction u and unit vector n
     !
     call random_number(r)
     rs = 10.d0**(4*r-2)
     call random_number(c)
     c = rs*(20*c-10)
     call random_number(r)
     if(r.lt.0.3d0) c = 0
     mirror = r.ge.0.6d0
     u = unit()
     n = unit()
     call random_number(r)
     kind = int(5*r)
     select case(kind)
     case(0)                                    ! near it
        call random_number(p)
        p = c + 3*rs*(2*p-1)
     case(1)                                    ! far away, aimed close
        call random_number(r)
        p = c - 10.d0**(2.5d0+6.5d0*r)*rs*u
        t = cross(u,n)
        call random_number(r)
        p = p + 1.5d0*rs*r*t/sqrt(sum(t*t))
     case(2)                                    ! on its surface
        call random_number(r)
        p = c + rs*n*merge(1.d0,1.d0+(4*r-2)*1d-12,r.lt.0.4d0)
     case(3)                                    ! tangent to it
        t = cross(u,n)
        t = t/sqrt(sum(t*t))
        call random_number(r)
        b = rs
        if(r.lt.0.3d0) b = nearest(rs,1.d0)
        if(r.ge.0.7d0) b = nearest(rs,-1.d0)
        call random_number(r)
        p = c + b*t - 4*rs*(2*r-1)*u
     case default                               ! perpendicular to c - p
        call random_number(r)
        p = c + rs*merge(1.d0,0.5d0+r,r.lt.0.3d0)*n  ! (or on its surface)
        u = cross(n,u)
        u = u/sqrt(sum(u*u))
     end select
     amrray_spheres_r(1) = rs
     amrray_spheres_pos(:,1) = c
     call random_number(r)
     dsend = merge(1d99,r*8*rs+sqrt(sum((p-c)**2)),r.lt.0.4d0)
     if(r.ge.0.8d0) then
        call xcheck_sphere_crossing(p,u,c,rs,1d99,merge(1,0,mirror),es,hit)
        if(hit.ne.0) dsend = es
     endif
     call amrray_find_crossing_with_sphere(p(1),p(2),p(3),u(1),u(2),u(3), &
          1,dsend,ds,ihit,mirror)
     call xcheck_sphere_crossing(p,u,c,rs,dsend,merge(1,0,mirror),es,hit)
     nhit(ihit) = nhit(ihit) + 1
     if((hit.ne.ihit).or.(es.ne.ds)) then
        nbad = nbad + 1
        if(nbad.le.5) write(stdo,*) 'mismatch: ray ',iray,' kind ',kind, &
             ' hit ',ihit,hit,' ds ',ds,es
     endif
  enddo
  write(stdo,*) 'rays: ',nray,' entering: ',nhit(-1),' leaving: ',nhit(1)
  write(stdo,*) 'sphere mismatches: ',nbad
  if(nbad.gt.0) stop 1
contains
  function unit() result(v)
    double precision :: v(3),z,f
    call random_number(z)
    call random_number(f)
    z = 2*z-1
    v = (/sqrt(1-z*z)*cos(twopi*f),sqrt(1-z*z)*sin(twopi*f),z/)
  end function unit
  function cross(a,b) result(v)
    double precision :: a(3),b(3),v(3)
    v = (/a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1)/)
  end function cross
end program xcheck_sphere
