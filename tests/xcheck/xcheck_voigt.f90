!=======================================================================
!  Checks the engine's voigt_humlicek against Fortran's, bitwise, on a
!  grid of x and y through every region of the approximation (y = 0, the
!  region boundaries s = 5.5, 15, y = 0.75, 5.5, 15 and the line
!  y = 0.195 |x| - 0.176), and on random points. Prints the number of
!  mismatches; stops with status 1 if there are any, or if Fortran's
!  profile does not resolve arguments finer than single precision.
!=======================================================================
program xcheck_voigt
  use iso_c_binding
  use lines_module, only: voigt_humlicek
  implicit none
  interface
     real(c_double) function xcheck_voigt_value(x,y) bind(c)
       import :: c_double
       real(c_double), value :: x,y
     end function xcheck_voigt_value
  end interface
  double precision :: x,y,xs(14),ys(13),a,b,r(2)
  integer :: i,j,k,nbad,n
  xs = (/0.d0,1d-3,0.3d0,1.d0,2.5d0,4.d0,5.5d0,7.3d0,10.d0,14.9d0,15.d0,20.d0,  &
         1d2,1d4/)
  ys = (/0.d0,1d-6,1d-2,0.1d0,0.5d0,0.75d0,0.76d0,2.d0,5.5d0,8.d0,15.d0,15.1d0, &
         1d3/)
  nbad = 0
  n    = 0
  do i=1,size(xs)
     do j=1,size(ys)
        do k=-1,1,2
           x = k*xs(i)
           y = ys(j)
           call check()
        enddo
     enddo
  enddo
  ! along the boundary y = 0.195 |x| - 0.176 and random points
  do i=1,20000
     call random_number(r)
     if(i.le.2000) then
        x = 1.d0 + 4.4d0*r(1)
        y = 0.195d0*x - 0.176d0 + (r(2)-0.5d0)*1d-3
     else
        x = (r(1)-0.5d0)*40.d0
        y = 20.d0*r(2)**3
     endif
     call check()
  enddo
  write(*,*) 'checked ',n,' voigt mismatches: ',nbad
  if(voigt_humlicek(1.d0/3,1.d0).eq.voigt_humlicek(1.d0/3+1d-12,1.d0)) stop 1
  if(nbad.gt.0) stop 1
contains
  subroutine check()
    n = n + 1
    a = voigt_humlicek(x,y)
    b = xcheck_voigt_value(x,y)
    if(a.ne.b) then
       nbad = nbad + 1
       if(nbad.le.10) write(*,'(a,4es25.17)') ' x, y, fortran, engine: ',x,y,a,b
    endif
  end subroutine check
end program xcheck_voigt
