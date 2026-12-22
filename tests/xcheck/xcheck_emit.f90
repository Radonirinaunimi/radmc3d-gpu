!=======================================================================
!  Checks the engine's photon launch from the stars against Fortran's,
!  on the same ran2 numbers, for the model in the current directory: the
!  star, position, direction, cell and frequency, and how many numbers
!  were used. Point stars and spheres, weighted photons on and off. The
!  launch is inline in walk_full_path_bjorkmanwood, so launch() below is a
!  copy of it (there identical to walk_full_path_scat's, which has no
!  frequency pick), with its STOP 732 turned into ok = .false..
!  Stops with status 1 on any mismatch.
!=======================================================================
program xcheck_emit
  use iso_c_binding
  use constants_module
  use rtglobal_module
  use amr_module
  use dust_module
  use stars_module
  use montecarlo_module
  use mathroutines_module
  use amrray_module
  use export_sources
  implicit none
  interface
     integer(c_int) function xcheck_emit_star(u,sph,wgt,mir,x,d,cell,star, &
          inu,ok) bind(c)
       import :: c_int, c_double
       real(c_double) :: u(*),x(3),d(3)
       integer(c_int), value :: sph,wgt,mir
       integer(c_int) :: cell,star,inu,ok
     end function xcheck_emit_star
  end interface
  integer, parameter :: n = 200000
  integer :: i,ierr,nbad,nd,cell,star,inu,eok,nstop,nsph,istar
  double precision :: u(64),x(3),d(3),nxt
  logical :: ok
  !
  stdo = 6
  call read_frequencies(1)
  call read_grid_file()
  call read_stars()
  call postprocess_grid_for_use()
  call amrray_initialize(.true.)              ! as main.f90: the mirror
  if(amrray_mirror_equator) igrid_mirror = 1
  call stars_findcell()
  call read_dustdata(1)
  call read_dust_density(1)
  scattering_mode = 0
  call montecarlo_init(rt_mcparams,ierr,1,.false.)
  call montecarlo_compute_total_luminosities(rt_mcparams,.false.)
  !
  ! Its star_lumcum is not cumulative (from 3 stars on not monotonic, and
  ! hunt's pick then depends on its guess); the drivers replace it with
  ! weighted photons. Both sides get the cumulative by luminosity.
  !
  do i=1,nstars
     star_lumcum(i+1) = star_lumcum(i) + star_lum(i) / starlumtot
  enddo
  star_lumcum(nstars+1) = 1.d0
  call engine_export_sources()
  !
  nbad  = 0
  nstop = 0
  nsph  = 0
  do i=1,n
     star_sphere         = mod(i,2).eq.0
     mc_weighted_photons = mod(i/2,2).eq.0
     call start(i)
     call launch(ok)
     nxt = ran2(iseed)                     ! the first it left
     nd = xcheck_emit_star(u,merge(1,0,star_sphere), &
          merge(1,0,mc_weighted_photons),igrid_mirror,x,d,cell,star,inu,eok)
     if(.not.ok) then
        nstop = nstop + 1
        if(eok.ne.0) nbad = nbad + 1
        cycle
     endif
     if(ray_index.eq.0) nsph = nsph + 1
     if((eok.eq.0).or.(u(nd+1).ne.nxt).or.(star.ne.istar).or. &
          (cell.ne.ray_index).or.(inu.ne.ray_inu).or. &
          any(x.ne.(/ray_cart_x,ray_cart_y,ray_cart_z/)).or. &
          any(d.ne.(/ray_cart_dirx,ray_cart_diry,ray_cart_dirz/))) &
          nbad = nbad + 1
  enddo
  write(stdo,*) 'stars: ',nstars,' mirror: ',igrid_mirror,' fraclum: ', &
       star_fraclum
  write(stdo,*) 'launches: ',n,' outside the grid: ',nsph, &
       ' fortran would stop: ',nstop
  write(stdo,*) 'emit mismatches: ',nbad
  if(nbad.gt.0) stop 1
contains
  !
  ! The stellar launch of walk_full_path_bjorkmanwood (rn = 2: stars only)
  !
  subroutine launch(ok)
    logical :: ok
    double precision :: rn,dum,sint,pdirx,pdiry,pdirz
    logical :: usesphere
    ok = .true.
    if(nstars.gt.1) then
       rn = ran2(iseed)
       call hunt(star_lumcum,nstars+1,rn,istar)
       if(istar.gt.nstars) stop
       if(istar.lt.1) stop
    else
       istar = 1
    endif
    if(star_sphere) then
       usesphere = .true.
    else
       usesphere = .false.
    endif
    if(mc_weighted_photons) then
       if(star_fraclum(istar).ne.1.d0) then
          usesphere = .false.
       endif
    endif
    if(usesphere) then
       call montecarlo_randomdir(pdirx,pdiry,pdirz)
       ray_cart_x  = star_pos(1,istar) + pdirx*star_r(istar)*1.000000000001d0
       ray_cart_y  = star_pos(2,istar) + pdiry*star_r(istar)*1.000000000001d0
       ray_cart_z  = star_pos(3,istar) + pdirz*star_r(istar)*1.000000000001d0
       if(igrid_mirror.eq.1) then
          if(ray_cart_z.lt.0.d0) then
             ray_cart_z = -ray_cart_z
          endif
       endif
       ray_index = 0
       rn            = ran2(iseed)
       ray_cart_dirx = sqrt(rn)
       dum           = twopi*ran2(iseed)
       rn            = sqrt(1.d0-rn)
       ray_cart_diry = rn*cos(dum)
       ray_cart_dirz = rn*sin(dum)
       call montecarlo_rotatevec(ray_cart_dirx,ray_cart_diry,ray_cart_dirz, &
                                 pdirx,pdiry,pdirz)
    else
       ray_cart_x  = star_pos(1,istar)
       ray_cart_y  = star_pos(2,istar)
       ray_cart_z  = star_pos(3,istar)
       if(igrid_mirror.eq.1) then
          if(ray_cart_z.ne.0.d0) then
             ok = .false.                             ! stop 732
             return
          endif
       endif
       if(star_fraclum(istar).eq.1.d0) then
          call montecarlo_randomdir(ray_cart_dirx,ray_cart_diry,  &
                                    ray_cart_dirz)
       else
          rn            = ran2(iseed)
          dum           = star_fraclum(istar)*rn
          ray_cart_dirx = 1.d0-2.d0*dum
          sint          = 2.d0*sqrt(dum-dum**2)
          dum           = twopi*ran2(iseed)
          ray_cart_diry = sint*cos(dum)
          ray_cart_dirz = sint*sin(dum)
          pdirx         = grid_contsph_x-star_pos(1,istar)
          pdiry         = grid_contsph_y-star_pos(2,istar)
          pdirz         = grid_contsph_z-star_pos(3,istar)
          dum           = 1.d0 / sqrt(pdirx**2+pdiry**2+pdirz**2)
          pdirx         = pdirx * dum
          pdiry         = pdiry * dum
          pdirz         = pdirz * dum
          call montecarlo_rotatevec(ray_cart_dirx,ray_cart_diry,ray_cart_dirz, &
                                    pdirx,pdiry,pdirz)
       endif
       if(igrid_mirror.eq.1) then
          ray_cart_dirz = abs(ray_cart_dirz)
       endif
       ray_index = star_cellindex(istar)
    endif
    rn = ran2(iseed)
    call hunt(star_spec_cum(:,istar),freq_nr+1,rn,ray_inu)
  end subroutine launch
  !
  ! Start ran2 from seed i, record what it gives in u, and start it again
  ! for Fortran (the engine then used nd of them if u(nd+1) is the first
  ! Fortran left)
  !
  subroutine start(i)
    integer :: i,j
    iseed = -i
    do j=1,size(u)
       u(j) = ran2(iseed)
    enddo
    iseed = -i
  end subroutine start
end program xcheck_emit
