!=======================================================================
!  Checks the engine's first-order formal solution against
!  camera_serial_raytrace for the Cartesian model in the current directory
!  (dust density and temperature from its files), bitwise: the intensity
!  at every frequency and celldxmin of rays from far outside the grid
!  (observer at infinity), through random points, and along the axes and
!  the diagonals from base cell centres (cell corners, and the corners of
!  finer cells in an oct-tree, hit exactly; where Fortran would loop
!  forever on one, the ray is counted, not traced), starting with a random
!  intensity. Camera frequencies on, between and beyond the opacity grid.
!  With the argument scat also a random scattering source (scattering_mode
!  1), per frequency, then monochromatic (one frequency at a time, each
!  for its own block of rays). Stops
!  with status 1 on any mismatch.
!=======================================================================
program xcheck_formal
  use iso_c_binding
  use constants_module
  use amr_module
  use amrray_module
  use rtglobal_module
  use dust_module
  use ioput_module
  use sources_module
  use montecarlo_module
  use camera_module
  use engine_bridge
  use export_dust
  use export_fields
  implicit none
  interface
     real(c_double) function xcheck_formal_trace(pos,dir,distance,nfreq,freq, &
          inu0,inu1,scat,nsrc,intensity,stuck) bind(c)
       import :: c_int, c_double
       real(c_double) :: pos(3),dir(3),freq(*),scat(*),intensity(*)
       integer(c_int) :: stuck
       real(c_double), value :: distance
       integer(c_int), value :: nfreq,inu0,inu1,nsrc
     end function xcheck_formal_trace
  end interface
  integer, parameter :: nfr = 7, nrnd = 3000
  character(len=80) :: arg
  logical :: scat,inside
  integer :: i,k,d,e,ic,ix(3),nn(3),iray,nray,nhit,nbad,nhang,pass,inu
  integer :: nsrc,stuck
  integer, allocatable :: seed(:)
  double precision :: r(5),p(3),u(3),c(3),lo(3),hi(3),big,dxmin,exmin
  double precision :: intensity(nfr,4),eint(nfr),i0(nfr)
  double precision, allocatable :: src(:,:)
  !
  stdo = 6
  scat = .false.
  if(command_argument_count().ge.1) then
     call get_command_argument(1,arg)
     scat = trim(arg).eq.'scat'
  endif
  call read_frequencies(1)
  call read_grid_file()
  call postprocess_grid_for_use()
  call amrray_initialize(.true.)
  call read_dustdata(1)
  call read_dust_density(1)
  call read_dust_temperature(1)
  if(igrid_coord.ge.100) then
     write(stdo,*) 'ERROR: xcheck_formal needs a Cartesian grid'
     stop 1
  endif
  call engine_export_grid()
  call engine_export_dust()
  call engine_export_field(field_rho_dust)
  call engine_export_field(field_t_dust)
  call random_seed(size=k)
  allocate(seed(k))
  seed = 12345
  call random_seed(put=seed)
  !
  ! Camera frequencies: the ends of the opacity grid, a grid point, a
  ! point between two, beyond both ends, and a random one
  !
  camera_nrfreq = nfr
  allocate(camera_frequencies(nfr))
  call random_number(r)
  i = 1 + freq_nr / 2
  camera_frequencies = (/ freq_nu(1), freq_nu(freq_nr), freq_nu(i),     &
       sqrt(freq_nu(i)*freq_nu(i+1)), 0.5d0*freq_nu(1),                 &
       3.d0*freq_nu(freq_nr), freq_nu(1)*(freq_nu(freq_nr)/freq_nu(1))**r(1) /)
  scattering_mode = 0
  if(scat) scattering_mode = 1
  call sources_init(nfr,camera_frequencies,.false.,.false.)
  camera_tracemode = 1
  camera_incl_stars = 0
  debug_check_all = 0
  !
  ! The scattering source: random, of the size of the thermal emission
  !
  nsrc = 0
  allocate(src(nfr,nrcells))
  if(scat) then
     mcscat_nrdirs = 1
     mcscat_current_dir = 1
     allocate(mcscat_dirs(3,1))
     mc_nrfreq = nfr
     allocate(mc_frequencies(nfr))
     mc_frequencies = camera_frequencies
     allocate(mcscat_scatsrc_iquv(nfr,nrcells,4,1))
     mcscat_scatsrc_iquv = 0.d0
     do ic=1,nrcells
        do inu=1,nfr
           call random_number(r)
           src(inu,ic) = 3.d0 * r(1) * dustdens(1,ic) * &
                sources_dustkappa_a(inu,1) *              &
                bplanck(dusttemp(1,ic),camera_frequencies(inu))
        enddo
     enddo
     mcscat_scatsrc_iquv(:,:,1,1) = src
     nsrc = nfr
  endif
  !
  ! The grid's box, and a start distance well outside it
  !
  nn = (/ amr_grid_nx, amr_grid_ny, amr_grid_nz /)
  do d=1,3
     lo(d) = amr_grid_xi(1,d)
     hi(d) = amr_grid_xi(nn(d)+1,d)
  enddo
  big = 10.d0 * sqrt(sum((hi-lo)**2))
  nray = 0
  nhit = 0
  nbad = 0
  nhang = 0
  do pass=1,2
     if(pass.eq.2) then
        if(.not.scat) exit
        ! Monochromatic scattering: one frequency at a time
        camera_mcscat_monochromatic = .true.
        mc_nrfreq = 1
        deallocate(mcscat_scatsrc_iquv)
        allocate(mcscat_scatsrc_iquv(1,nrcells,4,1))
        mcscat_scatsrc_iquv = 0.d0
        nsrc = 1
     endif
     do iray=1,nrnd
        k = 1 + ((iray-1)*nfr)/nrnd               ! pass 2: the frequency
        if(pass.eq.2) mcscat_scatsrc_iquv(1,:,1,1) = src(k,:)
        !
        ! A random point (in and around the grid), or a base cell centre
        ! with an axis or a diagonal (ties at corners), and a direction
        !
        call random_number(r)
        inside = .false.
        if(iray.le.nrnd/2) then
           do d=1,3
              c(d) = lo(d) + (hi(d)-lo(d)) * (1.2d0*r(d) - 0.1d0)
           enddo
           u(3) = 2.d0*r(4) - 1.d0
           u(1) = sqrt(1.d0-u(3)**2) * cos(twopi*r(5))
           u(2) = sqrt(1.d0-u(3)**2) * sin(twopi*r(5))
        else
           do d=1,3
              ix(d) = 1 + min(int(r(d)*nn(d)),nn(d)-1)
              c(d)  = 0.5d0 * (amr_grid_xi(ix(d),d) + amr_grid_xi(ix(d)+1,d))
           enddo
           if(r(4).lt.0.5d0) then
              u = 0.d0
              e = 1 + min(int(r(5)*6),5)
              u(1+mod(e-1,3)) = 1.d0
              if(e.gt.3) u = -u
           else
              ! From the centre itself: from outside a diagonal enters on a
              ! grid line of the face, where Fortran's cell depends on
              ! amrhunt's uninitialised guess (or it stops, 6203)
              e = min(int(r(5)*8),7)
              do d=1,3
                 u(d) = 1.d0 / sqrt(3.d0)
                 if(btest(e,d-1)) u(d) = -u(d)
              enddo
              inside = .true.
           endif
        endif
        ! Entering an oct-tree through the upper face of an inactive
        ! dimension makes amrray_find_subcell look for a second child that
        ! does not exist (STOP 7203): there only upwards
        if(amr_tree_present) then
           do d=1,3
              if(amr_xyzdim(d).eq.0) u(d) = abs(u(d))
           enddo
        endif
        p = c - big * u
        if(inside) p = c
        call random_number(i0)
        i0 = i0 * 1d-14
        intensity      = 0.d0
        intensity(:,1) = i0
        eint           = i0
        ! The engine first: where it is stuck in a corner Fortran loops
        ! forever, so it is not called
        if(pass.eq.1) then
           exmin = xcheck_formal_trace(p,u,1d99,nfr,camera_frequencies,1,  &
                nfr,src,nsrc,eint,stuck)
           if(stuck.ne.0) then
              nhang = nhang + 1
              cycle
           endif
           call camera_serial_raytrace(nfr,1,nfr,p(1),p(2),p(3),u(1),     &
                u(2),u(3),1d99,dxmin,intensity)
        else
           exmin = xcheck_formal_trace(p,u,1d99,nfr,camera_frequencies,k,  &
                k,mcscat_scatsrc_iquv(1,:,1,1),nsrc,eint,stuck)
           if(stuck.ne.0) then
              nhang = nhang + 1
              cycle
           endif
           call camera_serial_raytrace(nfr,k,k,p(1),p(2),p(3),u(1),       &
                u(2),u(3),1d99,dxmin,intensity)
        endif
        nray = nray + 1
        if(any(intensity(:,1).ne.i0)) nhit = nhit + 1
        if(any(eint.ne.intensity(:,1)).or.(exmin.ne.dxmin)) then
           nbad = nbad + 1
           if(nbad.le.5) write(stdo,*) 'mismatch: ray ',iray,' pass ',    &
                pass,' p ',p,' u ',u,' dxmin ',dxmin,exmin,' I ',         &
                intensity(:,1),' E ',eint
        endif
     enddo
  enddo
  write(stdo,*) 'rays: ',nray,' through the grid: ',nhit
  write(stdo,*) 'fortran would hang: ',nhang
  write(stdo,*) 'formal mismatches: ',nbad
  if(nbad.gt.0) stop 1
end program xcheck_formal
