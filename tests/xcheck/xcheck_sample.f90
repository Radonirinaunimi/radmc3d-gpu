!=======================================================================
!  Checks the engine's sampling primitives against montecarlo_module for
!  the model in the current directory, on Fortran's own random numbers:
!  each call starts ran2 from a fresh seed, and the engine gets the numbers
!  ran2 then gives. Compares the results bitwise, and that both use the
!  same number of them. Argument "pos": random positions in random cells
!  (montecarlo_random_pos_in_cell; needs only the grid). Otherwise (needs
!  the dust): isotropic directions, rotations (also of directions along z),
!  Henyey-Greenstein directions and phase function (also g = 0), the
!  tabulated phase function and its directions (if the dust has scattering
!  matrices: scattering_mode 3), and the re-emission frequency
!  (pick_randomfreq_db, iranfreqmode 0 and 1, temperatures also below the
!  table). Stops with status 1 on any mismatch.
!=======================================================================
program xcheck_sample
  use iso_c_binding
  use constants_module
  use mathroutines_module
  use rtglobal_module
  use amr_module
  use dust_module
  use ioput_module
  use montecarlo_module
  use engine_bridge, only: engine_export_grid
  use export_emission
  use export_scat
  implicit none
  interface
     integer(c_int) function xcheck_random_dir(u,d) bind(c)
       import :: c_int, c_double
       real(c_double) :: u(*),d(3)
     end function xcheck_random_dir
     subroutine xcheck_rotate_vec(v,d) bind(c)
       import :: c_double
       real(c_double) :: v(3),d(3)
     end subroutine xcheck_rotate_vec
     integer(c_int) function xcheck_random_pos(u,cell,x) bind(c)
       import :: c_int, c_double
       real(c_double) :: u(*),x(3)
       integer(c_int), value :: cell
     end function xcheck_random_pos
     integer(c_int) function xcheck_hg_dir(u,g,d) bind(c)
       import :: c_int, c_double
       real(c_double) :: u(*),d(3)
       real(c_double), value :: g
     end function xcheck_hg_dir
     real(c_double) function xcheck_hg_phase(g,mu) bind(c)
       import :: c_double
       real(c_double), value :: g,mu
     end function xcheck_hg_phase
     integer(c_int) function xcheck_aniso_dir(u,inu,s,d) bind(c)
       import :: c_int, c_double
       real(c_double) :: u(*),d(3)
       integer(c_int), value :: inu,s
     end function xcheck_aniso_dir
     real(c_double) function xcheck_aniso_phase(inu,s,mu) bind(c)
       import :: c_int, c_double
       integer(c_int), value :: inu,s
       real(c_double), value :: mu
     end function xcheck_aniso_phase
     integer(c_int) function xcheck_pick_freq(u,temp,ener,interp,inu) bind(c)
       import :: c_int, c_double
       real(c_double) :: u(*),temp(*),ener(*)
       integer(c_int), value :: interp
       integer(c_int) :: inu
     end function xcheck_pick_freq
  end interface
  integer, parameter :: n = 100000
  integer :: i,k,ierr,nbad(7),inu,is,ie,nd,ns,ip
  integer, allocatable :: seed(:)
  double precision :: u(64),d(3),e(3),v(3),w(3),g,mu,a,b,nxt
  double precision, allocatable :: temp(:),ener(:)
  character(len=32) :: arg
  logical :: pos
  !
  stdo = 6
  arg = ''
  if(command_argument_count().ge.1) call get_command_argument(1,arg)
  pos = arg.eq.'pos'
  call random_seed(size=k)
  allocate(seed(k))
  seed = 12345
  call random_seed(put=seed)
  nbad = 0
  call read_grid_file()
  call postprocess_grid_for_use()
  call engine_export_grid()
  if(pos) then
     do i=1,n
        call random_number(a)
        k = 1 + min(int(a*nrcells),nrcells-1)
        call start(i)
        call montecarlo_random_pos_in_cell(k)
        nxt = ran2(iseed)                     ! the first it left
        ! k counts leaves (amr_theleafs); the engine's cell is its index
        ie = k
        if(amr_tree_present) ie = amr_theleaf_index(k)
        nd = xcheck_random_pos(u,ie-1,e)
        if(any(e.ne.(/ray_cart_x,ray_cart_y,ray_cart_z/)).or. &
             (u(nd+1).ne.nxt)) nbad(1) = nbad(1) + 1
     enddo
     write(stdo,*) 'cells: ',nrcells,' coord: ',igrid_coord
     write(stdo,*) 'sample mismatches: ',sum(nbad)
     if(sum(nbad).gt.0) stop 1
     stop
  endif
  call read_frequencies(1)
  call read_dustdata(1)
  call read_dust_density(1)
  scattering_mode = 0
  if(allocated(dust_kappa_arrays)) then
     if(all(dust_kappa_arrays(:)%nmu.gt.0)) scattering_mode = 3
  endif
  rt_mcparams%mod_random_walk = .false.
  call montecarlo_init(rt_mcparams,ierr,1,.false.)
  call make_emiss_dbase(1000,0.01d0,1d5)                ! main's defaults
  call engine_export_emission()
  if(scattering_mode.ge.3) call engine_export_scat()
  ns = dust_nr_species
  allocate(temp(ns),ener(ns))
  do i=1,n
     !
     ! Isotropic direction
     !
     call start(i)
     call montecarlo_randomdir(d(1),d(2),d(3))
     nxt = ran2(iseed)                     ! the first it left
     nd = xcheck_random_dir(u,e)
     if(any(e.ne.d).or.(u(nd+1).ne.nxt)) nbad(1) = nbad(1) + 1
     !
     ! Rotation of a random vector to d (one time in ten d along z, or
     ! nearly)
     !
     call random_number(v)
     v = 2*v-1
     call random_number(a)
     if(a.lt.0.05d0) d = (/0.d0,0.d0,sign(1.d0,d(3))/)
     if((a.ge.0.05d0).and.(a.lt.0.1d0)) then
        d(1:2) = d(1:2)*1d-10*a
        d = d/sqrt(sum(d*d))
     endif
     w = v
     call montecarlo_rotatevec(v(1),v(2),v(3),d(1),d(2),d(3))
     call xcheck_rotate_vec(w,d)
     if(any(w.ne.v)) nbad(2) = nbad(2) + 1
     !
     ! Henyey-Greenstein, g in (-1, 1), one time in ten 0
     !
     call random_number(g)
     g = merge(0.d0,1.98d0*g-0.99d0,g.lt.0.1d0)
     call start(i)
     call henyeygreenstein_randomdir(g,d(1),d(2),d(3))
     nxt = ran2(iseed)                     ! the first it left
     nd = xcheck_hg_dir(u,g,e)
     if(any(e.ne.d).or.(u(nd+1).ne.nxt)) nbad(3) = nbad(3) + 1
     call random_number(mu)
     mu = 2*mu-1
     if(xcheck_hg_phase(g,mu).ne.henyeygreenstein_phasefunc(g,mu)) &
          nbad(4) = nbad(4) + 1
     !
     ! Tabulated phase function: directions, and its value at random mu,
     ! at grid points and at +-1
     !
     if(scattering_mode.ge.3) then
        call random_number(a)
        inu = 1 + min(int(a*mc_nrfreq),mc_nrfreq-1)
        call random_number(a)
        is = 1 + min(int(a*ns),ns-1)
        call start(i)
        call anisoscat_randomdir(inu,is,d(1),d(2),d(3))
        nxt = ran2(iseed)                     ! the first it left
        nd = xcheck_aniso_dir(u,inu-1,is-1,e)
        if((nd.lt.0).or.any(e.ne.d)) then
           nbad(5) = nbad(5) + 1
        elseif(u(nd+1).ne.nxt) then
           nbad(5) = nbad(5) + 1
        endif
        call random_number(a)
        mu = 2*a-1
        if(a.lt.0.2d0) mu = scat_mui_grid(1+min(int(5*a*scat_munr),scat_munr-1))
        if(a.lt.0.02d0) mu = sign(1.d0,a-0.01d0)
        if(xcheck_aniso_phase(inu-1,is-1,mu).ne.anisoscat_phasefunc(inu,is,mu)) &
             nbad(6) = nbad(6) + 1
     endif
     !
     ! Re-emission frequency: temperatures from below the table into its
     ! top interval (a tenth there, a tenth below), energies per species
     !
     do is=1,ns
        call random_number(a)
        call random_number(b)
        temp(is) = db_temp(1)*0.5d0*(1.98d0*db_temp(db_ntemp)/db_temp(1))**a
        if(b.lt.0.1d0) temp(is) = db_temp(db_ntemp-1) + 10*b* &      ! top
             (db_temp(db_ntemp)-db_temp(db_ntemp-1))
        if(b.gt.0.9d0) temp(is) = db_temp(1)*(b-0.85d0)*10        ! below
        ener(is) = b
     enddo
     do ip=0,1
        intplt = ip
        call start(i)
        call pick_randomfreq_db(ns,temp,ener,ie)
        nxt = ran2(iseed)                     ! the first it left
        nd = xcheck_pick_freq(u,temp,ener,ip,inu)
        if((inu.ne.ie-1).or.(u(nd+1).ne.nxt)) nbad(7) = nbad(7) + 1
     enddo
  enddo
  write(stdo,*) 'species: ',ns,' scattering_mode: ',scattering_mode
  write(stdo,*) 'mismatches: dir ',nbad(1),' rotate ',nbad(2),' hg ', &
       nbad(3),nbad(4),' aniso ',nbad(5),nbad(6),' freq ',nbad(7)
  write(stdo,*) 'sample mismatches: ',sum(nbad)
  if(sum(nbad).gt.0) stop 1
contains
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
end program xcheck_sample
