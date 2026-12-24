!=======================================================================
!  Checks the engine's monochromatic Monte Carlo (mean intensity, or with
!  the argument scatsrc the scattering source towards a fixed direction)
!  against do_monte_carlo_scattering for the model in the current
!  directory, bitwise: one thread, the engine with one photon slot drawing
!  Fortran's own ran2 numbers, so both follow the same photons in the same
!  order. Reads nphot_mono (nphot_scat), scattering_mode_max, istar_sphere,
!  mc_weighted_photons, mc_scat_maxtauabs, mc_max_nr_scat_events and
!  alignment_mode of radmc3d.inp; with scattering_mode 4, 5 the source's
!  four Stokes components. Stops with status 1 on any mismatch.
!=======================================================================
module xcheck_mono_rng
  use iso_c_binding
  use rtglobal_module, only: iseed, iseed_start
  use mathroutines_module, only: ran2
  implicit none
contains
  ! The engine's random numbers: Fortran's ran2, restarted as
  ! do_monte_carlo_scattering does: per frequency on thread 0 with OpenMP,
  ! else only at the start (montecarlo_init with resetseed)
  real(c_double) function xcheck_ran2() bind(c)
    xcheck_ran2 = ran2(iseed)
  end function xcheck_ran2
  subroutine xcheck_ran2_reseed() bind(c)
    logical, save :: first = .true.
    !$ first = .true.
    if(first) iseed = -abs(iseed_start)
    first = .false.
  end subroutine xcheck_ran2_reseed
end module xcheck_mono_rng

program xcheck_mono
  use iso_c_binding
  use constants_module
  use rtglobal_module
  use amr_module
  use amrray_module
  use dust_module
  use stars_module
  use namelist_module
  use montecarlo_module
  use engine_bridge
  use export_fields
  use export_sources
  use export_scat
  use export_rays
  use export_align
  use xcheck_mono_rng
  !$ use omp_lib
  implicit none
  interface
     integer(c_long_long) function xcheck_mono_run(inu,nphot,lum,starlum, &
          therm,maxtauabs,maxscat,selfirst,sellast,scatmode,nphi,weighted, &
          mirror,aligned,obs,nevents,meanint,ld,ldq,rnd,reseed) bind(c)
       import :: c_int, c_long_long, c_double, c_funptr, c_ptr
       integer(c_int), value :: inu, maxscat, scatmode, nphi, weighted, mirror
       integer(c_int), value :: selfirst, sellast
       integer(c_int), value :: aligned
       integer(c_long_long), value :: nphot, ld, ldq
       real(c_double), value :: starlum, therm, maxtauabs
       real(c_double) :: lum(*), meanint(*)
       type(c_ptr), value :: obs
       integer(c_long_long) :: nevents
       type(c_funptr), value :: rnd, reseed
     end function xcheck_mono_run
  end interface
  integer :: ierr, inu, isphere, iwgt, nbad
  integer(c_long_long) :: nstop, nphot, nev, nevtot
  double precision, allocatable :: f(:,:,:), e(:,:,:)
  double precision :: dum(1)
  double precision, target :: obs(6)
  integer(c_long_long) :: ldq
  integer :: nq, idir
  type(c_ptr) :: pobs
  character(len=16) :: arg
  logical :: fex, scatsrc
  !
  stdo = 6
  !$ call omp_set_num_threads(1)
  call get_command_argument(1,arg)
  scatsrc = arg.eq.'scatsrc'
  rt_mcparams%nphot_mono        = 10000
  rt_mcparams%nphot_scat        = 10000
  rt_mcparams%countwrite        = 1000000000
  rt_mcparams%cntdump           = 1000000000
  rt_mcparams%debug_write_stats = 0
  rt_mcparams%debug_write_path  = 0
  mc_scat_maxtauabs = 30.d0
  iseed_start       = -17933201
  iseed             = iseed_start
  isphere           = 0
  iwgt              = 1
  inquire(file='radmc3d.inp',exist=fex)
  if(fex) then
     open(unit=1,file='radmc3d.inp')
     call read_input_file()
     call parse_input_double ('thermal_boundary_xl@          ',thermal_bc_temp(1,1))
     call parse_input_double ('thermal_boundary_xr@          ',thermal_bc_temp(2,1))
     call parse_input_double ('thermal_boundary_yl@          ',thermal_bc_temp(1,2))
     call parse_input_double ('thermal_boundary_yr@          ',thermal_bc_temp(2,2))
     call parse_input_double ('thermal_boundary_zl@          ',thermal_bc_temp(1,3))
     call parse_input_double ('thermal_boundary_zr@          ',thermal_bc_temp(2,3))
     close(1)
     call parse_input_integer8('nphot_mono@                   ',rt_mcparams%nphot_mono)
     call parse_input_integer8('nphot_scat@                   ',rt_mcparams%nphot_scat)
     call parse_input_integer('scattering_mode_max@          ',scattering_mode_max)
     call parse_input_integer('dust_2daniso_nphi@            ',dust_2daniso_nphi)
     call parse_input_integer('istar_sphere@                 ',isphere)
     call parse_input_integer('mc_weighted_photons@          ',iwgt)
     call parse_input_integer('alignment_mode@               ',alignment_mode)
     call parse_input_double('mc_scat_maxtauabs@            ',mc_scat_maxtauabs)
     call parse_input_integer('mc_max_nr_scat_events@        ', &
          mc_max_nr_scat_events)
     call parse_input_integer('selectscat_iscat_first@       ', &
          selectscat_iscat_first)
     call parse_input_integer('selectscat_iscat_last@        ', &
          selectscat_iscat_last)
  endif
  star_sphere         = isphere.ne.0
  mc_weighted_photons = iwgt.ne.0
  call read_frequencies(1)
  call read_grid_file()
  call read_stars()
  call postprocess_grid_for_use()
  call amrray_initialize(.true.)
  if(amrray_mirror_equator) igrid_mirror = 1
  call stars_findcell()
  call read_dustdata(1)
  call read_dust_density(1)
  call read_stellarsource(1)       ! the other sources, as main.f90
  call read_internal_heatsource(1)
  call read_externalsource(1)
  thermal_bc_active = thermal_bc_temp.gt.0.d0
  incl_thermbc = merge(1,0,any(thermal_bc_active))
  if(alignment_mode.gt.0) call aligned_grains_init(1)
  call read_dust_temperature(1)
  call read_mc_frequencies()
  !
  ! Fortran
  !
  pobs  = c_null_ptr
  nphot = rt_mcparams%nphot_mono
  if(scatsrc) then
     ! A direction as the camera sets it (mcscat_dirs: one direction, or
     ! dust_2daniso_nphi + 1 equal ones for 2-D spherical grids, mode 5)
     dust_2daniso = (igrid_coord.ge.100).and.(amr_dim.ne.3).and. &
          (scattering_mode.ge.5)
     mcscat_nrdirs = merge(dust_2daniso_nphi+1,1,dust_2daniso)
     allocate(mcscat_dirs(3,mcscat_nrdirs),mcscat_svec(3,mcscat_nrdirs))
     do idir=1,mcscat_nrdirs
        mcscat_dirs(:,idir) = (/0.3d0,-0.5d0,0.6d0/)/sqrt(0.7d0)
        mcscat_svec(:,idir) = (/-0.6d0,0.d0,0.3d0/)/sqrt(0.45d0)
     enddo
     obs(1:3) = mcscat_dirs(:,1)
     obs(4:6) = mcscat_svec(:,1)
     pobs  = c_loc(obs)
     nphot = rt_mcparams%nphot_scat
     call do_monte_carlo_scattering(rt_mcparams,ierr,resetseed=.true., &
          scatsrc=.true.)
  else
     call do_monte_carlo_scattering(rt_mcparams,ierr,resetseed=.true., &
          meanint=.true.)
  endif
  nq = 1
  if(scatsrc.and.(scattering_mode.ge.4)) nq = 4*mcscat_nrdirs
  ldq = int(mc_nrfreq,c_long_long)*nrcells
  allocate(f(mc_nrfreq,nrcells,nq),e(mc_nrfreq,nrcells,nq))
  if(scatsrc) then
     do idir=1,nq/4
        f(:,:,4*idir-3:4*idir) = mcscat_scatsrc_iquv(:,1:nrcells,1:4,idir)
     enddo
     if(nq.eq.1) f(:,:,1) = mcscat_scatsrc_iquv(:,1:nrcells,1,1)
  else
     f(:,:,1) = mcscat_meanint(:,1:nrcells)
  endif
  e = 0.d0
  nevtot = 0
  !
  ! The engine, as engine_mcmono runs it
  !
  call engine_export_grid()
  call engine_export_field(field_rho_dust)
  call engine_export_field(field_volume)
  call engine_export_scat()
  if(alignment_mode.gt.0) then
     call engine_export_field(field_grainalign_dir)
     call engine_export_field(field_grainalign_eff)
     call engine_export_align()
  endif
  if(amrray_spheres_nr.gt.0) call engine_export_spheres()
  if(igrid_coord.ge.100) call engine_export_rays()
  nstop = 0
  do inu=1,mc_nrfreq
     call montecarlo_compute_freqdep_luminosities(rt_mcparams, &
          mc_frequencies(inu))
     call engine_export_sources()
     call engine_put(46,mc_cumulthermemis)       ! MC_THERMEMIS_CUM
     if(nstars.gt.0) then
        nstop = nstop + xcheck_mono_run(inu-1,nphot, &
             star_lum,starlumtot,mc_thermemistot,mc_scat_maxtauabs, &
             mc_max_nr_scat_events,selectscat_iscat_first, &
             selectscat_iscat_last,scattering_mode, &
             merge(dust_2daniso_nphi,0,dust_2daniso),iwgt,igrid_mirror, &
             merge(1,0,alignment_mode.gt.0),pobs,nev,e, &
             int(mc_nrfreq,c_long_long),ldq,c_funloc(xcheck_ran2), &
             c_funloc(xcheck_ran2_reseed))
     else
        nstop = nstop + xcheck_mono_run(inu-1,nphot, &
             dum,starlumtot,mc_thermemistot,mc_scat_maxtauabs, &
             mc_max_nr_scat_events,selectscat_iscat_first, &
             selectscat_iscat_last,scattering_mode, &
             merge(dust_2daniso_nphi,0,dust_2daniso),iwgt,igrid_mirror, &
             merge(1,0,alignment_mode.gt.0),pobs,nev,e, &
             int(mc_nrfreq,c_long_long),ldq,c_funloc(xcheck_ran2), &
             c_funloc(xcheck_ran2_reseed))
     endif
     nevtot = nevtot + nev
  enddo
  nbad = count(e.ne.f)
  write(stdo,*) 'frequencies: ',mc_nrfreq,' scattering_mode: ', &
       scattering_mode,' spheres: ',amrray_spheres_nr,' weighted: ',iwgt
  write(stdo,*) 'thermal share: ',mc_cumlum1,' cells lit: ',count(f.gt.0.d0), &
       ' of ',size(f)
  write(stdo,*) 'sum fortran: ',sum(f),' engine: ',sum(e),' stops: ',nstop
  write(stdo,'(A,I12)') ' directions: ',mcscat_nrdirs
  if(nq.eq.4) write(stdo,*) 'Q U V fortran: ',sum(f(:,:,2)),sum(f(:,:,3)), &
       sum(f(:,:,4)),' engine: ',sum(e(:,:,2)),sum(e(:,:,3)),sum(e(:,:,4))
  write(stdo,*) 'scattering events fortran: ',ieventcounttot,' engine: ',nevtot
  if(nevtot.ne.ieventcounttot) nbad = nbad + 1
  write(stdo,*) merge('scatsrc','meanint',scatsrc),' mismatches: ',nbad
  if(nbad.gt.0) stop 1
end program xcheck_mono
