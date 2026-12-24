!=======================================================================
!  Checks the engine's thermal Monte Carlo (Bjorkman & Wood) against
!  do_monte_carlo_bjorkmanwood for the model in the current directory,
!  bitwise: one thread, the engine with one photon slot drawing Fortran's
!  own ran2 numbers, so both follow the same photons in the same order.
!  Compares the absorbed energies, the escaped photons per frequency and
!  the dust temperatures. Reads nphot, scattering_mode_max, istar_sphere,
!  mc_weighted_photons, iranfreqmode, itempdecoup, modified_random_walk,
!  mrw_count_trigger and the thermal boundaries of radmc3d.inp. Stops with status 1 on any
!  mismatch.
!=======================================================================
module xcheck_thermal_rng
  use iso_c_binding
  use rtglobal_module, only: iseed, iseed_start
  use mathroutines_module, only: ran2
  implicit none
contains
  ! The engine's random numbers: Fortran's ran2, started as
  ! do_monte_carlo_bjorkmanwood does on thread 0
  real(c_double) function xcheck_ran2() bind(c)
    xcheck_ran2 = ran2(iseed)
  end function xcheck_ran2
  subroutine xcheck_ran2_reseed() bind(c)
    iseed = -abs(iseed_start)
  end subroutine xcheck_ran2_reseed
end module xcheck_thermal_rng

program xcheck_thermal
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
  use export_emission
  use export_rays
  use engine_mono, only: engine_final_dusttemp
  use xcheck_thermal_rng
  !$ use omp_lib
  implicit none
  interface
     integer(c_long_long) function xcheck_thermal_run(nphot,lum,starlum, &
          weighted,mirror,interpolate,coupled,scatmode,mrw,cumulener, &
          integerspec,photcount,rnd,reseed) bind(c)
       import :: c_int, c_long_long, c_double, c_funptr, c_ptr
       integer(c_int), value :: weighted, mirror, interpolate, coupled
       integer(c_int), value :: scatmode
       integer(c_long_long), value :: nphot
       real(c_double), value :: starlum
       real(c_double) :: lum(*), cumulener(*), integerspec(*)
       type(c_funptr), value :: rnd, reseed
       type(c_ptr), value :: mrw, photcount
     end function xcheck_thermal_run
  end interface
  integer :: ierr, iwgt, nbad(3), imrw, isphere
  real(c_double), target :: mrw(6)
  integer(c_long_long) :: nstop
  double precision, allocatable :: fe(:,:), fs(:), ft(:,:), fp(:)
  double precision, allocatable, target :: ep(:)
  logical :: fex
  !
  stdo = 6
  !$ call omp_set_num_threads(1)
  rt_mcparams%nphot_therm       = 10000
  rt_mcparams%ifast             = 0
  rt_mcparams%iranfreqmode      = 0
  rt_mcparams%irestart          = 0
  rt_mcparams%itempdecoup       = 1
  rt_mcparams%ntemp             = 1000
  rt_mcparams%temp0             = 0.01d0
  rt_mcparams%temp1             = 1d5
  rt_mcparams%countwrite        = 1000000000
  rt_mcparams%cntdump           = 1000000000
  rt_mcparams%debug_write_stats = 0
  rt_mcparams%debug_write_path  = 0
  rt_mcparams%mod_random_walk   = .false.
  rt_mcparams%mrw_count_trigger = 400      ! the defaults of main.f90
  rt_mcparams%mrw_db_ntemp      = 1000
  rt_mcparams%mrw_db_temp0      = 0.01d0
  rt_mcparams%mrw_db_temp1      = 1d5
  rt_mcparams%mrw_enthres       = 0.3
  rt_mcparams%mrw_tauthres      = 20.d0
  rt_mcparams%mrw_gamma         = 4.d0
  rt_mcparams%mrw_taustepback   = 0.001
  rt_mcparams%mrw_tempthres     = 3.d0
  imrw                          = 0
  isphere           = 0
  iseed_start       = -17933201
  iseed             = iseed_start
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
     call parse_input_integer8('nphot@                        ', &
          rt_mcparams%nphot_therm)
     call parse_input_integer('scattering_mode_max@          ',scattering_mode_max)
     call parse_input_integer('mc_weighted_photons@          ',iwgt)
     call parse_input_integer('istar_sphere@                 ',isphere)
     call parse_input_integer('iranfreqmode@                 ', &
          rt_mcparams%iranfreqmode)
     call parse_input_integer('itempdecoup@                  ', &
          rt_mcparams%itempdecoup)
     call parse_input_integer('modified_random_walk@         ',imrw)
     call parse_input_integer('mrw_count_trigger@            ', &
          rt_mcparams%mrw_count_trigger)
     call parse_input_integer('debug_write_stats@            ', &
          rt_mcparams%debug_write_stats)
  endif
  rt_mcparams%mod_random_walk = imrw.ne.0
  mc_weighted_photons = iwgt.ne.0
  star_sphere         = isphere.ne.0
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
  if(.not.allocated(dusttemp)) allocate(dusttemp(dust_nr_species,nrcellsmax))
  !
  ! Fortran
  !
  call do_monte_carlo_bjorkmanwood(rt_mcparams,ierr,resetseed=.true.)
  allocate(fe(dust_nr_species,nrcells),fs(freq_nr),ft(dust_nr_species,nrcells))
  fe = mc_cumulener(:,1:nrcells)
  fs = mc_integerspec
  ft = dusttemp(:,1:nrcells)
  allocate(fp(nrcells),ep(nrcells))
  fp = 0.d0
  ep = 0.d0
  if(rt_mcparams%debug_write_stats.ne.0) fp = mc_iphotcount(1:nrcells)
  !
  ! The engine, as engine_mctherm runs it
  !
  call montecarlo_cleanup()
  call montecarlo_init(rt_mcparams,ierr,1,.true.)
  dusttemp = 0.d0
  call mc_check_inputdata()
  call make_emiss_dbase(rt_mcparams%ntemp,rt_mcparams%temp0,rt_mcparams%temp1)
  call montecarlo_compute_total_luminosities(rt_mcparams,.false.)
  call engine_export_grid()
  call engine_export_field(field_rho_dust)
  call engine_export_field(field_volume)
  call engine_export_scat()
  call engine_export_emission()
  call engine_export_sources()
  if(amrray_spheres_nr.gt.0) call engine_export_spheres()
  if(igrid_coord.ge.100) call engine_export_rays()
  mrw = (/dble(rt_mcparams%mrw_count_trigger),rt_mcparams%mrw_enthres, &
       rt_mcparams%mrw_tauthres,rt_mcparams%mrw_gamma, &
       rt_mcparams%mrw_taustepback,rt_mcparams%mrw_tempthres/)
  nstop = xcheck_thermal_run(rt_mcparams%nphot_therm,star_lum,starlumtot, &
       iwgt,igrid_mirror,rt_mcparams%iranfreqmode, &
       merge(1,0,rt_mcparams%itempdecoup.eq.0),scattering_mode, &
       merge(c_loc(mrw),c_null_ptr,rt_mcparams%mod_random_walk),mc_cumulener, &
       mc_integerspec, &
       merge(c_loc(ep),c_null_ptr,rt_mcparams%debug_write_stats.ne.0), &
       c_funloc(xcheck_ran2),c_funloc(xcheck_ran2_reseed))
  call engine_final_dusttemp(rt_mcparams)
  nbad(1) = count(mc_cumulener(:,1:nrcells).ne.fe)
  nbad(2) = count(mc_integerspec.ne.fs)
  nbad(3) = count(dusttemp(:,1:nrcells).ne.ft)
  write(stdo,*) 'species: ',dust_nr_species,' scattering_mode: ', &
       scattering_mode,' weighted: ',iwgt,' iranfreqmode: ', &
       rt_mcparams%iranfreqmode,' stars: ',nstars,' itempdecoup: ', &
       rt_mcparams%itempdecoup,' mrw: ',imrw
  write(stdo,*) 'escaped fortran: ',sum(fs),' engine: ',sum(mc_integerspec), &
       ' of ',rt_mcparams%nphot_therm,' stops: ',nstop
  write(stdo,*) 'mean T fortran: ',sum(ft)/size(ft),' engine: ', &
       sum(dusttemp(:,1:nrcells))/size(ft)
  write(stdo,*) 'photons through the cells fortran: ',sum(fp),' engine: ', &
       sum(ep)
  write(stdo,*) 'photon count mismatches: ',count(ep.ne.fp)
  if(count(ep.ne.fp).gt.0) stop 1
  write(stdo,*) 'energy, spectrum, temperature mismatches: ',nbad
  if(nbad(1).gt.0) then
     write(stdo,*) 'first cells, fortran / engine:'
     do ierr=1,min(8,nrcells)
        write(stdo,*) ierr,fe(1,ierr),mc_cumulener(1,ierr),mc_cumulener(1,ierr)/(fe(1,ierr)+1d-300)
     enddo
  endif
  if(sum(nbad).gt.0) stop 1
end program xcheck_thermal
