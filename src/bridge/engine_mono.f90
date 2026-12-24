!=======================================================================
!  The Monte Carlo on the C++ engine: the monochromatic one (radmc3d
!  mcmono, as do_monte_carlo_scattering with meanint, and the scattering
!  source of the camera, with scatsrc) and the thermal one
!  (radmc3d mctherm, as do_monte_carlo_bjorkmanwood). The Fortran code
!  computes the luminosities and the final temperatures, the engine
!  follows the photons. Models the engine cannot do yet stay with the
!  Fortran code, with a message saying why.
!=======================================================================
module engine_mono
  use iso_c_binding
  implicit none
  private
  public :: engine_mcmono, engine_mcscat, engine_mctherm, engine_final_dusttemp
  integer, parameter :: t_mc_thermemis_cum = 46   ! RADMC_TABLE_MC_*
  interface
     integer(c_int) function radmc_engine_run_mono(inu,nphot,lum,starlum, &
          therm,maxtauabs,maxscat,selfirst,sellast,scatmode,nphi,weighted, &
          mirror,seed,fixed,aligned,obs,nevents,meanint,ld,ldq,nstop,msg,len) &
          bind(c)
       import :: c_int, c_long_long, c_double, c_char, c_ptr
       integer(c_int), value :: inu, maxscat, scatmode, nphi, weighted, mirror
       integer(c_int), value :: selfirst, sellast
       integer(c_int), value :: seed, fixed
       integer(c_int), value :: len
       integer(c_long_long), value :: nphot, ld, ldq
       integer(c_int), value :: aligned
       real(c_double), value :: starlum, therm, maxtauabs
       real(c_double) :: lum(*), meanint(*)
       type(c_ptr), value :: obs
       integer(c_long_long) :: nstop, nevents
       character(kind=c_char) :: msg(*)
     end function radmc_engine_run_mono
     integer(c_int) function radmc_engine_run_thermal(nphot,lum,starlum, &
          weighted,mirror,interpolate,coupled,scatmode,mrw,seed,cumulener, &
          integerspec,photcount,nstop,msg,len) bind(c)
       import :: c_int, c_long_long, c_double, c_char, c_ptr
       integer(c_int), value :: weighted, mirror, interpolate, coupled, seed
       integer(c_int), value :: scatmode
       integer(c_int), value :: len
       integer(c_long_long), value :: nphot
       real(c_double), value :: starlum
       real(c_double) :: lum(*), cumulener(*), integerspec(*)
       type(c_ptr), value :: mrw, photcount
       integer(c_long_long) :: nstop
       character(kind=c_char) :: msg(*)
     end function radmc_engine_run_thermal
     subroutine radmc_engine_set_countwrite(countwrite) bind(c)
       import :: c_long_long
       integer(c_long_long), value :: countwrite
     end subroutine radmc_engine_set_countwrite
  end interface
contains

!-----------------------------------------------------------------------
!  .true. if the engine did the Monte Carlo (mcscat_meanint is set),
!  .false. if the Fortran code must do it
!-----------------------------------------------------------------------
function engine_mcmono(params,resetseed) result(done)
  use montecarlo_module, only: mc_params
  implicit none
  type(mc_params) :: params
  logical :: resetseed, done
  done = engine_mcrun(params,resetseed,.false.)
end function engine_mcmono

!-----------------------------------------------------------------------
!  .true. if the engine did the scattering Monte Carlo of the camera
!  (mcscat_scatsrc_iquv is set), .false. if the Fortran code must do it
!-----------------------------------------------------------------------
function engine_mcscat(params,resetseed) result(done)
  use montecarlo_module, only: mc_params
  implicit none
  type(mc_params) :: params
  logical :: resetseed, done
  done = engine_mcrun(params,resetseed,.true.)
end function engine_mcscat

!-----------------------------------------------------------------------
!  do_monte_carlo_scattering on the engine, with meanint or scatsrc
!-----------------------------------------------------------------------
function engine_mcrun(params,resetseed,scatsrc) result(done)
  use constants_module
  use rtglobal_module
  use amr_module
  use amrray_module, only: amrray_spheres_nr
  use dust_module, only: alignment_mode
  use stars_module
  use montecarlo_module
  use engine_bridge
  use export_fields
  use export_sources
  use export_scat
  use export_align
  use export_rays
  implicit none
  type(mc_params) :: params
  logical :: resetseed, scatsrc, done
  character(len=256,kind=c_char) :: msg
  character(len=80) :: why
  double precision :: lum(max(nstars,1))
  double precision, target :: obs(6)
  integer(c_long_long) :: nstop, nphot, nev
  type(c_ptr) :: pobs
  integer :: inu, ierr, fixed
  !
  done = .false.
  if(compute_backend.eq.0) return
  why = ''
  if((igrid_type.ge.100).or.((igrid_coord.ge.10).and.(igrid_coord.lt.100)) &
       .or.(igrid_coord.ge.200)) why = 'only Cartesian and spherical grids yet'
  if(scatsrc.and.(mcscat_nrdirs.gt.1).and..not.dust_2daniso) &
       why = 'several scattering directions'
  if(nillum.gt.0) why = 'no illumination of plane-parallel slabs yet'
  if(incl_quantum.ne.0) why = 'quantum-heated grains (Fortran stops on them)'
  if(dust_nr_species.gt.16) why = 'at most 16 dust species'
  if((debug_check_all.ne.0).and.(igrid_coord.ge.100)) &
       why = 'self-checks in spherical grids (Fortran stops on them)'
  if(why.ne.'') then
     write(stdo,*) 'compute_backend: ',trim(why), &
          '; the Monte Carlo runs in Fortran'
     return
  endif
  done = .true.
  !
  ! As do_monte_carlo_scattering
  !
  if(mc_scat_maxtauabs.lt.2.d0) then
     write(stdo,*) 'ERROR: mc_scat_maxtauabs must be at least 2 (advised: 10)'
     stop
  endif
  if((selectscat_iscat_first.ne.1).or.(selectscat_iscat_last.ne.1000000000)) then
     write(stdo,*) 'ANALYSIS MODE: Scattering source and mean intensity only for iscat between ', &
          selectscat_iscat_first,' and ',selectscat_iscat_last
     write(stdo,*) 'THE RESULTS ARE NOT MEANT FOR PRODUCTION RUNS, ONLY FOR ANALYSIS.'
  endif
  call montecarlo_init(params,ierr,merge(101,102,scatsrc),resetseed)
  call stats_header(params)
  ieventcounttot = 0
  nphot = merge(params%nphot_scat,params%nphot_mono,scatsrc)
  fixed = merge(0,tally_mode,scatsrc)      ! fixed tallies: meanint only
  pobs  = c_null_ptr
  if(scatsrc) then
     obs(:) = 0.d0
     if(allocated(mcscat_dirs)) obs(1:3) = mcscat_dirs(:,1)
     if(allocated(mcscat_svec)) obs(4:6) = mcscat_svec(:,1)
     pobs   = c_loc(obs)
  endif
  if(mc_max_nr_scat_events.eq.0) then
     write(stdo,*) 'WARNING: Scattering is switched off (mc_max_nr_scat_events=0).'
     return
  endif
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
  do inu=1,mc_nrfreq
     write(stdo,*) 'Wavelength nr ',inu,' corresponding to lambda=',  &
          1d4*cc/mc_frequencies(inu),' micron'
     call flush(stdo)
     call montecarlo_compute_freqdep_luminosities(params,mc_frequencies(inu))
     if(starlumtot+mc_thermemistot+extlumtot+stellarsrclumtot+mc_bc_lumall &
          .le.0.d0) then
        write(stdo,*) 'ERROR in setup: There exists no source of photons.'
        stop
     endif
     call engine_export_sources()
     call engine_put(t_mc_thermemis_cum,mc_cumulthermemis)
     lum(:) = 0.d0
     if(nstars.gt.0) lum(1:nstars) = star_lum(1:nstars)
     if(scatsrc) then
        ierr = run(mcscat_scatsrc_iquv)
     else
        ierr = run(mcscat_meanint)
     endif
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR: compute_backend: ',msg(1:index(msg,c_null_char)-1)
        stop
     endif
     ieventcounttot = ieventcounttot + nev
     if(nstop.gt.0) then
        write(stdo,*) 'ERROR: With mirror symmetry, stars must lie on z=0 plane.'
        stop 732
     endif
  enddo
contains
  integer function run(out)
    double precision :: out(*)
    run = radmc_engine_run_mono(inu-1,nphot,lum,starlumtot, &
         mc_thermemistot,mc_scat_maxtauabs,mc_max_nr_scat_events, &
         selectscat_iscat_first,selectscat_iscat_last,scattering_mode, &
         merge(dust_2daniso_nphi,0,scatsrc.and.dust_2daniso), &
         merge(1,0,mc_weighted_photons),igrid_mirror, &
         abs(iseed),fixed,merge(1,0,alignment_mode.gt.0),pobs,nev,out, &
         int(mc_nrfreq,c_long_long),merge(int(mc_nrfreq,c_long_long)* &
         nrcellsmax,0_c_long_long,scatsrc),nstop, &
         msg,len(msg))
  end function run
end function engine_mcrun

!-----------------------------------------------------------------------
!  .true. if the engine did the thermal Monte Carlo (dusttemp is set),
!  .false. if the Fortran code must do it
!-----------------------------------------------------------------------
function engine_mctherm(params,resetseed) result(done)
  use constants_module
  use rtglobal_module
  use amr_module
  use amrray_module, only: amrray_spheres_nr
  use stars_module
  use montecarlo_module
  use engine_bridge
  use export_fields
  use export_sources
  use export_scat
  use export_emission
  use export_rays
  implicit none
  type(mc_params) :: params
  logical :: resetseed, done
  character(len=256,kind=c_char) :: msg
  character(len=80) :: why
  integer(c_long_long) :: nstop
  integer :: ierr
  real(c_double), target :: mrw(6)
  real(c_double), allocatable, target :: pc(:)
  !
  done = .false.
  if(compute_backend.eq.0) return
  call read_dustdata(1)  ! as montecarlo_init, for scattering_mode and species
  why = ''
  if((igrid_type.ge.100).or.((igrid_coord.ge.10).and.(igrid_coord.lt.100)) &
       .or.(igrid_coord.ge.200)) why = 'only Cartesian and spherical grids yet'
  if(nillum.gt.0) why = 'no illumination of plane-parallel slabs yet'
  if(incl_quantum.ne.0) why = 'quantum-heated grains (Fortran stops on them)'
  if(params%ifast.ne.0) why = 'no ifast yet'
  if(params%mod_random_walk.and.(scattering_mode.ge.5)) &
       why = 'no modified random walk with polarized scattering'
  if(dust_nr_species.gt.16) why = 'at most 16 dust species'
  if((debug_check_all.ne.0).and.(igrid_coord.ge.100)) &
       why = 'self-checks in spherical grids (Fortran stops on them)'
  if(why.ne.'') then
     write(stdo,*) 'compute_backend: ',trim(why), &
          '; the Monte Carlo runs in Fortran'
     return
  endif
  done = .true.
  !
  ! As do_monte_carlo_bjorkmanwood
  !
  if(params%countwrite.lt.1) then
     write(stdo,*) 'ERROR: Countwrite must be > 0'
     stop
  endif
  if(params%cntdump.lt.params%countwrite) then
     write(stdo,*) 'ERROR: Cntdump must be >= ',params%countwrite
     stop
  endif
  call montecarlo_init(params,ierr,1,resetseed)
  ieventcounttot = 0
  dusttemp(:,:) = 0.d0
  call mc_check_inputdata()
  write(stdo,*) 'Computing emissivity database...'
  call flush(stdo)
  call make_emiss_dbase(params%ntemp,params%temp0,params%temp1)
  write(stdo,*) 'Computing total input luminosities...'
  call flush(stdo)
  call montecarlo_compute_total_luminosities(params,.false.)
  if(starlumtot+heatsourcelumtot+extlumtot+stellarsrclumtot+mc_bc_lumall &
       .le.0.d0) then
     write(stdo,*) 'ERROR in setup: There exists no source of photons.'
     stop
  endif
  write(stdo,*) 'Starting the thermal Monte Carlo simulation....'
  call flush(stdo)
  call stats_header(params)
  allocate(pc(nrcellsmax))
  pc(:) = 0.d0
  call engine_export_grid()
  call engine_export_field(field_rho_dust)     ! after mc_check_inputdata
  call engine_export_field(field_volume)
  call engine_export_scat()
  call engine_export_emission()
  call engine_export_sources()
  if(amrray_spheres_nr.gt.0) call engine_export_spheres()
  if(igrid_coord.ge.100) call engine_export_rays()
  mrw = (/dble(params%mrw_count_trigger),params%mrw_enthres, &
       params%mrw_tauthres,params%mrw_gamma,params%mrw_taustepback, &
       params%mrw_tempthres/)
  ierr = radmc_engine_run_thermal(params%nphot_therm,star_lum,starlumtot, &
       merge(1,0,mc_weighted_photons),igrid_mirror,params%iranfreqmode, &
       merge(1,0,params%itempdecoup.eq.0),scattering_mode, &
       merge(c_loc(mrw),c_null_ptr,params%mod_random_walk),abs(iseed), &
       mc_cumulener,mc_integerspec, &
       merge(c_loc(pc),c_null_ptr,params%debug_write_stats.ne.0),nstop,msg, &
       len(msg))
  if(params%debug_write_stats.ne.0) mc_iphotcount(:) = mc_iphotcount(:) + pc(:)
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR: compute_backend: ',msg(1:index(msg,c_null_char)-1)
     stop
  endif
  if(nstop.gt.0) then
     write(stdo,*) 'ERROR: With mirror symmetry, stars must lie on z=0 plane.'
     stop 732
  endif
  call engine_final_dusttemp(params)
end function engine_mctherm

!-----------------------------------------------------------------------
!  As the Monte Carlo runs: progress every countwrite photons, and with
!  debug_write_stats the header of statistics.out
!-----------------------------------------------------------------------
subroutine stats_header(params)
  use rtglobal_module
  implicit none
  type(mc_params) :: params
  call radmc_engine_set_countwrite(int(params%countwrite,c_long_long))
  if(params%debug_write_stats.ne.0) then
     open(unit=4,file='statistics.out',status='unknown')
     write(4,*) freq_nr
     write(4,*)
     close(4)
  endif
end subroutine stats_header

!-----------------------------------------------------------------------
!  The dust temperatures from mc_cumulener, as at the end of
!  do_monte_carlo_bjorkmanwood
!-----------------------------------------------------------------------
subroutine engine_final_dusttemp(params)
  use rtglobal_module
  use amr_module
  use dust_module
  use montecarlo_module
  implicit none
  type(mc_params) :: params
  integer :: icell, ic, ispec
  double precision :: ener, entotal, tempav
  do icell=1,nrcells
     ic = cellindex(icell)
     if(params%itempdecoup.eq.1) then
        do ispec=1,dust_nr_species
           ener = mc_cumulener(ispec,ic) / (dustdens(ispec,ic) * cellvolume(ic))
           if(ener.gt.0.d0) then
              dusttemp(ispec,ic) = compute_dusttemp_energy_bd(ener,ispec)
           else
              dusttemp(ispec,ic) = 0.d0
           endif
        enddo
     else
        entotal = 0.d0
        do ispec=1,dust_nr_species
           entotal = entotal + mc_cumulener(ispec,ic)
        enddo
        tempav = compute_dusttemp_coupled_bd(dust_nr_species,entotal, &
             dustdens(:,ic),cellvolume(ic))
        do ispec=1,dust_nr_species
           dusttemp(ispec,ic) = tempav
        enddo
     endif
  enddo
end subroutine engine_final_dusttemp

end module engine_mono
