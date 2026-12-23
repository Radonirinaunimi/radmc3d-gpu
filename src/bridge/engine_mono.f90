!=======================================================================
!  The monochromatic Monte Carlo (radmc3d mcmono) on the C++ engine: as
!  do_monte_carlo_scattering with meanint, the Fortran code computing the
!  luminosities at each frequency and the engine following the photons.
!  Models the engine cannot do yet stay with the Fortran code, with a
!  message saying why.
!=======================================================================
module engine_mono
  use iso_c_binding
  implicit none
  private
  public :: engine_mcmono
  integer, parameter :: t_mc_thermemis_cum = 46   ! RADMC_TABLE_MC_*
  interface
     integer(c_int) function radmc_engine_run_mono(inu,nphot,lum,starlum, &
          therm,maxtauabs,maxscat,weighted,mirror,seed,fixed,meanint,ld, &
          nstop,msg,len) bind(c)
       import :: c_int, c_long_long, c_double, c_char
       integer(c_int), value :: inu, maxscat, weighted, mirror, seed, fixed
       integer(c_int), value :: len
       integer(c_long_long), value :: nphot, ld
       real(c_double), value :: starlum, therm, maxtauabs
       real(c_double) :: lum(*), meanint(*)
       integer(c_long_long) :: nstop
       character(kind=c_char) :: msg(*)
     end function radmc_engine_run_mono
  end interface
contains

!-----------------------------------------------------------------------
!  .true. if the engine did the Monte Carlo (mcscat_meanint is set),
!  .false. if the Fortran code must do it
!-----------------------------------------------------------------------
function engine_mcmono(params,resetseed) result(done)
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
  use export_rays
  implicit none
  type(mc_params) :: params
  logical :: resetseed, done
  character(len=256,kind=c_char) :: msg
  character(len=80) :: why
  double precision :: dum(1)
  integer(c_long_long) :: nstop
  integer :: inu, ierr
  !
  done = .false.
  if(compute_backend.eq.0) return
  why = ''
  if(compute_backend.ne.1) why = 'not yet on the GPU'
  if((igrid_type.ge.100).or.(igrid_coord.ne.0).or.amr_tree_present) &
       why = 'only regular Cartesian grids yet'
  if(scattering_mode.gt.1) why = 'only isotropic scattering yet'
  if((nillum.gt.0).or.(incl_extlum.ne.0).or.(incl_stellarsrc.ne.0).or. &
       (incl_heatsource.ne.0).or.(incl_thermbc.ne.0).or.(incl_quantum.ne.0)) &
       why = 'only stars and thermal dust emission as sources yet'
  if(alignment_mode.gt.0) why = 'no aligned grains yet'
  if((selectscat_iscat_first.ne.1).or.(selectscat_iscat_last.ne.1000000000)) &
       why = 'no scattering selection (analysis mode) yet'
  if((params%debug_write_stats.ne.0).or.(params%debug_write_path.ne.0)) &
       why = 'no debug output yet'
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
  call montecarlo_init(params,ierr,102,resetseed)
  if(mc_max_nr_scat_events.eq.0) then
     write(stdo,*) 'WARNING: Scattering is switched off (mc_max_nr_scat_events=0).'
     return
  endif
  call engine_export_grid()
  call engine_export_field(field_rho_dust)
  call engine_export_field(field_volume)
  call engine_export_scat()
  if(amrray_spheres_nr.gt.0) call engine_export_spheres()
  do inu=1,mc_nrfreq
     write(stdo,*) 'Wavelength nr ',inu,' corresponding to lambda=',  &
          1d4*cc/mc_frequencies(inu),' micron'
     call flush(stdo)
     call montecarlo_compute_freqdep_luminosities(params,mc_frequencies(inu))
     if(starlumtot+mc_thermemistot.le.0.d0) then
        write(stdo,*) 'ERROR in setup: There exists no source of photons.'
        stop
     endif
     call engine_export_sources()
     call engine_put(t_mc_thermemis_cum,mc_cumulthermemis)
     if(nstars.gt.0) then
        ierr = radmc_engine_run_mono(inu-1,params%nphot_mono,star_lum, &
             starlumtot,mc_thermemistot,mc_scat_maxtauabs, &
             mc_max_nr_scat_events,merge(1,0,mc_weighted_photons), &
             igrid_mirror,abs(iseed),tally_mode,mcscat_meanint, &
             int(mc_nrfreq,c_long_long), &
             nstop,msg,len(msg))
     else
        ierr = radmc_engine_run_mono(inu-1,params%nphot_mono,dum, &
             starlumtot,mc_thermemistot,mc_scat_maxtauabs, &
             mc_max_nr_scat_events,merge(1,0,mc_weighted_photons), &
             igrid_mirror,abs(iseed),tally_mode,mcscat_meanint, &
             int(mc_nrfreq,c_long_long), &
             nstop,msg,len(msg))
     endif
     if(ierr.ne.0) then
        write(stdo,*) 'ERROR: compute_backend: ',msg(1:index(msg,c_null_char)-1)
        stop
     endif
     if(nstop.gt.0) then
        write(stdo,*) 'ERROR: With mirror symmetry, stars must lie on z=0 plane.'
        stop 732
     endif
  enddo
end function engine_mcmono

end module engine_mono
