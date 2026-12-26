!=======================================================================
!  Line data for the C++ engine, as read_lines_all leaves it: the
!  molecular data and partition functions per species, as tables; the
!  cell arrays (number densities, velocity, microturbulence, level
!  populations) as fields, read in place. Call engine_export_lines again
!  after the level subset or the populations change.
!=======================================================================
module export_lines
  use iso_c_binding
  use engine_bridge, only: engine_put, engine_put_itable, compute_backend
  use export_fields
  implicit none
  private
  ! The engine's fields view these: lines_mode -3, -4's populations, masers
  double precision, allocatable, target :: flypop(:,:,:), flymaser(:)
  public :: engine_export_lines, engine_lte_levelpop, engine_nlte_levelpop, &
       engine_nlte_fly, it_active
  ! RADMC_TABLE_LINE_*, RADMC_ITABLE_LINE_* of radmc_engine.h
  integer, parameter :: t_umass=58, t_nu0=59, t_aud=60, t_energy=61, &
       t_gdeg=62, t_ll_eup=63, t_ll_edown=64, t_ll_gup=65, t_ll_gdown=66, &
       t_part_temp=67, t_part_func=68, it_species=5, it_levelup=6, &
       it_leveldown=7, it_levsub=8, it_active=9, t_coll_temp=69, &
       t_coll_rate=70, it_coll=10, it_coll_up=11, it_coll_down=12
  interface
     integer(c_int) function radmc_engine_lte_levelpop(pop,nsubmax,below, &
          above,msg,len) bind(c)
       import :: c_int, c_double, c_char
       real(c_double) :: pop(*)
       integer(c_int), value :: nsubmax, len
       integer(c_int) :: below, above
       character(kind=c_char) :: msg(*)
     end function radmc_engine_lte_levelpop
     integer(c_int) function radmc_engine_nlte_levelpop(ip,dp,pop,flags, &
          stats,ilevmax,msg,len) bind(c)
       import :: c_int, c_double, c_char
       integer(c_int) :: ip(*), flags(*), ilevmax(*)
       real(c_double) :: dp(*), pop(*), stats(*)
       integer(c_int), value :: len
       character(kind=c_char) :: msg(*)
     end function radmc_engine_nlte_levelpop
  end interface
contains

subroutine engine_export_lines()
  use rtglobal_module, only: gastemp, gas_chemspec_numberdens, gasvelocity, &
       lines_microturb, lines_levelpop
  use lines_module
  implicit none
  integer, allocatable :: spec(:,:)
  integer :: ispec,ns
  ns = lines_nr_species
  call engine_put(t_umass,lines_umass)
  call engine_put(t_nu0,lines_nu0)
  call engine_put(t_aud,lines_aud)
  call engine_put(t_energy,lines_level_energy_cminv)
  call engine_put(t_gdeg,lines_level_gdeg)
  call engine_put(t_ll_eup,lines_linelist_eup)
  call engine_put(t_ll_edown,lines_linelist_edown)
  call engine_put(t_ll_gup,lines_linelist_gup)
  call engine_put(t_ll_gdown,lines_linelist_gdown)
  call engine_put(t_part_temp,lines_partition_temperature)
  call engine_put(t_part_func,lines_partition_function)
  allocate(spec(6,max(ns,1)))
  spec = 0
  do ispec=1,ns
     if(lines_species_fullmolec(ispec)) spec(1,ispec) = 1
     spec(2,ispec) = lines_nrlevels(ispec)
     spec(3,ispec) = lines_nrlines(ispec)
     if(allocated(lines_nrlevels_subset)) &
          spec(4,ispec) = lines_nrlevels_subset(ispec)
     if(allocated(lines_nrlines_subset)) &
          spec(5,ispec) = lines_nrlines_subset(ispec)
     if(allocated(lines_partition_ntemp)) &
          spec(6,ispec) = lines_partition_ntemp(ispec)
  enddo
  call engine_put_itable(it_species,spec,6,ns)
  call iput(it_levelup,lines_levelup)
  call iput(it_leveldown,lines_leveldown)
  call iput(it_levsub,lines_levels_subset)
  ! microturbulence and stored populations are optional
  if(allocated(gastemp)) call engine_export_field(field_t_gas)
  if(allocated(gas_chemspec_numberdens)) call engine_export_field(field_n_molec)
  if(allocated(gasvelocity)) call engine_export_field(field_gas_velocity)
  if(allocated(lines_microturb)) call engine_export_field(field_microturb)
  if(allocated(lines_levelpop)) call engine_export_field(field_levelpop)
  call export_collisions()
end subroutine engine_export_lines

!-----------------------------------------------------------------------
!  The collision rates and the partner number densities (lines_mode >= 3)
!-----------------------------------------------------------------------
subroutine export_collisions()
  use rtglobal_module, only: collpartner_numberdens, lines_escprob_lengthscale
  use lines_module
  implicit none
  integer, allocatable :: coll(:,:,:)
  integer :: ispec,np,ns,m
  ns = lines_nr_species
  np = max(lines_collisions_npartmax,1)
  call engine_put(t_coll_temp,lines_collisions_temperatures)
  call engine_put(t_coll_rate,lines_collisions_rates)
  allocate(coll(4,np,max(ns,1)))
  coll = 0
  if(allocated(lines_collisions_ntemp)) coll(1,:,1:ns) = lines_collisions_ntemp
  if(allocated(lines_collisions_ntrans)) coll(2,:,1:ns) = lines_collisions_ntrans
  do ispec=1,ns
     if(allocated(lines_collisions_npartners_used)) &
          coll(3,1,ispec) = lines_collisions_npartners_used(ispec)
     if(allocated(lines_collisions_partners)) then
        m = min(np,size(lines_collisions_partners,1))
        coll(4,1:m,ispec) = lines_collisions_partners(1:m,ispec)
     endif
  enddo
  call engine_put_itable(it_coll,coll,4,np*ns)
  call iput3(it_coll_up,lines_collisions_levelup)
  call iput3(it_coll_down,lines_collisions_leveldown)
  if(allocated(collpartner_numberdens)) call engine_export_field(field_collpartner)
  if(allocated(lines_escprob_lengthscale)) &
       call engine_export_field(field_escprob_length)
end subroutine export_collisions

!-----------------------------------------------------------------------
!  Why Fortran must compute the non-LTE populations (lines_mode 3, 4, -3,
!  -4): '' if the engine can. Where Fortran stops (no collision data) too.
!-----------------------------------------------------------------------
function nlte_why() result(why)
  use rtglobal_module, only: gasvelocity, lines_escprob_lengthscale, &
       igrid_type, igrid_coord
  use lines_module
  implicit none
  character(len=80) :: why
  integer :: ispec
  why = ''
  if((igrid_type.ge.100).or.(igrid_coord.ge.200)) why = 'cylindrical or unstructured grids'
  if((abs(lines_mode).eq.3).and.(.not.allocated(gasvelocity))) why = 'no velocity field'
  if((abs(lines_mode).eq.3).and.allocated(lines_escprob_lengthscale).and. &
       (lines_profile.ne.0)) why = 'the escape probability with the Voigt profile'
  if(lines_maxnrlevels.gt.500) why = 'more than 500 levels'
  do ispec=1,lines_nr_species
     if(lines_species_fullmolec(ispec)) then
        if((lines_collisions_npartners(ispec).eq.0).or. &
             (lines_collisions_npartners_used(ispec).eq.0)) why = 'no collision data'
     endif
  enddo
end function nlte_why

!-----------------------------------------------------------------------
!  The engine's non-LTE populations of all cells into pop: all levels
!  (full, pop(lines_maxnrlevels,nspec,nrcells)) or the stored subset
!  (lines_levelpop's shape). flags, stats, ilev: radmc_engine_nlte_levelpop's.
!-----------------------------------------------------------------------
subroutine nlte_run(pop,full,flags,stats,ilev)
  use constants_module, only: stdo
  use amr_module, only: amr_xdim, amr_ydim, amr_zdim
  use engine_bridge, only: engine_export_grid
  use lines_module
  implicit none
  double precision :: pop(*)
  logical :: full
  integer(c_int) :: flags(*), ilev(*)
  real(c_double) :: stats(2)
  integer(c_int) :: ip(11)
  real(c_double) :: dp(3)
  character(len=256,kind=c_char) :: msg
  call engine_export_grid()
  call engine_export_lines()
  ip = (/abs(lines_mode),lines_nonlte_maxiter,amr_xdim,amr_ydim,amr_zdim, &
       lines_maxnrlevels,lines_maxnrlines,lines_collisions_npartmax,           &
       lines_collisions_ntransmax,                                             &
       merge(lines_maxnrlevels,lines_nrlevels_subset_max,full),merge(1,0,full)/)
  dp = (/lines_nonlte_convcrit,lines_solving_speed,lines_tbg/)
  if(radmc_engine_nlte_levelpop(ip,dp,pop,flags,stats,ilev,msg,256).ne.0) then
     write(stdo,*) 'ERROR: compute_backend: ',msg(1:index(msg,c_null_char)-1)
     stop
  endif
end subroutine nlte_run

!-----------------------------------------------------------------------
!  The non-LTE populations (lines_mode 3, LVG, and 4, optically thin) of
!  all cells into lines_levelpop on the engine, but for the cells where
!  redo(icell) comes back .true.: there Fortran would print (a singular
!  matrix, no convergence, negative populations, no neighbours), so it
!  recomputes them. All are .true. if Fortran must do everything: the
!  Fortran backend, nlte_why, or a gas temperature beyond a collision
!  table (Fortran stops). Adds the LVG iteration counts and the levels
!  populated above 1e-15 (ilevmax_15) of the engine's cells.
!-----------------------------------------------------------------------
subroutine engine_nlte_levelpop(redo,ilevmax_15)
  use constants_module, only: stdo
  use rtglobal_module, only: lines_levelpop, lines_maser_warning, nrcells
  use lines_module
  implicit none
  logical :: redo(0:nrcells)
  integer :: ilevmax_15(lines_nr_species)
  integer(c_int), allocatable :: flags(:)
  integer(c_int) :: ilev(lines_nr_species)
  real(c_double) :: stats(2)
  character(len=80) :: why
  redo(:) = .true.
  redo(0) = .false.
  if(compute_backend.eq.0) return
  why = nlte_why()
  if(why.ne.'') then
     write(stdo,*) 'compute_backend: ',trim(why),'; the populations are computed in Fortran'
     return
  endif
  allocate(flags(nrcells))
  ilev = 0
  call nlte_run(lines_levelpop,.false.,flags,stats,ilev)
  if(any(iand(flags,4).ne.0)) then
     write(stdo,*) 'compute_backend: a gas temperature beyond a collision', &
          ' table; the populations are computed in Fortran'
     return
  endif
  redo(1:nrcells) = iand(flags,1).ne.0
  if(any((iand(flags,2).ne.0).and.(.not.redo(1:nrcells)))) &
       lines_maser_warning = .true.
  lines_lvgesc_nriter   = lines_lvgesc_nriter + stats(1)
  lines_lvgesc_nrsolves = lines_lvgesc_nrsolves + stats(2)
  ilevmax_15 = max(ilevmax_15,ilev)
  call engine_export_field(field_levelpop)   ! changed in place
end subroutine engine_nlte_levelpop

!-----------------------------------------------------------------------
!  lines_mode -3, -4 (non-LTE populations on the fly, in images): the
!  populations of all levels of every cell into LEVELPOP, as Fortran
!  computes them for each ray segment (from the cell's values only), and
!  NLTE_MASER. why: '' or why Fortran must trace the image (nlte_why, or
!  a cell where Fortran would print or stop).
!-----------------------------------------------------------------------
subroutine engine_nlte_fly(why)
  use rtglobal_module, only: nrcells
  use lines_module
  implicit none
  character(len=*) :: why
  integer(c_int), allocatable :: flags(:)
  integer(c_int) :: ilev(lines_nr_species)
  real(c_double) :: stats(2)
  why = nlte_why()
  if(why.ne.'') return
  if(allocated(flypop)) deallocate(flypop,flymaser)
  allocate(flypop(lines_maxnrlevels,lines_nr_species,nrcells),flags(nrcells))
  allocate(flymaser(nrcells))
  flypop = 0.d0
  ilev   = 0
  call nlte_run(flypop,.true.,flags,stats,ilev)
  if(any(iand(flags,5).ne.0)) then
     why = 'non-LTE populations Fortran computes itself'
     return
  endif
  flymaser = merge(1.d0,0.d0,iand(flags,2).ne.0)
  call engine_export_array(field_levelpop,flypop,lines_maxnrlevels*lines_nr_species)
  call engine_export_array(field_nlte_maser,flymaser,1)
end subroutine engine_nlte_fly

!-----------------------------------------------------------------------
!  The LTE populations (lines_mode 1) of all cells into lines_levelpop,
!  allocated, on the engine; .false. if Fortran must compute them (the
!  Fortran backend, or a temperature beyond a partition table: Fortran
!  then stops with its message)
!-----------------------------------------------------------------------
function engine_lte_levelpop() result(done)
  use constants_module, only: stdo
  use rtglobal_module, only: lines_levelpop, lines_pfunc_outofrange
  implicit none
  logical :: done
  integer(c_int) :: below, above
  character(len=256,kind=c_char) :: msg
  done = .false.
  if(compute_backend.eq.0) return
  call engine_export_lines()
  if(radmc_engine_lte_levelpop(lines_levelpop,size(lines_levelpop,1), &
       below,above,msg,256).ne.0) then
     write(stdo,*) 'ERROR: compute_backend: ',msg(1:index(msg,c_null_char)-1)
     stop
  endif
  if(above.ne.0) then
     write(stdo,*) 'compute_backend: a gas temperature beyond a partition', &
          ' function; the populations are computed in Fortran'
     return
  endif
  if(below.ne.0) lines_pfunc_outofrange = .true.
  call engine_export_field(field_levelpop)   ! changed in place
  done = .true.
end function engine_lte_levelpop

subroutine iput(id,a)
  implicit none
  integer :: id
  integer, allocatable :: a(:,:)
  if(.not.allocated(a)) call engine_put_itable(id,(/0/),0,0)
  if(allocated(a)) call engine_put_itable(id,a,size(a,1),size(a,2))
end subroutine iput

subroutine iput3(id,a)
  implicit none
  integer :: id
  integer, allocatable :: a(:,:,:)
  if(.not.allocated(a)) call engine_put_itable(id,(/0/),0,0)
  if(allocated(a)) call engine_put_itable(id,a,size(a,1),size(a)/size(a,1))
end subroutine iput3

end module export_lines
