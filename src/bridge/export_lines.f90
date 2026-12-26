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
  public :: engine_export_lines, engine_lte_levelpop, it_active
  ! RADMC_TABLE_LINE_*, RADMC_ITABLE_LINE_* of radmc_engine.h
  integer, parameter :: t_umass=58, t_nu0=59, t_aud=60, t_energy=61, &
       t_gdeg=62, t_ll_eup=63, t_ll_edown=64, t_ll_gup=65, t_ll_gdown=66, &
       t_part_temp=67, t_part_func=68, it_species=5, it_levelup=6, &
       it_leveldown=7, it_levsub=8, it_active=9
  interface
     integer(c_int) function radmc_engine_lte_levelpop(pop,nsubmax,below, &
          above,msg,len) bind(c)
       import :: c_int, c_double, c_char
       real(c_double) :: pop(*)
       integer(c_int), value :: nsubmax, len
       integer(c_int) :: below, above
       character(kind=c_char) :: msg(*)
     end function radmc_engine_lte_levelpop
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
end subroutine engine_export_lines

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

end module export_lines
