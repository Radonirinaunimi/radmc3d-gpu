!=======================================================================
!  Cell fields for the C++ engine, which reads these arrays in place (no
!  copy). Call engine_export_field again whenever a field changes or is
!  reallocated: the engine then refreshes its device copy, and only then.
!=======================================================================
module export_fields
  use iso_c_binding
  use constants_module, only: stdo
  implicit none
  private
  public :: engine_export_field, field_rho_dust, field_t_dust, field_volume
  integer, parameter :: field_rho_dust = 0, field_t_dust = 1, &
                        field_volume = 2                   ! RADMC_FIELD_*
  interface
     integer(c_int) function radmc_engine_set_field(field,a,ncells,ncomp) &
          bind(c)
       import :: c_int, c_long_long, c_double
       integer(c_int), value :: field, ncomp
       integer(c_long_long), value :: ncells
       real(c_double) :: a(*)
     end function radmc_engine_set_field
  end interface
contains

subroutine engine_export_field(ifield)
  use rtglobal_module, only: dustdens, dusttemp, cellvolume, nrcells
  use dust_module, only: dust_nr_species
  implicit none
  integer :: ifield, ierr
  integer(c_long_long) :: n
  n    = nrcells
  ierr = 1
  if(ifield.eq.field_rho_dust.and.allocated(dustdens)) &
       ierr = radmc_engine_set_field(ifield,dustdens,n,dust_nr_species)
  if(ifield.eq.field_t_dust.and.allocated(dusttemp)) &
       ierr = radmc_engine_set_field(ifield,dusttemp,n,dust_nr_species)
  if(ifield.eq.field_volume.and.allocated(cellvolume)) &
       ierr = radmc_engine_set_field(ifield,cellvolume,n,1)
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR: compute_backend: could not export cell field ', &
          ifield
     stop
  endif
end subroutine engine_export_field

end module export_fields
