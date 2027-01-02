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
  public :: engine_export_field, engine_export_array, &
            field_cell_src, field_cell_alp, field_rho_dust, field_t_dust, &
            field_volume, field_grainalign_dir, field_grainalign_eff, &
            field_t_gas, field_n_electron, field_n_ion, field_n_molec, &
            field_gas_velocity, field_microturb, field_levelpop, &
            field_collpartner, field_escprob_length, field_nlte_maser, &
            field_lorentz_delta
  integer, parameter :: field_rho_dust = 0, field_t_dust = 1, &
                        field_volume = 2, field_grainalign_dir = 3, &
                        field_grainalign_eff = 4, field_t_gas = 5, &
                        field_n_electron = 6, field_n_ion = 7, &
                        field_cell_src = 8, field_cell_alp = 9, &
                        field_n_molec = 10, field_gas_velocity = 11, &
                        field_microturb = 12, field_levelpop = 13, &
                        field_collpartner = 14, &
                        field_escprob_length = 15, &
                        field_nlte_maser = 16, &
                        field_lorentz_delta = 17 ! RADMC_FIELD_*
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
  use rtglobal_module, only: dustdens, dusttemp, cellvolume, nrcells, &
       grainalign_dir, grainalign_eff, gastemp, electron_numdens, &
       ion_numdens, gas_chemspec_numberdens, gasvelocity, lines_microturb, &
       lines_levelpop, collpartner_numberdens, lines_escprob_lengthscale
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
  if(ifield.eq.field_grainalign_dir.and.allocated(grainalign_dir)) &
       ierr = radmc_engine_set_field(ifield,grainalign_dir,n,3)
  if(ifield.eq.field_grainalign_eff.and.allocated(grainalign_eff)) &
       ierr = radmc_engine_set_field(ifield,grainalign_eff,n,1)
  if(ifield.eq.field_t_gas.and.allocated(gastemp)) &
       ierr = radmc_engine_set_field(ifield,gastemp,n,1)
  if(ifield.eq.field_n_electron.and.allocated(electron_numdens)) &
       ierr = radmc_engine_set_field(ifield,electron_numdens,n,1)
  if(ifield.eq.field_n_ion.and.allocated(ion_numdens)) &
       ierr = radmc_engine_set_field(ifield,ion_numdens,n,1)
  if(ifield.eq.field_n_molec.and.allocated(gas_chemspec_numberdens)) &
       ierr = radmc_engine_set_field(ifield,gas_chemspec_numberdens,n, &
       size(gas_chemspec_numberdens,1))
  if(ifield.eq.field_gas_velocity.and.allocated(gasvelocity)) &
       ierr = radmc_engine_set_field(ifield,gasvelocity,n,3)
  if(ifield.eq.field_microturb.and.allocated(lines_microturb)) &
       ierr = radmc_engine_set_field(ifield,lines_microturb,n,1)
  if(ifield.eq.field_levelpop.and.allocated(lines_levelpop)) &
       ierr = radmc_engine_set_field(ifield,lines_levelpop,n, &
       size(lines_levelpop,1)*size(lines_levelpop,2))
  if(ifield.eq.field_collpartner.and.allocated(collpartner_numberdens)) &
       ierr = radmc_engine_set_field(ifield,collpartner_numberdens,n, &
       size(collpartner_numberdens,1))
  if(ifield.eq.field_escprob_length.and.allocated(lines_escprob_lengthscale)) &
       ierr = radmc_engine_set_field(ifield,lines_escprob_lengthscale,n,1)
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR: compute_backend: could not export cell field ', &
          ifield
     stop
  endif
end subroutine engine_export_field

!-----------------------------------------------------------------------
!  A field the caller owns, a(ncomp, nrcells); it must stay where it is
!  while the engine uses it
!-----------------------------------------------------------------------
subroutine engine_export_array(ifield,a,ncomp)
  use rtglobal_module, only: nrcells
  implicit none
  integer :: ifield, ncomp
  double precision :: a(*)
  if(radmc_engine_set_field(ifield,a,int(nrcells,c_long_long),ncomp).ne.0) &
       then
     write(stdo,*) 'ERROR: compute_backend: could not export cell field ', &
          ifield
     stop
  endif
end subroutine engine_export_array

end module export_fields
