!=======================================================================
!  Dust opacities for the C++ engine: the tables on the global frequency
!  grid, and each species' own grid from its opacity file (used by
!  find_dust_kappa_interpol where it covers the frequency).
!=======================================================================
module export_dust
  use iso_c_binding
  use constants_module, only: stdo
  implicit none
  private
  public :: engine_export_dust
  interface
     integer(c_int) function radmc_engine_set_dust_opacity(nspec,nfreq, &
          freq,kabs,ksca,g,nown,ofreq,okabs,oksca,og) bind(c)
       import :: c_int, c_double
       integer(c_int), value :: nspec, nfreq
       real(c_double) :: freq(*), kabs(*), ksca(*), g(*)
       integer(c_int) :: nown(*)
       real(c_double) :: ofreq(*), okabs(*), oksca(*), og(*)
     end function radmc_engine_set_dust_opacity
  end interface
contains

subroutine engine_export_dust()
  use rtglobal_module, only: freq_nu, freq_nr
  use dust_module
  implicit none
  integer :: nown(dust_nr_species), is, i
  double precision, allocatable :: o(:,:)   ! own grids: freq, kabs, ksca, g
  nown = 0
  if(allocated(dust_kappa_arrays)) nown = dust_kappa_arrays(:)%nrfreq
  allocate(o(max(sum(nown),1),4))
  i = 0
  do is=1,dust_nr_species
     if(nown(is).eq.0) cycle
     o(i+1:i+nown(is),1) = dust_kappa_arrays(is)%freq
     o(i+1:i+nown(is),2) = dust_kappa_arrays(is)%kappa_a
     o(i+1:i+nown(is),3) = dust_kappa_arrays(is)%kappa_s
     o(i+1:i+nown(is),4) = dust_kappa_arrays(is)%gfactor
     i = i + nown(is)
  enddo
  if(radmc_engine_set_dust_opacity(dust_nr_species,freq_nr,freq_nu, &
       dust_kappa_abs,dust_kappa_scat,dust_gfactor,nown, &
       o(:,1),o(:,2),o(:,3),o(:,4)).ne.0) then
     write(stdo,*) 'ERROR: compute_backend: could not copy the opacities'
     stop
  endif
end subroutine engine_export_dust

end module export_dust
