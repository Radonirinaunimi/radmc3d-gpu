!=======================================================================
!  Tabulated scattering for the C++ engine, as montecarlo_init leaves it
!  (scattering_mode >= 3), so call this after it: the mu grid, the Z
!  matrix and its cumulative, and kappa_s, on the Monte Carlo frequencies.
!=======================================================================
module export_scat
  use engine_bridge, only: engine_put
  implicit none
  private
  public :: engine_export_scat
  ! RADMC_TABLE_SCAT_* of radmc_engine.h
  integer, parameter :: t_scat_mui=41, t_scat_zmatrix=42, t_scat_zcumul=43, &
       t_scat_kappa_s=44
contains

subroutine engine_export_scat()
  use rtglobal_module, only: scat_mui_grid
  use montecarlo_module, only: zmatrix, zcumul, kappa_s
  implicit none
  call engine_put(t_scat_mui,scat_mui_grid)
  call engine_put(t_scat_zmatrix,zmatrix)
  call engine_put(t_scat_zcumul,zcumul)
  call engine_put(t_scat_kappa_s,kappa_s)
end subroutine engine_export_scat

end module export_scat
