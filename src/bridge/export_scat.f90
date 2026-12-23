!=======================================================================
!  The Monte Carlo opacities for the C++ engine, as montecarlo_init leaves
!  them, so call this after it: kappa_a, kappa_s and kappa_g, and for tabulated
!  scattering (scattering_mode >= 3) the mu grid, the Z matrix and its
!  cumulative, on the Monte Carlo frequencies.
!=======================================================================
module export_scat
  use engine_bridge, only: engine_put
  implicit none
  private
  public :: engine_export_scat
  ! RADMC_TABLE_SCAT_* of radmc_engine.h
  integer, parameter :: t_scat_mui=41, t_scat_zmatrix=42, t_scat_zcumul=43, &
       t_scat_kappa_s=44, t_mc_kappa_a=45, t_mc_kappa_g=47
contains

subroutine engine_export_scat()
  use rtglobal_module, only: scat_mui_grid
  use montecarlo_module, only: zmatrix, zcumul, kappa_s, kappa_a, kappa_g
  implicit none
  call engine_put(t_scat_mui,scat_mui_grid)
  call engine_put(t_scat_zmatrix,zmatrix)
  call engine_put(t_scat_zcumul,zcumul)
  call engine_put(t_scat_kappa_s,kappa_s)
  call engine_put(t_mc_kappa_a,kappa_a)
  call engine_put(t_mc_kappa_g,kappa_g)
end subroutine engine_export_scat

end module export_scat
