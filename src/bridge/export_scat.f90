!=======================================================================
!  The Monte Carlo opacities for the C++ engine, as montecarlo_init leaves
!  them, so call this after it: kappa_a, kappa_s and kappa_g, and for tabulated
!  scattering (scattering_mode >= 3) the mu and theta grids, the Z matrix and
!  its cumulative, on the Monte Carlo frequencies; and the phi tables of
!  polarized scattering (polarization_init).
!=======================================================================
module export_scat
  use engine_bridge, only: engine_put, engine_put_table
  implicit none
  private
  public :: engine_export_scat
  ! RADMC_TABLE_SCAT_* of radmc_engine.h
  integer, parameter :: t_scat_mui=41, t_scat_zmatrix=42, t_scat_zcumul=43, &
       t_scat_kappa_s=44, t_mc_kappa_a=45, t_mc_kappa_g=47, t_scat_thetai=48, &
       t_pol_phi=49
contains

subroutine engine_export_scat()
  use rtglobal_module, only: scat_mui_grid, scat_thetai_grid
  use montecarlo_module, only: zmatrix, zcumul, kappa_s, kappa_a, kappa_g
  use polarization_module
  implicit none
  double precision :: phi(pol_nphi+1,3)
  call engine_put(t_scat_mui,scat_mui_grid)
  call engine_put(t_scat_zmatrix,zmatrix)
  call engine_put(t_scat_zcumul,zcumul)
  call engine_put(t_scat_kappa_s,kappa_s)
  call engine_put(t_mc_kappa_a,kappa_a)
  call engine_put(t_mc_kappa_g,kappa_g)
  call engine_put(t_scat_thetai,scat_thetai_grid)
  if(.not.polarization_initialized) call polarization_init()
  phi(:,1) = pol_lin
  phi(:,2) = pol_intcos2phi
  phi(:,3) = pol_intsin2phi
  call engine_put_table(t_pol_phi,phi,pol_nphi+1,3)
end subroutine engine_export_scat

end module export_scat
