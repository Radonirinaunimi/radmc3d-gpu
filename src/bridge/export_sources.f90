!=======================================================================
!  Radiation sources for the C++ engine: the sampling tables and totals
!  as montecarlo_compute_total_luminosities leaves them, so call this
!  after it. Absent sources (unallocated arrays) are removed.
!=======================================================================
module export_sources
  use engine_bridge, only: engine_put, engine_put_table, engine_put_itable
  implicit none
  private
  public :: engine_export_sources
  ! RADMC_TABLE_* and RADMC_ITABLE_* of radmc_engine.h
  integer, parameter :: t_totals=0, t_contsph=1, t_star_pos=2, t_star_r=3, &
       t_star_lum=4, t_star_fraclum=5, t_star_lumcum=6, t_star_spec_cum=7, &
       t_illum_costheta=8, t_illum_phi=9, t_illum_fluxtot=10, &
       t_illum_fluxtot_cum=11, t_illum_spec_cum=12, t_extlum_cum=13, &
       t_heatsource_cum=14, t_stellarsrc_lumcum=15, t_stellarsrc_dens=16, &
       t_stellarsrc_templum=17, t_stellarsrc_speccum=18, t_bc_lumcum=19, &
       t_bc_cumspec=20, t_bc_eps=51
  integer, parameter :: i_cellindex=0, i_star_cell=1, i_star_sphere=2
contains

subroutine engine_export_sources()
  use rtglobal_module
  use stars_module
  use amr_module, only: amr_grid_xi, amr_grid_nx, amr_grid_ny, amr_grid_nz, &
       amr_levelmax
  use montecarlo_module, only: mc_bc_lumall, mc_bc_lumcum, mc_bc_cumspec
  implicit none
  double precision :: eps(2,3)
  integer :: n(3), idir
  call engine_put_table(t_totals,(/starlumtot,extlumtot,heatsourcelumtot, &
       stellarsrclumtot,mc_bc_lumall/),5,1)
  call engine_put_table(t_contsph,(/grid_contsph_x,grid_contsph_y, &
       grid_contsph_z,grid_contsph_r/),4,1)
  call engine_put_itable(i_cellindex,cellindex,size(cellindex),1)
  call engine_put_itable(i_star_sphere,(/merge(1,0,star_sphere)/),1,1)
  call engine_put_table(t_bc_lumcum,mc_bc_lumcum,7,1)
  call engine_put(t_star_pos,star_pos)
  call engine_put(t_star_r,star_r)
  call engine_put(t_star_lum,star_lum)
  call engine_put(t_star_fraclum,star_fraclum)
  call engine_put(t_star_lumcum,star_lumcum)
  call engine_put(t_star_spec_cum,star_spec_cum)
  if(.not.allocated(star_cellindex)) call engine_put_itable(i_star_cell, &
       (/0/),0,0)
  if(allocated(star_cellindex)) call engine_put_itable(i_star_cell, &
       star_cellindex,size(star_cellindex),1)
  call engine_put(t_illum_costheta,illum_costheta)
  call engine_put(t_illum_phi,illum_phi)
  call engine_put(t_illum_fluxtot,illum_fluxtot)
  call engine_put(t_illum_fluxtot_cum,illum_fluxtot_cum)
  call engine_put(t_illum_spec_cum,illum_flux_unprojected_cum)
  call engine_put(t_extlum_cum,extlum_intens_cum)
  call engine_put(t_heatsource_cum,heatsource_cum)
  call engine_put(t_stellarsrc_lumcum,stellarsrc_lumcum)
  call engine_put(t_stellarsrc_dens,stellarsrc_dens)
  call engine_put(t_stellarsrc_templum,stellarsrc_templateslum)
  call engine_put(t_stellarsrc_speccum,stellarsrc_speccum)
  call engine_put(t_bc_cumspec,mc_bc_cumspec)
  !
  ! The walls' epsdist, as walk_full_path_bjorkmanwood and _scat
  !
  eps(:,:) = 0.d0
  n = (/amr_grid_nx,amr_grid_ny,amr_grid_nz/)
  if(incl_thermbc.ne.0) then
     do idir=1,3
        if(n(idir).lt.2) cycle
        eps(1,idir) = 1d-4*(amr_grid_xi(2,idir)-amr_grid_xi(1,idir))/ &
             (2**amr_levelmax)
        eps(2,idir) = 1d-4*(amr_grid_xi(n(idir),idir)- &
             amr_grid_xi(n(idir)-1,idir))/(2**amr_levelmax)
     enddo
  endif
  call engine_put_table(t_bc_eps,eps,2,3)
end subroutine engine_export_sources

end module export_sources
