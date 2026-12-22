!=======================================================================
!  Radiation sources for the C++ engine: the sampling tables and totals
!  as montecarlo_compute_total_luminosities leaves them, so call this
!  after it. Absent sources (unallocated arrays) are removed.
!=======================================================================
module export_sources
  use engine_bridge, only: engine_put_table, engine_put_itable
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
       t_bc_cumspec=20
  integer, parameter :: i_cellindex=0, i_star_cell=1, i_star_sphere=2
contains

subroutine engine_export_sources()
  use rtglobal_module
  use stars_module
  use montecarlo_module, only: mc_bc_lumall, mc_bc_lumcum, mc_bc_cumspec
  implicit none
  call engine_put_table(t_totals,(/starlumtot,extlumtot,heatsourcelumtot, &
       stellarsrclumtot,mc_bc_lumall/),5,1)
  call engine_put_table(t_contsph,(/grid_contsph_x,grid_contsph_y, &
       grid_contsph_z,grid_contsph_r/),4,1)
  call engine_put_itable(i_cellindex,cellindex,size(cellindex),1)
  call engine_put_itable(i_star_sphere,(/merge(1,0,star_sphere)/),1,1)
  call engine_put_table(t_bc_lumcum,mc_bc_lumcum,7,1)
  call put2(t_star_pos,star_pos)
  call put1(t_star_r,star_r)
  call put1(t_star_lum,star_lum)
  call put1(t_star_fraclum,star_fraclum)
  call put1(t_star_lumcum,star_lumcum)
  call put2(t_star_spec_cum,star_spec_cum)
  if(.not.allocated(star_cellindex)) call engine_put_itable(i_star_cell, &
       (/0/),0,0)
  if(allocated(star_cellindex)) call engine_put_itable(i_star_cell, &
       star_cellindex,size(star_cellindex),1)
  call put1(t_illum_costheta,illum_costheta)
  call put1(t_illum_phi,illum_phi)
  call put1(t_illum_fluxtot,illum_fluxtot)
  call put1(t_illum_fluxtot_cum,illum_fluxtot_cum)
  call put2(t_illum_spec_cum,illum_flux_unprojected_cum)
  call put1(t_extlum_cum,extlum_intens_cum)
  call put1(t_heatsource_cum,heatsource_cum)
  call put1(t_stellarsrc_lumcum,stellarsrc_lumcum)
  call put2(t_stellarsrc_dens,stellarsrc_dens)
  call put1(t_stellarsrc_templum,stellarsrc_templateslum)
  call put2(t_stellarsrc_speccum,stellarsrc_speccum)
  call put3(t_bc_cumspec,mc_bc_cumspec)
contains
  ! Table id from the array a, if it is allocated, with its sizes
  subroutine put1(id,a)
    integer :: id
    double precision, allocatable :: a(:)
    if(.not.allocated(a)) call engine_put_table(id,(/0.d0/),0,0)
    if(allocated(a)) call engine_put_table(id,a,size(a),1)
  end subroutine put1
  subroutine put2(id,a)
    integer :: id
    double precision, allocatable :: a(:,:)
    if(.not.allocated(a)) call engine_put_table(id,(/0.d0/),0,0)
    if(allocated(a)) call engine_put_table(id,a,size(a,1),size(a,2))
  end subroutine put2
  subroutine put3(id,a)
    integer :: id
    double precision, allocatable :: a(:,:,:)
    if(.not.allocated(a)) call engine_put_table(id,(/0.d0/),0,0)
    if(allocated(a)) call engine_put_table(id,a,size(a,1),size(a)/size(a,1))
  end subroutine put3
end subroutine engine_export_sources

end module export_sources
