!=======================================================================
!  Aligned-grain tables for the C++ engine, as montecarlo_init leaves
!  them (alignment_mode > 0), so call this after it; and the camera's. The alignment
!  fields themselves go through engine_export_field (export_fields).
!=======================================================================
module export_align
  use engine_bridge, only: engine_put
  implicit none
  private
  public :: engine_export_align, engine_export_cam_align
  ! RADMC_TABLE_ALIGN_*, _CAM_ALIGN_* of radmc_engine.h
  integer, parameter :: t_align_mu=27, t_align_orth=28, t_align_para=29, &
       t_align_opcumul=30, t_cam_align_mu=52, t_cam_align_orth=53,        &
       t_cam_align_para=54
contains

subroutine engine_export_align()
  use montecarlo_module, only: mc_align_mu, mc_align_orth, mc_align_para, &
       mc_align_opcumul
  implicit none
  call engine_put(t_align_mu,mc_align_mu)
  call engine_put(t_align_orth,mc_align_orth)
  call engine_put(t_align_para,mc_align_para)
  call engine_put(t_align_opcumul,mc_align_opcumul)
end subroutine engine_export_align

! The camera's: at its frequencies, as sources_init leaves them
subroutine engine_export_cam_align()
  use sources_module, only: sources_align_mu, sources_align_orth, &
       sources_align_para
  implicit none
  call engine_put(t_cam_align_mu,sources_align_mu)
  call engine_put(t_cam_align_orth,sources_align_orth)
  call engine_put(t_cam_align_para,sources_align_para)
end subroutine engine_export_cam_align

end module export_align
