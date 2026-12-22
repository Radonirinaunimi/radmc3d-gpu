!=======================================================================
!  Aligned-grain tables for the C++ engine, as montecarlo_init leaves
!  them (alignment_mode > 0), so call this after it. The alignment
!  fields themselves go through engine_export_field (export_fields).
!=======================================================================
module export_align
  use engine_bridge, only: engine_put
  implicit none
  private
  public :: engine_export_align
  ! RADMC_TABLE_ALIGN_* of radmc_engine.h
  integer, parameter :: t_align_mu=27, t_align_orth=28, t_align_para=29, &
       t_align_opcumul=30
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

end module export_align
