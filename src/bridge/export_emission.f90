!=======================================================================
!  Emission tables for the C++ engine, as make_emiss_dbase (and, with the
!  modified random walk, mrw_make_planckopac_dbase) leave them, so call
!  this after them. Absent tables are removed.
!=======================================================================
module export_emission
  use engine_bridge, only: engine_put, engine_put_table
  implicit none
  private
  public :: engine_export_emission
  ! RADMC_TABLE_DB_* and RADMC_TABLE_MRW_* of radmc_engine.h
  integer, parameter :: t_db_temp=21, t_db_enertemp=22, &
       t_db_logenertemp=23, t_db_cumulnorm=24, t_mrw_temp=25, &
       t_mrw_kappa_planck=26, t_mrw_freq=50
contains

subroutine engine_export_emission()
  use montecarlo_module, only: db_temp, db_enertemp, db_logenertemp, &
       db_cumulnorm, mrw_db_temp, mrw_db_kappa_abs_planck
  use rtglobal_module, only: freq_nu, freq_dnu, freq_nr
  implicit none
  call engine_put(t_db_temp,db_temp)
  call engine_put(t_db_enertemp,db_enertemp)
  call engine_put(t_db_logenertemp,db_logenertemp)
  call engine_put(t_db_cumulnorm,db_cumulnorm)
  call engine_put(t_mrw_temp,mrw_db_temp)
  call engine_put(t_mrw_kappa_planck,mrw_db_kappa_abs_planck)
  call engine_put_table(t_mrw_freq,[freq_nu(1:freq_nr),freq_dnu(1:freq_nr)], &
       freq_nr,2)
end subroutine engine_export_emission

end module export_emission
