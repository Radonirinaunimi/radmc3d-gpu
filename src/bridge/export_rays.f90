!=======================================================================
!  Ray-stepping tables for the C++ engine. Spherical: as amrray_initialize
!  leaves them (so call this after it), sines and cosines of the theta and
!  phi interfaces at each level, and of the grid's edges. Stars as spheres:
!  as amrray_install_spheres leaves them (call this after it).
!=======================================================================
module export_rays
  use engine_bridge, only: engine_put, engine_put_table, engine_put_itable
  implicit none
  private
  public :: engine_export_rays, engine_export_spheres
  ! RADMC_TABLE_RAY_* of radmc_engine.h
  integer, parameter :: t_sintsq1=31, t_sintsq2=32, t_costsq1=33, &
       t_costsq2=34, t_sinp1=35, t_sinp2=36, t_cosp1=37, t_cosp2=38, &
       t_edges=39, t_spheres=40, it_sphidx=3
contains

subroutine engine_export_rays()
  use amr_module, only: amr_ydim, amr_zdim
  use amrray_module
  implicit none
  doubleprecision :: edges(14)
  call engine_put(t_sintsq1,amrray_finegrid_sintsq1)
  call engine_put(t_sintsq2,amrray_finegrid_sintsq2)
  call engine_put(t_costsq1,amrray_finegrid_costsq1)
  call engine_put(t_costsq2,amrray_finegrid_costsq2)
  call engine_put(t_sinp1,amrray_finegrid_sinp1)
  call engine_put(t_sinp2,amrray_finegrid_sinp2)
  call engine_put(t_cosp1,amrray_finegrid_cosp1)
  call engine_put(t_cosp2,amrray_finegrid_cosp2)
  edges = (/amrray_sint1,amrray_sint2,amrray_cost1,amrray_cost2,    &
            amrray_sinp1,amrray_sinp2,amrray_cosp1,amrray_cosp2,    &
            dble(theta1_sgn),dble(theta2_sgn),                      &
            merge(1.d0,0.d0,thetagrid_cross_equator),               &
            merge(1.d0,0.d0,amrray_mirror_equator),                 &
            dble(amr_ydim),dble(amr_zdim)/)
  call engine_put_table(t_edges,edges,14,1)
end subroutine engine_export_rays

subroutine engine_export_spheres()
  use amr_module, only: amr_nrleafs
  use amrray_module
  implicit none
  doubleprecision, allocatable :: s(:,:)
  integer :: i,n
  n = amrray_spheres_nr
  if(n.le.0) return
  allocate(s(5,n))
  do i=1,n
     s(:,i) = (/amrray_spheres_r(i),amrray_spheres_pos(:,i),             &
                merge(1.d0,0.d0,amrray_spheres_outsidegrid(i))/)
  enddo
  call engine_put_table(t_spheres,s,5,n)
  if(allocated(amrray_spheres_sphidx)) &
       call engine_put_itable(it_sphidx,amrray_spheres_sphidx,amr_nrleafs,1)
end subroutine engine_export_spheres

end module export_rays
