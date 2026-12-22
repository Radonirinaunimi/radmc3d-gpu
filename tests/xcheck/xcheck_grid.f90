!=======================================================================
!  Checks the engine's copy of the grid of the model in the current
!  directory against the Fortran grid: the volume of every cell, the cell
!  that contains each of 10^5 random points and, for an oct-tree, the
!  bounds of every leaf and its neighbours. Stops with status 1 on any
!  mismatch.
!=======================================================================
program xcheck_grid
  use iso_c_binding
  use constants_module
  use amr_module
  use rtglobal_module
  use ioput_module
  use engine_bridge
  implicit none
  interface
     integer(c_int) function xcheck_locate(x,y,z) bind(c)
       import :: c_int, c_double
       real(c_double), value :: x,y,z
     end function xcheck_locate
     real(c_double) function xcheck_volume(id) bind(c)
       import :: c_int, c_double
       integer(c_int), value :: id
     end function xcheck_volume
     subroutine xcheck_bounds(id,lo,hi) bind(c)
       import :: c_int, c_double
       integer(c_int), value :: id
       real(c_double) :: lo(3),hi(3)
     end subroutine xcheck_bounds
     integer(c_int) function xcheck_neighbors() bind(c)
       import :: c_int
     end function xcheck_neighbors
  end interface
  integer, parameter :: npt = 100000
  integer :: i,k,idx,nbadvol,nbadloc,nin,nbadbnd,nbadnbr
  type(amr_branch), pointer :: a
  double precision :: flo(3),fhi(3),elo(3),ehi(3)
  integer, allocatable :: seed(:)
  double precision :: u(3),p(3),lo(3),hi(3),r,ct,st
  !
  stdo = 6
  call read_grid_file()
  call postprocess_grid_for_use()
  call engine_export_grid()
  !
  nbadvol = 0
  do i=1,nrcells
     if(abs(xcheck_volume(i-1)-cellvolume(i)).gt.1d-14*cellvolume(i)) &
          nbadvol = nbadvol + 1
  enddo
  !
  nbadbnd = 0
  nbadnbr = 0
  if(amr_tree_present) then
     do i=1,amr_nrleafs
        a => amr_theleafs(i)%link
        do k=1,3
           flo(k) = amr_finegrid_xi(a%ixyzf(k),k,a%level)
           fhi(k) = amr_finegrid_xi(a%ixyzf(k)+1,k,a%level)
        enddo
        call xcheck_bounds(a%leafindex-1,elo,ehi)
        if(any(flo.ne.elo).or.any(fhi.ne.ehi)) nbadbnd = nbadbnd + 1
     enddo
     nbadnbr = xcheck_neighbors()
     write(stdo,*) 'leaves: ',amr_nrleafs,' bounds mismatches: ',nbadbnd, &
          ' neighbour mismatches: ',nbadnbr
  endif
  !
  ! Points 10% beyond the grid on each side; in spherical grids with
  ! log-uniform radius and isotropic direction, and every 10th point in
  ! the equatorial plane (z = 0, which locate treats specially)
  !
  lo = (/amr_grid_xi(1,1),amr_grid_xi(1,2),amr_grid_xi(1,3)/)
  hi = (/amr_grid_xi(amr_grid_nx+1,1),amr_grid_xi(amr_grid_ny+1,2), &
         amr_grid_xi(amr_grid_nz+1,3)/)
  call random_seed(size=k)
  allocate(seed(k))
  seed = 12345
  call random_seed(put=seed)
  nbadloc = 0
  nin     = 0
  do i=1,npt
     call random_number(u)
     if(igrid_coord.ge.100) then
        r  = 0.9d0*lo(1)*(1.1d0*hi(1)/(0.9d0*lo(1)))**u(1)
        ct = 1.d0 - 2.d0*u(2)
        st = sqrt(1.d0-ct*ct)
        p  = r*(/st*cos(twopi*u(3)),st*sin(twopi*u(3)),ct/)
        if(mod(i,10).eq.0) p(3) = 0.d0
     else
        p = lo - 0.1d0*(hi-lo) + 1.2d0*(hi-lo)*u
     endif
     call amr_findcellindex_general(p(1),p(2),p(3),idx)
     if(idx.gt.0) nin = nin + 1
     if(xcheck_locate(p(1),p(2),p(3))+1.ne.idx) nbadloc = nbadloc + 1
  enddo
  !
  write(stdo,*) 'cells: ',nrcells,' volume mismatches: ',nbadvol
  write(stdo,*) 'points: ',npt,' inside: ',nin,' locate mismatches: ',nbadloc
  if(nbadvol+nbadloc+nbadbnd+nbadnbr.gt.0) stop 1
end program xcheck_grid
