!=======================================================================
!  Bridge to the C++ engine (engine/include/radmc_engine.h).
!
!  The radmc3d.inp keyword compute_backend selects who does the work:
!     fortran   the Fortran code of RADMC-3D (default)
!     cpu       the engine on the host (OpenMP)
!     cuda      the engine on a CUDA GPU
!=======================================================================
module engine_bridge
  use iso_c_binding
  use constants_module, only: stdo
  implicit none
  private
  public :: compute_backend, engine_parse_namelist, engine_start, &
            engine_export_grid
  !
  ! 0 = fortran, otherwise RADMC_BACKEND_CPU (1) or RADMC_BACKEND_CUDA (2)
  !
  integer, save :: compute_backend = 0
  integer(c_int), parameter :: engine_abi = 1   ! RADMC_ENGINE_ABI
  !
  interface
     integer(c_int) function radmc_engine_init(abi,backend,msg,len) bind(c)
       import :: c_int, c_char
       integer(c_int), value :: abi, backend, len
       character(kind=c_char) :: msg(*)
     end function radmc_engine_init
     integer(c_int) function radmc_engine_set_regular_grid(coord,n,cyclic, &
          xi0,xi1,xi2) bind(c)
       import :: c_int, c_double
       integer(c_int), value :: coord
       integer(c_int) :: n(3), cyclic(3)
       real(c_double) :: xi0(*), xi1(*), xi2(*)
     end function radmc_engine_set_regular_grid
  end interface
  !
contains

!-----------------------------------------------------------------------
!  Read compute_backend from radmc3d.inp; called by read_radmcinp_file.
!-----------------------------------------------------------------------
subroutine engine_parse_namelist()
  use namelist_module
  implicit none
  character*90 :: word
  integer :: len
  word = 'fortran'
  len  = 7
  call parse_input_word('compute_backend@              ',word,len)
  select case (word(1:len))
  case ('fortran')
     compute_backend = 0
  case ('cpu')
     compute_backend = 1
  case ('cuda')
     compute_backend = 2
  case default
     write(stdo,*) 'ERROR in radmc3d.inp: compute_backend must be fortran,'
     write(stdo,*) '      cpu or cuda, not ',word(1:len)
     stop
  end select
end subroutine engine_parse_namelist

!-----------------------------------------------------------------------
!  Start the engine, once the number of OpenMP threads is set.
!-----------------------------------------------------------------------
subroutine engine_start()
  implicit none
  character(len=256,kind=c_char) :: msg
  integer :: status
  if(compute_backend.eq.0) return
  status = radmc_engine_init(engine_abi,compute_backend,msg,len(msg))
  msg = msg(1:index(msg,c_null_char)-1)
  if(status.ne.0) then
     write(stdo,*) 'ERROR: could not start compute_backend: ',trim(msg)
     stop
  endif
  write(stdo,*) 'Compute backend: ',trim(msg)
end subroutine engine_start

!-----------------------------------------------------------------------
!  Copy the grid into the engine. Only regular grids so far.
!-----------------------------------------------------------------------
subroutine engine_export_grid()
  use amr_module
  use rtglobal_module, only: igrid_coord
  implicit none
  integer :: n(3), cyclic(3)
  if(amr_tree_present) then
     write(stdo,*) 'ERROR: compute_backend: only regular grids so far'
     stop
  endif
  n      = (/amr_grid_nx,amr_grid_ny,amr_grid_nz/)
  cyclic = merge(1,0,amr_cyclic_xyz)
  if(radmc_engine_set_regular_grid(igrid_coord,n,cyclic,amr_grid_xi(:,1), &
       amr_grid_xi(:,2),amr_grid_xi(:,3)).ne.0) then
     write(stdo,*) 'ERROR: compute_backend: could not copy the grid'
     stop
  endif
end subroutine engine_export_grid

end module engine_bridge
