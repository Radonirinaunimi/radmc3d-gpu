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
  public :: compute_backend, engine_parse_namelist, engine_start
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

end module engine_bridge
