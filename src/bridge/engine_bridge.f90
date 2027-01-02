!=======================================================================
!  Bridge to the C++ engine (engine/include/radmc_engine.h).
!
!  The radmc3d.inp keyword compute_backend selects who does the work:
!     fortran   the Fortran code of RADMC-3D (default)
!     cpu       the engine on the host (OpenMP)
!     cuda      the engine on a CUDA GPU
!  and tally_mode how the engine's Monte Carlo adds up its tallies:
!     float     in double precision (default)
!     fixed     in integers, the same for any number of threads (tests)
!=======================================================================
module engine_bridge
  use iso_c_binding
  use constants_module, only: stdo, radmc_as_child, farm_nargs
  implicit none
  private
  public :: engine_rank, engine_ranks, engine_mpi_start, engine_mpi_stop
  public :: compute_backend, tally_mode, engine_parse_namelist, engine_start, &
            engine_export_grid, engine_put_table, engine_put_itable, &
            engine_put
  !
  ! engine_put(id,a): table id from the allocatable array a, with its
  ! sizes; removed if a is not allocated
  !
  interface engine_put
     module procedure put1, put2, put3, put4
  end interface
  !
  ! 0 = fortran, otherwise RADMC_BACKEND_CPU (1) or RADMC_BACKEND_CUDA (2)
  !
  integer, save :: compute_backend = 0
  integer, save :: tally_mode = 0      ! 0 = float, 1 = fixed
  !
  ! MPI rank of this process and number of ranks (0 and 1 without MPI).
  ! Only rank 0 prints and writes files.
  !
  integer, save :: engine_rank = 0, engine_ranks = 1
  integer(c_int), parameter :: engine_abi = 1   ! RADMC_ENGINE_ABI
  !
  interface
     subroutine radmc_engine_mpi_start(rank,size) bind(c)
       import :: c_int
       integer(c_int) :: rank, size
     end subroutine radmc_engine_mpi_start
     subroutine radmc_engine_mpi_stop() bind(c)
     end subroutine radmc_engine_mpi_stop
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
     integer(c_int) function radmc_engine_set_octree(nnodes,active,child0, &
          cell,level,ixyzf,nbr) bind(c)
       import :: c_int
       integer(c_int), value :: nnodes
       integer(c_int) :: active(3), child0(*), cell(*), level(*), ixyzf(*)
       integer(c_int) :: nbr(*)
     end function radmc_engine_set_octree
     integer(c_int) function radmc_engine_set_table(id,a,n0,n1) bind(c)
       import :: c_int, c_long_long, c_double
       integer(c_int), value :: id
       real(c_double) :: a(*)
       integer(c_long_long), value :: n0, n1
     end function radmc_engine_set_table
     integer(c_int) function radmc_engine_set_itable(id,a,n0,n1) bind(c)
       import :: c_int, c_long_long
       integer(c_int), value :: id
       integer(c_int) :: a(*)
       integer(c_long_long), value :: n0, n1
     end function radmc_engine_set_itable
  end interface
  !
contains

!-----------------------------------------------------------------------
!  Read compute_backend and tally_mode from radmc3d.inp; called by
!  read_radmcinp_file.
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
  word = 'float'
  len  = 5
  call parse_input_word('tally_mode@                   ',word,len)
  select case (word(1:len))
  case ('float')
     tally_mode = 0
  case ('fixed')
     tally_mode = 1
  case default
     write(stdo,*) 'ERROR in radmc3d.inp: tally_mode must be float or fixed,'
     write(stdo,*) '      not ',word(1:len)
     stop
  end select
end subroutine engine_parse_namelist

!-----------------------------------------------------------------------
!  Start the engine, once the number of OpenMP threads is set.
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!  Start MPI (if radmc3d was built with it), before anything is printed:
!  the other ranks print to /dev/null (stdo and write(*,*) alike).
!-----------------------------------------------------------------------
subroutine engine_mpi_start()
  use iso_fortran_env, only: output_unit
  implicit none
  integer(c_int) :: rank, size
  if(farm_nargs.ge.0) return ! farm_start did it: each rank on its own
  call radmc_engine_mpi_start(rank,size)
  engine_rank  = rank
  engine_ranks = size
  if(engine_rank.ne.0) open(unit=output_unit,file='/dev/null',action='write')
  if(engine_ranks.gt.1) write(stdo,*) 'MPI ranks: ',engine_ranks
end subroutine engine_mpi_start

subroutine engine_mpi_stop()
  implicit none
  call radmc_engine_mpi_stop()
end subroutine engine_mpi_stop

subroutine engine_start()
  implicit none
  character(len=256,kind=c_char) :: msg
  integer :: status
  if(radmc_as_child.and.(engine_ranks.gt.1)) then
     write(stdo,*) 'ERROR: radmc3d as a child process runs on one MPI rank only'
     stop
  endif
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
!  Copy the grid into the engine: the regular (base) grid, and the
!  oct-tree if there is one, flattened into arrays.
!-----------------------------------------------------------------------
subroutine engine_export_grid()
  use amr_module
  use rtglobal_module, only: igrid_coord
  implicit none
  integer :: n(3), cyclic(3)
  n      = (/amr_grid_nx,amr_grid_ny,amr_grid_nz/)
  cyclic = merge(1,0,amr_cyclic_xyz)
  if(radmc_engine_set_regular_grid(igrid_coord,n,cyclic,amr_grid_xi(:,1), &
       amr_grid_xi(:,2),amr_grid_xi(:,3)).ne.0) then
     write(stdo,*) 'ERROR: compute_backend: could not copy the grid'
     stop
  endif
  if(amr_tree_present) call export_octree()
end subroutine engine_export_grid

!-----------------------------------------------------------------------
!  Number the branches: base cell (ix,iy,iz) is node ix-1+nx*(iy-1+ny*(iz-1))
!  and the children of a node get consecutive numbers, x fastest. Then
!  translate the neighbour pointers into node numbers.
!-----------------------------------------------------------------------
subroutine export_octree()
  use amr_module
  implicit none
  integer, allocatable :: child0(:),cell(:),level(:),ixyzf(:,:)
  integer, allocatable :: nbr(:,:,:),node(:)
  type(amr_branch), pointer :: a
  integer :: next,ix,iy,iz,i,ilr,idir
  allocate(child0(0:amr_nrbranches-1),cell(0:amr_nrbranches-1))
  allocate(level(0:amr_nrbranches-1),ixyzf(3,0:amr_nrbranches-1))
  allocate(nbr(2,3,0:amr_nrbranches-1),node(amr_last_branch_id))
  next = amr_grid_nx*amr_grid_ny*amr_grid_nz
  do iz=1,amr_grid_nz
     do iy=1,amr_grid_ny
        do ix=1,amr_grid_nx
           call number(amr_grid_branch(ix,iy,iz)%link, &
                ix-1+amr_grid_nx*(iy-1+amr_grid_ny*(iz-1)))
        enddo
     enddo
  enddo
  if(next.ne.amr_nrbranches) stop 'export_octree: branch count'
  nbr = -1
  do i=1,amr_nrbranches
     a => amr_thebranches(i)%link
     do idir=1,3
        do ilr=1,2
           if(associated(a%neighbor(ilr,idir)%link)) nbr(ilr,idir,node(a%id)) &
                = node(a%neighbor(ilr,idir)%link%id)
        enddo
     enddo
  enddo
  if(radmc_engine_set_octree(amr_nrbranches,amr_xyzdim,child0,cell,level, &
       ixyzf,nbr).ne.0) then
     write(stdo,*) 'ERROR: compute_backend: could not copy the oct-tree'
     stop
  endif
contains
  recursive subroutine number(a,k)
    type(amr_branch), pointer :: a
    integer :: k,c,jx,jy,jz
    node(a%id) = k
    level(k)   = a%level
    ixyzf(:,k) = a%ixyzf
    if(a%leaf) then
       child0(k) = -1
       cell(k)   = a%leafindex-1
       return
    endif
    child0(k) = next
    cell(k)   = -1
    c         = next
    next      = next + (1+amr_xdim)*(1+amr_ydim)*(1+amr_zdim)
    do jz=1,1+amr_zdim
       do jy=1,1+amr_ydim
          do jx=1,1+amr_xdim
             call number(a%child(jx,jy,jz)%link,c)
             c = c + 1
          enddo
       enddo
    enddo
  end subroutine number
end subroutine export_octree

!-----------------------------------------------------------------------
!  Copy the array a(n0,n1) into engine table id (RADMC_TABLE_* or, for
!  integers, RADMC_ITABLE_*); n0 = n1 = 0 removes it.
!-----------------------------------------------------------------------
subroutine engine_put_table(id,a,n0,n1)
  implicit none
  integer :: id,n0,n1
  double precision :: a(*)
  if(radmc_engine_set_table(id,a,int(n0,c_long_long), &
       int(n1,c_long_long)).ne.0) call put_failed(id)
end subroutine engine_put_table

subroutine engine_put_itable(id,a,n0,n1)
  implicit none
  integer :: id,n0,n1
  integer :: a(*)
  if(radmc_engine_set_itable(id,a,int(n0,c_long_long), &
       int(n1,c_long_long)).ne.0) call put_failed(id)
end subroutine engine_put_itable

subroutine put1(id,a)
  implicit none
  integer :: id
  double precision, allocatable :: a(:)
  if(.not.allocated(a)) call engine_put_table(id,(/0.d0/),0,0)
  if(allocated(a)) call engine_put_table(id,a,size(a),1)
end subroutine put1

subroutine put2(id,a)
  implicit none
  integer :: id
  double precision, allocatable :: a(:,:)
  if(.not.allocated(a)) call engine_put_table(id,(/0.d0/),0,0)
  if(allocated(a)) call engine_put_table(id,a,size(a,1),size(a,2))
end subroutine put2

subroutine put3(id,a)
  implicit none
  integer :: id
  double precision, allocatable :: a(:,:,:)
  if(.not.allocated(a)) call engine_put_table(id,(/0.d0/),0,0)
  if(allocated(a)) call engine_put_table(id,a,size(a,1),size(a)/size(a,1))
end subroutine put3

subroutine put4(id,a)
  implicit none
  integer :: id
  double precision, allocatable :: a(:,:,:,:)
  if(.not.allocated(a)) call engine_put_table(id,(/0.d0/),0,0)
  if(allocated(a)) call engine_put_table(id,a,size(a,1),size(a)/size(a,1))
end subroutine put4

subroutine put_failed(id)
  implicit none
  integer :: id
  write(stdo,*) 'ERROR: compute_backend: could not copy table ',id
  stop
end subroutine put_failed

end module engine_bridge
