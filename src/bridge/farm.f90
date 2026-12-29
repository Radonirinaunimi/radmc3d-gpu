!=======================================================================
!  Model farming: radmc3d farm <file> [k n]
!
!  One radmc3d process works through a list of models, so that the
!  process, MPI and the GPU context start once. Each line of <file> is a
!  model's directory (relative to where radmc3d was started) and its
!  commands, e.g.
!     model0042 image iline 2 widthkms 5 linenlam 100
!  and runs as "cd model0042; radmc3d image iline 2 ..." would, with its
!  output in model0042/radmc3d.out. Worker k of n (k = 0..n-1) takes
!  the models k, k+n, k+2n, ...; with MPI, rank r of s ranks is worker
!  k*s+r of n*s. A finished model gets the file radmc3d_farm.done and is
!  skipped when the farm runs again (a model that stops radmc3d ends
!  the farm). Lines that are empty or start with # are skipped.
!=======================================================================
module farm_module
  use iso_c_binding
  use constants_module, only: farm_nargs, farm_args
  implicit none
  private
  public :: farm_start, farm_next, farm_done
  integer, save :: farm_unit = -1, farm_k = 0, farm_n = 1, farm_i = -1
  character(len=4096), save :: farm_root, farm_dir
  interface
     subroutine radmc_engine_mpi_start(rank,size) bind(c)
       import :: c_int
       integer(c_int) :: rank, size
     end subroutine radmc_engine_mpi_start
     subroutine radmc_engine_reset() bind(c)
     end subroutine radmc_engine_reset
     integer(c_int) function radmc_engine_stdout(path) bind(c)
       import :: c_int, c_char
       character(kind=c_char) :: path(*)
     end function radmc_engine_stdout
     integer(c_int) function c_chdir(path) bind(c,name='chdir')
       import :: c_int, c_char
       character(kind=c_char) :: path(*)
     end function c_chdir
     type(c_ptr) function c_getcwd(buf,size) bind(c,name='getcwd')
       import :: c_ptr, c_char, c_size_t
       character(kind=c_char) :: buf(*)
       integer(c_size_t), value :: size
     end function c_getcwd
  end interface
contains

!-------------------------------------------------------------------
!  If the command line is "farm <file> [k n]", open the list
!-------------------------------------------------------------------
logical function farm_start()
  implicit none
  character(len=4096) :: a
  integer(c_int) :: rank, size
  integer :: ios
  farm_start = .false.
  if(command_argument_count().lt.2) return
  call get_command_argument(1,a)
  if(trim(a).ne.'farm') return
  farm_start = .true.
  if(command_argument_count().ge.4) then
     call get_command_argument(3,a)
     read(a,*) farm_k
     call get_command_argument(4,a)
     read(a,*) farm_n
  endif
  call radmc_engine_mpi_start(rank,size)
  farm_k = farm_k*size + rank
  farm_n = farm_n*size
  if((farm_k.lt.0).or.(farm_k.ge.farm_n)) then
     write(*,*) 'ERROR: farm: worker ',farm_k,' of ',farm_n
     stop
  endif
  if(.not.c_associated(c_getcwd(farm_root,len(farm_root,kind=c_size_t)))) stop 'farm: getcwd'
  farm_root = farm_root(1:index(farm_root,c_null_char)-1)
  call get_command_argument(2,a)
  open(newunit=farm_unit,file=a,status='old',action='read',iostat=ios)
  if(ios.ne.0) then
     write(*,*) 'ERROR: farm: cannot open ',trim(a)
     stop
  endif
end function farm_start

!-------------------------------------------------------------------
!  The worker's next unfinished model: go to its directory and put its
!  commands where the command-line parser reads them. False at the end.
!-------------------------------------------------------------------
logical function farm_next()
  implicit none
  character(len=4096) :: line
  integer :: ios, i
  logical :: done
  farm_next = .false.
  do
     read(farm_unit,'(A)',iostat=ios) line
     if(ios.ne.0) return
     line = adjustl(line)
     if((line.eq.'').or.(line(1:1).eq.'#')) cycle
     farm_i = farm_i + 1
     if(mod(farm_i,farm_n).ne.farm_k) cycle
     i = index(line,' ')
     farm_dir = line(1:i-1)
     call cd(trim(farm_root))
     call cd(trim(farm_dir))
     inquire(file='radmc3d_farm.done',exist=done)
     if(done) then
        write(*,*) 'farm: ',trim(farm_dir),' done before, skipped'
        cycle
     endif
     farm_nargs = 0
     do
        line = adjustl(line(i:))
        if(line.eq.'') exit
        i = index(line,' ')
        farm_nargs = farm_nargs + 1
        if(farm_nargs.gt.size(farm_args)) stop 'farm: too many commands on a line'
        farm_args(farm_nargs) = line(1:i-1)
     enddo
     write(*,*) 'farm: ',trim(farm_dir),' started'
     call screen('radmc3d.out')
     farm_next = .true.
     return
  enddo
end function farm_next

!-------------------------------------------------------------------
!  What radmc3d prints (Fortran and the engine) to the file, or with ''
!  to the screen again
!-------------------------------------------------------------------
subroutine screen(file)
  implicit none
  character(len=*) :: file
  flush(6)
  if(radmc_engine_stdout(file//c_null_char).ne.0) stop 'farm: cannot redirect the output'
end subroutine screen

subroutine cd(dir)
  implicit none
  character(len=*) :: dir
  if(c_chdir(dir//c_null_char).ne.0) then
     write(*,*) 'ERROR: farm: no directory ',dir
     stop
  endif
end subroutine cd

!-------------------------------------------------------------------
!  After a model: mark it finished, then free and reset what a fresh
!  radmc3d has not yet allocated or set (main.f90 resets the rest)
!-------------------------------------------------------------------
subroutine farm_done()
  use amr_module
  use amrray_module
  use camera_module
  use dust_module
  use lines_module
  use montecarlo_module
  use polarization_module
  use rtglobal_module
  use sources_module
  use stars_module
  implicit none
  integer :: u
  call screen('')
  open(newunit=u,file='radmc3d_farm.done')
  close(u)
  write(*,*) 'farm: ',trim(farm_dir),' done'
  call sources_cleanup()
  call sources_partial_cleanup()
  call free_emiss_dbase()
  if(allocated(amr_branchindex_holes)) deallocate(amr_branchindex_holes)
  if(allocated(amr_leafindex_holes)) deallocate(amr_leafindex_holes)
  if(allocated(ivtk_cell_type)) deallocate(ivtk_cell_type)
  if(allocated(vtk_cell_type)) deallocate(vtk_cell_type)
  if(allocated(camera_ray_alpnu)) deallocate(camera_ray_alpnu)
  if(allocated(camera_ray_ds)) deallocate(camera_ray_ds)
  if(allocated(camera_ray_jnu)) deallocate(camera_ray_jnu)
  if(allocated(gasdens)) deallocate(gasdens)
  if(allocated(gastemp)) deallocate(gastemp)
  ! Their values in the declarations
  amr_coordsystem = -12345
  amr_style = 1
  amr_tree_present = .false.
  amr_leafindex_nrholes = 0
  amr_branchindex_nrholes = 0
  amr_slope_limiter = 1
  amr_nr_vertices = 0
  amr_nr_vertices_max = 0
  amrray_selfcheck = .true.
  amrray_mirror_equator = .false.
  amrray_initialized = 0
  amrray_icoord = 0
  theta1_sgn = 1
  theta2_sgn = -1
  amrray_spheres_nr = 0
  amrray_ispherehit = 0
  camera_observer_cos_theta = 0.d0
  camera_observer_cos_phi = 0.d0
  camera_observer_sin_theta = 0.d0
  camera_observer_sin_phi = 0.d0
  camera_istar = 0
  camera_circ_nrphiinf = 128
  dust_nr_species = 0
  dust_use_stokes = .false.
  dust_use_oriented_grains = .false.
  lines_maxnrlevels = 0
  lines_maxnrlines = 0
  lines_nrlevels_subset_max = 0
  lines_nrlines_subset_max = 0
  lines_collisions_nr_partner_names = 0
  lines_collisions_npartmax = 0
  lines_collisions_ntempmax = 0
  lines_collisions_ntransmax = 0
  lines_umass_min = 0.d0
  lines_umass_max = 0.d0
  lines_partition_ntempmax = 1000
  camera_mcscat_monochromatic = .false.
  mc_nrfreq = 0
  mcscat_nrdirs = 0
  mcscat_current_dir = 1
  mc_bc_lum = 0.d0
  mc_bc_lumcum = 0.d0
  mc_bc_lumall = 0.d0
  mcscat_localobserver = .false.
  polarization_initialized = .false.
  nrcells = 0
  nrcellsmax = 0
  nrcellsinp = 0
  freq_nr = 0
  align_munr = 0
  dust_massdusttot = 0.d0
  gastmax = 0.d0
  ray_ns = 0
  ray_nsmax = 0
  userdef_lorentz_is_default = .false.
  userdef_levelpop_is_default = .false.
  userdef_general_levelpop_is_default = .false.
  grid_contsph_x = -1d99
  grid_contsph_y = -1d99
  grid_contsph_z = -1d99
  grid_contsph_r = -1d99
  lines_maxveloc = 0.d0
  lines_maxturbc = 0.d0
  lines_maxtempc = 0.d0
  lines_maxshift = 0.d0
  sources_localobserver = .false.
  sources_vertex_lines_nractivetot = 0
  nstars = 0
  nillum = 0
  ! The engine's grid, fields and tables (fields point into freed arrays)
  call radmc_engine_reset()
end subroutine farm_done

end module farm_module
