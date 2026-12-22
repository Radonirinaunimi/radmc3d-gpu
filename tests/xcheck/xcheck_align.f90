!=======================================================================
!  Checks the engine's grain alignment data of the model in the current
!  directory against Fortran: the alignment fields grainalign_dir and
!  grainalign_eff, and the angular tables mc_align_* that montecarlo_init
!  makes for aligned thermal emission (alignment_mode = 1, monochromatic
!  Monte Carlo). Stops with status 1 on any mismatch.
!=======================================================================
program xcheck_align
  use iso_c_binding
  use constants_module
  use rtglobal_module
  use dust_module
  use ioput_module
  use polarization_module
  use montecarlo_module
  use export_fields
  use export_align
  implicit none
  interface
     real(c_double) function xcheck_value(f,cell,comp) bind(c)
       import :: c_int, c_double
       integer(c_int), value :: f,cell,comp
     end function xcheck_value
     real(c_double) function xcheck_table(id,i,j) bind(c)
       import :: c_int, c_long_long, c_double
       integer(c_int), value :: id
       integer(c_long_long), value :: i,j
     end function xcheck_table
  end interface
  integer :: ierr,ic,k,nbad
  !
  stdo = 6
  alignment_mode = 1
  call read_frequencies(1)
  call read_grid_file()
  call postprocess_grid_for_use()
  call read_dustdata(1)
  call read_dust_density(1)
  call aligned_grains_init(1)
  call read_mc_frequencies()
  scattering_mode = 0
  call montecarlo_init(rt_mcparams,ierr,101,.false.)
  call engine_export_field(field_grainalign_dir)
  call engine_export_field(field_grainalign_eff)
  call engine_export_align()
  !
  nbad = 0
  do ic=1,nrcells
     do k=1,3
        if(xcheck_value(field_grainalign_dir,ic-1,k-1).ne. &
             grainalign_dir(k,ic)) nbad = nbad + 1
     enddo
     if(xcheck_value(field_grainalign_eff,ic-1,0).ne.grainalign_eff(ic)) &
          nbad = nbad + 1
  enddo
  call chk(mc_align_mu,27)
  call chk(reshape(mc_align_orth,(/size(mc_align_orth)/)),28)
  call chk(reshape(mc_align_para,(/size(mc_align_para)/)),29)
  call chk(reshape(mc_align_opcumul,(/size(mc_align_opcumul)/)),30)
  write(stdo,*) 'cells: ',nrcells,' mu: ',mc_align_munr,' freq: ', &
       mc_nrfreq,' align mismatches: ',nbad
  if(nbad.gt.0) stop 1
contains
  subroutine chk(t,id)
    double precision :: t(:)
    integer :: id,j
    do j=1,size(t)
       if(xcheck_table(id,int(j-1,c_long_long),0_c_long_long).ne.t(j)) &
            nbad = nbad + 1
    enddo
  end subroutine chk
end program xcheck_align
