!=======================================================================
!  Checks the engine's line data of the model in the current directory
!  against Fortran, as read_lines_all leaves it: every value of the
!  molecular data, partition functions and cell fields, and the table
!  sizes. Argument 1: lines_mode (default 1; LTE populations are then
!  computed and stored as for images, 50 reads them). The level subset
!  is lines.inp's (no autosubset). Stops with status 1 on any mismatch.
!=======================================================================
program xcheck_lines
  use iso_c_binding
  use constants_module
  use rtglobal_module
  use ioput_module
  use lines_module
  use sources_module, only: lines_compute_and_store_local_populations
  use export_fields
  use export_lines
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
     integer(c_int) function xcheck_itable(id,i) bind(c)
       import :: c_int, c_long_long
       integer(c_int), value :: id
       integer(c_long_long), value :: i
     end function xcheck_itable
     integer(c_long_long) function xcheck_table_size(id,is_int,dim) bind(c)
       import :: c_int, c_long_long
       integer(c_int), value :: id,is_int,dim
     end function xcheck_table_size
  end interface
  integer :: ic,k,nbad,ispec,nfld,ns
  character(len=16) :: arg
  !
  stdo = 6
  lines_mode = 1
  if(command_argument_count().ge.1) then
     call get_command_argument(1,arg)
     read(arg,*) lines_mode
  endif
  rt_incl_lines   = .true.
  lines_autosubset = .false.   ! the subset of lines.inp
  call read_grid_file()
  call postprocess_grid_for_use()
  call read_lines_all(1)
  if(lines_mode.gt.0.and.lines_mode.lt.50) &
       call lines_compute_and_store_local_populations(1)
  call engine_export_lines()
  !
  nbad = 0
  ns   = lines_nr_species
  call chk(lines_umass,58)
  call chk2(lines_nu0,59)
  call chk2(lines_aud,60)
  call chk2(lines_level_energy_cminv,61)
  call chk2(lines_level_gdeg,62)
  call chk2(lines_linelist_eup,63)
  call chk2(lines_linelist_edown,64)
  call chk2(lines_linelist_gup,65)
  call chk2(lines_linelist_gdown,66)
  call chk2(lines_partition_temperature,67)
  call chk2(lines_partition_function,68)
  call ichk2(lines_levelup,6)
  call ichk2(lines_leveldown,7)
  call ichk2(lines_levels_subset,8)
  if(xcheck_table_size(5,1,0).ne.6.or.xcheck_table_size(5,1,1).ne.ns) &
       nbad = nbad + 1
  do ispec=1,ns
     call ione(5,6*(ispec-1),merge(1,0,lines_species_fullmolec(ispec)))
     call ione(5,6*(ispec-1)+1,lines_nrlevels(ispec))
     call ione(5,6*(ispec-1)+2,lines_nrlines(ispec))
     call ione(5,6*(ispec-1)+3,lines_nrlevels_subset(ispec))
     call ione(5,6*(ispec-1)+4,lines_nrlines_subset(ispec))
     if(allocated(lines_partition_ntemp)) &
          call ione(5,6*(ispec-1)+5,lines_partition_ntemp(ispec))
  enddo
  !
  ! The cell fields, every value
  !
  nfld = 0
  do ic=1,nrcells
     call one(field_t_gas,ic,0,gastemp(ic))
     if(allocated(gas_chemspec_numberdens)) then   ! not read for 50
        do ispec=1,ns
           call one(field_n_molec,ic,ispec-1,gas_chemspec_numberdens(ispec,ic))
        enddo
     endif
     if(allocated(gasvelocity)) then
        do k=1,3
           call one(field_gas_velocity,ic,k-1,gasvelocity(k,ic))
        enddo
     endif
     if(allocated(lines_microturb)) &
          call one(field_microturb,ic,0,lines_microturb(ic))
     if(allocated(lines_levelpop)) then
        do ispec=1,ns
           do k=1,size(lines_levelpop,1)
              call one(field_levelpop,ic,k-1+size(lines_levelpop,1)*(ispec-1), &
                   lines_levelpop(k,ispec,ic))
           enddo
        enddo
     endif
  enddo
  write(stdo,*) 'species: ',ns,' levels: ',lines_maxnrlevels,' lines: ', &
       lines_maxnrlines,' cell values: ',nfld
  write(stdo,*) 'line mismatches: ',nbad
  if(nbad.gt.0) stop 1
contains
  subroutine one(f,ic,comp,v)
    integer :: f,ic,comp
    double precision :: v
    nfld = nfld + 1
    if(xcheck_value(f,ic-1,comp).ne.v) nbad = nbad + 1
  end subroutine one
  subroutine ione(id,i,v)
    integer :: id,i,v
    if(xcheck_itable(id,int(i,c_long_long)).ne.v) nbad = nbad + 1
  end subroutine ione
  subroutine sizes(id,is_int,n0,n1)
    integer :: id,is_int,n0,n1
    if(xcheck_table_size(id,is_int,0).ne.n0.or. &
         xcheck_table_size(id,is_int,1).ne.n1) nbad = nbad + 1
  end subroutine sizes
  subroutine chk(t,id)
    double precision, allocatable :: t(:)
    integer :: id,j
    if(.not.allocated(t)) then
       call sizes(id,0,0,0)
       return
    endif
    call sizes(id,0,size(t),1)
    do j=1,size(t)
       if(xcheck_table(id,int(j-1,c_long_long),0_c_long_long).ne.t(j)) &
            nbad = nbad + 1
    enddo
  end subroutine chk
  subroutine chk2(t,id)
    double precision, allocatable :: t(:,:)
    integer :: id,i,j
    if(.not.allocated(t)) then
       call sizes(id,0,0,0)
       return
    endif
    call sizes(id,0,size(t,1),size(t,2))
    do j=1,size(t,2)
       do i=1,size(t,1)
          if(xcheck_table(id,int(i-1,c_long_long),int(j-1,c_long_long)) &
               .ne.t(i,j)) nbad = nbad + 1
       enddo
    enddo
  end subroutine chk2
  subroutine ichk2(t,id)
    integer, allocatable :: t(:,:)
    integer :: id,i,j
    if(.not.allocated(t)) then
       call sizes(id,1,0,0)
       return
    endif
    call sizes(id,1,size(t,1),size(t,2))
    do j=1,size(t,2)
       do i=1,size(t,1)
          call ione(id,i-1+size(t,1)*(j-1),t(i,j))
       enddo
    enddo
  end subroutine ichk2
end program xcheck_lines
