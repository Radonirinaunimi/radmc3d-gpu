!=======================================================================
!  Checks the engine's views of the cell fields of the model in the
!  current directory: every value equals the Fortran array's, read in
!  place; the device copy equals it and is uploaded again only after
!  engine_export_field. The dust temperature is made up (the models
!  have none before mctherm). Stops with status 1 on any failure.
!=======================================================================
program xcheck_fields
  use iso_c_binding
  use constants_module
  use rtglobal_module
  use dust_module
  use ioput_module
  use engine_bridge
  use export_fields
  implicit none
  interface
     real(c_double) function xcheck_value(f,cell,comp) bind(c)
       import :: c_int, c_double
       integer(c_int), value :: f,cell,comp
     end function xcheck_value
     integer(c_int) function xcheck_in_place(f,a) bind(c)
       import :: c_int, c_double
       integer(c_int), value :: f
       real(c_double) :: a(*)
     end function xcheck_in_place
     integer(c_int) function xcheck_device(f) bind(c)
       import :: c_int
       integer(c_int), value :: f
     end function xcheck_device
     integer(c_int) function xcheck_uploads(f) bind(c)
       import :: c_int
       integer(c_int), value :: f
     end function xcheck_uploads
  end interface
  integer :: ic,is,f,nbad
  logical :: gpu
  !
  stdo = 6
  call read_grid_file()
  call postprocess_grid_for_use()
  call read_frequencies(1)
  call read_dustdata(1)
  call read_dust_density(1)
  allocate(dusttemp(dust_nr_species,nrcells))
  do ic=1,nrcells
     do is=1,dust_nr_species
        dusttemp(is,ic) = 10*is + 1d-3*ic
     enddo
  enddo
  do f=0,2
     call engine_export_field(f)
  enddo
  !
  ! Every value, through the engine's view; the views are the arrays
  !
  nbad = 1 - xcheck_in_place(field_rho_dust,dustdens) &
       + 1 - xcheck_in_place(field_t_dust,dusttemp) &
       + 1 - xcheck_in_place(field_volume,cellvolume)
  do ic=1,nrcells
     do is=1,dust_nr_species
        if(xcheck_value(field_rho_dust,ic-1,is-1).ne.dustdens(is,ic)) &
             nbad = nbad + 1
        if(xcheck_value(field_t_dust,ic-1,is-1).ne.dusttemp(is,ic)) &
             nbad = nbad + 1
     enddo
     if(xcheck_value(field_volume,ic-1,0).ne.cellvolume(ic)) nbad = nbad + 1
  enddo
  !
  ! Device copies: uploaded once; a change is seen in place on the host
  ! but not on the device until it is exported again
  !
  gpu = xcheck_device(0).ge.0
  if(gpu) then
     do f=0,2
        nbad = nbad + xcheck_device(f) + xcheck_device(f) &
             + abs(xcheck_uploads(f)-1)
     enddo
     dusttemp = 2*dusttemp
     if(xcheck_value(field_t_dust,0,0).ne.dusttemp(1,1)) nbad = nbad + 1
     if(xcheck_device(field_t_dust).eq.0) nbad = nbad + 1
     call engine_export_field(field_t_dust)
     nbad = nbad + xcheck_device(field_t_dust) + xcheck_device(field_rho_dust)
     nbad = nbad + abs(xcheck_uploads(field_t_dust)-2) &
          + abs(xcheck_uploads(field_rho_dust)-1)
  endif
  write(stdo,*) 'cells: ',nrcells,' species: ',dust_nr_species, &
       ' device: ',gpu,' field mismatches: ',nbad
  if(nbad.gt.0) stop 1
end program xcheck_fields
