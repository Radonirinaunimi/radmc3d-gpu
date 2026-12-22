!=======================================================================
!  Checks the engine's copies of the radiation-source tables and totals
!  of the model in the current directory, after
!  montecarlo_compute_total_luminosities, against the Fortran arrays.
!  Sets up the sources as radmc3d mctherm does (of radmc3d.inp, only the
!  thermal boundaries and istar_sphere; no scattering). Stops with status 1 on any mismatch.
!=======================================================================
program xcheck_sources
  use iso_c_binding
  use constants_module
  use rtglobal_module
  use amr_module
  use dust_module
  use ioput_module
  use namelist_module
  use stars_module
  use montecarlo_module
  use export_sources
  implicit none
  interface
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
     integer(c_long_long) function xcheck_table_size(id,int,dim) bind(c)
       import :: c_int, c_long_long
       integer(c_int), value :: id,int,dim
     end function xcheck_table_size
  end interface
  integer :: ierr,i,nbad,ntab,isphere
  logical :: fex
  !
  stdo = 6
  thermal_bc_temp = 0.d0
  isphere         = 0
  inquire(file='radmc3d.inp',exist=fex)
  if(fex) then
     open(unit=1,file='radmc3d.inp')
     call read_input_file()
     close(1)
     call parse_input_double('thermal_boundary_xl@          ',thermal_bc_temp(1,1))
     call parse_input_double('thermal_boundary_xr@          ',thermal_bc_temp(2,1))
     call parse_input_double('thermal_boundary_yl@          ',thermal_bc_temp(1,2))
     call parse_input_double('thermal_boundary_yr@          ',thermal_bc_temp(2,2))
     call parse_input_double('thermal_boundary_zl@          ',thermal_bc_temp(1,3))
     call parse_input_double('thermal_boundary_zr@          ',thermal_bc_temp(2,3))
     call parse_input_integer('istar_sphere@                 ',isphere)
  endif
  star_sphere       = isphere.ne.0
  thermal_bc_active = thermal_bc_temp.gt.0.d0
  incl_thermbc = merge(1,0,any(thermal_bc_active))
  call read_frequencies(1)
  call read_grid_file()
  call read_stars()
  call postprocess_grid_for_use()
  call read_stellarsource(1)
  call read_internal_heatsource(1)
  call read_externalsource(1)
  call stars_findcell()
  call read_dustdata(1)
  call read_dust_density(1)
  scattering_mode = 0   ! the sources do not depend on it
  call montecarlo_init(rt_mcparams,ierr,1,.false.)
  call montecarlo_compute_total_luminosities(rt_mcparams,.false.)
  call engine_export_sources()
  !
  nbad = 0
  ntab = 0
  call chk((/starlumtot,extlumtot,heatsourcelumtot,stellarsrclumtot, &
       mc_bc_lumall/),0)
  call chk((/grid_contsph_x,grid_contsph_y,grid_contsph_z,grid_contsph_r/),1)
  if(nstars.gt.0) then
     call chk(reshape(star_pos,(/size(star_pos)/)),2)
     call chk(star_r,3)
     call chk(star_lum,4)
     call chk(star_fraclum,5)
     call chk(star_lumcum,6)
     call chk(reshape(star_spec_cum,(/size(star_spec_cum)/)),7)
     if(xcheck_table_size(7,0,0).ne.freq_nr+1) nbad = nbad + 1
  endif
  if(allocated(illum_costheta)) then
     call chk(illum_costheta,8)
     call chk(illum_phi,9)
     call chk(illum_fluxtot,10)
     call chk(illum_fluxtot_cum,11)
     call chk(reshape(illum_flux_unprojected_cum, &
          (/size(illum_flux_unprojected_cum)/)),12)
  endif
  if(allocated(extlum_intens_cum)) call chk(extlum_intens_cum,13)
  if(allocated(heatsource_cum)) call chk(heatsource_cum,14)
  if(allocated(stellarsrc_lumcum)) then
     call chk(stellarsrc_lumcum,15)
     call chk(reshape(stellarsrc_dens,(/size(stellarsrc_dens)/)),16)
     call chk(stellarsrc_templateslum,17)
     call chk(reshape(stellarsrc_speccum,(/size(stellarsrc_speccum)/)),18)
  endif
  call chk(mc_bc_lumcum,19)
  if(allocated(mc_bc_cumspec)) then
     call chk(reshape(mc_bc_cumspec,(/size(mc_bc_cumspec)/)),20)
     if(xcheck_table_size(20,0,1).ne.6) nbad = nbad + 1
  endif
  !
  ! Leading dimensions, the absent tables, and the integer tables
  !
  if(xcheck_table_size(16,0,0).ne.merge(stellarsrc_nrtemplates,0, &
       allocated(stellarsrc_dens))) nbad = nbad + 1
  if(.not.allocated(heatsource_cum).and.xcheck_table_size(14,0,0).ne.0) &
       nbad = nbad + 1
  if(xcheck_table_size(0,1,0).ne.nrcells) nbad = nbad + 1
  do i=1,nrcells
     if(xcheck_itable(0,int(i-1,c_long_long)).ne.cellindex(i)) nbad = nbad + 1
  enddo
  do i=1,nstars
     if(xcheck_itable(1,int(i-1,c_long_long)).ne.star_cellindex(i)) &
          nbad = nbad + 1
  enddo
  if(xcheck_itable(2,0_c_long_long).ne.merge(1,0,star_sphere)) nbad = nbad + 1
  write(stdo,*) 'stars: ',nstars,' extlum: ',incl_extlum,' heatsource: ', &
       incl_heatsource,' stellarsrc: ',incl_stellarsrc,' thermbc: ', &
       incl_thermbc
  write(stdo,*) 'tables: ',ntab,' table mismatches: ',nbad
  if(nbad.gt.0) stop 1
contains
  ! Table id against the Fortran array a (flattened), value by value
  subroutine chk(a,id)
    double precision :: a(:)
    integer :: id,k
    integer(c_long_long) :: n0
    ntab = ntab + 1
    n0 = xcheck_table_size(id,0,0)
    if(n0*xcheck_table_size(id,0,1).ne.size(a)) then
       nbad = nbad + 1
       return
    endif
    do k=1,size(a)
       if(xcheck_table(id,mod(k-1,n0),(k-1)/n0).ne.a(k)) nbad = nbad + 1
    enddo
  end subroutine chk
end program xcheck_sources
