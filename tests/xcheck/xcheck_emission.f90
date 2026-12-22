!=======================================================================
!  Checks the engine's emission tables and its dust temperature from
!  energy against make_emiss_dbase, mrw_make_planckopac_dbase,
!  compute_dusttemp_energy_bd and compute_dusttemp_coupled_bd, for the
!  model in the current directory: every table value, and the
!  temperatures at all table points, midpoints and 10^4 random energies
!  (per species, and for random mixtures of the species).
!  Stops with status 1 on any mismatch.
!=======================================================================
program xcheck_emission
  use iso_c_binding
  use constants_module
  use rtglobal_module
  use dust_module
  use ioput_module
  use montecarlo_module
  use export_emission
  implicit none
  interface
     real(c_double) function xcheck_table(id,i,j) bind(c)
       import :: c_int, c_long_long, c_double
       integer(c_int), value :: id
       integer(c_long_long), value :: i,j
     end function xcheck_table
     real(c_double) function xcheck_temp_energy(ener,s) bind(c)
       import :: c_int, c_double
       real(c_double), value :: ener
       integer(c_int), value :: s
     end function xcheck_temp_energy
     real(c_double) function xcheck_temp_coupled(rho,entotal,vol) bind(c)
       import :: c_double
       real(c_double) :: rho(*)
       real(c_double), value :: entotal,vol
     end function xcheck_temp_coupled
  end interface
  integer, parameter :: nrnd = 10000
  integer :: ierr,is,i,k,nbad,nexact,ntest,nt
  integer, allocatable :: seed(:)
  double precision :: u,e,emax,a,b,dmax,vol
  double precision, allocatable :: rho(:),ener(:)
  !
  stdo = 6
  call read_frequencies(1)
  call read_grid_file()
  call postprocess_grid_for_use()
  call read_dustdata(1)
  call read_dust_density(1)
  scattering_mode = 0
  rt_mcparams%mod_random_walk = .false.
  call montecarlo_init(rt_mcparams,ierr,1,.false.)
  call make_emiss_dbase(1000,0.01d0,1d5)                ! main's defaults
  call mrw_make_planckopac_dbase(1000,0.01d0,1d5)
  call engine_export_emission()
  call random_seed(size=k)
  allocate(seed(k))
  seed = 12345
  call random_seed(put=seed)
  !
  ! Tables
  !
  nbad = 0
  nt   = db_ntemp
  call chk(db_temp,21)
  call chk(reshape(db_enertemp,(/size(db_enertemp)/)),22)
  call chk(reshape(db_logenertemp,(/size(db_logenertemp)/)),23)
  call chk(reshape(db_cumulnorm,(/size(db_cumulnorm)/)),24)
  call chk(mrw_db_temp,25)
  call chk(reshape(mrw_db_kappa_abs_planck, &
       (/size(mrw_db_kappa_abs_planck)/)),26)
  write(stdo,*) 'table mismatches: ',nbad
  !
  ! Temperatures: energies at the table points (but the last, where
  ! Fortran may stop), midpoints, and random ones down to 1e-3 of the
  ! first point
  !
  ntest = 0; nexact = 0; dmax = 0
  allocate(ener(2*nt-2+nrnd),rho(dust_nr_species))
  do is=1,dust_nr_species+1
     if(is.le.dust_nr_species) then
        rho = 0.d0
        rho(is) = 1.d0
     else
        do k=1,dust_nr_species
           call random_number(rho(k))
        enddo
     endif
     do i=1,nt-1
        ener(i) = sum(rho*db_enertemp(i,:))
        ener(nt-1+i) = 0.5d0*sum(rho*(db_enertemp(i,:)+db_enertemp(i+1,:)))
     enddo
     emax = sum(rho*db_enertemp(nt,:))
     do i=1,nrnd
        call random_number(u)
        ener(2*nt-2+i) = 1d-3*ener(1)*(0.999d0*emax/(1d-3*ener(1)))**u
     enddo
     do i=1,size(ener)
        call random_number(vol)
        vol = 1d10*(vol+0.5d0)
        if(is.le.dust_nr_species) then
           a = compute_dusttemp_energy_bd(ener(i),is)
           b = xcheck_temp_energy(ener(i),is-1)
           call cmp(a,b)
        endif
        a = compute_dusttemp_coupled_bd(dust_nr_species,ener(i)*vol,rho,vol)
        b = xcheck_temp_coupled(rho,ener(i)*vol,vol)
        call cmp(a,b)
     enddo
  enddo
  write(stdo,*) 'species: ',dust_nr_species,' tests: ',ntest,' exact: ', &
       nexact,' max rel. diff: ',dmax
  write(stdo,*) 'temperature mismatches: ',nbad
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
  subroutine cmp(a,b)
    double precision :: a,b
    ntest = ntest + 1
    if(a.eq.b) nexact = nexact + 1
    if(a.ne.b) dmax = max(dmax,abs(a-b)/abs(a))
    if(abs(a-b).gt.1d-12*abs(a)) nbad = nbad + 1
  end subroutine cmp
end program xcheck_emission
