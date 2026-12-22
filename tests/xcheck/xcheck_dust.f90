!=======================================================================
!  Checks the engine's dust opacities of the model in the current
!  directory against find_dust_kappa_interpol: kappa_abs, kappa_scat,
!  their sum and g of every species at every grid point, every midpoint
!  and 10^4 random frequencies (also beyond the grid ends and in the
!  margins there). Stops with status 1 on any mismatch.
!=======================================================================
program xcheck_dust
  use iso_c_binding
  use constants_module
  use rtglobal_module
  use dust_module
  use ioput_module
  use export_dust
  implicit none
  interface
     real(c_double) function xcheck_kappa(nu,s,iabs,isca,ig) bind(c)
       import :: c_int, c_double
       real(c_double), value :: nu
       integer(c_int), value :: s,iabs,isca,ig
     end function xcheck_kappa
  end interface
  integer, parameter :: nrnd = 10000
  integer :: is,i,k,j,n,nbad,ntest,nexact,mode(3,4)
  double precision, allocatable :: nu(:)
  double precision :: f0,f1,u,a,b,dmax
  integer, allocatable :: seed(:)
  data mode /1,0,0, 0,1,0, 1,1,0, 0,0,1/
  !
  stdo = 6
  call read_grid_file()
  call postprocess_grid_for_use()
  call read_frequencies(1)
  call read_dustdata(1)
  call engine_export_dust()
  call random_seed(size=k)
  allocate(seed(k))
  seed = 12345
  call random_seed(put=seed)
  nbad = 0; ntest = 0; nexact = 0; dmax = 0
  do is=1,dust_nr_species
     !
     ! Test frequencies: the grid points and midpoints of both grids,
     ! then random ones from 1/2 the lowest to twice the highest
     !
     n = freq_nr
     if(allocated(dust_kappa_arrays)) n = n + dust_kappa_arrays(is)%nrfreq
     allocate(nu(2*n+nrnd))
     nu(1:freq_nr) = freq_nu
     if(n.gt.freq_nr) nu(freq_nr+1:n) = dust_kappa_arrays(is)%freq
     nu(n+1:2*n-1) = 0.5d0*(nu(1:n-1)+nu(2:n))
     nu(2*n) = freq_nu(1)*(1+0.5d-4)   ! in the margins
     f0 = 0.5d0*minval(nu(1:n))
     f1 = 2.0d0*maxval(nu(1:n))
     do i=1,nrnd
        call random_number(u)
        nu(2*n+i) = f0*(f1/f0)**u
     enddo
     do i=1,size(nu)
        do j=1,4
           a = find_dust_kappa_interpol(nu(i),is,0.d0,mode(1,j),mode(2,j), &
                mode(3,j))
           b = xcheck_kappa(nu(i),is-1,mode(1,j),mode(2,j),mode(3,j))
           ntest = ntest + 1
           if(a.eq.b) nexact = nexact + 1
           if(a.ne.b) dmax = max(dmax,abs(a-b)/abs(a))
           if(abs(a-b).gt.1d-14*abs(a)) nbad = nbad + 1
        enddo
     enddo
     deallocate(nu)
  enddo
  write(stdo,*) 'species: ',dust_nr_species,' tests: ',ntest,' exact: ', &
       nexact,' max rel. diff: ',dmax
  write(stdo,*) 'kappa mismatches: ',nbad
  if(nbad.gt.0) stop 1
end program xcheck_dust
