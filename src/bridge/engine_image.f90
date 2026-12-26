!=======================================================================
!  Images on the engine: the pixel loops of camera_make_rect_image_sub
!  (with camera_compute_one_pixel's sub-pixeling, and for its tau surface)
!  and of camera_make_circ_image_sub. External functions, not in a module: they
!  use camera_module, which calls them.
!=======================================================================
function engine_rect_image(inu0,inu1,pdx,pdy) result(done)
  implicit none
  integer :: inu0,inu1
  double precision :: pdx,pdy
  logical :: done
  logical, external :: engine_image
  done = engine_image(.false.,.false.,inu0,inu1,pdx,pdy)
end function engine_rect_image

function engine_tausurf_image(inu0,inu1,pdx,pdy) result(done)
  implicit none
  integer :: inu0,inu1
  double precision :: pdx,pdy
  logical :: done
  logical, external :: engine_image
  done = engine_image(.false.,.true.,inu0,inu1,pdx,pdy)
end function engine_tausurf_image

function engine_circ_image(inu0,inu1) result(done)
  implicit none
  integer :: inu0,inu1
  logical :: done
  logical, external :: engine_image
  done = engine_image(.true.,.false.,inu0,inu1,0.d0,0.d0)
end function engine_circ_image

!-----------------------------------------------------------------------
!  circ: the circular image (camera_circ_image_iquv) without its central
!  star, else the rectangular one; tau: its tau surface (and
!  camera_tausurface_x, _y, _z); .false. if Fortran must trace it
!-----------------------------------------------------------------------
function engine_image(circ,tau,inu0,inu1,pdx,pdy) result(done)
  use iso_c_binding
  use constants_module
  use rtglobal_module
  use amr_module
  use dust_module, only: alignment_mode, dust_nr_species
  use export_align, only: engine_export_cam_align
  use stars_module
  use sources_module
  use montecarlo_module
  use camera_module
  use engine_bridge
  use export_rays, only: engine_export_rays, engine_export_spheres
  use amrray_module, only: amrray_spheres_nr
  use export_fields
  use export_lines, only: engine_export_lines, engine_nlte_fly, it_active
  use lines_module
  implicit none
  logical :: circ,tau
  integer :: inu0,inu1
  double precision :: pdx,pdy
  logical :: done
  interface
     integer(c_int) function radmc_engine_render_rect(cam,pix,zoom,nfreq, &
          inu0,inu1,freq,i0,kappa_a,kappa_s,scat,nsrc,image,stats,msg,len) &
          bind(c)
       import :: c_int, c_long_long, c_double, c_char
       real(c_double) :: cam(17),zoom(39),freq(*),i0(*),kappa_a(*)
       real(c_double) :: kappa_s(*),scat(*),image(*)
       integer(c_int) :: pix(3)
       integer(c_int), value :: nfreq,inu0,inu1,nsrc,len
       integer(c_long_long) :: stats(8)
       character(kind=c_char) :: msg(*)
     end function radmc_engine_render_rect
     integer(c_int) function radmc_engine_render_tausurf(cam,pix,zoom,    &
          nfreq,inu0,inu1,freq,i0,kappa_a,kappa_s,scat,nsrc,image,xyz,    &
          stats,msg,len) bind(c)
       import :: c_int, c_long_long, c_double, c_char
       real(c_double) :: cam(17),zoom(39),freq(*),i0(*),kappa_a(*)
       real(c_double) :: kappa_s(*),scat(*),image(*),xyz(*)
       integer(c_int) :: pix(3)
       integer(c_int), value :: nfreq,inu0,inu1,nsrc,len
       integer(c_long_long) :: stats(8)
       character(kind=c_char) :: msg(*)
     end function radmc_engine_render_tausurf
     integer(c_int) function radmc_engine_render_points(cam,n,pxy,zoom,   &
          nfreq,inu0,inu1,freq,i0,kappa_a,kappa_s,scat,nsrc,image,stats, &
          msg,len) bind(c)
       import :: c_int, c_long_long, c_double, c_char
       real(c_double) :: cam(17),pxy(*),zoom(39),freq(*),i0(*),kappa_a(*)
       real(c_double) :: kappa_s(*),scat(*),image(*)
       integer(c_int), value :: n,nfreq,inu0,inu1,nsrc,len
       integer(c_long_long) :: stats(8)
       character(kind=c_char) :: msg(*)
     end function radmc_engine_render_points
  end interface
  character(len=256,kind=c_char) :: msg
  character(len=80) :: why
  double precision :: cam(17),zoom(39),i0(camera_nrfreq,4),none(1)
  integer(c_long_long) :: stats(8)
  double precision, allocatable :: pxy(:,:),img(:,:,:,:),xyz(:,:,:,:)
  double precision, allocatable :: csrc(:,:,:),calp(:,:)
  integer(c_long_long) :: st(8)
  integer :: inu,nsrc,ierr,ir,iphi,nfc,c0,c1,ns,ic
  logical :: cells
  ! RADMC_TABLE_VERTEX_*, RADMC_ITABLE_CELL_CORNERS of radmc_engine.h
  integer, parameter :: t_vertex_snu=55, t_vertex_anu=56, it_cell_corners=4
  ! RADMC_TABLE_CAM_STARLIGHT
  integer, parameter :: t_cam_starlight=57
  double precision, allocatable :: starlight(:,:)
  integer :: istar
  integer, allocatable :: act(:,:)
  integer :: ispec,il,iline,k,nact
  double precision :: dum
  !
  done = .false.
  if(compute_backend.eq.0) return
  why = ''
  if((igrid_type.ge.100).or.(igrid_coord.ge.200)) why = 'cylindrical or unstructured grids'
  if(circ.and.camera_localobserver) why = 'the local observer'
  if(camera_diagnostics_subpix) why = 'diag_subpix'
  ! Fortran stops on other modes, or (-3 outside tausurf) has no taustop
  if((.not.tau).and.(camera_tracemode.ne.1).and.(camera_tracemode.ne.-1)  &
       .and.(camera_tracemode.ne.-2)) why = 'stop'
  if(camera_secondorder) then
     ! Fortran adds a stale sources_dustdens there, at the first frequency
     if((.not.tau).and.(camera_tracemode.eq.-1)) why = 'second-order tracecolumn'
  endif
  if(rt_incl_lines) then
     if(lines_profile.ne.0) why = 'the Voigt profile'
     if(camera_secondorder) why = 'second-order images with lines'
     if(rt_incl_userdef_srcalp.or.(incl_stellarsrc.ne.0)) &
          why = 'lines with stellar sources or userdef_srcalp'
     ! stored populations (none for linelist species), or LTE or non-LTE
     ! on the fly
     if((lines_mode.ne.-1).and.(lines_mode.ne.-3).and.(lines_mode.ne.-4)  &
          .and.(lines_mode.lt.1)) why = 'this lines_mode'
     if((lines_mode.ge.1).and.(.not.allocated(lines_levelpop)).and.      &
          any(lines_species_fullmolec(1:lines_nr_species)))               &
          why = 'this lines_mode'
     if(lines_nr_species.gt.16) why = 'more than 16 line species'
  endif
  if(camera_catch_doppler_line) why = 'doppler catching'   ! (second order)
  if(incl_thermbc.ne.0) why = 'thermal boundaries'
  ! Fortran reads sources_dustdens, unallocated without dust
  if((.not.rt_incl_dust).and.(dust_nr_species.gt.0).and.(.not.tau).and. &
       (camera_tracemode.eq.-1)) why = 'stop'
  if(alignment_mode.ne.0) then
     ! Where Fortran stops (camera_serial_raytrace, pol_integrate_rt_aligned),
     ! it stops itself: other trace modes, alignment directions not of unit
     ! length
     if(tau.or.(camera_tracemode.ne.1)) why = 'stop'
     do ic=1,nrcells
        dum = sum(grainalign_dir(1:3,cellindex(ic))**2)
        if(abs(dum-1.d0).gt.1d-6) why = 'stop'
     enddo
  endif
  if(dust_2daniso) why = 'the 2-D scattering mode'
  ! Where Fortran stops (camera_compute_one_pixel), or not yet
  if(star_sphere.and.(camera_incl_stars.eq.1).and.camera_localobserver.and. &
       (.not.circ)) why = 'the local observer with stars as spheres'
  if(debug_check_all.ne.0) why = 'self-checks'
  ! Where Fortran stops (camera_compute_one_pixel), it stops itself
  if((.not.circ).and.(abs(pdx-pdy).gt.1.d-6*(pdx+pdy))) why = 'stop'
  if(camera_localobserver.and.(.not.circ).and.                          &
     (camera_localobs_projection.eq.1)) then
     ! Where Fortran stops (camera_set_ray), it stops itself
     dum = ((camera_image_nx-1)*0.5d0*pdx+abs(camera_zoomcenter_x))**2 +    &
           ((camera_image_ny-1)*0.5d0*pdy+abs(camera_zoomcenter_y))**2
     if(dum.gt.10.d0) why = 'stop'
  endif
  if(scattering_mode.ge.1) then
     ! Where Fortran stops (camera_serial_raytrace), it stops itself
     if(.not.allocated(mcscat_scatsrc_iquv)) why = 'stop'
     if((scattering_mode.eq.1).and.(mcscat_nrdirs.ne.1)) why = 'stop'
     if((scattering_mode.ge.2).and.(igrid_mirror.ne.0)) why = 'stop'
     if(camera_mcscat_monochromatic) then
        if((inu0.ne.inu1).or.(mc_nrfreq.ne.1)) why = 'stop'
     elseif(mc_nrfreq.ne.camera_nrfreq) then
        why = 'stop'
     elseif(any(camera_frequencies(1:camera_nrfreq).ne.               &
          mc_frequencies(1:camera_nrfreq))) then
        why = 'stop'
     endif
  endif
  ! last: the populations, if the image is the engine's
  if(rt_incl_lines.and.(why.eq.'').and.((lines_mode.eq.-3).or.            &
       (lines_mode.eq.-4))) call engine_nlte_fly(why)
  if(why.ne.'') then
     if(why.ne.'stop') write(stdo,*) 'compute_backend: ',trim(why), &
          '; the image is traced in Fortran'
     return
  endif
  done = .true.
  call engine_export_grid()
  if(rt_incl_dust) then
     call engine_export_field(field_rho_dust)
     call engine_export_field(field_t_dust)
  endif
  if(rt_incl_gascont.and.rt_incl_gascont_freefree) then
     call engine_export_field(field_t_gas)
     call engine_export_field(field_n_electron)
     call engine_export_field(field_n_ion)
  endif
  if(igrid_coord.ge.100) call engine_export_rays()
  if(rt_incl_lines) then
     ! The line data and fields, and the active lines with where their
     ! levels' populations are: the stored subset's index, or the level
     call engine_export_lines()
     nact = sum(active_nrlines(1:lines_nr_species))
     allocate(act(4,max(nact,1)))
     act = -1
     k   = 0
     do ispec=1,lines_nr_species
        do il=1,active_nrlines(ispec)
           iline = active_lines(il,ispec)
           k = k + 1
           act(1:2,k) = (/ispec-1,iline-1/)
           if(lines_species_fullmolec(ispec)) then
              act(3,k) = level(lines_levelup(iline,ispec))
              act(4,k) = level(lines_leveldown(iline,ispec))
           endif
        enddo
     enddo
     call engine_put_itable(it_active,act,4,nact)
  endif
  if(alignment_mode.ne.0) then
     call engine_export_field(field_grainalign_dir)
     call engine_export_field(field_grainalign_eff)
     call engine_export_cam_align()
  endif
  ns = merge(4,1,camera_stokesvector)
  cam = (/camera_pointing_position(1),camera_pointing_position(2),     &
          camera_pointing_position(3),camera_pointing_cos_posang,      &
          camera_pointing_sin_posang,camera_observer_cos_theta,        &
          camera_observer_sin_theta,camera_observer_cos_phi,           &
          camera_observer_sin_phi,star_maxexterndist,                  &
          merge(1.d0,0.d0,camera_localobserver),camera_observer_position, &
          dble(camera_localobs_projection),                            &
          cos(camera_localobs_zenith/57.295780d0),                     &
          sin(camera_localobs_zenith/57.295780d0)/)
  zoom = (/camera_zoomcenter_x,camera_zoomcenter_y,pdx,pdy,               &
          camera_refine_criterion,camera_min_drr,camera_max_dangle,       &
          camera_min_dangle,camera_spher_cavity_relres,                   &
          dble(merge(-3,camera_tracemode,tau)),camera_tausurface,         &
          merge(1.d0,0.d0,rt_incl_dust),                                  &
          merge(1.d0,0.d0,rt_incl_gascont.and.rt_incl_gascont_freefree), &
          0.d0,0.d0,dble(ns),dble(nrcellsmax),                         &
          merge(1.d0,0.d0,alignment_mode.ne.0),camera_dir,camera_svec,    &
          merge(1.d0,0.d0,camera_secondorder),                           &
          merge(1.d0,0.d0,sources_interpol_jnu),dble(amr_xdim),          &
          dble(amr_ydim),dble(amr_zdim),                                 &
          merge(max(camera_maxdphi,0.d0),0.d0,camera_secondorder),        &
          merge(1.d0,0.d0,amrray_spheres_nr.gt.0),dble(camera_incl_stars),&
          camera_starsphere_nrpix,merge(1.d0,0.d0,rt_incl_lines),         &
          merge(1.d0,0.d0,lines_mode.eq.-1),                             &
          merge(1.d0,0.d0,allocated(lines_microturb)),0.d0,              &
          merge(1.d0,0.d0,allocated(gas_chemspec_numberdens)),            &
          merge(1.d0,0.d0,(lines_mode.eq.-3).or.(lines_mode.eq.-4))/)
  if(rt_incl_lines.and.(lines_mode.ne.-1).and.allocated(lines_levelpop)) &
       zoom(37) = lines_nrlevels_subset_max
  if(rt_incl_lines.and.((lines_mode.eq.-3).or.(lines_mode.eq.-4)))         &
       zoom(37) = lines_maxnrlevels
  if(amrray_spheres_nr.gt.0) then
     ! Stars as spheres, and their light at the camera's frequencies
     call engine_export_spheres()
     allocate(starlight(camera_nrfreq,nstars))
     do istar=1,nstars
        do inu=1,camera_nrfreq
           starlight(inu,istar) = find_starlight_interpol(camera_frequencies(inu),istar)
        enddo
     enddo
     call engine_put_table(t_cam_starlight,starlight,camera_nrfreq,nstars)
  endif
  if(camera_secondorder) then
     ! Fortran's values at the cell corners, at this frequency
     call engine_put_table(t_vertex_snu,sources_vertex_snu(:,1:ns),        &
          amr_nr_vertices_max,ns)
     call engine_put_table(t_vertex_anu,sources_vertex_anu,                &
          amr_nr_vertices_max,1)
     if(amr_tree_present) call engine_put_itable(it_cell_corners,          &
          amr_cell_corners,8,nrcells)
  endif
  i0   = 0.d0
  if(incl_extlum.ne.0) then
     do inu=inu0,inu1
        i0(inu,1) = find_extlumintens_interpol(camera_frequencies(inu))
     enddo
  endif
  nsrc = 0
  if((scattering_mode.ge.1).and.rt_incl_dust) nsrc = mc_nrfreq
  if(circ) then
     allocate(pxy(2,camera_image_nr*camera_image_nphi))
     allocate(img(camera_image_nr,camera_image_nphi,camera_nrfreq,ns))
     do iphi=1,camera_image_nphi
        do ir=1,camera_image_nr
           pxy(1,ir+camera_image_nr*(iphi-1)) = cim_rc(ir)*cos(cim_pc(iphi))
           pxy(2,ir+camera_image_nr*(iphi-1)) = cim_rc(ir)*sin(cim_pc(iphi))
        enddo
     enddo
  endif
  if(tau) allocate(xyz(camera_image_nx,camera_image_ny,camera_nrfreq,3))
  ! What only Fortran computes per cell (stellar sources, userdef_srcalp):
  ! its src and alp per cell, in chunks of frequencies of at most 2**26
  ! values per table. Every chunk traces the same rays, so one counts.
  ! (Second order reads the values at the corners, which have it all.)
  cells = (rt_incl_userdef_srcalp.or.(incl_stellarsrc.ne.0)).and.        &
       (.not.camera_secondorder)
  nfc   = inu1-inu0+1
  if(cells) nfc = max(1,min(nfc,int(67108864_8/max(nrcells,1))))
  do c0=inu0,inu1,nfc
     c1 = min(inu1,c0+nfc-1)
     if(cells) then
        call cell_srcalp(c0,c1)
        zoom(14:15) = (/1.d0,dble(c0-1)/)
     endif
     if(nsrc.gt.0) then
        ierr = render(c0,c1,mcscat_scatsrc_iquv(:,:,1:ns,mcscat_current_dir), &
             sources_dustkappa_a,sources_dustkappa_s)
     elseif(rt_incl_dust) then
        ierr = render(c0,c1,none,sources_dustkappa_a,sources_dustkappa_s)
     else
        ierr = render(c0,c1,none,none,none)  ! no dust tables without dust
     endif
     if(ierr.ne.0) exit
     if(c0.eq.inu0) st = stats
     st(5) = max(st(5),stats(5))
     st(7) = max(st(7),stats(7))
     st(8) = ior(st(8),stats(8))
     if(c0.ne.inu0) st(6) = st(6)+stats(6)
  enddo
  stats = st
  if(tau.and.(ierr.eq.0)) then
     camera_tausurface_x(:,:,inu0:inu1) = xyz(:,:,inu0:inu1,1)
     camera_tausurface_y(:,:,inu0:inu1) = xyz(:,:,inu0:inu1,2)
     camera_tausurface_z(:,:,inu0:inu1) = xyz(:,:,inu0:inu1,3)
     if(stats(5).ne.0) write(stdo,*) 'WARNING: The optical depth '//    &
          'exceeded 1d14*tausurface, so the tau surface determination '//   &
          'may go wrong.'
  endif
  if(circ.and.(ierr.eq.0)) then
     camera_circ_image_iquv(1:camera_image_nr,:,inu0:inu1,1:ns) = img(:,:,inu0:inu1,:)
     stats(1:2) = 0     ! no sub-pixels, no diagnostics
  endif
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR: compute_backend: ',msg(1:index(msg,c_null_char)-1)
     stop
  endif
  if(stats(3).gt.0) then
     write(stdo,*) 'ERROR: compute_backend: ',stats(3),' (sub)pixel rays ', &
          'where Fortran would loop forever (a cell corner at a plane x, y, z = 0)'
     stop
  endif
  if(stats(6).gt.0) then
     write(stdo,*) 'ERROR: compute_backend: ',stats(6),' rays where the ',  &
          'tau surface falls outside its step, where Fortran stops'
     stop 9223
  endif
  if(stats(8).ge.2) then
     ! A temperature beyond a partition table: Fortran stops, with its
     ! message
     write(stdo,*) 'compute_backend: a gas temperature beyond a partition', &
          ' function; the image is traced in Fortran'
     done = .false.
     return
  endif
  if(stats(7).ne.0) lines_maser_warning = .true.
  if(mod(stats(8),2_c_long_long).ne.0) lines_pfunc_outofrange = .true.
  camera_subpixeling_npixtot  = camera_subpixeling_npixtot + stats(1)
  camera_subpixeling_npixfine = camera_subpixeling_npixfine + stats(2)
  if(stats(4).ne.0) camera_warn_resolution = .true.
contains
  ! Where the population of level ilev is: its index in the stored subset
  ! (0-based; -1: not stored), or with lines_mode -1 the level
  integer function level(ilev)
    integer :: ilev,j
    level = ilev-1
    if(lines_mode.lt.0) return
    level = -1
    do j=1,lines_nrlevels_subset(ispec)
       if(lines_levels_subset(j,ispec).eq.ilev) level = j-1
    enddo
  end function level

  ! sources_get_src_alp in every cell at frequencies j0..j1, for the engine
  subroutine cell_srcalp(j0,j1)
    integer :: j0,j1,ic,keep
    double precision :: src(camera_nrfreq,4),alp(camera_nrfreq)
    if(allocated(csrc)) deallocate(csrc,calp)
    allocate(csrc(ns,j0:j1,nrcells),calp(j0:j1,nrcells))
    keep = ray_index
    do ic=1,nrcells
       ray_index = ic
       call sources_get_src_alp(j0,j1,camera_nrfreq,src,alp,camera_stokesvector)
       csrc(:,:,ic) = transpose(src(j0:j1,1:ns))
       calp(:,ic) = alp(j0:j1)
    enddo
    ray_index = keep
    call engine_export_array(field_cell_src,csrc,ns*(j1-j0+1))
    call engine_export_array(field_cell_alp,calp,j1-j0+1)
  end subroutine cell_srcalp

  integer function render(j0,j1,scat,ka,ks)
    integer :: j0,j1
    double precision :: scat(*),ka(*),ks(*)
    if(circ) then
       render = radmc_engine_render_points(cam,size(pxy,2),pxy,zoom,      &
            camera_nrfreq,j0-1,j1-1,camera_frequencies,i0,ka,ks,scat, &
            nsrc,img,stats,msg,len(msg))
       return
    endif
    if(tau) then
       render = radmc_engine_render_tausurf(cam,(/camera_image_nx,         &
            camera_image_ny,0/),zoom,camera_nrfreq,j0-1,j1-1,          &
            camera_frequencies,i0,ka,ks,scat,nsrc,camera_rect_image_iquv,  &
            xyz,stats,msg,len(msg))
       return
    endif
    render = radmc_engine_render_rect(cam,(/camera_image_nx,camera_image_ny, &
         camera_nrrefine/),zoom,camera_nrfreq,j0-1,j1-1,               &
         camera_frequencies,i0,ka,ks,scat,nsrc,camera_rect_image_iquv,     &
         stats,msg,len(msg))
  end function render
end function engine_image
