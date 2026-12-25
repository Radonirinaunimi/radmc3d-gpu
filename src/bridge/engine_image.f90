!=======================================================================
!  The rectangular image on the engine: the pixel loop of
!  camera_make_rect_image_sub, one ray per pixel. Pixels that Fortran
!  would sub-pixel are then traced again by camera_compute_one_pixel. An
!  external function, not in a module: it uses camera_module, which calls
!  it.
!=======================================================================
function engine_rect_image(inu0,inu1,pdx,pdy) result(done)
  use iso_c_binding
  use constants_module
  use rtglobal_module
  use amr_module
  use dust_module, only: alignment_mode
  use stars_module
  use sources_module
  use montecarlo_module
  use camera_module, interface_only => engine_rect_image
  use engine_bridge
  use export_fields
  implicit none
  integer :: inu0,inu1
  double precision :: pdx,pdy
  logical :: done
  interface
     integer(c_int) function radmc_engine_render_rect(cam,pix,zoom,nfreq, &
          inu0,inu1,freq,i0,kappa_a,kappa_s,scat,nsrc,image,dxmin,nstuck, &
          msg,len) bind(c)
       import :: c_int, c_long_long, c_double, c_char
       real(c_double) :: cam(10),zoom(4),freq(*),i0(*),kappa_a(*)
       real(c_double) :: kappa_s(*),scat(*),image(*),dxmin(*)
       integer(c_int) :: pix(2)
       integer(c_int), value :: nfreq,inu0,inu1,nsrc,len
       integer(c_long_long) :: nstuck
       character(kind=c_char) :: msg(*)
     end function radmc_engine_render_rect
  end interface
  character(len=256,kind=c_char) :: msg
  character(len=80) :: why
  double precision :: cam(10),zoom(4),i0(camera_nrfreq),none(1)
  double precision, allocatable :: dxmin(:,:)
  integer(c_long_long) :: nstuck
  integer :: ix,iy,inu,nsrc,ierr
  double precision :: px,py
  !
  done = .false.
  if(compute_backend.eq.0) return
  why = ''
  if((igrid_type.ge.100).or.(igrid_coord.ge.100)) why = 'non-Cartesian grids'
  if(camera_localobserver) why = 'the local observer'
  if(camera_tracemode.ne.1) why = 'tracetau or tracecolumn'
  if(camera_secondorder) why = 'second-order ray tracing'
  if(camera_stokesvector) why = 'Stokes vectors'
  if(camera_catch_doppler_line.or.rt_incl_lines) why = 'lines'
  if(rt_incl_gascont) why = 'gas continuum'
  if(rt_incl_userdef_srcalp) why = 'userdef_srcalp'
  if(incl_stellarsrc.ne.0) why = 'stellar sources'
  if(incl_thermbc.ne.0) why = 'thermal boundaries'
  if(.not.rt_incl_dust) why = 'no dust'
  if(alignment_mode.ne.0) why = 'aligned grains'
  if(dust_2daniso) why = 'the 2-D scattering mode'
  if(star_sphere.and.(camera_incl_stars.ne.0)) why = 'stars as spheres'
  if(debug_check_all.ne.0) why = 'self-checks'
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
  if(why.ne.'') then
     if(why.ne.'stop') write(stdo,*) 'compute_backend: ',trim(why), &
          '; the image is traced in Fortran'
     return
  endif
  done = .true.
  call engine_export_grid()
  call engine_export_field(field_rho_dust)
  call engine_export_field(field_t_dust)
  cam = (/camera_pointing_position(1),camera_pointing_position(2),     &
          camera_pointing_position(3),camera_pointing_cos_posang,      &
          camera_pointing_sin_posang,camera_observer_cos_theta,        &
          camera_observer_sin_theta,camera_observer_cos_phi,           &
          camera_observer_sin_phi,star_maxexterndist/)
  zoom = (/camera_zoomcenter_x,camera_zoomcenter_y,pdx,pdy/)
  i0   = 0.d0
  if(incl_extlum.ne.0) then
     do inu=inu0,inu1
        i0(inu) = find_extlumintens_interpol(camera_frequencies(inu))
     enddo
  endif
  allocate(dxmin(camera_image_nx,camera_image_ny))
  nsrc = 0
  if(scattering_mode.ge.1) nsrc = mc_nrfreq
  if(nsrc.gt.0) then
     ierr = render(mcscat_scatsrc_iquv(:,:,1,mcscat_current_dir))
  else
     ierr = render(none)
  endif
  if(ierr.ne.0) then
     write(stdo,*) 'ERROR: compute_backend: ',msg(1:index(msg,c_null_char)-1)
     stop
  endif
  if(nstuck.gt.0) then
     write(stdo,*) 'ERROR: compute_backend: ',nstuck,' pixel rays where ', &
          'Fortran would loop forever (a cell corner at a plane x, y, z = 0)'
     stop
  endif
  ! The pixels Fortran sub-pixels (or warns about), as it would
  do iy=1,camera_image_ny
     do ix=1,camera_image_nx
        camera_subpixeling_npixtot = camera_subpixeling_npixtot + 1
        if(max(pdx,pdy).gt.dxmin(ix,iy)*camera_refine_criterion) then
           if(camera_nrrefine.gt.0) then
              camera_subpixeling_npixtot = camera_subpixeling_npixtot - 1
              px = camera_zoomcenter_x + ((ix-1)-(0.5d0*(camera_image_nx-1)))*pdx
              py = camera_zoomcenter_y + ((iy-1)-(0.5d0*(camera_image_ny-1)))*pdy
              call camera_compute_one_pixel(camera_nrfreq,inu0,inu1,px,py,   &
                   pdx,pdy,camera_nrrefine,camera_intensity_iquv,-1)
              camera_rect_image_iquv(ix,iy,inu0:inu1,1) =                   &
                   camera_intensity_iquv(inu0:inu1,1)
           else
              camera_warn_resolution = .true.
           endif
        else
           camera_subpixeling_npixfine = camera_subpixeling_npixfine + 1
        endif
     enddo
  enddo
  deallocate(dxmin)
contains
  integer function render(scat)
    double precision :: scat(*)
    render = radmc_engine_render_rect(cam,(/camera_image_nx,camera_image_ny/), &
         zoom,camera_nrfreq,inu0-1,inu1-1,camera_frequencies,i0,           &
         sources_dustkappa_a,sources_dustkappa_s,scat,nsrc,                &
         camera_rect_image_iquv,dxmin,nstuck,msg,len(msg))
  end function render
end function engine_rect_image
