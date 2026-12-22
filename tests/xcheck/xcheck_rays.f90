!=======================================================================
!  Checks the engine's ray stepping against amrray_find_next_location_cart
!  or _spher for the model in the current directory. Cartesian: rays from
!  random points in and
!  around the grid, also axis-parallel, and diagonal or axis-parallel from
!  cell centres (which hit cell corners, and the child boundaries of finer
!  neighbours, exactly), each with no end distance, a random one
!  or exactly that of the first step. Not along the grid's edge: there
!  amrhunt's uninitialised guess makes Fortran stop (6203) or not.
!  Spherical: random rays, radial ones, ones tangent to a radial interface
!  (mostly r_in), their impact parameter on it or an ulp off, ones from an
!  axis, outside r_out or inside r_in, perpendicular to it (x.u = 0), ones
!  in the plane of a phi interface, and pole rays: along the z axis (from
!  outside the grid: theta = 0 inside it is outside for Fortran's cell
!  search, STOP 1090), 1e-5 r_out off it, or past it horizontally 1e-3
!  r_out off it. Not closer: a phi face crossed near the axis gives a phi
!  whose round-off exceeds Fortran's self-check tolerance (STOP 1132). Not
!  entering in the equator plane: theta = pi/2 is an interface, and
!  amrhunt's uninitialised guess picks the hemisphere.
!  With mirror symmetry rays start at z >= 0, and some go down onto the
!  mirror from a midplane cell (or from in or outside the grid at its
!  theta), ending before, exactly at or after it. Every step starts both codes from Fortran's state and compares the
!  next cell, the face crossed, the new position and direction (reflected
!  at the mirror) and (Cartesian only: the
!  spherical routine does not return it) the distance, all bitwise (the
!  engine does the same arithmetic). A ray stops
!  where the engine needs its corner fallback: Fortran would loop forever
!  there (counted as "fortran would hang"), and where it enters an oct-tree
!  through the upper face of an inactive dimension: amrray_find_subcell
!  then looks for a second child that does not exist (STOP 7203, counted as
!  "fortran would stop"), and in spherical grids where a ray nearly tangent
!  to its cell's outer sphere lies outside it by round-off: x.u^2 + r^2 -
!  |x|^2 < 0, Fortran's sqrt gives NaN, it misses that face and its self-
!  check stops it (1132) when the ray then leaves through another face
!  (also counted as "fortran would stop"), as are rays that Fortran lets
!  leave through a theta edge of the grid at a point still inside it (a
!  ray nearly along the cone: the crossing is ill-conditioned), whose next
!  step its self-check stops (1090). Arguments:
!  the number of rays (default 10^5), and of stars as spheres (default 0;
!  then some rays aim at one or start inside it, and every step also
!  compares the star hit, amrray_ispherehit). Stops with status 1 on any
!  mismatch.
!=======================================================================
program xcheck_rays
  use iso_c_binding
  use constants_module
  use amr_module
  use amrray_module
  use rtglobal_module
  use ioput_module
  use engine_bridge
  use export_rays
  implicit none
  interface
     integer(c_int) function xcheck_locate(x,y,z) bind(c)
       import :: c_int, c_double
       real(c_double), value :: x,y,z
     end function xcheck_locate
     subroutine xcheck_ray_step(pos,dir,cell,dsend,ds,icross,stuck,sphere) &
          bind(c)
       import :: c_int, c_double
       real(c_double) :: pos(3),dir(3),ds
       integer(c_int) :: cell,icross,stuck,sphere
       real(c_double), value :: dsend
     end subroutine xcheck_ray_step
  end interface
  integer :: nray,iray,k,idx,idxnext,cell,icross,nbad,nstep,kind,i(3),ns
  integer :: nd(3),stuck,nhang,nstop
  type(amr_branch), pointer :: b
  integer, allocatable :: seed(:)
  double precision :: lo(3),hi(3),p(3),u(3),q(3),dsend,ds,es,r,ct,st
  double precision :: b0,t(3),rhi,xu,w(3)
  integer :: jx,jy,jz,nsph,isph,nsphit
  logical :: spher
  character(len=32) :: arg
  logical :: arrived
  !
  stdo = 6
  nray = 100000
  if(command_argument_count().ge.1) then
     call get_command_argument(1,arg)
     read(arg,*) nray
  endif
  call read_grid_file()
  call postprocess_grid_for_use()
  call amrray_initialize(.true.)
  call engine_export_grid()
  if(amr_coordsystem.ge.100) call engine_export_rays()
  nsph = 0
  if(command_argument_count().ge.2) then
     call get_command_argument(2,arg)
     read(arg,*) nsph
  endif
  call random_seed(size=k)
  allocate(seed(k))
  seed = 12345
  call random_seed(put=seed)
  nd = (/amr_grid_nx,amr_grid_ny,amr_grid_nz/)
  lo = (/amr_grid_xi(1,1),amr_grid_xi(1,2),amr_grid_xi(1,3)/)
  hi = (/amr_grid_xi(amr_grid_nx+1,1),amr_grid_xi(amr_grid_ny+1,2), &
         amr_grid_xi(amr_grid_nz+1,3)/)
  spher = amr_coordsystem.ge.100
  if(nsph.gt.0) then
     !
     ! Stars as spheres: in spherical grids a central one inside r_in, the
     ! others in, around or outside the grid. Redrawn until they are as
     ! amrray_install_spheres requires: apart, and in spherical grids not
     ! around the origin (but the central one), with a mirror above the
     ! equator (and no central one). The last one is next to the first (not
     ! central) one, so that some cells have both.
     !
     allocate(amrray_spheres_r(nsph),amrray_spheres_pos(3,nsph))
     amrray_spheres_nr = nsph
     do k=1,nsph
        do
           call random_number(t)
           if(spher) then
              b0 = lo(1) + (hi(1)-lo(1))*(1.5d0*t(1)-0.25d0)
              ct = cos(lo(2) + (hi(2)-lo(2))*t(2))
              st = sqrt(1-ct*ct)
              r = lo(3) + (hi(3)-lo(3))*t(3)
              amrray_spheres_pos(:,k) = b0*(/st*cos(r),st*sin(r),ct/)
              amrray_spheres_r(k) = 0.15d0*(hi(1)-lo(1))*t(2)
              if((k.eq.1).and.(.not.amrray_mirror_equator)) then
                 amrray_spheres_pos(:,k) = 0
                 amrray_spheres_r(k) = 0.5d0*lo(1)
              elseif(amrray_spheres_r(k).ge.0.9d0*b0) then
                 cycle
              endif
              if(amrray_mirror_equator.and.(amrray_spheres_pos(3,k).le. &
                   1.01d0*amrray_spheres_r(k))) cycle
           else
              amrray_spheres_pos(:,k) = lo + (hi-lo)*(1.6d0*t-0.3d0)
              amrray_spheres_r(k) = 0.15d0*maxval(hi-lo)*t(1)
           endif
           if((k.eq.nsph).and.(k.ge.3)) then    ! next to the first star
              jy = merge(2,1,spher.and.(.not.amrray_mirror_equator))
              amrray_spheres_r(k) = amrray_spheres_r(jy)
              amrray_spheres_pos(:,k) = amrray_spheres_pos(:,jy) + &
                   2.2d0*amrray_spheres_r(jy)*t/sqrt(sum(t*t))
              if(spher.and.(sqrt(sum(amrray_spheres_pos(:,k)**2)).le. &
                   1.1d0*amrray_spheres_r(k))) cycle
           endif
           if(all((/(sqrt(sum((amrray_spheres_pos(:,k)- &
                amrray_spheres_pos(:,jx))**2)).gt.1.01d0* &
                (amrray_spheres_r(k)+amrray_spheres_r(jx)),jx=1,k-1)/))) exit
        enddo
     enddo
     call amrray_install_spheres()
     call engine_export_spheres()
  endif
  nbad = 0; nstep = 0; nhang = 0; nstop = 0; nsphit = 0
  do iray=1,nray
     !
     ! Start and direction: 0 random, 1 axis-parallel, 2 diagonal (or, one
     ! time in four, axis-parallel) from the centre of a random cell
     !
     call random_number(r)
     kind = merge(0,merge(1,2,r.lt.0.9d0),r.lt.0.8d0)
     do k=1,3
        call random_number(r)
        p(k) = lo(k) + (hi(k)-lo(k))*(1.6d0*r-0.3d0)
     enddo
     call random_number(r)
     ct = 2*r-1
     st = sqrt(1-ct*ct)
     call random_number(r)
     u = (/st*cos(twopi*r),st*sin(twopi*r),ct/)
     if(kind.eq.1) then
        call random_number(r)
        k = 1 + int(3*r)
        u = 0
        u(k) = merge(1.d0,-1.d0,ct.gt.0)
     elseif(kind.eq.2) then
        do k=1,3
           call random_number(r)
           i(k) = min(1 + int(r*nd(k)),nd(k))
           call random_number(r)
           u(k) = merge(1.d0,-1.d0,r.gt.0.5d0)
        enddo
        if(amr_tree_present) then
           call random_number(r)
           b => amr_index_to_leaf(min(1+int(r*amr_nrleafs),amr_nrleafs))%link
           do k=1,3
              p(k) = amr_finegrid_xc(b%ixyzf(k),k,b%level)
           enddo
        else
           do k=1,3
              p(k) = amr_finegrid_xc(i(k),k,0)
           enddo
        endif
        call random_number(r)
        if(r.lt.0.5d0) u(1+int(3*r*2)) = 0  ! a diagonal in a plane
        call random_number(r)
        if(r.lt.0.25d0) then                ! or along an axis
           k = 1 + int(r*12)
           u = 0
           u(k) = merge(1.d0,-1.d0,ct.gt.0)
        endif
        u = u/sqrt(sum(u*u))
     endif
     if(spher) then
        do k=1,3
           call random_number(r)
           p(k) = hi(1)*(2.6d0*r-1.3d0)
        enddo
        call random_number(r)
        ct = 2*r-1
        st = sqrt(1-ct*ct)
        call random_number(r)
        u = (/st*cos(twopi*r),st*sin(twopi*r),ct/)
        call random_number(r)
        if((r.ge.0.6d0).and.(r.lt.0.8d0)) then  ! radial
           u = merge(1.d0,-1.d0,r.lt.0.7d0)*p/sqrt(sum(p*p))
        elseif(r.ge.0.8d0) then                 ! tangent to a sphere
           b0 = amr_grid_xi(1,1)
           call random_number(r)
           if(r.lt.0.3d0) b0 = amr_grid_xi(1+int(r*amr_grid_nx/0.3d0),1)
           call random_number(r)
           if(r.lt.0.25d0) then
              b0 = nearest(b0,1.d0)
           elseif(r.lt.0.5d0) then
              b0 = nearest(b0,-1.d0)
           endif
           p = u                                ! n: closest approach
           t = (/u(2),-u(1),0.d0/)              ! t perpendicular to n
           t = t/sqrt(sum(t*t))
           p = b0*p - 1.5d0*hi(1)*t
           u = t
           if(r.ge.0.75d0) then                 ! from an axis, x.u = 0
              k = 1 + int(12*(r-0.75d0))
              b0 = merge(lo(1)*0.5d0,hi(1)*1.1d0,r.lt.0.875d0)
              p = 0
              p(k) = merge(b0,-b0,u(1).gt.0)
              call random_number(ct)            ! a fresh direction, not
              ct = 2*ct-1                       ! in the equator plane
              st = sqrt(1-ct*ct)
              u = (/st*cos(twopi*r*5),st*sin(twopi*r*5),ct/)
              u(k) = 0
              u = u/sqrt(sum(u*u))
           endif
        endif
        call random_number(r)
        if(r.lt.0.15d0) then                    ! on or near the z axis
           p(1:2) = merge(0.d0,1d-5*hi(1),r.lt.0.05d0)*(/1.d0,-0.7d0/)
           ! exactly on it only from outside the grid: theta = 0 inside it
           ! is outside for Fortran's cell search, which then stops (1090)
           if(r.lt.0.05d0) p(3) = sign(merge(0.5d0*lo(1),1.2d0*hi(1), &
                abs(p(3)).lt.hi(1)),p(3))
           call random_number(ct)                ! a fresh direction: not
           ct = 2*ct-1                           ! in a coordinate plane
           st = sqrt(1-ct*ct)
           u = (/st*cos(twopi*r*7),st*sin(twopi*r*7),ct/)
           if(r.ge.0.1d0) u = (/0.d0,0.d0,merge(1.d0,-1.d0,u(3).gt.0)/)
        elseif((r.lt.0.25d0).and.(amr_zdim.ne.0)) then ! in a phi face's plane
           k = 1 + min(int(20*(r-0.2d0)*(amr_grid_nz+1)),amr_grid_nz)
           do jx=1,3                            ! from anywhere: not from
              call random_number(ct)            ! the axis (it would cross
              p(jx) = hi(1)*(2.6d0*ct-1.3d0)    ! it exactly)
           enddo
           st = sqrt(1-u(3)*u(3))
           u(1:2) = st*(/cos(amr_grid_xi(k,3)),sin(amr_grid_xi(k,3))/)
        elseif(r.lt.0.2d0) then                 ! across it, horizontally
           t = (/u(1),u(2),0.d0/)
           t = t/sqrt(sum(t*t))
           p = (/-t(2),t(1),0.d0/)*1d-3*hi(1) - 1.5d0*hi(1)*t + &
               (/0.d0,0.d0,merge(p(3),0.3d0*hi(1),p(3).ne.0.d0)/)
           u = t
        endif
     endif
     call random_number(r)
     if((nsph.gt.0).and.(r.lt.0.35d0)) then   ! at a star, or from inside
        k = 1 + min(int(nsph*r/0.35d0),nsph-1)
        call random_number(t)
        t = amrray_spheres_pos(:,k) + amrray_spheres_r(k)*(2.4d0*t-1.2d0)
        if(r.lt.0.05d0) p = t
        if(r.ge.0.05d0) u = t - p
        if(sum(u*u).gt.0.d0) u = u/sqrt(sum(u*u))
     endif
     if(amrray_mirror_equator) then           ! z >= 0: reflect the ray
        if(p(3).lt.0.d0) then
           p(3) = -p(3)
           u(3) = -u(3)
        endif
        if((p(3).eq.0.d0).and.(u(3).lt.0.d0)) u(3) = -u(3)
     endif
     call random_number(r)
     dsend = merge(1d99,r*2*maxval(hi-lo),r.lt.0.4d0)
     if(spher) dsend = merge(1d99,r*4*hi(1),r.lt.0.4d0)
     if(r.ge.0.8d0) then
        q = p
        w = u
        k = xcheck_locate(p(1),p(2),p(3))
        call xcheck_ray_step(q,w,k,1d99,es,icross,stuck,isph)
        if(es.gt.0) dsend = es
     endif
     call random_number(r)
     if(amrray_mirror_equator.and.(r.lt.0.2d0)) then
        !
        ! Down onto the mirror from a midplane cell (or at its theta from
        ! inside r_in or outside r_out), ending before, exactly at
        ! (Fortran's own distance) or after it: the stepper reflects u only
        ! when the ray gets there (the transport undoes it if the photon is
        ! scattered on the way)
        !
        call random_number(t)
        p = (/(0.5d0*lo(1) + (1.3d0*hi(1)-0.5d0*lo(1))*t(1)), &
             amr_grid_xi(amr_grid_ny,2) + &
             (hi(2)-amr_grid_xi(amr_grid_ny,2))*t(2), &
             lo(3) + (hi(3)-lo(3))*t(3)/)
        if(amr_zdim.eq.0) p(3) = 0.3d0
        p = p(1)*(/sin(p(2))*cos(p(3)),sin(p(2))*sin(p(3)),cos(p(2))/)
        call random_number(ct)
        u(3) = -ct
        st = sqrt(1-ct*ct)
        call random_number(ct)
        u(1:2) = st*(/cos(twopi*ct),sin(twopi*ct)/)
        dsend = -p(3)/u(3)*merge(0.5d0,merge(1.d0,1.5d0,r.lt.0.1d0), &
             r.lt.0.05d0)
        if(r.ge.0.15d0) dsend = 1d99
     endif
     !
     ! Walk: Fortran from its own state, the engine from the same state
     !
     idx  = -1
     cell = xcheck_locate(p(1),p(2),p(3))
     do ns=1,100000
        q = p
        w = u
        k = cell
        call xcheck_ray_step(q,w,k,dsend,es,icross,stuck,isph)
        if(stuck.ne.0) then
           nhang = nhang + 1
           exit
        endif
        if(amr_tree_present.and.(.not.spher).and.(icross.lt.0).and. &
           (mod(icross,2).eq.0)) then
           if(amr_xyzdim(-icross/2).eq.0) then
              nstop = nstop + 1
              exit
           endif
        endif
        if(spher.and.(idx.gt.0)) then
           if(amr_tree_present) then
              b => amr_index_to_leaf(idx)%link
              rhi = amr_finegrid_xi(b%ixyzf(1)+1,1,b%level)
           else
              call amr_regular_get_ixyz(idx,jx,jy,jz)
              rhi = amr_grid_xi(jx+1,1)
           endif
           xu = p(1)*u(1) + p(2)*u(2) + p(3)*u(3)
           if(xu*xu + rhi**2 - (p(1)*p(1) + p(2)*p(2) + p(3)*p(3)).lt.0.d0) then
              nstop = nstop + 1
              exit
           endif
        endif
        if(spher.and.(idx.eq.0)) then          ! "outside", but inside?
           call amr_xyz_to_rthphi(p(1),p(2),p(3),t(1),t(2),t(3))
           if(all(t.ge.lo).and.all(t.le.hi)) then
              nstop = nstop + 1
              exit
           endif
        endif
        if(spher) then
           ds = es
           call amrray_find_next_location_spher(dsend,p(1),p(2),p(3),u(1), &
                u(2),u(3),idx,idxnext,ds,arrived)
        else
           call amrray_find_next_location_cart(dsend,p(1),p(2),p(3),u(1), &
                u(2),u(3),idx,idxnext,ds,arrived)
        endif
        nstep = nstep + 1
        if(amrray_ispherehit.ne.0) nsphit = nsphit + 1
        if((k.ne.idxnext-1).or.(icross.ne.amrray_icross).or. &
           any(q.ne.p).or.any(w.ne.u).or.((idx.gt.0).and.(es.ne.ds)).or. &
           (isph.ne.amrray_ispherehit)) then
           nbad = nbad + 1
           if(nbad.le.5) write(stdo,*) 'mismatch: ray ',iray,' step ',ns, &
                ' cell ',idxnext-1,k,' icross ',amrray_icross,icross, &
                ' ds ',ds,es,' sphere ',amrray_ispherehit,isph
           exit
        endif
        if(arrived) exit
        idx  = idxnext
        cell = k
     enddo
  enddo
  write(stdo,*) 'rays: ',nray,' steps: ',nstep
  if(nsph.gt.0) write(stdo,*) 'sphere hits: ',nsphit
  write(stdo,*) 'fortran would hang: ',nhang
  write(stdo,*) 'fortran would stop: ',nstop
  write(stdo,*) 'ray mismatches: ',nbad
  if(nbad.gt.0) stop 1
end program xcheck_rays
