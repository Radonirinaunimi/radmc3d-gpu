!=======================================================================
!  Checks the engine's ray stepping against amrray_find_next_location_cart
!  for the model in the current directory: rays from random points in and
!  around the grid, also axis-parallel, and diagonal or axis-parallel from
!  cell centres (which hit cell corners, and the child boundaries of finer
!  neighbours, exactly), each with no end distance, a random one
!  or exactly that of the first step. Not along the grid's edge: there
!  amrhunt's uninitialised guess makes Fortran stop (6203) or not.
!  Every step starts both codes from Fortran's state and compares the next
!  cell, the face crossed, the new position and the distance, all bitwise
!  (the engine does the same arithmetic). A ray stops
!  where the engine needs its corner fallback: Fortran would loop forever
!  there (counted as "fortran would hang"), and where it enters an oct-tree
!  through the upper face of an inactive dimension: amrray_find_subcell
!  then looks for a second child that does not exist (STOP 7203, counted as
!  "fortran would stop"). Argument:
!  the number of rays (default 10^5). Stops with status 1 on any mismatch.
!=======================================================================
program xcheck_rays
  use iso_c_binding
  use constants_module
  use amr_module
  use amrray_module
  use rtglobal_module
  use ioput_module
  use engine_bridge
  implicit none
  interface
     integer(c_int) function xcheck_locate(x,y,z) bind(c)
       import :: c_int, c_double
       real(c_double), value :: x,y,z
     end function xcheck_locate
     subroutine xcheck_ray_step(pos,dir,cell,dsend,ds,icross,stuck) bind(c)
       import :: c_int, c_double
       real(c_double) :: pos(3),dir(3),ds
       integer(c_int) :: cell,icross,stuck
       real(c_double), value :: dsend
     end subroutine xcheck_ray_step
  end interface
  integer :: nray,iray,k,idx,idxnext,cell,icross,nbad,nstep,kind,i(3),ns
  integer :: nd(3),stuck,nhang,nstop
  type(amr_branch), pointer :: b
  integer, allocatable :: seed(:)
  double precision :: lo(3),hi(3),p(3),u(3),q(3),dsend,ds,es,r,ct,st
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
  call random_seed(size=k)
  allocate(seed(k))
  seed = 12345
  call random_seed(put=seed)
  nd = (/amr_grid_nx,amr_grid_ny,amr_grid_nz/)
  lo = (/amr_grid_xi(1,1),amr_grid_xi(1,2),amr_grid_xi(1,3)/)
  hi = (/amr_grid_xi(amr_grid_nx+1,1),amr_grid_xi(amr_grid_ny+1,2), &
         amr_grid_xi(amr_grid_nz+1,3)/)
  nbad = 0; nstep = 0; nhang = 0; nstop = 0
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
     call random_number(r)
     dsend = merge(1d99,r*2*maxval(hi-lo),r.lt.0.4d0)
     if(r.ge.0.8d0) then
        q = p
        k = xcheck_locate(p(1),p(2),p(3))
        call xcheck_ray_step(q,u,k,1d99,es,icross,stuck)
        if(es.gt.0) dsend = es
     endif
     !
     ! Walk: Fortran from its own state, the engine from the same state
     !
     idx  = -1
     cell = xcheck_locate(p(1),p(2),p(3))
     do ns=1,100000
        q = p
        k = cell
        call xcheck_ray_step(q,u,k,dsend,es,icross,stuck)
        if(stuck.ne.0) then
           nhang = nhang + 1
           exit
        endif
        if(amr_tree_present.and.(icross.lt.0).and.(mod(icross,2).eq.0)) then
           if(amr_xyzdim(-icross/2).eq.0) then
              nstop = nstop + 1
              exit
           endif
        endif
        call amrray_find_next_location_cart(dsend,p(1),p(2),p(3),u(1), &
             u(2),u(3),idx,idxnext,ds,arrived)
        nstep = nstep + 1
        if((k.ne.idxnext-1).or.(icross.ne.amrray_icross).or. &
           any(q.ne.p).or.((idx.gt.0).and.(es.ne.ds))) then
           nbad = nbad + 1
           if(nbad.le.5) write(stdo,*) 'mismatch: ray ',iray,' step ',ns, &
                ' cell ',idxnext-1,k,' icross ',amrray_icross,icross, &
                ' ds ',ds,es
           exit
        endif
        if(arrived) exit
        idx  = idxnext
        cell = k
     enddo
  enddo
  write(stdo,*) 'rays: ',nray,' steps: ',nstep
  write(stdo,*) 'fortran would hang: ',nhang
  write(stdo,*) 'fortran would stop: ',nstop
  write(stdo,*) 'ray mismatches: ',nbad
  if(nbad.gt.0) stop 1
end program xcheck_rays
