module solver

! SOLVER: Newmark solver for elasto-dynamic equation
!         M.a = - K.d + F

  use problem_class
  use stdio, only : IO_Abort
  use sources, only : SO_add
  use bc_gen , only : BC_apply, BC_set, BC_timestep

  implicit none
  private

  public :: solve

#ifdef OPT_FINT_PROFILE
 ! Wall-clock accumulator for compute_Fint, used to measure the
 ! parallelizable fraction directly (see -DOPT_FINT_PROFILE in the
 ! README). Only compiled in the profiling build, so the normal
 ! serial and OpenMP builds are unaffected.
  integer(8), public :: FINT_clock_count = 0_8
  integer(8), public :: FINT_clock_rate  = 0_8
#endif

contains

!=====================================================================

subroutine solve(pb)

  type(problem_type), intent(inout) :: pb

  select case (pb%time%kind)
    case ('leapfrog')
      call solve_leapfrog(pb)
    case ('newmark')
      call solve_Newmark(pb)
    case ('HHT-alpha')
      call solve_HHT_alpha(pb)
    case ('quasi-static')
      call solve_quasi_static(pb)
    case default
      call solve_symplectic(pb)
  end select

  end subroutine solve

! SOLVE: advance ONE time step
!        using single predictor-corrector Newmark (explicit)
!        in acceleration form
subroutine solve_Newmark(pb)

  type(problem_type), intent(inout) :: pb
  
  double precision, dimension(:,:), pointer :: d,v,a,f
  double precision :: dt,beta,gamma

  d => pb%fields%displ
  v => pb%fields%veloc
  a => pb%fields%accel
  f => a ! NOTE: to save some memory

  dt = pb%time%dt
  beta = pb%time%beta
  gamma = pb%time%gamma
  
 !-- predictors
  d = d + dt*v + (0.5d0-beta)*dt*dt *a
  v = v + (1d0-gamma)*dt *a

 !-- internal forces
 ! WARNING: compute_Fint for plasticity assumes explicit displacement update
 !          which is not true when beta/=0
  call compute_Fint(f,d,v,pb)

 !-- Sources
  call SO_add(pb%src, pb%time%time, f)

 !-- Apply boundary conditions
  call BC_apply(pb%bc,pb%time,pb%fields,f)

 ! NOTE: if a source is an incident wave, it is not added during
 !       "call SO_add" but during "call BC_apply"
 !       Incident waves must be used with absorbing boundaries

 !-- Divide by mass matrix
  a = f*pb%rmass

 !--  Corrector 
  v = v + gamma*dt*a
  d = d + beta*dt*dt*a
  
end subroutine solve_Newmark

!=====================================================================
! Hilber-Hughes-Taylor alpha scheme
!
subroutine solve_HHT_alpha(pb)

  type(problem_type), intent(inout) :: pb
  
  double precision, dimension(:,:), pointer :: d,v,a,f,d_alpha,v_alpha
  double precision :: t_alpha,tmp,dt,alpha,beta,gamma

  d => pb%fields%displ
  v => pb%fields%veloc
  a => pb%fields%accel
  f => a ! NOTE: to save some memory
  d_alpha => pb%fields%displ_alpha
  v_alpha => pb%fields%veloc_alpha

  dt = pb%time%dt
  alpha = pb%time%alpha
  beta = pb%time%beta
  gamma = pb%time%gamma
  
  d_alpha = d
  v_alpha = v
  d = d + dt*v + (0.5d0-beta)*dt*dt *a
  v = v + (1d0-gamma)*dt *a
  d_alpha = alpha*d + (1.d0-alpha)*d_alpha
  v_alpha = alpha*v + (1.d0-alpha)*v_alpha

  call compute_Fint(f,d_alpha,v_alpha,pb)
  t_alpha = pb%time%time +(alpha-1.d0)*dt
  call SO_add(pb%src, t_alpha, f)
  !call BC_apply(pb%bc,t_alpha,pb%fields,f)
  tmp = pb%time%time
  pb%time%time = t_alpha
  call BC_apply(pb%bc,pb%time,pb%fields,f)
  pb%time%time = tmp
  a = f*pb%rmass

  v = v + gamma*dt*a
  d = d + beta*dt*dt*a
  
end subroutine solve_HHT_alpha


!=====================================================================
!
! Second-order central difference (leap-frog)
!
! M*(v[n+1/2] - v[n-1/2])/dt = - K*d[n] - C*v[n] + B*t[n] + F(n)
! d[n+1] = d[n] + dt*v[n+1/2]
!
! also: a[n] = (v[n+1/2] - v[n-1/2])/dt

subroutine solve_leapfrog(pb)

  type(problem_type), intent(inout) :: pb
  
  double precision, dimension(:,:), pointer :: d,v_mid,a,f
#ifdef OPT_OMP
  double precision, dimension(:,:), pointer :: rmass
  double precision :: dt
  integer :: i,k
#endif

  d => pb%fields%displ
  v_mid => pb%fields%veloc
  a => pb%fields%accel
  f => a

#ifndef OPT_OMP
  d = d + pb%time%dt * v_mid
#else
  ! Same nodal updates as the serial path, as explicit loops so OpenMP
  ! can split them (gfortran runs WORKSHARE on array syntax on one
  ! thread). Each entry is updated independently with the same
  ! arithmetic, so results are identical for any thread count.
  dt = pb%time%dt
  rmass => pb%rmass
  !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(NONE) PRIVATE(i,k) SHARED(d,v_mid,dt)
  do k = 1, size(d,2)
    do i = 1, size(d,1)
      d(i,k) = d(i,k) + dt * v_mid(i,k)
    enddo
  enddo
  !$OMP END PARALLEL DO
#endif

  call compute_Fint(f,d,v_mid,pb)
  call SO_add(pb%src, pb%time%time, f)
  call BC_apply(pb%bc,pb%time,pb%fields,f)

#ifndef OPT_OMP
  a = pb%rmass * f
  v_mid = v_mid + pb%time%dt * a
#else
  ! f and a are the same array, so a(i,k) is written from f(i,k) before
  ! v_mid(i,k) reads it, exactly as in the two array statements above.
  !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(NONE) PRIVATE(i,k) SHARED(a,v_mid,rmass,dt)
  do k = 1, size(a,2)
    do i = 1, size(a,1)
      a(i,k) = rmass(i,k) * a(i,k)
      v_mid(i,k) = v_mid(i,k) + dt * a(i,k)
    enddo
  enddo
  !$OMP END PARALLEL DO
#endif

end subroutine solve_leapfrog


!=====================================================================
!
! Symplectic schemes
! WARNING: no boundary conditions implemented yet
! WARNING: use this only for pure elasticity
!
subroutine solve_symplectic(pb)

  type(problem_type), intent(inout) :: pb
  
  double precision, dimension(:,:), pointer :: d,v,a,f
  double precision, dimension(:), pointer :: coa,cob
  double precision :: dt,t
  integer :: k

  d => pb%fields%displ
  v => pb%fields%veloc
  a => pb%fields%accel
  f => pb%fields%accel

  coa => pb%time%a
  cob => pb%time%b
  dt = pb%time%dt
  t = pb%time%time - dt
  
  do k = 1,pb%time%nstages
    d = d + dt*coa(k) * v
    call compute_Fint(f,d,v,pb) 
    t = t + dt*coa(k)
    call SO_add(pb%src, t, f)
    a = pb%rmass * f
    v = v + dt*cob(k) * a 
  enddo
  d = d + dt*coa(pb%time%nstages+1) * v
  
  
end subroutine solve_symplectic

!=====================================================================
! SOLVE: advance ONE time step
!        using quasi-static algorithm defined in Kaneko, et. al. 2011
!        in acceleration form
subroutine solve_quasi_static(pb)
  use mesh_gen, only : mesh_h
  type(problem_type), intent(inout) :: pb

  double precision, dimension(pb%fields%npoin,pb%fields%ndof) :: d_pre, d_medium, d_fault, d, f
  double precision, dimension(pb%fields%npoin,pb%fields%ndof) :: v_pre, v_plate, v_f0
  double precision, parameter :: tolerance = 10.0d-5
  double precision :: plate_rate
  double precision :: hcell
  integer :: i
 
  ! store initial 
  plate_rate = (2.0d-3)/(365*24*60*60) !DEVEL Trevor: ad hoc 
  v_pre = pb%fields%veloc
  d_pre = pb%fields%displ
 
  ! create field with plate velocity on fault, zeros in medium
  v_f0 = 0d0
  call BC_set(pb%bc, v_f0, plate_rate, v_plate)
  
  ! add plate velocity to fault
  pb%fields%veloc = pb%fields%veloc + v_plate 
  v_f0 = pb%fields%veloc

  do i=1,2
    ! correct velocity for improved estimate and
    ! make prediction of all displacements 
    pb%fields%veloc = 0.5*(v_f0 + pb%fields%veloc)
    d = d_pre + pb%time%dt*pb%fields%veloc
   
    ! set displacements in medium to be zero
    call BC_set(pb%bc, d, 0.0d0, d_medium)
    d_fault = d - d_medium
                  
    ! solve for forces created by d_fault, finding K_{21}d^f 
    ! (v_pre doesn't influence force, just energy, which isn't used)
    call compute_Fint(f, d_fault, pb%fields%veloc, pb)
    f = -f
    call BC_set(pb%bc, f, 0.0d0, f) 

    ! inputting the previous displacements as the initial guess into
    ! (preconditioned) conjugate gradient method solver for the 
    ! displacements in the medium
    call BC_set(pb%bc, pb%fields%displ, 0.0d0, d_medium)
    call pcg_solver(d_medium, f, pb, tolerance)
    
    ! combine displacements and calculate forces
    d = d_fault + d_medium
    call compute_Fint(f, d, pb%fields%veloc, pb)

    ! apply boundary conditions 
    call BC_apply(pb%bc, pb%time, pb%fields, f)
  enddo

  ! subtract plate velocity from fault for delta v 
  pb%fields%veloc = pb%fields%veloc - v_plate

  ! store final displacements
  pb%fields%displ = d

  ! adapt timestep
  call MESH_h(pb%mesh,hcell)
  call BC_timestep(pb%bc,pb%time,hcell)
  
end subroutine solve_quasi_static

!=====================================================================
!
subroutine compute_Fint(f,d,v,pb)

  use fields_class, only : FIELD_get_elem_sub, FIELD_add_elem
  use mat_gen, only : MAT_Fint, MAT_needs_veloc

  double precision, dimension(:,:), intent(out) :: f
  double precision, dimension(:,:), intent(in) :: d,v
  type(problem_type), intent(inout) :: pb

  double precision, dimension(pb%grid%ngll,pb%grid%ngll,pb%fields%ndof) :: dloc,vloc,floc
  double precision :: E_ep, E_el, sg(3), sgp(3)
  integer :: e

#ifdef OPT_OMP
  integer :: icol, ie, inod, idof
  double precision :: E_ep_total, E_el_total, sg_total(3), sgp_total(3)
#endif

#ifdef OPT_FINT_PROFILE
  integer(8) :: prof_c0, prof_c1, prof_cr
  call system_clock(prof_c0, prof_cr)
#endif

#ifndef OPT_OMP
  f = 0d0
#else
  ! zero f with the threads too: it is a full nodal array written every call
  !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(NONE) PRIVATE(inod,idof) SHARED(f)
  do idof = 1, size(f,2)
    do inod = 1, size(f,1)
      f(inod,idof) = 0d0
    enddo
  enddo
  !$OMP END PARALLEL DO
#endif
  pb%energy%E_el = 0d0
  pb%energy%sg   = 0d0
  pb%energy%sgp  = 0d0

#ifndef OPT_OMP
  do e = 1,pb%grid%nelem

    call FIELD_get_elem_sub(d,pb%grid%ibool(:,:,e),dloc)
   ! MAT_Fint reads v only for materials that need it (Kelvin-Voigt), so
   ! skip the gather otherwise. vloc stays unreferenced in MAT_Fint then.
    if (MAT_needs_veloc(pb%matpro(e))) &
      call FIELD_get_elem_sub(v,pb%grid%ibool(:,:,e),vloc)
    call MAT_Fint(floc,dloc,vloc,pb%matpro(e),pb%matwrk(e), &
                   pb%grid%ngll,pb%fields%ndof,pb%time%dt,pb%grid, &
                   E_ep,E_el,sg,sgp)
    call FIELD_add_elem(floc,f,pb%grid%ibool(:,:,e)) ! assembly

   ! total elastic energy change
    pb%energy%E_el = pb%energy%E_el +E_el
   ! cumulated plastic energy
    pb%energy%E_ep = pb%energy%E_ep +E_ep
   ! cumulated stress glut
    pb%energy%sg = pb%energy%sg + sg
    pb%energy%sgp = pb%energy%sgp + sgp

  enddo
#else
  ! Elements within a color never share a global node (validated at grid
  ! init in COLOR_build_and_validate), so the scatter step below is
  ! race-free across threads within a color without locks or atomics.
  ! The implicit barrier at OMP END PARALLEL DO makes color icol+1 wait
  ! until every thread has finished writing color icol's contribution
  ! to f, so nodes shared *across* colors are also safe. Do NOT add
  ! NOWAIT here, that barrier is load-bearing for cross-color correctness.
  !
  ! pb is SHARED but the only part written inside the region is
  ! pb%matwrk(e), and every thread owns a distinct e, so those writes hit
  ! disjoint entries. DEFAULT(NONE) forces every variable to be classified
  ! explicitly, so an accidental shared write would fail to compile rather
  ! than race at runtime.
  E_ep_total  = 0d0
  E_el_total  = 0d0
  sg_total    = 0d0
  sgp_total   = 0d0

  do icol = 1, pb%grid%coloring%ncolors
    !$OMP PARALLEL DO DEFAULT(NONE) &
    !$OMP& PRIVATE(e,dloc,vloc,floc,E_ep,E_el,sg,sgp) &
    !$OMP& REDUCTION(+:E_ep_total,E_el_total,sg_total,sgp_total) &
    !$OMP& SHARED(d,v,f,pb,icol)
    do ie = 1, pb%grid%coloring%colors(icol)%nelem
      e = pb%grid%coloring%colors(icol)%elem(ie)

      call FIELD_get_elem_sub(d,pb%grid%ibool(:,:,e),dloc)
     ! see the serial path: gather v only when the material needs it
      if (MAT_needs_veloc(pb%matpro(e))) &
        call FIELD_get_elem_sub(v,pb%grid%ibool(:,:,e),vloc)
      call MAT_Fint(floc,dloc,vloc,pb%matpro(e),pb%matwrk(e), &
                     pb%grid%ngll,pb%fields%ndof,pb%time%dt,pb%grid, &
                     E_ep,E_el,sg,sgp)
      call FIELD_add_elem(floc,f,pb%grid%ibool(:,:,e)) ! assembly

      E_ep_total  = E_ep_total  + E_ep
      E_el_total  = E_el_total  + E_el
      sg_total    = sg_total    + sg
      sgp_total   = sgp_total   + sgp
    enddo
    !$OMP END PARALLEL DO
  enddo

 ! total elastic energy change
  pb%energy%E_el = pb%energy%E_el + E_el_total
 ! cumulated plastic energy
  pb%energy%E_ep = pb%energy%E_ep + E_ep_total
 ! cumulated stress glut
  pb%energy%sg  = pb%energy%sg  + sg_total
  pb%energy%sgp = pb%energy%sgp + sgp_total
#endif

#ifdef OPT_FINT_PROFILE
  call system_clock(prof_c1)
  FINT_clock_count = FINT_clock_count + (prof_c1 - prof_c0)
  FINT_clock_rate  = prof_cr
#endif

end subroutine compute_Fint

!=====================================================================
!
subroutine cg_solver(d, f, pb, tolerance)
  double precision, dimension(:,:), intent(inout) :: d
  double precision, dimension(:,:), intent(in) :: f
  double precision, intent(in) :: tolerance
  type(problem_type), intent(inout) :: pb

  ! internal variables
  double precision, dimension(pb%fields%npoin,pb%fields%ndof) :: r, p, K_p
  double precision, dimension(pb%fields%ndof, pb%fields%ndof) :: alpha_n, alpha_d, alpha, beta_n, beta_d, beta
  double precision :: norm_f,norm_r
  integer, parameter :: maxIterations=10000
  integer :: it  
 
  norm_f = norm2(f)
  r = f
  p = r

  do it=1,maxIterations
    ! compute stiffness*p for later steps
    call compute_Fint(K_p,p,pb%fields%veloc,pb)
    call BC_set(pb%bc, K_p, 0.0d0, K_p) 
    
    ! find step length
    alpha_n = sum(r*r)
    alpha_d = sum(p*K_p)
    alpha = alpha_n/alpha_d

    ! determine approximate solution
    d = d + alpha*p

    ! find the residual
    r = r - alpha*K_p

    ! test if within tolerance
    norm_r = norm2(r)
    if (norm_r/norm_f < tolerance) return
    if (norm_r/norm_f > 10.0d10) call IO_Abort('Conjugate Gradient does not converge')

    ! improve the step
    beta_n = sum(r*r)
    beta_d = alpha_n
    beta = alpha_n/beta_d

    ! search direction
    p = r + beta*p
  enddo
  
  call IO_Abort('Conjugate Gradient does not converge')

end subroutine cg_solver

double precision function norm2(x)
  double precision, dimension(:,:), intent(in) :: x
  norm2 = sqrt( sum(x*x) )
end function norm2
  
! DEVEL: not finished yet!
subroutine pcg_solver(d, f, pb, tolerance)

  double precision, dimension(:,:), intent(inout) :: d
  double precision, dimension(:,:), intent(in) :: f
  double precision, intent(in) :: tolerance
  type(problem_type), intent(inout) :: pb

  double precision, dimension(pb%fields%npoin,pb%fields%ndof) :: r, p, K_p, z
  double precision :: alpha_n, alpha_d, alpha, beta_n, beta_d, beta
  double precision :: norm_f, norm_r
  integer, parameter :: maxIterations=4000
  integer :: it  

  norm_f = norm2(f)
  call compute_Fint(K_p,d,pb%fields%veloc,pb)
  call BC_set(pb%bc, K_p, 0.0d0, K_p) 
  r = f - K_p
  z = pb%invKDiag * r
  p = z
  
  do it=1,maxIterations
    ! compute stiffness*p for later steps
    call compute_Fint(K_p,p,pb%fields%veloc,pb)
    call BC_set(pb%bc, K_p, 0.0d0, K_p) 

    ! find step length
    alpha_n = sum(z*r)
    alpha_d = sum(p*K_p)
    alpha = alpha_n/alpha_d

    ! determine approximate solution
    d = d + alpha*p

    ! find new residual
    r = r - alpha*K_p

    ! test if within tolerance
    norm_r = norm2(r)
    if (norm_r/norm_f < tolerance) return
    if (norm_r/norm_f > 10.0d10) exit

    z = pb%invKDiag * r

    ! improve the step
    beta_n = sum(z*r)
    beta_d = alpha_n
    beta = beta_n/beta_d

    ! search direction
    p = z + beta*p
  enddo
  
  call IO_Abort('Preconditioned Conjugate Gradient does not converge')
  
end subroutine pcg_solver

end module solver
