
! ---

 BEGIN_PROVIDER [double precision, mur_extra_mu, (n_points_extra_final_grid)]
&BEGIN_PROVIDER [double precision, mur_extra_grad_mu, (3,n_points_extra_final_grid)]
&BEGIN_PROVIDER [double precision, mur_extra_dm, (n_points_extra_final_grid)]
&BEGIN_PROVIDER [double precision, mur_extra_grad_dm, (3,n_points_extra_final_grid)]

  BEGIN_DOC
  ! mu(r), grad mu(r), the density n(r) and grad n(r) of
  ! |grad_mu_of_r_mean_field| (j2e_type = Mur) at the points of the extra
  ! grid, which is the r2 grid of the numerical TC integrals.
  ! Computing them once makes the cost of mu(r) O(N_grid) instead of
  ! O(N_grid^2) in the loops over pairs of points.
  END_DOC

  implicit none
  integer          :: jpoint
  double precision :: r2(3), time0, time1

  call wall_time(time0)
  PROVIDE final_grid_points_extra

  ! first point outside the parallel region: provides every entity
  ! needed by grad_mu_of_r_mean_field
  jpoint = 1
  r2(1:3) = final_grid_points_extra(1:3,jpoint)
  call grad_mu_of_r_mean_field(r2, mur_extra_mu(jpoint),               &
       mur_extra_dm(jpoint), mur_extra_grad_mu(1,jpoint),                &
       mur_extra_grad_dm(1,jpoint))

  !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(jpoint, r2) SCHEDULE(dynamic,64) &
  !$OMP SHARED(n_points_extra_final_grid, final_grid_points_extra,      &
  !$OMP        mur_extra_mu, mur_extra_dm, mur_extra_grad_mu,            &
  !$OMP        mur_extra_grad_dm)
  do jpoint = 2, n_points_extra_final_grid
    r2(1:3) = final_grid_points_extra(1:3,jpoint)
    call grad_mu_of_r_mean_field(r2, mur_extra_mu(jpoint),             &
         mur_extra_dm(jpoint), mur_extra_grad_mu(1,jpoint),              &
         mur_extra_grad_dm(1,jpoint))
  enddo
  !$OMP END PARALLEL DO

  call wall_time(time1)
  print *, ' wall time for mur_extra_mu (sec) = ', time1 - time0

END_PROVIDER

! ---

subroutine grad1_j12_mur_r1_seq(r1, n_grid2, gradx, grady, gradz)

  BEGIN_DOC
  ! grad_1 J(r1,r2) for j2e_type = Mur, r2 on the extra grid: mu(r1) is
  ! computed once, mu(r2) and n(r2) are read from |mur_extra_mu|.
  ! |mur_extra_mu| must be provided before any parallel region that calls
  ! this routine.
  END_DOC

  implicit none
  integer,          intent(in)  :: n_grid2
  double precision, intent(in)  :: r1(3)
  double precision, intent(out) :: gradx(n_grid2), grady(n_grid2)
  double precision, intent(out) :: gradz(n_grid2)
  integer          :: jpoint
  double precision :: r2(3), jast, grad_jast(3)
  double precision :: mu_1, dm_1, grad_mu_1(3), grad_dm_1(3)

  call grad_mu_of_r_mean_field(r1, mu_1, dm_1, grad_mu_1, grad_dm_1)

  if(murho_type == 0) then
    call grad1_j12_mur0_r1_kernel(r1, mu_1, grad_mu_1, dm_1, grad_dm_1, &
         n_grid2, final_grid_points_extra, mur_extra_mu, mur_extra_dm,  &
         gradx, grady, gradz)
    return
  endif

  do jpoint = 1, n_points_extra_final_grid
    r2(1:3) = final_grid_points_extra(1:3,jpoint)
    call grad_j_sum_mu_of_r_in(r1, r2, mu_1, grad_mu_1, dm_1,          &
         grad_dm_1, mur_extra_mu(jpoint), mur_extra_dm(jpoint),          &
         jast, grad_jast)
    gradx(jpoint) = grad_jast(1)
    grady(jpoint) = grad_jast(2)
    gradz(jpoint) = grad_jast(3)
  enddo

end

! ---

subroutine grad1_j12_mur0_r1_kernel(r1, mu1, gmu1, n1, gn1, n2pts, pts, &
                                    mu2, dn2, gradx, grady, gradz)

  BEGIN_DOC
  ! Fused kernel of |grad_j_sum_mu_of_r_in| for murho_type = 0,
  ! $J = [n_1 j(\mu_1,r_{12}) + n_2 j(\mu_2,r_{12})]/(n_1+n_2)$, with
  ! $j(\mu,r) = r\,{\rm erfc}(\mu r)/2 - e^{-\mu^2 r^2}/(2\sqrt{\pi}\mu)$:
  ! one square root, two erfc and two exponentials per pair (the
  ! generic path computes 3, 4 and 3). Same result up to round-off.
  END_DOC

  implicit none
  include 'constants.include.F'
  integer,          intent(in)  :: n2pts
  double precision, intent(in)  :: r1(3), mu1, gmu1(3), n1, gn1(3)
  double precision, intent(in)  :: pts(3,n2pts), mu2(n2pts), dn2(n2pts)
  double precision, intent(out) :: gradx(n2pts), grady(n2pts)
  double precision, intent(out) :: gradz(n2pts)
  integer          :: j
  double precision :: dx, dy, dz, r12, a1, a2, e1, e2, f1, f2
  double precision :: j1, j2, den, inv_den, num, c1, c2, cmu, inv_mu1

  inv_mu1 = 1.d0 / mu1
  do j = 1, n2pts
    den = n1 + dn2(j)
    if(den .lt. 1.d-7) then
      gradx(j) = 0.d0
      grady(j) = 0.d0
      gradz(j) = 0.d0
      cycle
    endif
    inv_den = 1.d0 / den
    dx  = r1(1) - pts(1,j)
    dy  = r1(2) - pts(2,j)
    dz  = r1(3) - pts(3,j)
    r12 = dsqrt(dx*dx + dy*dy + dz*dz)
    a1  = mu1 * r12
    a2  = mu2(j) * r12
    e1  = dexp(-a1*a1)
    e2  = dexp(-a2*a2)
    f1  = derfc(a1)
    f2  = derfc(a2)
    j1  = 0.5d0 * r12 * f1 - inv_sq_pi_2 * e1 * inv_mu1
    j2  = 0.5d0 * r12 * f2 - inv_sq_pi_2 * e2 / mu2(j)
    ! radial part: [n1 f1 + n2 f2]/(2 r12) (r1 - r2) / den
    if(r12 .ge. 1.d-10) then
      c1 = 0.5d0 * (n1 * f1 + dn2(j) * f2) / r12 * inv_den
    else
      c1 = 0.d0
    endif
    ! d j1 / d mu1 = e1 / (2 sqrt(pi) mu1^2), times n1 / den
    cmu = n1 * inv_sq_pi_2 * e1 * inv_mu1 * inv_mu1 * inv_den
    num = n1 * j1 + dn2(j) * j2
    ! density part: (j1 den - num) / den^2 grad n1
    c2  = (j1 * den - num) * inv_den * inv_den
    gradx(j) = c1 * dx + cmu * gmu1(1) + c2 * gn1(1)
    grady(j) = c1 * dy + cmu * gmu1(2) + c2 * gn1(2)
    gradz(j) = c1 * dz + cmu * gmu1(3) + c2 * gn1(3)
  enddo

end

! ---

subroutine j12_mur_r1_seq(r1, n_grid2, res)

  BEGIN_DOC
  ! J(r1,r2) for j2e_type = Mur, r2 on the extra grid, with mu(r2) and
  ! n(r2) from |mur_extra_mu| (see |grad1_j12_mur_r1_seq|).
  END_DOC

  implicit none
  integer,          intent(in)  :: n_grid2
  double precision, intent(in)  :: r1(3)
  double precision, intent(out) :: res(n_grid2)
  integer          :: jpoint
  double precision :: r2(3)
  double precision :: mu_1, dm_1, grad_mu_1(3), grad_dm_1(3)

  call grad_mu_of_r_mean_field(r1, mu_1, dm_1, grad_mu_1, grad_dm_1)

  do jpoint = 1, n_points_extra_final_grid
    r2(1:3) = final_grid_points_extra(1:3,jpoint)
    call get_j_sum_mu_of_r_in(r1, r2, mu_1, dm_1, mur_extra_mu(jpoint),  &
         mur_extra_dm(jpoint), res(jpoint))
  enddo

end

! ---

subroutine provide_mur_tables()

  BEGIN_DOC
  ! Provides the tables of mu(r) used by the Mur pair loops, when
  ! j2e_type is Mur or Murgauss. Call it outside parallel regions, before
  ! loops that call |grad1_j12_r1_seq| or |j12_r1_seq|.
  END_DOC

  implicit none
  if((j2e_type .eq. "Mur") .or. (j2e_type .eq. "Murgauss")) then
    call provide_mur_tables_now()
  endif

end

! ---

subroutine provide_mur_tables_now()
  implicit none
  BEGIN_DOC
  ! Forces |mur_extra_mu| (kept apart so that it is provided only here).
  END_DOC
  PROVIDE mur_extra_mu
end
