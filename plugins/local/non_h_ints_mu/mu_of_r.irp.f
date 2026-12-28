
subroutine grad_mu_of_r_mean_field(r,mu_mf, dm, grad_mu_mf, grad_dm)
 implicit none
 BEGIN_DOC
 ! returns the value and gradients of the mu(r) mean field, together with the HF density and its gradients. 
 END_DOC
 include 'constants.include.F'
 double precision, intent(in) :: r(3)
 double precision, intent(out):: grad_mu_mf(3), grad_dm(3)
 double precision, intent(out):: mu_mf, dm
 double precision :: grad_f_mf_ab(3), grad_two_bod_dens(3),grad_dm_a(3), grad_dm_b(3)
 double precision :: f_mf_ab,two_bod_dens, dm_a, dm_b
 
 double precision :: dist

 if(mu_of_r_tc=="Rpa_density")then
  call grad_mu_of_r_rpa_density(r, mu_mf, dm, grad_mu_mf, grad_dm)
  return
 endif

 call get_grad_f_mf_ab(r,grad_f_mf_ab, grad_two_bod_dens,f_mf_ab,two_bod_dens, dm_a, dm_b,grad_dm_a, grad_dm_b)
 
 dm = dm_a + dm_b
 grad_dm(1:3) = grad_dm_a(1:3) + grad_dm_b(1:3)

 if(dabs(two_bod_dens).lt.1.d-10)then
  mu_mf = 1.d+10
  grad_mu_mf = 0.d0
 else
  if(mu_of_r_tc=="Erfmu")then
   mu_mf           = 0.3333333333d0 * sqpi * (f_mf_ab/two_bod_dens + 0.25d0)
   grad_mu_mf(1:3) = 0.3333333333d0 * sqpi * (grad_f_mf_ab(1:3) * two_bod_dens - f_mf_ab * grad_two_bod_dens(1:3))& 
                                    /(two_bod_dens*two_bod_dens)
  else if(mu_of_r_tc=="Standard")then
   mu_mf = 0.5d0 * sqpi * f_mf_ab/two_bod_dens
   grad_mu_mf(1:3) = 0.5d0 * sqpi * (grad_f_mf_ab(1:3) * two_bod_dens - f_mf_ab * grad_two_bod_dens(1:3))& 
                                    /(two_bod_dens*two_bod_dens)
  else if(mu_of_r_tc=="Erfmugauss")then
   mu_mf = (f_mf_ab/two_bod_dens + 0.25d0)/c_mu_gauss_tot 
   grad_mu_mf(1:3) = 1.d0/c_mu_gauss_tot* (grad_f_mf_ab(1:3) * two_bod_dens - f_mf_ab * grad_two_bod_dens(1:3))& 
                                    /(two_bod_dens*two_bod_dens)
  else 
   print*,'Wrong value for mu_of_r_tc !'
   stop
  endif
 endif 

end

! ---

subroutine grad_mu_of_r_rpa_density(r, mu, dm, grad_mu, grad_dm)

  BEGIN_DOC
  ! Local range of the erf Jastrow from the density of the occupied
  ! (Hartree-Fock) orbitals, without any fitted parameter.
  !
  ! The RPA Jastrow of the electron gas,
  ! $u(r) = -A (1-e^{-r/F})/r$ with $A = 1/\omega_p$,
  ! $\omega_p = \sqrt{4\pi n}$ and $F = \sqrt{A}$ (cusp),
  ! has the same small-$r_{12}$ expansion up to $r_{12}^2$ as
  ! $u_\mu(r_{12})$ when $\mu = \sqrt{\pi}/(3F)$, i.e.
  ! $\mu_{\rm RPA}(r) = (\sqrt{\pi}/3) (4\pi n(r))^{1/4}$.
  !
  ! It is regularized in the density tails by
  ! $\mu(r) = (\mu_{\rm RPA}(r)^4 + \mu_{\rm min}^4)^{1/4}$,
  ! with $\mu_{\rm min}$ = |mu_rho_min|.
  !
  ! Returns $\mu$, $\nabla\mu$, the density $n$ and $\nabla n$ at r.
  END_DOC

  implicit none
  include 'constants.include.F'
  double precision, intent(in)  :: r(3)
  double precision, intent(out) :: mu, dm, grad_mu(3), grad_dm(3)
  double precision :: dm_a, dm_b, grad_dm_a(3), grad_dm_b(3)
  double precision :: mu_rpa, c_rpa, q

  call get_grad_dm_ab_occ(r, dm_a, dm_b, grad_dm_a, grad_dm_b)
  dm = dm_a + dm_b
  grad_dm(1:3) = grad_dm_a(1:3) + grad_dm_b(1:3)

  c_rpa = dsqrt(pi) / 3.d0 * (4.d0 * pi)**0.25d0
  if(dm .gt. 1.d-30) then
    mu_rpa = c_rpa * dm**0.25d0
  else
    mu_rpa = 0.d0
  endif

  ! mu = (mu_rpa^4 + mu_min^4)^(1/4) = (c^4 n + mu_min^4)^(1/4)
  q  = c_rpa**4 * dm + mu_rho_min**4
  if(q .lt. 1.d-30) then
    print *, ' Error in grad_mu_of_r_rpa_density: mu = 0,'
    print *, ' set mu_rho_min > 0'
    stop 1
  endif
  mu = q**0.25d0
  ! grad mu = (1/4) q^(-3/4) c^4 grad n
  grad_mu(1:3) = 0.25d0 * c_rpa**4 * grad_dm(1:3) / (mu*mu*mu)

end

! ---

subroutine get_grad_dm_ab_occ(r, dm_a, dm_b, grad_dm_a, grad_dm_b)

  BEGIN_DOC
  ! Alpha and beta densities of the occupied orbitals of |mo_coef|
  ! (the first |elec_alpha_num| and |elec_beta_num| MOs) and their
  ! gradients at r.
  END_DOC

  implicit none
  double precision, intent(in)  :: r(3)
  double precision, intent(out) :: dm_a, dm_b, grad_dm_a(3), grad_dm_b(3)
  double precision, allocatable :: mos_r(:), mos_grad_r(:,:)
  integer :: i

  allocate(mos_r(mo_num), mos_grad_r(3,mo_num))
  call give_all_mos_and_grad_at_r(r, mos_r, mos_grad_r)

  dm_a = 0.d0
  grad_dm_a = 0.d0
  do i = 1, elec_alpha_num
    dm_a += mos_r(i) * mos_r(i)
    grad_dm_a(1:3) += 2.d0 * mos_r(i) * mos_grad_r(1:3,i)
  enddo

  dm_b = 0.d0
  grad_dm_b = 0.d0
  do i = 1, elec_beta_num
    dm_b += mos_r(i) * mos_r(i)
    grad_dm_b(1:3) += 2.d0 * mos_r(i) * mos_grad_r(1:3,i)
  enddo

  deallocate(mos_r, mos_grad_r)

end
