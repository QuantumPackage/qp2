program test_ecp_ylm
  use ecp_integrals, only: ecp_ylm_all, ecp_ylm_explicit
  implicit none
  BEGIN_DOC
  ! Check the l=0 boundary and the explicit harmonics through l=3.
  END_DOC
  double precision :: u(3), y0(0:0,0:0), y(0:3,-3:3)
  integer :: l, m

  u = (/ 1.d0, 0.d0, 0.d0 /)
  call ecp_ylm_all(0, u, y0)
  if (abs(y0(0,0)-ecp_ylm_explicit(0,0,u)) > 1.d-14) stop 1

  call ecp_ylm_all(3, u, y)
  do l = 0, 3
    do m = -l, l
      if (abs(y(l,m)-ecp_ylm_explicit(l,m,u)) > 1.d-12) stop 2
    end do
  end do
  print *, 'ECP YLM boundary: PASS'
end program test_ecp_ylm
