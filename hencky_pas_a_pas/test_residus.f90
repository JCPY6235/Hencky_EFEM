program test_residus
   ! Chaque residu doit etre la derivee de la fonctionnelle L, eq. (3.3)
   use residus
   use rotations, only: exp_rot
   implicit none
   real(dp), parameter :: E = 500.0_dp, nu = 0.35_dp, h = 1.0e-5_dp
   real(dp) :: tau(3,3), P(3,3), R(3,3), P2(3,3), delta_tau(3,3), delta_P(3,3)
   real(dp) :: u(3), n(3), t(3), delta_w(3), delta_u(3), xi(3), Q(3,3), num

   tau  = reshape([60.0_dp,20.0_dp,-10.0_dp, 20.0_dp,-40.0_dp,15.0_dp, -10.0_dp,15.0_dp,30.0_dp], [3,3])
   P    = reshape([50.0_dp,30.0_dp,-20.0_dp, 5.0_dp,-30.0_dp,10.0_dp, 15.0_dp,-25.0_dp,40.0_dp], [3,3])
   P2   = reshape([10.0_dp,-5.0_dp,20.0_dp, 25.0_dp,15.0_dp,-10.0_dp, 5.0_dp,30.0_dp,-20.0_dp], [3,3])
   R    = exp_rot([0.3_dp, -0.5_dp, 0.8_dp])
   u    = [0.2_dp, -0.1_dp, 0.3_dp];  n = [2.0_dp, -1.0_dp, 2.0_dp]/3;  t = [1.0_dp, 4.0_dp, -2.0_dp]
   delta_tau = reshape([3.0_dp,-1.0_dp,2.0_dp, -1.0_dp,2.0_dp,4.0_dp, 2.0_dp,4.0_dp,-3.0_dp], [3,3])
   delta_P   = reshape([1.0_dp,2.0_dp,-3.0_dp, 0.5_dp,-1.0_dp,2.0_dp, 4.0_dp,1.0_dp,-2.0_dp], [3,3])
   delta_w   = [-0.4_dp, 0.7_dp, 0.2_dp];  delta_u = [0.5_dp, 1.0_dp, -0.7_dp]

   num = (L_vol(tau + h*delta_tau, P, R) - L_vol(tau - h*delta_tau, P, R))/(2*h)
   call verifie('R_tau          ', num, sum(delta_tau*residu_tau(tau, P, R, E, nu)))
   num = (L_vol(tau, P, matmul(exp_rot(h*delta_w), R)) - L_vol(tau, P, matmul(exp_rot(-h*delta_w), R)))/(2*h)
   call verifie('R_R            ', num, dot_product(delta_w, residu_R(tau, P, R, E, nu)))
   num = (L_vol(tau, P + h*delta_P, R) - L_vol(tau, P - h*delta_P, R))/(2*h)
   call verifie('R_P volume     ', num, sum(delta_P*residu_P_volume(tau, R, E, nu)))
   num = (L_t(u, P + h*delta_P) - L_t(u, P - h*delta_P))/(2*h)
   call verifie('R_P surface    ', num, sum(delta_P*residu_P_surface(u, n)))
   num = (L_t(u + h*delta_u, P) - L_t(u - h*delta_u, P))/(2*h)
   call verifie('R_u chargee    ', num, dot_product(delta_u, residu_u_charge(P, n, t)))
   num = (L_d(u + h*delta_u) - L_d(u - h*delta_u))/(2*h)
   call verifie('R_u interne    ', num, dot_product(delta_u, residu_u_interne(P, P2, n)))

   ! solution exacte : tau donne, P = R tau U^{-1}  ->  (4.5) et (4.11)
   call spectre(souplesse(tau, E, nu), xi, Q)
   P = matmul(R, matmul(tau, exp_sym(-xi, Q)))
   call verifie('solution, R_tau', maxval(abs(residu_tau(tau, P, R, E, nu))), 0.0_dp)
   call verifie('solution, R_R  ', maxval(abs(residu_R(tau, P, R, E, nu)))/E, 0.0_dp)
contains
   ! volume : 1/2 tau:S:tau - P:(R exp(S:tau) - I)
   function L_vol(tau, P, R) result(L)
      real(dp), intent(in) :: tau(3,3), P(3,3), R(3,3)
      real(dp) :: L
      L = 0.5_dp*sum(tau*souplesse(tau, E, nu)) - sum(P*matmul(R, calcul_U(tau, E, nu))) &
          + P(1,1) + P(2,2) + P(3,3)
   end function L_vol
   ! face chargee : u.(P n - t)
   function L_t(u, P) result(L)
      real(dp), intent(in) :: u(3), P(3,3)
      real(dp) :: L
      L = dot_product(u, matmul(P, n) - t)
   end function L_t
   ! face interne : u.[[P n]]
   function L_d(u) result(L)
      real(dp), intent(in) :: u(3)
      real(dp) :: L
      L = dot_product(u, matmul(P, n) + matmul(P2, -n))
   end function L_d
   subroutine verifie(nom, a, b)
      character(*), intent(in) :: nom
      real(dp), intent(in) :: a, b
      print '(2a,es9.1)', nom, '  ecart : ', abs(a - b)
      if (.not. abs(a - b) < 1.0e-6_dp) error stop 'ECHEC'
   end subroutine verifie
end program test_residus
