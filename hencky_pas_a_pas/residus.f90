module residus
   ! Les quatre residus de mon draft: R_tau, R_R, R_P, R_u
   use tenseurs
   use rotations, only: hat, axial2
   implicit none
contains

   ! U = exp(S:tau)                                       
   function calcul_U(tau, E, nu) result(U)
      real(dp), intent(in) :: tau(3,3), E, nu
      real(dp) :: U(3,3), xi(3), Q(3,3)
      call spectre(souplesse(tau, E, nu), xi, Q)
      U = exp_sym(xi, Q)
   end function calcul_U

   !--------- ligne tau (volume) ---------------------------------------------
   ! G_tau = S:tau - S:[ Dexp(X):(R^T P) ]                 
   function residu_tau(tau, P, R, E, nu) result(G_tau)
      real(dp), intent(in) :: tau(3,3), P(3,3), R(3,3), E, nu
      real(dp) :: G_tau(3,3), X(3,3), xi(3), Q(3,3), RtP(3,3)
      X = souplesse(tau, E, nu)
      call spectre(X, xi, Q)
      ! A ECRIRE (lecon 3) : RtP = R^T P, puis G_tau
      RtP   = matmul(transpose(R), P)
      G_tau = X - souplesse(dexp_dir(xi, Q, RtP), E, nu)
   end function residu_tau

   !--------- ligne R (volume) -----------------------------------------------
   ! -2 ( skew(P U R^T) )^vee                              
   function residu_R(tau, P, R, E, nu) result(r_R)
      real(dp), intent(in) :: tau(3,3), P(3,3), R(3,3), E, nu
      real(dp) :: r_R(3), PURt(3,3)
      ! A ECRIRE (lecon 3) : PURt = P U R^T, puis r_R
      PURt = 0
      r_R  = 0
   end function residu_R

   !--------- ligne P (volume + surface) -------------------------------------
   ! volume :  -(R U - I),  teste par delta P              
   function residu_P_volume(tau, R, E, nu) result(r_P)
      real(dp), intent(in) :: tau(3,3), R(3,3), E, nu
      real(dp) :: r_P(3,3)
      integer  :: i
      r_P = -matmul(R, calcul_U(tau, E, nu))
      do i = 1, 3
         r_P(i,i) = r_P(i,i) + 1
      end do
   end function residu_P_volume

   ! surface : u.(delta P n) = delta P : (u n^T)         
   pure function residu_P_surface(u, n) result(r_P)
      real(dp), intent(in) :: u(3), n(3)
      real(dp) :: r_P(3,3)
      integer  :: j
      do j = 1, 3
         r_P(:,j) = u*n(j)
      end do
   end function residu_P_surface

   !--------- ligne u (surface) ----------------------------------------------
   ! face interne : [[P n]] = P1 n1 + P2 n2, avec n2 = -n1     eq. (4.13)
   pure function residu_u_interne(P1, P2, n1) result(r_u)
      real(dp), intent(in) :: P1(3,3), P2(3,3), n1(3)
      real(dp) :: r_u(3)
      r_u = matmul(P1, n1) - matmul(P2, n1)
   end function residu_u_interne

   ! face chargee : P n - t                                eq. (4.13)
   pure function residu_u_charge(P, n, t) result(r_u)
      real(dp), intent(in) :: P(3,3), n(3), t(3)
      real(dp) :: r_u(3)
      r_u = matmul(P, n) - t
   end function residu_u_charge

end module residus
