module tenseurs
   use, intrinsic :: iso_fortran_env, only: dp => real64
   implicit none
contains

   ! X = S:tau : Compliance tensor S applied to the rotated Kirchhoff stress tau
   pure function souplesse(tau, E, nu) result(X)
      real(dp), intent(in) :: tau(3,3), E, nu
      real(dp) :: X(3,3), trace
      integer  :: i
      trace = tau(1,1) + tau(2,2) + tau(3,3)
      X = (1 + nu)/E * 0.5_dp*(tau + transpose(tau))
      do i = 1, 3
         X(i,i) = X(i,i) - nu/E*trace
      end do
   end function souplesse

   ! X = Q diag(xi) Q^T : spectral decomposition of X
   subroutine spectre(X, xi, Q)
      real(dp), intent(in)  :: X(3,3)
      real(dp), intent(out) :: xi(3), Q(3,3)
      real(dp) :: work(102)
      integer  :: info
      Q = X
      call dsyev('V', 'U', 3, Q, 3, xi, work, 102, info)
      if (info /= 0) error stop 'spectre : echec de DSYEV'
   end subroutine spectre

   ! U = exp(X) = Q diag(e^xi) Q^T : spectral form of U using the spectral decomposition of X
   pure function exp_sym(xi, Q) result(U)
      real(dp), intent(in) :: xi(3), Q(3,3)
      real(dp) :: U(3,3)
      integer  :: i
      do i = 1, 3
         U(:,i) = exp(xi(i))*Q(:,i)
      end do
      U = matmul(U, transpose(Q))
   end function exp_sym

   ! d_ij = (e^b - e^a)/(b - a), et e^a si a = b           eq. (5.2)
   pure function moyenne_log(a, b) result(d)
      real(dp), intent(in) :: a, b
      real(dp) :: d, t
      t = 0.5_dp*(b - a)
      if (abs(t) < 1.0e-3_dp) then
         d = exp(0.5_dp*(a + b))*(1 + t**2/6 + t**4/120)
      else
         d = exp(0.5_dp*(a + b))*sinh(t)/t
      end if
   end function moyenne_log

   ! Dexp(X):M                                             eq. (5.3)
   pure function dexp_dir(xi, Q, M) result(D)
      real(dp), intent(in) :: xi(3), Q(3,3), M(3,3)
      real(dp) :: D(3,3), M_sym(3,3), D_temp(3,3)
      integer :: i, j
      ! A ECRIRE (lecon 1) :
      M_sym = 0.5_dp * (M + transpose(M))
      D_temp = matmul(transpose(Q), matmul(M_sym, Q))
      do i = 1, 3
         do j = 1, 3
            if (i ==j) then
               D(i,j) = exp(xi(i))*D_temp(i,j)
            else
               D(i,j) = moyenne_log(xi(i), xi(j)) * D_temp(i,j)
            end if
         end do
      end do
      
      D = matmul(Q, matmul(D, transpose(Q)))
   end function dexp_dir

end module tenseurs
