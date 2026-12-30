module rotations
   use, intrinsic :: iso_fortran_env, only: dp => real64
   implicit none
contains

   ! A = hat(a), tel que A v = a x v           
   pure function hat(a) result(A_hat)
      real(dp), intent(in) :: a(3)
      real(dp) :: A_hat(3,3)
      A_hat = 0
      A_hat(1,2) = -a(3);  A_hat(1,3) =  a(2)
      A_hat(2,1) =  a(3);  A_hat(2,3) = -a(1)
      A_hat(3,1) = -a(2);  A_hat(3,2) =  a(1)
   end function hat

   ! m = 2 (skew M)^vee, tel que hat(w):M = w . m  
   pure function axial2(M) result(v)
      real(dp), intent(in) :: M(3,3)
      real(dp) :: v(3)
      v(1) = M(3,2) - M(2,3)
      v(2) = M(1,3) - M(3,1)
      v(3) = M(2,1) - M(1,2)
   end function axial2

   ! R = Exp(w), formule de Rodrigues              
   pure function exp_rot(w) result(R)
      real(dp), intent(in) :: w(3)
      real(dp) :: R(3,3), theta, a, b, W_hat(3,3), I(3,3)
      integer :: j
      I = 0.0d0
      ! A ECRIRE (lecon 2) :
      theta = norm2(w) !sqrt(dot_product(w,w))
      W_hat = hat(w)
      if (theta < 1e-12_dp) then
         a = 1.0_dp 
         ! taylor expansion of sin(theta)/theta = 1 - theta**2/6 + theta**4/120
         b = 0.5_dp 
         ! taylor expansion of (1 - cos(theta))/theta**2 = 0.5 - theta**2/24 
      else
         a = sin(theta)/theta
         b = 0.5_dp*(sin(theta/2)/(theta/2))**2 
         ! (1 - cos(theta))/theta**2 = 0.5*(sin(theta/2)/(theta/2))**2
      end if

      do j = 1, 3
         I(j,j) = 1.0d0
      end do

      R = I + a * W_hat + b * matmul(W_hat, W_hat)
   end function exp_rot

end module rotations
