program test_tenseurs
   use tenseurs
   implicit none
   real(dp) :: X(3,3), H(3,3), Id(3,3), xi(3), Q(3,3), D(3,3), DF(3,3)
   real(dp), parameter :: h0 = 1.0e-5_dp
   integer :: i
   Id = 0
   do i = 1, 3
      Id(i,i) = 1
   end do
   H = reshape([0.3_dp,-0.2_dp,0.5_dp, -0.2_dp,0.1_dp,0.4_dp, 0.5_dp,0.4_dp,-0.6_dp], [3,3])

   X = reshape([0.12_dp,0.05_dp,-0.03_dp, 0.05_dp,-0.08_dp,0.04_dp, -0.03_dp,0.04_dp,0.06_dp], [3,3])
   call verifie('X quelconque            ')
   X = 0
   call verifie('X = 0 (etat initial)    ')
   X = 0.1_dp*Id;  X(3,3) = 0.1_dp + 1.0e-9_dp
   call verifie('valeurs propres proches ')
contains
   subroutine verifie(nom)
      character(*), intent(in) :: nom
      call spectre(X, xi, Q)
      D  = dexp_dir(xi, Q, H)
      DF = (expo(X + h0*H) - expo(X - h0*H))/(2*h0)
      print '(2a,es9.1)', nom, ' ecart formule / differences finies :', maxval(abs(D - DF))
      if (maxval(abs(D - DF)) > 1.0e-9_dp) error stop 'ECHEC'
   end subroutine verifie
   function expo(Y) result(U)
      real(dp), intent(in) :: Y(3,3)
      real(dp) :: U(3,3), y1(3), QY(3,3)
      call spectre(Y, y1, QY)
      U = exp_sym(y1, QY)
   end function expo
end program test_tenseurs
