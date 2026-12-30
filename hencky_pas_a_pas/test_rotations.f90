program test_rotations
   use rotations
   implicit none
   real(dp), parameter :: pi = acos(-1.0_dp), h = 1.0e-5_dp
   real(dp) :: Id(3,3), R(3,3), M(3,3), w(3), v(3), dw(3), DF(3,3)
   integer  :: i
   Id = 0
   do i = 1, 3
      Id(i,i) = 1
   end do
   w = [0.3_dp, -0.5_dp, 0.8_dp];  v = [1.0_dp, 2.0_dp, -1.0_dp]
   dw = [-0.4_dp, 0.7_dp, 0.2_dp]
   M = reshape([1.0_dp,4.0_dp,-2.0_dp, 0.5_dp,3.0_dp,1.0_dp, 2.0_dp,-1.0_dp,0.7_dp], [3,3])

   ! a x v est orthogonal a a et a v
   call verifie('hat(w) v orthogonal a w et v ', abs(dot_product(w, matmul(hat(w), v))) &
                                                   + abs(dot_product(v, matmul(hat(w), v))))
   call verifie('hat(w):M = w . axial2(M)     ', abs(sum(hat(w)*M) - dot_product(w, axial2(M))))

   R = exp_rot(w)
   call verifie('R^T R = I                        ', maxval(abs(matmul(transpose(R), R) - Id)))
   call verifie('R w = w (axe invariant)          ', maxval(abs(matmul(R, w) - w)))
   R = exp_rot([0.0_dp, 0.0_dp, pi/2])
   call verifie('90 degres autour de e3 : e1 -> e2', maxval(abs(matmul(R, Id(:,1)) - Id(:,2))))
   call verifie('Exp(0) = I                       ', maxval(abs(exp_rot([0.0_dp,0.0_dp,0.0_dp]) - Id)))
   call verifie('petit angle : Exp(w) = I + w^    ', maxval(abs(exp_rot(1.0e-8_dp*w) - Id - 1.0e-8_dp*hat(w))))

   ! variation spatiale delta R = hat(dw) R              eq. (4.9)
   R  = exp_rot(w)
   DF = (matmul(exp_rot(h*dw), R) - matmul(exp_rot(-h*dw), R))/(2*h)
   call verifie('delta R = hat(dw) R          ', maxval(abs(DF - matmul(hat(dw), R))))
contains
   subroutine verifie(nom, ecart)
      character(*), intent(in) :: nom
      real(dp), intent(in) :: ecart
      print '(2a,es9.1)', nom, ' ecart : ', ecart
      if (.not. ecart < 1.0e-9_dp) error stop 'ECHEC'
   end subroutine verifie
end program test_rotations
