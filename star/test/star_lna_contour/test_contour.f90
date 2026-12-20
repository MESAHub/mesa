program test_contour
   use const_def, only: dp, pi
   use star_lna_contour, only: contour_mode, solve_star_LNA_contour
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
   implicit none

   real(dp), parameter :: unit = 2*pi*1d-6 ! angular frequency in s^-1 per microHz
   real(dp) :: a(3,3), b(3,3), c(4,4), d(4,4)
   integer :: j

   ! One oscillatory pair and one algebraic constraint. Unequal lower and upper bands.
   a = reshape([0.03d0,1d0,1d0, -1d0,0.03d0,2d0, 0d0,0d0,1d0], [3,3])*unit
   b = 0d0
   b(1,1) = 1d0
   b(2,2) = 1d0
   call check('asymmetric band', a, b, 3, 2, 1, 0.5d0, 1.5d0, [(0.03d0,1d0)], 1)
   call check('empty', a, b, 3, 2, 1, 1.1d0, 1.5d0, [(0.03d0,1d0)], 0)
   call check('edge', a, b, 3, 2, 1, 1d0, 1.5d0, [(0.03d0,1d0)], -1)
   call check('shape', a, b(:,:2), 3, 2, 1, 0.5d0, 1.5d0, [(0.03d0,1d0)], -1)
   call check('surface kick', a, b, 3, 2, 1, 0.5d0, 1.5d0, [(0.03d0,1d0)], 1, 3)
   a(3,1:2) = 0d0
   call check('zero surface', a, b, 3, 2, 1, 0.5d0, 1.5d0, [(0.03d0,1d0)], 1, 3)
   call check('same, no kick', a, b, 3, 2, 1, 0.5d0, 1.5d0, [(0.03d0,1d0)], 1)
   ! Two linked surface rows enforce v(1) = 0 and v(1) = sigma*delta lnR(1).
   c = 0d0
   d = 0d0
   c(1,1) = 1d0
   c(2,1) = 1d0
   d(2,2) = 1d0
   c(3:4,3:4) = a(1:2,1:2)
   d(3:4,3:4) = b(1:2,1:2)
   call check('fixed surface', c, d, 2, 1, 1, 0.5d0, 1.5d0, [(0.03d0,1d0)], 1, 1)
   call check('peak kick', c, d, 2, 1, 1, 0.5d0, 1.5d0, [(0.03d0,1d0)], 1, 1)
   call check('zero row', 0d0*a, 0d0*b, 3, 2, 1, 0.5d0, 1.5d0, [(0.03d0,1d0)], -1)
   a(1,1) = ieee_value(0d0,ieee_quiet_nan)
   call check('NaN coefficient', a, b, 3, 2, 1, 0.5d0, 1.5d0, [(0.03d0,1d0)], -1)

   call mixed('close', [(0.0001d0,1d0),(-0.002d0,1.0002d0)], 0.96d0, 1.04d0, 2)
   call mixed('crowded', [(cmplx((-1)**j*0.002d0,j+0.1d0,dp), j=1,11)], 0.5d0, 11.5d0, 11)
   call mixed('seam', [(cmplx(0.03d0,j,dp), j=2,8)], 0.5d0, 9.5d0, -1)
   call mixed('repeated', [(0.04d0,1d0),(0.04d0,1d0)], 0.7d0, 1.4d0, -1)
   call mixed('tied frequency', [(0.03d0,1d0),(0.02d0,1d0)], 0.8d0, 1.2d0, -1)

contains

   subroutine mixed(label, z, lo, hi, expected)
      character(*), intent(in) :: label
      complex(dp), intent(in) :: z(:)
      real(dp), intent(in) :: lo, hi
      integer, intent(in) :: expected
      integer :: i, k, n
      real(dp), allocatable :: a(:,:), b(:,:), r(:,:), u(:)

      ! Right multiplication changes the eigenvectors but preserves the finite roots.
      ! Use a Householder reflection and a change of units to exercise slot scaling.
      n = 2*size(z) + 2
      allocate(a(n,n), b(n,n), r(n,n), u(n))
      u = [(real(i,dp),i=1,n)]
      u = u/norm2(u)
      do i = 1, n
         r(:,i) = -2*u(i)*u
         r(i,i) = r(i,i) + 1d0
         if (mod(i,2) == 0) r(:,i) = r(:,i)*1d5
      end do
      a = r
      b = r
      b(n-1:n,:) = 0d0
      do k = 1, size(z)
         i = 2*k - 1
         a(i,:) = unit*(real(z(k),dp)*r(i,:) - aimag(z(k))*r(i+1,:))
         a(i+1,:) = unit*(aimag(z(k))*r(i,:) + real(z(k),dp)*r(i+1,:))
      end do
      call check(label, a, b, 2, n-1, n-1, lo, hi, z, expected)
   end subroutine mixed


   subroutine check(label, a, b, nv, kl, ku, lo, hi, z, expected, velocity_slot)
      character(*), intent(in) :: label
      real(dp), intent(in) :: a(:,:), b(:,:), lo, hi
      complex(dp), intent(in) :: z(:)
      integer, intent(in) :: nv, kl, ku, expected
      integer, optional, intent(in) :: velocity_slot
      type(contour_mode), allocatable :: modes(:)
      integer :: count, factors, ierr, k
      real(dp) :: error, residual, weight(size(a,1))
      complex(dp) :: defect(size(a,1))

      ! A negative expected count requires rejection without partial results.
      call solve_star_LNA_contour(a,b,nv,kl,ku,lo,hi,-5d0,100d0,1d-8,modes,count,factors,ierr, &
                                  velocity_slot, label == 'peak kick')
      write(*,'(a18,3i8)',advance='no') label, ierr, count, factors
      if (expected < 0) then
         if (ierr == 0 .or. count /= 0) error stop 'unsafe acceptance'
         write(*,'(a)') '   rejected'
         return
      end if
      if (ierr /= 0 .or. count /= expected) error stop 'wrong count'
      if (present(velocity_slot)) then
         if (modes(1)%velocity_ok .neqv. (label == 'surface kick' .or. label == 'peak kick')) error stop 'wrong velocity flag'
      end if
      if (label == 'fixed surface' .or. label == 'peak kick') then
         if (any(modes(1)%x(:2) /= 0d0) .or. abs(modes(1)%x(3)) == 0d0) error stop 'bad fixed surface'
      end if
      error = 0d0
      residual = 0d0
      do k = 1, count
         associate (s => modes(k)%sigma, x => modes(k)%x)
            error = max(error,abs(s/unit-z(k))/abs(z(k)))
            weight = matmul(abs(a)+abs(s)*abs(b),abs(x))
            defect = matmul(a,x) - s*matmul(b,x)
            if (.not. all(ieee_is_finite(abs(defect))) .or. maxval(weight) <= 0d0) error stop 'bad vector'
            if (any(weight == 0d0 .and. abs(defect) /= 0d0)) error stop 'zero row scale'
            residual = max(residual,maxval(abs(defect)/max(weight,tiny(1d0))))
         end associate
      end do
      write(*,'(2es14.5)') error, residual
      if (error >= 1d-8 .or. residual >= 1d-8) error stop 'root or vector mismatch'
   end subroutine check

end program test_contour
