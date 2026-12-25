! ***********************************************************************
!
!   Copyright (C) 2010-2021  The MESA Team
!
!   This program is free software: you can redistribute it and/or modify
!   it under the terms of the GNU Lesser General Public License
!   as published by the Free Software Foundation,
!   either version 3 of the License, or (at your option) any later version.
!
!   This program is distributed in the hope that it will be useful,
!   but WITHOUT ANY WARRANTY; without even the implied warranty of
!   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
!   See the GNU Lesser General Public License for more details.
!
!   You should have received a copy of the GNU Lesser General Public License
!   along with this program. If not, see <https://www.gnu.org/licenses/>.
!
! ***********************************************************************


module tdc

use const_def, only: dp, sqrt_2_div_3
use num_lib
use utils_lib
use auto_diff
use tdc_support, only: tdc_info, tdc_coefficients, eval_xis, compute_Q_with_coeffs, convert, unconvert
use tdc_search, only: set_Y, Q_bisection_search, negative_Y_brackets, compute_Q_trial => compute_Q_with_coeffs

implicit none

private
public :: get_TDC_solution

contains

   !> Computes the outputs of time-dependent convection theory following the model specified in
   !! Radek Smolec's thesis [https://users.camk.edu.pl/smolec/phd_smolec.pdf], which in turn
   !! follows the model of Kuhfuss 1986.
   !!
   !! Internally this solves the equation L = L_conv + L_rad.
   !!
   !! @param info tdc_info type storing various quantities that are independent of Y.
   !! @param scale The scale for computing residuals to the luminosity equation (erg/s).
   !! @param Zlb Lower bound on Z.
   !! @param Zub Upper bound on Z.
   !! @param conv_vel The convection speed (cm/s).
   !! @param Y_face The superadiabaticity (gradT - gradL, output).
   !! @param tdc_num_iters Number of iterations taken in the TDC solver.
   !! @param ierr Tracks errors (output).
   !! @param Y_face_guess Candidate superadiabaticity for the local solve. Non-positive values disable seeding.
   !! @param Y_structure Superadiabaticity required by the stellar temperature equation, if available.
   !! @param have_structure_constraint False disables structural root selection. Defaults to present(Y_structure).
   !! @param mlt_vc_eff Convective velocity in the luminosity equation (cm/s).
   subroutine get_TDC_solution(info, scale, Zlb, Zub, conv_vel, Y_face, tdc_num_iters, Y_face_guess, &
         ierr, Y_structure, have_structure_constraint, mlt_vc_eff)
      type(tdc_info), intent(in) :: info
      real(dp), intent(in) :: scale
      type(auto_diff_real_tdc), intent(in) :: Zlb, Zub
      type(auto_diff_real_star_order1),intent(out) :: conv_vel, Y_face
      integer, intent(out) :: tdc_num_iters, ierr
      real(dp), intent(in) :: Y_face_guess
      real(dp), intent(in), optional :: Y_structure
      logical, intent(in), optional :: have_structure_constraint
      type(auto_diff_real_star_order1), intent(out), optional :: mlt_vc_eff

      type(tdc_coefficients) :: coeffs
      logical :: Y_is_positive
      type(auto_diff_real_tdc) :: Af, A_flux, Y, Q
      type(auto_diff_real_1var_order1) :: Z(0:3), radY, Y_trial, Q_trial, Af_trial
      integer :: iter, branch, search_order(2)
      logical :: implicit_partials
      include 'formats'

      ierr = 0
      tdc_num_iters = 0
      if (info%Lambda <= 0d0 .or. info%dt <= 0d0) then
         call mesa_error(__FILE__,__LINE__,'bad call to TDC get_TDC_solution')
      end if

      ! Determine the sign of the solution.
      !
      ! If Q(Y=0) is positive then the luminosity is too great to be carried radiatively, so
      ! we'll necessarily have Y > 0.
      !
      ! If Q(Y=0) is negative then the luminosity can be carried by radiation alone, so we'll
      ! necessarily have Y < 0.
      call eval_xis(info, coeffs)
      Y_is_positive = coeffs%Q0 > 0d0
      Z(0) = Zlb%val
      Z(3) = Zub%val

      if (info%report) then
         open(unit=4,file='out.data')
         do iter=1,1000
            Y_trial = set_Y(Y_is_positive, Z(0) + (Z(3)-Z(0))*(iter-1)/1000)
            call compute_Q_trial(info, coeffs, Y_trial, Q_trial, Af_trial)
            write(4,*) Y_trial%val, Q_trial%val
         end do
         write(*,*) 'Wrote Q(Y) to out.data'
      end if

      ! Start down the chain of logic...
      implicit_partials = .true.
      if (coeffs%Q0 == 0d0) then
         ! Retain the flux response at Y = 0, including shear-driven turbulence.
         Y = 0d0
      else if (Y_is_positive) then
         ! If Y > 0 then Q(Y) is monotone and we can jump straight to the search.
         call bracket_plus_Newton_search(info, coeffs, scale, Y_is_positive, Z(0), Z(3), Y_trial, tdc_num_iters, &
            Y_face_guess, ierr)
         if (ierr /= 0) return
         Y = Y_trial%val
         if (info%report) write(*,*) 'Y is positive, Y=',Y%val
      else
         if (info%report) write(*,*) 'Y is negative.'
         ! If Y < 0 then Q(Y) is not guaranteed to be monotone, so we have to be more careful.
         ! One root we could have is the radiative solution (with A_flux==0), given by
         Y = convert(coeffs%Q0/info%L0)
         radY = Y%val

         ! As Z = ln(-Y) increases, Q can first increase, then decrease, then increase again.
         ! We divide the search into these monotone intervals, with interval i running
         ! from Z(i-1) to Z(i). When available, Y_structure tells us which to try first.
         ! We put that interval in search_order(1), or zero if we can use radY directly.
         call negative_Y_brackets(info, coeffs, radY, Y_structure, have_structure_constraint, Z, search_order)
         if (search_order(1) == 0) then
            ! For a direct instantaneous radiative solution keep d(Q0/L0),
            ! even if the turbulent velocity reaches zero exactly at the endpoint.
            implicit_partials = info%use_time_averaged_convective_flux
            if (info%report) write(*,*) 'A_flux(radY) == 0, Y=',Y%val
         else
            ! For the instantaneous flux, search_order(2) lets us try the other
            ! active branch if the first search fails. For the mean we search only once.
            do iter = 1, size(search_order)
               branch = search_order(iter)
               if (branch == 0) exit
               if (info%report) write(*,*) 'Searching from Y=',-exp(Z(branch-1)%val),'to Y=',-exp(Z(branch)%val)
               call bracket_plus_Newton_search(info, coeffs, scale, Y_is_positive, Z(branch-1), Z(branch), &
                  Y_trial, tdc_num_iters, 0d0, ierr)
               if (ierr == 0) exit
            end do
            if (ierr /= 0) return
            Y = Y_trial%val
            if (info%report) write(*,*) 'Y=',Y%val
         end if
      end if

      ! At a simple root of Q(Y,x) = 0, dY/dx = -Q_x/Q_Y. Evaluate the
      ! stellar partials once at fixed Y, then include the response of Y
      ! in both the final velocity and the velocity used for heat transport.
      ! This also gives the response when bisection landed exactly on the root.
      if (implicit_partials) then
         Y%d1Array = 0d0
         Y%d1val1 = 1d0
      end if
      call compute_Q_with_coeffs(info, coeffs, Y, Q, Af, A_flux)
      if (implicit_partials) then
         if (is_bad(Q%d1val1) .or. Q%d1val1 == 0d0) then
            ierr = 1
            return
         end if
         Y%d1Array = -Q%d1Array/Q%d1val1
         Af%d1Array = Af%d1Array + Af%d1val1*Y%d1Array
         A_flux%d1Array = A_flux%d1Array + A_flux%d1val1*Y%d1Array
      end if
      Y_face = unconvert(Y)
      conv_vel = sqrt_2_div_3*unconvert(Af)
      if (present(mlt_vc_eff)) mlt_vc_eff = sqrt_2_div_3*unconvert(A_flux)

   end subroutine get_TDC_solution


   !> Performs a bracket search for the solution to Q=0 over
   !! a domain in which Q is guaranteed to be monotone. Then
   !! refines the result with Newton iterations in Z = ln|Y|.
   !!
   !! @param info tdc_info type storing various quantities that are independent of Y.
   !! @param coeffs Coefficients evaluated once for this face solve.
   !! @param scale The scale for computing residuals to the luminosity equation (erg/s).
   !! @param Zlb Lower bound on Z.
   !! @param Zub Upper bound on Z.
   !! @param Y The superadiabaticity (gradT - gradL, output).
   !! @param tdc_num_iters Number of iterations taken in the TDC solver.
   !! @param ierr Tracks errors (output).
   !! @param Y_face_guess Candidate superadiabaticity for the local solve. Non-positive values disable seeding.
   subroutine bracket_plus_Newton_search(info, coeffs, scale, Y_is_positive, Zlb, Zub, Y, tdc_num_iters, &
         Y_face_guess, ierr)
      type(tdc_info), intent(in) :: info
      type(tdc_coefficients), intent(in) :: coeffs
      logical, intent(in) :: Y_is_positive
      real(dp), intent(in) :: scale
      type(auto_diff_real_1var_order1), intent(in) :: Zlb, Zub
      type(auto_diff_real_1var_order1), intent(out) :: Y
      integer, intent(out) :: tdc_num_iters
      integer, intent(out) :: ierr
      real(dp), intent(in) :: Y_face_guess

      type(auto_diff_real_1var_order1) :: Af, Z, Q, Qc, Z_new, correction, lower_bound_Z, upper_bound_Z
      real(dp) :: dQdZ
      integer :: iter, line_iter
      logical :: converged
      real(dp) :: residual_scale
      real(dp), parameter :: correction_tolerance = 1d-13
      real(dp), parameter :: residual_tolerance = 1d-8
      integer, parameter :: max_iter = 200
      integer, parameter :: max_line_search_iter = 5
      include 'formats'

      ierr = 0

      ! A remote luminosity peak must not loosen this face's closure tolerance.
      ! Include the local radiative luminosity at gradL for cancelling fluxes,
      ! and retain a tighter scale supplied by the caller, with an erg/s floor.
      residual_scale = max(1d0, min(scale, &
         max(abs(info%L%val), abs(info%L0%val*info%gradL%val))))

      ! We start by bisecting to find a narrow interval around the root.
      lower_bound_Z = Zlb
      upper_bound_Z = Zub

      call try_seeded_positive_Y_bracket(info, coeffs, Y_is_positive, Zlb, Zub, lower_bound_Z, upper_bound_Z, Y_face_guess)

      ! Perform bisection search.
      call Q_bisection_search(info, coeffs, Y_is_positive, lower_bound_Z, upper_bound_Z, Z, ierr)
      if (ierr /= 0) return

      ! Set up Z from bisection search
      Z%d1val1 = 1d0  ! Set derivative dZ/dZ=1 for Newton iterations.
      if (info%report) write(*,*) 'Z from bisection search', Z%val
      if (info%report) write(*,*) 'lower_bound_Z, upper_bound_Z',lower_bound_Z%val,upper_bound_Z%val

      ! Now we refine the solution with a Newton solve.
      ! Take at least one Newton step, even when the bisection midpoint
      ! satisfies the residual tolerance. This preserves the original iteration sequence.

      ! Initialize starting values for TDC Newton iterations.
      dQdz = 0d0
      converged = .false.
      Y = set_Y(Y_is_positive, Z)
      call compute_Q_trial(info, coeffs, Y, Q, Af)
      do iter = 1, max_iter
         if (is_bad(Q%val)) then
            ierr = 1
            exit
         end if

         if (abs(Q%val)/residual_scale <= residual_tolerance .and. iter > 1) then
            if (info%report) write(*,2) 'converged', iter, abs(Q%val)/residual_scale, residual_tolerance
            converged = .true.
            exit
         end if

         ! We use the fact that Q(Y) is monotonic to refine the bounds on Z.
         dQdZ = Q%d1val1
         if (Q > 0d0 .and. dQdZ < 0d0) then
            lower_bound_Z = Z
         else if (Q > 0d0 .and. dQdZ > 0d0) then
            upper_bound_Z = Z
         else if (Q < 0d0 .and. dQdZ < 0d0) then
            upper_bound_Z = Z
         else
            lower_bound_Z = Z
         end if

         if (is_bad(dQdZ) .or. abs(dQdZ) < 1d-99) then
            ierr = 1
            exit
         end if

         correction = -Q/dQdz

         ! Do a line search to avoid steps that are too big.
         do line_iter=1,max_line_search_iter

            if (abs(correction) < correction_tolerance .and. (iter > 1 .or. line_iter > 1)) then
               ! Can't get much more precision than this.
               converged = .true.
               exit
            end if

            Z_new = Z + correction

            ! If the correction pushes the solution out of bounds then we know
            ! that was a bad step. Bad steps are still in the same direction, they just
            ! go too far, so we replace that result with one that's halfway to the relevant bound.
            if (Z_new > upper_bound_Z) then
               Z_new = (Z + upper_bound_Z) / 2d0
            else if (Z_new < lower_bound_Z) then
               Z_new = (Z + lower_bound_Z) / 2d0
            end if

            ! The next Newton iteration uses both Q and dQ/dZ at Z_new.
            Z_new%d1val1 = 1d0  ! Ensures that dZ/dZ = 1.
            Y = set_Y(Y_is_positive,Z_new)
            call compute_Q_trial(info, coeffs, Y, Qc, Af)

            if (is_bad(Qc%val)) then
               correction = 0.5d0 * correction
            else if (abs(Qc) < abs(Q)) then
               exit
            else
               correction = 0.5d0 * correction
            end if
         end do

         if (info%report) write(*,3) 'i, li, Z_new, Z, low_bnd, upr_bnd, Q, dQdZ, corr', iter, line_iter, &
            Z_new%val, Z%val, lower_bound_Z%val, upper_bound_Z%val, Q%val, dQdZ, correction%val
         if (converged) exit
         Z = Z_new
         Q = Qc

      end do

      if (.not. converged) then
         ierr = 1
         if (info%report) then
         !$OMP critical (tdc_crit0)
            write(*,*) 'failed get_TDC_solution TDC_iter', &
               iter
            write(*,*) 'scale', scale
            write(*,*) 'local residual scale', residual_scale
            write(*,*) 'Q/local residual scale', Q%val/residual_scale
            write(*,*) 'tolerance', residual_tolerance
            write(*,*) 'dQdZ', dQdZ
            write(*,*) 'Y', Y%val
            write(*,*) 'dYdZ', Y%d1val1
            write(*,*) 'exp(Z)', exp(Z%val)
            write(*,*) 'Z', Z%val
            write(*,*) 'Af', Af%val
            write(*,*) 'A0', info%A0%val
            write(*,*) 'c0', info%c0%val
            write(*,*) 'L', info%L%val
            write(*,*) 'L0', info%L0%val
            write(*,*) 'grada', info%grada%val
            write(*,*) 'gradL', info%gradL%val
            write(*,'(A)')
         !$OMP end critical (tdc_crit0)
         end if
         return
      end if

      ! Unpack output
      tdc_num_iters = iter
   end subroutine bracket_plus_Newton_search


   subroutine try_seeded_positive_Y_bracket(info, coeffs, Y_is_positive, Zlb, Zub, lower_bound_Z, upper_bound_Z, Y_face_guess)
      type(tdc_info), intent(in) :: info
      type(tdc_coefficients), intent(in) :: coeffs
      logical, intent(in) :: Y_is_positive
      type(auto_diff_real_1var_order1), intent(in) :: Zlb, Zub
      type(auto_diff_real_1var_order1), intent(inout) :: lower_bound_Z, upper_bound_Z
      real(dp), intent(in) :: Y_face_guess

      type(auto_diff_real_1var_order1) :: Af, Q_lb, Q_ub, Y, Z_seed, Z_seed_lb, Z_seed_ub
      ! Try a local bracket within a factor exp(seed_bracket_half_width) of the seed.
      real(dp), parameter :: seed_bracket_half_width = 3d0

      if (.not. Y_is_positive) return
      if (is_bad(Y_face_guess) .or. Y_face_guess <= 0d0) return

      Z_seed = log(Y_face_guess)
      if (is_bad(Z_seed%val)) return
      if (Z_seed%val < Zlb%val .or. Z_seed%val > Zub%val) return

      Z_seed_lb = max(Zlb%val, Z_seed%val - seed_bracket_half_width)
      Z_seed_ub = min(Zub%val, Z_seed%val + seed_bracket_half_width)

      Y = set_Y(Y_is_positive, Z_seed_lb)
      call compute_Q_trial(info, coeffs, Y, Q_lb, Af)
      Y = set_Y(Y_is_positive, Z_seed_ub)
      call compute_Q_trial(info, coeffs, Y, Q_ub, Af)

      if (is_bad(Q_lb%val) .or. is_bad(Q_ub%val)) return
      if (Q_lb * Q_ub > 0d0) return

      lower_bound_Z = Z_seed_lb
      upper_bound_Z = Z_seed_ub
   end subroutine try_seeded_positive_Y_bracket

end module tdc
