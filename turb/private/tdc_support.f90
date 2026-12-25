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

module tdc_support

use const_def, only: dp, pi, sqrt_2_div_3, boltz_sigma
use num_lib
use utils_lib
! At a simple root, dY/dx = -(dQ/dx)/(dQ/dY) requires only first partials.
! TDC no longer carries mixed derivatives. See auto_diff/config/tdc.config.
use auto_diff, tdc_real => auto_diff_real_tdc

implicit none

private
public :: convert
public :: unconvert
public :: tdc_info, tdc_coefficients
public :: eval_Af
public :: eval_xis
public :: compute_Q, compute_Q_with_coeffs

   real(dp), parameter, public :: x_ALFAS = (1.d0/2.d0)*sqrt_2_div_3

   !> Stores the information which is required to evaluate TDC-related quantities and which
   !! do not depend on Y.
   !!
   !! @param report Write debug output if true, not if false.
   !! @param mixing_length_alpha Effective mixing length parameter Lambda/Hp
   !! @param Lambda Mixing length
   !! @param TDC_alpha_D TDC turbulent damping parameter
   !! @param TDC_alpha_R TDC radiative damping parameter
   !! @param TDC_alpha_Pt TDC coefficient on P_turb*dV/dt. Physically should probably be 1.
   !! @param dt Time-step
   !! @param c0 A proportionality factor for the convective luminosity
   !! @param L luminosity
   !! @param L0 L0 = (Lrad / grad_rad) is the luminosity radiation would carry if dlnT/dlnP = 1.
   !! @param A0 Initial convection speed
   !! @param T Temperature
   !! @param rho Density (g/cm^3)
   !! @param dV 1/rho_face - 1/rho_start_face (change in specific volume at the face)
   !! @param Cp Heat capacity
   !! @param kap Opacity
   !! @param Hp Pressure scale height
   !! @param gradL gradL is the neutrally buoyant dlnT/dlnP (= grad_ad + grad_mu),
   !! @param grada grada is the adiabatic dlnT/dlnP,
   !! @param Gamma Gamma is the MLT Gamma efficiency parameter, which we evaluate in steady state from MLT.
   type tdc_info
      logical :: report, include_mlt_corr_to_TDC, use_TDC_enthalpy_flux_limiter
      logical :: use_time_averaged_convective_flux = .false.
      real(dp) :: max_flux_amplitude = huge(1d0)
      real(dp) :: TDC_alpha_C, TDC_alpha_S, TDC_alpha_D, TDC_alpha_R, TDC_alpha_Pt, dt, e
      type(auto_diff_real_star_order1) :: A0, c0, L, L0, gradL, grada
      type(auto_diff_real_star_order1) :: mixing_length_alpha, Lambda, T, rho, dV, Cp, kap, Hp, Gamma, Eq_div_w, P, h
   end type tdc_info

   ! Terms in Q and the velocity equation that are independent of the trial Y.
   type tdc_coefficients
      type(auto_diff_real_star_order1) :: Q0, S0, xi1, xi2
   end type tdc_coefficients

contains

   !> Convert a stellar variable to auto_diff_real_tdc,
   !! setting the partial derivative with respect to Y to zero. This 'upgrades' variables storing
   !! stellar structure to a form the TDC solver can use.
   !!
   !! @param K_in, input, an auto_diff_real_star_order1 variable
   !! @param K, output, an auto_diff_real_tdc variable.
   type(tdc_real) function convert(K_in) result(K)
      type(auto_diff_real_star_order1), intent(in) :: K_in
      K%val = K_in%val
      K%d1Array(1:SIZE(K_in%d1Array)) = K_in%d1Array
      K%d1val1 = 0d0
   end function convert

   !> Convert the TDC result to auto_diff_real_star_order1,
   !! dropping the partial derivative with respect to Y once the TDC solver is done.
   !! This allows the output of the TDC solver to be passed back to the star solver.
   !!
   !! @param K_in, input, an auto_diff_real_tdc variable
   !! @param K, output, an auto_diff_real_star_order1 variable.
   type(auto_diff_real_star_order1) function unconvert(K_in) result(K)
      type(tdc_real), intent(in) :: K_in
      K%val = K_in%val
      K%d1Array = K_in%d1Array(1:SIZE(K%d1Array))
   end function unconvert

   !> Calculates the coefficients of the TDC velocity equation.
   !! The velocity equation is
   !!
   !! 2 dw/dt = xi0 + w * xi1 + w**2 * xi2 - Lambda
   !!
   !! where Lambda (currently set to zero) captures coupling between cells.
   !!
   !! The coefficients xi0/1/2 are given by
   !!
   !! xi0 = (epsilon_q + S * Y) / w
   !! xi1 = (-D_r + p_turb dV/dt) / w^2    [here V = 1/rho is the volume]
   !! xi2 = -D / w^3
   !!
   !! Note that these terms are evaluated on faces, because the convection speed
   !! is evaluated on faces. As a result all the inputs must either natively
   !! live on faces or be interpolated to faces.
   !!
   !! Only the buoyancy term varies with Y. Form its coefficient and the
   !! remaining terms once per face, after checking Lambda and dt.
   subroutine eval_xis(info, coeffs)
      type(tdc_info), intent(in) :: info
      type(tdc_coefficients), intent(out) :: coeffs
      type(auto_diff_real_star_order1) :: D0, DR0, gammar_div_alfa, Pt0, dVdt
      real(dp), parameter :: x_CEDE  = (8.d0/3.d0)*sqrt_2_div_3
      real(dp), parameter :: x_ALFAP = 2.d0/3.d0
      real(dp), parameter :: x_GAMMAR = 2.d0*sqrt(3.d0)

      coeffs%Q0 = info%L - info%L0*info%gradL
      coeffs%S0 = info%TDC_alpha_S*x_ALFAS*info%mixing_length_alpha*info%Cp*info%T/info%Hp*info%grada

      D0 = info%TDC_alpha_D*x_CEDE/info%Lambda
      gammar_div_alfa = info%TDC_alpha_R*x_GAMMAR/info%Lambda
      DR0 = 4d0*boltz_sigma*pow2(gammar_div_alfa)*pow3(info%T)/(pow2(info%rho)*info%Cp*info%kap)
      Pt0 = info%TDC_alpha_Pt*x_ALFAP*info%rho
      dVdt = info%dV/info%dt

      coeffs%xi1 = -(DR0 + Pt0*dVdt)
      coeffs%xi2 = -D0
   end subroutine eval_xis

   ! Evaluate Q at a specified Y without first calling get_TDC_solution.
   subroutine compute_Q(info, Y, Q, Af, flux_amplitude)
      type(tdc_info), intent(in) :: info
      type(tdc_real), intent(in) :: Y
      type(tdc_real), intent(out) :: Q, Af
      type(tdc_real), intent(out), optional :: flux_amplitude
      type(tdc_coefficients) :: coeffs

      call eval_xis(info, coeffs)
      call compute_Q_with_coeffs(info, coeffs, Y, Q, Af, flux_amplitude)
   end subroutine compute_Q

   include 'tdc_equations.inc'
end module tdc_support


module tdc_search

use const_def, only: dp, pi, sqrt_2_div_3
use utils_lib
use auto_diff, tdc_real => auto_diff_real_1var_order1
use tdc_support, only: tdc_info, tdc_coefficients, x_ALFAS

implicit none

private
public :: set_Y, Q_bisection_search, negative_Y_brackets, compute_Q_with_coeffs

contains

   ! The stellar structure is fixed while searching in Z = ln|Y|.
   function convert(x) result(y)
      type(auto_diff_real_star_order1), intent(in) :: x
      type(tdc_real) :: y
      y = x%val
   end function convert

   include 'tdc_equations.inc'

   !> Y = +- exp(Z)
   !! If Y > 0, Y = exp(Z)
   !! If Y < 0, Y = -exp(Z)
   !!
   !! @param Y_is_positive True if Y > 0, False otherwise.
   !! @param Z log|Y|
   !! @param Y (output)
   type(tdc_real) function set_Y(Y_is_positive, Z) result(Y)
      logical, intent(in) :: Y_is_positive
      type(tdc_real), intent(in) :: Z
      if (Y_is_positive) then
         Y = exp(Z)
      else
         Y = -exp(Z)
      end if
   end function set_Y

   !> This routine performs a bisection search for Q=0 over a domain in Z for which Q is monotone.
   !! Monotonicity is assumed, not verified! This means failures can occur if monotonicity fails.
   !! The search continues until the domain is narrowed to less than a width of bracket_tolerance,
   !! or until more than max_iter iterations have been taken. Because this is just used to get us in
   !! the right ballpark, bracket_tolerance is set quite wide, to 1.
   !!
   !! There is a check at the start to verify that Q takes on opposite signs on either end of the
   !! domain. This is allows us to bail early if there is no root in the domain.
   !!
   !! @param info tdc_info type storing various quantities that are independent of Y.
   !! @param coeffs Coefficients evaluated once for this face solve.
   !! @param Y_is_positive True if Y > 0, False otherwise.
   !! @param lower_bound_Z Lower bound on Z. Note that this is an input *and* an output.
   !! @param upper_bound_Z Upper bound on Z. Note that this is an input *and* an output.
   !! @param Z Output: the midpoint of the final bounds.
   !! @param ierr 0 if everything worked, 1 if the domain does not contain a root.
   subroutine Q_bisection_search(info, coeffs, Y_is_positive, lower_bound_Z, upper_bound_Z, Z, ierr)
      ! Inputs
      type(tdc_info), intent(in) :: info
      type(tdc_coefficients), intent(in) :: coeffs
      logical, intent(in) :: Y_is_positive

      ! Outputs
      type(tdc_real), intent(inout) :: lower_bound_Z, upper_bound_Z
      type(tdc_real), intent(out) :: Z
      integer, intent(out) :: ierr

      ! Parameters
      real(dp), parameter :: bracket_tolerance = 1d0
      integer, parameter :: max_iter = 30

      ! Intermediates
      type(tdc_real) :: Y, Af, Q, Q_ub, Q_lb
      integer :: iter

      ierr = 0

      Y = set_Y(Y_is_positive, lower_bound_Z)
      call compute_Q_with_coeffs(info, coeffs, Y, Q_lb, Af)

      Y = set_Y(Y_is_positive, upper_bound_Z)
      call compute_Q_with_coeffs(info, coeffs, Y, Q_ub, Af)

      ! Check to make sure that the lower and upper bounds on Z actually bracket
      ! a solution to Q(Y(Z)) = 0.
      if (Q_lb * Q_ub > 0d0) then
         if (info%report) then
            write(*,*) 'Q bisection error. Initial Z window does not bracket a solution.'
            write(*,*) 'Q(Lower Z)',Q_lb%val
            write(*,*) 'Q(Upper Z)',Q_ub%val
            write(*,*) 'tolerance', bracket_tolerance
            write(*,*) 'Y', Y%val
            write(*,*) 'dYdZ', Y%d1val1
            write(*,*) 'exp(Z)', exp(Z%val)
            write(*,*) 'Z', Z%val
            write(*,*) 'A0', info%A0%val
            write(*,*) 'c0', info%c0%val
            write(*,*) 'L', info%L%val
            write(*,*) 'L0', info%L0%val
            write(*,*) 'grada', info%grada%val
            write(*,*) 'gradL', info%gradL%val
            write(*,'(A)')
         end if
         ierr = 1
         return
      end if

      do iter=1,max_iter
         Z = (upper_bound_Z + lower_bound_Z) / 2d0
         Y = set_Y(Y_is_positive, Z)

         call compute_Q_with_coeffs(info, coeffs, Y, Q, Af)

         if (Q == 0d0) return
         if (Q > 0d0 .and. Q_ub > 0d0) then
            upper_bound_Z = Z
            Q_ub = Q
         else if (Q > 0d0 .and. Q_lb > 0d0) then
            lower_bound_Z = Z
            Q_lb = Q
         else if (Q < 0d0 .and. Q_ub < 0d0) then
            upper_bound_Z = Z
            Q_ub = Q
         else if (Q < 0d0 .and. Q_lb < 0d0) then
            lower_bound_Z = Z
            Q_lb = Q
         end if

         if (upper_bound_Z - lower_bound_Z < bracket_tolerance) then
            Z = (upper_bound_Z + lower_bound_Z) / 2d0
            return
         end if
      end do

   end subroutine Q_bisection_search

   !> Bracket the roots of Q for Y < 0, in order of increasing Z = ln(-Y).
   !! Q can increase, decrease, then increase again. Branch i spans Z(i-1) to Z(i).
   !! If search_order(1) is zero the solution is radY and we don't need to do a search.
   !!
   !! @param info tdc_info type storing various quantities that are independent of Y.
   !! @param coeffs Coefficients evaluated once for this face solve.
   !! @param radY Superadiabaticity if radiation carries the entire luminosity.
   !! @param Y_structure Superadiabaticity required by the stellar temperature equation, if available.
   !! @param have_structure_constraint False disables structural root selection. Defaults to present(Y_structure).
   !! @param Z On entry Z(0) and Z(3) bound the search. On return Z bounds the requested intervals.
   !! @param search_order Branches to search in order. Only the instantaneous flux can
   !!                     retry the other active branch. Zero indicates no further search.
   subroutine negative_Y_brackets(info, coeffs, radY, Y_structure, have_structure_constraint, Z, search_order)
      ! Inputs
      type(tdc_info), intent(in) :: info
      type(tdc_coefficients), intent(in) :: coeffs
      type(tdc_real), intent(in) :: radY
      real(dp), intent(in), optional :: Y_structure
      logical, intent(in), optional :: have_structure_constraint

      ! Outputs
      type(tdc_real), intent(inout) :: Z(0:3)
      integer, intent(out) :: search_order(2)

      ! Parameters
      integer, parameter :: max_iter = 60

      ! Intermediates
      type(tdc_real) :: Y, Q, Af, A_flux
      real(dp) :: lower_bound_Z, upper_bound_Z, Zmid, Q_lb, dQdZ_lb, dQdZ_ub, bracket_tolerance
      logical :: radiative_root, have_structure
      integer :: iter

      ! For the instantaneous flux A_flux = Af, the amplitude at the end of the step.
      ! For the averaged flux A_flux = min(mean(A), max_flux_amplitude).
      ! For Y < 0 we have Y_env = Y, so the luminosity equation becomes
      !
      !    Q = L0*(radY - Y) + c0*(-Y)*A_flux = 0.
      !
      ! As we make Y more negative, the first term increases. Buoyancy brakes the
      ! turbulent motions, so A_flux can decrease fast enough for Q to turn over.
      ! We first check whether we can write down the solution or use the whole interval.
      search_order = 0
      if (info%use_time_averaged_convective_flux .and. info%Eq_div_w <= 0d0) then
         ! Without shear, turbulence cannot start from rest at negative Y.
         if (info%A0 == 0d0) return
         ! With buoyancy and damping alone, (-Y)*mean(A) can increase or stay
         ! constant as we increase -Y. The radiative term increases, so Q has just one root.
         if (info%TDC_alpha_Pt*info%dV >= 0d0) then
            Z(1) = Z(3)
            search_order(1) = 1
            return
         end if
      end if

      ! Shear can drive turbulence even when the starting amplitude is zero.
      ! A radiative shortcut requires zero flux amplitude at that root.
      call compute_Q_with_coeffs(info, coeffs, radY, Q, Af, A_flux)
      radiative_root = A_flux == 0d0
      have_structure = present(Y_structure)
      if (present(have_structure_constraint)) have_structure = have_structure .and. have_structure_constraint
      if (have_structure) have_structure = .not. is_bad(Y_structure) .and. Y_structure < 0d0
      if (radiative_root) then
         if (info%use_time_averaged_convective_flux) then
            if (.not. have_structure) return
         else if (info%A0 < 1d-10) then
            ! For numerical reasons we impose a cutoff of 1d-10 cm/s. For much smaller
            ! starting amplitudes the point where Af reaches zero can lie below Z(0).
            return
         end if
         if (have_structure) then
            ! A radiative root can coexist with a root with nonzero convective flux.
            ! Check which applies at the gradient required by the temperature equation.
            Y = Y_structure
            call compute_Q_with_coeffs(info, coeffs, Y, Q, Af, A_flux)
            if (A_flux == 0d0) return
         end if
      else if (info%use_time_averaged_convective_flux .and. radY < 0d0) then
         ! At a root L0*(Y - radY) = c0*(-Y)*A_flux >= 0, so radY <= Y < 0.
         ! Check the sign of Q after converting back from Z before narrowing the bracket.
         upper_bound_Z = log(-radY%val)
         if (upper_bound_Z > Z(0)%val .and. upper_bound_Z < Z(3)%val) then
            call eval_Q(upper_bound_Z)
            if (Q > 0d0) Z(3) = upper_bound_Z
         end if
      end if

      ! First consider the instantaneous flux, for which A_flux = Af.
      ! We divide the possible functions Af(Z) into three classes:
      ! 1. Af(lower_bound_Z) == 0. In this case Af is zero over the whole interval, because d(Af)/dZ <= 0.
      !    This means that the instantaneous convective flux is zero, so we just return the radiative answer.
      ! 2. Af(upper_bound_Z) > 0. In this case Af is non-zero over the whole interval, so there is no discontinuity
      !    in dQ/dZ, and we can proceed to bisect to search for a root in dQ/dZ.
      ! 3. Af(upper_bound_Z) == 0 and Af(lower_bound_Z) > 0. In this case Af hits zero somewhere in our
      !    search interval and then sticks there for the rest of the interval. This requires more care to handle,
      !    as it produces a discontinuity in dQ/dZ.
      !
      ! We identify and handle these three cases below.
      ! In cases 2 and 3 our goal is to find how far we can go from Z(0) towards Z(3)
      ! while dQ/dZ is continuous. In case 2 we can go all the way to Z(3).
      ! In case 3 we stop just before Af first reaches zero.
      !
      ! At negative Y the final speed can vanish while the mean is still positive.
      ! For example, at fixed Y suppose A(t) = max(0, 1 - 2*t) for 0 <= t <= 1.
      ! A reaches zero halfway through the step, so Af = 0 but the area under A(t)
      ! is (1/2)*(1/2)*1 = 1/4. Averaging over the whole step gives mean(A) = 1/4.
      ! Heat transport in the first half still contributes to Q. Thus we may need
      ! to search beyond Af = 0. While the mean is capped, A_flux is constant.
      ! We therefore split the interval at the later of extinction and release of the cap.
      bracket_tolerance = 1d-4
      if (info%use_time_averaged_convective_flux) bracket_tolerance = 1d-12
      lower_bound_Z = Z(0)%val
      upper_bound_Z = Z(3)%val
      call eval_Q(lower_bound_Z)
      if (A_flux == 0d0) return  ! Means we're in case 1. Return the radiative Y.
      Q_lb = Q%val
      dQdZ_lb = Q%d1val1
      ! If Af is already zero and the mean is below the cap, the split is at Z(0).
      if (Af == 0d0 .and. A_flux < info%max_flux_amplitude) upper_bound_Z = lower_bound_Z
      if (upper_bound_Z > lower_bound_Z) call eval_Q(upper_bound_Z)
      dQdZ_ub = Q%d1val1
      if (Af > 0d0 .or. A_flux >= info%max_flux_amplitude) then
         ! In case 2, Af > 0 on the whole interval. We also use the whole
         ! interval if the mean is still capped at Z(3).
         lower_bound_Z = upper_bound_Z
         dQdZ_lb = dQdZ_ub
      end if

      ! Af(Y) is monotonic in Y for negative Y by construction.
      ! In case 3 with the instantaneous flux we now identify the point where Af(Y) = 0.
      ! Once we find that, we return a Y that is just slightly less negative so that Af > 0.
      ! Y < 0 so increasing Y means decreasing Z.
      ! d(Af)/dY > 0 so d(Af)/dZ < 0.
      ! When bisecting for the mean, either Af > 0 or the cap still applies at
      ! lower_bound_Z. At upper_bound_Z, Af = 0 and the mean is below the cap.
      do iter = 1, max_iter
         Zmid = (lower_bound_Z + upper_bound_Z)/2d0
         if (Zmid == lower_bound_Z .or. Zmid == upper_bound_Z) exit
         if (upper_bound_Z - lower_bound_Z < bracket_tolerance) then
            if (info%use_time_averaged_convective_flux) exit
            ! At extinction Q = L0*(radY - Y). This is nonpositive if radY is a root
            ! and positive if Af(radY) > 0. If Q_lb has the opposite sign there is
            ! still a root between lower_bound_Z and extinction, however close they are.
            if (radiative_root .and. Q_lb <= 0d0) exit
            if (.not. radiative_root .and. Q_lb >= 0d0) exit
         end if
         call eval_Q(Zmid)
         if (Af > 0d0 .or. A_flux >= info%max_flux_amplitude) then
            lower_bound_Z = Zmid
            Q_lb = Q%val
            dQdZ_lb = Q%d1val1
         else
            upper_bound_Z = Zmid
            dQdZ_ub = Q%d1val1
         end if
      end do

      ! In case 3 with the instantaneous flux, dQ/dZ = -L0*Y > 0 beyond extinction.
      ! We return the lower bound because this is guaranteed to have Af > 0 (just barely).
      ! This is important for our later bisection of dQ/dZ, because we want to know
      ! whether d(Af)/dZ < 0 makes dQ/dZ negative just before extinction.
      !
      ! Q initially increases with Z. If it is decreasing at lower_bound_Z,
      ! bisect to find the maximum. Otherwise the first interval extends to the split.
      Z(1) = lower_bound_Z
      Z(2) = lower_bound_Z
      if (dQdZ_lb < 0d0) Z(1) = dQdZ_bisection_search(Z(0)%val, lower_bound_Z, maximum=.true.)

      ! At a converged stellar state, Y must also match the temperature equation.
      ! Since Y = -exp(Z), the first interval is on the less negative side of
      ! Y = -exp(Z(1)). A more negative Y_structure can select a different root.
      call eval_Q(Z(1)%val)
      if (Q < 0d0) then
         ! Q is still negative at the end of the first interval. It cannot
         ! reach zero while decreasing. Only the last branch can have a root.
         if (radiative_root) return
         search_order(1) = 3
      else
         ! Without a structural constraint prefer the first root, closest to Y = 0.
         search_order(1) = 1
         ! Keep the other active interval in case the instantaneous search fails.
         if (.not. info%use_time_averaged_convective_flux .and. Z(1) < Z(2)) search_order(2) = 2
         if (.not. have_structure) return
         if (Y_structure >= Y%val) return
      end if

      ! With the mean speed the third branch beyond Z(2) can also carry heat.
      ! Only locate the minimum if we need one of the two remaining intervals.
      ! Beyond extinction and release of the cap, (-Y)**2*dQ/d(-Y) increases.
      ! This is (-Y)*dQ/dZ, so if dQ/dZ is negative here it can change sign only once.
      if (info%use_time_averaged_convective_flux .and. dQdZ_ub < 0d0 .and. upper_bound_Z < Z(3)%val) &
         Z(2) = dQdZ_bisection_search(upper_bound_Z, Z(3)%val, maximum=.false.)
      ! If there is no decreasing branch, Z(1) and Z(2) coincide.
      if (search_order(1) == 3 .or. Z(1) == Z(2)) return

      ! Q decreases from Z(1) to Z(2). If the minimum is positive, only the first branch has a root.
      call eval_Q(Z(2)%val)
      if (Q > 0d0) return
      ! Otherwise the second interval contains a root. For Y_structure < -exp(Z(2))
      ! we prefer the third root unless it is radiative. In that case we already
      ! checked that A_flux(Y_structure) > 0, so we want the second root.
      if (Y_structure < Y%val .and. .not. radiative_root) then
         search_order = [3, 0]
      else if (info%use_time_averaged_convective_flux) then
         search_order(1) = 2
      else
         search_order = [2, 1]
      end if

      contains

      ! dY/dZ = Y. The sign of dQ/dZ distinguishes the rising and falling branches.
      subroutine eval_Q(logY)
         real(dp), intent(in) :: logY
         Y = -exp(logY)
         Y%d1val1 = Y%val
         call compute_Q_with_coeffs(info, coeffs, Y, Q, Af, A_flux)
      end subroutine eval_Q

      !> This routine performs a bisection search for dQ/dZ=0 with Y < 0.
      !! At a maximum of Q the slope changes from positive to negative.
      !! At a minimum the signs are reversed.
      !! The search continues until the domain is narrowed to less than a width of
      !! bracket_tolerance, or until max_iter iterations have been taken.
      real(dp) function dQdZ_bisection_search(lower_bound_Z_in, upper_bound_Z_in, maximum) result(root)
         real(dp), intent(in) :: lower_bound_Z_in, upper_bound_Z_in
         logical, intent(in) :: maximum
         real(dp) :: Zlb, Zub
         integer :: i

         Zlb = lower_bound_Z_in
         Zub = upper_bound_Z_in
         do i = 1, max_iter
            root = (Zlb + Zub)/2d0
            call eval_Q(root)
            if (info%report) write(*,*) 'Bisecting dQdZ. Z, dQdZ, Z_lb, Z_ub', root, Q%d1val1, Zlb, Zub
            if (Q%d1val1 == 0d0) return
            if ((Q%d1val1 > 0d0) .eqv. maximum) then
               Zlb = root
            else
               Zub = root
            end if
            if (Zub - Zlb < bracket_tolerance) exit
         end do
         root = (Zlb + Zub)/2d0
      end function dQdZ_bisection_search
   end subroutine negative_Y_brackets

end module tdc_search
