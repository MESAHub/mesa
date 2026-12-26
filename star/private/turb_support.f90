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

module turb_support

use star_private_def
use const_def, only: dp, crad, ln10, pi4, no_mixing
use num_lib
use utils_lib
use auto_diff_support
use star_utils
use turb
use hydro_temperature, only: get_structure_temperature_gradient

implicit none

private
public :: get_gradT
public :: do1_mlt_eval
public :: Get_results
public :: get_min_TDC_L_scale
public :: get_TDC_dynamical_gradL

contains

   !> Selects the optional MLT closure in cells touched by mass adjustment.
   !!
   !! The starting turbulent energy is transported with the mass in either case.
   !! TDC_adjust_mass_fallback_to_mlt selects instantaneous MLT or time-dependent
   !! convection for the subsequent solve.
   !!
   !! @param s star pointer
   !! @param k face index
   !! @param fallback True if the cell should use MLT instead of TDC.
   logical function check_if_must_fall_back_to_MLT(s, k) result(fallback)
      type (star_info), pointer :: s
      integer, intent(in) :: k

      fallback = .false.
      if (s% TDC_adjust_mass_fallback_to_mlt .and. abs(s%mstar_dot) > 1d-99 .and. k < s% k_const_mass) then
         fallback = .true.
      end if
   end function check_if_must_fall_back_to_MLT


   real(dp) function get_min_TDC_L_scale(s) result(scale)
      type (star_info), pointer :: s

      if (s% solver_iter == 0) then
         scale = 1d-3*maxval(s% L(1:s% nz))
      else
         scale = 1d-3*maxval(s% L_start(1:s% nz))
      end if
   end function get_min_TDC_L_scale


   subroutine get_TDC_dynamical_gradL(s, k, gradL, tdc_gradL, ierr, mlt_vc_ad)
      type(star_info), pointer :: s
      integer, intent(in) :: k
      type(auto_diff_real_star_order1), intent(in) :: gradL
      type(auto_diff_real_star_order1), intent(out) :: tdc_gradL
      integer, intent(out) :: ierr
      type(auto_diff_real_star_order1), intent(in), optional :: mlt_vc_ad

      real(dp) :: dm_face
      type(auto_diff_real_star_order1) :: r_00, inv_R2, area, grav, P00, Pm1, &
         Ptrb00, Ptrbm1, delta_P_qhse, pressure_gradient_factor, conv_vel

      ierr = 0
      tdc_gradL = gradL
      if (k <= 1 .or. .not. (s% u_flag .or. s% v_flag)) return

      ! The RSP pressure-gradient factor is an instantaneous spatial quantity.
      r_00 = wrap_r_00(s, k)
      inv_R2 = 1d0/pow2(r_00)
      area = pi4*pow2(r_00)
      grav = -s% cgrav(k)*s% m_grav(k)*inv_R2
      if (s% rotation_flag .and. s% use_gravity_rotation_correction) &
         grav = grav*s% fp_rot(k)

      if (s% use_mass_corrections) then
         dm_face = 0.5d0*(s% dm(k)*s% mass_correction(k) + &
            s% dm(k - 1)*s% mass_correction(k - 1))
      else
         dm_face = 0.5d0*(s% dm(k) + s% dm(k - 1))
      end if

      P00 = wrap_Peos_00(s, k)
      Pm1 = wrap_Peos_m1(s, k)

      if (s% have_mlt_vc .and. s% okay_to_set_mlt_vc .and. &
            s% include_mlt_Pturb_in_thermodynamic_gradients .and. &
            s% mlt_Pturb_factor > 0d0) then
         conv_vel = get_mlt_vc_start(s,k)
         if (present(mlt_vc_ad)) conv_vel = mlt_vc_ad
         Ptrb00 = s% mlt_Pturb_factor*pow2(conv_vel)*wrap_d_00(s, k)/3d0
         Ptrbm1 = s% mlt_Pturb_factor*pow2(conv_vel)*wrap_d_m1(s, k)/3d0
         P00 = P00 + Ptrb00
         Pm1 = Pm1 + Ptrbm1
      end if

      delta_P_qhse = grav*dm_face/area
      if (delta_P_qhse% val == 0d0 .or. is_bad_num(delta_P_qhse% val)) return

      ! Convert the neutral gradient to the gravity-normalized TDC coordinate.
      pressure_gradient_factor = (Pm1 - P00)/delta_P_qhse
      if (is_bad_num(pressure_gradient_factor% val)) return
      tdc_gradL = pressure_gradient_factor*gradL
   end subroutine get_TDC_dynamical_gradL

   subroutine get_gradT(s, MLT_option, &  ! used to create models
         r, L, T, P, opacity, rho, chiRho, chiT, Cp, gradr, grada, scale_height, &
         iso, XH1, cgrav, m, gradL_composition_term, mixing_length_alpha, &
         mixing_type, gradT, Y_face, conv_vel, D, Gamma, ierr)
      type (star_info), pointer :: s
      character (len=*), intent(in) :: MLT_option
      real(dp), intent(in) :: &
         r, L, T, P, opacity, rho, chiRho, chiT, Cp, gradr, grada, scale_height, &
         XH1, cgrav, m, gradL_composition_term, mixing_length_alpha
      integer, intent(in) :: iso
      real(dp), intent(out) :: gradT, Y_face, conv_vel, D, Gamma
      integer, intent(out) :: mixing_type, ierr
      type(auto_diff_real_star_order1) :: &
         gradr_ad, grada_ad, scale_height_ad, gradT_ad, Y_face_ad, mlt_vc_ad, D_ad, &
         Gamma_ad, r_ad, L_ad, T_ad, P_ad, opacity_ad, rho_ad, dV_ad, chiRho_ad, chiT_ad, Cp_ad, energy_ad
      ierr = 0
      r_ad = r
      L_ad = L
      T_ad = T
      P_ad = P
      opacity_ad = opacity
      rho_ad = rho
      dV_ad = 0d0
      chiRho_ad = chiRho
      chiT_ad = chiT
      Cp_ad = Cp
      gradr_ad = gradr
      grada_ad = grada
      energy_ad = 0d0 ! correct to a value
      scale_height_ad = scale_height
      if (s% use_other_mlt_results) then
         call s% other_mlt_results(s% id, 0, MLT_option, &
            r_ad, L_ad, T_ad, P_ad, opacity_ad, rho_ad, dV_ad, chiRho_ad, &
            chiT_ad, Cp_ad, gradr_ad, grada_ad, scale_height_ad, &
            iso, XH1, cgrav, m, gradL_composition_term, mixing_length_alpha, &
            s% alpha_semiconvection, s% thermohaline_coeff, &
            mixing_type, gradT_ad, Y_face_ad, mlt_vc_ad, D_ad, Gamma_ad, energy_ad, ierr)
      else
         call Get_results(s, 0, MLT_option, &
            r_ad, L_ad, T_ad, P_ad, opacity_ad, rho_ad, dV_ad, chiRho_ad, &
            chiT_ad, Cp_ad, gradr_ad, grada_ad, scale_height_ad, &
            iso, XH1, cgrav, m, gradL_composition_term, mixing_length_alpha, &
            s% alpha_semiconvection, s% thermohaline_coeff, &
            mixing_type, gradT_ad, Y_face_ad, mlt_vc_ad, D_ad, Gamma_ad, energy_ad, ierr)
      end if
      gradT = gradT_ad%val
      Y_face = Y_face_ad%val
      conv_vel = mlt_vc_ad%val
      D = D_ad%val
      Gamma = Gamma_ad%val
   end subroutine get_gradT


   subroutine do1_mlt_eval( &
         s, k, MLT_option, gradL_composition_term, &
         T_in, P_in, energy_in, opacity_in, rho_in, chiRho_in, chiT_in, Cp_in, &
         gradr_in, grada, scale_height, mixing_length_alpha, &
         mixing_type, gradT, Y_face, mlt_vc, D, Gamma, mixing_length, ierr, min_TDC_L_scale)
      use chem_def, only: ih1
      use const_def, only: convective_mixing
      use starspots, only: starspot_tweak_gradr
      type (star_info), pointer :: s
      integer, intent(in) :: k
      character (len=*), intent(in) :: MLT_option
      type(auto_diff_real_star_order1), intent(in) :: &
         T_in, P_in, energy_in, opacity_in, rho_in, chiRho_in, chiT_in, Cp_in, &
         gradr_in, grada, scale_height
      real(dp), intent(in) :: gradL_composition_term, mixing_length_alpha
      real(dp), intent(in), optional :: min_TDC_L_scale
      integer, intent(out) :: mixing_type
      type(auto_diff_real_star_order1), intent(out) :: &
         gradT, Y_face, mlt_vc, D, Gamma, mixing_length
      integer, intent(out) :: ierr

      real(dp) :: cgrav, m, XH1, P_theta, L_theta, rho_start
      integer :: iso
      type(auto_diff_real_star_order1) :: gradr, r, L, T, P, opacity, rho, dV, &
         chiRho, chiT, Cp, energy, conv_vel
      include 'formats'
      ierr = 0


      P = P_in ! if u_flag, should this be P_face_ad? (time centered in riemann)
      if (s% include_mlt_in_velocity_time_centering) then
          ! could be cleaner with a wrapper for time_centered P and L
          if (s% using_velocity_time_centering .and. &
            s% include_P_in_velocity_time_centering .and. &
            s% lnT(k)/ln10 <= s% max_logT_for_include_P_and_L_in_velocity_time_centering) then
             P_theta = s% P_theta_for_velocity_time_centering
          else
             P_theta = 1d0
          end if
          ! consder building a wrapper : wrap_opt_time_center_L_00(s,k)
          if (s% using_velocity_time_centering .and. &
            s% include_L_in_velocity_time_centering .and. &
            s% lnT(k)/ln10 <= s% max_logT_for_include_P_and_L_in_velocity_time_centering) then
             L_theta = s% L_theta_for_velocity_time_centering
          else
             L_theta = 1d0
          end if
          L = L_theta*wrap_L_00(s, k) + (1d0 - L_theta)*s% L_start(k)
          if (s% use_face_reconstruction) then
             P = P_theta*P + (1d0-P_theta)*s% reconstructed_P_face_start(k)
          else
             P = P_theta*P + (1d0-P_theta)*s% Peos_face_start(k)
          end if
          r = wrap_opt_time_center_r_00(s,k)
      else
          L = wrap_L_00(s,k)
          r = wrap_r_00(s,k)
      end if
      gradr = gradr_in
      cgrav = s% cgrav(k)
      m = s% m_grav(k)
      T = T_in
      opacity = opacity_in
      rho = rho_in
      rho_start = get_rho_start_face(s,k)
      dV = 1d0/rho - 1d0/rho_start ! rho_start is fixed during the Newton solve.
      chiRho = chiRho_in
      chiT = chiT_in
      Cp = Cp_in
      energy = energy_in
      iso = s% dominant_iso_for_thermohaline(k)
      XH1 = s% xa(s% net_iso(ih1),k)

      if (s% use_other_mlt_results) then
         mixing_length = mixing_length_alpha*scale_height
         call s% other_mlt_results(s% id, k, MLT_option, &
            r, L, T, P, opacity, rho, dV, chiRho, chiT, Cp, gradr, grada, scale_height, &
            iso, XH1, cgrav, m, gradL_composition_term, mixing_length_alpha, &
            s% alpha_semiconvection, s% thermohaline_coeff, &
            mixing_type, gradT, Y_face, conv_vel, D, Gamma, energy, ierr)
      else
         ! starspot YREC routine
         if (s% do_starspots) then
            !dV = 0d0 ! dV = 1/rho - 1/rho_start and we assume rho = rho_start.
            call starspot_tweak_gradr(s, P, gradr_in, gradr)
         end if
         call Get_results(s, k, MLT_option, &
            r, L, T, P, opacity, rho, dV, chiRho, chiT, Cp, gradr, grada, scale_height, &
            iso, XH1, cgrav, m, gradL_composition_term, mixing_length_alpha, &
            s% alpha_semiconvection, s% thermohaline_coeff, &
            mixing_type, gradT, Y_face, conv_vel, D, Gamma, energy, ierr, mixing_length, s% mlt_vc_eff(k), min_TDC_L_scale)
      end if
      if (ierr /= 0) return

      ! Do not use diffusion velocities as MLT/TDC turbulent velocity.
      if (mixing_type == convective_mixing) then
         mlt_vc = conv_vel
      else
         mlt_vc = 0d0
      end if
      if (s% use_other_mlt_results) s% mlt_vc_eff(k) = mlt_vc%val

   end subroutine do1_mlt_eval


   subroutine Get_results(s, k, MLT_option, &  ! NOTE: k=0 is a valid arg
         r, L, T, P, opacity, rho, dV, chiRho, chiT, Cp, gradr, grada, scale_height, &
         iso, XH1, cgrav, m, gradL_composition_term, mixing_length_alpha, &
         alpha_semiconvection, thermohaline_coeff, &
         mixing_type, gradT, Y_face, conv_vel, D, Gamma, energy, ierr, mixing_length, mlt_vc_eff, min_TDC_L_scale)
      use const_def, only: convective_mixing
      use star_utils
      use tdc_hydro, only: compute_tdc_Eq_div_w_face
      type (star_info), pointer :: s
      integer, intent(in) :: k
      character (len=*), intent(in) :: MLT_option
      type(auto_diff_real_star_order1), intent(in) :: &
         r, L, T, P, opacity, rho, dV, chiRho, chiT, Cp, gradr, grada, scale_height, energy
      integer, intent(in) :: iso
      real(dp), intent(in) :: &
         XH1, cgrav, m, gradL_composition_term, &
         mixing_length_alpha, alpha_semiconvection, thermohaline_coeff
      integer, intent(out) :: mixing_type
      type(auto_diff_real_star_order1), intent(out) :: gradT, Y_face, conv_vel, D, Gamma
      integer, intent(out) :: ierr
      type(auto_diff_real_star_order1), intent(out), optional :: mixing_length
      real(dp), intent(out), optional :: mlt_vc_eff
      real(dp), intent(in), optional :: min_TDC_L_scale
      type(TDC_luminosity), pointer :: luminosity
      type(MLT_luminosity), pointer :: face
      real(dp) :: dgradr_dL

      type(auto_diff_real_star_order1) :: &
         Pr, Pg, grav, Hp_for_mlt, Lambda, legacy_Lambda, mixing_length_alpha_ad, gradL, tdc_gradL, beta, &
         gradT_structure, vc_eff
      real(dp) :: conv_vel_start, scale, max_conv_vel, Y_face_guess, Y_structure

      ! these are used by use_superad_reduction
      real(dp) :: Gamma_limit, eddington_scale, density_inversion_scale, diff_grads_limit, reduction_limit, lambda_limit
      real(dp) :: turnover_fraction, eta_past
      type(auto_diff_real_star_order1) :: eta_inst, Lrad_div_Ledd, Gamma_inv_threshold, Gamma_factor, alfa0, &
         diff_grads_factor, Gamma_term, exp_limit, gradr_scaled, Eq_div_w, mlt_Pturb, Ptot
      logical :: test_partials, using_TDC, have_Y_face_guess, hold_superad_reduction_factor, use_turnover_limit
      logical :: have_structure_constraint, use_time_averaged_convective_flux
      logical, parameter :: report = .false.
      include 'formats'

      ierr = 0

      ! check if this particular k can be done with TDC
      using_TDC = .false.
      if (s% MLT_option == 'TDC') using_TDC = .true.
      if (.not. s% have_mlt_vc) using_TDC = .false.
      if (k <= 0 .or. s%dt <= 0d0) using_TDC = .false.
      if (using_TDC) using_TDC = .not. check_if_must_fall_back_to_MLT(s, k)

      ! Pre-calculate some things.
      Eq_div_w = 0d0
      if ((s% v_flag .or. s% u_flag) .and. k > 0 ) then ! only include Eq_div_w if v_flag or u_flag is true.
         if (using_TDC .and. s% TDC_alpha_M > 0) then
            Eq_div_w = compute_tdc_Eq_div_w_face(s, k, ierr)
            if (ierr /= 0) return
         end if
      end if

      ! Wrap Pturb into P
      if (s% okay_to_set_mlt_vc .and. s% include_mlt_Pturb_in_thermodynamic_gradients .and. k > 0) then
         mlt_Pturb = s% mlt_Pturb_factor*pow2(get_mlt_vc_start(s,k))*rho/3d0
         Ptot = P + mlt_Pturb
      else
         Ptot = P
      end if

      Pr = crad*pow4(T)/3d0
      Pg = Ptot - Pr
      beta = Pg / Ptot
      legacy_Lambda = mixing_length_alpha*scale_height

      if (k == 0) then
         grav = cgrav*m/pow2(r)
      else
         grav = cgrav*m/pow2(r) !try replacing with wrap_geff_face(s,k)
      end if

      if (s% harmonic_dissipation_length_beta > 0d0) then
         if (P > 0d0 .and. grav > 0d0 .and. rho > 0d0) then
            Hp_for_mlt = P/(rho*grav)
            Lambda = get_mlt_mixing_length(s, Hp_for_mlt, r, mixing_length_alpha)
            mixing_length_alpha_ad = Lambda/Hp_for_mlt
         else
            Hp_for_mlt = 0d0
            Lambda = 0d0
            mixing_length_alpha_ad = 0d0
         end if
      else
         Hp_for_mlt = scale_height
         Lambda = legacy_Lambda
         mixing_length_alpha_ad = mixing_length_alpha
      end if
      if (present(mixing_length)) mixing_length = Lambda

      if (s% use_Ledoux_criterion) then
         gradL = grada + gradL_composition_term  ! Ledoux temperature gradient
      else
         gradL = grada
      end if
      tdc_gradL = gradL
      if (using_TDC .and. s% TDC_use_dynamical_gradL) then
         call get_TDC_dynamical_gradL(s, k, gradL, tdc_gradL, ierr)
         if (ierr /= 0) return
      end if

      ! maximum convection velocity.
      if (k > 0) then
         if (s% q(k) <= s% max_conv_vel_div_csound_maxq) then
            if (s% use_face_reconstruction) then
               max_conv_vel = s% reconstructed_csound_face(k)*s% max_conv_vel_div_csound
            else
               max_conv_vel = s% csound_face(k)*s% max_conv_vel_div_csound
            end if
         else
            max_conv_vel = 1d99
         end if
      else ! if k == 0
         max_conv_vel = 1d99
      end if


      ! Initialize with no mixing
      mixing_type = no_mixing
      vc_eff = 0d0
      if (present(mlt_vc_eff)) mlt_vc_eff = 0d0
      gradT = gradr
      Y_face = gradT - tdc_gradL
      conv_vel = 0d0
      D = 0d0
      Gamma = 0d0
      hold_superad_reduction_factor = .false.
      ! Preserve stored photo state while finish_load_model rebuilds derived quantities.
      if (k > 0 .and. s% have_superad_reduction_factor) &
         hold_superad_reduction_factor = &
            s% doing_finish_load_model .or. s% hold_pulsation_background .or. &
            (s% use_superad_reduction .and. &
             s% superad_reduction_use_turnover_limit .and. &
             .not. s% okay_to_set_superad_reduction_factor)
      if (k /= 0 .and. .not. hold_superad_reduction_factor) &
         s% superad_reduction_factor(k) = 1d0
      use_turnover_limit = k > 0 .and. s% use_superad_reduction .and. s% superad_reduction_use_turnover_limit .and. &
            .not. s% RSP_flag .and. .not. s% hold_pulsation_background .and. &
            s% okay_to_set_superad_reduction_factor .and. .not. s% doing_finish_load_model .and. &
            s% num_superad_reduction_history > 0
      ! Paths that skip the reduction still contribute a neutral target.
      if (use_turnover_limit) then
         s% superad_reduction_target(k) = 1d0
         turnover_fraction = min(s% superad_reduction_du(k),1d0)
         eta_past = s% superad_reduction_eta_past(k)
         s% superad_reduction_factor(k) = 1d0/(eta_past + turnover_fraction)
      end if

      ! Bail if we asked for no mixing, or if parameters are bad.
      if (MLT_option == 'none' .or. beta < 1d-10 .or. mixing_length_alpha <= 0d0 .or. &
            opacity%val < 1d-10 .or. P%val < 1d-20 .or. T%val < 1d-10 .or. Rho%val < 1d-20 &
            .or. m < 1d-10 .or. r%val < 1d-10 .or. cgrav < 1d-10) return

      ! The optional MLT calculation needs a real, positive buoyancy coefficient.
      nullify(face)
      if (associated(s% MLT_L) .and. k > 1 .and. k <= s% nz) then
         if (chiT > 0d0 .and. chiRho > 0d0 .and. Lambda > 0d0) face => s% MLT_L(k)
      end if

      !test_partials = (k == s% solver_test_partials_k)
      test_partials = .false.
      if (k > 0) then
         s% tdc_num_iters(k) = 0
      end if

      if (report) then
         write(*,'(A)')
         write(*,4) 'enter Get_results k slvr_itr model gradr grada scale_height ' // trim(MLT_option), &
            k, s% solver_iter, s% model_number, gradr%val, grada%val, scale_height%val
      end if

      if (k >= 1) then
         s% dvc_dt_TDC(k) = 0d0
      end if
      if (using_TDC) then
         use_time_averaged_convective_flux = s% TDC_use_time_averaged_convective_flux .and. &
            .not. (s% RSP_flag .or. s% RSP2_flag)
         if (report) write(*,3) 'call set_TDC', k, s% solver_iter
         if (s% okay_to_set_mlt_vc) then
            conv_vel_start = get_mlt_vc_start(s,k)
         else
            conv_vel_start = s% mlt_vc(k)
         end if

         ! Set scale for judging the TDC luminosity equation Q(Y)=0.
         ! Q has units of a luminosity, so the scale should be a luminosity.
         if (present(min_TDC_L_scale)) then
            scale = min_TDC_L_scale
         else
            scale = get_min_TDC_L_scale(s)
         end if
         if (s% solver_iter == 0) then
            scale = max(abs(s% L(k)), scale)
         else
            scale = max(abs(s% L_start(k)), scale)
         end if

         have_Y_face_guess = s% use_TDC_Y_face_seeded_newton .and. s% doing_solver_iterations
         if (have_Y_face_guess) then
            Y_face_guess = s% Y_face(k)
         else
            ! Non-positive Y_face_guess values are ignored by the TDC seeded bracket.
            Y_face_guess = 0d0
         end if

         ! Evaluate the selected temperature equation at the current stellar
         ! trial. TDC receives only the structural superadiabaticity and its
         ! availability; it does not reconstruct the stellar equation.
         call get_structure_temperature_gradient(s, k, gradT_structure, have_structure_constraint, ierr)
         if (ierr /= 0) return
         Y_structure = 0d0
         if (have_structure_constraint) Y_structure = gradT_structure%val - tdc_gradL%val

         nullify(luminosity)
         if (associated(s% TDC_L)) luminosity => s% TDC_L(k)
         call set_TDC(&
            conv_vel_start, mixing_length_alpha_ad, Lambda, s%TDC_alpha_D, s%TDC_alpha_R, s%TDC_alpha_Pt, &
            s%dt, cgrav, m, report, &
            mixing_type, scale, chiT, chiRho, gradr, r, Ptot, T, rho, dV, Cp, opacity, &
            Hp_for_mlt, tdc_gradL, grada, conv_vel, D, Y_face, gradT, s%tdc_num_iters(k), max_conv_vel, &
            Eq_div_w, grav, &
            s% include_mlt_corr_to_TDC, s% TDC_alpha_C, s% TDC_alpha_S, s% use_TDC_enthalpy_flux_limiter, energy, &
            Y_face_guess, ierr, Y_structure, have_structure_constraint, use_time_averaged_convective_flux, vc_eff, luminosity)
         s% dvc_dt_TDC(k) = (conv_vel%val - conv_vel_start) / s%dt

            if (ierr /= 0) then
               if (s% report_ierr) write(*,*) 'ierr from set_TDC'
               return
            end if

         ! Experimental method to lower superadiabaticity. Call TDC again with an artificially reduced
         ! gradr if the resulting gradT would lead to the radiative luminosity approaching the Eddington
         ! limit, or when a density inversion is expected to happen.
         ! This is meant as an implicit alternative to okay_to_reduce_gradT_excess
         ! TDC turbulence can persist at negative Y_face.
         if (s% use_superad_reduction .and. vc_eff > 0d0) then
            call set_superad_reduction
            if (Gamma_factor > 1d0) then
               call set_TDC(&
                  conv_vel_start, mixing_length_alpha_ad, Lambda, s%TDC_alpha_D, s%TDC_alpha_R, s%TDC_alpha_Pt, &
                  s%dt, cgrav, m, report, &
                  mixing_type, scale, chiT, chiRho, gradr_scaled, r, Ptot, T, rho, dV, Cp, opacity, &
                  Hp_for_mlt, tdc_gradL, grada, conv_vel, D, Y_face, gradT, s%tdc_num_iters(k), max_conv_vel, &
                  Eq_div_w, grav, &
                  s% include_mlt_corr_to_TDC, s% TDC_alpha_C, s% TDC_alpha_S, s% use_TDC_enthalpy_flux_limiter, energy, &
                  Y_face_guess, ierr, Y_structure, have_structure_constraint, use_time_averaged_convective_flux, vc_eff, luminosity)
               s% dvc_dt_TDC(k) = (conv_vel%val - conv_vel_start) / s%dt
               if (ierr /= 0) then
                  if (s% report_ierr) write(*,*) 'ierr from set_TDC when using superad_reduction'
                  return
               end if
               if (associated(luminosity)) then
                  ! The luminosity correction assumes a fixed reduction during the Newton step.
                  luminosity%superad_reduction_factor = Gamma_factor%val
                  if (any(Gamma_factor%d1Array /= 0d0)) luminosity%valid = .false.
               end if
            end if
         end if

         ! Save the temperature derivatives of Y_structure for the luminosity correction.
         if (associated(luminosity)) then
            luminosity%valid = luminosity%valid .and. have_structure_constraint
            ! The reduced gradr no longer corresponds to the stellar luminosity.
            if (abs(luminosity%info%L0%val*gradr%val - s% L(k)) > 1d-9*abs(s% L(k))) luminosity%valid = .false.
            luminosity%dY_struct_dlnT_m1 = gradT_structure%d1Array(i_lnT_m1) - tdc_gradL%d1Array(i_lnT_m1)
            luminosity%dY_struct_dlnT_00 = gradT_structure%d1Array(i_lnT_00) - tdc_gradL%d1Array(i_lnT_00)
         end if

      else if (gradr > gradL .or. associated(face)) then
         if (report) write(*,3) 'call set_MLT', k, s% solver_iter
         call set_MLT(MLT_option, mixing_length_alpha_ad, s% Henyey_MLT_nu_param, s% Henyey_MLT_y_param, &
                        chiT, chiRho, Cp, grav, Lambda, rho, Ptot, T, opacity, &
                        gradr, grada, gradL, &
                        Gamma, gradT, Y_face, conv_vel, D, mixing_type, max_conv_vel, ierr, face)


         if (ierr /= 0) then
            if (s% report_ierr) write(*,*) 'ierr from set_MLT'
            return
         end if

         ! Experimental method to lower superadiabaticity. Call MLT again with an artificially reduced
         ! gradr if the resulting gradT would lead to the radiative luminosity approaching the Eddington
         ! limit, or when a density inversion is expected to happen.
         ! This is meant as an implicit alternative to okay_to_reduce_gradT_excess
         if (associated(face)) dgradr_dL = gradr%d1Array(i_L_00)
         if (s% use_superad_reduction .and. gradr > gradL) then
            call set_superad_reduction
            if (Gamma_factor > 1d0) then
               call set_MLT(MLT_option, mixing_length_alpha_ad, s% Henyey_MLT_nu_param, s% Henyey_MLT_y_param, &
                              chiT, chiRho, Cp, grav, Lambda, rho, Ptot, T, opacity, &
                              gradr_scaled, grada, gradL, &
                              Gamma, gradT, Y_face, conv_vel, D, mixing_type, max_conv_vel, ierr, face)

               if (ierr /= 0) then
                  if (s% report_ierr) write(*,*) 'ierr from set_MLT when using superad_reduction'
                  return
               end if
               if (associated(face)) then
                  dgradr_dL = gradr_scaled%d1Array(i_L_00)
                  if (any(Gamma_factor%d1Array /= 0d0)) face%valid = .false.
               end if
            end if
         end if

         ! Use the derivative of the gradient actually supplied to MLT.
         ! This includes rotation, time centering and any fixed reduction.
         if (associated(face)) then
            call get_structure_temperature_gradient(s, k, gradT_structure, have_structure_constraint, ierr)
            if (ierr /= 0) return
            face%valid = face%valid .and. have_structure_constraint .and. dgradr_dL > 0d0
            if (face%valid) then
               face%L0 = 1d0/dgradr_dL
               face%dY_struct_dlnT_m1 = gradT_structure%d1Array(i_lnT_m1) - gradL%d1Array(i_lnT_m1)
               face%dY_struct_dlnT_00 = gradT_structure%d1Array(i_lnT_00) - gradL%d1Array(i_lnT_00)
            end if
            if (gradr <= gradL) Gamma = 0d0
         end if
      end if

      ! If we're not convecting, try thermohaline and semiconvection.
      if (mixing_type == no_mixing .and. vc_eff == 0d0) then
         if (gradL_composition_term < 0) then
            if (report) write(*,3) 'call set_thermohaline', k, s% solver_iter
            if (present(mixing_length)) mixing_length = legacy_Lambda
            call set_thermohaline(s%thermohaline_option, legacy_Lambda, grada, gradr, T, opacity, rho, Cp, &
                              gradL_composition_term, &
                              iso, XH1, thermohaline_coeff, &
                              D, gradT, Y_face, conv_vel, mixing_type, ierr)
            if (ierr /= 0) then
               if (s% report_ierr) write(*,*) 'ierr from set_thermohaline'
               return
            end if
         else if (gradr > grada .and. gradr < gradL .and. alpha_semiconvection > 0d0) then
            if (report) write(*,3) 'call set_semiconvection', k, s% solver_iter
            if (present(mixing_length)) mixing_length = legacy_Lambda
            call set_semiconvection(L, legacy_Lambda, m, T, Ptot, Pr, beta, opacity, rho, alpha_semiconvection, &
                                    s% semiconvection_option, cgrav, Cp, gradr, grada, gradL, &
                                    gradL_composition_term, &
                                    gradT, Y_face, conv_vel, D, mixing_type, ierr)
            if (ierr /= 0) then
               if (s% report_ierr) write(*,*) 'ierr from set_semiconvection'
               return
            end if
         end if
      end if

      if (associated(face)) then
         if (mixing_type /= no_mixing .and. mixing_type /= convective_mixing) face%valid = .false.
      end if

      ! If there's too-little mixing to bother, or we hit a bad value, fall back on no mixing.
      if (D%val < s% remove_small_D_limit .or. is_bad(D%val)) then
         if (report) write(*,2) 'D < s% remove_small_D_limit', k, D%val, s% remove_small_D_limit
         ! If convection stopped during the step, D is already zero. Keep the heat flux.
         if (D%val /= 0d0 .or. vc_eff == 0d0) call set_no_mixing()
      end if

      ! Prevent convection near center of model for MLT or TDC pulsations
      ! We don't check for the using_TDC flag, because mlt is sometimes called when using TDC
      if (k > s% nz - s% TDC_num_innermost_cells_forced_nonturbulent .or. &
            k < s% TDC_num_outermost_cells_forced_nonturbulent) then
         if (associated(face)) face%valid = .false.
         if (report) write(*,2) 'make TDC center cells non-turbulent', k
         call set_no_mixing()
      end if

      if (.not. using_TDC .and. mixing_type == convective_mixing) vc_eff = conv_vel
      if (present(mlt_vc_eff)) mlt_vc_eff = vc_eff%val

      contains

      subroutine set_no_mixing()
         mixing_type = no_mixing
         gradT = gradr
         Y_face = gradT - tdc_gradL
         vc_eff = 0d0
         conv_vel = 0d0
         D = 0d0
         Gamma = 0d0
         ! Discard this trial's reduction along with its convective flux.
         if (use_turnover_limit) then
            s% superad_reduction_target(k) = 1d0
            s% superad_reduction_factor(k) = 1d0/(eta_past + turnover_fraction)
         else if (s% use_superad_reduction .and. k > 0 .and. .not. hold_superad_reduction_factor) then
            s% superad_reduction_factor(k) = 1d0
         end if
      end subroutine set_no_mixing

      subroutine set_superad_reduction()
         ! Use the saved factor when rebuilding the starting state.
         if (hold_superad_reduction_factor) then
            Gamma_factor = max(s% superad_reduction_factor(k), 1d0)
         else
            Gamma_factor = 1d0
            if (k > 0) then
               if (s% lnT_start(k)/ln10 >= s% superad_reduction_max_logT) return
            end if

            Gamma_limit = s% superad_reduction_Gamma_limit
            eddington_scale = s% superad_reduction_Gamma_limit_scale
            density_inversion_scale = s% superad_reduction_Gamma_inv_scale
            diff_grads_limit = s% superad_reduction_diff_grads_limit
            reduction_limit = s% superad_reduction_limit
            Lrad_div_Ledd = 4d0*crad/3d0*pow4(T)/P*gradT
            Gamma_inv_threshold = 4d0*(1d0-beta)/(4d0-3*beta)

            if (gradT > gradL) then
               if (Lrad_div_Ledd > Gamma_limit .or. Lrad_div_Ledd > Gamma_inv_threshold) then
                  alfa0 = (gradT-gradL)/diff_grads_limit
                  if (alfa0 < 1d0) then
                     diff_grads_factor = -alfa0*alfa0*alfa0*(-10d0 + alfa0*(15d0 - 6d0*alfa0))
                  else
                     diff_grads_factor = 1d0
                  end if

                  Gamma_term = 0d0
                  if (Lrad_div_Ledd > Gamma_limit) then
                     alfa0 = Lrad_div_Ledd/Gamma_limit-1d0
                     if (alfa0 < 1d0) then
                        Gamma_term = Gamma_term + eddington_scale*(0.5d0*alfa0*alfa0)
                     else
                        Gamma_term = Gamma_term + eddington_scale*(alfa0-0.5d0)
                     end if
                  end if
                  if (Lrad_div_Ledd% val > Gamma_inv_threshold) then
                     alfa0 = Lrad_div_Ledd/Gamma_inv_threshold-1d0
                     if (alfa0 < 1d0) then
                        Gamma_term = Gamma_term + density_inversion_scale*(0.5d0*alfa0*alfa0)
                     else
                        Gamma_term = Gamma_term + density_inversion_scale*(alfa0-0.5d0)
                     end if
                  end if

                  if (Gamma_term > 0d0) then
                     Gamma_factor = Gamma_term/pow(beta,0.5d0)*diff_grads_factor
                     Gamma_factor = Gamma_factor + 1d0
                     if (reduction_limit > 1d0) then
                        lambda_limit = 2d0/(reduction_limit-1d0)
                        exp_limit = exp(-lambda_limit*(Gamma_factor-1d0))
                        Gamma_factor = 2d0*(reduction_limit-1d0)*(1d0/(1d0+exp_limit)-0.5d0)+1d0
                     end if
                  end if
               end if
            end if

            if (use_turnover_limit) then
               ! Past steps are fixed in Newton's solve. Only the current target contributes derivatives.
               eta_inst = 1d0/Gamma_factor
               s% superad_reduction_target(k) = eta_inst% val
               Gamma_factor = 1d0/(eta_past + turnover_fraction*eta_inst)
            end if
         end if

         if (k /= 0) s% superad_reduction_factor(k) = Gamma_factor% val
         if (Gamma_factor > 1d0) then
            gradr_scaled = gradL + (gradr-gradL)/Gamma_factor
         end if
      end subroutine set_superad_reduction
   end subroutine Get_results

end module turb_support
