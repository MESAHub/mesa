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


      module turb_info

      use star_private_def
      use const_def, only: dp, i8, ln10, pi4, no_mixing, convective_mixing, semiconvective_mixing, &
         crystallized, phase_separation_mixing
      use reconstructed_face_support, only: get_reconstructed_face_state_ad, get_reconstructed_hse_scale_height_ad, &
         get_effective_gradr_factor_ad, get_Lrad_per_gradT_face_ad
      use num_lib
      use utils_lib
      use auto_diff_support

      implicit none

      private
      public :: set_mlt_vars  ! for hydro_vars and conv_premix
      public :: do1_mlt_2  ! for predictive_mix
      public :: switch_to_radiative  ! mix_info
      public :: check_for_redo_MLT  ! for hydro_vars
      public :: set_gradT_excess_alpha  ! for evolve

      real(dp), parameter :: min_mlt_vc_for_tau_conv = 1d-10  ! cm/s

      contains

      subroutine set_mlt_vars(s, nzlo, nzhi, ierr, set_tau_conv)
         use star_utils, only: start_time, update_time, conv_time_scale
         use turb_support, only: get_min_TDC_L_scale
         type (star_info), pointer :: s
         integer, intent(in) :: nzlo, nzhi
         integer, intent(out) :: ierr
         logical, intent(in), optional :: set_tau_conv
         integer :: k, op_err
         integer(i8) :: time0
         real(dp) :: total, min_TDC_L_scale
         logical :: make_gradr_sticky_in_solver_iters, set_tau, use_mlt_vc_tau_surface
         include 'formats'
         ierr = 0
         ! Keep the start-state timescale fixed during solver iterations.
         set_tau = .false.
         if (present(set_tau_conv)) set_tau = set_tau_conv
         set_tau = set_tau .and. s% use_superad_reduction .and. s% superad_reduction_use_turnover_limit
         use_mlt_vc_tau_surface = .false.
         if (set_tau .and. s% have_mlt_vc .and. nzlo == 1) &
            use_mlt_vc_tau_surface = s% mlt_vc(1) > 0d0
         if (s% doing_timing) call start_time(s, time0, total)
         ! The minimum luminosity scale for Q(Y) is the same at every face.
         min_TDC_L_scale = 0d0
         if (s% MLT_option == 'TDC' .and. s% have_mlt_vc .and. s% dt > 0d0 .and. &
               .not. s% use_other_mlt_results) min_TDC_L_scale = get_min_TDC_L_scale(s)
!$OMP PARALLEL DO PRIVATE(k,op_err,make_gradr_sticky_in_solver_iters) SCHEDULE(dynamic,2)
         do k = nzlo, nzhi
            op_err = 0
            call do1_mlt_2(s, k, make_gradr_sticky_in_solver_iters, op_err, &
               set_tau_conv_in = set_tau, min_TDC_L_scale = min_TDC_L_scale)
            if (make_gradr_sticky_in_solver_iters .and. s% solver_iter > 3) then
               if (.not. s% fixed_gradr_for_rest_of_solver_iters(k)) then
                  s% fixed_gradr_for_rest_of_solver_iters(k) = &
                     s% mlt_mixing_type(k) == no_mixing .and. s% mlt_vc_eff(k) == 0d0
               end if
            end if
            if (op_err /= 0) ierr = op_err
         end do
!$OMP END PARALLEL DO
         ! The surface Brunt timescale uses the first interior face.
         if (ierr == 0 .and. set_tau .and. s% use_face_reconstruction .and. &
               nzlo == 1 .and. nzhi >= 2 .and. .not. use_mlt_vc_tau_surface) &
            s% tau_conv_start(1) = conv_time_scale(s,1)
         if (s% doing_timing) call update_time(s, time0, total, s% time_mlt)

      end subroutine set_mlt_vars


      subroutine do1_mlt_2(s, k, &
            make_gradr_sticky_in_solver_iters, ierr, &
            mixing_length_alpha_in, gradL_composition_term_in, set_tau_conv_in, min_TDC_L_scale)
         ! get convection info for point k
         use star_utils
         use turb_support, only: do1_mlt_eval
         use eos_def
         use auto_diff_support
         type (star_info), pointer :: s
         integer, intent(in) :: k
         logical, intent(out) :: make_gradr_sticky_in_solver_iters
         integer, intent(out) :: ierr
         real(dp), intent(in), optional :: &
            mixing_length_alpha_in, gradL_composition_term_in, min_TDC_L_scale
         logical, intent(in), optional :: set_tau_conv_in

         type(auto_diff_real_star_order1) :: gradr_factor
         real(dp) :: f, gradL_composition_term, abs_du_div_cs, cs, mixing_length_alpha, tau_conv
         real(dp), pointer :: vel(:)
         integer :: i, mixing_type, nz, k_T_max
         real(dp), parameter :: conv_vel_mach_limit = 0.9d0
         real(dp) :: crystal_pad
         logical :: no_mix, set_tau_conv
         type(auto_diff_real_star_order1) :: &
            T_face_ad, P_face_ad, energy_face_ad, opacity_face_ad, rho_face_ad, chiRho_face_ad, chiT_face_ad, Cp_face_ad, &
            grada_face_ad, scale_height_ad, gradr_ad, &
            gradT_ad, Y_face_ad, mlt_vc_ad, D_ad, Gamma_ad, mixing_length_ad, L0_ad, Lrad_ad
         include 'formats'

         ierr = 0
         nz = s% nz
         make_gradr_sticky_in_solver_iters = .false.
         set_tau_conv = .false.
         if (present(set_tau_conv_in)) set_tau_conv = set_tau_conv_in

         if (k < 1 .or. k > nz) then
            write(*,3) 'bad k for do1_mlt', k, nz
            ierr = -1
            return
            call mesa_error(__FILE__,__LINE__)
         end if

         if (present(mixing_length_alpha_in)) then
            mixing_length_alpha = mixing_length_alpha_in
         else
            mixing_length_alpha = s% mixing_length_alpha
         end if

         if (present(gradL_composition_term_in)) then
            gradL_composition_term = gradL_composition_term_in
         else if (s% use_Ledoux_criterion) then
            gradL_composition_term = s% gradL_composition_term(k)
         else
            gradL_composition_term = 0d0
         end if

         ! Assemble the full set of face thermodynamic quantities for the
         ! MLT/TDC solve.
         ! Return either the traditional interpolated face quantities or
         ! EOS and kap recomputed from reconstructed face primitives.
         call get_reconstructed_face_state_ad( &
            s, k, T_face_ad, rho_face_ad, P_face_ad, energy_face_ad, Cp_face_ad, chiRho_face_ad, chiT_face_ad, &
            grada_face_ad, opacity_face_ad, scale_height_ad, gradr_ad, ierr)
         if (ierr /= 0) return

         ! Save the timescale after face reconstruction and before MLT updates mlt_vc.
         if (set_tau_conv) then
            tau_conv = s% tau_conv_start(k)
            if (s% use_face_reconstruction .and. k > 1) &
               tau_conv = conv_time_scale(s,k)
            if (s% have_mlt_vc) then
               if (s% mlt_vc(k) > 0d0) &
                  tau_conv = scale_height_ad% val/ &
                     max(s% mlt_vc(k), min_mlt_vc_for_tau_conv)
            end if
            s% tau_conv_start(k) = tau_conv
         end if

         gradr_factor = get_effective_gradr_factor_ad(s, k)
         if (is_bad_num(gradr_factor% val)) then
            ierr = -1
            return
         end if
         gradr_ad = gradr_ad*gradr_factor

         ! now can call set_no_mixing if necessary

         if (k == 1 .and. s% mlt_make_surface_no_mixing) then
            call set_no_mixing('surface_no_mixing')
            return
         end if

         crystal_pad = s% min_dq * s% m(1) * 0.5d0
         if ((s% phase(k) > 0.5d0 .and. s% mu(k) > 1.7d0) &
              .or. s% crystal_core_boundary_mass + crystal_pad > s% m(k)) then
            ! mu(k) check is so that we only evaluate this in C/O dominated material or heavier.
            ! Helium can return bad phase info on Skye, so we don't want it to shut off
            ! convection because of wrong phase information.
            call set_no_mixing('solid_no_mixing')
            if (ierr /= 0) return
            s% mlt_mixing_type(k) = crystallized
            return
         end if

         if (s% m(k) <= s% phase_sep_mixing_mass) then
            ! Treat as radiative for MLT purposes, and label as already mixed by phase separation
            call set_no_mixing('phase_separation_mixing')
            if (ierr /= 0) return
            s% mlt_mixing_type(k) = phase_separation_mixing
            return
         end if

         if (s% lnT_start(k)/ln10 > s% max_logT_for_mlt) then
            call set_no_mixing('max_logT')
            return
         end if

         if (s% no_MLT_below_shock .and. (s%u_flag .or. s%v_flag)) then  ! check for outward shock above k
            if (s% u_flag) then
               vel => s% u
            else
               vel => s% v
            end if
            do i=k-1,1,-1
               cs = s% csound(i)
               if (vel(i+1) >= cs .and. vel(i) < cs) then
                  call set_no_mixing('below_shock')
                  return
               end if
            end do
         end if

         if (s% csound_start(k) > 0d0 .and. (s% u_flag .or. s% v_flag)) then
            no_mix = .false.
            if (s% u_flag) then
               vel => s% u_start
            else
               vel => s% v_start
            end if
            abs_du_div_cs = 0d0
            if (vel(k)/1d5 > s% max_v_for_convection) then
               no_mix = .true.
            else if (s% q(k) > s% max_q_for_convection_with_hydro_on) then
               no_mix = .true.
            else if ((abs(vel(k))) >= &
                  s% csound_start(k)*s% max_v_div_cs_for_convection) then
               no_mix = .true.
            else if (s% u_flag) then
               if (k == 1) then
                  abs_du_div_cs = 1d99
               else if (k < nz) then
                  abs_du_div_cs = max(abs(vel(k) - vel(k+1)), &
                      abs(vel(k) - vel(k-1))) / s% csound_start(k)
               end if
               if (abs_du_div_cs > s% max_abs_du_div_cs_for_convection) then
                  no_mix = .true.
               end if
            end if
            if (no_mix) then
               call set_no_mixing('no_mix')
               return
            end if
         end if

         make_gradr_sticky_in_solver_iters = s% make_gradr_sticky_in_solver_iters
         if (.not. make_gradr_sticky_in_solver_iters .and. &
               s% min_logT_for_make_gradr_sticky_in_solver_iters < 1d20) then
            k_T_max = maxloc(s% lnT_start(1:nz),dim=1)
            make_gradr_sticky_in_solver_iters = &
               (s% lnT_start(k_T_max)/ln10 >= s% min_logT_for_make_gradr_sticky_in_solver_iters)
         end if
         if (make_gradr_sticky_in_solver_iters .and. s% fixed_gradr_for_rest_of_solver_iters(k)) then
            call set_no_mixing('gradr_sticky')
            return
         end if

         call do1_mlt_eval(s, k, s% MLT_option, gradL_composition_term, &
            T_face_ad, P_face_ad, energy_face_ad, opacity_face_ad, rho_face_ad, chiRho_face_ad, chiT_face_ad, Cp_face_ad, &
            gradr_ad, grada_face_ad, scale_height_ad, mixing_length_alpha, &
            mixing_type, gradT_ad, Y_face_ad, mlt_vc_ad, D_ad, Gamma_ad, mixing_length_ad, ierr, min_TDC_L_scale)
         if (ierr /= 0) then
            if (s% report_ierr) then
               write(*,*) 'ierr in do1_mlt_eval for k', k
            end if
            return
         end if

         call store_results

         if (s% mlt_gradT_fraction >= 0d0 .and. s% mlt_gradT_fraction <= 1d0) then
            f = s% mlt_gradT_fraction
         else
            f = s% adjust_mlt_gradT_fraction(k)
         end if
         call adjust_gradT_fraction(s, k, f)

         if ((s% mlt_vc_eff(k) == 0d0 .and. mixing_type /= semiconvective_mixing) .or. &
               abs(gradr_factor%val) <= 1d-20) then
            s% L_conv(k) = 0d0
         else
            L0_ad = get_Lrad_per_gradT_face_ad( &
               s, k, T_face_ad, P_face_ad, opacity_face_ad, gradr_factor)
            Lrad_ad = L0_ad*s% gradT_ad(k)
            s% L_conv(k) = s% L(k) - Lrad_ad%val  ! C&G 14.109
         end if

         contains

         subroutine store_results
            s% mlt_mixing_type(k) = mixing_type

            s% grada_face_ad(k) = grada_face_ad
            s% grada_face(k) = grada_face_ad%val

            s% gradT_ad(k) = gradT_ad
            s% gradT(k) = s% gradT_ad(k)%val
            s% mlt_gradT(k) = s% gradT(k)  ! prior to adjustments

            if (.not. s% RSP2_flag) then
               s% Y_face_ad(k) = Y_face_ad
               s% Y_face(k) = s% Y_face_ad(k)%val
            end if

            s% mlt_vc_ad(k) = mlt_vc_ad
            if (s% okay_to_set_mlt_vc .and. .not. s% hold_pulsation_background) s% mlt_vc(k) = s% mlt_vc_ad(k)%val

            s% mlt_D_ad(k) = D_ad
            s% mlt_D(k) = D_ad%val

            s% mlt_cdc(k) = s% mlt_D(k)*pow2(pi4*pow2(s%r(k))*rho_face_ad%val)

            s% mlt_Gamma_ad(k) = Gamma_ad
            s% mlt_Gamma(k) = Gamma_ad%val

            s% gradr_ad(k) = gradr_ad
            s% gradr(k) = s% gradr_ad(k)%val

            s% gradL_ad(k) = s% grada_face_ad(k) + gradL_composition_term
            s% gradL(k) = s% gradL_ad(k)%val

            s% scale_height_ad(k) = scale_height_ad
            s% scale_height(k) = scale_height_ad%val

            s% Lambda_ad(k) = mixing_length_ad
            s% mlt_mixing_length(k) = s% Lambda_ad(k)%val

         end subroutine store_results

         subroutine set_no_mixing(str)
            character (len=*) :: str
            type(auto_diff_real_star_order1) :: hse_scale_height_ad
            include 'formats'

            ! These faces skip do1_mlt_eval, which normally returns the mixing length.
            if (s% harmonic_dissipation_length_beta > 0d0) then
               call get_reconstructed_hse_scale_height_ad(s, k, hse_scale_height_ad, ierr)
               if (ierr /= 0) return
               mixing_length_ad = get_mlt_mixing_length( &
                  s, hse_scale_height_ad, wrap_r_00(s,k), mixing_length_alpha)
            else
               mixing_length_ad = mixing_length_alpha*scale_height_ad
            end if

            call set_no_mixing_superad_reduction(s,k)
            s% mlt_mixing_type(k) = no_mixing

            s% grada_face_ad(k) = grada_face_ad
            s% grada_face(k) = grada_face_ad%val

            gradT_ad = gradr_ad
            s% gradT_ad(k) = gradT_ad
            s% gradT(k) = s% gradT_ad(k)%val
            s% gradT_sub_grada(k) = s% gradT(k) - s% grada_face(k)

            Y_face_ad = gradT_ad - grada_face_ad
            if (.not. s% RSP2_flag) then
               s% Y_face_ad(k) = Y_face_ad
               s% Y_face(k) = s% Y_face_ad(k)%val
            end if

            s% mlt_vc_ad(k) = 0d0
            s% mlt_vc_eff(k) = 0d0
            if (s% okay_to_set_mlt_vc .and. .not. s% hold_pulsation_background) s% mlt_vc(k) = 0d0

            s% mlt_D_ad(k) = 0d0
            s% mlt_D(k) = 0d0
            s% mlt_cdc(k) = 0d0

            s% mlt_Gamma_ad(k) = 0d0
            s% mlt_Gamma(k) = 0d0

            s% gradr_ad(k) = gradr_ad
            s% gradr(k) = s% gradr_ad(k)%val

            s% gradL_ad(k) = 0d0
            s% gradL(k) = 0d0

            s% scale_height_ad(k) = scale_height_ad
            s% scale_height(k) = scale_height_ad%val

            s% Lambda_ad(k) = mixing_length_ad
            s% mlt_mixing_length(k) = s% Lambda_ad(k)%val

            s% L_conv(k) = 0d0

         end subroutine set_no_mixing

      end subroutine do1_mlt_2


      subroutine adjust_gradT_fraction(s,k,f)
         ! replace gradT by combo of grada_face and gradr
         ! then check excess
         use eos_def
         type (star_info), pointer :: s
         real(dp), intent(in) :: f
         integer, intent(in) :: k
         include 'formats'
         if (f >= 0.0d0 .and. f <= 1.0d0) then
            ! A prescribed gradient also overrides MLT on a radiative face.
            if (associated(s% MLT_L)) s% MLT_L(k)%valid = .false.
            if (f == 0d0) then
               s% gradT_ad(k) = s% gradr_ad(k)
            else  ! mix
               s% gradT_ad(k) = f*s% grada_face_ad(k) + (1.0d0 - f)*s% gradr_ad(k)
            end if
            s% gradT(k) = s% gradT_ad(k)%val
         end if
         call adjust_gradT_excess(s, k)
         s% gradT_sub_grada(k) = s% gradT(k) - s% grada_face(k)
      end subroutine adjust_gradT_fraction


      subroutine adjust_gradT_excess(s, k)
         use eos_def
         type (star_info), pointer :: s
         integer, intent(in) :: k
         real(dp) :: alfa, log_tau, gradT_excess_alpha, gradT_sub_grada
         include 'formats'
         !s% gradT_excess_alpha is calculated at start of step and held constant during iterations
         ! gradT_excess_alpha = 0 means no efficiency boost; = 1 means full efficiency boost
         gradT_excess_alpha = s% gradT_excess_alpha
         s% gradT_excess_effect(k) = 0.0d0
         gradT_sub_grada = s% gradT(k) - s% grada_face(k)
         if (gradT_excess_alpha <= 0.0d0  .or. &
             gradT_sub_grada <= s% gradT_excess_f1) return
         if (s% lnT(k)/ln10 > s% gradT_excess_max_logT) return
         log_tau = log10(s% tau(k))
         if (log_tau < s% gradT_excess_max_log_tau_full_off) return
         if (log_tau < s% gradT_excess_min_log_tau_full_on) &
            gradT_excess_alpha = gradT_excess_alpha* &
               (log_tau - s% gradT_excess_max_log_tau_full_off)/ &
               (s% gradT_excess_min_log_tau_full_on - s% gradT_excess_max_log_tau_full_off)
         alfa = s% gradT_excess_f2  ! for full boost, use this fraction of gradT
         if (gradT_excess_alpha < 1) &  ! only partial boost, so increase alfa
            ! alfa goes to 1 as gradT_excess_alpha goes to 0
            ! alfa unchanged as gradT_excess_alpha goes to 1
            alfa = alfa + (1d0 - alfa)*(1d0 - gradT_excess_alpha)
         s% gradT_ad(k) = alfa*s% gradT_ad(k) + (1d0 - alfa)*s% grada_face_ad(k)
         s% gradT(k) = s% gradT_ad(k)%val
         s% gradT_excess_effect(k) = 1d0 - alfa
      end subroutine adjust_gradT_excess


      subroutine set_no_mixing_superad_reduction(s,k)
         type (star_info), pointer :: s
         integer, intent(in) :: k
         real(dp) :: turnover_fraction

         if (s% hold_pulsation_background) return
         if (.not. s% have_superad_reduction_factor) s% superad_reduction_factor(k) = 1d0
         if (s% doing_finish_load_model) return
         if (.not. s% use_superad_reduction .or. .not. s% superad_reduction_use_turnover_limit) then
            s% superad_reduction_factor(k) = 1d0
            return
         end if
         if (s% RSP_flag .or. .not. s% okay_to_set_superad_reduction_factor .or. &
               s% num_superad_reduction_history == 0) return
         ! A radiative face contributes a neutral target for the current interval.
         s% superad_reduction_target(k) = 1d0
         turnover_fraction = min(s% superad_reduction_du(k),1d0)
         s% superad_reduction_factor(k) = 1d0/(s% superad_reduction_eta_past(k) + turnover_fraction)
      end subroutine set_no_mixing_superad_reduction


      subroutine switch_to_radiative(s,k)
         type (star_info), pointer :: s
         integer, intent(in) :: k
         call set_no_mixing_superad_reduction(s,k)
         s% mlt_mixing_type(k) = no_mixing
         s% mlt_vc_eff(k) = 0d0
         s% L_conv(k) = 0d0
         s% mlt_mixing_length(k) = 0
         s% mlt_D(k) = 0
         s% mlt_cdc(k) = 0d0
         if (s% okay_to_set_mlt_vc .and. .not. s% hold_pulsation_background) s% mlt_vc(k) = 0
         s% gradT_ad(k) = s% gradr_ad(k)
         s% gradT(k) = s% gradT_ad(k)%val
      end subroutine switch_to_radiative


      subroutine switch_to_adiabatic(s,k)
         use eos_def, only: i_grad_ad
         type (star_info), pointer :: s
         integer, intent(in) :: k
         s% gradT_ad(k) = s% grada_face_ad(k)
         s% gradT(k) = s% gradT_ad(k)%val
      end subroutine switch_to_adiabatic


      subroutine set_gradT_excess_alpha(s, ierr)
         use alloc
         use star_utils, only: get_Lrad_div_Ledd, after_C_burn
         use chem_def, only: ih1, ihe4
         type (star_info), pointer :: s
         integer, intent(out) :: ierr
         real(dp) :: beta, lambda, tmp, alpha, &
            beta_limit, lambda1, beta1, lambda2, beta2, dlambda, dbeta
         integer :: k, k_beta, k_lambda, nz, h1, he4
         include 'formats'
         ierr = 0
         if (.not. s% okay_to_reduce_gradT_excess) then
            s% gradT_excess_alpha = 0
            return
         end if
         nz = s% nz
         h1 = s% net_iso(ih1)
         if (h1 /= 0) then
            if (s% xa(h1,nz) > s% gradT_excess_max_center_h1) then
               s% gradT_excess_alpha = 0
               return
            end if
         end if
         he4 = s% net_iso(ihe4)
         if (he4 /= 0) then
            if (s% xa(he4,nz) < s% gradT_excess_min_center_he4) then
               s% gradT_excess_alpha = 0
               return
            end if
         end if
         beta = 1d0  ! beta = min over k of Pgas(k)/Peos(k)
         k_beta = 0
         do k=1,nz
            tmp = s% Pgas(k)/s% Peos(k)
            if (tmp < beta) then
               k_beta = k
               beta = tmp
            end if
         end do
         beta = beta*(1d0 + s% xa(1,nz))
         s% gradT_excess_min_beta = beta
         lambda = 0d0  ! lambda = max over k of Lrad(k)/Ledd(k)
         do k=2,k_beta
            tmp = get_Lrad_div_Ledd(s,k)
            if (tmp > lambda) then
               k_lambda = k
               lambda = tmp
            end if
         end do
         lambda = min(1d0,lambda)
         s% gradT_excess_max_lambda = lambda
         lambda1 = s% gradT_excess_lambda1
         beta1 = s% gradT_excess_beta1
         lambda2 = s% gradT_excess_lambda2
         beta2 = s% gradT_excess_beta2
         dlambda = s% gradT_excess_dlambda
         dbeta = s% gradT_excess_dbeta
         ! alpha is fraction of full boost to apply
         ! depends on location in (beta,lambda) plane
         if (lambda1 < 0) then
            alpha = 1
         else if (lambda >= lambda1) then
            if (beta <= beta1) then
               alpha = 1
            else if (beta < beta1 + dbeta) then
               alpha = (beta1 + dbeta - beta)/dbeta
            else  ! beta >= beta1 + dbeta
               alpha = 0
            end if
         else if (lambda >= lambda2) then
            beta_limit = beta2 + &
               (lambda - lambda2)*(beta1 - beta2)/(lambda1 - lambda2)
            if (beta <= beta_limit) then
               alpha = 1
            else if (beta < beta_limit + dbeta) then
               alpha = (beta_limit + dbeta - beta)/dbeta
            else
               alpha = 0
            end if
         else if (lambda > lambda2 - dlambda) then
            if (beta <= beta2) then
               alpha = 1
            else if (beta < beta2 + dbeta) then
               alpha = (lambda - (lambda2 - dlambda))/dlambda
            else  ! beta >= beta2 + dbeta
               alpha = 0
            end if
         else  ! lambda <= lambda2 - dlambda
            alpha = 0
         end if
         if (s% generations > 1 .and. lambda1 >= 0) then  ! time smoothing
            s% gradT_excess_alpha = &
               (1d0 - s% gradT_excess_age_fraction)*alpha + &
               s% gradT_excess_age_fraction*s% gradT_excess_alpha_old
            if (s% gradT_excess_max_change > 0d0) then
               if (s% gradT_excess_alpha > s% gradT_excess_alpha_old) then
                  s% gradT_excess_alpha = min(s% gradT_excess_alpha, s% gradT_excess_alpha_old + &
                     s% gradT_excess_max_change)
               else
                  s% gradT_excess_alpha = max(s% gradT_excess_alpha, s% gradT_excess_alpha_old - &
                     s% gradT_excess_max_change)
               end if
            end if
         else
            s% gradT_excess_alpha = alpha
         end if
         if (s% gradT_excess_alpha < 1d-4) s% gradT_excess_alpha = 0d0
         if (s% gradT_excess_alpha > 0.9999d0) s% gradT_excess_alpha = 1d0
      end subroutine set_gradT_excess_alpha


      subroutine check_for_redo_MLT(s, nzlo, nzhi, ierr)
         type (star_info), pointer :: s
         integer, intent(in) :: nzlo, nzhi
         integer, intent(out) :: ierr
         logical :: in_convective_region
         integer :: k, k_bot
         real(dp) :: bot_Hp, bot_r, top_Hp, top_r, dr
         logical :: dbg
         include 'formats'
         ! check_for_redo_MLT assumes that nzlo = 1, nzhi = nz
         ! that is presently true; make sure that assumption doesn't change
         if (.not. ((nzlo==1).and.(nzhi==s%nz))) then
            write(*,*) 'nzlo != 1 or nzhi != nz'
            call mesa_error(__FILE__,__LINE__)
         end if
         ierr = 0
         dbg = .false.
         bot_Hp = 0; bot_r = 0; top_Hp = 0; top_r = 0; dr = 0
         in_convective_region = (s% mlt_mixing_type(nzhi) == convective_mixing)
         k_bot = nzhi
         bot_r = s% r(k_bot)
         bot_Hp = s% scale_height(k_bot)
         do k=nzhi-1, nzlo+1, -1
            if (in_convective_region) then
               if (s% mlt_mixing_type(k) /= convective_mixing) then
                  call end_of_convective_region
               end if
            else  ! in non-convective region
               if (s% mlt_mixing_type(k) == convective_mixing) then
                  ! start of a convective region
                  k_bot = k+1
                  in_convective_region = .true.
                  bot_r = s% r(k_bot)
                  bot_Hp = s% scale_height(k_bot)
               end if
            end if
         end do
         if (in_convective_region) then
            k = 1  ! end at top
            call end_of_convective_region
         end if

         contains

         subroutine end_of_convective_region()
            integer :: kk, op_err
            real(dp) :: mixing_length
            logical :: end_dbg
            9 format(a40, 3i7, 99(1pd26.16))
            include 'formats'
            in_convective_region = .false.
            end_dbg = .false.
            top_r = s% r(k)
            top_Hp = s% scale_height(k)
            dr = top_r - bot_r
            if (s% harmonic_dissipation_length_beta > 0d0) then
               mixing_length = min(s% mlt_mixing_length(k), s% mlt_mixing_length(k_bot))
            else
               mixing_length = s% alpha_mlt(k)*min(top_Hp, bot_Hp)
            end if
            if (dr < mixing_length .and. &
                  s% redo_conv_for_dr_lt_mixing_length) then
!$OMP PARALLEL DO PRIVATE(kk,op_err) SCHEDULE(dynamic,2)
               do kk = k, k_bot
                  op_err = 0
                  call redo1_mlt(s,kk,dr,op_err)
                  if (op_err /= 0) ierr = op_err
               end do
!$OMP END PARALLEL DO
            end if
         end subroutine end_of_convective_region

         subroutine redo1_mlt(s, k, dr, ierr)
            type (star_info), pointer :: s
            integer, intent(in) :: k
            real(dp), intent(in) :: dr
            integer, intent(out) :: ierr
            logical :: make_gradr_sticky_in_solver_iters
            real(dp) :: mixing_length_alpha, radial_length
            type(auto_diff_real_star_order1) :: hse_scale_height
            include 'formats'
            ierr = 0
            if (dr >= s% mlt_mixing_length(k)) return
            ! if convection zone is smaller than mixing length
            ! redo MLT with reduced alpha so mixing_length = dr
            if (s% harmonic_dissipation_length_beta > 0d0) then
               call get_reconstructed_hse_scale_height_ad(s, k, hse_scale_height, ierr)
               if (ierr /= 0) return
               radial_length = s% harmonic_dissipation_length_beta*s% r(k)
               if (hse_scale_height%val <= 0d0 .or. radial_length <= dr) return
               mixing_length_alpha = dr*radial_length/(hse_scale_height%val*(radial_length - dr))
            else
               mixing_length_alpha = dr/s% scale_height(k)
            end if
            call do1_mlt_2(s, k, make_gradr_sticky_in_solver_iters, ierr, &
               mixing_length_alpha_in = mixing_length_alpha)
         end subroutine redo1_mlt

      end subroutine check_for_redo_MLT


      end module turb_info
