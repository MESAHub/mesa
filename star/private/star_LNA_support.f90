! ***********************************************************************
!
!   Copyright (C) 2026  The MESA Team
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

      module star_lna_support

      use star_private_def
      use star_lna_turbulence_closures, only: &
         d_mlt_Pturb_face_for_star_LNA, &
         frozen_flux_luminosity_resid_for_star_LNA, Ptot_for_star_LNA, &
         pressure_components_for_star_LNA, &
         rsp2_forces_non_turbulent_cell, &
         rsp2_luminosity_terms_for_star_LNA, &
         rsp2_terms_for_star_LNA_audit, &
         rsp2_turbulent_energy_inertia_for_star_LNA, rsp2_turbulent_energy_rhs_for_star_LNA, &
         star_LNA_eval_dlnPdm_qhse, star_LNA_HSE_grav_term, &
         star_LNA_perturb_convective_luminosity, &
         star_LNA_L_conv_closure_ad => star_LNA_L_conv_ad, &
         tdc_face_state_for_star_LNA, tdc_conv_vel_for_star_LNA, &
         tdc_lna_active, tdc_luminosity_resid_for_star_LNA, &
         tdc_luminosity_terms_for_star_LNA, tdc_relation_for_star_LNA, &
         tdc_zero_w_for_star_LNA, static_face_pressure_for_star_LNA, &
         turbulent_energy_inertia_for_star_LNA, turbulent_viscous_heating_for_star_LNA, &
         Uq_cell_for_star_LNA, Uq_face_for_star_LNA
      use const_def, only: &
         clight, convective_mixing, crad, dp, i8, ln10, Msun, pi, Rsun, secyer, semiconvective_mixing, sqrt_2_div_3
      use eos_lib, only: Radiation_Pressure
      use math_lib, only: pow2, pow4
      use auto_diff
      use auto_diff_support, only: &
         shift_m1, wrap, wrap_d_00, wrap_L_00, wrap_L_p1, &
         wrap_lnd_00, wrap_lnPeos_00, wrap_lnPeos_m1, wrap_Peos_00, &
         wrap_lnT_00, wrap_lnT_m1, wrap_r_00, wrap_r_p1, wrap_r_m1, &
         wrap_T_00, wrap_T_m1, wrap_v_00, wrap_v_p1, wrap_s_00
      use hydro_vars, only: set_Teff_info_for_eqns
      use hydro_riemann, only: do_uface_and_Pface, eval_Riemann_dudt_rhs, surface_column_pressure
      use hydro_rsp2, only: rsp2_flux_residual
      use reconstructed_face_support, only: &
         get_effective_gradr_factor_ad, get_Lrad_per_gradT_face_ad, &
         get_reconstructed_face_eos_kap_ad
      use star_utils, only: get_Cp_face, get_dke_dt_dpe_dt, get_grada_face, &
         get_gradr_face, get_kap_face, get_Peos_face, get_rho_face, &
         get_scale_height_face, get_T_face, get_mlt_vc_start
      use utils_lib, only: folder_exists, is_bad, mkdir

      implicit none

      private
      public :: star_LNA_problem
      public :: star_LNA_var_map
      public :: star_LNA_matrix
      public :: check_star_LNA_model
      public :: setup_star_LNA_problem
      public :: report_star_LNA_setup
      public :: assemble_density_rows
      public :: assemble_radius_rows
      public :: assemble_momentum_rows
      public :: assemble_energy_rows
      public :: assemble_luminosity_rows
      public :: assemble_rsp2_turbulent_rows
      public :: assemble_tdc_turbulent_rows
      public :: write_star_LNA_matrix_summary
      public :: solve_star_LNA
      public :: free_star_LNA_problem
      public :: star_LNA_L_conv_ad

      integer, parameter :: lna_var_lnd = 1
      integer, parameter :: lna_var_lnR = 2
      integer, parameter :: lna_var_v = 3
      integer, parameter :: lna_var_u = 4
      integer, parameter :: lna_var_lnT = 5
      integer, parameter :: lna_var_L = 6
      integer, parameter :: lna_var_w = 7
      integer, parameter :: lna_var_Y = 8

      integer, parameter :: lna_eq_density = 1
      integer, parameter :: lna_eq_radius = 2
      integer, parameter :: lna_eq_zero_velocity = 3
      integer, parameter :: lna_eq_momentum = 4
      integer, parameter :: lna_eq_surface_momentum = 5
      integer, parameter :: lna_eq_surface_pressure = 6
      integer, parameter :: lna_eq_surface_fixed_velocity = 7
      integer, parameter :: lna_eq_energy = 8
      integer, parameter :: lna_eq_luminosity_rsp_surface = 9
      integer, parameter :: lna_eq_luminosity_tdc = 11
      integer, parameter :: lna_eq_luminosity_frozen_flux = 12
      integer, parameter :: lna_eq_surface_temperature = 13
      integer, parameter :: lna_eq_temperature_gradient = 14
      integer, parameter :: lna_eq_rsp2_turbulent_energy = 15
      integer, parameter :: lna_eq_rsp2_zero_w = 16
      integer, parameter :: lna_eq_rsp2_flux = 17
      integer, parameter :: lna_eq_tdc_velocity = 18
      integer, parameter :: lna_eq_tdc_zero_w = 19
      integer, parameter :: lna_eq_mlt_static_temperature_gradient = 20
      integer, parameter :: num_lna_equations = lna_eq_mlt_static_temperature_gradient

      integer, parameter :: star_LNA_max_inverse_iterations = 8
      integer, parameter :: star_LNA_max_refinement_iterations = 4
      ! Refine poorly resolved eigenvectors before changing their eigenvalues.
      real(dp), parameter :: star_LNA_max_residual_for_newton = 1d-1
      real(dp), parameter :: star_LNA_max_normwise_residual_for_newton = 1d-6

      character(len=1), parameter :: star_LNA_backslash = achar(92)

      type star_LNA_var_map
         integer :: nz = 0
         integer :: nvar_per_zone = 0
         integer :: nvar_total = 0
         logical :: Riemann_Pturb = .false.
         integer, allocatable :: var_id(:)
      end type star_LNA_var_map

      type star_LNA_matrix
         integer :: n = 0
         real(dp), allocatable :: A(:,:)
         real(dp), allocatable :: B(:,:)
      end type star_LNA_matrix

      type star_LNA_problem
         type(star_LNA_var_map) :: map
         type(star_LNA_matrix) :: mtx
         integer, allocatable :: eq_id(:)
      end type star_LNA_problem

      contains

      ! Model setup checks.
      subroutine check_star_LNA_model(s, ierr)
         type(star_info), pointer :: s
         integer, intent(out) :: ierr
         integer :: largest_active_kick_mode

         ierr = 0

         ! LNA can be requested before the first call to hydro_eqns.
         select case (trim(s% energy_eqn_option))
         case ('eps_grav')
            s% eps_grav_form_for_energy_eqn = .true.
         case ('dedt')
            s% eps_grav_form_for_energy_eqn = .false.
         case default
            write(*,'(a)') 'Invalid choice for energy_eqn_option in star_LNA.'
            ierr = -1
            return
         end select

         call check_static_star_LNA_background(s, ierr)
         if (ierr /= 0) return

         ! The Riemann face state includes every active turbulent pressure.
         if (s% u_flag .and. .not. s% star_LNA_perturb_turbulent_pressure .and. &
               ((s% RSP2_flag .and. s% RSP2_alfap /= 0d0 .and. &
                  s% mixing_length_alpha /= 0d0) .or. &
               s% mlt_Pturb_factor > 0d0)) then
            write(*,'(a)') &
               'u_flag star_LNA requires turbulent pressure perturbations for this background.'
            ierr = -1
            return
         end if

         if (s% rotation_flag) then
            write(*,'(a)') 'star_LNA does not support rotation perturbations.'
            ierr = -1
            return
         end if

         if (s% RTI_flag) then
            write(*,'(a)') 'star_LNA does not support RTI perturbations.'
            ierr = -1
            return
         end if

         if (s% use_mass_corrections) then
            write(*,'(a)') 'star_LNA does not support mass corrections.'
            ierr = -1
            return
         end if

         if (s% use_other_momentum .or. s% use_other_momentum_implicit) then
            write(*,'(a)') 'star_LNA does not support other_momentum hooks.'
            ierr = -1
            return
         end if

         if (s% use_other_pressure) then
            write(*,'(a)') 'star_LNA does not support other_pressure hooks.'
            ierr = -1
            return
         end if

         if (s% use_compression_outer_BC) then
            write(*,'(a)') 'star_LNA does not support the compression outer BC.'
            ierr = -1
            return
         end if

         if (s% use_fixed_vsurf_outer_BC .and. s% comoving_atmosphere_mass > 0d0) then
            write(*,'(a)') 'A comoving atmosphere is incompatible with use_fixed_vsurf_outer_BC.'
            ierr = -1
            return
         end if

         if (s% use_other_surface_PT) then
            write(*,'(a)') 'star_LNA does not support other_surface_PT hooks.'
            ierr = -1
            return
         end if

         if (s% drag_coefficient > 0d0 .or. s% v_drag_factor > 0d0) then
            write(*,'(a)') 'star_LNA does not support velocity drag.'
            ierr = -1
            return
         end if

         if (s% eps_grav_form_for_energy_eqn .and. .not. s% RSP2_flag) then
            write(*,'(a)') 'star_LNA requires the dE/dt energy equation form without RSP2.'
            ierr = -1
            return
         end if

         if (s% eps_grav_form_for_energy_eqn .and. s% use_other_eps_grav) then
            write(*,'(a)') 'star_LNA does not support other_eps_grav hooks.'
            ierr = -1
            return
         end if

         if (s% constant_L) then
            write(*,'(a)') 'star_LNA does not support constant_L.'
            ierr = -1
            return
         end if

         if (s% star_LNA_num_modes < 1) then
            write(*,'(a)') 'star_LNA_num_modes must be >= 1.'
            ierr = -1
            return
         end if

         if (s% star_LNA_min_mode_frequency_uHz < 0d0) then
            write(*,'(a)') 'star_LNA_min_mode_frequency_uHz must be >= 0.'
            ierr = -1
            return
         end if

         if (s% star_LNA_max_abs_mode_eta < 0d0) then
            write(*,'(a)') 'star_LNA_max_abs_mode_eta must be >= 0.'
            ierr = -1
            return
         end if

         if (s% star_LNA_max_eigenvector_residual <= 0d0 .or. &
               is_bad(s% star_LNA_max_eigenvector_residual)) then
            write(*,'(a)') 'star_LNA_max_eigenvector_residual must be > 0.'
            ierr = -1
            return
         end if

         if (s% star_LNA_set_initial_velocity) then
            if (.not. (s% v_flag .or. s% u_flag)) then
               write(*,'(a)') &
                  'star_LNA_set_initial_velocity requires v_flag or u_flag hydrodynamics.'
               write(*,'(a)') &
                  'The LNA solve can run without hydrodynamics, but the velocity kick requires a hydro variable.'
               ierr = -1
               return
            end if

            if (s% star_LNA_kick_normalization /= 'surface' .and. s% star_LNA_kick_normalization /= 'peak') then
               write(*,'(a)') "star_LNA_kick_normalization must be 'surface' or 'peak'."
               ierr = -1
               return
            end if

            if (s% use_fixed_vsurf_outer_BC .and. &
                  (s% star_LNA_kick_normalization /= 'peak' .or. s% fixed_vsurf /= 0d0)) then
               write(*,'(a)') "A fixed surface requires fixed_vsurf = 0 and star_LNA_kick_normalization = 'peak'."
               ierr = -1
               return
            end if

            if (s% star_LNA_mode_for_period < 0 .or. &
                  s% star_LNA_mode_for_period >= s% star_LNA_num_modes) then
               write(*,'(a,i0,a,i0)') 'star_LNA_mode_for_period = ', &
                  s% star_LNA_mode_for_period, &
                  ' but star_LNA_num_modes = ', s% star_LNA_num_modes
               ierr = -1
               return
            end if

            if (s% star_LNA_kick_mode_1 < 1) then
               write(*,'(a,i0)') 'star_LNA_kick_mode_1 must be >= 1; got ', &
                  s% star_LNA_kick_mode_1
               ierr = -1
               return
            end if

            if (s% star_LNA_kick_mode_2 < 0) then
               write(*,'(a,i0)') 'star_LNA_kick_mode_2 must be >= 0; got ', &
                  s% star_LNA_kick_mode_2
               ierr = -1
               return
            end if

            if (s% star_LNA_kick_mode_3 < 0) then
               write(*,'(a,i0)') 'star_LNA_kick_mode_3 must be >= 0; got ', &
                  s% star_LNA_kick_mode_3
               ierr = -1
               return
            end if

            if (s% star_LNA_kick_fraction_1 < 0d0 .or. &
                  s% star_LNA_kick_fraction_2 < 0d0 .or. &
                  s% star_LNA_kick_fraction_3 < 0d0) then
               write(*,'(a)') 'star_LNA kick fractions must be nonnegative.'
               ierr = -1
               return
            end if

            largest_active_kick_mode = s% star_LNA_kick_mode_1
            if (s% star_LNA_kick_mode_2 > 0 .and. s% star_LNA_kick_fraction_2 > 0d0) &
               largest_active_kick_mode = max(largest_active_kick_mode, s% star_LNA_kick_mode_2)
            if (s% star_LNA_kick_mode_3 > 0 .and. s% star_LNA_kick_fraction_3 > 0d0) &
               largest_active_kick_mode = max(largest_active_kick_mode, s% star_LNA_kick_mode_3)
            if (largest_active_kick_mode > s% star_LNA_num_modes) then
               write(*,'(a,i0,a,i0)') 'largest star_LNA kick mode is ', &
                  largest_active_kick_mode, &
                  ' but star_LNA_num_modes = ', s% star_LNA_num_modes
               ierr = -1
               return
            end if

            if (s% star_LNA_kick_fraction_1 + &
                  merge(s% star_LNA_kick_fraction_2, 0d0, &
                     s% star_LNA_kick_mode_2 > 0) + &
                  merge(s% star_LNA_kick_fraction_3, 0d0, &
                     s% star_LNA_kick_mode_3 > 0) <= 0d0) then
               write(*,'(a)') 'at least one active star_LNA kick fraction must be positive.'
               ierr = -1
               return
            end if
         end if

         select case (trim(s% star_LNA_solver))
         case ('dense', 'inverse_iteration')
         case ('contour')
            if (s% star_LNA_max_mode_frequency_uHz < 0d0 .or. &
                  (s% star_LNA_max_mode_frequency_uHz > 0d0 .and. &
                   s% star_LNA_max_mode_frequency_uHz <= s% star_LNA_min_mode_frequency_uHz) .or. &
                  is_bad(s% star_LNA_min_mode_frequency_uHz) .or. is_bad(s% star_LNA_max_mode_frequency_uHz) .or. &
                  is_bad(s% star_LNA_max_abs_mode_eta) .or. is_bad(s% star_LNA_min_first_mode_eta) .or. &
                  is_bad(s% star_LNA_min_mode_eta)) then
               write(*,'(a)') 'star_LNA: contour requires finite bounds and max frequency = 0 or greater than min frequency.'
               ierr = -1
               return
            end if
         case default
            write(*,'(a)') 'star_LNA_solver must be ''dense'', ''inverse_iteration'' or ''contour''.'
            ierr = -1
            return
         end select

         select case (trim(s% star_LNA_convection_treatment))
         case ('perturbed', 'frozen', 'frozen_flux', 'mlt_static')
         case default
            write(*,'(a)') &
               'star_LNA_convection_treatment must be ''perturbed'', ' // &
               '''frozen'', ''frozen_flux'', or ''mlt_static''.'
            ierr = -1
            return
         end select

         if (trim(s% star_LNA_convection_treatment) == 'mlt_static' .and. &
               (s% RSP2_flag .or. s% MLT_option == 'TDC')) then
            write(*,'(a)') &
               'star_LNA mlt_static requires an MLT background without TDC or RSP2.'
            ierr = -1
            return
         end if

         if (s% RSP2_flag .and. &
               trim(s% star_LNA_convection_treatment) /= 'perturbed') then
            write(*,'(a)') 'RSP2 star_LNA requires perturbed convection.'
            ierr = -1
            return
         end if

         if (s% RSP2_flag .and. .not. s% star_LNA_include_rsp2) then
            write(*,'(a)') 'RSP2 models require star_LNA_include_rsp2 = .true.'
            ierr = -1
            return
         end if

         if (s% RSP2_flag .and. .not. s% star_LNA_perturb_turbulent_energy) then
            write(*,'(a)') &
               'RSP2 models require star_LNA_perturb_turbulent_energy = .true.'
            ierr = -1
            return
         end if

      end subroutine check_star_LNA_model


      subroutine check_static_star_LNA_background(s, ierr)
         type(star_info), pointer :: s
         integer, intent(out) :: ierr

         ierr = 0

         if (s% mstar_dot /= 0d0) then
            write(*,'(a)') 'star_LNA requires mstar_dot = 0.'
            ierr = -1
            return
         end if
      end subroutine check_static_star_LNA_background

      ! Problem setup and dense matrix allocation.
      subroutine setup_star_LNA_problem(s, problem, ierr)
         type(star_info), pointer :: s
         type(star_LNA_problem), intent(out) :: problem
         integer, intent(out) :: ierr

         ierr = 0
         call setup_star_LNA_var_map(s, problem% map, ierr)
         if (ierr /= 0) return

         call setup_star_LNA_equation_map(s, problem, ierr)
         if (ierr /= 0) then
            call free_star_LNA_problem(problem)
            return
         end if

         call allocate_star_LNA_matrix(problem% map, problem% mtx, ierr)
         if (ierr /= 0) call free_star_LNA_problem(problem)
      end subroutine setup_star_LNA_problem


      subroutine setup_star_LNA_var_map(s, map, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(out) :: map
         integer, intent(out) :: ierr
         integer :: iv, k

         ierr = 0
         map%nz = s% nz
         map%Riemann_Pturb = s% u_flag .and. s% mlt_Pturb_factor > 0d0
         if (s% star_LNA_T_inner > 0d0) then
            map%nz = 0
            do k = 1, s% nz
               if (s% T(k) > s% star_LNA_T_inner) exit
               map%nz = k
            end do
            if (map%nz < 2) then
               write(*,'(a,1pe14.6)') &
                  'star_LNA_T_inner leaves fewer than two active zones: ', &
                  s% star_LNA_T_inner
               ierr = -1
               return
            end if
         end if
         map%nvar_per_zone = 5
         if (s% RSP2_flag) then
            map%nvar_per_zone = map%nvar_per_zone + 2
         else if (tdc_lna_active(s)) then
            map%nvar_per_zone = map%nvar_per_zone + 1
         end if
         map%nvar_total = map%nz*map%nvar_per_zone

         allocate(map%var_id(map%nvar_per_zone), stat=ierr)
         if (ierr /= 0) return

         iv = 0
         call add_var(lna_var_lnd)
         call add_var(lna_var_lnR)
         if (s% u_flag) then
            call add_var(lna_var_u)
         else
            call add_var(lna_var_v)
         end if
         call add_var(lna_var_lnT)
         call add_var(lna_var_L)
         if (s% RSP2_flag) then
            call add_var(lna_var_w)
            call add_var(lna_var_Y)
         else if (tdc_lna_active(s)) then
            call add_var(lna_var_w)
         end if

         contains

         subroutine add_var(var_id)
            integer, intent(in) :: var_id
            iv = iv + 1
            map%var_id(iv) = var_id
         end subroutine add_var
      end subroutine setup_star_LNA_var_map


      subroutine setup_star_LNA_equation_map(s, problem, ierr)
         type(star_info), pointer :: s
         type(star_LNA_problem), intent(inout) :: problem
         integer, intent(out) :: ierr
         integer :: eq_id, iv, k, row, var_id

         ierr = 0
         allocate(problem% eq_id(problem% map% nvar_total), stat=ierr)
         if (ierr /= 0) return

         do k = 1, problem% map% nz
            do iv = 1, problem% map% nvar_per_zone
               var_id = problem% map% var_id(iv)
               row = matrix_index(problem% map, k, var_id)
               eq_id = equation_id_for_star_LNA(s, k, var_id)
               if (row <= 0 .or. eq_id <= 0) then
                  write(*,'(a,2(i0,1x))') &
                     'star_LNA failed to identify equation for k and variable: ', k, var_id
                  ierr = -1
                  return
               end if
               problem% eq_id(row) = eq_id
            end do
         end do
      end subroutine setup_star_LNA_equation_map


      integer function equation_id_for_star_LNA(s, k, var_id) result(eq_id)
         type(star_info), pointer :: s
         integer, intent(in) :: k, var_id

         eq_id = 0
         select case (var_id)
         case (lna_var_lnd)
            eq_id = lna_eq_density
         case (lna_var_lnR)
            if (force_zero_velocity_for_star_LNA(s, k)) then
               eq_id = lna_eq_zero_velocity
            else
               eq_id = lna_eq_radius
            end if
         case (lna_var_v, lna_var_u)
            if (k > 1) then
               eq_id = lna_eq_momentum
            else if (s% use_fixed_vsurf_outer_BC) then
               eq_id = lna_eq_surface_fixed_velocity
            else if (use_surface_momentum_row_for_star_LNA(s)) then
               eq_id = lna_eq_surface_momentum
            else
               eq_id = lna_eq_surface_pressure
            end if
         case (lna_var_lnT)
            eq_id = lna_eq_energy
         case (lna_var_L)
            if (use_rsp_lsurf_row_for_star_LNA(s, k)) then
               eq_id = lna_eq_luminosity_rsp_surface
            else if (tdc_lna_active(s) .and. k > 1) then
               eq_id = lna_eq_luminosity_tdc
            else if (frozen_flux_lna_active(s) .and. k > 1) then
               eq_id = lna_eq_luminosity_frozen_flux
            else if (k == 1) then
               eq_id = lna_eq_surface_temperature
            else if (trim(s% star_LNA_convection_treatment) == 'mlt_static') then
               eq_id = lna_eq_mlt_static_temperature_gradient
            else
               eq_id = lna_eq_temperature_gradient
            end if
         case (lna_var_w)
            if (s% RSP2_flag) then
               if (rsp2_forces_non_turbulent_cell(s, k)) then
                  eq_id = lna_eq_rsp2_zero_w
               else
                  eq_id = lna_eq_rsp2_turbulent_energy
               end if
            else if (tdc_zero_w_for_star_LNA(s, k)) then
               eq_id = lna_eq_tdc_zero_w
            else
               eq_id = lna_eq_tdc_velocity
            end if
         case (lna_var_Y)
            eq_id = lna_eq_rsp2_flux
         end select
      end function equation_id_for_star_LNA


      subroutine allocate_star_LNA_matrix(map, mtx, ierr)
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(out) :: mtx
         integer, intent(out) :: ierr

         ierr = 0
         mtx%n = map%nvar_total
         allocate(mtx%A(mtx%n, mtx%n), mtx%B(mtx%n, mtx%n), stat=ierr)
         if (ierr /= 0) then
            write(*,'(a,i0,a)') &
               'star_LNA failed to allocate dense A/B matrices with dimension ', &
               mtx%n, '.'
            return
         end if
         mtx%A = 0d0
         mtx%B = 0d0
      end subroutine allocate_star_LNA_matrix

      ! Matrix row assembly.
      !
      ! The generalized problem is
      !
      !   A*x = sigma*B*x
      !
      ! Algebraic rows write only A. Dynamic rows put the static RHS
      ! perturbation in A and the time derivative inertia in B.

      ! Equation:
      !   rho_k*DeltaV_k = dm_k
      !
      ! Linearized form:
      !   delta ln(rho_k) + delta ln(DeltaV_k) = 0
      !
      ! Matrix:
      !   A(row,:) receives the AD partials of ln(rho_k) + ln(DeltaV_k).
      !   B(row,:) is unchanged because this is an algebraic closure.
      subroutine assemble_density_rows(s, map, mtx, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(inout) :: mtx
         integer, intent(out) :: ierr
         integer :: k, row
         type(auto_diff_real_star_order1) :: cell_volume_ad, density_resid_ad

         ierr = 0
         do k = 1, map%nz
            row = matrix_index(map, k, lna_var_lnd)
            if (row <= 0) then
               write(*,'(a,i0)') 'star_LNA density row is missing a variable at k = ', k
               ierr = -1
               return
            end if

            call cell_volume_for_star_LNA(s, k, cell_volume_ad, ierr)
            if (ierr /= 0) return

            density_resid_ad = wrap_lnd_00(s, k) + log(cell_volume_ad)
            call add_ad_partials_to_A(map, mtx, row, k, 1d0, density_resid_ad, ierr)
            if (ierr /= 0) return
         end do
      end subroutine assemble_density_rows


      subroutine cell_volume_for_star_LNA(s, k, cell_volume_ad, ierr)
         type(star_info), pointer :: s
         integer, intent(in) :: k
         type(auto_diff_real_star_order1), intent(out) :: cell_volume_ad
         integer, intent(out) :: ierr
         type(auto_diff_real_star_order1) :: r_outer_ad, r_inner_ad

         ierr = 0
         r_outer_ad = wrap_r_00(s, k)
         r_inner_ad = wrap_r_p1(s, k)
         cell_volume_ad = (4d0*pi/3d0)* &
            (r_outer_ad*r_outer_ad*r_outer_ad - r_inner_ad*r_inner_ad*r_inner_ad)

         if (cell_volume_ad%val <= 0d0) then
            write(*,'(a,i0,1pe14.6)') &
               'star_LNA found nonpositive cell volume at k = ', k, cell_volume_ad%val
            ierr = -1
            return
         end if
      end subroutine cell_volume_for_star_LNA


      ! Equation:
      !   d lnR_k/dt = v_face,k/r_k
      !
      ! Linearized form:
      !   delta(v_face,k/r_k) = sigma*delta lnR_k
      !
      ! Matrix:
      !   A(row,:) receives the AD partials of v_face,k/r_k.
      !   B(row,lnR_k) = 1.
      !   Cells with constrained velocity use the algebraic row delta velocity_k = 0.
      subroutine assemble_radius_rows(s, map, mtx, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(inout) :: mtx
         integer, intent(out) :: ierr
         integer :: k, row, col_lnR, col_velocity, velocity_var
         type(auto_diff_real_star_order1) :: dlnR_dt

         ierr = 0
         velocity_var = velocity_var_for_star_LNA(map)
         do k = 1, map%nz
            row = matrix_index(map, k, lna_var_lnR)
            col_lnR = matrix_index(map, k, lna_var_lnR)
            col_velocity = matrix_index(map, k, velocity_var)
            if (row <= 0 .or. col_lnR <= 0 .or. col_velocity <= 0) then
               write(*,'(a,i0)') 'star_LNA radius row is missing a variable at k = ', k
               ierr = -1
               return
            end if

            if (force_zero_velocity_for_star_LNA(s, k)) then
               mtx%A(row, col_velocity) = 1d0
            else
               if (s% r(k) <= 0d0) then
                  write(*,'(a,i0)') 'star_LNA found nonpositive radius at k = ', k
                  ierr = -1
                  return
               end if

               dlnR_dt = wrap_v_00(s, k)/s% r(k)
               call add_ad_partials_to_A(map, mtx, row, k, 1d0, dlnR_dt, ierr)
               if (ierr /= 0) return
               mtx%B(row, col_lnR) = 1d0
            end if
         end do
      end subroutine assemble_radius_rows


      ! Face velocity equation:
      !   dv_k/dt = grav_k + Uq_k
      !             - (DeltaPtot_k + DeltaPmlt_turb_k)/(dm_face_k/A_k)
      ! With u_flag, use the cell-centered Riemann momentum equation instead.
      !
      ! Linearized form:
      !   delta(RHS_k) = sigma*delta velocity_k
      !
      ! Matrix:
      !   A(row,:) receives the AD partials of RHS_k.
      !   B(row,velocity_k) = 1.
      !   The surface row may instead impose a pressure or fixed velocity BC.
      subroutine assemble_momentum_rows(s, map, mtx, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(inout) :: mtx
         integer, intent(out) :: ierr
         integer :: k, row, col_velocity, velocity_var
         type(auto_diff_real_star_order1) :: velocity_rhs_ad

         ierr = 0
         velocity_var = velocity_var_for_star_LNA(map)
         do k = 1, map%nz
            row = matrix_index(map, k, velocity_var)
            col_velocity = matrix_index(map, k, velocity_var)
            if (row <= 0 .or. col_velocity <= 0) then
               write(*,'(a,i0)') 'star_LNA momentum row is missing a variable at k = ', k
               ierr = -1
               return
            end if

            if (k == 1) then
               call assemble_surface_velocity_row(s, map, mtx, row, col_velocity, ierr)
               if (ierr /= 0) return
               cycle
            end if

            call momentum_rhs_for_star_LNA(s, k, velocity_rhs_ad, ierr)
            if (ierr /= 0) return
            call add_ad_partials_to_A(map, mtx, row, k, 1d0, velocity_rhs_ad, ierr)
            if (ierr /= 0) return
            mtx%B(row, col_velocity) = 1d0
         end do
      end subroutine assemble_momentum_rows


      ! Surface momentum form mirrors the interior equation with
      !   DeltaPtot_1 = P_bc - Ptot_1.
      ! If the active outer BC is not a momentum row, star_LNA imposes the
      ! algebraic pressure boundary delta(lnP_bc - lnPeos_1) = 0.
      subroutine assemble_surface_velocity_row(s, map, mtx, row, col_velocity, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(inout) :: mtx
         integer, intent(in) :: row, col_velocity
         integer, intent(out) :: ierr
         type(auto_diff_real_star_order1) :: &
            P_bc_ad, lnP_bc_ad, resid_ad, velocity_rhs_ad

         ierr = 0

         if (s% use_fixed_vsurf_outer_BC) then
            mtx%A(row, col_velocity) = 1d0
            return
         end if

         call surface_P_bc_for_star_LNA(s, P_bc_ad, lnP_bc_ad, ierr)
         if (ierr /= 0) return

         if (use_surface_momentum_row_for_star_LNA(s)) then
            call surface_momentum_rhs_for_star_LNA(s, P_bc_ad, velocity_rhs_ad, ierr)
            if (ierr /= 0) return
            call add_ad_partials_to_A(map, mtx, row, 1, 1d0, velocity_rhs_ad, ierr)
            if (ierr /= 0) return
            mtx%B(row, col_velocity) = 1d0
            if (s% comoving_atmosphere_mass > 0d0) &
               mtx%B(row, col_velocity) = 1d0 + s% comoving_atmosphere_mass/s% dm(1)
         else
            resid_ad = lnP_bc_ad - wrap_lnPeos_00(s, 1)
            call add_ad_partials_to_A(map, mtx, row, 1, 1d0, resid_ad, ierr)
            if (ierr /= 0) return
         end if
      end subroutine assemble_surface_velocity_row


      logical function use_surface_momentum_row_for_star_LNA(s) result(use_momentum_row)
         type(star_info), pointer :: s

         use_momentum_row = s% use_momentum_outer_BC .or. &
            s% use_zero_Pgas_outer_BC .or. s% use_fixed_Psurf_outer_BC
      end function use_surface_momentum_row_for_star_LNA


      ! Interior momentum RHS in acceleration units. The face-velocity path
      ! follows hydro_momentum.get1_momentum_eqn; u_flag reuses
      ! hydro_riemann.eval_Riemann_dudt_rhs.
      subroutine momentum_rhs_for_star_LNA(s, k, velocity_rhs_ad, ierr)
         type(star_info), pointer :: s
         integer, intent(in) :: k
         type(auto_diff_real_star_order1), intent(out) :: velocity_rhs_ad
         integer, intent(out) :: ierr
         type(auto_diff_real_star_order1) :: grav_ad, area_ad, dm_div_A_ad, &
            dPtot_ad, d_mlt_Pturb_ad, Uq_ad, P_surf_ad, conv_vel_ad

         ierr = 0

         if (s% u_flag) then
            P_surf_ad = 0d0
            conv_vel_ad = get_mlt_vc_start(s,k)
            if (tdc_lna_active(s)) call tdc_conv_vel_for_star_LNA(s, k, conv_vel_ad)
            ! Omit finite-step centering and add the static LNA Uq below.
            call eval_Riemann_dudt_rhs( &
               s, k, P_surf_ad, use_time_centering=.false., &
               include_tdc_Uq=.false., dudt_expected_ad=velocity_rhs_ad, ierr=ierr, &
               mlt_vc_ad=conv_vel_ad)
            if (ierr /= 0) return
            call Uq_cell_for_star_LNA(s, k, Uq_ad, ierr)
            if (ierr /= 0) return
            velocity_rhs_ad = velocity_rhs_ad + Uq_ad
            return
         end if

         call star_LNA_HSE_grav_term(s, k, grav_ad, area_ad, ierr)
         if (ierr /= 0) return
         dm_div_A_ad = star_LNA_dm_face(s, k)/area_ad

         call dPtot_face_for_star_LNA(s, k, dPtot_ad, ierr)
         if (ierr /= 0) return
         call d_mlt_Pturb_face_for_star_LNA(s, k, d_mlt_Pturb_ad)

         call Uq_face_for_star_LNA(s, k, Uq_ad, ierr)
         if (ierr /= 0) return

         velocity_rhs_ad = grav_ad + Uq_ad - &
            (dPtot_ad + d_mlt_Pturb_ad)/dm_div_A_ad
      end subroutine momentum_rhs_for_star_LNA


      subroutine surface_momentum_rhs_for_star_LNA(s, P_bc_ad, velocity_rhs_ad, ierr)
         type(star_info), pointer :: s
         type(auto_diff_real_star_order1), intent(in) :: P_bc_ad
         type(auto_diff_real_star_order1), intent(out) :: velocity_rhs_ad
         integer, intent(out) :: ierr
         type(auto_diff_real_star_order1) :: grav_ad, area_ad, dm_div_A_ad, &
            Ptot00_ad, dPtot_ad, d_mlt_Pturb_ad, Uq_ad

         ierr = 0
         if (s% u_flag) then
            call eval_Riemann_dudt_rhs( &
               s, 1, P_bc_ad, use_time_centering=.false., &
               include_tdc_Uq=.false., dudt_expected_ad=velocity_rhs_ad, ierr=ierr)
            if (ierr /= 0) return
            call Uq_cell_for_star_LNA(s, 1, Uq_ad, ierr)
            if (ierr /= 0) return
            velocity_rhs_ad = velocity_rhs_ad + Uq_ad
            return
         end if

         call star_LNA_HSE_grav_term(s, 1, grav_ad, area_ad, ierr)
         if (ierr /= 0) return
         dm_div_A_ad = star_LNA_dm_face(s, 1)/area_ad

         call Ptot_for_star_LNA(s, 1, Ptot00_ad, ierr)
         if (ierr /= 0) return
         dPtot_ad = P_bc_ad - Ptot00_ad
         call d_mlt_Pturb_face_for_star_LNA(s, 1, d_mlt_Pturb_ad)

         call Uq_face_for_star_LNA(s, 1, Uq_ad, ierr)
         if (ierr /= 0) return

         velocity_rhs_ad = grav_ad + Uq_ad - &
            (dPtot_ad + d_mlt_Pturb_ad)/dm_div_A_ad
      end subroutine surface_momentum_rhs_for_star_LNA


      subroutine dPtot_face_for_star_LNA(s, k, dPtot_ad, ierr)
         type(star_info), pointer :: s
         integer, intent(in) :: k
         type(auto_diff_real_star_order1), intent(out) :: dPtot_ad
         integer, intent(out) :: ierr
         type(auto_diff_real_star_order1) :: Ptot00_ad, Ptotm1_ad

         ierr = 0
         call Ptot_for_star_LNA(s, k, Ptot00_ad, ierr)
         if (ierr /= 0) return
         call Ptot_for_star_LNA(s, k - 1, Ptotm1_ad, ierr)
         if (ierr /= 0) return
         Ptotm1_ad = shift_m1(Ptotm1_ad)
         dPtot_ad = Ptotm1_ad - Ptot00_ad
      end subroutine dPtot_face_for_star_LNA


      real(dp) function star_LNA_dm_face(s, k) result(dm_face)
         type(star_info), pointer :: s
         integer, intent(in) :: k

         if (s% use_mass_corrections) then
            if (k > 1) then
               dm_face = 0.5d0*( &
                  s% dm(k)*s% mass_correction(k) + &
                  s% dm(k - 1)*s% mass_correction(k - 1))
            else
               dm_face = 0.5d0*s% dm(k)*s% mass_correction(k)
            end if
         else if (k > 1) then
            dm_face = 0.5d0*(s% dm(k) + s% dm(k - 1))
         else
            dm_face = 0.5d0*s% dm(k)
         end if
      end function star_LNA_dm_face


      subroutine surface_P_bc_for_star_LNA(s, P_bc_ad, lnP_bc_ad, ierr)
         type(star_info), pointer :: s
         type(auto_diff_real_star_order1), intent(out) :: P_bc_ad, lnP_bc_ad
         integer, intent(out) :: ierr

         if (s% comoving_atmosphere_mass /= 0d0) then
            call surface_column_pressure(s, .true., P_bc_ad, ierr)
            if (ierr /= 0) return
            lnP_bc_ad = log(P_bc_ad)
            return
         end if

         if (s% use_zero_Pgas_outer_BC) then
            call constant_surface_P_bc_for_star_LNA(Radiation_Pressure(s% T_start(1)), P_bc_ad, lnP_bc_ad)
            ierr = 0
            return
         end if

         if (s% use_fixed_Psurf_outer_BC) then
            call constant_surface_P_bc_for_star_LNA(s% fixed_Psurf, P_bc_ad, lnP_bc_ad)
            ierr = 0
            return
         end if

         call atmosphere_surface_P_bc_for_star_LNA(s, P_bc_ad, lnP_bc_ad, ierr)
      end subroutine surface_P_bc_for_star_LNA


      subroutine constant_surface_P_bc_for_star_LNA(P_bc, P_bc_ad, lnP_bc_ad)
         real(dp), intent(in) :: P_bc
         type(auto_diff_real_star_order1), intent(out) :: P_bc_ad, lnP_bc_ad

         P_bc_ad = P_bc
         lnP_bc_ad = log(P_bc)
      end subroutine constant_surface_P_bc_for_star_LNA


      subroutine atmosphere_surface_P_bc_for_star_LNA(s, P_bc_ad, lnP_bc_ad, ierr)
         type(star_info), pointer :: s
         type(auto_diff_real_star_order1), intent(out) :: P_bc_ad, lnP_bc_ad
         integer, intent(out) :: ierr
         real(dp) :: r, L, Teff, lnT_surf, lnP_surf, P_surf, P_bc, &
            dlnTsurf_dL, dlnTsurf_dlnR, dlnTsurf_dlnM, dlnTsurf_dlnkap, &
            dlnPsurf_dL, dlnPsurf_dlnR, dlnPsurf_dlnM, dlnPsurf_dlnkap, &
            dlnP_bc_dlnd, dlnP_bc_dlnT, dlnP_bc_dL, dlnP_bc_dlnR, &
            dlnkap_dlnd, dlnkap_dlnT, dP0, dP0_dlnR, &
            dlnP_bc_dlnPsurf, dlnP_bc_dP0, Prad_bc
         logical :: offset_P_to_cell_center
         logical, parameter :: skip_partials = .false.
         logical, parameter :: need_P_surf = .true.
         logical, parameter :: need_T_surf = .false.

         ierr = 0
         call set_Teff_info_for_eqns(s, skip_partials, &
            need_P_surf, need_T_surf, r, L, Teff, &
            lnT_surf, dlnTsurf_dL, dlnTsurf_dlnR, dlnTsurf_dlnM, dlnTsurf_dlnkap, &
            lnP_surf, dlnPsurf_dL, dlnPsurf_dlnR, dlnPsurf_dlnM, dlnPsurf_dlnkap, ierr)
         if (ierr /= 0) return

         P_surf = exp(lnP_surf)
         offset_P_to_cell_center = .not. s% use_momentum_outer_BC
         if (offset_P_to_cell_center) then
            dP0 = s% cgrav(1)*s% m_grav(1)*s% dm(1)/(8d0*pi*pow4(r))
            dP0_dlnR = -4d0*dP0
         else
            dP0 = 0d0
            dP0_dlnR = 0d0
         end if
         P_bc = P_surf + dP0

         dlnP_bc_dlnPsurf = P_surf/P_bc
         dlnP_bc_dP0 = 1d0/P_bc

         dlnkap_dlnd = s% d_opacity_dlnd(1)/s% opacity(1)
         dlnkap_dlnT = s% d_opacity_dlnT(1)/s% opacity(1)

         dlnP_bc_dlnd = dlnP_bc_dlnPsurf*dlnPsurf_dlnkap*dlnkap_dlnd
         dlnP_bc_dlnT = dlnP_bc_dlnPsurf*dlnPsurf_dlnkap*dlnkap_dlnT
         dlnP_bc_dL = dlnP_bc_dlnPsurf*dlnPsurf_dL
         dlnP_bc_dlnR = dlnP_bc_dlnPsurf*dlnPsurf_dlnR + dlnP_bc_dP0*dP0_dlnR

         if (s% use_momentum_outer_BC .and. s% floor_momentum_outer_BC_at_Prad) then
            Prad_bc = (crad/3d0)*pow4(exp(lnT_surf))
            if (P_bc < Prad_bc) then
               P_bc = Prad_bc
               s% P_surf = P_bc
               dlnP_bc_dlnd = 4d0*dlnTsurf_dlnkap*dlnkap_dlnd
               dlnP_bc_dlnT = 4d0*dlnTsurf_dlnkap*dlnkap_dlnT
               dlnP_bc_dL = 4d0*dlnTsurf_dL
               dlnP_bc_dlnR = 4d0*dlnTsurf_dlnR
            end if
         end if

         call wrap(P_bc_ad, P_bc, &
            0d0, P_bc*dlnP_bc_dlnd, 0d0, &
            0d0, P_bc*dlnP_bc_dlnT, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, P_bc*dlnP_bc_dlnR, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, P_bc*dlnP_bc_dL, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0)

         call wrap(lnP_bc_ad, log(P_bc), &
            0d0, dlnP_bc_dlnd, 0d0, &
            0d0, dlnP_bc_dlnT, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, dlnP_bc_dlnR, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, dlnP_bc_dL, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0)
      end subroutine atmosphere_surface_P_bc_for_star_LNA


      ! Equation:
      !   d e_eff,k/dt = -dL_k/dm + sources_k - dwork_k/dm
      !
      ! Linearized form:
      !   delta[-dL/dm + sources - dwork/dm] = sigma*delta e_eff
      !
      ! For the active MESA dedt total energy form before the P*d(1/rho)
      ! time centering branch, e_eff includes internal, turbulent, kinetic, and
      ! potential specific energy.  Around a static background the kinetic
      ! derivative vanishes, but keeping the MESA helper here preserves the
      ! correct linearization if the background has small nonzero velocities.
      !
      ! Matrix:
      !   A(row,:) receives the RHS AD partials.
      !   B(row,:) receives the AD partials of e_eff.
      subroutine assemble_energy_rows(s, map, mtx, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(inout) :: mtx
         integer, intent(out) :: ierr
         integer :: k, row
         type(auto_diff_real_star_order1) :: energy_rhs_ad, energy_inertia_ad

         ierr = 0
         do k = 1, map%nz
            row = matrix_index(map, k, lna_var_lnT)
            if (row <= 0) then
               write(*,'(a,i0)') 'star_LNA energy row is missing a variable at k = ', k
               ierr = -1
               return
            end if

            call energy_rhs_for_star_LNA(s, k, energy_rhs_ad, ierr)
            if (ierr /= 0) return
            call add_ad_partials_to_A(map, mtx, row, k, 1d0, energy_rhs_ad, ierr)
            if (ierr /= 0) return

            call energy_inertia_for_star_LNA(s, k, energy_inertia_ad, ierr)
            if (ierr /= 0) return
            call add_ad_partials_to_B(map, mtx, row, k, 1d0, energy_inertia_ad, ierr)
            if (ierr /= 0) return
         end do
      end subroutine assemble_energy_rows


      subroutine energy_rhs_for_star_LNA(s, k, energy_rhs_ad, ierr)
         type(star_info), pointer :: s
         integer, intent(in) :: k
         type(auto_diff_real_star_order1), intent(out) :: energy_rhs_ad
         integer, intent(out) :: ierr
         type(auto_diff_real_star_order1) :: dL_dm_ad, sources_ad, dwork_dm_ad

         ierr = 0
         call dL_dm_for_star_LNA(s, k, dL_dm_ad)
         call energy_sources_for_star_LNA(s, k, sources_ad, ierr)
         if (ierr /= 0) return
         call dwork_dm_for_star_LNA(s, k, dwork_dm_ad, ierr)
         if (ierr /= 0) return

         energy_rhs_ad = -dL_dm_ad + sources_ad - dwork_dm_ad
      end subroutine energy_rhs_for_star_LNA


      subroutine dL_dm_for_star_LNA(s, k, dL_dm_ad)
         type(star_info), pointer :: s
         integer, intent(in) :: k
         type(auto_diff_real_star_order1), intent(out) :: dL_dm_ad

         dL_dm_ad = (wrap_L_00(s, k) - wrap_L_p1(s, k))/s% dm(k)
      end subroutine dL_dm_for_star_LNA


      subroutine energy_sources_for_star_LNA(s, k, sources_ad, ierr)
         type(star_info), pointer :: s
         integer, intent(in) :: k
         type(auto_diff_real_star_order1), intent(out) :: sources_ad
         integer, intent(out) :: ierr
         type(auto_diff_real_star_order1) :: eps_nuc_ad, non_nuc_neu_ad, &
            extra_heat_ad, Eq_ad

         ierr = 0

         if (s% eps_nuc_factor == 0d0 .or. s% nonlocal_NiCo_decay_heat) then
            eps_nuc_ad = 0d0
         else if (s% op_split_burn .and. s% T_start(k) >= s% op_split_burn_min_T) then
            eps_nuc_ad = s% burn_avg_epsnuc(k)
         else
            eps_nuc_ad = 0d0
            eps_nuc_ad%val = s% eps_nuc(k)
            eps_nuc_ad%d1Array(i_lnd_00) = s% d_epsnuc_dlnd(k)
            eps_nuc_ad%d1Array(i_lnT_00) = s% d_epsnuc_dlnT(k)
         end if

         non_nuc_neu_ad = 0d0
         non_nuc_neu_ad%val = s% non_nuc_neu(k)
         non_nuc_neu_ad%d1Array(i_lnd_00) = s% d_nonnucneu_dlnd(k)
         non_nuc_neu_ad%d1Array(i_lnT_00) = s% d_nonnucneu_dlnT(k)

         extra_heat_ad = s% extra_heat(k) + s% irradiation_heat(k)

         call turbulent_viscous_heating_for_star_LNA(s, k, Eq_ad, ierr)
         if (ierr /= 0) return

         sources_ad = eps_nuc_ad - non_nuc_neu_ad + extra_heat_ad + Eq_ad
      end subroutine energy_sources_for_star_LNA


      ! Static pressure work row. The simple branch uses
      !   P_k*([A*v]_k - [A*v]_{k+1})/dm_k.
      ! The total-energy branch uses
      !   ([P*A*v]_k - [P*A*v]_{k+1})/dm_k.
      ! Terms proportional to delta(P)*A*v0 vanish on the static background.
      subroutine dwork_dm_for_star_LNA(s, k, dwork_dm_ad, ierr)
         type(star_info), pointer :: s
         integer, intent(in) :: k
         type(auto_diff_real_star_order1), intent(out) :: dwork_dm_ad
         integer, intent(out) :: ierr
         real(dp) :: P_cell, P_out, P_in
         type(auto_diff_real_star_order1) :: P_cell_ad, rho_face_ad, conv_vel_ad, P_bc_ad, lnP_bc_ad

         ierr = 0
         if (s% use_P_d_1_div_rho_form_of_work .or. s% eps_grav_form_for_energy_eqn) then
            call Ptot_for_star_LNA(s, k, P_cell_ad, ierr)
            if (ierr /= 0) return
            P_cell = P_cell_ad%val
            if (s% eps_grav_form_for_energy_eqn) P_cell = P_cell - s% Peos(k)
            if (s% mlt_Pturb_factor > 0d0 .and. k > 1) then
               conv_vel_ad = get_mlt_vc_start(s,k)
               if (tdc_lna_active(s)) call tdc_conv_vel_for_star_LNA(s, k, conv_vel_ad)
               rho_face_ad = get_rho_face(s, k)
               if (conv_vel_ad%val > 0d0) P_cell = P_cell + &
                  s% mlt_Pturb_factor*pow2(conv_vel_ad%val)*rho_face_ad%val/3d0
            end if
            if (k < s% nz) then
               dwork_dm_ad = 4d0*pi*P_cell*( &
                  s% r(k)*s% r(k)*wrap_v_00(s, k) - &
                  s% r(k + 1)*s% r(k + 1)*wrap_v_p1(s, k))/s% dm(k)
            else
               dwork_dm_ad = &
                  4d0*pi*P_cell*s% r(k)*s% r(k)*wrap_v_00(s, k)/s% dm(k)
            end if
            return
         end if

         if (k == 1 .and. .not. s% use_fixed_vsurf_outer_BC .and. use_surface_momentum_row_for_star_LNA(s)) then
            call surface_P_bc_for_star_LNA(s, P_bc_ad, lnP_bc_ad, ierr)
            if (ierr /= 0) return
            P_out = P_bc_ad%val
         else if (s% u_flag) then
            P_out = s% P_face_ad(k)%val
         else
            call static_face_pressure_for_star_LNA(s, k, P_out, ierr)
            if (ierr /= 0) return
         end if
         if (k < s% nz) then
            if (s% u_flag) then
               P_in = s% P_face_ad(k + 1)%val
            else
               call static_face_pressure_for_star_LNA(s, k + 1, P_in, ierr)
               if (ierr /= 0) return
            end if
            dwork_dm_ad = 4d0*pi*( &
               P_out*s% r(k)*s% r(k)*wrap_v_00(s, k) - &
               P_in*s% r(k + 1)*s% r(k + 1)*wrap_v_p1(s, k))/s% dm(k)
         else
            dwork_dm_ad = &
               4d0*pi*P_out*s% r(k)*s% r(k)*wrap_v_00(s, k)/s% dm(k)
         end if
      end subroutine dwork_dm_for_star_LNA


      subroutine energy_inertia_for_star_LNA(s, k, energy_inertia_ad, ierr)
         type(star_info), pointer :: s
         integer, intent(in) :: k
         type(auto_diff_real_star_order1), intent(out) :: energy_inertia_ad
         integer, intent(out) :: ierr
         type(auto_diff_real_star_order1) :: turbulent_inertia_ad, &
            mechanical_inertia_ad, entropy_inertia_ad
         real(dp) :: entropy_weight

         ierr = 0
         energy_inertia_ad = 0d0
         energy_inertia_ad%val = s% energy(k)
         energy_inertia_ad%d1Array(i_lnd_00) = &
            s% dE_dRho_for_partials(k)*s% rho(k)
         energy_inertia_ad%d1Array(i_lnT_00) = s% Cv_for_partials(k)*s% T(k)

         if (s% eps_grav_form_for_energy_eqn) then
            energy_inertia_ad = 0d0
            energy_inertia_ad%d1Array(i_lnd_00) = &
               -s% T(k)*s% Cp(k)*s% grada(k)*s% chiRho(k) + s% latent_ddlnRho(k)
            energy_inertia_ad%d1Array(i_lnT_00) = &
               s% T(k)*s% Cp(k)*(1d0 - s% grada(k)*s% chiT(k)) + s% latent_ddlnT(k)
            if (s% eos_frac_PC(k) > 0d0 .and. s% gam(k) > s% Gamma_lnS_eps_grav_full_off) then
               entropy_weight = min(1d0, (s% gam(k) - s% Gamma_lnS_eps_grav_full_off)/ &
                  (s% Gamma_lnS_eps_grav_full_on - s% Gamma_lnS_eps_grav_full_off))
               entropy_inertia_ad = s% T(k)*wrap_s_00(s, k)
               energy_inertia_ad = (1d0-entropy_weight)*energy_inertia_ad + &
                  entropy_weight*entropy_inertia_ad
            end if
            energy_inertia_ad = s% eps_grav_factor*energy_inertia_ad
         end if

         call turbulent_energy_inertia_for_star_LNA(s, k, turbulent_inertia_ad, ierr)
         if (ierr /= 0) return
         energy_inertia_ad = energy_inertia_ad + turbulent_inertia_ad

         call mechanical_energy_inertia_for_star_LNA(s, k, mechanical_inertia_ad, ierr)
         if (ierr /= 0) return
         energy_inertia_ad = energy_inertia_ad + mechanical_inertia_ad
      end subroutine energy_inertia_for_star_LNA


      subroutine mechanical_energy_inertia_for_star_LNA(s, k, inertia_ad, ierr)
         type(star_info), pointer :: s
         integer, intent(in) :: k
         type(auto_diff_real_star_order1), intent(out) :: inertia_ad
         integer, intent(out) :: ierr
         real(dp) :: dke_dt, d_dkedt_dv00, d_dkedt_dvp1, dpe_dt, &
            d_dpedt_dlnR00, d_dpedt_dlnRp1

         ierr = 0
         inertia_ad = 0d0
         if (trim(s% energy_eqn_option) /= 'dedt') return
         if (s% use_P_d_1_div_rho_form_of_work) return

         call get_dke_dt_dpe_dt(s, k, 1d0, &
            dke_dt, d_dkedt_dv00, d_dkedt_dvp1, &
            dpe_dt, d_dpedt_dlnR00, d_dpedt_dlnRp1, ierr)
         if (ierr /= 0) return

         call wrap(inertia_ad, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, d_dpedt_dlnR00, d_dpedt_dlnRp1, &
            0d0, d_dkedt_dv00, d_dkedt_dvp1, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0)
      end subroutine mechanical_energy_inertia_for_star_LNA


      ! Luminosity/temperature slot. The variable in this slot is L, but the
      ! equation depends on the active physics:
      !   RSP/RSP2 surface:  L_1 - Lsurf(T_1,r_1) = 0
      !   RSP2 interior:     dm_bar*dlnPdm_QHSE*gradT - dlnT = 0
      !   TDC:               Lrad + Lconv - L = 0
      !   Frozen flux:       Lrad + Lconv0 - L = 0
      !   Surface without RSP: surface temperature boundary
      !   Static without TDC:  dm_bar*dlnPdm_QHSE*gradT - dlnT = 0
      ! The interior temperature row is
      !   dm_bar*(dlnP/dm)_QHSE*gradT - (lnT(k-1) - lnT(k)) = 0.
      subroutine assemble_luminosity_rows(s, map, mtx, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(inout) :: mtx
         integer, intent(out) :: ierr
         integer :: k, row
         type(auto_diff_real_star_order1) :: luminosity_resid_ad

         ierr = 0
         do k = 1, map%nz
            row = matrix_index(map, k, lna_var_L)
            if (row <= 0) then
               write(*,'(a,i0)') 'star_LNA luminosity row is missing a variable at k = ', k
               ierr = -1
               return
            end if

            if (use_rsp_lsurf_row_for_star_LNA(s, k)) then
               call rsp_lsurf_resid_for_star_LNA(s, map%nz, luminosity_resid_ad)
            else if (tdc_lna_active(s) .and. k > 1) then
               call tdc_luminosity_resid_for_star_LNA(s, k, luminosity_resid_ad, ierr)
               if (ierr /= 0) return
            else if (frozen_flux_lna_active(s) .and. k > 1) then
               call frozen_flux_luminosity_resid_for_star_LNA(s, k, luminosity_resid_ad, ierr)
               if (ierr /= 0) return
            else if (k == 1) then
               call surface_temperature_resid_for_star_LNA(s, luminosity_resid_ad, ierr)
               if (ierr /= 0) return
            else
               call temperature_gradient_resid_for_star_LNA(s, k, luminosity_resid_ad, ierr)
               if (ierr /= 0) return
            end if

            call add_ad_partials_to_A(map, mtx, row, k, 1d0, luminosity_resid_ad, ierr)
            if (ierr /= 0) return
         end do
      end subroutine assemble_luminosity_rows


      logical function use_rsp_lsurf_row_for_star_LNA(s, k) result(use_rsp_lsurf_row)
         type(star_info), pointer :: s
         integer, intent(in) :: k

         use_rsp_lsurf_row = k == 1 .and. (s% use_RSP_L_eqn_outer_BC .or. &
            (s% RSP2_flag .and. s% RSP2_use_L_eqn_at_surface))
      end function use_rsp_lsurf_row_for_star_LNA


      subroutine rsp_lsurf_resid_for_star_LNA(s, nz, luminosity_resid_ad)
         type(star_info), pointer :: s
         integer, intent(in) :: nz
         type(auto_diff_real_star_order1), intent(out) :: luminosity_resid_ad
         type(auto_diff_real_star_order1) :: L1_ad, r1_ad, area_ad, rhs_ad, T_surf_ad
         real(dp) :: scale

         L1_ad = wrap_L_00(s, 1)
         r1_ad = wrap_r_00(s, 1)
         T_surf_ad = wrap_T_00(s, 1)
         area_ad = 4d0*pi*r1_ad*r1_ad
         rhs_ad = s% RSP2_Lsurf_factor*area_ad*clight*(crad*pow4(T_surf_ad))

         ! At startup the first step has not saved L_start or energy_start yet.
         scale = max(1d0, maxval(abs(s% L(1:nz))))
         luminosity_resid_ad = (L1_ad - rhs_ad)/scale
      end subroutine rsp_lsurf_resid_for_star_LNA


      subroutine surface_temperature_resid_for_star_LNA(s, luminosity_resid_ad, ierr)
         type(star_info), pointer :: s
         type(auto_diff_real_star_order1), intent(out) :: luminosity_resid_ad
         integer, intent(out) :: ierr
         type(auto_diff_real_star_order1) :: lnT_bc_ad

         call surface_lnT_bc_for_star_LNA(s, lnT_bc_ad, ierr)
         if (ierr /= 0) return
         luminosity_resid_ad = lnT_bc_ad - wrap_lnT_00(s, 1)
      end subroutine surface_temperature_resid_for_star_LNA


      subroutine temperature_gradient_resid_for_star_LNA(s, k, luminosity_resid_ad, ierr)
         type(star_info), pointer :: s
         integer, intent(in) :: k
         type(auto_diff_real_star_order1), intent(out) :: luminosity_resid_ad
         integer, intent(out) :: ierr
         type(auto_diff_real_star_order1) :: dlnPdm_ad, Ppoint_ad, gradT_ad, &
            dlnTdm_ad, Tm1_ad, T00_ad, dT_ad, Tpoint_ad, lnTdiff_ad
         real(dp) :: delm, alfa

         ierr = 0
         if (s% use_gradT_actual_vs_gradT_MLT_for_T_gradient_eqn) then
            luminosity_resid_ad = &
               s% gradT_ad(k)*(wrap_lnPeos_m1(s, k) - wrap_lnPeos_00(s, k)) - &
               (wrap_lnT_m1(s, k) - wrap_lnT_00(s, k))
            return
         end if

         if (s% use_dPrad_dm_form_of_T_gradient_eqn) then
            call dPrad_dm_resid_for_star_LNA(s, k, luminosity_resid_ad, ierr)
            return
         end if

         call star_LNA_eval_dlnPdm_qhse(s, k, dlnPdm_ad, Ppoint_ad, ierr)
         if (ierr /= 0) return

         gradT_ad = s% gradT_ad(k)
         dlnTdm_ad = dlnPdm_ad*gradT_ad

         Tm1_ad = wrap_T_m1(s, k)
         T00_ad = wrap_T_00(s, k)
         dT_ad = Tm1_ad - T00_ad
         alfa = s% dm(k - 1)/(s% dm(k - 1) + s% dm(k))
         Tpoint_ad = alfa*T00_ad + (1d0 - alfa)*Tm1_ad
         lnTdiff_ad = dT_ad/Tpoint_ad
         delm = 0.5d0*(s% dm(k) + s% dm(k - 1))

         luminosity_resid_ad = delm*dlnTdm_ad - lnTdiff_ad
      end subroutine temperature_gradient_resid_for_star_LNA


      subroutine dPrad_dm_resid_for_star_LNA(s, k, luminosity_resid_ad, ierr)
         type(star_info), pointer :: s
         integer, intent(in) :: k
         type(auto_diff_real_star_order1), intent(out) :: luminosity_resid_ad
         integer, intent(out) :: ierr
         real(dp) :: dm_bar, scale
         type(auto_diff_real_star_order1) :: L_ad, r_ad, area_ad, Lrad_ad, &
            opacity_face_ad, kap_face_ad, L0_ad, gradr_factor_ad, &
            T_m1_ad, T_00_ad, T4_m1_ad, T4_00_ad, &
            d_P_rad_expected_ad, d_P_rad_actual_ad, &
            T_face_ad, rho_face_ad, P_face_ad, Cp_face_ad, &
            ChiRho_face_ad, ChiT_face_ad, grada_face_ad, &
            flxR_ad, flxLambda_ad

         ierr = 0
         dm_bar = s% dm_bar(k)
         ! Use ordinary cell-center spacing next to an excised inner boundary.
         if (s% R_center > 0d0 .and. k == s% nz) &
            dm_bar = 0.5d0*(s% dm(k - 1) + s% dm(k))
         scale = max(1d0, abs(s% energy(k)*s% rho(k)))
         L_ad = wrap_L_00(s, k)
         r_ad = wrap_r_00(s, k)
         area_ad = 4d0*pi*pow2(r_ad)

         if (s% use_face_reconstruction) then
            call get_reconstructed_face_eos_kap_ad( &
               s, k, T_face_ad, rho_face_ad, P_face_ad, Cp_face_ad, &
               ChiRho_face_ad, ChiT_face_ad, grada_face_ad, opacity_face_ad, ierr)
            if (ierr /= 0) return
         else
            T_face_ad = get_T_face(s, k)
            P_face_ad = get_Peos_face(s, k)
            opacity_face_ad = get_kap_face(s, k)
         end if

         ! Match hydro_temperature.do1_alt_dlnT_dm_eqn.
         gradr_factor_ad = get_effective_gradr_factor_ad(s, k)
         if (s% RSP2_flag) then
            Lrad_ad = s% Lr_ad(k)
         else if (s% lnT(k)/ln10 <= s% max_logT_for_mlt .and. &
               (s% mlt_mixing_type(k) == convective_mixing .or. &
                s% mlt_mixing_type(k) == semiconvective_mixing) .and. &
               abs(gradr_factor_ad%val) > 1d-20) then
            L0_ad = get_Lrad_per_gradT_face_ad( &
               s, k, T_face_ad, P_face_ad, opacity_face_ad, gradr_factor_ad)
            Lrad_ad = L0_ad*s% gradT_ad(k)
         else
            Lrad_ad = L_ad
         end if

         kap_face_ad = opacity_face_ad
         if (kap_face_ad%val < s% min_kap_for_dPrad_dm_eqn) &
            kap_face_ad = s% min_kap_for_dPrad_dm_eqn

         d_P_rad_expected_ad = &
            -dm_bar*kap_face_ad*Lrad_ad/(clight*pow2(area_ad))

         T_m1_ad = wrap_T_m1(s, k)
         T_00_ad = wrap_T_00(s, k)
         T4_m1_ad = pow4(T_m1_ad)
         T4_00_ad = pow4(T_00_ad)
         d_P_rad_actual_ad = (crad/3d0)*(T4_m1_ad - T4_00_ad)

         if (s% use_flux_limiting_with_dPrad_dm_form) then
            flxR_ad = area_ad*abs(T4_m1_ad - T4_00_ad)/dm_bar/ &
               (kap_face_ad*0.5d0*(T4_m1_ad + T4_00_ad))
            flxLambda_ad = (6d0 + 3d0*flxR_ad)/ &
               (6d0 + (3d0 + flxR_ad)*flxR_ad)
            d_P_rad_expected_ad = d_P_rad_expected_ad/flxLambda_ad
         end if

         luminosity_resid_ad = &
            (d_P_rad_expected_ad - d_P_rad_actual_ad)/scale
      end subroutine dPrad_dm_resid_for_star_LNA


      subroutine surface_lnT_bc_for_star_LNA(s, lnT_bc_ad, ierr)
         type(star_info), pointer :: s
         type(auto_diff_real_star_order1), intent(out) :: lnT_bc_ad
         integer, intent(out) :: ierr
         real(dp) :: r, L, Teff, lnT_surf, lnP_surf, &
            dlnTsurf_dL, dlnTsurf_dlnR, dlnTsurf_dlnM, dlnTsurf_dlnkap, &
            dlnPsurf_dL, dlnPsurf_dlnR, dlnPsurf_dlnM, dlnPsurf_dlnkap, &
            dlnkap_dlnd, dlnkap_dlnT
         type(auto_diff_real_star_order1) :: dT0_ad
         logical, parameter :: skip_partials = .false.
         logical, parameter :: need_P_surf = .true.
         logical, parameter :: need_T_surf = .true.

         ierr = 0
         call set_Teff_info_for_eqns(s, skip_partials, &
            need_P_surf, need_T_surf, r, L, Teff, &
            lnT_surf, dlnTsurf_dL, dlnTsurf_dlnR, dlnTsurf_dlnM, dlnTsurf_dlnkap, &
            lnP_surf, dlnPsurf_dL, dlnPsurf_dlnR, dlnPsurf_dlnM, dlnPsurf_dlnkap, ierr)
         if (ierr /= 0) return

         dlnkap_dlnd = s% d_opacity_dlnd(1)/s% opacity(1)
         dlnkap_dlnT = s% d_opacity_dlnT(1)/s% opacity(1)

         call wrap(lnT_bc_ad, lnT_surf, &
            0d0, dlnTsurf_dlnkap*dlnkap_dlnd, 0d0, &
            0d0, dlnTsurf_dlnkap*dlnkap_dlnT, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, dlnTsurf_dlnR, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, dlnTsurf_dL, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0, &
            0d0, 0d0, 0d0)

         ! Use the same face-to-center temperature offset as the evolution equations.
         dT0_ad = s% cgrav(1)*s% m_grav(1)*s% dm(1)/(8*pi*pow4(wrap_r_00(s,1)))
         dT0_ad = dT0_ad*s% gradT_ad(1)*wrap_T_00(s,1)/wrap_Peos_00(s,1)
         lnT_bc_ad = log(exp(lnT_bc_ad) + dT0_ad)
      end subroutine surface_lnT_bc_for_star_LNA


      subroutine assemble_rsp2_turbulent_rows(s, map, mtx, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(inout) :: mtx
         integer, intent(out) :: ierr
         integer :: k

         ierr = 0
         if (.not. s% RSP2_flag) return

         do k = 1, map%nz
            call assemble_rsp2_w_row(s, map, mtx, k, ierr)
            if (ierr /= 0) return
            call assemble_rsp2_flux_row(s, map, mtx, k, ierr)
            if (ierr /= 0) return
         end do
      end subroutine assemble_rsp2_turbulent_rows


      ! RSP2 turbulent energy row:
      !   d etrb_k/dt = COUPL_k - dLt_k/dm - Ptrb_k*dVdt_k/dm
      !
      ! Static background linearized form:
      !   delta[COUPL - dLt/dm - Ptrb0*dVdt/dm] = sigma*delta etrb.
      ! The nonlinear hydro residual has an Eq term, but Eq is quadratic in the
      ! velocity gradient perturbation and is omitted from the static LNA.
      ! Forced nonturbulent cells use delta w = 0.
      subroutine assemble_rsp2_w_row(s, map, mtx, k, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(inout) :: mtx
         integer, intent(in) :: k
         integer, intent(out) :: ierr
         integer :: row, col_w
         type(auto_diff_real_star_order1) :: rhs_ad, inertia_ad

         ierr = 0
         row = matrix_index(map, k, lna_var_w)
         col_w = matrix_index(map, k, lna_var_w)
         if (row <= 0 .or. col_w <= 0) then
            write(*,'(a,i0)') 'star_LNA missing RSP2 w row variable at k = ', k
            ierr = -1
            return
         end if

         if (rsp2_forces_non_turbulent_cell(s, k)) then
            mtx%A(row, col_w) = 1d0
            return
         end if

         call rsp2_turbulent_energy_rhs_for_star_LNA(s, k, rhs_ad, ierr)
         if (ierr /= 0) return
         call add_ad_partials_to_A(map, mtx, row, k, 1d0, rhs_ad, ierr)
         if (ierr /= 0) return

         call rsp2_turbulent_energy_inertia_for_star_LNA(s, k, inertia_ad, ierr)
         if (ierr /= 0) return
         call add_ad_partials_to_B(map, mtx, row, k, 1d0, inertia_ad, ierr)
         if (ierr /= 0) return
      end subroutine assemble_rsp2_w_row


      ! RSP2 algebraic luminosity closure:
      !   Lr_k + Lc_k + Lt_k - L_k = 0; Y_face_1 = 0
      !
      ! Matrix:
      !   A(row,:) receives the scaled AD partials of this residual.
      !   B(row,:) is unchanged.
      subroutine assemble_rsp2_flux_row(s, map, mtx, k, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(inout) :: mtx
         integer, intent(in) :: k
         integer, intent(out) :: ierr
         integer :: row
         type(auto_diff_real_star_order1) :: flux_resid_ad

         ierr = 0
         row = matrix_index(map, k, lna_var_Y)
         if (row <= 0) then
            write(*,'(a,i0)') 'star_LNA RSP2 flux row is missing a variable at k = ', k
            ierr = -1
            return
         end if

         flux_resid_ad = rsp2_flux_residual(s, k, star_LNA_perturb_convective_luminosity(s))
         call add_ad_partials_to_A(map, mtx, row, k, 1d0, flux_resid_ad, ierr)
         if (ierr /= 0) return
      end subroutine assemble_rsp2_flux_row


      subroutine assemble_tdc_turbulent_rows(s, map, mtx, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(inout) :: mtx
         integer, intent(out) :: ierr
         integer :: k

         ierr = 0
         if (.not. tdc_lna_active(s)) return

         do k = 1, map%nz
            call assemble_tdc_w_row(s, map, mtx, k, ierr)
            if (ierr /= 0) return
         end do
      end subroutine assemble_tdc_turbulent_rows


      ! TDC internal w row:
      !   velocity_rhs(A,rho,T,...) = sigma*velocity_inertia(A,rho,...)
      !
      ! with A = conv_vel/sqrt(2/3). The TDC terms are returned by
      ! turb:set_TDC_LNA and are internal to the LNA; this does not add a normal
      ! MESA/star TDC state variable. Forced nonturbulent faces use delta w = 0.
      subroutine assemble_tdc_w_row(s, map, mtx, k, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(inout) :: mtx
         integer, intent(in) :: k
         integer, intent(out) :: ierr
         integer :: row, col_w
         type(auto_diff_real_star_order1) :: luminosity_resid_ad, rhs_ad, &
            inertia_ad, L_rad_ad, L_conv_ad

         ierr = 0
         row = matrix_index(map, k, lna_var_w)
         col_w = matrix_index(map, k, lna_var_w)
         if (row <= 0 .or. col_w <= 0) then
            write(*,'(a,i0)') 'star_LNA missing TDC w row variable at k = ', k
            ierr = -1
            return
         end if

         if (tdc_zero_w_for_star_LNA(s, k)) then
            mtx%A(row, col_w) = 1d0
            return
         end if

         call tdc_relation_for_star_LNA(s, k, luminosity_resid_ad, rhs_ad, &
            inertia_ad, L_rad_ad, L_conv_ad, ierr)
         if (ierr /= 0) return
         call add_ad_partials_to_A(map, mtx, row, k, 1d0, rhs_ad, ierr)
         if (ierr /= 0) return
         call add_ad_partials_to_B(map, mtx, row, k, 1d0, inertia_ad, ierr)
         if (ierr /= 0) return
      end subroutine assemble_tdc_w_row

      ! Automatic differentiation to matrix plumbing.
      subroutine add_ad_partials_to_A(map, mtx, row, k, scale, ad, ierr)
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(inout) :: mtx
         integer, intent(in) :: row, k
         real(dp), intent(in) :: scale
         type(auto_diff_real_star_order1), intent(in) :: ad
         integer, intent(out) :: ierr

         call add_ad_partials_to_matrix(map, mtx%A, row, k, scale, ad, ierr)
      end subroutine add_ad_partials_to_A


      subroutine add_ad_partials_to_B(map, mtx, row, k, scale, ad, ierr)
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(inout) :: mtx
         integer, intent(in) :: row, k
         real(dp), intent(in) :: scale
         type(auto_diff_real_star_order1), intent(in) :: ad
         integer, intent(out) :: ierr

         call add_ad_partials_to_matrix(map, mtx%B, row, k, scale, ad, ierr)
      end subroutine add_ad_partials_to_B


      subroutine add_ad_partials_to_matrix(map, mat, row, k, scale, ad, ierr)
         type(star_LNA_var_map), intent(in) :: map
         real(dp), intent(inout) :: mat(:,:)
         integer, intent(in) :: row, k
         real(dp), intent(in) :: scale
         type(auto_diff_real_star_order1), intent(in) :: ad
         integer, intent(out) :: ierr
         integer :: iad, kk, var_id, col
         real(dp) :: coeff

         ierr = 0
         do iad = 1, auto_diff_star_num_vars
            coeff = scale*ad%d1Array(iad)
            if (coeff == 0d0) cycle

            call ad_index_to_star_LNA_var(map, k, iad, kk, var_id)
            if (var_id == 0) then
               write(*,'(3a)') 'star_LNA does not map automatic differentiation variable ', &
                  trim(auto_diff_star_d1_names(iad)), ' into the LNA matrix.'
               ierr = -1
               return
            end if
            ! State below an envelope cut supplies background values only.
            if (kk < 1 .or. kk > map%nz) cycle

            col = matrix_index(map, kk, var_id)
            if (col <= 0) then
               write(*,'(3a)') 'star_LNA active equation has unsupported variable ', &
                  trim(var_name(var_id)), ' in its automatic differentiation partials.'
               ierr = -1
               return
            end if
            mat(row, col) = mat(row, col) + coeff
         end do
      end subroutine add_ad_partials_to_matrix


      subroutine ad_index_to_star_LNA_var(map, k, iad, kk, var_id)
         type(star_LNA_var_map), intent(in) :: map
         integer, intent(in) :: k, iad
         integer, intent(out) :: kk, var_id

         kk = k
         var_id = 0
         select case (iad)
         case (i_lnd_m1)
            kk = k - 1; var_id = lna_var_lnd
         case (i_lnd_00)
            kk = k; var_id = lna_var_lnd
         case (i_lnd_p1)
            kk = k + 1; var_id = lna_var_lnd
         case (i_lnT_m1)
            kk = k - 1; var_id = lna_var_lnT
         case (i_lnT_00)
            kk = k; var_id = lna_var_lnT
         case (i_lnT_p1)
            kk = k + 1; var_id = lna_var_lnT
         case (i_w_m1)
            kk = k - 1; var_id = lna_var_w
         case (i_w_00)
            kk = k; var_id = lna_var_w
         case (i_w_p1)
            kk = k + 1; var_id = lna_var_w
         case (i_lnR_m1)
            kk = k - 1; var_id = lna_var_lnR
         case (i_lnR_00)
            kk = k; var_id = lna_var_lnR
         case (i_lnR_p1)
            kk = k + 1; var_id = lna_var_lnR
         case (i_v_m1)
            kk = k - 1; var_id = velocity_var_for_star_LNA(map)
         case (i_v_00)
            kk = k; var_id = velocity_var_for_star_LNA(map)
         case (i_v_p1)
            kk = k + 1; var_id = velocity_var_for_star_LNA(map)
         case (i_L_m1)
            kk = k - 1; var_id = lna_var_L
         case (i_L_00)
            kk = k; var_id = lna_var_L
         case (i_L_p1)
            kk = k + 1; var_id = lna_var_L
         case (i_Y_m1)
            kk = k - 1; var_id = lna_var_Y
         case (i_Y_00)
            kk = k; var_id = lna_var_Y
         case (i_Y_p1)
            kk = k + 1; var_id = lna_var_Y
         ! Riemann turbulent pressure also depends on rho(k-2). The extra
         ! triplet follows shift_p1 when the inner face enters a cell row.
         case (i_xtra2_m1)
            if (map%Riemann_Pturb) then
               kk = k - 2; var_id = lna_var_lnd
            end if
         case (i_xtra2_00)
            if (map%Riemann_Pturb) then
               kk = k - 1; var_id = lna_var_lnd
            end if
         case (i_xtra2_p1)
            if (map%Riemann_Pturb) var_id = lna_var_lnd
         end select
      end subroutine ad_index_to_star_LNA_var


      real(dp) function star_LNA_contour_ceiling(s) result(fmax)
         type(star_info), pointer :: s

         fmax = s% star_LNA_max_mode_frequency_uHz
         if (fmax > 0d0) return
         ! Estimate a search window from the dynamical period in seconds.
         if (s% dynamic_timescale <= 0d0 .or. is_bad(s% dynamic_timescale)) return
         fmax = max(2*s% star_LNA_min_mode_frequency_uHz, &
            (s% star_LNA_num_modes + 1d0)*2d6/s% dynamic_timescale)
      end function star_LNA_contour_ceiling


      subroutine solve_star_LNA(s, map, mtx, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(in) :: mtx
         integer, intent(out) :: ierr
         integer(i8) :: start_time, end_time, clock_rate
         logical :: solved

         call system_clock(start_time, clock_rate)
         solved = .false.
         ierr = 0
         if (s% star_LNA_solver == 'contour') then
            if (s% star_LNA_write_period_growth .and. s% star_LNA_write_raw_modes) then
               write(*,'(a)') 'star_LNA: raw spectrum requested, using inverse_iteration.'
            else if (s% star_LNA_min_mode_frequency_uHz == 0d0 .or. s% star_LNA_max_abs_mode_eta == 0d0) then
               write(*,'(a)') 'star_LNA: unbounded search requested, using inverse_iteration.'
            else
               call try_star_LNA_contour(s, map, mtx, solved, ierr)
               if (.not. solved .and. ierr == 0) &
                  write(*,'(a)') 'star_LNA: incomplete or uncertain contour search, using inverse_iteration.'
            end if
         end if
         if (.not. solved .and. ierr == 0) call solve_dense_star_LNA(s, map, mtx, ierr)
         call system_clock(end_time)
         if (clock_rate > 0) write(*,'(a,f0.4,a)') 'star_LNA: total solve and output wall time = ', &
            real(end_time - start_time, dp)/clock_rate, ' s'
      end subroutine solve_star_LNA


      subroutine try_star_LNA_contour(s, map, mtx, solved, ierr)
         use star_lna_contour, only: contour_mode, solve_star_LNA_contour
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(in) :: mtx
         logical, intent(out) :: solved
         integer, intent(out) :: ierr
         type(contour_mode), allocatable :: modes(:)
         integer :: kl, ku, n, j, num_modes, nroots, factors, op_err, velocity_slot
         integer(i8) :: start_time, end_time, clock_rate
         logical :: found_first_mode
         real(dp) :: eta, eta_min
         integer, allocatable :: indices(:)
         real(dp), allocatable :: alphar(:), alphai(:), beta(:), residuals(:)
         complex(dp), allocatable :: vectors(:,:)

         ierr = 0
         solved = .false.
         n = s% star_LNA_num_modes
         velocity_slot = 0
         if (s% star_LNA_set_initial_velocity) velocity_slot = var_slot(map, velocity_var_for_star_LNA(map))
         eta_min = max(-s% star_LNA_max_abs_mode_eta, min(s% star_LNA_min_first_mode_eta, s% star_LNA_min_mode_eta))
         call system_clock(start_time, clock_rate)
         call star_LNA_matrix_bandwidth(mtx%A, mtx%B, kl, ku)
         call solve_star_LNA_contour(mtx%A, mtx%B, map%nvar_per_zone, kl, ku, &
            s% star_LNA_min_mode_frequency_uHz, star_LNA_contour_ceiling(s), &
            eta_min, s% star_LNA_max_abs_mode_eta, s% star_LNA_max_eigenvector_residual, &
            modes, nroots, factors, op_err, velocity_slot, s% star_LNA_kick_normalization == 'peak')
         call system_clock(end_time)
         write(*,'(a,i0,a,i0)') 'star_LNA: contour candidates = ', nroots, ', band factorizations = ', factors
         if (clock_rate > 0) write(*,'(a,f0.4,a)') 'star_LNA: contour wall time = ', &
            real(end_time - start_time, dp)/clock_rate, ' s'
         if (op_err /= 0 .or. nroots < n) return

         allocate(alphar(nroots), alphai(nroots), beta(nroots), indices(n), residuals(n), &
            vectors(map%nvar_total,n), stat=ierr)
         if (ierr /= 0) return
         alphar = real(modes(:nroots)%sigma,dp)
         alphai = aimag(modes(:nroots)%sigma)
         beta = 1d0
         num_modes = 0
         found_first_mode = .false.
         do j = 1, nroots
            eta = rsp_logKE_per_cycle_for_star_LNA(alphar(j), alphai(j))
            if (.not. found_first_mode .and. abs(eta - s% star_LNA_min_first_mode_eta) < 1d-6) return
            if (abs(eta - s% star_LNA_min_mode_eta) < 1d-6) return
            if (.not. accept_star_LNA_growth(s, eta, found_first_mode)) cycle
            num_modes = num_modes + 1
            if (selected_for_star_LNA_initial_velocity(s, num_modes) .and. .not. modes(j)%velocity_ok) return
            indices(num_modes) = j
            residuals(num_modes) = modes(j)%residual
            vectors(:,num_modes) = modes(j)%x
            if (num_modes == n) exit
         end do
         if (num_modes < n) return

         ! Never retry after output or a velocity change. No algebraic reduction was used.
         solved = .true.
         call output_star_LNA_modes(s, map, alphar, alphai, beta, 0, indices, residuals, vectors, n, ierr)
      end subroutine try_star_LNA_contour


      logical function accept_star_LNA_growth(s, eta, found_first_mode)
         type(star_info), pointer :: s
         real(dp), intent(in) :: eta
         logical, intent(inout) :: found_first_mode

         if (.not. found_first_mode) found_first_mode = eta > s% star_LNA_min_first_mode_eta
         accept_star_LNA_growth = found_first_mode .and. eta >= s% star_LNA_min_mode_eta
      end function accept_star_LNA_growth


      ! Dense eigensolver after elimination of algebraic variables.
      subroutine solve_dense_star_LNA(s, map, mtx, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(in) :: mtx
         integer, intent(out) :: ierr
         type(star_LNA_matrix) :: scaled_mtx
         integer :: info, lwork, ndyn, nalg, ldvr
         integer(i8) :: solve_time, end_time, clock_rate
         character :: jobvr
         character(len=32) :: solver
         real(dp) :: vl(1,1)
         integer, allocatable :: dyn_idx(:), alg_idx(:)
         real(dp) :: time_scale
         real(dp), allocatable :: Ared(:,:), Bred(:,:), alg_from_dyn(:,:), &
            alphar(:), alphai(:), beta(:), vr_red(:,:), vr_full(:,:), &
            work(:), full_col_scale(:), reduced_col_scale(:)

         ierr = 0
         time_scale = s% dynamic_timescale
         if (time_scale <= 0d0 .or. is_bad(time_scale)) then
            write(*,'(a)') 'star_LNA: invalid dynamical timescale for dense solve.'
            ierr = -1
            return
         end if

         call scale_star_LNA_matrix_for_solver(mtx, scaled_mtx, full_col_scale, ierr)
         if (ierr /= 0) return
         call system_clock(solve_time, clock_rate)
         call build_reduced_star_LNA_problem( &
            map, scaled_mtx, Ared, Bred, alg_from_dyn, dyn_idx, alg_idx, ndyn, nalg, ierr)
         call system_clock(end_time)
         if (ierr /= 0) then
            call free_star_LNA_matrix(scaled_mtx)
            deallocate(full_col_scale)
            return
         end if
         if (clock_rate > 0) write(*,'(a,f0.4,a)') 'star_LNA: algebraic elimination wall time = ', &
            real(end_time - solve_time, dp)/clock_rate, ' s'
         write(*,'(a,i0,a,i0)') 'star_LNA: dynamic variables = ', &
            ndyn, ', algebraic variables eliminated = ', nalg

         Bred = Bred/time_scale
         call scale_star_LNA_reduced_matrices(Ared, Bred, reduced_col_scale, ierr)
         if (ierr /= 0) then
            call free_star_LNA_matrix(scaled_mtx)
            deallocate(full_col_scale)
            deallocate(Ared, Bred, alg_from_dyn, dyn_idx, alg_idx)
            return
         end if

         ! The inverse iteration path needs only eigenvalues from the reduced problem.
         solver = s% star_LNA_solver
         if (solver == 'contour') solver = 'inverse_iteration'
         jobvr = merge('V', 'N', solver == 'dense')
         ldvr = merge(ndyn, 1, jobvr == 'V')
         lwork = max(1, 8*ndyn)
         allocate(alphar(ndyn), alphai(ndyn), beta(ndyn), vr_red(ldvr, ldvr), work(lwork), stat=ierr)
         if (ierr /= 0) then
            call free_star_LNA_matrix(scaled_mtx)
            return
         end if

         ! DGGEV can overwrite the reduced matrices. Refinement uses the full matrices.
         call system_clock(solve_time)
         call DGGEV( &
            'N', jobvr, ndyn, Ared, ndyn, Bred, ndyn, &
            alphar, alphai, beta, vl, 1, vr_red, ldvr, work, lwork, info)
         call system_clock(end_time)
         deallocate(Ared, Bred, work)
         if (clock_rate > 0) write(*,'(3a,f0.4,a)') 'star_LNA: ', trim(solver), &
            ' DGGEV wall time = ', real(end_time - solve_time, dp)/clock_rate, ' s'
         if (info /= 0) then
            write(*,'(a,i0)') 'star_LNA: LAPACK/DGGEV failed with info = ', info
            ierr = -1
         end if

         if (ierr == 0) then
            alphar = alphar/time_scale
            alphai = alphai/time_scale
            if (jobvr == 'V') then
               call unscale_star_LNA_reduced_eigenvectors(vr_red, reduced_col_scale)
               call reconstruct_star_LNA_eigenvectors( &
                  map, dyn_idx, alg_idx, alg_from_dyn, vr_red, vr_full, ierr)
            else
               allocate(vr_full(0, 0), stat=ierr)
            end if
         end if
         deallocate(alg_from_dyn, dyn_idx, alg_idx, vr_red, reduced_col_scale)
         if (ierr == 0) then
            call finish_dense_star_LNA_solution( &
               s, map, alphar, alphai, beta, vr_full, mtx%A, mtx%B, &
               scaled_mtx%A, scaled_mtx%B, full_col_scale, ndyn, ierr)
         end if

         call free_star_LNA_matrix(scaled_mtx)
      end subroutine solve_dense_star_LNA


      subroutine finish_dense_star_LNA_solution( &
            s, map, alphar, alphai, beta, vr, A, B, A_scaled, B_scaled, &
            full_col_scale, nvar_dynamic, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         real(dp), intent(inout) :: alphar(:), alphai(:), beta(:)
         real(dp), intent(in) :: vr(:,:)
         real(dp), intent(in) :: A(:,:), B(:,:), A_scaled(:,:), B_scaled(:,:), &
            full_col_scale(:)
         integer, intent(in) :: nvar_dynamic
         integer, intent(out) :: ierr
         integer :: num_modes
         integer, allocatable :: mode_indices(:)
         real(dp), allocatable :: mode_residuals(:)
         complex(dp), allocatable :: mode_vectors(:,:)

         ierr = 0
         if (s% star_LNA_write_period_growth .and. s% star_LNA_write_raw_modes) &
            call write_star_LNA_raw_modes( &
               s, map, alphar, alphai, beta, nvar_dynamic, ierr)
         if (ierr == 0) &
            call select_star_LNA_modes( &
               s, map, alphar, alphai, beta, A, B, A_scaled, B_scaled, &
               full_col_scale, vr, &
               mode_indices, mode_residuals, mode_vectors, num_modes, ierr)
         if (ierr == 0) call output_star_LNA_modes(s, map, alphar, alphai, beta, nvar_dynamic, &
            mode_indices, mode_residuals, mode_vectors, num_modes, ierr)
      end subroutine finish_dense_star_LNA_solution


      subroutine output_star_LNA_modes(s, map, alphar, alphai, beta, nvar_dynamic, &
            mode_indices, mode_residuals, mode_vectors, num_modes, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         real(dp), intent(in) :: alphar(:), alphai(:), beta(:), mode_residuals(:)
         integer, intent(in) :: nvar_dynamic, mode_indices(:), num_modes
         complex(dp), intent(in) :: mode_vectors(:,:)
         integer, intent(out) :: ierr

         ierr = 0
         call print_star_LNA_period_growth( &
            s, alphar, alphai, beta, mode_indices, mode_residuals, num_modes)
         if (s% star_LNA_write_period_growth) &
            call write_star_LNA_period_growth( &
               s, map, alphar, alphai, beta, nvar_dynamic, &
               mode_indices, mode_residuals, num_modes, ierr)
         if (ierr == 0 .and. &
               (s% star_LNA_write_eigenfunctions .or. s% star_LNA_write_work_integrals)) &
            call write_star_LNA_eigenfunctions( &
               s, map, alphar, alphai, beta, mode_vectors, mode_indices, num_modes, ierr)
         if (ierr == 0 .and. s% star_LNA_set_initial_velocity) &
            call set_star_LNA_initial_velocity( &
               s, map, alphar, alphai, beta, mode_vectors, mode_indices, num_modes, ierr)
      end subroutine output_star_LNA_modes


      subroutine scale_star_LNA_matrix_for_solver(mtx, scaled_mtx, full_col_scale, ierr)
         type(star_LNA_matrix), intent(in) :: mtx
         type(star_LNA_matrix), intent(out) :: scaled_mtx
         real(dp), allocatable, intent(out) :: full_col_scale(:)
         integer, intent(out) :: ierr
         integer :: i, j, n
         real(dp) :: row_norm, col_norm, scale

         ierr = 0
         n = mtx%n
         scaled_mtx%n = n
         allocate(scaled_mtx%A(n, n), scaled_mtx%B(n, n), full_col_scale(n), stat=ierr)
         if (ierr /= 0) return

         scaled_mtx%A = mtx%A
         scaled_mtx%B = mtx%B
         full_col_scale = 1d0

         do i = 1, n
            row_norm = max(maxval(abs(scaled_mtx%A(i, :))), maxval(abs(scaled_mtx%B(i, :))))
            if (row_norm > tiny(1d0)) then
               scale = 1d0/row_norm
               scaled_mtx%A(i, :) = scale*scaled_mtx%A(i, :)
               scaled_mtx%B(i, :) = scale*scaled_mtx%B(i, :)
            end if
         end do

         do j = 1, n
            col_norm = max(maxval(abs(scaled_mtx%A(:, j))), maxval(abs(scaled_mtx%B(:, j))))
            if (col_norm > tiny(1d0)) then
               full_col_scale(j) = 1d0/col_norm
               scaled_mtx%A(:, j) = full_col_scale(j)*scaled_mtx%A(:, j)
               scaled_mtx%B(:, j) = full_col_scale(j)*scaled_mtx%B(:, j)
            end if
         end do
      end subroutine scale_star_LNA_matrix_for_solver


      subroutine scale_star_LNA_reduced_matrices(A, B, col_scale, ierr)
         real(dp), intent(inout) :: A(:,:), B(:,:)
         real(dp), allocatable, intent(out) :: col_scale(:)
         integer, intent(out) :: ierr
         integer :: i, iteration, j
         real(dp) :: matrix_norm, scale

         ierr = 0
         allocate(col_scale(size(A, 2)), stat=ierr)
         if (ierr /= 0) return
         col_scale = 1d0

         ! Alternate row and column scaling because elimination changes both norms.
         do iteration = 1, 8
            do i = 1, size(A, 1)
               matrix_norm = max(maxval(abs(A(i, :))), maxval(abs(B(i, :))))
               if (matrix_norm > tiny(1d0)) then
                  scale = 1d0/matrix_norm
                  A(i, :) = scale*A(i, :)
                  B(i, :) = scale*B(i, :)
               end if
            end do

            do j = 1, size(A, 2)
               matrix_norm = max(maxval(abs(A(:, j))), maxval(abs(B(:, j))))
               if (matrix_norm > tiny(1d0)) then
                  scale = 1d0/matrix_norm
                  col_scale(j) = scale*col_scale(j)
                  A(:, j) = scale*A(:, j)
                  B(:, j) = scale*B(:, j)
               end if
            end do
         end do
      end subroutine scale_star_LNA_reduced_matrices


      ! Algebraic elimination:
      !   Aaa*x_alg + Aad*x_dyn = 0
      !   x_alg = -inv(Aaa)*Aad*x_dyn
      !
      ! Reduced problem:
      !   (Add - Ada*inv(Aaa)*Aad)*x_dyn =
      !      sigma*(Bdd - Bda*inv(Aaa)*Aad)*x_dyn
      !
      ! The minus sign is applied later when reconstructing the full eigenvector.
      subroutine build_reduced_star_LNA_problem( &
            map, mtx, Ared, Bred, alg_from_dyn, dyn_idx, alg_idx, ndyn, nalg, ierr)
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(in) :: mtx
         real(dp), allocatable, intent(out) :: Ared(:,:), Bred(:,:), alg_from_dyn(:,:)
         integer, allocatable, intent(out) :: dyn_idx(:), alg_idx(:)
         integer, intent(out) :: ndyn, nalg
         integer, intent(out) :: ierr
         integer :: info
         logical :: banded
         character :: equed
         integer, allocatable :: ipiv(:), iwork(:)
         real(dp) :: rcond
         real(dp), allocatable :: Aaa(:,:), Aaa_fact(:,:), A_ad(:,:), A_da(:,:), B_da(:,:), &
            row_scale(:), col_scale(:), ferr(:), berr(:), work(:)

         ierr = 0
         call partition_star_LNA_indices(map, mtx, dyn_idx, alg_idx, ndyn, nalg, ierr)
         if (ierr /= 0) return
         if (ndyn < 1) then
            write(*,'(a)') 'star_LNA: no dynamic variables remain after algebraic partition.'
            ierr = -1
            return
         end if

         allocate(Ared(ndyn, ndyn), Bred(ndyn, ndyn), alg_from_dyn(nalg, ndyn), stat=ierr)
         if (ierr /= 0) return

         Ared = mtx%A(dyn_idx, dyn_idx)
         Bred = mtx%B(dyn_idx, dyn_idx)
         if (nalg < 1) then
            alg_from_dyn = 0d0
            return
         end if
         if (any(mtx%B(alg_idx, :) /= 0d0)) then
            write(*,'(a)') 'star_LNA: algebraic rows contain time derivative terms.'
            ierr = -1
            deallocate(Ared, Bred, alg_from_dyn)
            return
         end if

         call solve_banded_star_LNA_algebraic( &
            mtx%A, alg_idx, dyn_idx, alg_from_dyn, banded, ierr)
         if (ierr /= 0) return
         if (banded) then
            call apply_star_LNA_algebraic_couplings( &
               mtx%A, mtx%B, alg_idx, dyn_idx, alg_from_dyn, Ared, Bred)
            return
         end if

         ! Rebuild both inputs from the original equations. LAPACK may have
         ! equilibrated the band matrix and the right-hand sides in place.
         write(*,'(a)') 'star_LNA: using dense algebraic elimination (DGESVX).'
         allocate( &
            Aaa(nalg, nalg), A_ad(nalg, ndyn), A_da(ndyn, nalg), B_da(ndyn, nalg), &
            Aaa_fact(nalg, nalg), row_scale(nalg), col_scale(nalg), &
            ferr(ndyn), berr(ndyn), work(4*nalg), ipiv(nalg), iwork(nalg), stat=ierr)
         if (ierr /= 0) return

         Aaa = mtx%A(alg_idx, alg_idx)
         A_ad = mtx%A(alg_idx, dyn_idx)
         A_da = mtx%A(dyn_idx, alg_idx)
         B_da = mtx%B(dyn_idx, alg_idx)
         alg_from_dyn = 0d0

         ! Refine the algebraic solve before forming the reduced matrices.
         call DGESVX( &
            'E', 'N', nalg, ndyn, Aaa, nalg, Aaa_fact, nalg, ipiv, &
            equed, row_scale, col_scale, A_ad, nalg, alg_from_dyn, nalg, &
            rcond, ferr, berr, work, iwork, info)
         if (info > 0 .and. info <= nalg) then
            write(*,'(a,i0)') &
               'star_LNA: LAPACK/DGESVX found a singular algebraic block, info = ', info
            ierr = -1
            deallocate( &
               Aaa, Aaa_fact, A_ad, A_da, B_da, row_scale, col_scale, &
               ferr, berr, work, ipiv, iwork)
            return
         else if (info == nalg + 1) then
            write(*,'(a,1pe12.4)') &
               'star_LNA: algebraic block is ill-conditioned; rcond = ', rcond
         else if (info /= 0) then
            write(*,'(a,i0)') &
               'star_LNA: LAPACK/DGESVX failed while eliminating algebraic rows, info = ', info
            ierr = -1
            deallocate( &
               Aaa, Aaa_fact, A_ad, A_da, B_da, row_scale, col_scale, &
               ferr, berr, work, ipiv, iwork)
            return
         end if

         Ared = Ared - matmul(A_da, alg_from_dyn)
         if (any(B_da /= 0d0)) Bred = Bred - matmul(B_da, alg_from_dyn)

         deallocate( &
            Aaa, Aaa_fact, A_ad, A_da, B_da, row_scale, col_scale, &
            ferr, berr, work, ipiv, iwork)
      end subroutine build_reduced_star_LNA_problem


      subroutine solve_banded_star_LNA_algebraic(A, alg_idx, dyn_idx, X, solved, ierr)
         use utils_lib, only: utils_OMP_GET_MAX_THREADS
         real(dp), intent(in) :: A(:,:)
         integer, intent(in) :: alg_idx(:), dyn_idx(:)
         real(dp), contiguous, intent(out) :: X(:,:)
         logical, intent(out) :: solved
         integer, intent(out) :: ierr
         integer :: n, nrhs, kl, ku, ldab, ldafb, i, j, info, nblocks, block, first, last
         integer, allocatable :: ipiv(:), iwork(:,:), status(:)
         real(dp), allocatable :: AB(:,:), AFB(:,:), rhs(:,:), row_scale(:), col_scale(:), &
            ferr(:), berr(:), work(:,:)
         real(dp) :: rcond
         character :: equed

         ierr = 0
         solved = .false.
         n = size(alg_idx)
         nrhs = size(dyn_idx)

         ! Measure the band after partitioning. Include every nonzero coefficient.
         kl = 0
         ku = 0
         do j = 1, n
            do i = 1, n
               if (A(alg_idx(i), alg_idx(j)) == 0d0) cycle
               kl = max(kl, i - j)
               ku = max(ku, j - i)
            end do
         end do
         ldab = kl + ku + 1
         ldafb = ldab + kl  ! extra superdiagonals for fill from pivoting
         if (ldafb >= n) return

         nblocks = min(utils_OMP_GET_MAX_THREADS(), max(1, nrhs - 1))
         allocate(AB(ldab, n), AFB(ldafb, n), rhs(n, nrhs), ipiv(n), &
            row_scale(n), col_scale(n), ferr(nrhs), berr(nrhs), &
            work(3*n, nblocks), iwork(n, nblocks), status(nblocks), stat=ierr)
         if (ierr /= 0) return

         AB = 0d0
         do j = 1, n
            do i = max(1, j - ku), min(n, j + kl)
               AB(ku + 1 + i - j, j) = A(alg_idx(i), alg_idx(j))
            end do
         end do
         rhs = A(alg_idx, dyn_idx)

         ! Equilibrate and factor once. With one worker solve all columns here.
         call DGBSVX('E', 'N', n, kl, ku, merge(nrhs, 1, nblocks == 1), &
            AB, ldab, AFB, ldafb, ipiv, equed, row_scale, col_scale, rhs, n, X, n, &
            rcond, ferr, berr, work(:, 1), iwork(:, 1), info)
         if (info == 0 .and. nblocks > 1) then
            ! FACT='F' reads the factors and scales. Each block owns its right-hand
            ! sides, solutions, error estimates and refinement workspace.
!$omp parallel do default(none) private(first, last, rcond) &
!$omp shared(nblocks, n, nrhs, kl, ku, AB, ldab, AFB, ldafb, ipiv, equed, row_scale, col_scale, &
!$omp        rhs, X, ferr, berr, work, iwork, status)
            do block = 1, nblocks
               first = 2 + (block - 1)*(nrhs - 1)/nblocks
               last = 1 + block*(nrhs - 1)/nblocks
               call DGBSVX('F', 'N', n, kl, ku, last - first + 1, &
                  AB, ldab, AFB, ldafb, ipiv, equed, row_scale, col_scale, &
                  rhs(:, first:last), n, X(:, first:last), n, rcond, &
                  ferr(first:last), berr(first:last), work(:, block), iwork(:, block), status(block))
            end do
!$omp end parallel do
            info = minval(status)
            if (info == 0) info = maxval(status)
         end if

         if (info < 0) then
            write(*,'(a,i0)') 'star_LNA: invalid LAPACK/DGBSVX argument ', -info
            ierr = -1
         else if (info > 0) then
            write(*,'(a,i0)') 'star_LNA: singular or ill-conditioned banded algebraic block, DGBSVX info = ', info
         else
            solved = .true.
            write(*,'(a,i0,a,i0)') 'star_LNA: DGBSVX algebraic lower bandwidth = ', kl, ', upper bandwidth = ', ku
         end if
      end subroutine solve_banded_star_LNA_algebraic


      subroutine apply_star_LNA_algebraic_couplings(A, B, alg_idx, dyn_idx, X, Ared, Bred)
         real(dp), intent(in) :: A(:,:), B(:,:), X(:,:)
         integer, intent(in) :: alg_idx(:), dyn_idx(:)
         real(dp), intent(inout) :: Ared(:,:), Bred(:,:)
         real(dp) :: sum_A(size(dyn_idx)), sum_B(size(dyn_idx))
         integer :: i, k, row, col

         ! Only the couplings are sparse. Keep every column of X and sum in
         ! algebraic index order so the thread count cannot change the order.
!$omp parallel do default(none) private(k, row, col, sum_A, sum_B) &
!$omp shared(A, B, alg_idx, dyn_idx, X, Ared, Bred)
         do i = 1, size(dyn_idx)
            row = dyn_idx(i)
            sum_A = 0d0
            sum_B = 0d0
            do k = 1, size(alg_idx)
               col = alg_idx(k)
               if (A(row, col) /= 0d0) sum_A = sum_A + A(row, col)*X(k, :)
               if (B(row, col) /= 0d0) sum_B = sum_B + B(row, col)*X(k, :)
            end do
            Ared(i, :) = Ared(i, :) - sum_A
            Bred(i, :) = Bred(i, :) - sum_B
         end do
!$omp end parallel do
      end subroutine apply_star_LNA_algebraic_couplings


      subroutine partition_star_LNA_indices( &
            map, mtx, dyn_idx, alg_idx, ndyn, nalg, ierr)
         type(star_LNA_var_map), intent(in) :: map
         type(star_LNA_matrix), intent(in) :: mtx
         integer, allocatable, intent(out) :: dyn_idx(:), alg_idx(:)
         integer, intent(out) :: ndyn, nalg
         integer, intent(out) :: ierr
         integer :: k, slot, idx, var_id

         ierr = 0
         ndyn = 0
         nalg = 0
         do k = 1, map%nz
            do slot = 1, map%nvar_per_zone
               var_id = map%var_id(slot)
               idx = (k - 1)*map%nvar_per_zone + slot
               if (star_LNA_var_is_dynamic(var_id) .and. &
                     (any(mtx%B(idx, :) /= 0d0) .or. mtx%A(idx, idx) == 0d0)) then
                  ndyn = ndyn + 1
               else
                  nalg = nalg + 1
               end if
            end do
         end do

         allocate(dyn_idx(ndyn), alg_idx(nalg), stat=ierr)
         if (ierr /= 0) return

         ndyn = 0
         nalg = 0
         do k = 1, map%nz
            do slot = 1, map%nvar_per_zone
               var_id = map%var_id(slot)
               idx = (k - 1)*map%nvar_per_zone + slot
               ! Retain constraints with no diagonal pivot, such as the surface pressure row.
               if (star_LNA_var_is_dynamic(var_id) .and. &
                     (any(mtx%B(idx, :) /= 0d0) .or. mtx%A(idx, idx) == 0d0)) then
                  ndyn = ndyn + 1
                  dyn_idx(ndyn) = idx
               else
                  nalg = nalg + 1
                  alg_idx(nalg) = idx
               end if
            end do
         end do
      end subroutine partition_star_LNA_indices


      subroutine reconstruct_star_LNA_eigenvectors( &
            map, dyn_idx, alg_idx, alg_from_dyn, vr_red, vr_full, ierr)
         type(star_LNA_var_map), intent(in) :: map
         integer, intent(in) :: dyn_idx(:), alg_idx(:)
         real(dp), intent(in) :: alg_from_dyn(:,:), vr_red(:,:)
         real(dp), allocatable, intent(out) :: vr_full(:,:)
         integer, intent(out) :: ierr
         integer :: j, ndyn, nalg

         ierr = 0
         ndyn = size(dyn_idx)
         nalg = size(alg_idx)
         allocate(vr_full(map%nvar_total, size(vr_red, 2)), stat=ierr)
         if (ierr /= 0) return

         vr_full = 0d0
         do j = 1, size(vr_red, 2)
            vr_full(dyn_idx, j) = vr_red(1:ndyn, j)
            if (nalg > 0) vr_full(alg_idx, j) = -matmul(alg_from_dyn, vr_red(1:ndyn, j))
         end do
      end subroutine reconstruct_star_LNA_eigenvectors


      subroutine unscale_star_LNA_reduced_eigenvectors(vr_red, col_scale)
         real(dp), intent(inout) :: vr_red(:,:)
         real(dp), intent(in) :: col_scale(:)
         integer :: i

         do i = 1, size(vr_red, 1)
            vr_red(i, :) = col_scale(i)*vr_red(i, :)
         end do
      end subroutine unscale_star_LNA_reduced_eigenvectors


      logical function star_LNA_var_is_dynamic(var_id) result(is_dynamic)
         integer, intent(in) :: var_id

         select case (var_id)
         case (lna_var_lnR, lna_var_v, lna_var_u, lna_var_lnT, lna_var_w)
            is_dynamic = .true.
         case default
            is_dynamic = .false.
         end select
      end function star_LNA_var_is_dynamic


      ! Apply only the pre-refinement cuts here. Preserve LAPACK order for ties.
      subroutine order_star_LNA_candidates(s, alphar, alphai, beta, indices, count)
         type(star_info), pointer :: s
         real(dp), intent(in) :: alphar(:), alphai(:), beta(:)
         integer, intent(out) :: indices(:), count
         integer :: i, j, op_err
         real(dp) :: sigma_re, sigma_im, omega(size(alphar))

         count = 0
         do j = 1, size(alphar)
            call finite_sigma_from_star_LNA_eigenvalue(alphar(j), alphai(j), beta(j), &
               sigma_re, sigma_im, op_err)
            if (op_err /= 0 .or. sigma_im <= 1d-99) cycle
            if (is_bad(sigma_re) .or. is_bad(sigma_im)) cycle
            if (frequency_uHz_for_star_LNA(sigma_im) < s% star_LNA_min_mode_frequency_uHz) cycle
            if (s% star_LNA_max_abs_mode_eta > 0d0 .and. &
                  abs(rsp_logKE_per_cycle_for_star_LNA(sigma_re, sigma_im)) > s% star_LNA_max_abs_mode_eta) cycle

            omega(j) = sigma_im
            i = count
            do while (i > 0)
               if (omega(indices(i)) <= sigma_im) exit
               indices(i + 1) = indices(i)
               i = i - 1
            end do
            indices(i + 1) = j
            count = count + 1
         end do
      end subroutine order_star_LNA_candidates


      ! Mode selection, period/growth output, eigenfunctions, and kicks.
      subroutine select_star_LNA_modes( &
            s, map, alphar, alphai, beta, A, B, A_scaled, B_scaled, &
            full_col_scale, vr, &
            mode_indices, mode_residuals, mode_vectors, num_modes, ierr)
         use star_lna_contour, only: star_LNA_fixed_zeros
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         real(dp), intent(inout) :: alphar(:), alphai(:), beta(:)
         real(dp), intent(in) :: vr(:,:)
         real(dp), intent(in) :: A(:,:), B(:,:), A_scaled(:,:), B_scaled(:,:), &
            full_col_scale(:)
         integer, allocatable, intent(out) :: mode_indices(:)
         real(dp), allocatable, intent(out) :: mode_residuals(:)
         complex(dp), allocatable, intent(out) :: mode_vectors(:,:)
         integer, intent(out) :: num_modes
         integer, intent(out) :: ierr
         integer :: candidate, ncandidates, batch_start, batch_end, nrequested
         integer(i8) :: recovery_ticks, time0, time1, clock_rate
         integer, allocatable :: candidates(:)
         logical, allocatable :: fixed_zero(:)
         complex(dp), allocatable :: batch(:,:)
         integer :: best, kl, ku, op_err, rejected_residuals, &
            eigenvector_residual_row, first_rejected_index, first_rejected_row, &
            first_rejected_k, first_rejected_slot, refinement_attempts, &
            refined_eigenpairs, converged_eigenpairs, refinement_iterations, &
            refinement_iterations_total, initial_residual_row
         real(dp) :: sigma_re, sigma_im, frequency_uHz, &
            logKE_per_cycle, eigenvector_residual, initial_residual, refinement_target, &
            min_rejected_residual, max_rejected_residual, &
            first_rejected_residual, first_rejected_period_days
         complex(dp) :: sigma, initial_sigma
         complex(dp), allocatable :: scaled_eigenvector(:), initial_eigenvector(:), &
            full_eigenvector(:)
         logical :: found_first_mode, refinement_improved, use_inverse

         ierr = 0
         num_modes = 0
         rejected_residuals = 0
         min_rejected_residual = huge(1d0)
         max_rejected_residual = 0d0
         first_rejected_index = 0
         first_rejected_row = 0
         first_rejected_residual = 0d0
         refinement_attempts = 0
         refined_eigenpairs = 0
         converged_eigenpairs = 0
         refinement_iterations_total = 0
         use_inverse = size(vr,2) == 0
         allocate(candidates(size(alphar)), fixed_zero(size(A,1)), stat=ierr)
         if (ierr /= 0) return
         call order_star_LNA_candidates(s, alphar, alphai, beta, candidates, ncandidates)
         nrequested = min(s% star_LNA_num_modes, ncandidates)
         allocate( &
            mode_indices(nrequested), mode_residuals(nrequested), mode_vectors(size(A, 1), nrequested), &
            batch(size(A, 1), merge(nrequested, 0, use_inverse)), scaled_eigenvector(size(A, 1)), &
            initial_eigenvector(size(A, 1)), full_eigenvector(size(A, 1)), stat=ierr)
         if (ierr /= 0) return
         call star_LNA_matrix_bandwidth(A_scaled, B_scaled, kl, ku)
         call star_LNA_fixed_zeros(A, B, kl, ku, fixed_zero)
         recovery_ticks = 0
         call system_clock(count_rate=clock_rate)
         mode_residuals = 0d0
         refinement_target = min(s% star_LNA_max_eigenvector_residual, star_LNA_max_residual_for_newton)
         found_first_mode = .false.
         batch_start = 1
         batch_end = 0
         do candidate = 1, ncandidates
            if (num_modes >= nrequested) exit
            best = candidates(candidate)
            call finite_sigma_from_star_LNA_eigenvalue(alphar(best), alphai(best), beta(best), &
               sigma_re, sigma_im, op_err)
            if (op_err /= 0) cycle
            sigma = cmplx(sigma_re, sigma_im, kind=dp)
            if (use_inverse) then
               ! Only request more vectors when candidates fail the ordered selection below.
               if (candidate > batch_end) then
                  batch_start = candidate
                  batch_end = min(ncandidates, batch_start + nrequested - num_modes - 1)
                  call system_clock(time0)
                  call recover_star_LNA_vectors( &
                     A_scaled, B_scaled, kl, ku, alphar, alphai, beta, &
                     candidates(batch_start:batch_end), batch, ierr)
                  if (ierr /= 0) return
                  call system_clock(time1)
                  recovery_ticks = recovery_ticks + time1 - time0
               end if
               scaled_eigenvector = batch(:, candidate - batch_start + 1)
            else
               call load_star_LNA_eigenvector( &
                  vr, best, alphai(best), scaled_eigenvector, op_err)
               if (op_err /= 0) cycle
            end if
            where (fixed_zero) scaled_eigenvector = 0d0
            full_eigenvector = full_col_scale*scaled_eigenvector
            call star_LNA_eigenvector_residual_from_vector( &
               A, B, kl, ku, sigma, full_eigenvector, eigenvector_residual, &
               eigenvector_residual_row, op_err)
            initial_residual = eigenvector_residual
            initial_residual_row = eigenvector_residual_row

            if (op_err == 0 .and. eigenvector_residual > refinement_target) then
               refinement_attempts = refinement_attempts + 1
               initial_sigma = sigma
               initial_eigenvector = scaled_eigenvector
               call refine_star_LNA_eigenpair( &
                  A_scaled, B_scaled, kl, ku, fixed_zero, refinement_target, &
                  sigma, scaled_eigenvector, refinement_iterations, &
                  refinement_improved, op_err)
               if (op_err /= 0) then
                  ierr = op_err
                  return
               end if
               refinement_iterations_total = refinement_iterations_total + refinement_iterations
               if (refinement_improved) then
                  sigma_re = real(sigma, kind=dp)
                  sigma_im = aimag(sigma)
                  full_eigenvector = full_col_scale*scaled_eigenvector
                  call star_LNA_eigenvector_residual_from_vector( &
                     A, B, kl, ku, sigma, full_eigenvector, eigenvector_residual, &
                     eigenvector_residual_row, op_err)
                  if (op_err == 0 .and. eigenvector_residual < initial_residual) then
                     refined_eigenpairs = refined_eigenpairs + 1
                     if (eigenvector_residual <= refinement_target) &
                        converged_eigenpairs = converged_eigenpairs + 1
                     if (alphai(best) <= 0d0 .or. best >= size(alphai) .or. sigma_im <= 0d0) then
                        ierr = -1
                        return
                     end if
                     alphar(best:best+1) = sigma_re
                     alphai(best) = sigma_im
                     alphai(best+1) = -sigma_im
                     beta(best:best+1) = 1d0
                  else
                     sigma = initial_sigma
                     scaled_eigenvector = initial_eigenvector
                     sigma_re = real(sigma, kind=dp)
                     sigma_im = aimag(sigma)
                     eigenvector_residual = initial_residual
                     eigenvector_residual_row = initial_residual_row
                     op_err = 0
                  end if
               end if
            end if

            if (op_err == 0) then
               frequency_uHz = frequency_uHz_for_star_LNA(sigma_im)
               logKE_per_cycle = rsp_logKE_per_cycle_for_star_LNA(sigma_re, sigma_im)
               if (sigma_im <= 1d-99 .or. &
                     frequency_uHz < s% star_LNA_min_mode_frequency_uHz) cycle
               if (s% star_LNA_max_abs_mode_eta > 0d0 .and. &
                     abs(logKE_per_cycle) > s% star_LNA_max_abs_mode_eta) cycle
            end if
            if (op_err /= 0 .or. &
                  eigenvector_residual > s% star_LNA_max_eigenvector_residual) then
               rejected_residuals = rejected_residuals + 1
               if (op_err == 0) then
                  min_rejected_residual = min(min_rejected_residual, eigenvector_residual)
                  max_rejected_residual = max(max_rejected_residual, eigenvector_residual)
                  if (first_rejected_index == 0 .and. &
                        ((.not. found_first_mode .and. &
                           logKE_per_cycle > s% star_LNA_min_first_mode_eta) .or. &
                         (found_first_mode .and. &
                           logKE_per_cycle >= s% star_LNA_min_mode_eta))) then
                     first_rejected_index = best
                     first_rejected_row = eigenvector_residual_row
                     first_rejected_residual = eigenvector_residual
                  end if
               end if
               cycle
            end if
            if (.not. accept_star_LNA_growth(s, logKE_per_cycle, found_first_mode)) cycle

            num_modes = num_modes + 1
            mode_indices(num_modes) = best
            mode_residuals(num_modes) = eigenvector_residual
            mode_vectors(:, num_modes) = full_col_scale*scaled_eigenvector
         end do

         if (use_inverse) then
            write(*,'(a,i0,a,i0)') 'star_LNA: inverse iteration candidates = ', batch_end, &
               ', selected modes = ', num_modes
            if (clock_rate > 0) write(*,'(a,f0.5,a)') 'star_LNA: inverse iteration wall time = ', &
               real(recovery_ticks, dp)/clock_rate, ' s'
         end if
         if (refinement_attempts > 0) &
            write(*,'(a,i0,a,i0,a,i0,a,i0,a,1pe12.4)') &
               'star_LNA: eigenvector refinement attempts = ', refinement_attempts, &
               ', improved eigenpairs = ', refined_eigenpairs, &
               ', converged eigenpairs = ', converged_eigenpairs, &
               ', iterations = ', refinement_iterations_total, &
               ', target = ', refinement_target
         if (refinement_attempts > 0) &
            write(*,'(a,i0,a,i0)') &
               'star_LNA: full matrix lower bandwidth = ', kl, ', upper bandwidth = ', ku
         if (rejected_residuals > 0) then
            write(*,'(a,i0,a,1pe12.4)') &
               'star_LNA: rejected roots with large eigenvector residual = ', &
               rejected_residuals, ', limit = ', s% star_LNA_max_eigenvector_residual
            if (min_rejected_residual < huge(1d0)) &
               write(*,'(a,2(1pe12.4,1x))') &
                  'star_LNA: rejected eigenvector residual range = ', &
                  min_rejected_residual, max_rejected_residual
         end if
         if (first_rejected_index > 0) then
            call finite_sigma_from_star_LNA_eigenvalue( &
               alphar(first_rejected_index), alphai(first_rejected_index), &
               beta(first_rejected_index), sigma_re, sigma_im, op_err)
            if (op_err == 0) then
               first_rejected_period_days = period_sec_for_star_LNA(sigma_im)/86400d0
               call matrix_index_to_zone_slot( &
                  map, first_rejected_row, first_rejected_k, first_rejected_slot)
               write(*,'(a,1pe12.4,a,1pe12.4)') &
                  'star_LNA: first residual-rejected candidate period_days = ', &
                  first_rejected_period_days, ', residual = ', first_rejected_residual
               write(*,'(a,i0,a,i0,a,a)') &
                  'star_LNA: largest residual for that candidate is row ', &
                  first_rejected_row, ', k = ', first_rejected_k, &
                  ', row variable = ', trim(var_name_from_slot(map, first_rejected_slot))
            end if
         end if
      end subroutine select_star_LNA_modes


      subroutine print_star_LNA_period_growth( &
            s, alphar, alphai, beta, mode_indices, mode_residuals, num_modes)
         type(star_info), pointer :: s
         real(dp), intent(in) :: alphar(:), alphai(:), beta(:)
         real(dp), intent(in) :: mode_residuals(:)
         integer, intent(in) :: mode_indices(:), num_modes
         integer :: mode, idx, op_err
         real(dp) :: sigma_re, sigma_im, period_days, logKE_per_cycle
         real(dp) :: ke_growth_per_period, grekm_growth_per_period, amp_growth_per_period

         write(*,'(a)') 'star_LNA modes:'
         write(*,'(a)') &
            ' mode     P(days)      logKE/cyc      KE frac        GREKM       amp frac      residual'
         if (num_modes < 1) then
            write(*,'(a)') 'star_LNA: no modes passed the frequency/logKE_per_cycle selection.'
            return
         end if
         do mode = 1, num_modes
            idx = mode_indices(mode)
            call finite_sigma_from_star_LNA_eigenvalue(alphar(idx), alphai(idx), beta(idx), &
               sigma_re, sigma_im, op_err)
            if (op_err /= 0) cycle
            period_days = period_days_for_star_LNA(sigma_im)
            logKE_per_cycle = rsp_logKE_per_cycle_for_star_LNA(sigma_re, sigma_im)
            ke_growth_per_period = ke_fractional_growth_per_period_for_star_LNA(sigma_re, sigma_im)
            grekm_growth_per_period = rsp_grekm_growth_per_period_for_star_LNA(sigma_re, sigma_im)
            amp_growth_per_period = amp_fractional_growth_per_period_for_star_LNA(sigma_re, sigma_im)
            write(*,'(1x,i5,6(1x,1pe13.5))') mode - 1, period_days, logKE_per_cycle, &
               ke_growth_per_period, grekm_growth_per_period, amp_growth_per_period, &
               mode_residuals(mode)
         end do
      end subroutine print_star_LNA_period_growth


      subroutine write_star_LNA_raw_modes( &
            s, map, alphar, alphai, beta, nvar_dynamic, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         real(dp), intent(in) :: alphar(:), alphai(:), beta(:)
         integer, intent(in) :: nvar_dynamic
         integer, intent(out) :: ierr
         integer :: io, raw_rank, best, j, op_err
         real(dp) :: sigma_re, sigma_im, omega, best_omega
         real(dp) :: period_days, pulsation_Q_days, logKE_per_cycle
         real(dp) :: ke_growth_per_period, grekm_growth_per_period, amp_growth_per_period
         logical, allocatable :: used(:)
         character(len=512) :: filename

         ierr = 0
         call star_LNA_output_filename(s, '_raw_modes.data', filename)
         open(newunit=io, file=trim(filename), action='write', status='replace', iostat=ierr)
         if (ierr /= 0) return

         write(io,'(a)') '# star_LNA raw finite positive frequency eigenvalues'
         write(io,'(a)') '# sorted by increasing sigma_imag before frequency, growth and residual selection'
         write(io,'(a)') '# values are written before refinement against the full matrices'
         write(io,'(a,1x,i0)') '# nz', map%nz
         write(io,'(a,1x,i0)') '# model_nz', s% nz
         write(io,'(a,1x,1pe24.16)') '# star_LNA_T_inner', s% star_LNA_T_inner
         write(io,'(a,1x,i0)') '# nvar_total', map%nvar_total
         write(io,'(a,1x,i0)') '# nvar_dynamic', nvar_dynamic
         write(io,'(a)') '# eigen indices refer to the reduced generalized eigenproblem'
         write(io,'(a)') &
            '# raw_rank eigen_index sigma_real sigma_imag ' // &
            'period_days pulsation_constant_Q_days W_rad_per_sec logKE_per_cycle beta ' // &
            'ke_fractional_growth_per_period grekm_growth_per_period ' // &
            'amplitude_fractional_growth_per_period'

         allocate(used(size(alphar)), stat=ierr)
         if (ierr /= 0) then
            close(io)
            return
         end if
         used = .false.
         raw_rank = 0

         do
            best = 0
            best_omega = huge(1d0)
            do j = 1, size(alphar)
               if (used(j)) cycle
               call finite_sigma_from_star_LNA_eigenvalue(alphar(j), alphai(j), beta(j), &
                  sigma_re, sigma_im, op_err)
               if (op_err /= 0) cycle
               omega = sigma_im
               if (omega <= 1d-99) cycle
               if (omega < best_omega) then
                  best = j
                  best_omega = omega
               end if
            end do
            if (best == 0) exit

            used(best) = .true.
            call finite_sigma_from_star_LNA_eigenvalue(alphar(best), alphai(best), beta(best), &
               sigma_re, sigma_im, op_err)
            if (op_err /= 0) cycle
            raw_rank = raw_rank + 1
            omega = abs(sigma_im)
            period_days = period_days_for_star_LNA(sigma_im)
            pulsation_Q_days = pulsation_constant_Q_days_for_star_LNA(s, period_days)
            logKE_per_cycle = rsp_logKE_per_cycle_for_star_LNA(sigma_re, sigma_im)
            ke_growth_per_period = ke_fractional_growth_per_period_for_star_LNA(sigma_re, sigma_im)
            grekm_growth_per_period = rsp_grekm_growth_per_period_for_star_LNA(sigma_re, sigma_im)
            amp_growth_per_period = amp_fractional_growth_per_period_for_star_LNA(sigma_re, sigma_im)
            write(io,'(2(i0,1x),10(1pe24.16,1x))') &
               raw_rank, best, &
               sigma_re, sigma_im, period_days, pulsation_Q_days, omega, logKE_per_cycle, beta(best), &
               ke_growth_per_period, grekm_growth_per_period, amp_growth_per_period
         end do

         deallocate(used)
         close(io)
         ierr = 0
      end subroutine write_star_LNA_raw_modes


      subroutine write_star_LNA_period_growth(s, map, alphar, alphai, beta, &
            nvar_dynamic, mode_indices, mode_residuals, num_modes, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         real(dp), intent(in) :: alphar(:), alphai(:), beta(:)
         real(dp), intent(in) :: mode_residuals(:)
         integer, intent(in) :: nvar_dynamic, mode_indices(:), num_modes
         integer, intent(out) :: ierr
         integer :: io, mode, idx, op_err, selected
         real(dp) :: sigma_re, sigma_im, omega, period_sec, period_days, &
            pulsation_Q_days, logKE_per_cycle
         real(dp) :: ke_growth_per_period, grekm_growth_per_period, amp_growth_per_period
         character(len=512) :: filename

         ierr = 0
         call star_LNA_output_filename(s, '_period_growth.data', filename)
         open(newunit=io, file=trim(filename), action='write', status='replace', iostat=ierr)
         if (ierr /= 0) return

         write(io,'(a)') '# star_LNA mode summary'
         if (nvar_dynamic == 0) then
            write(io,'(a)') '# contour on the full generalized eigenproblem: A*x = sigma*B*x'
            write(io,'(a,1x,1pe24.16)') '# star_LNA_max_mode_frequency_uHz', star_LNA_contour_ceiling(s)
         else
            write(io,'(a)') '# algebraically reduced generalized eigenproblem: A*x = sigma*B*x'
         end if
         write(io,'(a,1x,i0)') '# nz', map%nz
         write(io,'(a,1x,i0)') '# model_nz', s% nz
         write(io,'(a,1x,1pe24.16)') '# star_LNA_T_inner', s% star_LNA_T_inner
         write(io,'(a,1x,i0)') '# nvar_total', map%nvar_total
         if (nvar_dynamic > 0) write(io,'(a,1x,i0)') '# nvar_dynamic', nvar_dynamic
         write(io,'(a,1x,1pe24.16)') '# star_LNA_min_mode_frequency_uHz', &
            s% star_LNA_min_mode_frequency_uHz
         write(io,'(a,1x,1pe24.16)') '# star_LNA_min_first_mode_eta', &
            s% star_LNA_min_first_mode_eta
         write(io,'(a,1x,1pe24.16)') '# star_LNA_min_mode_eta', &
            s% star_LNA_min_mode_eta
         write(io,'(a,1x,1pe24.16)') '# star_LNA_max_abs_mode_eta', &
            s% star_LNA_max_abs_mode_eta
         write(io,'(a,1x,1pe24.16)') '# star_LNA_max_eigenvector_residual', &
            s% star_LNA_max_eigenvector_residual
         write(io,'(a)') '# legacy *_eta controls filter logKE_per_cycle'
         write(io,'(a,1x,l1)') '# star_LNA_set_initial_velocity', &
            s% star_LNA_set_initial_velocity
         write(io,'(a,1x,i0)') '# star_LNA_mode_for_period', &
            s% star_LNA_mode_for_period
         write(io,'(a,1x,i0)') '# star_LNA_kick_mode_1', &
            s% star_LNA_kick_mode_1
         write(io,'(a,1x,1pe24.16)') '# star_LNA_kick_fraction_1', &
            s% star_LNA_kick_fraction_1
         write(io,'(a,1x,i0)') '# star_LNA_kick_mode_2', &
            s% star_LNA_kick_mode_2
         write(io,'(a,1x,1pe24.16)') '# star_LNA_kick_fraction_2', &
            s% star_LNA_kick_fraction_2
         write(io,'(a,1x,i0)') '# star_LNA_kick_mode_3', &
            s% star_LNA_kick_mode_3
         write(io,'(a,1x,1pe24.16)') '# star_LNA_kick_fraction_3', &
            s% star_LNA_kick_fraction_3
         write(io,'(a,1x,a)') '# star_LNA_kick_normalization', trim(s% star_LNA_kick_normalization)
         write(io,'(a,1x,1pe24.16)') '# star_LNA_kick_vsurf_km_per_sec', &
            s% star_LNA_kick_vsurf_km_per_sec
         write(io,'(a)') '# mode and star_LNA_kick_mode_* start at one; control_mode_index starts at zero'
         write(io,'(a)') &
            '# logKE_per_cycle = 4*pi*sigma_real/sigma_imag, the RSP LINA logarithmic kinetic energy convention'
         write(io,'(a)') &
            '# ke_fractional_growth_per_period is exp(logKE_per_cycle)-1; ' // &
            'grekm_growth_per_period is 2*tanh(logKE_per_cycle/2)'
         write(io,'(a)') &
            '# amplitude_fractional_growth_per_period is exp(logKE_per_cycle/2)-1'
         if (nvar_dynamic == 0) then
            write(io,'(a)') '# eigen indices refer to frequency-ordered contour candidates'
         else
            write(io,'(a)') '# eigen indices refer to the reduced generalized eigenproblem'
         end if
         write(io,'(a)') &
            '# max_eigenvector_residual is evaluated after refinement against the full matrices'
         write(io,'(a)') &
            '# pulsation_constant_Q_days follows RSP LINA: P_days*sqrt((M/Msun)*(Rsun/R)^3)'
         write(io,'(a)') &
            '# mode control_mode_index selected_for_initial_velocity eigen_index ' // &
            'sigma_real sigma_imag period_days pulsation_constant_Q_days W_rad_per_sec ' // &
            'logKE_per_cycle beta ' // &
            'ke_fractional_growth_per_period grekm_growth_per_period ' // &
            'amplitude_fractional_growth_per_period max_eigenvector_residual'

         do mode = 1, num_modes
            idx = mode_indices(mode)
            call finite_sigma_from_star_LNA_eigenvalue(alphar(idx), alphai(idx), beta(idx), &
               sigma_re, sigma_im, op_err)
            if (op_err /= 0) cycle
            period_sec = period_sec_for_star_LNA(sigma_im)
            omega = abs(sigma_im)
            period_days = period_sec/86400d0
            pulsation_Q_days = pulsation_constant_Q_days_for_star_LNA(s, period_days)
            logKE_per_cycle = rsp_logKE_per_cycle_for_star_LNA(sigma_re, sigma_im)
            ke_growth_per_period = ke_fractional_growth_per_period_for_star_LNA(sigma_re, sigma_im)
            grekm_growth_per_period = rsp_grekm_growth_per_period_for_star_LNA(sigma_re, sigma_im)
            amp_growth_per_period = amp_fractional_growth_per_period_for_star_LNA(sigma_re, sigma_im)
            selected = merge(1, 0, selected_for_star_LNA_initial_velocity(s, mode))
            write(io,'(4(i0,1x),11(1pe24.16,1x))') &
               mode, mode - 1, selected, idx, &
               sigma_re, sigma_im, period_days, pulsation_Q_days, omega, logKE_per_cycle, beta(idx), &
               ke_growth_per_period, grekm_growth_per_period, amp_growth_per_period, &
               mode_residuals(mode)
         end do

         close(io)
         ierr = 0
      end subroutine write_star_LNA_period_growth


      subroutine write_star_LNA_eigenfunctions(s, map, alphar, alphai, beta, mode_vectors, &
            mode_indices, num_modes, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         real(dp), intent(in) :: alphar(:), alphai(:), beta(:)
         complex(dp), intent(in) :: mode_vectors(:,:)
         integer, intent(in) :: mode_indices(:), num_modes
         integer, intent(out) :: ierr
         integer :: mode, idx, op_err
         real(dp) :: sigma_re, sigma_im
         complex(dp), allocatable :: eigenvector(:)

         ierr = 0
         allocate(eigenvector(map%nvar_total), stat=ierr)
         if (ierr /= 0) return

         do mode = 1, num_modes
            idx = mode_indices(mode)
            call finite_sigma_from_star_LNA_eigenvalue(alphar(idx), alphai(idx), beta(idx), &
               sigma_re, sigma_im, op_err)
            if (op_err /= 0) cycle
            eigenvector = mode_vectors(:, mode)
            call normalize_star_LNA_eigenvector(map, eigenvector)
            if (s% star_LNA_write_eigenfunctions) then
               call write_one_star_LNA_eigenfunction(s, map, mode, idx, &
                  sigma_re, sigma_im, eigenvector, ierr)
               if (ierr /= 0) exit
            end if
            if (s% star_LNA_write_work_integrals) then
               call write_one_star_LNA_work(s, map, mode, idx, &
                  sigma_re, sigma_im, eigenvector, ierr)
               if (ierr /= 0) exit
            end if
         end do

         deallocate(eigenvector)
      end subroutine write_star_LNA_eigenfunctions


      subroutine set_star_LNA_initial_velocity(s, map, alphar, alphai, beta, mode_vectors, &
            mode_indices, num_modes, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         real(dp), intent(in) :: alphar(:), alphai(:), beta(:)
         complex(dp), intent(in) :: mode_vectors(:,:)
         integer, intent(in) :: mode_indices(:), num_modes
         integer, intent(out) :: ierr
         integer :: period_mode, idx, op_err, largest_active_kick_mode
         real(dp) :: sigma_re, sigma_im, period_sec, period_days
         real(dp) :: active_fraction_sum
         complex(dp), allocatable :: kick_eigenvector(:)

         ierr = 0
         period_mode = s% star_LNA_mode_for_period + 1
         if (period_mode < 1 .or. period_mode > num_modes) then
            write(*,'(a,i0,a,i0)') 'star_LNA_mode_for_period = ', &
               s% star_LNA_mode_for_period, ' but selected num_modes = ', num_modes
            ierr = -1
            return
         end if

         largest_active_kick_mode = s% star_LNA_kick_mode_1
         if (s% star_LNA_kick_mode_2 > 0 .and. s% star_LNA_kick_fraction_2 > 0d0) &
            largest_active_kick_mode = max(largest_active_kick_mode, s% star_LNA_kick_mode_2)
         if (s% star_LNA_kick_mode_3 > 0 .and. s% star_LNA_kick_fraction_3 > 0d0) &
            largest_active_kick_mode = max(largest_active_kick_mode, s% star_LNA_kick_mode_3)
         if (largest_active_kick_mode > num_modes) then
            write(*,'(a,i0,a,i0)') 'largest star_LNA kick mode is ', &
               largest_active_kick_mode, &
               ' but selected num_modes = ', num_modes
            ierr = -1
            return
         end if

         allocate(kick_eigenvector(map%nvar_total), stat=ierr)
         if (ierr /= 0) return
         kick_eigenvector = (0d0, 0d0)

         active_fraction_sum = s% star_LNA_kick_fraction_1
         call add_star_LNA_kick_component( &
            s, map, mode_vectors, s% star_LNA_kick_mode_1, &
            s% star_LNA_kick_fraction_1, kick_eigenvector, ierr)
         if (ierr /= 0) then
            deallocate(kick_eigenvector)
            return
         end if

         if (s% star_LNA_kick_mode_2 > 0 .and. s% star_LNA_kick_fraction_2 > 0d0) then
            active_fraction_sum = active_fraction_sum + s% star_LNA_kick_fraction_2
            call add_star_LNA_kick_component( &
               s, map, mode_vectors, s% star_LNA_kick_mode_2, &
               s% star_LNA_kick_fraction_2, kick_eigenvector, ierr)
            if (ierr /= 0) then
               deallocate(kick_eigenvector)
               return
            end if
         end if

         if (s% star_LNA_kick_mode_3 > 0 .and. s% star_LNA_kick_fraction_3 > 0d0) then
            active_fraction_sum = active_fraction_sum + s% star_LNA_kick_fraction_3
            call add_star_LNA_kick_component( &
               s, map, mode_vectors, s% star_LNA_kick_mode_3, &
               s% star_LNA_kick_fraction_3, kick_eigenvector, ierr)
            if (ierr /= 0) then
               deallocate(kick_eigenvector)
               return
            end if
         end if

         if (active_fraction_sum <= 0d0) then
            write(*,'(a)') 'star_LNA active kick fractions sum to zero.'
            ierr = -1
            deallocate(kick_eigenvector)
            return
         end if
         kick_eigenvector = kick_eigenvector/active_fraction_sum

         idx = mode_indices(period_mode)
         call finite_sigma_from_star_LNA_eigenvalue(alphar(idx), alphai(idx), beta(idx), &
            sigma_re, sigma_im, op_err)
         if (op_err /= 0) then
            ierr = -1
         else
            call set_star_LNA_velocity_from_eigenvector(s, map, kick_eigenvector, ierr)
         end if

         if (ierr == 0) then
            period_sec = period_sec_for_star_LNA(sigma_im)
            period_days = period_sec/86400d0
            if (s% RSP_flag) then
               s% rsp_period = period_sec
               s% RSP_have_set_velocities = .true.
            end if
            if (s% RSP2_flag) s% RSP2_period = period_sec
            write(*,'(a,3(i0,1x),a,3(1pe14.6,1x),a,1pe14.6,a,1pe14.6)') &
               'star_LNA: set initial velocity from kick modes ', &
               s% star_LNA_kick_mode_1, s% star_LNA_kick_mode_2, s% star_LNA_kick_mode_3, &
               ', fractions ', &
               s% star_LNA_kick_fraction_1, s% star_LNA_kick_fraction_2, &
               s% star_LNA_kick_fraction_3, &
               ', period_days = ', period_days, &
               ', ' // trim(s% star_LNA_kick_normalization) // '_kick_km_per_sec = ', s% star_LNA_kick_vsurf_km_per_sec
         end if

         deallocate(kick_eigenvector)
      end subroutine set_star_LNA_initial_velocity


      subroutine add_star_LNA_kick_component(s, map, mode_vectors, mode, fraction, kick_eigenvector, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         complex(dp), intent(in) :: mode_vectors(:,:)
         integer, intent(in) :: mode
         real(dp), intent(in) :: fraction
         complex(dp), intent(inout) :: kick_eigenvector(:)
         integer, intent(out) :: ierr
         integer :: slot, stride, pivot
         complex(dp) :: anchor

         ierr = 0
         if (fraction == 0d0) return
         slot = var_slot(map, velocity_var_for_star_LNA(map))
         stride = map%nvar_per_zone
         associate (velocity => mode_vectors(slot::stride,mode), kick => kick_eigenvector(slot::stride))
            pivot = 1
            if (s% star_LNA_kick_normalization == 'peak') pivot = maxloc(abs(velocity),dim=1)
            anchor = velocity(pivot)
            if (abs(anchor) <= 1d-99 .or. is_bad(abs(anchor))) then
               write(*,'(a,i0)') 'star_LNA cannot normalize the velocity of kick mode ', mode
               ierr = -1
               return
            end if
            kick = kick + fraction*velocity/anchor
         end associate
      end subroutine add_star_LNA_kick_component


      subroutine set_star_LNA_velocity_from_eigenvector(s, map, eigenvector, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         complex(dp), intent(in) :: eigenvector(:)
         integer, intent(out) :: ierr
         integer :: k, max_k, max_v_div_cs_k, velocity_var, slot
         real(dp) :: kick_cms, amplitude, max_abs_v, max_v_div_cs, v_div_cs, velocity
         complex(dp) :: phase, dv

         ierr = 0
         kick_cms = 1d5*s% star_LNA_kick_vsurf_km_per_sec
         velocity_var = velocity_var_for_star_LNA(map)
         slot = var_slot(map, velocity_var)
         phase = 1d0
         if (s% star_LNA_kick_normalization == 'peak') then
            ! The real mixture can peak in a different zone from any individual mode.
            amplitude = maxval(abs(real(eigenvector(slot::map%nvar_per_zone),dp)))
         else
            amplitude = abs(eigenvector(slot))
            if (amplitude > 1d-99) phase = eigenvector(slot)/amplitude
         end if
         if (amplitude <= 1d-99 .or. is_bad(amplitude)) then
            write(*,'(a)') 'star_LNA cannot normalize the combined velocity kick.'
            ierr = -1
            return
         end if

         if (s% v_flag) s% v_center = 0d0
         max_k = 1
         max_v_div_cs_k = 1
         max_abs_v = 0d0
         max_v_div_cs = 0d0
         do k = 1, s% nz
            if (k <= map%nz) then
               dv = star_LNA_eigen_component(map, eigenvector, k, velocity_var)/phase
               velocity = kick_cms*dble(dv)/amplitude
            else
               velocity = 0d0
            end if
            if (is_bad(velocity)) then
               write(*,'(a,i0)') 'star_LNA kick produced a bad velocity at k = ', k
               ierr = -1
               return
            end if

            if (s% u_flag) then
               s% u(k) = velocity
               if (s% i_u > 0) then
                  s% xh(s% i_u, k) = velocity
                  s% xh_start(s% i_u, k) = velocity
               end if
               s% u_start(k) = velocity
               s% dxh_u(k) = 0d0
            else
               s% v(k) = velocity
               if (s% i_v > 0) then
                  s% xh(s% i_v, k) = velocity
                  s% xh_start(s% i_v, k) = velocity
               end if
               s% v_start(k) = velocity
               s% dxh_v(k) = 0d0
            end if

            if (abs(velocity) > max_abs_v) then
               max_abs_v = abs(velocity)
               max_k = k
            end if
            if (s% csound(k) > 0d0) then
               v_div_cs = abs(velocity)/s% csound(k)
               if (v_div_cs > max_v_div_cs) then
                  max_v_div_cs = v_div_cs
                  max_v_div_cs_k = k
               end if
            end if
         end do

         if (s% u_flag) then
            call do_uface_and_Pface(s, ierr)
            if (ierr /= 0) return
            s% u_face_start(1:s% nz) = s% u_face_val(1:s% nz)
            s% u_face_P_start(1:s% nz) = s% u_face_P_ad(1:s% nz)%val
            s% P_face_start(1:s% nz) = s% P_face_ad(1:s% nz)% val
         end if

         if (map%nz < s% nz) &
            write(*,'(a,i0,a,i0)') &
               'star_LNA: set velocity to zero below the envelope in zones ', &
               map%nz + 1, ' through ', s% nz

         write(*,'(a,1pe14.6,a,i0,a,1pe14.6,a,i0)') &
            'star_LNA: kick max |velocity| = ', max_abs_v/1d5, ' km/s at k = ', max_k, &
            ', max |velocity|/cs = ', max_v_div_cs, ' at k = ', max_v_div_cs_k
         if (abs(kick_cms) > 0d0 .and. max_abs_v > 10d0*abs(kick_cms)) then
            write(*,'(a,1pe14.6)') &
               'star_LNA warning: interior kick amplitude exceeds 10 times the requested surface kick; ratio = ', &
               max_abs_v/abs(kick_cms)
         end if
      end subroutine set_star_LNA_velocity_from_eigenvector


      logical function selected_for_star_LNA_initial_velocity(s, mode) result(selected)
         type(star_info), pointer :: s
         integer, intent(in) :: mode

         selected = .false.
         if (.not. s% star_LNA_set_initial_velocity) return
         if (s% star_LNA_kick_fraction_1 > 0d0 .and. &
               mode == s% star_LNA_kick_mode_1) selected = .true.
         if (s% star_LNA_kick_mode_2 > 0 .and. &
               s% star_LNA_kick_fraction_2 > 0d0 .and. &
               mode == s% star_LNA_kick_mode_2) selected = .true.
         if (s% star_LNA_kick_mode_3 > 0 .and. &
               s% star_LNA_kick_fraction_3 > 0d0 .and. &
               mode == s% star_LNA_kick_mode_3) selected = .true.
      end function selected_for_star_LNA_initial_velocity


      subroutine load_star_LNA_eigenvector(vr, idx, alphai_idx, eigenvector, ierr)
         real(dp), intent(in) :: vr(:,:), alphai_idx
         integer, intent(in) :: idx
         complex(dp), intent(out) :: eigenvector(:)
         integer, intent(out) :: ierr

         ierr = 0
         if (alphai_idx > 0d0) then
            if (idx >= size(vr, 2)) then
               ierr = -1
               return
            end if
            eigenvector = cmplx(vr(:, idx), vr(:, idx + 1), kind=dp)
         else if (alphai_idx < 0d0) then
            if (idx <= 1) then
               ierr = -1
               return
            end if
            eigenvector = cmplx(vr(:, idx - 1), -vr(:, idx), kind=dp)
         else
            eigenvector = cmplx(vr(:, idx), 0d0, kind=dp)
         end if
      end subroutine load_star_LNA_eigenvector


      subroutine star_LNA_matrix_bandwidth(A, B, kl, ku)
         real(dp), intent(in) :: A(:,:), B(:,:)
         integer, intent(out) :: kl, ku
         integer :: i, j

         kl = 0
         ku = 0
         do j = 1, size(A, 2)
            do i = 1, size(A, 1)
               if (A(i, j) == 0d0 .and. B(i, j) == 0d0) cycle
               kl = max(kl, i - j)
               ku = max(ku, j - i)
            end do
         end do
      end subroutine star_LNA_matrix_bandwidth


      subroutine star_LNA_eigenvector_residual_from_vector( &
            A, B, kl, ku, sigma, eigenvector, max_residual, max_residual_row, ierr, Ax, Bx, normwise_residual)
         real(dp), intent(in) :: A(:,:), B(:,:)
         integer, intent(in) :: kl, ku
         complex(dp), intent(in) :: sigma, eigenvector(:)
         real(dp), intent(out) :: max_residual
         integer, intent(out) :: max_residual_row
         integer, intent(out) :: ierr
         complex(dp), intent(out), optional :: Ax(:), Bx(:)
         real(dp), intent(out), optional :: normwise_residual
         integer :: i, j, i_first, i_last
         real(dp) :: residual
         real(dp) :: row_scale(size(A, 1))
         complex(dp) :: Ax_local(size(A, 1)), Bx_local(size(A, 1))

         ierr = 0
         max_residual = huge(1d0)
         if (present(normwise_residual)) normwise_residual = huge(1d0)
         max_residual_row = 0
         Ax_local = (0d0, 0d0)
         Bx_local = (0d0, 0d0)
         row_scale = 0d0
         do j = 1, size(A, 2)
            i_first = max(1, j - ku)
            i_last = min(size(A, 1), j + kl)
            do i = i_first, i_last
               Ax_local(i) = Ax_local(i) + A(i, j)*eigenvector(j)
               Bx_local(i) = Bx_local(i) + B(i, j)*eigenvector(j)
               row_scale(i) = row_scale(i) + &
                  (abs(A(i, j)) + abs(sigma)*abs(B(i, j)))*abs(eigenvector(j))
            end do
         end do
         if (maxval(row_scale) <= tiny(1d0) .or. is_bad(maxval(row_scale))) then
            ierr = -1
            return
         end if

         max_residual = 0d0
         do i = 1, size(A, 1)
            if (row_scale(i) <= tiny(1d0)) cycle
            residual = abs(Ax_local(i) - sigma*Bx_local(i))/row_scale(i)
            if (is_bad(residual)) then
               max_residual = huge(1d0)
               ierr = -1
               return
            end if
            ! The triangle inequality bounds this residual by one.
            residual = min(1d0, residual)
            if (residual > max_residual) then
               max_residual = residual
               max_residual_row = i
            end if
         end do
         if (is_bad(max_residual)) ierr = -1
         if (present(normwise_residual)) normwise_residual = &
            maxval(abs(Ax_local - sigma*Bx_local))/maxval(row_scale)
         if (present(Ax)) Ax = Ax_local
         if (present(Bx)) Bx = Bx_local
      end subroutine star_LNA_eigenvector_residual_from_vector


      subroutine recover_star_LNA_vectors(A, B, kl, ku, alphar, alphai, beta, indices, vectors, ierr)
         real(dp), intent(in) :: A(:,:), B(:,:), alphar(:), alphai(:), beta(:)
         integer, intent(in) :: kl, ku, indices(:)
         complex(dp), intent(out) :: vectors(:,:)
         integer, intent(out) :: ierr
         integer :: k, idx, j, status(size(indices))
         complex(dp) :: sigma, other
         real(dp) :: offset

         ! Each candidate has its own band factorization. Keep selection and I/O serial.
!$omp parallel do default(none) if(size(indices) > 1) private(idx, j, sigma, other, offset) &
!$omp shared(A, B, kl, ku, alphar, alphai, beta, indices, vectors, status)
         do k = 1, size(indices)
            idx = indices(k)
            sigma = cmplx(alphar(idx), alphai(idx), kind=dp)/beta(idx)
            ! Stay close to this root even if another mode lies within the usual shift.
            offset = sqrt(epsilon(1d0))*abs(sigma)
            do j = 1, size(beta)
               if (j == idx .or. abs(beta(j)) <= 1d-99) cycle
               other = cmplx(alphar(j), alphai(j), kind=dp)/beta(j)
               offset = min(offset, 1d-2*abs(sigma - other))
            end do
            if (offset <= epsilon(1d0)*abs(sigma)) then
               status(k) = -2
               cycle
            end if
            call inverse_iteration_star_LNA(A, B, kl, ku, sigma + offset, vectors(:, k), status(k))
         end do
!$omp end parallel do

         ierr = 0
         do k = 1, size(indices)
            if (status(k) == 0) cycle
            select case (status(k))
            case (-2)
               write(*,'(a,i0)') 'star_LNA: cannot separate neighboring roots at eigenvalue ', indices(k)
            case (-1)
               write(*,'(a,i0)') 'star_LNA: inverse iteration did not converge at eigenvalue ', indices(k)
            case default
               write(*,'(a,i0,a,i0)') 'star_LNA: inverse iteration failed at eigenvalue ', &
                  indices(k), ', status = ', status(k)
            end select
            write(*,'(a)') "star_LNA: try star_LNA_solver = 'dense'."
            ierr = -1
            return
         end do
      end subroutine recover_star_LNA_vectors


      ! Iterate (A - shift*B)*x_new = B*x on the full scaled equations.
      ! Algebraic rows remain in the solve even though B is singular.
      subroutine inverse_iteration_star_LNA(A, B, kl, ku, shift, x, ierr)
         real(dp), intent(in) :: A(:,:), B(:,:)
         integer, intent(in) :: kl, ku
         complex(dp), intent(in) :: shift
         complex(dp), intent(out) :: x(:)
         integer, intent(out) :: ierr
         integer :: j, i_first, i_last, iteration, n, pivot, ldab
         integer, allocatable :: ipiv(:)
         complex(dp), allocatable :: AB(:,:), rhs(:,:), correction(:,:)
         real(dp) :: change
         real(dp), parameter :: tol = sqrt(epsilon(1d0))

         n = size(A, 1)
         ldab = 2*kl + ku + 1
         allocate(AB(ldab, n), ipiv(n), rhs(n, 1), correction(n, 1), stat=ierr)
         if (ierr /= 0) return

         call factor_star_LNA_shift(A, B, kl, ku, shift, AB, ipiv, ierr)
         if (ierr /= 0) return

         ! A deterministic starting vector with no dependence on thread scheduling.
         do j = 1, n
            x(j) = cmplx(cos(real(j, dp)), sin(real(j, dp)), kind=dp)
         end do
         do iteration = 1, star_LNA_max_inverse_iterations
            rhs = (0d0, 0d0)
            do j = 1, n
               i_first = max(1, j - ku)
               i_last = min(n, j + kl)
               rhs(i_first:i_last, 1) = rhs(i_first:i_last, 1) + B(i_first:i_last, j)*x(j)
            end do
            correction(:, 1) = rhs(:, 1)
            call ZGBTRS('N', n, kl, ku, 1, AB, ldab, ipiv, rhs, n, ierr)
            if (ierr /= 0) return

            ! A nearly singular shifted solve can lose enough accuracy to keep
            ! the normalized direction from settling. Refine it once with the
            ! same factors and the defect B*x - (A - shift*B)*rhs.
            do j = 1, n
               i_first = max(1, j - ku)
               i_last = min(n, j + kl)
               correction(i_first:i_last, 1) = correction(i_first:i_last, 1) - &
                  (A(i_first:i_last, j) - shift*B(i_first:i_last, j))*rhs(j, 1)
            end do
            call ZGBTRS('N', n, kl, ku, 1, AB, ldab, ipiv, correction, n, ierr)
            if (ierr /= 0) return
            rhs(:, 1) = rhs(:, 1) + correction(:, 1)

            pivot = maxloc(abs(rhs(:, 1)), dim=1)
            if (abs(rhs(pivot, 1)) <= tiny(1d0) .or. is_bad(abs(rhs(pivot, 1)))) exit
            rhs(:, 1) = rhs(:, 1)/rhs(pivot, 1)
            ! Compare directions independently of the complex phase and pivot.
            change = maxval(abs(x - x(pivot)*rhs(:, 1)))
            x = rhs(:, 1)
            if (iteration > 1 .and. change <= tol) return
         end do
         ierr = -1
      end subroutine inverse_iteration_star_LNA


      subroutine factor_star_LNA_shift(A, B, kl, ku, sigma, AB, ipiv, info)
         real(dp), intent(in) :: A(:,:), B(:,:)
         integer, intent(in) :: kl, ku
         complex(dp), intent(in) :: sigma
         complex(dp), intent(out) :: AB(:,:)
         integer, intent(out) :: ipiv(:), info
         integer :: i, j, n

         n = size(A, 1)
         AB = (0d0, 0d0)
         do j = 1, n
            do i = max(1, j - ku), min(n, j + kl)
               AB(kl + ku + 1 + i - j, j) = cmplx(A(i, j), 0d0, kind=dp) - sigma*B(i, j)
            end do
         end do
         call ZGBTRF(n, n, kl, ku, AB, size(AB, 1), ipiv, info)
      end subroutine factor_star_LNA_shift


      ! Refine A*x = sigma*B*x while fixing one eigenvector component.
      ! Each Newton step solves
      !   (A - sigma*B)*dx - B*x*dsigma = -(A - sigma*B)*x.
      subroutine refine_star_LNA_eigenpair( &
            A, B, kl, ku, fixed_zero, target, sigma, eigenvector, iterations, improved, ierr)
         logical, intent(in) :: fixed_zero(:)
         real(dp), intent(in) :: A(:,:), B(:,:), target
         integer, intent(in) :: kl, ku
         complex(dp), intent(inout) :: sigma, eigenvector(:)
         integer, intent(out) :: iterations
         logical, intent(out) :: improved
         integer, intent(out) :: ierr
         integer :: ldab, lapack_info, line_search, n, norm_idx
         integer, allocatable :: ipiv(:)
         real(dp) :: best_residual, current_residual, initial_residual, step, trial_residual, normwise_residual
         complex(dp) :: current_sigma, delta_sigma, best_sigma, trial_sigma
         complex(dp), allocatable :: AB(:,:), Ax(:), Bx(:), correction(:), &
            current_vector(:), best_vector(:), rhs(:,:), trial_vector(:)
         integer :: residual_row
         logical :: update_frequency

         ierr = 0
         iterations = 0
         improved = .false.
         n = size(A, 1)
         ldab = 2*kl + ku + 1
         allocate( &
            AB(ldab, n), Ax(n), Bx(n), correction(n), current_vector(n), &
            best_vector(n), rhs(n, 2), trial_vector(n), ipiv(n), stat=ierr)
         if (ierr /= 0) return

         current_sigma = sigma
         current_vector = eigenvector
         call star_LNA_eigenvector_residual_from_vector( &
            A, B, kl, ku, current_sigma, current_vector, current_residual, &
            residual_row, ierr, Ax, Bx)
         if (ierr /= 0) then
            ierr = 0
            deallocate(AB, Ax, Bx, correction, current_vector, best_vector, rhs, trial_vector, ipiv)
            return
         end if
         best_residual = current_residual
         initial_residual = current_residual
         best_sigma = current_sigma
         best_vector = current_vector

         do while (iterations < star_LNA_max_refinement_iterations .and. &
               best_residual > target)
            norm_idx = maxloc(abs(current_vector), dim=1)
            if (abs(current_vector(norm_idx)) <= tiny(1d0)) exit
            current_vector = current_vector/current_vector(norm_idx)
            call star_LNA_eigenvector_residual_from_vector( &
               A, B, kl, ku, current_sigma, current_vector, current_residual, &
               residual_row, ierr, Ax, Bx, normwise_residual)
            if (ierr /= 0) then
               ierr = 0
               exit
            end if

            call factor_star_LNA_shift(A, B, kl, ku, current_sigma, AB, ipiv, lapack_info)
            if (lapack_info /= 0) exit
            rhs(:, 1) = -(Ax - current_sigma*Bx)
            rhs(:, 2) = Bx
            call ZGBTRS('N', n, kl, ku, 2, AB, ldab, ipiv, rhs, n, lapack_info)
            if (lapack_info /= 0 .or. abs(rhs(norm_idx, 2)) <= tiny(1d0)) exit

            update_frequency = current_residual <= star_LNA_max_residual_for_newton .or. &
               normwise_residual <= star_LNA_max_normwise_residual_for_newton
            if (update_frequency) then
               delta_sigma = -rhs(norm_idx, 1)/rhs(norm_idx, 2)
               correction = rhs(:, 1) + delta_sigma*rhs(:, 2)
            else
               ! Refine the eigenvector at fixed frequency.
               delta_sigma = 0d0
               correction = rhs(:, 2)/rhs(norm_idx, 2)
            end if
            step = 1d0
            do line_search = 1, 4
               trial_sigma = current_sigma + step*delta_sigma
               if (update_frequency) then
                  trial_vector = current_vector + step*correction
               else
                  ! Avoid subtracting the old vector from small components.
                  trial_vector = (1d0-step)*current_vector + step*correction
               end if
               where (fixed_zero) trial_vector = 0d0
               call star_LNA_eigenvector_residual_from_vector( &
                  A, B, kl, ku, trial_sigma, trial_vector, trial_residual, &
                  residual_row, ierr)
               if (ierr == 0 .and. trial_residual < current_residual) exit
               ierr = 0
               step = 0.5d0*step
            end do
            if (trial_residual >= current_residual) exit

            iterations = iterations + 1
            current_sigma = trial_sigma
            current_vector = trial_vector
            current_residual = trial_residual
            if (current_residual < best_residual) then
               best_residual = current_residual
               best_sigma = current_sigma
               best_vector = current_vector
            end if
         end do

         improved = best_residual < initial_residual
         if (improved) then
            sigma = best_sigma
            eigenvector = best_vector
         end if
         deallocate(AB, Ax, Bx, correction, current_vector, best_vector, rhs, trial_vector, ipiv)
      end subroutine refine_star_LNA_eigenpair


      subroutine normalize_star_LNA_eigenvector(map, eigenvector)
         type(star_LNA_var_map), intent(in) :: map
         complex(dp), intent(inout) :: eigenvector(:)
         complex(dp) :: norm
         real(dp) :: max_abs
         integer :: i, col_lnR

         col_lnR = matrix_index(map, 1, lna_var_lnR)
         if (col_lnR > 0) then
            norm = eigenvector(col_lnR)
         else
            norm = (0d0, 0d0)
         end if

         if (abs(norm) <= 1d-99) then
            max_abs = 0d0
            do i = 1, size(eigenvector)
               if (abs(eigenvector(i)) > max_abs) then
                  max_abs = abs(eigenvector(i))
                  norm = eigenvector(i)
               end if
            end do
         end if

         if (abs(norm) > 1d-99) eigenvector = eigenvector/norm
      end subroutine normalize_star_LNA_eigenvector


      subroutine write_one_star_LNA_eigenfunction(s, map, mode, eigen_index, &
            sigma_re, sigma_im, eigenvector, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         integer, intent(in) :: mode, eigen_index
         real(dp), intent(in) :: sigma_re, sigma_im
         complex(dp), intent(in) :: eigenvector(:)
         integer, intent(out) :: ierr
         integer :: io, k, velocity_var
         character(len=512) :: filename
         character(len=16) :: mode_string
         complex(dp) :: lnd, lnR, v, lnT, L, w, Y_face, dLr, dLc, dLt, dL_div_L0

         ierr = 0
         velocity_var = velocity_var_for_star_LNA(map)
         write(mode_string,'(i0)') mode
         call star_LNA_output_filename( &
            s, '_eigenfunction_' // trim(mode_string) // '.data', filename)
         open(newunit=io, file=trim(filename), action='write', status='replace', iostat=ierr)
         if (ierr /= 0) return

         write(io,'(a)') '# star_LNA eigenfunction'
         write(io,'(a,1x,i0)') '# mode', mode
         write(io,'(a,1x,i0)') '# control_mode_index', mode - 1
         write(io,'(a,1x,i0)') '# nz', map%nz
         write(io,'(a,1x,i0)') '# model_nz', s% nz
         write(io,'(a,1x,1pe24.16)') '# star_LNA_T_inner', s% star_LNA_T_inner
         write(io,'(a,1x,l1)') '# selected_for_initial_velocity', &
            selected_for_star_LNA_initial_velocity(s, mode)
         if (s% star_LNA_solver == 'contour') then
            write(io,'(a)') '# eigen_index identifies the solver candidate in the mode summary'
         else
            write(io,'(a)') '# eigen_index refers to the reduced generalized eigenproblem'
         end if
         write(io,'(a,1x,i0)') '# eigen_index', eigen_index
         write(io,'(a,1x,a)') '# velocity_variable', &
            trim(var_name(velocity_var))
         write(io,'(a,1x,1pe24.16)') '# sigma_real', sigma_re
         write(io,'(a,1x,1pe24.16)') '# sigma_imag', sigma_im
         write(io,'(a,1x,a)') '# star_LNA_kick_normalization', trim(s% star_LNA_kick_normalization)
         write(io,'(a,1x,1pe24.16)') '# star_LNA_kick_vsurf_km_per_sec', &
            s% star_LNA_kick_vsurf_km_per_sec
         write(io,'(a,1x,i0)') '# star_LNA_kick_mode_1', s% star_LNA_kick_mode_1
         write(io,'(a,1x,1pe24.16)') '# star_LNA_kick_fraction_1', &
            s% star_LNA_kick_fraction_1
         write(io,'(a,1x,i0)') '# star_LNA_kick_mode_2', s% star_LNA_kick_mode_2
         write(io,'(a,1x,1pe24.16)') '# star_LNA_kick_fraction_2', &
            s% star_LNA_kick_fraction_2
         write(io,'(a,1x,i0)') '# star_LNA_kick_mode_3', s% star_LNA_kick_mode_3
         write(io,'(a,1x,1pe24.16)') '# star_LNA_kick_fraction_3', &
            s% star_LNA_kick_fraction_3
         write(io,'(a)') &
            '# normalized by surface delta_lnR; uses the largest component if abs(surface delta_lnR) <= 1d-99'
         write(io,'(a)') &
            '# k q m r re_lnd im_lnd re_lnR im_lnR re_v im_v ' // &
            're_lnT im_lnT re_L im_L re_w im_w re_Y_face im_Y_face ' // &
            're_dLr im_dLr re_dLc im_dLc re_dLt im_dLt ' // &
            'abs_dlnR phase_dlnR abs_dlnT phase_dlnT ' // &
            'abs_dL_div_L0 phase_dL_div_L0 abs_w phase_w'

         do k = 1, map%nz
            lnd = star_LNA_eigen_component(map, eigenvector, k, lna_var_lnd)
            lnR = star_LNA_eigen_component(map, eigenvector, k, lna_var_lnR)
            v = star_LNA_eigen_component(map, eigenvector, k, velocity_var)
            lnT = star_LNA_eigen_component(map, eigenvector, k, lna_var_lnT)
            L = star_LNA_eigen_component(map, eigenvector, k, lna_var_L)
            w = star_LNA_eigen_component(map, eigenvector, k, lna_var_w)
            Y_face = star_LNA_eigen_component(map, eigenvector, k, lna_var_Y)
            call star_LNA_luminosity_perturbations(s, map, k, eigenvector, dLr, dLc, dLt, ierr)
            if (ierr /= 0) then
               close(io)
               return
            end if
            dL_div_L0 = (0d0, 0d0)
            if (abs(s% L(1)) > 0d0) dL_div_L0 = L/s% L(1)
            write(io,'(i8,1x,31(1pe24.16,1x))') &
               k, s% q(k), s% m(k), s% r(k), &
               dble(lnd), aimag(lnd), dble(lnR), aimag(lnR), &
               dble(v), aimag(v), dble(lnT), aimag(lnT), &
               dble(L), aimag(L), dble(w), aimag(w), dble(Y_face), aimag(Y_face), &
               dble(dLr), aimag(dLr), dble(dLc), aimag(dLc), dble(dLt), aimag(dLt), &
               abs(lnR), phase_for_star_LNA(lnR), abs(lnT), phase_for_star_LNA(lnT), &
               abs(dL_div_L0), phase_for_star_LNA(dL_div_L0), abs(w), phase_for_star_LNA(w)
         end do

         close(io)
      end subroutine write_one_star_LNA_eigenfunction


      ! Diagnostic work output convention:
      !   d(1/rho) = -dlnrho/rho
      !   W_P = -pi*dm*Im(conjg(delta P)*delta(1/rho))
      !   W_L = -pi*dm*Im(conjg(delta lnT)*delta(dL/dm))/omega
      !
      ! RSP LINA writes work divided by modal kinetic energy.  star_LNA does the
      ! same here; the unnormalized eigenfunction is arbitrary, but the normalized
      ! work profile is comparable to RSP LINA_work*.data.
      subroutine write_one_star_LNA_work(s, map, mode, eigen_index, &
            sigma_re, sigma_im, eigenvector, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         integer, intent(in) :: mode, eigen_index
         real(dp), intent(in) :: sigma_re, sigma_im
         complex(dp), intent(in) :: eigenvector(:)
         integer, intent(out) :: ierr
         integer :: io, k
         real(dp) :: kinetic_energy, work_norm, pressure_factor, cs, cs_m1, &
            pressure_work, turb_pressure_work, eddy_visc_work, surface_pressure_work, riemann_work, &
            rad_lum_work, conv_lum_work, turb_lum_work, total_work, &
            c_pressure_work, c_turb_pressure_work, c_eddy_visc_work, &
            c_surface_pressure_work, c_riemann_work, &
            c_rad_lum_work, c_conv_lum_work, c_turb_lum_work, c_total_work
         character(len=512) :: filename
         character(len=16) :: mode_string
         complex(dp) :: dlnrho, dlnT, dspec_vol, dPeos, dPtrb, &
            dLr_00, dLc_00, dLt_00, dLr_p1, dLc_p1, dLt_p1, &
            dLr_dm, dLc_dm, dLt_dm

         ierr = 0
         write(mode_string,'(i0)') mode
         call star_LNA_output_filename(s, '_work_' // trim(mode_string) // '.data', filename)
         open(newunit=io, file=trim(filename), action='write', status='replace', iostat=ierr)
         if (ierr /= 0) return

         kinetic_energy = kinetic_energy_for_star_LNA_work(s, map, eigenvector)
         work_norm = kinetic_energy
         if (work_norm <= 0d0) work_norm = 1d0
         ! Project the pressure work onto the kinetic energy defined with |sigma*delta r|^2.
         pressure_factor = 1d0 + pow2(sigma_re/sigma_im)

         write(io,'(a)') '# star_LNA work terms'
         write(io,'(a,1x,i0)') '# mode', mode
         write(io,'(a,1x,i0)') '# control_mode_index', mode - 1
         write(io,'(a,1x,i0)') '# nz', map%nz
         write(io,'(a,1x,i0)') '# model_nz', s% nz
         write(io,'(a,1x,1pe24.16)') '# star_LNA_T_inner', s% star_LNA_T_inner
         write(io,'(a,1x,l1)') '# selected_for_initial_velocity', &
            selected_for_star_LNA_initial_velocity(s, mode)
         if (s% star_LNA_solver == 'contour') then
            write(io,'(a)') '# eigen_index identifies the solver candidate in the mode summary'
         else
            write(io,'(a)') '# eigen_index refers to the reduced generalized eigenproblem'
         end if
         write(io,'(a,1x,i0)') '# eigen_index', eigen_index
         write(io,'(a,1x,1pe24.16)') '# sigma_real', sigma_re
         write(io,'(a,1x,1pe24.16)') '# sigma_imag', sigma_im
         write(io,'(a,1x,a)') '# star_LNA_kick_normalization', trim(s% star_LNA_kick_normalization)
         write(io,'(a,1x,1pe24.16)') '# star_LNA_kick_vsurf_km_per_sec', &
            s% star_LNA_kick_vsurf_km_per_sec
         write(io,'(a,1x,i0)') '# star_LNA_kick_mode_1', s% star_LNA_kick_mode_1
         write(io,'(a,1x,1pe24.16)') '# star_LNA_kick_fraction_1', &
            s% star_LNA_kick_fraction_1
         write(io,'(a,1x,i0)') '# star_LNA_kick_mode_2', s% star_LNA_kick_mode_2
         write(io,'(a,1x,1pe24.16)') '# star_LNA_kick_fraction_2', &
            s% star_LNA_kick_fraction_2
         write(io,'(a,1x,i0)') '# star_LNA_kick_mode_3', s% star_LNA_kick_mode_3
         write(io,'(a,1x,1pe24.16)') '# star_LNA_kick_fraction_3', &
            s% star_LNA_kick_fraction_3
         write(io,'(a)') '# normalized with the same eigenvector as the eigenfunction file'
         write(io,'(a,1x,1pe24.16)') '# kinetic_energy', kinetic_energy
         write(io,'(a,1x,1pe24.16)') '# work_normalization', work_norm
         write(io,'(a)') '# work columns are divided by work_normalization'
         write(io,'(a)') &
            '# pressure_work and turb_pressure_work use the operator pressure closure'
         write(io,'(a,1x,1pe24.16)') '# pressure_factor', pressure_factor
         if (s% comoving_atmosphere_mass > 0d0) then
            write(io,'(a,1x,1pe24.16)') '# comoving_atmosphere_mass', s% comoving_atmosphere_mass
            write(io,'(a)') '# Kinetic energy includes the column. Surface work is due to escaping radiation.'
         end if
         write(io,'(a)') '# total_work = pressure_factor*(pressure_work + turb_pressure_work + ' // &
            'surface_pressure_work) + eddy_visc_work + riemann_work'
         write(io,'(a)') '# Luminosity diagnostics are excluded from mechanical work.'
         write(io,'(a)') '# Surface work is at k=1. Riemann work is at face k between cells k-1 and k.'
         write(io,'(a)') &
            '# k logT r_div_R pressure_work turb_pressure_work eddy_visc_work ' // &
            'rad_lum_work conv_lum_work turb_lum_work total_work ' // &
            'c_pressure_work c_turb_pressure_work c_eddy_visc_work ' // &
            'c_rad_lum_work c_conv_lum_work c_turb_lum_work c_total_work ' // &
            'surface_pressure_work riemann_work c_surface_pressure_work c_riemann_work'

         c_pressure_work = 0d0
         c_turb_pressure_work = 0d0
         c_eddy_visc_work = 0d0
         c_rad_lum_work = 0d0
         c_conv_lum_work = 0d0
         c_turb_lum_work = 0d0
         c_total_work = 0d0
         c_surface_pressure_work = 0d0
         c_riemann_work = 0d0
         cs_m1 = 0d0

         do k = 1, map%nz
            dlnrho = star_LNA_eigen_component(map, eigenvector, k, lna_var_lnd)
            dlnT = star_LNA_eigen_component(map, eigenvector, k, lna_var_lnT)
            dspec_vol = -dlnrho/s% rho(k)

            call star_LNA_pressure_perturbations(s, map, k, eigenvector, dPeos, dPtrb, cs, ierr)
            if (ierr /= 0) then
               close(io)
               return
            end if

            call star_LNA_luminosity_perturbations(s, map, k, eigenvector, &
               dLr_00, dLc_00, dLt_00, ierr)
            if (ierr /= 0) then
               close(io)
               return
            end if
            if (k < map%nz) then
               call star_LNA_luminosity_perturbations(s, map, k + 1, eigenvector, &
                  dLr_p1, dLc_p1, dLt_p1, ierr)
               if (ierr /= 0) then
                  close(io)
                  return
               end if
            else
               dLr_p1 = (0d0, 0d0)
               dLc_p1 = (0d0, 0d0)
               dLt_p1 = (0d0, 0d0)
            end if

            dLr_dm = (dLr_00 - dLr_p1)/s% dm(k)
            dLc_dm = (dLc_00 - dLc_p1)/s% dm(k)
            dLt_dm = (dLt_00 - dLt_p1)/s% dm(k)

            pressure_work = -pi*s% dm(k)*aimag(conjg(dPeos)*dspec_vol)
            turb_pressure_work = -pi*s% dm(k)*aimag(conjg(dPtrb)*dspec_vol)
            surface_pressure_work = 0d0
            riemann_work = 0d0
            if (k == 1) then
               surface_pressure_work = surface_pressure_work_for_star_LNA(s, map, eigenvector, ierr)
            else if (s% u_flag) then
               riemann_work = riemann_work_for_star_LNA( &
                  s, map, k, sigma_re, sigma_im, eigenvector, max(cs, cs_m1))
            else if (s% mlt_Pturb_factor > 0d0) then
               turb_pressure_work = turb_pressure_work + mlt_Pturb_work_for_star_LNA(s, map, k, eigenvector, ierr)
            end if
            if (ierr /= 0) then
               close(io)
               return
            end if
            cs_m1 = cs
            eddy_visc_work = eddy_viscous_work_for_star_LNA( &
               s, map, k, sigma_im, eigenvector, ierr)
            if (ierr /= 0) then
               close(io)
               return
            end if
            rad_lum_work = luminosity_work_for_star_LNA(s, k, sigma_im, dlnT, dLr_dm)
            conv_lum_work = luminosity_work_for_star_LNA(s, k, sigma_im, dlnT, dLc_dm)
            turb_lum_work = luminosity_work_for_star_LNA(s, k, sigma_im, dlnT, dLt_dm)
            pressure_work = pressure_work/work_norm
            turb_pressure_work = turb_pressure_work/work_norm
            eddy_visc_work = eddy_visc_work/work_norm
            rad_lum_work = rad_lum_work/work_norm
            conv_lum_work = conv_lum_work/work_norm
            turb_lum_work = turb_lum_work/work_norm
            surface_pressure_work = surface_pressure_work/work_norm
            riemann_work = riemann_work/work_norm
            total_work = pressure_factor*(pressure_work + turb_pressure_work + surface_pressure_work) + &
               eddy_visc_work + riemann_work

            c_pressure_work = c_pressure_work + pressure_work
            c_turb_pressure_work = c_turb_pressure_work + turb_pressure_work
            c_eddy_visc_work = c_eddy_visc_work + eddy_visc_work
            c_rad_lum_work = c_rad_lum_work + rad_lum_work
            c_conv_lum_work = c_conv_lum_work + conv_lum_work
            c_turb_lum_work = c_turb_lum_work + turb_lum_work
            c_surface_pressure_work = c_surface_pressure_work + surface_pressure_work
            c_riemann_work = c_riemann_work + riemann_work
            c_total_work = c_total_work + total_work

            write(io,'(i8,1x,20(1pe24.16,1x))') &
               k, s% lnT(k)/ln10, s% r(k)/s% r(1), &
               pressure_work, turb_pressure_work, eddy_visc_work, &
               rad_lum_work, conv_lum_work, turb_lum_work, total_work, &
               c_pressure_work, c_turb_pressure_work, c_eddy_visc_work, &
               c_rad_lum_work, c_conv_lum_work, c_turb_lum_work, c_total_work, &
               surface_pressure_work, riemann_work, c_surface_pressure_work, c_riemann_work
         end do

         close(io)
      end subroutine write_one_star_LNA_work


      real(dp) function kinetic_energy_for_star_LNA_work(s, map, eigenvector) &
            result(kinetic_energy)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         complex(dp), intent(in) :: eigenvector(:)
         integer :: k, velocity_var
         real(dp) :: dm_velocity
         complex(dp) :: dv

         kinetic_energy = 0d0
         velocity_var = velocity_var_for_star_LNA(map)
         do k = 1, map%nz
            ! An algebraic surface pressure row has no velocity inertia.
            if (k == 1 .and. .not. use_surface_momentum_row_for_star_LNA(s)) cycle
            dv = star_LNA_eigen_component(map, eigenvector, k, velocity_var)
            if (velocity_var == lna_var_u) then
               dm_velocity = s% dm(k)
               if (k == 1) dm_velocity = dm_velocity + s% comoving_atmosphere_mass
            else
               dm_velocity = star_LNA_dm_face(s, k)
            end if
            kinetic_energy = kinetic_energy + 0.5d0*dm_velocity*pow2(abs(dv))
         end do
      end function kinetic_energy_for_star_LNA_work


      subroutine star_LNA_pressure_perturbations(s, map, k, eigenvector, dPeos, dPtrb, cs, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         integer, intent(in) :: k
         complex(dp), intent(in) :: eigenvector(:)
         complex(dp), intent(out) :: dPeos, dPtrb
         real(dp), intent(out) :: cs
         integer, intent(out) :: ierr
         type(auto_diff_real_star_order1) :: Peos_ad, Ptrb_ad, conv_vel_ad

         call pressure_components_for_star_LNA(s, k, Peos_ad, Ptrb_ad, ierr)
         if (ierr /= 0) return
         cs = 0d0
         if (s% u_flag) then
            ! Match the pressure before the gravity reconstruction in do1_uface_and_Pface.
            if (map%Riemann_Pturb .and. k > 1) then
               conv_vel_ad = get_mlt_vc_start(s, k)
               if (tdc_lna_active(s)) call tdc_conv_vel_for_star_LNA(s, k, conv_vel_ad)
               Ptrb_ad = Ptrb_ad + s% mlt_Pturb_factor*pow2(conv_vel_ad)*get_rho_face(s, k)/3d0
            end if
            cs = sqrt(s% gamma1(k)*(Peos_ad%val + Ptrb_ad%val)/s% rho(k))
         end if

         call star_LNA_perturbation_from_ad(map, k, Peos_ad, eigenvector, dPeos, ierr)
         if (ierr /= 0) return
         call star_LNA_perturbation_from_ad(map, k, Ptrb_ad, eigenvector, dPtrb, ierr)
      end subroutine star_LNA_pressure_perturbations


      real(dp) function surface_pressure_work_for_star_LNA(s, map, eigenvector, ierr) result(work)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         complex(dp), intent(in) :: eigenvector(:)
         integer, intent(out) :: ierr
         type(auto_diff_real_star_order1) :: P_bc_ad, lnP_bc_ad, rhs_ad
         real(dp) :: area, dm
         complex(dp) :: dr, dP

         ierr = 0
         work = 0d0
         if (s% use_fixed_vsurf_outer_BC) return
         area = 4d0*pi*pow2(s% r(1))
         if (use_surface_momentum_row_for_star_LNA(s)) then
            call surface_P_bc_for_star_LNA(s, P_bc_ad, lnP_bc_ad, ierr)
         else
            ! The pressure constraint replaces the surface momentum equation.
            ! The force on this massless boundary balances the interior force.
            P_bc_ad = 0d0
            call surface_momentum_rhs_for_star_LNA(s, P_bc_ad, rhs_ad, ierr)
            if (ierr /= 0) return
            dm = star_LNA_dm_face(s, 1)
            if (s% u_flag) dm = s% dm(1)
            P_bc_ad = rhs_ad*dm/area
         end if
         if (ierr /= 0) return
         call star_LNA_perturbation_from_ad(map, 1, P_bc_ad, eigenvector, dP, ierr)
         if (ierr /= 0) return
         dr = s% r(1)*star_LNA_eigen_component(map, eigenvector, 1, lna_var_lnR)
         ! The exterior pressure acts inward.
         work = -pi*area*aimag(conjg(dr)*dP)
      end function surface_pressure_work_for_star_LNA


      real(dp) function mlt_Pturb_work_for_star_LNA(s, map, k, eigenvector, ierr) result(work)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         integer, intent(in) :: k
         complex(dp), intent(in) :: eigenvector(:)
         integer, intent(out) :: ierr
         type(auto_diff_real_star_order1) :: d_mlt_Pturb_ad
         complex(dp) :: dr, dP

         ! The face velocity equation uses the MLT pressure difference at this face.
         work = 0d0
         call d_mlt_Pturb_face_for_star_LNA(s, k, d_mlt_Pturb_ad)
         call star_LNA_perturbation_from_ad(map, k, d_mlt_Pturb_ad, eigenvector, dP, ierr)
         if (ierr /= 0) return
         dr = s% r(k)*star_LNA_eigen_component(map, eigenvector, k, lna_var_lnR)
         work = -pi*4d0*pi*pow2(s% r(k))*aimag(conjg(dr)*dP)
      end function mlt_Pturb_work_for_star_LNA


      real(dp) function riemann_work_for_star_LNA(s, map, k, sigma_re, sigma_im, eigenvector, cs) result(work)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         integer, intent(in) :: k
         real(dp), intent(in) :: sigma_re, sigma_im, cs
         complex(dp), intent(in) :: eigenvector(:)
         complex(dp) :: du, du_m1, du_face
         real(dp) :: area

         ! At a static HLLC interface the two wave speeds are +/-max(cs_L,cs_R).
         ! Subtract the face velocity from each cell velocity to isolate dissipation
         ! from the reversible pressure work. Count each interior face once.
         area = 4d0*pi*pow2(s% r(k))
         du = star_LNA_eigen_component(map, eigenvector, k, lna_var_u)
         du_m1 = star_LNA_eigen_component(map, eigenvector, k-1, lna_var_u)
         du_face = cmplx(sigma_re, sigma_im, kind=dp)*s% r(k)* &
            star_LNA_eigen_component(map, eigenvector, k, lna_var_lnR)
         work = -pi*area*cs/abs(sigma_im)*( &
            s% rho(k)*pow2(abs(du - du_face)) + s% rho(k-1)*pow2(abs(du_m1 - du_face)))
      end function riemann_work_for_star_LNA


      real(dp) function eddy_viscous_work_for_star_LNA( &
            s, map, k, sigma_im, eigenvector, ierr) result(eddy_work)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         integer, intent(in) :: k
         real(dp), intent(in) :: sigma_im
         complex(dp), intent(in) :: eigenvector(:)
         integer, intent(out) :: ierr
         integer :: velocity_var
         real(dp) :: cycle_factor
         complex(dp) :: velocity_00, velocity_p1, Uq_00, Uq_p1
         type(auto_diff_real_star_order1) :: Uq_ad

         ierr = 0
         eddy_work = 0d0
         if (.not. s% star_LNA_perturb_eddy_viscosity) return
         if (abs(sigma_im) <= 1d-99) return

         velocity_var = velocity_var_for_star_LNA(map)
         velocity_00 = star_LNA_eigen_component(map, eigenvector, k, velocity_var)
         if (s%u_flag) then
            call Uq_cell_for_star_LNA(s, k, Uq_ad, ierr)
         else
            call Uq_face_for_star_LNA(s, k, Uq_ad, ierr)
         end if
         if (ierr /= 0) return
         call star_LNA_perturbation_from_ad(map, k, Uq_ad, eigenvector, Uq_00, ierr)
         if (ierr /= 0) return

         cycle_factor = pi*s%dm(k)/abs(sigma_im)
         if (s%u_flag) then
            eddy_work = cycle_factor*real(conjg(velocity_00)*Uq_00)
         else
            velocity_p1 = (0d0, 0d0)
            Uq_p1 = (0d0, 0d0)
            if (k < map%nz) then
               velocity_p1 = star_LNA_eigen_component( &
                  map, eigenvector, k+1, velocity_var)
               call Uq_face_for_star_LNA(s, k+1, Uq_ad, ierr)
               if (ierr /= 0) return
               call star_LNA_perturbation_from_ad( &
                  map, k+1, Uq_ad, eigenvector, Uq_p1, ierr)
               if (ierr /= 0) return
            end if
            eddy_work = 0.5d0*cycle_factor*real( &
               conjg(velocity_00)*Uq_00 + conjg(velocity_p1)*Uq_p1)
         end if
      end function eddy_viscous_work_for_star_LNA


      logical function frozen_flux_lna_active(s) result(active)
         type(star_info), pointer :: s

         active = .not. s% RSP2_flag .and. frozen_flux_lna_selected(s)
      end function frozen_flux_lna_active


      logical function frozen_flux_lna_selected(s) result(selected)
         type(star_info), pointer :: s

         selected = trim(s% star_LNA_convection_treatment) == 'frozen_flux'
      end function frozen_flux_lna_selected

      real(dp) function luminosity_work_for_star_LNA(s, k, sigma_im, dlnT, dL_dm) &
            result(lum_work)
         type(star_info), pointer :: s
         integer, intent(in) :: k
         real(dp), intent(in) :: sigma_im
         complex(dp), intent(in) :: dlnT, dL_dm

         if (abs(sigma_im) <= 1d-99) then
            lum_work = 0d0
         else
            lum_work = -pi*s% dm(k)*aimag(conjg(dlnT)*dL_dm)/sigma_im
         end if
      end function luminosity_work_for_star_LNA


      subroutine star_LNA_luminosity_perturbations(s, map, k, eigenvector, &
            dLr, dLc, dLt, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         integer, intent(in) :: k
         complex(dp), intent(in) :: eigenvector(:)
         complex(dp), intent(out) :: dLr, dLc, dLt
         integer, intent(out) :: ierr
         type(auto_diff_real_star_order1) :: Lr_ad, Lc_ad, Lt_ad

         ierr = 0
         if (s% RSP2_flag) then
            call rsp2_luminosity_terms_for_star_LNA(s, k, Lr_ad, Lc_ad, Lt_ad)
         else
            Lc_ad = star_LNA_L_conv_ad(s, k)
            Lr_ad = wrap_L_00(s, k) - Lc_ad
            Lt_ad = 0d0
         end if

         call star_LNA_perturbation_from_ad(map, k, Lr_ad, eigenvector, dLr, ierr)
         if (ierr /= 0) return
         call star_LNA_perturbation_from_ad(map, k, Lc_ad, eigenvector, dLc, ierr)
         if (ierr /= 0) return
         call star_LNA_perturbation_from_ad(map, k, Lt_ad, eigenvector, dLt, ierr)
      end subroutine star_LNA_luminosity_perturbations


      subroutine star_LNA_perturbation_from_ad(map, k, ad, eigenvector, perturbation, ierr)
         type(star_LNA_var_map), intent(in) :: map
         integer, intent(in) :: k
         type(auto_diff_real_star_order1), intent(in) :: ad
         complex(dp), intent(in) :: eigenvector(:)
         complex(dp), intent(out) :: perturbation
         integer, intent(out) :: ierr
         integer :: iad, kk, var_id, col
         real(dp) :: coeff

         ierr = 0
         perturbation = (0d0, 0d0)
         do iad = 1, auto_diff_star_num_vars
            coeff = ad%d1Array(iad)
            if (coeff == 0d0) cycle
            call ad_index_to_star_LNA_var(map, k, iad, kk, var_id)
            if (var_id == 0) then
               ierr = -1
               return
            end if
            if (kk < 1 .or. kk > map%nz) cycle
            col = matrix_index(map, kk, var_id)
            if (col <= 0) then
               ierr = -1
               return
            end if
            perturbation = perturbation + coeff*eigenvector(col)
         end do
      end subroutine star_LNA_perturbation_from_ad


      complex(dp) function star_LNA_eigen_component(map, eigenvector, k, var_id) result(component)
         type(star_LNA_var_map), intent(in) :: map
         complex(dp), intent(in) :: eigenvector(:)
         integer, intent(in) :: k, var_id
         integer :: col

         component = (0d0, 0d0)
         col = matrix_index(map, k, var_id)
         if (col > 0) component = eigenvector(col)
      end function star_LNA_eigen_component


      subroutine finite_sigma_from_star_LNA_eigenvalue(alphar, alphai, beta, &
            sigma_re, sigma_im, ierr)
         real(dp), intent(in) :: alphar, alphai, beta
         real(dp), intent(out) :: sigma_re, sigma_im
         integer, intent(out) :: ierr

         ierr = 0
         sigma_re = 0d0
         sigma_im = 0d0
         if (abs(beta) <= 1d-99) then
            ierr = -1
            return
         end if
         sigma_re = alphar/beta
         sigma_im = alphai/beta
      end subroutine finite_sigma_from_star_LNA_eigenvalue


      real(dp) function rsp_logKE_per_cycle_for_star_LNA(sigma_re, sigma_im) &
            result(logKE_per_cycle)
         real(dp), intent(in) :: sigma_re, sigma_im

         if (abs(sigma_im) <= 1d-99) then
            logKE_per_cycle = 0d0
         else
            logKE_per_cycle = 4d0*pi*sigma_re/sigma_im
         end if
      end function rsp_logKE_per_cycle_for_star_LNA


      real(dp) function ke_fractional_growth_per_period_for_star_LNA(sigma_re, sigma_im) &
            result(growth_per_period)
         real(dp), intent(in) :: sigma_re, sigma_im
         real(dp) :: logKE_per_cycle

         logKE_per_cycle = rsp_logKE_per_cycle_for_star_LNA(sigma_re, sigma_im)
         growth_per_period = safe_expm1_for_star_LNA(logKE_per_cycle)
      end function ke_fractional_growth_per_period_for_star_LNA


      real(dp) function rsp_grekm_growth_per_period_for_star_LNA(sigma_re, sigma_im) &
            result(growth_per_period)
         real(dp), intent(in) :: sigma_re, sigma_im
         real(dp) :: logKE_per_cycle

         logKE_per_cycle = rsp_logKE_per_cycle_for_star_LNA(sigma_re, sigma_im)
         growth_per_period = 2d0*tanh(0.5d0*logKE_per_cycle)
      end function rsp_grekm_growth_per_period_for_star_LNA


      real(dp) function amp_fractional_growth_per_period_for_star_LNA(sigma_re, sigma_im) &
            result(growth_per_period)
         real(dp), intent(in) :: sigma_re, sigma_im
         real(dp) :: logKE_per_cycle

         logKE_per_cycle = rsp_logKE_per_cycle_for_star_LNA(sigma_re, sigma_im)
         growth_per_period = safe_expm1_for_star_LNA(0.5d0*logKE_per_cycle)
      end function amp_fractional_growth_per_period_for_star_LNA


      real(dp) function safe_expm1_for_star_LNA(x) result(expm1_value)
         real(dp), intent(in) :: x

         if (x > log(huge(1d0))) then
            expm1_value = huge(1d0)
         else if (x < log(tiny(1d0))) then
            expm1_value = -1d0
         else if (abs(x) < 1d-5) then
            expm1_value = x*(1d0 + x*(0.5d0 + x*(1d0/6d0 + x*(1d0/24d0))))
         else
            expm1_value = exp(x) - 1d0
         end if
      end function safe_expm1_for_star_LNA


      real(dp) function period_sec_for_star_LNA(sigma_im) result(period_sec)
         real(dp), intent(in) :: sigma_im

         if (abs(sigma_im) <= 1d-99) then
            period_sec = huge(1d0)
         else
            period_sec = 2d0*pi/abs(sigma_im)
         end if
      end function period_sec_for_star_LNA


      real(dp) function period_days_for_star_LNA(sigma_im) result(period_days)
         real(dp), intent(in) :: sigma_im

         period_days = period_sec_for_star_LNA(sigma_im)/86400d0
      end function period_days_for_star_LNA


      real(dp) function pulsation_constant_Q_days_for_star_LNA(s, period_days) result(Q_days)
         type(star_info), pointer :: s
         real(dp), intent(in) :: period_days
         real(dp) :: radius_ratio

         Q_days = 0d0
         if (s% m(1) <= 0d0 .or. s% r(1) <= 0d0) return

         radius_ratio = Rsun/s% r(1)
         Q_days = period_days*sqrt((s% m(1)/Msun)*pow2(radius_ratio)*radius_ratio)
      end function pulsation_constant_Q_days_for_star_LNA


      real(dp) function phase_for_star_LNA(z) result(phase)
         complex(dp), intent(in) :: z

         if (abs(z) <= 0d0) then
            phase = 0d0
         else
            phase = atan2(aimag(z), dble(z))
         end if
      end function phase_for_star_LNA


      real(dp) function frequency_uHz_for_star_LNA(sigma_im) result(frequency_uHz)
         real(dp), intent(in) :: sigma_im

         frequency_uHz = abs(sigma_im)/(2d0*pi)*1d6
      end function frequency_uHz_for_star_LNA

      ! Matrix and row audit diagnostics.
      subroutine write_star_LNA_matrix_summary(s, problem, ierr)
         type(star_info), pointer :: s
         type(star_LNA_problem), intent(in) :: problem
         integer, intent(out) :: ierr
         integer :: io
         real(dp) :: diag, min_row_norm, max_row_norm, min_col_norm, max_col_norm
         character(len=512) :: filename

         ierr = 0
         call star_LNA_output_filename(s, '_matrix_summary.data', filename)
         open(newunit=io, file=trim(filename), action='write', status='replace', iostat=ierr)
         if (ierr /= 0) return

         write(io,'(a)') '# star_LNA matrix summary'
         write(io,'(a,1x,i0)') 'nz', problem% map% nz
         write(io,'(a,1x,i0)') 'model_nz', s% nz
         write(io,'(a,1x,1pe24.16)') 'star_LNA_T_inner', s% star_LNA_T_inner
         write(io,'(a,1x,i0)') 'nvar_per_zone', problem% map% nvar_per_zone
         write(io,'(a,1x,i0)') 'nvar_total', problem% map% nvar_total
         write(io,'(a,1x,i0)') 'nnz_A', count(problem% mtx% A /= 0d0)
         write(io,'(a,1x,i0)') 'nnz_B', count(problem% mtx% B /= 0d0)
         call write_star_LNA_equation_counts(io, problem)
         call matrix_norm_range_for_star_LNA( &
            problem% mtx, min_row_norm, max_row_norm, min_col_norm, max_col_norm)
         write(io,'(a,1x,1pe24.16)') 'min_nonzero_raw_row_norm_AB', min_row_norm
         write(io,'(a,1x,1pe24.16)') 'max_raw_row_norm_AB', max_row_norm
         write(io,'(a,1x,1pe24.16)') 'min_nonzero_raw_col_norm_AB', min_col_norm
         write(io,'(a,1x,1pe24.16)') 'max_raw_col_norm_AB', max_col_norm
         write(io,'(a,1x,1pe24.16)') &
            'max_abs_v_div_csound', max_star_LNA_v_div_csound(s, problem% map)
         write(io,'(a,1x,1pe24.16)') &
            'max_abs_density_mass_resid', &
            max_abs_density_mass_resid_for_star_LNA(s, problem% map)
         call max_abs_momentum_row_resid_for_star_LNA(s, problem% map, diag, ierr)
         if (ierr /= 0) then
            close(io)
            return
         end if
         write(io,'(a,1x,1pe24.16)') 'max_abs_momentum_row_resid', diag
         call max_abs_energy_row_resid_for_star_LNA(s, problem% map, diag, ierr)
         if (ierr /= 0) then
            close(io)
            return
         end if
         write(io,'(a,1x,1pe24.16)') 'max_abs_energy_row_resid', diag
         call max_abs_luminosity_row_resid_for_star_LNA(s, problem% map, diag, ierr)
         if (ierr /= 0) then
            close(io)
            return
         end if
         write(io,'(a,1x,1pe24.16)') 'max_abs_luminosity_row_resid', diag
         call max_abs_rsp2_w_row_resid_for_star_LNA(s, problem% map, diag, ierr)
         if (ierr /= 0) then
            close(io)
            return
         end if
         write(io,'(a,1x,1pe24.16)') 'max_abs_rsp2_w_row_resid', diag
         call max_abs_tdc_w_row_resid_for_star_LNA(s, problem% map, diag, ierr)
         if (ierr /= 0) then
            close(io)
            return
         end if
         write(io,'(a,1x,1pe24.16)') 'max_abs_tdc_w_row_resid', diag
         call max_abs_rsp2_flux_row_resid_for_star_LNA(s, problem% map, diag, ierr)
         if (ierr /= 0) then
            close(io)
            return
         end if
         write(io,'(a,1x,1pe24.16)') 'max_abs_rsp2_flux_row_resid', diag
         if (s% star_LNA_solver == 'contour') then
            write(io,'(a)') '# contour uses the scaled full bands. Fallback uses the reduced matrices.'
         else
            write(io,'(a)') '# full matrices are scaled before algebraic elimination'
            write(io,'(a)') &
               '# reduced matrices are scaled by the dynamical timescale and by row and column norms before DGGEV'
         end if
         write(io,'(a)') '# eigenvalues still solve the original A*x = sigma*B*x problem'
         close(io)

         call write_star_LNA_row_structure(s, problem, ierr)
         if (ierr /= 0) return
         if (s% RSP2_flag) call write_star_LNA_rsp2_term_audit(s, problem% map, ierr)
         if (ierr /= 0) return
         if (tdc_lna_active(s)) call write_star_LNA_tdc_face_audit(s, problem% map, ierr)
      end subroutine write_star_LNA_matrix_summary


      subroutine write_star_LNA_equation_counts(io, problem)
         integer, intent(in) :: io
         type(star_LNA_problem), intent(in) :: problem
         integer :: eq_id, num_rows

         write(io,'(a)') '# equation row counts'
         do eq_id = 1, num_lna_equations
            num_rows = count(problem% eq_id == eq_id)
            if (num_rows == 0) cycle
            write(io,'(2a,1x,i0)') 'equation_count ', &
               trim(equation_name_for_star_LNA(eq_id)), num_rows
         end do
      end subroutine write_star_LNA_equation_counts


      subroutine write_star_LNA_row_structure(s, problem, ierr)
         type(star_info), pointer :: s
         type(star_LNA_problem), intent(in) :: problem
         integer, intent(out) :: ierr
         integer :: io, row, k, slot, nnz_A, nnz_B, dom_A_col, dom_B_col, &
            dom_A_k, dom_A_slot, dom_B_k, dom_B_slot
         real(dp) :: max_abs_A, max_abs_B
         character(len=512) :: filename

         ierr = 0
         call star_LNA_output_filename(s, '_row_structure.data', filename)
         open(newunit=io, file=trim(filename), action='write', status='replace', iostat=ierr)
         if (ierr /= 0) return

         write(io,'(a)') '# star_LNA row structure'
         write(io,'(a)') '# row and column indices start at one and refer to the full matrix'
         write(io,'(a)') &
            '# row zone row_var equation nnz_A nnz_B max_abs_A max_abs_B ' // &
            'dom_A_col dom_A_zone dom_A_var dom_B_col dom_B_zone dom_B_var'

         do row = 1, problem% mtx% n
            call matrix_index_to_zone_slot(problem% map, row, k, slot)
            call dominant_row_entry(problem% mtx% A(row, :), nnz_A, max_abs_A, dom_A_col)
            call dominant_row_entry(problem% mtx% B(row, :), nnz_B, max_abs_B, dom_B_col)
            call matrix_index_to_zone_slot(problem% map, dom_A_col, dom_A_k, dom_A_slot)
            call matrix_index_to_zone_slot(problem% map, dom_B_col, dom_B_k, dom_B_slot)
            write(io,'(2(i0,1x),2(a,1x),2(i0,1x),2(1pe24.16,1x),2(i0,1x,i0,1x,a,1x))') &
               row, k, trim(var_name_from_slot(problem% map, slot)), &
               trim(equation_name_for_star_LNA(problem% eq_id(row))), &
               nnz_A, nnz_B, max_abs_A, max_abs_B, &
               dom_A_col, dom_A_k, trim(var_name_from_slot(problem% map, dom_A_slot)), &
               dom_B_col, dom_B_k, trim(var_name_from_slot(problem% map, dom_B_slot))
         end do

         close(io)
      end subroutine write_star_LNA_row_structure


      subroutine write_star_LNA_rsp2_term_audit(s, map, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         integer, intent(out) :: ierr
         integer :: io, k
         character(len=512) :: filename
         type(auto_diff_real_star_order1) :: PII_ad, Lc_ad, Lt_ad, source_ad, &
            damping_ad, rad_damping_ad, Ptrb_div_etrb_ad, dwork_dm_ad, &
            dLt_dm_ad, rhs_ad, inertia_ad

         ierr = 0
         call star_LNA_output_filename(s, '_rsp2_term_audit.data', filename)
         open(newunit=io, file=trim(filename), action='write', status='replace', iostat=ierr)
         if (ierr /= 0) return

         write(io,'(a)') '# star_LNA RSP2 background term audit'
         write(io,'(a)') '# k=1 is the surface; PII is face centered at face k'
         write(io,'(a)') &
            '# k forced_non_turbulent PII_face L_conv L_turb source dissipation ' // &
            'radiative_damping Ptrb_div_etrb Ptrb_dVdt_div_dm dLt_div_dm rhs inertia'

         do k = 1, map%nz
            call rsp2_terms_for_star_LNA_audit(s, k, PII_ad, Lc_ad, Lt_ad, &
               source_ad, damping_ad, rad_damping_ad, Ptrb_div_etrb_ad, &
               dwork_dm_ad, dLt_dm_ad, rhs_ad, inertia_ad, ierr)
            if (ierr /= 0) then
               close(io)
               return
            end if
            write(io,'(i8,1x,l1,1x,11(1pe24.16,1x))') k, &
               rsp2_forces_non_turbulent_cell(s, k), PII_ad% val, Lc_ad% val, &
               Lt_ad% val, source_ad% val, damping_ad% val, rad_damping_ad% val, &
               Ptrb_div_etrb_ad% val, dwork_dm_ad% val, dLt_dm_ad% val, &
               rhs_ad% val, inertia_ad% val
         end do

         close(io)
      end subroutine write_star_LNA_rsp2_term_audit


      subroutine write_star_LNA_tdc_face_audit(s, map, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         integer, intent(out) :: ierr
         integer :: io, k
         character(len=512) :: filename
         type(auto_diff_real_star_order1) :: T_face_ad, rho_face_ad, &
            Peos_face_ad, energy_face_ad, Cp_face_ad, chiRho_face_ad, &
            chiT_face_ad, grada_face_ad, opacity_face_ad, scale_height_face_ad, &
            gradr_face_ad, luminosity_resid_ad, velocity_rhs_ad, &
            velocity_inertia_ad, L_rad_ad, L_conv_ad, stored_T_face_ad, &
            stored_rho_face_ad, stored_Peos_face_ad, stored_Cp_face_ad, &
            stored_opacity_face_ad, stored_scale_height_face_ad, &
            stored_grada_face_ad, stored_gradr_face_ad

         ierr = 0
         call star_LNA_output_filename(s, '_tdc_face_audit.data', filename)
         open(newunit=io, file=trim(filename), action='write', status='replace', iostat=ierr)
         if (ierr /= 0) return

         write(io,'(a)') '# star_LNA TDC face state audit'
         write(io,'(a)') '# k=1 is the surface; all thermodynamic quantities are at face k'
         write(io,'(a)') &
            '# k use_face_reconstruction zero_w active_T active_rho active_P active_Cp ' // &
            'active_kap active_Hp active_grada active_gradr stored_T stored_rho stored_P ' // &
            'stored_Cp stored_kap stored_Hp stored_grada stored_gradr mlt_vc gradT ' // &
            'background_Lconv closure_Lrad closure_Lconv luminosity_resid velocity_rhs inertia'

         do k = 1, map%nz
            call tdc_face_state_for_star_LNA(s, k, &
               T_face_ad, rho_face_ad, Peos_face_ad, energy_face_ad, Cp_face_ad, &
               chiRho_face_ad, chiT_face_ad, grada_face_ad, opacity_face_ad, &
               scale_height_face_ad, gradr_face_ad, ierr)
            if (ierr /= 0) then
               close(io)
               return
            end if
            stored_T_face_ad = get_T_face(s, k)
            stored_rho_face_ad = get_rho_face(s, k)
            stored_Peos_face_ad = get_Peos_face(s, k)
            stored_Cp_face_ad = get_Cp_face(s, k)
            stored_opacity_face_ad = get_kap_face(s, k)
            stored_scale_height_face_ad = get_scale_height_face(s, k)
            stored_grada_face_ad = get_grada_face(s, k)
            stored_gradr_face_ad = get_gradr_face(s, k)

            luminosity_resid_ad = 0d0
            velocity_rhs_ad = 0d0
            velocity_inertia_ad = 0d0
            L_rad_ad = 0d0
            L_conv_ad = 0d0
            if (k > 1) then
               call tdc_relation_for_star_LNA(s, k, luminosity_resid_ad, &
                  velocity_rhs_ad, velocity_inertia_ad, L_rad_ad, L_conv_ad, ierr)
               if (ierr /= 0) then
                  close(io)
                  return
               end if
            end if

            write(io,'(i8,1x,2(l1,1x),24(1pe24.16,1x))') k, &
               s% use_face_reconstruction, tdc_zero_w_for_star_LNA(s, k), &
               T_face_ad% val, rho_face_ad% val, Peos_face_ad% val, Cp_face_ad% val, &
               opacity_face_ad% val, scale_height_face_ad% val, grada_face_ad% val, &
               gradr_face_ad% val, stored_T_face_ad% val, stored_rho_face_ad% val, &
               stored_Peos_face_ad% val, stored_Cp_face_ad% val, stored_opacity_face_ad% val, &
               stored_scale_height_face_ad% val, stored_grada_face_ad% val, &
               stored_gradr_face_ad% val, s% mlt_vc(k), s% gradT(k), s% L_conv(k), &
               L_rad_ad% val, L_conv_ad% val, luminosity_resid_ad% val, &
               velocity_rhs_ad% val, velocity_inertia_ad% val
         end do

         close(io)
      end subroutine write_star_LNA_tdc_face_audit


      subroutine dominant_row_entry(row_values, nnz, max_abs_value, dominant_col)
         real(dp), intent(in) :: row_values(:)
         integer, intent(out) :: nnz, dominant_col
         real(dp), intent(out) :: max_abs_value
         integer :: j
         real(dp) :: abs_value

         nnz = 0
         dominant_col = 0
         max_abs_value = 0d0
         do j = 1, size(row_values)
            if (row_values(j) == 0d0) cycle
            nnz = nnz + 1
            abs_value = abs(row_values(j))
            if (abs_value > max_abs_value) then
               max_abs_value = abs_value
               dominant_col = j
            end if
         end do
      end subroutine dominant_row_entry


      subroutine matrix_index_to_zone_slot(map, idx, k, slot)
         type(star_LNA_var_map), intent(in) :: map
         integer, intent(in) :: idx
         integer, intent(out) :: k, slot

         if (idx < 1 .or. idx > map%nvar_total) then
            k = 0
            slot = 0
            return
         end if
         k = (idx - 1)/map%nvar_per_zone + 1
         slot = mod(idx - 1, map%nvar_per_zone) + 1
      end subroutine matrix_index_to_zone_slot


      function var_name_from_slot(map, slot) result(name)
         type(star_LNA_var_map), intent(in) :: map
         integer, intent(in) :: slot
         character(len=8) :: name

         if (slot < 1 .or. slot > map%nvar_per_zone) then
            name = 'none'
         else
            name = var_name(map%var_id(slot))
         end if
      end function var_name_from_slot


      subroutine matrix_norm_range_for_star_LNA( &
            mtx, min_row_norm, max_row_norm, min_col_norm, max_col_norm)
         type(star_LNA_matrix), intent(in) :: mtx
         real(dp), intent(out) :: min_row_norm, max_row_norm, min_col_norm, max_col_norm
         integer :: i, j
         real(dp) :: norm

         min_row_norm = huge(1d0)
         max_row_norm = 0d0
         do i = 1, mtx%n
            norm = max(maxval(abs(mtx%A(i, :))), maxval(abs(mtx%B(i, :))))
            if (norm > 0d0) min_row_norm = min(min_row_norm, norm)
            max_row_norm = max(max_row_norm, norm)
         end do
         if (min_row_norm == huge(1d0)) min_row_norm = 0d0

         min_col_norm = huge(1d0)
         max_col_norm = 0d0
         do j = 1, mtx%n
            norm = max(maxval(abs(mtx%A(:, j))), maxval(abs(mtx%B(:, j))))
            if (norm > 0d0) min_col_norm = min(min_col_norm, norm)
            max_col_norm = max(max_col_norm, norm)
         end do
         if (min_col_norm == huge(1d0)) min_col_norm = 0d0
      end subroutine matrix_norm_range_for_star_LNA


      real(dp) function max_abs_density_mass_resid_for_star_LNA(s, map) result(max_resid)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         integer :: k, ierr
         real(dp) :: ratio
         type(auto_diff_real_star_order1) :: cell_volume_ad

         max_resid = 0d0
         do k = 1, map%nz
            call cell_volume_for_star_LNA(s, k, cell_volume_ad, ierr)
            if (ierr /= 0 .or. cell_volume_ad%val <= 0d0 .or. s% dm(k) <= 0d0) then
               max_resid = huge(1d0)
               return
            end if
            ratio = s% rho(k)*cell_volume_ad%val/s% dm(k)
            if (ratio <= 0d0) then
               max_resid = huge(1d0)
               return
            end if
            max_resid = max(max_resid, abs(log(ratio)))
         end do
      end function max_abs_density_mass_resid_for_star_LNA


      subroutine max_abs_momentum_row_resid_for_star_LNA(s, map, max_resid, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         real(dp), intent(out) :: max_resid
         integer, intent(out) :: ierr
         integer :: k
         type(auto_diff_real_star_order1) :: resid_ad, P_bc_ad, lnP_bc_ad

         ierr = 0
         max_resid = 0d0
         do k = 1, map%nz
            if (k == 1) then
               if (s% use_fixed_vsurf_outer_BC) then
                  if (s% u_flag) then
                     resid_ad = s% u(1)
                  else
                     resid_ad = s% v(1)
                  end if
               else
                  call surface_P_bc_for_star_LNA(s, P_bc_ad, lnP_bc_ad, ierr)
                  if (ierr /= 0) return
                  if (use_surface_momentum_row_for_star_LNA(s)) then
                     call surface_momentum_rhs_for_star_LNA(s, P_bc_ad, resid_ad, ierr)
                     if (ierr /= 0) return
                  else
                     resid_ad = lnP_bc_ad - wrap_lnPeos_00(s, 1)
                  end if
               end if
            else
               call momentum_rhs_for_star_LNA(s, k, resid_ad, ierr)
               if (ierr /= 0) return
            end if
            max_resid = max(max_resid, abs(resid_ad%val))
         end do
      end subroutine max_abs_momentum_row_resid_for_star_LNA


      subroutine max_abs_energy_row_resid_for_star_LNA(s, map, max_resid, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         real(dp), intent(out) :: max_resid
         integer, intent(out) :: ierr
         integer :: k
         type(auto_diff_real_star_order1) :: resid_ad

         ierr = 0
         max_resid = 0d0
         do k = 1, map%nz
            call energy_rhs_for_star_LNA(s, k, resid_ad, ierr)
            if (ierr /= 0) return
            max_resid = max(max_resid, abs(resid_ad%val))
         end do
      end subroutine max_abs_energy_row_resid_for_star_LNA


      subroutine max_abs_luminosity_row_resid_for_star_LNA(s, map, max_resid, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         real(dp), intent(out) :: max_resid
         integer, intent(out) :: ierr
         integer :: k
         type(auto_diff_real_star_order1) :: resid_ad

         ierr = 0
         max_resid = 0d0
         do k = 1, map%nz
            if (use_rsp_lsurf_row_for_star_LNA(s, k)) then
               call rsp_lsurf_resid_for_star_LNA(s, map%nz, resid_ad)
            else if (tdc_lna_active(s) .and. k > 1) then
               call tdc_luminosity_resid_for_star_LNA(s, k, resid_ad, ierr)
               if (ierr /= 0) return
               resid_ad = resid_ad/max(1d0, maxval(abs(s% L(1:map%nz))))
            else if (frozen_flux_lna_active(s) .and. k > 1) then
               call frozen_flux_luminosity_resid_for_star_LNA(s, k, resid_ad, ierr)
               if (ierr /= 0) return
               resid_ad = resid_ad/max(1d0, maxval(abs(s% L(1:map%nz))))
            else if (k == 1) then
               call surface_temperature_resid_for_star_LNA(s, resid_ad, ierr)
               if (ierr /= 0) return
            else
               call temperature_gradient_resid_for_star_LNA(s, k, resid_ad, ierr)
               if (ierr /= 0) return
            end if
            max_resid = max(max_resid, abs(resid_ad%val))
         end do
      end subroutine max_abs_luminosity_row_resid_for_star_LNA


      subroutine max_abs_rsp2_w_row_resid_for_star_LNA(s, map, max_resid, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         real(dp), intent(out) :: max_resid
         integer, intent(out) :: ierr
         integer :: k
         type(auto_diff_real_star_order1) :: resid_ad

         ierr = 0
         max_resid = 0d0
         if (.not. s% RSP2_flag) return
         do k = 1, map%nz
            if (rsp2_forces_non_turbulent_cell(s, k)) then
               resid_ad = s% w(k)/max(1d0, s% csound(k))
            else
               call rsp2_turbulent_energy_rhs_for_star_LNA(s, k, resid_ad, ierr)
               if (ierr /= 0) return
            end if
            max_resid = max(max_resid, abs(resid_ad%val))
         end do
      end subroutine max_abs_rsp2_w_row_resid_for_star_LNA


      subroutine max_abs_tdc_w_row_resid_for_star_LNA(s, map, max_resid, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         real(dp), intent(out) :: max_resid
         integer, intent(out) :: ierr
         integer :: k
         type(auto_diff_real_star_order1) :: luminosity_resid_ad, resid_ad, &
            inertia_ad, L_rad_ad, L_conv_ad

         ierr = 0
         max_resid = 0d0
         if (.not. tdc_lna_active(s)) return
         do k = 1, map%nz
            if (tdc_zero_w_for_star_LNA(s, k)) then
               resid_ad = s% mlt_vc(k)/sqrt_2_div_3
            else
               call tdc_relation_for_star_LNA(s, k, luminosity_resid_ad, resid_ad, &
                  inertia_ad, L_rad_ad, L_conv_ad, ierr)
               if (ierr /= 0) return
            end if
            max_resid = max(max_resid, abs(resid_ad%val))
         end do
      end subroutine max_abs_tdc_w_row_resid_for_star_LNA


      subroutine max_abs_rsp2_flux_row_resid_for_star_LNA(s, map, max_resid, ierr)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         real(dp), intent(out) :: max_resid
         integer, intent(out) :: ierr
         integer :: k
         type(auto_diff_real_star_order1) :: resid_ad

         ierr = 0
         max_resid = 0d0
         if (.not. s% RSP2_flag) return
         do k = 1, map%nz
            resid_ad = rsp2_flux_residual(s, k, star_LNA_perturb_convective_luminosity(s))
            max_resid = max(max_resid, abs(resid_ad%val))
         end do
      end subroutine max_abs_rsp2_flux_row_resid_for_star_LNA

      ! Small indexing, reporting, and public helper utilities.
      subroutine star_LNA_output_filename(s, suffix, filename)
         type(star_info), pointer :: s
         character(len=*), intent(in) :: suffix
         character(len=*), intent(out) :: filename
         character(len=512) :: output_directory
         character(len=512) :: file_prefix

         call ensure_star_LNA_output_directory(s, output_directory)
         call resolve_star_LNA_output_file_prefix(s, file_prefix)
         if (trim(output_directory) == '/') then
            filename = '/' // trim(file_prefix) // trim(suffix)
         else
            filename = trim(output_directory) // '/' // trim(file_prefix) // trim(suffix)
         end if
      end subroutine star_LNA_output_filename


      subroutine ensure_star_LNA_output_directory(s, output_directory)
         type(star_info), pointer :: s
         character(len=*), intent(out) :: output_directory

         call resolve_star_LNA_output_directory(s, output_directory)
         if (.not. folder_exists(trim(output_directory))) call mkdir(trim(output_directory))
      end subroutine ensure_star_LNA_output_directory


      subroutine resolve_star_LNA_output_directory(s, output_directory)
         type(star_info), pointer :: s
         character(len=*), intent(out) :: output_directory

         if (len_trim(s% star_LNA_output_directory) > 0) then
            output_directory = trim(s% star_LNA_output_directory)
         else if (len_trim(s% log_directory) > 0) then
            output_directory = trim(s% log_directory)
         else
            output_directory = 'LOGS'
         end if
         call normalize_star_LNA_output_directory(output_directory)
      end subroutine resolve_star_LNA_output_directory


      subroutine resolve_star_LNA_output_file_prefix(s, file_prefix)
         type(star_info), pointer :: s
         character(len=*), intent(out) :: file_prefix

         if (len_trim(s% star_LNA_output_file_prefix) > 0) then
            file_prefix = trim(s% star_LNA_output_file_prefix)
         else
            file_prefix = 'star_LNA'
         end if
         call normalize_star_LNA_output_file_prefix(file_prefix)
         if (len_trim(file_prefix) == 0) file_prefix = 'star_LNA'
      end subroutine resolve_star_LNA_output_file_prefix


      subroutine normalize_star_LNA_output_directory(output_directory)
         character(len=*), intent(inout) :: output_directory
         integer :: n

         output_directory = adjustl(output_directory)
         n = len_trim(output_directory)
         do while (n > 1)
            if (output_directory(n:n) /= '/' .and. &
                  output_directory(n:n) /= star_LNA_backslash) exit
            output_directory(n:n) = ' '
            n = len_trim(output_directory)
         end do
         if (len_trim(output_directory) == 0) output_directory = 'LOGS'
      end subroutine normalize_star_LNA_output_directory


      subroutine normalize_star_LNA_output_file_prefix(file_prefix)
         character(len=*), intent(inout) :: file_prefix
         integer :: i, n

         file_prefix = adjustl(file_prefix)
         n = len_trim(file_prefix)
         do while (n > 0)
            if (file_prefix(1:1) /= '/' .and. file_prefix(1:1) /= star_LNA_backslash) exit
            if (n == 1) then
               file_prefix = ''
            else
               file_prefix = file_prefix(2:n)
            end if
            n = len_trim(file_prefix)
         end do
         do while (n > 0)
            if (file_prefix(n:n) /= '/' .and. file_prefix(n:n) /= star_LNA_backslash) exit
            file_prefix(n:n) = ' '
            n = len_trim(file_prefix)
         end do
         do i = 1, n
            if (file_prefix(i:i) == '/' .or. file_prefix(i:i) == star_LNA_backslash) &
               file_prefix(i:i) = '_'
         end do
      end subroutine normalize_star_LNA_output_file_prefix


      integer function matrix_index(map, k, var_id) result(idx)
         type(star_LNA_var_map), intent(in) :: map
         integer, intent(in) :: k, var_id
         integer :: slot

         idx = 0
         if (k < 1 .or. k > map%nz) return
         slot = var_slot(map, var_id)
         if (slot <= 0) return
         idx = (k - 1)*map%nvar_per_zone + slot
      end function matrix_index


      integer function var_slot(map, var_id) result(slot)
         type(star_LNA_var_map), intent(in) :: map
         integer, intent(in) :: var_id
         integer :: i

         slot = 0
         do i = 1, map%nvar_per_zone
            if (map%var_id(i) == var_id) then
               slot = i
               return
            end if
         end do
      end function var_slot


      integer function velocity_var_for_star_LNA(map) result(var_id)
         type(star_LNA_var_map), intent(in) :: map

         if (var_slot(map, lna_var_u) > 0) then
            var_id = lna_var_u
         else
            var_id = lna_var_v
         end if
      end function velocity_var_for_star_LNA


      logical function force_zero_velocity_for_star_LNA(s, k) result(force_zero_v)
         type(star_info), pointer :: s
         integer, intent(in) :: k

         ! The fixed surface momentum row already imposes zero velocity perturbation.
         force_zero_v = .false.
         if (k == 1 .and. s% use_fixed_vsurf_outer_BC) return
         force_zero_v = (s% q(k) > s% velocity_q_upper_bound) .or. &
            (s% tau(k) < s% velocity_tau_lower_bound) .or. &
            (s% lnT_start(k)/ln10 < s% velocity_logT_lower_bound .and. &
               s% dt < secyer*s% max_dt_yrs_for_velocity_logT_lower_bound)
      end function force_zero_velocity_for_star_LNA


      real(dp) function max_star_LNA_v_div_csound(s, map) result(max_v_div_csound)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map

         if (s% u_flag) then
            max_v_div_csound = maxval( &
               abs(s% u(1:map%nz))/max(1d-99, abs(s% csound(1:map%nz))))
         else
            max_v_div_csound = maxval( &
               abs(s% v(1:map%nz))/max(1d-99, abs(s% csound_face(1:map%nz))))
         end if
      end function max_star_LNA_v_div_csound


      subroutine report_star_LNA_setup(s, map)
         type(star_info), pointer :: s
         type(star_LNA_var_map), intent(in) :: map
         integer :: iv
         character(len=512) :: output_directory
         character(len=512) :: file_prefix

         write(*,'(a,i0,a,i0)') 'star_LNA: active zones = ', map%nz, ' of ', s% nz
         if (s% star_LNA_T_inner > 0d0) then
            write(*,'(a,1pe12.4,a)') &
               'star_LNA: inner temperature limit = ', s% star_LNA_T_inner, ' K'
            if (map%nz < s% nz) then
               write(*,'(a,i0,a,2(1pe12.4,1x),a)') &
                  'star_LNA: inner boundary after k = ', map%nz, &
                  ', bracketing temperatures = ', s% T(map%nz), s% T(map%nz + 1), 'K'
            else
               write(*,'(a)') 'star_LNA: inner temperature limit includes the complete model.'
            end if
         end if
         write(*,'(a,i0)') 'star_LNA: variables per zone = ', map%nvar_per_zone
         write(*,'(a,i0)') 'star_LNA: total perturbation variables = ', map%nvar_total
         write(*,'(a,i0)') 'star_LNA: requested modes = ', s% star_LNA_num_modes
         write(*,'(a,1pe12.4,a)') 'star_LNA: min selected frequency = ', &
            s% star_LNA_min_mode_frequency_uHz, ' microHz'
         write(*,'(a,1pe12.4)') 'star_LNA: first selected mode min logKE_per_cycle = ', &
            s% star_LNA_min_first_mode_eta
         write(*,'(a,1pe12.4)') 'star_LNA: later selected modes min logKE_per_cycle = ', &
            s% star_LNA_min_mode_eta
         if (s% star_LNA_max_abs_mode_eta > 0d0) then
            write(*,'(a,1pe12.4)') 'star_LNA: selected mode max abs logKE_per_cycle = ', &
               s% star_LNA_max_abs_mode_eta
         else
            write(*,'(a)') 'star_LNA: selected mode max abs logKE_per_cycle filter disabled'
         end if
         write(*,'(a,1pe12.4)') 'star_LNA: max eigenvector residual = ', &
            s% star_LNA_max_eigenvector_residual
         if (s% star_LNA_solver == 'contour') then
            write(*,'(a,1pe12.4,a)') 'star_LNA: max contour frequency = ', &
               star_LNA_contour_ceiling(s), ' microHz'
         else
            write(*,'(a,i0,a)') 'star_LNA: eigenpair refinement uses up to ', &
               star_LNA_max_refinement_iterations, ' iterations.'
            write(*,'(a)') 'star_LNA: poorly resolved eigenvectors are first refined at fixed frequency.'
         end if
         call resolve_star_LNA_output_directory(s, output_directory)
         call resolve_star_LNA_output_file_prefix(s, file_prefix)
         write(*,'(a,a)') 'star_LNA: output directory = ', trim(output_directory)
         write(*,'(a,a)') 'star_LNA: output file prefix = ', trim(file_prefix)
         write(*,'(a,a)') 'star_LNA: convection treatment = ', &
            trim(s% star_LNA_convection_treatment)
         write(*,'(a)', advance='no') 'star_LNA: variable set = '
         do iv = 1, map%nvar_per_zone
            if (iv > 1) write(*,'(a)', advance='no') ', '
            write(*,'(a)', advance='no') trim(var_name(map%var_id(iv)))
         end do
         write(*,*)

         if (s% RSP2_flag) then
            write(*,'(a)') 'star_LNA: RSP2 perturbations selected for Lr, Lc, Lt, w, and Y_face.'
         else if (tdc_lna_active(s)) then
            write(*,'(a)') &
               'star_LNA: TDC perturbations selected for Lr, Lc, and internal w.'
         else if (frozen_flux_lna_active(s)) then
            write(*,'(a)') &
               'star_LNA: frozen_flux selected; perturbing Lrad with delta Lconv = 0.'
         else if (s% MLT_option == 'TDC' .and. s% star_LNA_include_tdc) then
            write(*,'(a)') 'star_LNA: TDC perturbations frozen by star_LNA_convection_treatment.'
         else if (s% MLT_option == 'TDC') then
            write(*,'(a)') 'star_LNA: TDC perturbations disabled by star_LNA_include_tdc.'
         else if (trim(s% star_LNA_convection_treatment) == 'mlt_static') then
            write(*,'(a)') &
               'star_LNA: static MLT temperature gradient rows; no convective velocity variable.'
         else
            write(*,'(a)') 'star_LNA: no dynamic convection variable selected.'
         end if
         if (s% u_flag) then
            write(*,'(a)') &
               'star_LNA: using cell velocity u and the Riemann face reconstruction.'
         else if (.not. s% v_flag) then
            write(*,'(a)') &
               'star_LNA: hydro v_flag is inactive; LNA uses its own face velocity perturbation.'
         end if
         if (s% use_TDC_enthalpy_flux_limiter .and. tdc_lna_active(s)) &
            write(*,'(a)') &
               'star_LNA: TDC enthalpy flux limiter is active; LNA ignores it.'
         if (.not. s% RSP2_flag .and. s% MLT_option == 'TDC' .and. &
               s% star_LNA_include_tdc .and. &
               s% star_LNA_perturb_eddy_viscosity .and. s% TDC_alpha_M > 0d0 .and. &
               s% TDC_alpha_M_use_explicit_mlt_vc_in_momentum_equation) &
            write(*,'(a)') &
               'star_LNA: using current mlt_vc; the nonlinear explicit alpha_M split is not part of the LNA.'
         if (s% using_velocity_time_centering) &
            write(*,'(a)') &
               'star_LNA: hydro velocity time centering is active; LNA uses continuous equations without time centering.'
         if (s% use_Pvsc_art_visc) &
            write(*,'(a)') &
               'star_LNA: hydro artificial viscosity pressure is active; LNA ignores it like RSP LINA.'
      end subroutine report_star_LNA_setup


      function var_name(var_id) result(name)
         integer, intent(in) :: var_id
         character(len=8) :: name

         select case (var_id)
         case (lna_var_lnd)
            name = 'lnd'
         case (lna_var_lnR)
            name = 'lnR'
         case (lna_var_v)
            name = 'v'
         case (lna_var_u)
            name = 'u'
         case (lna_var_lnT)
            name = 'lnT'
         case (lna_var_L)
            name = 'L'
         case (lna_var_w)
            name = 'w'
         case (lna_var_Y)
            name = 'Y_face'
         case default
            name = 'unknown'
         end select
      end function var_name


      function equation_name_for_star_LNA(eq_id) result(name)
         integer, intent(in) :: eq_id
         character(len=32) :: name

         select case (eq_id)
         case (lna_eq_density)
            name = 'density'
         case (lna_eq_radius)
            name = 'radius'
         case (lna_eq_zero_velocity)
            name = 'zero_velocity'
         case (lna_eq_momentum)
            name = 'momentum'
         case (lna_eq_surface_momentum)
            name = 'surface_momentum'
         case (lna_eq_surface_pressure)
            name = 'surface_pressure'
         case (lna_eq_surface_fixed_velocity)
            name = 'surface_fixed_velocity'
         case (lna_eq_energy)
            name = 'energy'
         case (lna_eq_luminosity_rsp_surface)
            name = 'luminosity_rsp_surface'
         case (lna_eq_luminosity_tdc)
            name = 'luminosity_tdc'
         case (lna_eq_luminosity_frozen_flux)
            name = 'luminosity_frozen_flux'
         case (lna_eq_surface_temperature)
            name = 'surface_temperature'
         case (lna_eq_temperature_gradient)
            name = 'temperature_gradient'
         case (lna_eq_rsp2_turbulent_energy)
            name = 'rsp2_turbulent_energy'
         case (lna_eq_rsp2_zero_w)
            name = 'rsp2_zero_w'
         case (lna_eq_rsp2_flux)
            name = 'rsp2_flux'
         case (lna_eq_tdc_velocity)
            name = 'tdc_velocity'
         case (lna_eq_tdc_zero_w)
            name = 'tdc_zero_w'
         case (lna_eq_mlt_static_temperature_gradient)
            name = 'mlt_static_temperature_gradient'
         case default
            name = 'unknown'
         end select
      end function equation_name_for_star_LNA


      subroutine free_star_LNA_problem(problem)
         type(star_LNA_problem), intent(inout) :: problem

         if (allocated(problem% eq_id)) deallocate(problem% eq_id)
         call free_star_LNA_matrix(problem% mtx)
         call free_star_LNA_var_map(problem% map)
      end subroutine free_star_LNA_problem


      subroutine free_star_LNA_var_map(map)
         type(star_LNA_var_map), intent(inout) :: map
         if (allocated(map%var_id)) deallocate(map%var_id)
         map%nz = 0
         map%nvar_per_zone = 0
         map%nvar_total = 0
         map%Riemann_Pturb = .false.
      end subroutine free_star_LNA_var_map


      subroutine free_star_LNA_matrix(mtx)
         type(star_LNA_matrix), intent(inout) :: mtx
         if (allocated(mtx%A)) deallocate(mtx%A)
         if (allocated(mtx%B)) deallocate(mtx%B)
         mtx%n = 0
      end subroutine free_star_LNA_matrix


      function star_LNA_L_conv_ad(s, k) result(L_conv_ad)
         type(star_info), pointer :: s
         integer, intent(in) :: k
         type(auto_diff_real_star_order1) :: L_conv_ad

         L_conv_ad = star_LNA_L_conv_closure_ad(s, k)
      end function star_LNA_L_conv_ad


      end module star_lna_support
