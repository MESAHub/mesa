! ***********************************************************************
!
!   Copyright (C) 2013-2019  The MESA Team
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


      module star_solver

      use star_private_def
      use const_def, only: dp, i8
      use num_def
      use mtx_def
      use mtx_lib, only: block_multiply_xa
      use utils_lib, only: is_bad
      use solver_support
      use star_partitioned_lu, only: partitioned_lu_solve

      implicit none

      private
      public :: solver

      contains

      subroutine solver( &
            s, nvar, skip_global_corr_coeff_limit, &
            gold_tolerances_level, tol_max_correction, tol_correction_norm, &
            convergence_failure, ierr)
         use alloc, only: non_crit_get_quad_array, non_crit_return_quad_array
         use utils_lib, only: realloc_if_needed_1, quad_realloc_if_needed_1, fill_with_NaNs

         type (star_info), pointer :: s
         ! the primary variables
         integer, intent(in) :: nvar  ! number of variables per zone
         logical, intent(in) :: skip_global_corr_coeff_limit

         ! convergence criteria
         integer, intent(in) :: gold_tolerances_level  ! 0, 1, or 2
         real(dp), intent(in) :: tol_max_correction, tol_correction_norm
            ! a trial solution is considered to have converged if
            ! max_correction <= tol_max_correction and
            !
            ! either
            !          (correction_norm <= tol_correction_norm)
            !    .and. (residual_norm <= tol_residual_norm)
            ! or
            !          (correction_norm*residual_norm <= tol_corr_resid_product)
            !    .and. (abs(slope) <= tol_abs_slope_min)
            !
            ! where "slope" is slope of the line for line search in the solver,
            ! and is analogous to the slope of df/ddx in a 1D solver root finder.

         ! output
         logical, intent(out) :: convergence_failure
         integer, intent(out) :: ierr  ! 0 means okay.

         integer :: ldAF, neqns

         include 'formats'

         ierr = 0
         select case (s% hydro_matrix_solver)
         case ('bcyclic', 'banded', 'spike')
         case default
            write(*, '(a,a)') 'bad value for hydro_matrix_solver: ', trim(s% hydro_matrix_solver)
            convergence_failure = .true.
            ierr = -1
            return
         end select
         if (s% check_hydro_matrix_residual) then
            if (is_bad(s% check_hydro_matrix_residual_tolerance) .or. s% check_hydro_matrix_residual_tolerance <= 0d0) then
               write(*, '(a)') 'check_hydro_matrix_residual_tolerance must be finite and positive'
               convergence_failure = .true.
               ierr = -1
               return
            end if
         end if

         neqns = nvar*s% nz
         ldAF = 3*nvar

         call realloc_if_needed_1(s% AF1,ldAF*neqns,(ldAF+2)*200,ierr)
         if (ierr /= 0) return

         if (s% fill_arrays_with_NaNs) call fill_with_NaNs(s% AF1)

         call do_solver( &
            s, nvar, s% AF1, ldAF, neqns, skip_global_corr_coeff_limit, &
            gold_tolerances_level, tol_max_correction, tol_correction_norm, &
            convergence_failure, ierr)

      end subroutine solver


      subroutine do_solver( &
            s, nvar, AF1, ldAF, neq, skip_global_corr_coeff_limit, &
            gold_tolerances_level, tol_max_correction, tol_correction_norm, &
            convergence_failure, ierr)

         type (star_info), pointer :: s

         integer, intent(in) :: nvar, ldAF, neq
         logical, intent(in) :: skip_global_corr_coeff_limit

         real(dp), pointer, dimension(:) :: AF1  ! =(ldAF, neq)

         ! controls
         integer, intent(in) :: gold_tolerances_level
         real(dp), intent(in) :: tol_max_correction, tol_correction_norm

         ! output
         logical, intent(out) :: convergence_failure
         integer, intent(out) :: ierr

         ! info saved in work arrays

         real(dp), dimension(:,:), pointer :: dxsave=>null(), ddxsave=>null(), B=>null(), grad_f=>null(), soln=>null()
         real(dp), dimension(:), pointer :: dxsave1=>null(), ddxsave1=>null(), B1=>null(), grad_f1=>null(), &
            row_scale_factors1=>null(), col_scale_factors1=>null(), soln1=>null(), &
            save_ublk1=>null(), save_dblk1=>null(), save_lblk1=>null(), band1=>null()
         real(dp), dimension(:,:), pointer :: rhs=>null()
         integer, dimension(:), pointer :: ipiv1=>null()
         real(dp), dimension(:,:), pointer :: ddx=>null(), xder=>null()

         integer, dimension(:), pointer :: ipiv_blk1=>null()
         character (len=s%nz) :: equed1

         real(dp), dimension(:), pointer :: lblk1=>null(), dblk1=>null(), ublk1=>null()
         real(dp), dimension(:), pointer :: lblkF1=>null(), dblkF1=>null(), ublkF1=>null()

         ! locals
         real(dp)  ::  &
            coeff, f, slope, residual_norm, max_residual, &
            corr_norm_min, resid_norm_min, correction_factor, temp_correction_factor, &
            correction_norm, max_correction, &
            tol_residual_norm, tol_max_residual, &
            tol_residual_norm2, tol_max_residual2, &
            tol_residual_norm3, tol_max_residual3, &
            tol_abs_slope_min, tol_corr_resid_product, &
            min_corr_coeff, max_corr_min, max_resid_min, max_abs_correction
         integer :: nz, iter, max_tries, tiny_corr_cnt, i, &
            force_iter_value, iter_for_resid_tol2, iter_for_resid_tol3, &
            max_corr_k, max_corr_j, max_resid_k, max_resid_j, &
            band_kl, band_ku, band_ldab, band_diag, matrix_ierr
         integer(i8) :: time0
         character (len=strlen) :: err_msg
         logical :: first_try, dbg_msg, passed_tol_tests, &
            doing_extra, disabled_resid_tests, pass_resid_tests, &
            pass_corr_tests_without_coeff, pass_corr_tests_with_coeff

         integer, parameter :: num_tol_msgs = 15
         character (len=32) :: tol_msg(num_tol_msgs)
         character (len=64) :: message

         real(dp), pointer, dimension(:) :: equ1=>null()
         real(dp), pointer, dimension(:,:) :: equ=>null()  ! (nvar,nz)
         real(dp), pointer, dimension(:,:) :: AF=>null()  ! (ldAF,neq)
         real(dp), pointer, dimension(:,:) :: band=>null()  ! (band_ldab,neq)
         real(dp), pointer, dimension(:,:,:) :: ublk=>null(), dblk=>null(), lblk=>null()  ! (nvar,nvar,nz)
         real(dp), dimension(:,:,:), pointer :: lblkF=>null(), dblkF=>null(), ublkF=>null()  ! (nvar,nvar,nz)

         type(TDC_luminosity), allocatable, target :: TDC_faces(:)
         type(MLT_luminosity), allocatable, target :: MLT_faces(:)
         logical :: report_rsp2_flux
         logical :: couple_L_to_composition, corrected_xa
         integer :: rsp2_flux_equ_iter
         real(dp), allocatable :: rsp2_flux_jac(:,:,:), rsp2_flux_dx(:,:), rsp2_flux_L(:,:), &
            rsp2_flux_resid(:), rsp2_flux_scale(:), rsp2_flux_Y(:), rsp2_flux_gradL(:), &
            rsp2_flux_Peos(:), rsp2_flux_T(:), rsp2_flux_dY(:), rsp2_flux_linear(:)

         call do_solver_work()
         nullify(s% TDC_L, s% MLT_L)
         if (associated(s% Chi_div_w_ad)) deallocate(s% Chi_div_w_ad, s% Eq_div_w_ad)
         ! Split it this way so we can guarantee cleanup() gets called once do_solver_work finishes
         ! Otherwise all the pointers will leak memory.
         call cleanup()

         contains

         subroutine do_solver_work
            integer :: i_lnT, k_max_dlnT
            logical :: use_L_correction
            real(dp) :: max_dlnT, dlnT_limit
            include 'formats'

            err_msg = ''

            nz = s% nz
            use_L_correction = s% turb_use_nonlinear_L_correction .and. &
               s% i_lum > 0 .and. s% i_lnT > 0 .and. .not. s% constant_L
            ! A structure-only solve has no abundance rows in the Jacobian.
            couple_L_to_composition = s% turb_couple_L_to_composition .and. &
               s% species > 0 .and. nvar == s% nvar_hydro + s% species
            if (s% RSP_flag .or. s% RSP2_flag .or. s% use_other_mlt_results) then
               couple_L_to_composition = .false.
            else
               select case (s% MLT_option)
               case ('TDC')
                  if (use_L_correction) then
                     allocate(TDC_faces(nz))
                     s% TDC_L => TDC_faces
                  end if
                  couple_L_to_composition = couple_L_to_composition .and. use_L_correction
               case ('Cox', 'Henyey', 'ML1', 'ML2', 'Mihalas')
                  if (use_L_correction) then
                     allocate(MLT_faces(nz))
                     s% MLT_L => MLT_faces
                  end if
                  ! A failed trial can use the abundance correction on its own.
                  couple_L_to_composition = couple_L_to_composition .and. &
                     s% i_dlnE_dt > 0 .and. s% i_dlnE_dt <= nvar
               case default
                  couple_L_to_composition = .false.
               end select
            end if
            if (s% u_flag .and. .not. s% RSP2_flag .and. s% MLT_option == 'TDC' .and. &
                  s% TDC_alpha_M > 0d0 .and. s% TDC_include_eturb_in_energy_equation .and. &
                  s% i_dlnE_dt > 0 .and. s% i_dlnE_dt <= nvar) then
               allocate(s% Chi_div_w_ad(nz), s% Eq_div_w_ad(nz))
            end if
            report_rsp2_flux = s% RSP2_report_flux_solver .and. s% RSP2_flag .and. &
               s% i_rsp2_flux > 0 .and. s% i_Y > 0 .and. nz > 1

            AF(1:ldAF,1:neq) => AF1(1:ldAF*neq)

            tol_msg(1) = 'avg corr'
            tol_msg(2) = 'max corr '
            tol_msg(3) = 'avg+max corr'
            tol_msg(4) = 'avg resid'
            tol_msg(5) = 'avg corr+resid'
            tol_msg(6) = 'max corr, avg resid'
            tol_msg(7) = 'avg+max corr, avg resid'
            tol_msg(8) = 'max resid'
            tol_msg(9) = 'avg corr, max resid'
            tol_msg(10) = 'max corr+resid'
            tol_msg(11) = 'avg+max corr, max resid'
            tol_msg(12) = 'avg+max resid'
            tol_msg(13) = 'avg corr, avg+max resid'
            tol_msg(14) = 'max corr, avg+max resid'
            tol_msg(15) = 'avg+max corr+resid'

            ierr = 0
            iter = 0
            s% solver_iter = iter

            call set_param_defaults
            dbg_msg = s% report_solver_progress

            if (gold_tolerances_level == 2) then
               tol_residual_norm = s% gold2_tol_residual_norm1
               tol_max_residual = s% gold2_tol_max_residual1
               tol_residual_norm2 = s% gold2_tol_residual_norm2
               tol_max_residual2 = s% gold2_tol_max_residual2
               tol_residual_norm3 = s% gold2_tol_residual_norm3
               tol_max_residual3 = s% gold2_tol_max_residual3
            else if (gold_tolerances_level == 1) then
               tol_residual_norm = s% gold_tol_residual_norm1
               tol_max_residual = s% gold_tol_max_residual1
               tol_residual_norm2 = s% gold_tol_residual_norm2
               tol_max_residual2 = s% gold_tol_max_residual2
               tol_residual_norm3 = s% gold_tol_residual_norm3
               tol_max_residual3 = s% gold_tol_max_residual3
            else
               tol_residual_norm = s% tol_residual_norm1
               tol_max_residual = s% tol_max_residual1
               tol_residual_norm2 = s% tol_residual_norm2
               tol_max_residual2 = s% tol_max_residual2
               tol_residual_norm3 = s% tol_residual_norm3
               tol_max_residual3 = s% tol_max_residual3
            end if

            tol_abs_slope_min = -1  ! unused
            tol_corr_resid_product = -1  ! unused
            if (skip_global_corr_coeff_limit) then
               min_corr_coeff = 1
            else
               min_corr_coeff = s% corr_coeff_limit
            end if

            if (gold_tolerances_level == 2) then
               iter_for_resid_tol2 = s% gold2_iter_for_resid_tol2
               iter_for_resid_tol3 = s% gold2_iter_for_resid_tol3
            else if (gold_tolerances_level == 1) then
               iter_for_resid_tol2 = s% gold_iter_for_resid_tol2
               iter_for_resid_tol3 = s% gold_iter_for_resid_tol3
            else
               iter_for_resid_tol2 = s% iter_for_resid_tol2
               iter_for_resid_tol3 = s% iter_for_resid_tol3
            end if

            call pointers(ierr)
            if (ierr /= 0) then
               return
            end if

            doing_extra = .false.
            passed_tol_tests = .false.  ! goes true when pass the tests
            convergence_failure = .false.  ! goes true when time to give up
            coeff = 1.d0

            residual_norm=0
            max_residual=0
            corr_norm_min=1d99
            max_corr_min=1d99
            max_resid_min=1d99
            resid_norm_min=1d99
            correction_factor=0
            f=0d0
            slope=0d0

            call set_xscale_info(s, nvar, ierr)
            if (ierr /= 0) then
               if (dbg_msg) &
                  write(*, *) 'solver failure: set_xscale_info returned ierr', ierr
               convergence_failure = .true.
               return
            end if

            call do_equations(ierr)
            if (ierr /= 0) then
               if (dbg_msg) &
                  write(*, *) 'solver failure: eval_equations returned ierr', ierr
               convergence_failure = .true.
               return
            end if

            call sizequ(s, nvar, residual_norm, max_residual, max_resid_k, max_resid_j, ierr)
            if (ierr /= 0) then
               if (dbg_msg) &
                  write(*, *) 'solver failure: sizequ returned ierr', ierr
               convergence_failure = .true.
               return
            end if

            first_try = .true.
            iter = 1
            s% solver_iter = iter
            if (s% doing_first_model_of_run) then
               max_tries = s% max_tries1
            else if (s% retry_cnt > 20) then
               max_tries = s% max_tries_after_20_retries
            else if (s% retry_cnt > 10) then
               max_tries = s% max_tries_after_10_retries
            else if (s% retry_cnt > 5) then
               max_tries = s% max_tries_after_5_retries
            else if (s% retry_cnt > 0) then
               max_tries = s% max_tries_for_retry
            else
               max_tries = s% solver_max_tries_before_reject
            end if
            tiny_corr_cnt = 0

            s% num_solver_iterations = 0

         iter_loop: do while (.not. passed_tol_tests)

               if (dbg_msg .and. first_try) write(*, *)

               max_resid_j = -1
               max_corr_j = -1

               if (iter >= iter_for_resid_tol2) then
                  if (iter < iter_for_resid_tol3) then
                     tol_residual_norm = tol_residual_norm2
                     tol_max_residual = tol_max_residual2
                     if (dbg_msg .and. iter == iter_for_resid_tol2) &
                        write(*,1) 'tol2 residual tolerances: norm, max', &
                           tol_residual_norm, tol_max_residual
                  else
                     tol_residual_norm = tol_residual_norm3
                     tol_max_residual = tol_max_residual3
                     if (dbg_msg .and. iter == iter_for_resid_tol3) &
                        write(*,1) 'tol3 residual tolerances: norm, max', &
                           tol_residual_norm, tol_max_residual
                  end if
               else if (dbg_msg .and. iter == 1) then
                  write(*,2) 'solver_call_number', s% solver_call_number
                  write(*,2) 'gold tolerances level', gold_tolerances_level
                  write(*,1) 'correction tolerances: norm, max', &
                     tol_correction_norm, tol_max_correction
                  write(*,1) 'tol1 residual tolerances: norm, max', &
                     tol_residual_norm, tol_max_residual
               end if

               call solver_test_partials(nvar, xder, ierr)
               if (ierr /= 0) then
                  call write_msg('solver_test_partials returned ierr /= 0')
                  convergence_failure = .true.
                  exit iter_loop
               end if

               s% num_solver_iterations = s% num_solver_iterations + 1
               if (s% model_number == 1 .and. &
                  s% num_solver_iterations > 60 .and. &
                  mod(s% num_solver_iterations,10) == 0) &
                     write(*,*) 'first model is slow to converge: num tries', &
                        s% num_solver_iterations

               if (report_rsp2_flux) call save_rsp2_flux_state
               if (.not. solve_equ(matrix_ierr)) then  ! either singular or horribly ill-conditioned
                  write(err_msg, '(a, i5, 3x, a)') 'info', matrix_ierr, 'bad_matrix'
                  call oops(err_msg)
                  exit iter_loop
               end if

               if (report_rsp2_flux) call save_rsp2_flux_correction

               if (allocated(TDC_faces)) call correct_luminosity(TDC_faces%valid,TDC_faces%Y,TDC_faces%gradT, &
                  TDC_faces%dY_struct_dlnT_m1,TDC_faces%dY_struct_dlnT_00)
               if (allocated(MLT_faces)) call correct_luminosity(MLT_faces%valid,MLT_faces%Y,MLT_faces%gradT, &
                  MLT_faces%dY_struct_dlnT_m1,MLT_faces%dY_struct_dlnT_00)

               call inspectB(s, nvar, soln, ierr)
               if (ierr /= 0) then
                  call oops('inspectB returned ierr')
                  exit iter_loop
               end if

               ! compute size of scaled correction B
               call sizeB(s, nvar, soln, &
                     max_correction, correction_norm, max_corr_k, max_corr_j, ierr)
               if (ierr /= 0) then
                  call oops('correction rejected by sizeB')
                  exit iter_loop
               end if

               correction_norm = abs(correction_norm)
               max_abs_correction = abs(max_correction)
               corr_norm_min = min(correction_norm, corr_norm_min)
               max_corr_min = min(max_abs_correction, max_corr_min)

               if (is_bad_num(correction_norm) .or. is_bad_num(max_abs_correction)) then
                  ! bad news -- bogus correction
                  call oops('bad result from sizeB -- correction info either NaN or Inf')
                  if (s% stop_for_bad_nums) then
                     write(*,1) 'correction_norm', correction_norm
                     write(*,1) 'max_correction', max_correction
                     call mesa_error(__FILE__,__LINE__,'solver')
                  end if
                  exit iter_loop
               end if

               if (.not. s% ignore_too_large_correction) then
                  if ((correction_norm > s% corr_param_factor*s% scale_correction_norm) .and. &
                        .not. s% doing_first_model_of_run) then
                     call oops('avg corr too large')
                     exit iter_loop
                  end if
               end if

               ! shrink the correction if it is too large
               correction_factor = 1d0
               temp_correction_factor = 1d0

               if (correction_norm*correction_factor > s% scale_correction_norm) then
                  correction_factor = min(correction_factor,s% scale_correction_norm/correction_norm)
               end if

               if (max_abs_correction*correction_factor > s% scale_max_correction) then
                  temp_correction_factor = s% scale_max_correction/max_abs_correction
               end if

               if (iter > s% solver_itermin_until_reduce_min_corr_coeff) then
                  if (min_corr_coeff == 1d0 .and. &
                     s% solver_reduced_min_corr_coeff < 1d0) then
                        min_corr_coeff = s% solver_reduced_min_corr_coeff
                  end if
               end if

               correction_factor = max(min_corr_coeff, correction_factor)
               if (.not. s% ignore_min_corr_coeff_for_scale_max_correction) then
                  temp_correction_factor = max(min_corr_coeff, temp_correction_factor)
               end if
               correction_factor = min(correction_factor, temp_correction_factor)

               ! fix B if out of definition domain
               call Bdomain(s, nvar, soln, correction_factor, ierr)
               if (ierr /= 0) then  ! correction cannot be fixed
                  call oops('correction rejected by Bdomain')
                  exit iter_loop
               end if

               i_lnT = s% i_lnT
               if (s% solver_max_T_correction_factor > 1d0 .and. i_lnT > 0 .and. i_lnT <= nvar) then
                  k_max_dlnT = maxloc(abs(soln(i_lnT,1:nz)*s% x_scale(i_lnT,1:nz)), dim=1)
                  max_dlnT = abs(soln(i_lnT,k_max_dlnT)*s% x_scale(i_lnT,k_max_dlnT))
                  dlnT_limit = log(s% solver_max_T_correction_factor)
                  if (correction_factor*max_dlnT > dlnT_limit) then
                     correction_factor = dlnT_limit/max_dlnT
                     if (s% trace_solver_damping) write(*,4) 'temperature correction limit', &
                        s% model_number, iter, k_max_dlnT, correction_factor
                  end if
               end if

               if (min_corr_coeff < 1d0) then
                  ! compute gradient of f = equ<dot>jacobian
                  ! NOTE: NOT jacobian<dot>equ
                  call block_multiply_xa(nvar, nz, lblk1, dblk1, ublk1, equ1, grad_f1)

                  slope = eval_slope(nvar, nz, grad_f, soln)
                  if (is_bad_num(slope) .or. slope > 0d0) then  ! a very bad sign
                     if (is_bad_num(slope) .and. s% stop_for_bad_nums) then
                        write(*,1) 'slope', slope
                        call mesa_error(__FILE__,__LINE__,'solver')
                     end if
                     slope = 0d0
                     min_corr_coeff = 1d0
                  end if

               else

                  slope = 0d0

               end if

               f = 0d0
               call adjust_correction( &
                  min_corr_coeff, correction_factor, grad_f1, f, slope, coeff, err_msg, ierr)
               if (ierr /= 0) then
                  call oops(err_msg)
                  exit iter_loop
               end if
               s% solver_adjust_iter = 0

               ! coeff is factor by which adjust_correction rescaled the correction vector
               if (coeff > s% tiny_corr_factor*min_corr_coeff .or. min_corr_coeff >= 1d0) then
                  tiny_corr_cnt = 0
               else
                  tiny_corr_cnt = tiny_corr_cnt + 1
               end if

               ! check the residuals for the equations

               call sizequ(s, nvar, residual_norm, max_residual, max_resid_k, max_resid_j, ierr)
               if (ierr /= 0) then
                  call oops('sizequ returned ierr')
                  exit iter_loop
               end if

               if (is_bad_num(residual_norm)) then
                  call oops('residual_norm is a bad number (NaN or Infinity)')
                  if (s% stop_for_bad_nums) then
                     write(*,1) 'residual_norm', residual_norm
                     call mesa_error(__FILE__,__LINE__,'solver')
                  end if
                  exit iter_loop
               end if

               if (is_bad_num(max_residual)) then
                  call oops('max_residual is a bad number (NaN or Infinity)')
                  if (s% stop_for_bad_nums) then
                     write(*,1) 'max_residual', max_residual
                     call mesa_error(__FILE__,__LINE__,'solver')
                  end if
                  exit iter_loop
               end if

               residual_norm = abs(residual_norm)
               max_residual = abs(max_residual)
               s% residual_norm = residual_norm
               s% max_residual = max_residual
               resid_norm_min = min(residual_norm, resid_norm_min)
               max_resid_min = min(max_residual, max_resid_min)

               disabled_resid_tests = &
                  tol_max_residual > 1d2 .and. tol_residual_norm > 1d2
               pass_resid_tests = &
                  .not. disabled_resid_tests .and. &
                  max_residual <= tol_max_residual .and. &
                  residual_norm <= tol_residual_norm
               pass_corr_tests_without_coeff = &
                  max_abs_correction <= tol_max_correction .and. &
                  correction_norm <= tol_correction_norm
               pass_corr_tests_with_coeff = &
                  max_abs_correction <= tol_max_correction*coeff .and. &
                  correction_norm <= tol_correction_norm*coeff

               passed_tol_tests = &
                  (pass_resid_tests .and. pass_corr_tests_with_coeff) .or. &
                  (disabled_resid_tests .and. pass_corr_tests_without_coeff)
               ! Test the size of an ordinary Newton correction before accepting the model.
               if (corrected_xa) passed_tol_tests = .false.

               if (report_rsp2_flux) &
                  write(*,'(a,3(1x,i0),1x,l1,3(1x,es24.16e3))') 'RSP2_flux_iteration', &
                     s% model_number, s% solver_call_number, iter, passed_tol_tests, &
                     coeff, max_residual, residual_norm

               if (.not. passed_tol_tests) then

                  if (iter >= max_tries) then
                     call get_message
                     message = trim(message) // ' -- give up'
                     if (len_trim(s% retry_message) == 0) &
                        s% retry_message = trim(message) // ' in solver'
                     if (dbg_msg) call write_msg(message)
                     if (.not. pass_resid_tests .and. .not. disabled_resid_tests) then
                        if (residual_norm > tol_residual_norm) &
                           write(*,2) 'residual_norm > tol_residual_norm', &
                              s% model_number, residual_norm, tol_residual_norm
                        if (max_residual > tol_max_residual) &
                           write(*,2) 'max_residual > tol_max_residual', &
                              s% model_number, max_residual, tol_max_residual
                     end if
                     if (disabled_resid_tests) then  ! no coeff for corrections
                        if (correction_norm > tol_correction_norm) &
                           write(*,2) 'correction_norm > tol_correction_norm', &
                              s% model_number, correction_norm, tol_correction_norm, coeff
                        if (max_abs_correction > tol_max_correction) &
                           write(*,2) 'max_abs_correction > tol_max_correction', &
                              s% model_number, max_abs_correction, tol_max_correction, coeff
                     else  ! include coeff for corrections
                        if (correction_norm > tol_correction_norm*coeff) &
                           write(*,2) 'correction_norm > tol_correction_norm*coeff', &
                              s% model_number, correction_norm, tol_correction_norm*coeff, coeff
                        if (max_abs_correction > tol_max_correction*coeff) &
                           write(*,2) 'max_abs_correction > tol_max_correction*coeff', &
                              s% model_number, max_abs_correction, tol_max_correction*coeff, coeff
                     end if
                     convergence_failure = .true.
                     exit iter_loop
                  else if (.not. first_try .and. .not. s% doing_first_model_of_run) then
                     if (correction_norm > s% corr_norm_jump_limit*corr_norm_min) then
                        call oops('avg correction jumped')
                        exit iter_loop
                     else if (residual_norm > s% resid_norm_jump_limit*resid_norm_min) then
                        call oops('avg residual jumped')
                        exit iter_loop
                     else if (max_abs_correction > s% max_corr_jump_limit*max_corr_min) then
                        call oops('max correction jumped')
                        exit iter_loop
                     else if (max_residual > s% max_resid_jump_limit*max_resid_min) then
                        call oops('max residual jumped')
                        exit iter_loop
                     else if (tiny_corr_cnt >= s% tiny_corr_coeff_limit &
                           .and. min_corr_coeff < 1) then
                        call oops('tiny corrections')
                        exit iter_loop
                     end if
                  else if (.not. s% doing_first_model_of_run) then
                     if (coeff < min(min_corr_coeff,correction_factor)) then
                        call oops('coeff too small')
                        exit iter_loop
                     end if
                  end if
               end if

               if (dbg_msg) then
                  if (.not. passed_tol_tests) then
                     call get_message
                  end if
                  if (.not. passed_tol_tests) then
                     call write_msg(message)
                  else if (iter < s% solver_itermin) then
                     call write_msg('iter < itermin')
                  else
                     call write_msg('okay!')
                  end if
               end if

               if (passed_tol_tests .and. (iter+1 < max_tries)) then
                  ! about to declare victory... but may want to do another iteration
                  force_iter_value = force_another_iteration(s, iter, s% solver_itermin)
                  if (force_iter_value > 0) then
                     passed_tol_tests = .false.  ! force another
                     tiny_corr_cnt = 0  ! reset the counter
                     corr_norm_min = 1d99
                     resid_norm_min = 1d99
                     max_corr_min = 1d99
                     max_resid_min = 1d99
                  else if (force_iter_value < 0) then  ! failure
                     call oops('force iter')
                     exit iter_loop
                  end if
               end if

               if (s% use_other_solver_monitor .and. &
                     associated(s% other_solver_monitor)) then
                  call s% other_solver_monitor( &
                     s% id, iter, passed_tol_tests, &
                     correction_norm, max_correction, &
                     residual_norm, max_residual, ierr)
                  if (ierr /= 0) then
                     call oops('other_solver_monitor')
                     exit iter_loop
                  end if
               end if

               iter=iter+1
               s% solver_iter = iter
               first_try = .false.

            end do iter_loop

            if (max_residual > s% warning_limit_for_max_residual .and. .not. convergence_failure) &
               write(*,2) 'WARNING: max_residual > warning_limit_for_max_residual', &
                  s% model_number, max_residual, s% warning_limit_for_max_residual

         end subroutine do_solver_work


         subroutine solver_test_partials(nvar, xder, ierr)
            ! create jacobian by using numerical differences for partial derivatives
            integer, intent(in) :: nvar
            real(dp), pointer, dimension(:,:) :: xder  ! (nvar, nz)
            integer, intent(out) :: ierr

            integer :: j, k, k_lo, k_hi
            real(dp), dimension(:,:), pointer :: save_equ, save_dx
            logical :: testing_partial

            include 'formats'

            ierr = 0
            testing_partial = &  ! check inlist parameters
               s% solver_test_partials_dx_0 > 0d0 .and. &
               s% solver_test_partials_k > 0 .and. &
               s% solver_call_number == s% solver_test_partials_call_number .and. &
               s% solver_test_partials_iter_number == iter
            if (.not. testing_partial) return

            call do_equations(ierr)
            if (ierr /= 0) return

            allocate(save_dx(nvar,nz), save_equ(nvar,nz))

            do k=1,nz
               do j=1,nvar
                  save_dx(j,k) = s% solver_dx(j,k)
                  save_equ(j,k) = equ(j,k)
               end do
            end do

            s% doing_check_partials = .true.  ! let set_vars_for_solver know
            k_lo = s% solver_test_partials_k_low
            if (k_lo > 0 .and. k_lo <= s% nz) then
               k_hi = s% solver_test_partials_k_high
               if (k_hi <= 0) then
                  k_hi = s% nz
               else
                  k_hi = min(k_hi,s% nz)
               end if
               do k = k_lo, k_hi
                  call test_cell_partials(s, k, save_dx, save_equ, ierr)
                  if (ierr /= 0) call mesa_error(__FILE__,__LINE__,'failed solver_test_partials')
               end do
            else
               k = s% solver_test_partials_k
               call test_cell_partials(s, k, save_dx, save_equ, ierr)
               if (ierr /= 0) call mesa_error(__FILE__,__LINE__,'failed solver_test_partials')
            end if
            deallocate(save_dx, save_equ)
            call mesa_error(__FILE__,__LINE__,'done solver_test_partials')

         end subroutine solver_test_partials


         subroutine get_message
            include 'formats'
            i = 0
            if (correction_norm > tol_correction_norm*coeff) i = i+1
            if (max_abs_correction > tol_max_correction*coeff) i = i+2
            if (residual_norm > tol_residual_norm*coeff) i = i+4
            if (max_residual > tol_max_residual*coeff) i = i+8
            if (i == 0) then
               message = 'out of tries'
            else
               message = tol_msg(i)
            end if
         end subroutine get_message


         subroutine set_param_defaults
            if (s% corr_param_factor == 0) s% corr_param_factor = 10d0
            if (s% scale_max_correction == 0) s% scale_max_correction = 1d99
            if (s% corr_norm_jump_limit == 0) s% corr_norm_jump_limit = 1d99
            if (s% max_corr_jump_limit == 0) s% max_corr_jump_limit = 1d99
         end subroutine set_param_defaults


         subroutine oops(msg)
            character (len=*), intent(in) :: msg
            character (len=strlen) :: full_msg
            include 'formats'
            full_msg = trim(msg) // ' -- give up'
            if (len_trim(s% retry_message) == 0) s% retry_message = trim(full_msg) // ' in solver'
            call write_msg(full_msg)
            convergence_failure = .true.
         end subroutine oops


         subroutine do_equations(ierr)
            integer, intent(out) :: ierr
            call prepare_solver_matrix(nvar, xder, ierr)
            if (ierr /= 0) return
            if (associated(s% TDC_L)) s% TDC_L%valid = .false.
            if (associated(s% MLT_L)) s% MLT_L%valid = .false.
            call eval_equations(s, nvar, ierr)
            if (ierr /= 0) return
            call s% other_after_solver_setmatrix(s% id, ierr)
            if (report_rsp2_flux .and. ierr == 0) rsp2_flux_equ_iter = s% solver_iter
         end subroutine do_equations


         subroutine prepare_solver_matrix(nvar, xder, ierr)
            integer, intent(in) :: nvar
            real(dp), pointer, dimension(:,:) :: xder  ! (nvar, nz)
            integer, intent(out) :: ierr
            integer :: nz, neqns
            include 'formats'
            ierr = 0
            nz = s% nz
            neqns = nvar*nz
            s% ublk(1:nvar,1:nvar,1:nz) => ublk1
            s% dblk(1:nvar,1:nvar,1:nz) => dblk1
            s% lblk(1:nvar,1:nvar,1:nz) => lblk1
         end subroutine prepare_solver_matrix


         subroutine correct_luminosity(valid,Y,gradT,dY_m1,dY_00)
            use const_def, only: ln10
            use star_utils, only: unpack_residual_partials
            use turb, only: TDC_luminosity_correction, MLT_luminosity_correction
            logical, intent(in) :: valid(:)
            real(dp), intent(in) :: Y(:), gradT(:), dY_m1(:), dY_00(:)
            real(dp) :: dlnT_dL(nz), dL(nz+1), lower(nz), upper(nz)
            real(dp) :: dY_N, dL_dY(nz), dL_extra(nz), dlnT(nz), a, b, diag
            real(dp) :: d_dm1(s% nvar_hydro), d_d00(s% nvar_hydro), d_dp1(s% nvar_hydro)
            real(dp) :: dR_E, scale
            integer :: k, iL, iT, iE, nh

            if (.not. any(valid)) return
            iL = s% i_lum
            iT = s% i_lnT
            iE = s% i_dlnE_dt
            nh = s% nvar_hydro

            ! An extra outward luminosity dL(k) cools cell k and heats cell k-1.
            ! At fixed density and composition the energy equation gives
            ! dlnT(k) = dlnT_dL(k)*(dL(k+1) - dL(k)).
            if (any(is_bad(s% Cv_for_partials(1:nz)))) return
            if (any(s% Cv_for_partials(1:nz) <= 0d0)) return
            dlnT_dL = s% dt/(s% dm(1:nz)*s% Cv_for_partials(1:nz)*s% T(1:nz))
            if (s% using_velocity_time_centering .and. s% include_L_in_velocity_time_centering) then
               where (s% lnT(1:nz)/ln10 <= s% max_logT_for_include_P_and_L_in_velocity_time_centering) &
                  dlnT_dL = s% L_theta_for_velocity_time_centering*dlnT_dL
            end if

            ! Only the difference between the luminosity curve and its tangent remains
            ! to be applied. The stellar Newton correction includes the tangent.
            dL_extra = 0d0
            dL_dY = 0d0
            lower = 0d0
            upper = 0d0
            !$OMP PARALLEL DO PRIVATE(k,dY_N,a,b,d_dm1,d_d00,d_dp1) SCHEDULE(dynamic,16)
            do k = 2, nz
               if (.not. valid(k)) cycle
               ! Other transport prescriptions can replace the convective gradient.
               if (Y(k) /= s% Y_face(k) .or. gradT(k) /= s% gradT_ad(k)%val) cycle
               a = -dY_m1(k)*dlnT_dL(k-1)
               b = dY_00(k)*dlnT_dL(k)
               if (is_bad(a) .or. is_bad(b)) cycle
               if (a < 0d0 .or. b < 0d0) cycle
               ! Changes in temperature and density can nearly cancel the luminosity term in dY.
               call unpack_residual_partials(s, k, nh, s% i_equL, s% Y_face_ad(k), d_dm1, d_d00, d_dp1)
               dY_N = dot_product(d_dm1,s% x_scale(1:nh,k-1)*soln(1:nh,k-1)) + &
                      dot_product(d_d00,s% x_scale(1:nh,k)*soln(1:nh,k))
               if (k < nz) dY_N = dY_N + dot_product(d_dp1,s% x_scale(1:nh,k+1)*soln(1:nh,k+1))
               if (allocated(MLT_faces)) then
                  dL_extra(k) = MLT_luminosity_correction(MLT_faces(k), dY_N, dL_dY(k))
               else
                  dL_extra(k) = TDC_luminosity_correction(TDC_faces(k), dY_N, dL_dY(k))
               end if
               lower(k) = dL_dY(k)*a
               upper(k) = dL_dY(k)*b
            end do
            !$OMP END PARALLEL DO

            ! Linearize the thermal response at the proposed gradient. Each
            ! interior row has coefficients -a, 1+a+b, -b. The surface and
            ! central luminosities have no extra correction.
            dL(1:nz) = dL_extra
            dL(nz+1) = 0d0
            do k = 2, nz
               a = lower(k)
               b = upper(k)
               diag = 1d0 + a*(1d0-upper(k-1)) + b
               upper(k) = b/diag
               dL(k) = (dL(k) + a*dL(k-1))/diag
            end do
            do k = nz-1, 2, -1
               dL(k) = dL(k) + upper(k)*dL(k+1)
            end do

            if (any(is_bad(dL))) return
            ! The Jacobian includes the column scales. Form both corrections
            ! in solver units before testing the linearized energy equation.
            dlnT = dlnT_dL*(dL(2:nz+1)-dL(1:nz))/s% x_scale(iT,1:nz)
            dL(1:nz) = dL(1:nz)/s% x_scale(iL,1:nz)

            if (couple_L_to_composition) then
               ! Newton canceled the energy residual to first order. The
               ! extra luminosity and temperature changes leave dR_E = J_E z.
               do k = 1, nz
                  dR_E = dblk(iE,iL,k)*dL(k) + dblk(iE,iT,k)*dlnT(k)
                  if (k > 1) dR_E = dR_E + lblk(iE,iL,k)*dL(k-1) + lblk(iE,iT,k)*dlnT(k-1)
                  if (k < nz) dR_E = dR_E + ublk(iE,iL,k)*dL(k+1) + ublk(iE,iT,k)*dlnT(k+1)
                  if (abs(dR_E) <= max(tol_max_residual,abs(equ(iE,k)))) cycle

                  ! Large terms can cancel during burning. As in report_matrix_residual,
                  ! sum their magnitudes. Include the abundance response if dR_E
                  ! exceeds the entire energy balance in any cell.
                  scale = abs(equ(iE,k)) + dot_product(abs(dblk(iE,:,k)),abs(soln(:,k)))
                  if (k > 1) scale = scale + dot_product(abs(lblk(iE,:,k)),abs(soln(:,k-1)))
                  if (k < nz) scale = scale + dot_product(abs(ublk(iE,:,k)),abs(soln(:,k+1)))
                  if (abs(dR_E) <= scale) cycle
                  ! Reuse the luminosity curve and start from the original Newton direction.
                  call correct_L_and_composition(dL_extra, dL_dY, dY_m1, dY_00)
                  return
               end do
            end if

            ! Apply the same damping to both changes in adjust_correction.
            do k = 1, nz
               soln(iL,k) = soln(iL,k) + dL(k)
               soln(iT,k) = soln(iT,k) + dlnT(k)
            end do
         end subroutine correct_luminosity


         subroutine correct_L_and_composition(dL_extra, dL_dY, dY_m1, dY_00)
            real(dp), intent(in) :: dL_extra(nz), dL_dY(nz), dY_m1(:), dY_00(:)
            real(dp), pointer :: lower(:,:,:), diag(:,:,:), upper(:,:,:)
            real(dp), allocatable :: d(:,:), z(:,:)
            integer :: k, i, j, iL, iT, n, row, info
            integer :: cols(s% species+2), rows(s% species+1)
            logical :: used_spike

            iL = s% i_lum
            iT = s% i_lnT
            j = s% nvar_hydro + 1
            n = s% species + 2
            cols = [iL, iT, (i, i=j,nvar)]
            rows = [s% i_dlnE_dt, (i, i=j,nvar)]
            ! The Newton solve has finished. Reuse its factor storage for L, lnT and X.
            lower(1:n,1:n,1:nz) => lblkF1(1:n*n*nz)
            diag(1:n,1:n,1:nz) => dblkF1(1:n*n*nz)
            upper(1:n,1:n,1:nz) => ublkF1(1:n*n*nz)
            allocate(d(n,nz),z(n,nz),stat=info)
            if (info /= 0) return

            ! An extra outward luminosity dL(k) cools cell k and heats cell k-1.
            ! Keep the linearized energy and abundance equations in balance.
            ! The stellar Jacobian already includes the variable scales.
            d = 0d0
            !$OMP PARALLEL DO PRIVATE(k,row) SCHEDULE(static)
            do k = 1, nz
               lower(2:, :, k) = lblk(rows,cols,k)
               diag(2:, :, k) = dblk(rows,cols,k)
               upper(2:, :, k) = ublk(rows,cols,k)

               ! Replace the most abundant isotope's row by sum(delta X) = 0.
               row = 2 + maxloc(s% xa(:,k),dim=1)
               lower(row,:,k) = 0d0
               diag(row,1:2,k) = 0d0
               diag(row,3:,k) = s% x_scale(j:nvar,k)
               upper(row,:,k) = 0d0

               ! No extra luminosity at the surface or where the correction is inactive.
               lower(1,:,k) = 0d0
               diag(1,:,k) = 0d0
               diag(1,1,k) = 1d0
               upper(1,:,k) = 0d0

               ! Linearize the thermal response at the same proposed gradient.
               if (k == 1 .or. dL_dY(k) == 0d0) cycle
               d(1,k) = dL_extra(k)/s% x_scale(iL,k)
               lower(1,2,k) = -dL_dY(k)*dY_m1(k)*s% x_scale(iT,k-1)/s% x_scale(iL,k)
               diag(1,2,k) = -dL_dY(k)*dY_00(k)*s% x_scale(iT,k)/s% x_scale(iL,k)
            end do
            !$OMP END PARALLEL DO
            lower(:,:,1) = 0d0
            upper(:,:,nz) = 0d0

            call partitioned_lu_solve(n,nz,lower,diag,upper,d,z,info,energy_row=2,used_partitioning=used_spike)
            if (info /= 0) return
            if (any(is_bad(z))) return

            ! Apply the same damping to all three changes in adjust_correction.
            do k = 1, nz
               soln(cols,k) = soln(cols,k) + z(:,k)
            end do
         end subroutine correct_L_and_composition


         subroutine correct_abundances(R0, dR, coeff, f_target, changed)
            real(dp), intent(in) :: R0(s% species,nz), dR(s% species,nz), coeff, f_target
            logical, intent(out) :: changed
            integer :: first, last, k, i, j, ns, n, col, diag, row, info
            integer, allocatable :: piv(:)
            real(dp), allocatable :: band(:,:), z(:,:)
            real(dp) :: jac(s% species,s% species), xa(s% species), f_min
            logical :: updated(nz), solved
            ! Use the same equation scaling as the band solve for the abundance correction.
            logical, parameter :: equilibrate_abundances = .false.

            j = s% nvar_hydro + 1
            ns = s% species
            diag = 2*ns + 1
            allocate(z(ns,nz))
            ! At fixed structure, restore the abundance residual predicted by
            ! the stellar Jacobian. The same matrix includes burning and mixing.
            z = R0 + coeff*dR - equ(j:,1:nz)
            updated = .false.
            changed = .false.

            ! If mixing connects all cells, there is only one region to solve.
            ! Partition its matrix instead of distributing regions among threads.
            solved = .false.
            if (nz > 1 .and. all(s% d_dxdt_mix_dxp1(1:nz-1) /= 0d0)) then
               if (all(z == 0d0)) return
               block
                  real(dp), pointer :: lower(:,:,:), center(:,:,:), upper(:,:,:)
                  real(dp), allocatable :: z_xa(:,:)
                  logical :: used_spike

                  ! Reuse the Newton factor storage for the abundance blocks.
                  lower(1:ns,1:ns,1:nz) => lblkF1(1:ns*ns*nz)
                  center(1:ns,1:ns,1:nz) => dblkF1(1:ns*ns*nz)
                  upper(1:ns,1:ns,1:nz) => ublkF1(1:ns*ns*nz)
                  allocate(z_xa(ns,nz),stat=info)
                  if (info == 0) then
                     !$OMP PARALLEL DO PRIVATE(k,row,i) SCHEDULE(static)
                     do k = 1, nz
                        lower(:,:,k) = 0d0
                        center(:,:,k) = dblk(j:,j:,k)
                        upper(:,:,k) = 0d0

                        ! Replace the most abundant isotope's row by sum(delta X) = 0.
                        row = maxloc(s% xa(:,k),dim=1)
                        center(row,:,k) = s% x_scale(j:,k)
                        z(row,k) = 0d0
                        do i = 1, ns
                           if (i == row) cycle
                           if (k > 1) lower(i,i,k) = lblk(j+i-1,j+i-1,k)
                           if (k < nz) upper(i,i,k) = ublk(j+i-1,j+i-1,k)
                        end do
                     end do
                     !$OMP END PARALLEL DO
                     call partitioned_lu_solve(ns,nz,lower,center,upper,z,z_xa,info, &
                        energy_row=0,used_partitioning=used_spike,equilibrate=equilibrate_abundances)
                     solved = (info == 0)
                     if (solved) call move_alloc(z_xa,z)
                  end if
               end block
            end if

            ! Keep the band solve for separate regions or a failed partitioned solve.
            if (.not. solved) allocate(piv(ns*nz))
            ! A face with zero mixing separates two independent abundance solves.
            ! Start each solve at the first cell of its region.
            !$OMP PARALLEL DO PRIVATE(last,k,i,n,col,row,info,band,jac,xa) SCHEDULE(dynamic,1)
            regions: do first = 1, nz
               if (first > 1) then
                  if (s% d_dxdt_mix_dxp1(first-1) /= 0d0) cycle regions
               end if
               last = first
               do while (last < nz)
                  if (s% d_dxdt_mix_dxp1(last) == 0d0) exit
                  last = last + 1
               end do
               if (all(z(:,first:last) == 0d0)) cycle regions

               n = ns*(last-first+1)
               if (solved) then
                  info = 0
               else if (first == last) then
                  jac = dblk(j:,j:,first)
                  i = maxloc(s% xa(:,first),dim=1)
                  jac(i,:) = s% x_scale(j:,first)
                  z(i,first) = 0d0
                  call dgetrf(ns,ns,jac,ns,piv(ns*(first-1)+1:ns*last),info)
                  if (info == 0) call dgetrs('N',ns,1,jac,ns,piv(ns*(first-1)+1:ns*last),z(:,first),ns,info)
               else
                  ! Mixing couples only the same isotope in adjacent cells.
                  ! The half bandwidth is therefore the number of species.
                  allocate(band(3*ns+1,n),stat=info)
                  if (info /= 0) cycle regions
                  band = 0d0
                  do k = first, last
                     row = maxloc(s% xa(:,k),dim=1)
                     z(row,k) = 0d0
                     do i = 1, ns
                        col = ns*(k-first)+i
                        band(diag+1-i:diag+ns-i,col) = dblk(j:,j+i-1,k)
                        ! Replace the most abundant isotope's row by sum(delta X) = 0.
                        band(diag+row-i,col) = s% x_scale(j+i-1,k)
                        if (i == row) cycle
                        if (k > first) band(diag+ns,col-ns) = lblk(j+i-1,j+i-1,k)
                        if (k < last) band(diag-ns,col+ns) = ublk(j+i-1,j+i-1,k)
                     end do
                  end do
                  call DGBTRF(n,n,ns,ns,band,3*ns+1,piv(ns*(first-1)+1:ns*last),info)
                  if (info == 0) call DGBTRS('N',n,ns,ns,1,band,3*ns+1, &
                     piv(ns*(first-1)+1:ns*last),z(:,first:last),n,info)
                  deallocate(band)
               end if

               ! Apply the coupled correction as a whole or leave the region unchanged.
               if (info /= 0 .or. any(is_bad(z(:,first:last)))) cycle regions
               do k = first, last
                  z(:,k) = s% x_scale(j:,k)*z(:,k)
                  xa = s% xa_start(:,k) + (s% solver_dx(j:,k) + z(:,k))
                  if (minval(xa) < -epsilon(1d0) .or. maxval(xa) > 1d0+epsilon(1d0)) cycle regions
               end do
               updated(first:last) = .true.
            end do regions
            !$OMP END PARALLEL DO

            if (.not. any(updated)) return
            ! Skip the trial if unchanged rows already exceed the allowed residual.
            ! Viscous work can depend on cells beyond the immediate neighbors.
            f_min = 0d0
            do k = 1, nz
               if (updated(k)) cycle
               if (s% TDC_alpha_M == 0d0 .and. .not. any(updated(max(1,k-1):min(nz,k+1)))) &
                  f_min = f_min + equ(s% i_dlnE_dt,k)*equ(s% i_dlnE_dt,k)
               do i = j, nvar
                  f_min = f_min + equ(i,k)*equ(i,k)
               end do
            end do
            if (f_min/2 > f_target) return

            do k = 1, nz
               if (.not. updated(k)) cycle
               s% solver_dx(j:,k) = s% solver_dx(j:,k) + z(:,k)
            end do
            changed = .true.
         end subroutine correct_abundances


         subroutine adjust_correction( &
               min_corr_coeff_in, max_corr_coeff, grad_f, f, slope, coeff,  &
               err_msg, ierr)
            real(dp), intent(in) :: min_corr_coeff_in
            real(dp), intent(in) :: max_corr_coeff
            real(dp), intent(in) :: grad_f(:)  ! (neq) ! gradient df/ddx at xold
            real(dp), intent(out) :: f  ! 1/2 fvec^2. minimize this.
            real(dp), intent(in) :: slope
            real(dp), intent(out) :: coeff

            ! the new correction is coeff*xscale*soln
            ! with min_corr_coeff <= coeff <= max_corr_coeff
            ! if all goes well, the new x will give an improvement in f

            character (len=*), intent(out) :: err_msg
            integer, intent(out) :: ierr

            integer :: i, k, iter
            logical :: first_time
            real(dp) :: a1, alam, alam2, a2, disc, f2, &
               rhs1, rhs2, tmplam, fold, min_corr_coeff
            real(dp) :: f_target
            logical :: skip_eval_f, dbg_adjust
            integer :: j
            real(dp) :: f_xa
            real(dp), allocatable :: R0(:,:), dR(:,:)

            real(dp), parameter :: alf = 1d-2  ! ensures sufficient decrease in f

            real(dp), parameter :: alam_factor = 0.2d0

            include 'formats'

            ierr = 0
            coeff = 0
            dbg_adjust = .false.
            err_msg = ''

            ! Failed trials restore these even when the line search is skipped.
            do k=1,nz
               do i=1,nvar
                  dxsave(i,k) = s% solver_dx(i,k)
                  ddxsave(i,k) = ddx(i,k)
               end do
            end do
            skip_eval_f = (min_corr_coeff_in == 1)
            if (skip_eval_f) then
               f = 0
            else
               f = eval_f(nvar,nz,equ)
               if (is_bad_num(f)) then
                  ierr = -1
                  write(err_msg,*) 'adjust_correction failed in eval_f'
                  if (dbg_msg) write(*,*) &
                     'adjust_correction: eval_f(nvar,nz,equ)', eval_f(nvar,nz,equ)
                  if (s% stop_for_bad_nums) then
                     write(*,1) 'f', f
                     call mesa_error(__FILE__,__LINE__,'solver adjust_correction')
                  end if
                  return
               end if
            end if
            fold = f
            min_corr_coeff = min(min_corr_coeff_in, max_corr_coeff)  ! make sure min <= max
            alam = max_corr_coeff
            first_time = .true.
            f2 = 0
            alam2 = 0
            if (dbg_adjust) then
               write(*,4) 'max_corr_coeff', k, s% solver_iter, &
                  s% model_number, max_corr_coeff
               write(*,4) 'slope', k, s% solver_iter, &
                  s% model_number, slope
               write(*,4) 'f', k, s% solver_iter, &
                  s% model_number, f
            end if

            corrected_xa = .false.
            if (couple_L_to_composition .and. .not. skip_eval_f .and. s% solver_iter < max_tries) then
               ! A corrected trial requires another ordinary Newton iteration.
               ! Save the linear prediction along the actual stellar correction.
               j = s% nvar_hydro + 1
               allocate(R0(s% species,nz),dR(s% species,nz))
               !$OMP PARALLEL DO SCHEDULE(static)
               do k = 1, nz
                  R0(:,k) = equ(j:,k)
                  dR(:,k) = matmul(dblk(j:,:,k),soln(:,k))
                  if (k > 1) dR(:,k) = dR(:,k) + matmul(lblk(j:,:,k),soln(:,k-1))
                  if (k < nz) dR(:,k) = dR(:,k) + matmul(ublk(j:,:,k),soln(:,k+1))
               end do
               !$OMP END PARALLEL DO
            end if

         search_loop: do iter = 1, 1000

               coeff = max(min_corr_coeff, alam)
               s% solver_adjust_iter = iter

               call apply_coeff(nvar, nz, dxsave, soln, coeff, skip_eval_f)
               call do_equations(ierr)
               if (report_rsp2_flux) call report_rsp2_flux_trial(coeff, ierr)
               if (ierr /= 0) then
                  if (alam > min_corr_coeff .and. s% model_number == 1) then
                     ! try again with smaller correction vector.
                     ! need this to rescue create pre-main-sequence model in some nasty cases.
                     alam = max(alam/10, min_corr_coeff)
                     ierr = 0
                     cycle search_loop
                  end if
                  write(err_msg,*) 'adjust_correction failed in eval_equations'
                  if (dbg_msg .or. dbg_adjust) &
                     write(*,2) 'adjust_correction: eval_equations returned ierr', &
                        ierr, min_corr_coeff, max_corr_coeff
                  exit search_loop
               end if

               if (min_corr_coeff == 1) return

               if (dbg_adjust) then
                  do k=1,nz
                     do i=1,nvar
                        write(*,5) trim(s% nameofequ(i)), k, iter, s% solver_iter, &
                           s% model_number, equ(i,k)
                     end do
                  end do
               end if

               f = eval_f(nvar,nz,equ)
               if (is_bad_num(f)) then
                  if (s% stop_for_bad_nums) then
                     write(*,1) 'f', f
                     call mesa_error(__FILE__,__LINE__,'solver adjust_correction eval_f')
                  end if
                  if (alam > min_corr_coeff) then
                     alam = max(alam/10, min_corr_coeff)
                     ierr = 0
                     cycle search_loop
                  end if
                  err_msg = 'equ norm is NaN or other bad num'
                  ierr = -1
                  exit search_loop
               end if

               f_target = max(fold/2, fold + alf*coeff*slope)
               if (f <= f_target) then
                  return  ! sufficient decrease in f
               end if

               ! Try to recover the nuclear and mixing balance before shortening the step.
               if (allocated(dR)) then
                  call correct_abundances(R0,dR,coeff,f_target,corrected_xa)
                  if (corrected_xa) then
                     call do_equations(ierr)
                     if (ierr == 0) then
                        f_xa = eval_f(nvar,nz,equ)
                        if (f_xa <= f_target) then
                           f = f_xa
                           return
                        end if
                     end if
                     ierr = 0
                     corrected_xa = .false.
                     ! Backtracking starts from dxsave. Restore the ordinary trial at the minimum.
                     if (alam <= min_corr_coeff) then
                        call apply_coeff(nvar, nz, dxsave, soln, coeff, .false.)
                        call do_equations(ierr)
                        if (ierr /= 0) then
                           err_msg = 'failed to restore trial after abundance correction'
                           exit search_loop
                        end if
                     end if
                  end if
               end if

               if (alam <= min_corr_coeff) then
                  return  ! time to give up
               end if

               ! reduce alam and try again
               if (first_time) then
                  tmplam = -slope*alam*alam/(2*(f-fold-alam*slope))
                  first_time = .false.
                  if (dbg_adjust) then
                     write(*,5) 'slope', k, iter, s% solver_iter, &
                        s% model_number, slope
                     write(*,5) 'f', k, iter, s% solver_iter, &
                        s% model_number, f
                     write(*,5) 'fold', k, iter, s% solver_iter, &
                        s% model_number, fold
                     write(*,5) '2*(f-fold-alam*slope)', k, iter, s% solver_iter, &
                        s% model_number, 2*(f-fold-alam*slope)
                  end if
               else  ! have two prior f values to work with
                  rhs1 = f - fold - alam*slope
                  rhs2 = f2 - fold - alam2*slope
                  a1 = (rhs1/(alam*alam) - rhs2/(alam2*alam2))/(alam - alam2)
                  a2 = (-alam2*rhs1/(alam*alam) + alam*rhs2/(alam2*alam2))/(alam - alam2)
                  if (dbg_adjust) then
                     write(*,5) 'slope', k, iter, s% solver_iter, &
                        s% model_number, slope
                     write(*,5) 'f', k, iter, s% solver_iter, &
                        s% model_number, f
                     write(*,5) 'f2', k, iter, s% solver_iter, &
                        s% model_number, f2
                     write(*,5) 'fold', k, iter, s% solver_iter, &
                        s% model_number, fold
                     write(*,5) 'alam', k, iter, s% solver_iter, &
                        s% model_number, alam
                     write(*,5) 'alam2', k, iter, s% solver_iter, &
                        s% model_number, alam2
                     write(*,5) 'rhs1', k, iter, s% solver_iter, &
                        s% model_number, rhs1
                     write(*,5) 'rhs2', k, iter, s% solver_iter, &
                        s% model_number, rhs2
                     write(*,5) 'a1', k, iter, s% solver_iter, &
                        s% model_number, a1
                     write(*,5) 'a2', k, iter, s% solver_iter, &
                        s% model_number, a2
                  end if
                  if (a1 == 0) then
                     tmplam = -slope/(2*a2)
                  else
                     disc = a2*a2-3*a1*slope
                     if (disc < 0) then
                        tmplam = alam*alam_factor
                     else if (a2 <= 0) then
                        tmplam = (-a2+sqrt(disc))/(3*a1)
                     else
                        tmplam = -slope/(a2+sqrt(disc))
                     end if
                     if (dbg_adjust) then
                        write(*,5) 'disc', k, iter, s% solver_iter, &
                           s% model_number, disc
                     end if
                  end if
                  if (tmplam > alam*alam_factor) tmplam = alam*alam_factor
               end if

               alam2 = alam
               f2 = f
               alam = max(tmplam, alam*alam_factor, min_corr_coeff)

               if (dbg_adjust) then
                  write(*,5) 'tmplam', k, iter, s% solver_iter, &
                     s% model_number, tmplam
                  write(*,5) 'min_corr_coeff', k, iter, s% solver_iter, &
                     s% model_number, min_corr_coeff
                  write(*,5) 'alam_factor', k, iter, s% solver_iter, &
                     s% model_number, alam_factor
               end if

            end do search_loop

            ! Restore corrections only if they were saved for the line search.
            if (skip_eval_f) return
            do k=1,nz
               do i=1,nvar
                  s% solver_dx(i,k) = dxsave(i,k)
                  ddx(i,k) = ddxsave(i,k)
               end do
            end do

         end subroutine adjust_correction


         subroutine apply_coeff(nvar, nz, dxsave, soln, coeff, just_use_dx)
            integer, intent(in) :: nvar, nz
            real(dp), intent(in), dimension(:,:) :: dxsave, soln
            real(dp), intent(in) :: coeff
            logical, intent(in) :: just_use_dx
            integer :: i, k
            include 'formats'

            if (just_use_dx) then
               if (coeff == 1d0) then
                  do k=1,nz
                     do i=1,nvar
                        s% solver_dx(i,k) = s% solver_dx(i,k) + s% x_scale(i,k)*soln(i,k)
                     end do
                  end do
               else
                  do k=1,nz
                     do i=1,nvar
                        s% solver_dx(i,k) = s% solver_dx(i,k) + coeff*s% x_scale(i,k)*soln(i,k)
                     end do
                  end do
               end if
               return
            end if
            ! else use dxsave instead of dx
            if (coeff == 1d0) then
               do k=1,nz
                  do i=1,nvar
                     s% solver_dx(i,k) = dxsave(i,k) + s% x_scale(i,k)*soln(i,k)
                  end do
               end do
               return
            end if
            do k=1,nz
               do i=1,nvar
                  s% solver_dx(i,k) = dxsave(i,k) + coeff*s% x_scale(i,k)*soln(i,k)
               end do
            end do
         end subroutine apply_coeff


         logical function solve_equ(ierr)
            use star_utils, only: start_time, update_time
            integer, intent(out) :: ierr
            integer :: i
            logical :: used_spike
            real(dp) :: total_time
            character(len=32) :: method

            include 'formats'
            ierr = 0
            solve_equ = .true.
            used_spike = .false.
            method = s% hydro_matrix_solver

            if (s% doing_timing) then
               call start_time(s, time0, total_time)
            end if

            !$OMP PARALLEL DO SIMD
            do i=1,neq
               b1(i) = -equ1(i)
            end do
            !$OMP END PARALLEL DO SIMD

            if (s% use_DGESVX_in_bcyclic) then
               !$OMP PARALLEL DO SIMD
               do i = 1, nvar*nvar*nz
                  save_ublk1(i) = ublk1(i)
                  save_dblk1(i) = dblk1(i)
                  save_lblk1(i) = lblk1(i)
               end do
               !$OMP END PARALLEL DO SIMD
            end if

            select case (trim(s% hydro_matrix_solver))
            case ('bcyclic')
               call factor_bcyclic_mtx(ierr)
               if (ierr == 0) call solve_bcyclic_mtx(ierr)
            case ('banded')
               call solve_banded_mtx(ierr)
            case ('spike')
               call partitioned_lu_solve(nvar, nz, lblk, dblk, ublk, B, soln, ierr, &
                  energy_row=s% i_dlnE_dt, used_partitioning=used_spike)
               if (ierr > 0) then
                  used_spike = .false.
                  call solve_banded_mtx(ierr)
                  method = 'banded (zero pivot fallback)'
               end if
            end select

            if (s% use_DGESVX_in_bcyclic) then
               !$OMP PARALLEL DO SIMD
               do i = 1, nvar*nvar*nz
                  ublk1(i) = save_ublk1(i)
                  dblk1(i) = save_dblk1(i)
                  lblk1(i) = save_lblk1(i)
               end do
               !$OMP END PARALLEL DO SIMD
            end if

            if (s% check_hydro_matrix_residual .and. ierr == 0) call check_matrix_residual(method, used_spike, ierr)

            if (s% doing_timing) then
               call update_time(s, time0, total_time, s% time_solver_matrix)
            end if
            if (ierr /= 0) then
               solve_equ = .false.
               b(1:nvar,1:nz) = 0d0
            end if

         end function solve_equ


         subroutine check_matrix_residual(method, used_spike, ierr)
            character(len=*), intent(in) :: method
            logical, intent(in) :: used_spike
            integer, intent(out) :: ierr
            real(dp) :: backward_error

            ierr = 0
            call report_matrix_residual(method, backward_error)
            if (backward_error <= s% check_hydro_matrix_residual_tolerance) return

            write(*, '(a,es12.4)') 'Hydro matrix residual exceeds tolerance ', s% check_hydro_matrix_residual_tolerance
            if (.not. used_spike) return

            write(*, '(a)') 'Retrying the hydro matrix solve with whole-matrix banded LU.'
            call solve_banded_mtx(ierr)
            if (ierr /= 0) return
            call report_matrix_residual('banded (residual fallback)', backward_error)
            if (backward_error <= s% check_hydro_matrix_residual_tolerance) return
            write(*, '(a,es12.4)') 'Banded correction also exceeds residual tolerance ', s% check_hydro_matrix_residual_tolerance
            ierr = -1
         end subroutine check_matrix_residual


         subroutine report_matrix_residual(method, backward_error)
            use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
            character(len=*), intent(in) :: method
            real(dp), intent(out) :: backward_error
            real(dp) :: residual(nvar), scale(nvar), row_error
            integer :: k, j, worst_zone, worst_row

            if (.not. all(ieee_is_finite(soln))) then
               backward_error = huge(1d0)
               write(*, '(3a,2(a,i0))') 'Hydro matrix residual ', trim(method), ' nonfinite correction', &
                  ' model ', s% model_number, ' iteration ', iter
               return
            end if

            backward_error = 0d0
            worst_zone = 1
            worst_row = 1
            do k = 1, nz
               ! equ still holds the equations at which J was assembled.
               residual = -equ(:,k) - matmul(dblk(:,:,k), soln(:,k))
               scale = abs(equ(:,k)) + matmul(abs(dblk(:,:,k)), abs(soln(:,k)))
               if (k > 1) then
                  residual = residual - matmul(lblk(:,:,k), soln(:,k-1))
                  scale = scale + matmul(abs(lblk(:,:,k)), abs(soln(:,k-1)))
               end if
               if (k < nz) then
                  residual = residual - matmul(ublk(:,:,k), soln(:,k+1))
                  scale = scale + matmul(abs(ublk(:,:,k)), abs(soln(:,k+1)))
               end if

               do j = 1, nvar
                  if (is_bad(residual(j)) .or. is_bad(scale(j))) then
                     row_error = huge(1d0)
                  else if (scale(j) > 0d0) then
                     row_error = abs(residual(j))/scale(j)
                  else if (residual(j) /= 0d0) then
                     row_error = huge(1d0)
                  else
                     row_error = 0d0
                  end if
                  if (row_error <= backward_error) cycle
                  backward_error = row_error
                  worst_zone = k
                  worst_row = j
               end do
            end do
            write(*, '(a,a,a,es12.4,4(a,i0))') 'Hydro matrix residual ', trim(method), ' max row-wise error ', &
               backward_error, ' model ', s% model_number, ' iteration ', iter, ' zone ', worst_zone, ' row ', worst_row
         end subroutine report_matrix_residual


         subroutine factor_bcyclic_mtx(ierr)
            use star_bcyclic, only: bcyclic_factor
            integer, intent(out) :: ierr
            call bcyclic_factor( &
               s, nvar, nz, lblk1, dblk1, ublk1, lblkF1, dblkF1, ublkF1, ipiv_blk1, &
               B1, row_scale_factors1, col_scale_factors1, &
               equed1, iter, ierr)
         end subroutine factor_bcyclic_mtx


         subroutine solve_bcyclic_mtx(ierr)
            use star_bcyclic, only: bcyclic_solve
            integer, intent(out) :: ierr
            call bcyclic_solve( &
               s, nvar, nz, lblk1, dblk1, ublk1, lblkF1, dblkF1, ublkF1, ipiv_blk1, &
               B1, soln1, row_scale_factors1, col_scale_factors1, equed1, &
               iter, ierr)
         end subroutine solve_bcyclic_mtx


         subroutine solve_banded_mtx(ierr)
            integer, intent(out) :: ierr
            integer :: info, k, i_equ, i_var, irow, jcol, row0, col0, iband

            ierr = 0
            if (.not. associated(band)) then
               if (int(band_ldab,i8)*neq > huge(neq)) then
                  ierr = -1
                  return
               end if
               allocate(band1(1:band_ldab*neq), stat=ierr)
               if (ierr /= 0) return
               band(1:band_ldab,1:neq) => band1(1:band_ldab*neq)
            end if

            band(1:band_ldab,1:neq) = 0d0
            soln1(1:neq) = B1(1:neq)

            do k = 1, nz
               row0 = nvar*(k-1)
               do i_equ = 1, nvar
                  irow = row0 + i_equ

                  do i_var = 1, nvar
                     jcol = row0 + i_var
                     iband = band_diag + irow - jcol
                     if (iband < 1 .or. iband > band_ldab) then
                        write(*,*) 'hydro banded matrix entry outside band', &
                           irow, jcol, iband, band_ldab
                        ierr = -1
                        return
                     end if
                     band(iband,jcol) = dblk(i_equ,i_var,k)
                  end do

                  if (k > 1) then
                     col0 = nvar*(k-2)
                     do i_var = 1, nvar
                        jcol = col0 + i_var
                        iband = band_diag + irow - jcol
                        if (iband < 1 .or. iband > band_ldab) then
                           write(*,*) 'hydro banded matrix entry outside band', &
                              irow, jcol, iband, band_ldab
                           ierr = -1
                           return
                        end if
                        band(iband,jcol) = lblk(i_equ,i_var,k)
                     end do
                  end if

                  if (k < nz) then
                     col0 = nvar*k
                     do i_var = 1, nvar
                        jcol = col0 + i_var
                        iband = band_diag + irow - jcol
                        if (iband < 1 .or. iband > band_ldab) then
                           write(*,*) 'hydro banded matrix entry outside band', &
                              irow, jcol, iband, band_ldab
                           ierr = -1
                           return
                        end if
                        band(iband,jcol) = ublk(i_equ,i_var,k)
                     end do
                  end if
               end do
            end do

            call DGBTRF(neq, neq, band_kl, band_ku, band, band_ldab, ipiv1, info)
            if (info /= 0) then
               write(*,*) 'hydro banded DGBTRF failed', info
               ierr = info
               return
            end if

            call DGBTRS('N', neq, band_kl, band_ku, 1, band, band_ldab, &
               ipiv1, soln1, neq, info)
            if (info /= 0) then
               write(*,*) 'hydro banded DGBTRS failed', info
               ierr = info
               return
            end if

         end subroutine solve_banded_mtx


         subroutine test_cell_partials(s, k, save_dx, save_equ, ierr)
            use star_utils, only: lookup_nameofvar, lookup_nameofequ
            type (star_info), pointer :: s
            integer, intent(in) :: k
            real(dp), pointer, dimension(:,:) :: save_dx, save_equ
            integer, intent(out) :: ierr
            integer :: i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index
            include 'formats'
            ierr = 0
            write(*,'(A)')
            i_equ = lookup_nameofequ(s, s% solver_test_partials_equ_name)
            if (i_equ == 0 .and. len_trim(s% solver_test_partials_equ_name) > 0) then
               if (s% solver_test_partials_equ_name == 'lnE') then  ! testing eos
                  i_equ = -1
               else if (s% solver_test_partials_equ_name == 'eps_nuc') then
                  i_equ = -2
               else if (s% solver_test_partials_equ_name == 'opacity') then
                  i_equ = -3
               else if (s% solver_test_partials_equ_name == 'lnP') then
                  i_equ = -4
               else if (s% solver_test_partials_equ_name == 'non_nuc_neu') then
                  i_equ = -5
               else if (s% solver_test_partials_equ_name == 'gradT') then
                  i_equ = -6
               else if (s% solver_test_partials_equ_name == 'mlt_vc') then
                  i_equ = -7
               else if (s% solver_test_partials_equ_name == 'grad_ad') then
                  i_equ = -8
               end if
            else if (i_equ /= 0) then
               write(*,1) 'equ name ' // trim(s% solver_test_partials_equ_name)
            end if
            i_var = lookup_nameofvar(s, s% solver_test_partials_var_name)
            if (i_var /= 0) write(*,1) 'var name ' // trim(s% solver_test_partials_var_name)
            if (i_var > s% nvar_hydro) then  ! get index in xa
               i_var_xa_index = i_var - s% nvar_hydro
            else
               i_var_xa_index = 0
            end if
            i_var_sink = lookup_nameofvar(s, s% solver_test_partials_sink_name)
            i_var_sink_xa_index  = 0
            if (i_var_sink > 0 .and. i_var > s% nvar_hydro) then
               write(*,1) 'sink name ' // trim(s% solver_test_partials_sink_name)
               if (i_var_sink > s% nvar_hydro) then  ! get index in xa
                  i_var_sink_xa_index = i_var_sink - s% nvar_hydro
               else
                  write(*,*) 'ERROR: sink name must be a chem name for the current net'
                  ierr = -1
                  return
               end if
            end if
            if (s% solver_test_partials_equ_name == 'all') then
               do i_equ = 1, s% nvar_hydro
                  call test_equ_partials(s, &
                     i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                     k, save_dx, save_equ, ierr)
                  if (ierr /= 0) call mesa_error(__FILE__,__LINE__,'failed solver_test_partials')
               end do
            else
               call test_equ_partials(s, &
                  i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                  k, save_dx, save_equ, ierr)
               if (ierr /= 0) call mesa_error(__FILE__,__LINE__,'failed solver_test_partials')
            end if
         end subroutine test_cell_partials


         subroutine test_equ_partials(s, &
               i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               k, save_dx, save_equ, ierr)
            type (star_info), pointer :: s
            integer, intent(in) :: &
               i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, k
            real(dp), pointer, dimension(:,:) :: save_dx, save_equ
            integer, intent(out) :: ierr
            integer :: i, j_var_xa_index, j_var_sink_xa_index
            include 'formats'
            if (i_equ /= 0) then
               if (s% solver_test_partials_var_name == 'all') then
                  do i = 1, s% nvar_hydro
                     call test3_partials(s, &
                        i_equ, i, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                        k, save_dx, save_equ, ierr)
                     if (ierr /= 0) call mesa_error(__FILE__,__LINE__,'failed solver_test_partials')
                     write(*,'(A)')
                  end do
               else if (i_var == 0) then
                  write(*,*) 'failed to recognize variable name'
               else
                  call test3_partials(s, &
                     i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                     k, save_dx, save_equ, ierr)
                  if (ierr /= 0) call mesa_error(__FILE__,__LINE__,'failed solver_test_partials')
               end if
            else  ! i_equ == 0
               if (i_var /= 0) then
                  call test1_partial(s, &
                     i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                     k, 0, s% solver_test_partials_dval_dx, save_dx, save_equ, ierr)
               else  ! i_var == 0
                  if (s% solver_test_partials_var <= 0) then
                     write(*,2) 'need to set solver_test_partials_var', s% solver_test_partials_var
                     write(*,2) 'for solver_test_partials_k', s% solver_test_partials_k
                     call mesa_error(__FILE__,__LINE__,'failed solver_test_partials')
                  end if
                  if (s% solver_test_partials_var > s% nvar_hydro) then
                     j_var_xa_index = s% solver_test_partials_var - s% nvar_hydro
                     if (s% solver_test_partials_dx_sink > s% nvar_hydro) then
                        j_var_sink_xa_index = s% solver_test_partials_dx_sink - s% nvar_hydro
                     else
                        write(*,*) 'set solver_test_partials_dx_sink to variable index, not to xa index', &
                           s% solver_test_partials_dx_sink
                        call mesa_error(__FILE__,__LINE__,'failed solver_test_partials')
                     end if
                  else
                     j_var_xa_index = 0
                     j_var_sink_xa_index = 0
                  end if
                  call test1_partial(s, &
                     i_equ, s% solver_test_partials_var, s% solver_test_partials_dx_sink, &
                     j_var_xa_index, j_var_sink_xa_index, &
                     k, 0, s% solver_test_partials_dval_dx, save_dx, save_equ, ierr)
               end if
               if (ierr /= 0) call mesa_error(__FILE__,__LINE__,'failed solver_test_partials')
            end if
            write(*,'(A)')
         end subroutine test_equ_partials


         subroutine get_lnE_partials(s, &
               k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               dvardx0_m1, dvardx0_00, dvardx0_p1)
            use eos_def, only: i_lnE
            type (star_info), pointer :: s
            integer, intent(in) :: k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index
            real(dp), intent(out) :: dvardx0_m1, dvardx0_00, dvardx0_p1
            dvardx0_m1 = 0d0; dvardx0_00 = 0d0; dvardx0_p1 = 0d0
            if (i_var_xa_index > 0) then
               dvardx0_00 = s% d_eos_dxa(i_lnE,i_var_xa_index,k) - &
                        s% d_eos_dxa(i_lnE,i_var_sink_xa_index,k)
            else if (i_var == s% i_lnd) then
               dvardx0_00 = s% dE_dRho_for_partials(k)*s% rho(k)/s% energy(k)
            else if (i_var == s% i_lnT) then
               dvardx0_00 = s% Cv_for_partials(k)*s% T(k)/s% energy(k)
            end if
         end subroutine get_lnE_partials


         subroutine get_lnP_partials(s, &
               k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               dvardx0_m1, dvardx0_00, dvardx0_p1)
            use eos_def, only: i_lnPgas
            type (star_info), pointer :: s
            integer, intent(in) :: k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index
            real(dp), intent(out) :: dvardx0_m1, dvardx0_00, dvardx0_p1
            dvardx0_m1 = 0d0; dvardx0_00 = 0d0; dvardx0_p1 = 0d0
            if (i_var_xa_index > 0) then
               dvardx0_00 = s% Pgas(k)/s% Peos(k) * &
                  (s% d_eos_dxa(i_lnPgas,i_var_xa_index,k) - s% d_eos_dxa(i_lnPgas,i_var_sink_xa_index,k))
            else if (i_var == s% i_lnd) then
               dvardx0_00 = s% chiRho_for_partials(k)
            else if (i_var == s% i_lnT) then
               dvardx0_00 = s% chiT_for_partials(k)
            end if
         end subroutine get_lnP_partials


         subroutine get_grad_ad_partials(s, &
               k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               dvardx0_m1, dvardx0_00, dvardx0_p1)
            use eos_def, only: i_grad_ad
            type (star_info), pointer :: s
            integer, intent(in) :: k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index
            real(dp), intent(out) :: dvardx0_m1, dvardx0_00, dvardx0_p1
            dvardx0_m1 = 0d0; dvardx0_00 = 0d0; dvardx0_p1 = 0d0
            if (i_var_xa_index > 0) then
               dvardx0_00 = &
                  (s% d_eos_dxa(i_grad_ad,i_var_xa_index,k) - s% d_eos_dxa(i_grad_ad,i_var_sink_xa_index,k))
            else if (i_var == s% i_lnd) then
               dvardx0_00 = s% d_eos_dlnd(i_grad_ad,k)
            else if (i_var == s% i_lnT) then
               dvardx0_00 = s% d_eos_dlnT(i_grad_ad,k)
            end if
         end subroutine get_grad_ad_partials


         subroutine get_eps_nuc_partials(s, &
               k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               dvardx0_m1, dvardx0_00, dvardx0_p1)
            type (star_info), pointer :: s
            integer, intent(in) :: k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index
            real(dp), intent(out) :: dvardx0_m1, dvardx0_00, dvardx0_p1
            dvardx0_m1 = 0d0; dvardx0_00 = 0d0; dvardx0_p1 = 0d0
            if (i_var > s% nvar_hydro) then
               dvardx0_00 = s% d_epsnuc_dx(i_var_xa_index,k) - s% d_epsnuc_dx(i_var_sink_xa_index,k)
            else if (i_var == s% i_lnd) then
               dvardx0_00 = s% d_epsnuc_dlnd(k)
            else if (i_var == s% i_lnT) then
               dvardx0_00 = s% d_epsnuc_dlnT(k)
            end if
         end subroutine get_eps_nuc_partials


         subroutine get_non_nuc_neu_partials(s, &
               k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               dvardx0_m1, dvardx0_00, dvardx0_p1)
            type (star_info), pointer :: s
            integer, intent(in) :: k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index
            real(dp), intent(out) :: dvardx0_m1, dvardx0_00, dvardx0_p1
            dvardx0_m1 = 0d0; dvardx0_00 = 0d0; dvardx0_p1 = 0d0
            if (i_var > s% nvar_hydro) then
               dvardx0_00 = 0d0
            else if (i_var == s% i_lnd) then
               dvardx0_00 = s% d_nonnucneu_dlnd(k)
            else if (i_var == s% i_lnT) then
               dvardx0_00 = s% d_nonnucneu_dlnT(k)
            end if
         end subroutine get_non_nuc_neu_partials


         subroutine get_gradT_partials(s, &
               k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               dvardx0_m1, dvardx0_00, dvardx0_p1)
            type (star_info), pointer :: s
            integer, intent(in) :: k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index
            real(dp), intent(out) :: dvardx0_m1, dvardx0_00, dvardx0_p1
            dvardx0_m1 = 0d0; dvardx0_00 = 0d0; dvardx0_p1 = 0d0
            if (i_var > s% nvar_hydro) then
               dvardx0_00 = 0d0
            else if (i_var == s% i_lnd) then
               dvardx0_m1 = s% gradT_ad(k)%d1Array(i_lnd_m1)
               dvardx0_00 = s% gradT_ad(k)%d1Array(i_lnd_00)
            else if (i_var == s% i_lnT) then
               dvardx0_m1 = s% gradT_ad(k)%d1Array(i_lnT_m1)
               dvardx0_00 = s% gradT_ad(k)%d1Array(i_lnT_00)
            else if (i_var == s% i_lnR) then
               dvardx0_00 = s% gradT_ad(k)%d1Array(i_lnR_00)
            else if (i_var == s% i_lum) then
               dvardx0_00 = s% gradT_ad(k)%d1Array(i_L_00)
            else if (i_var == s% i_w_div_wc) then
               dvardx0_00 = s% gradT_ad(k)%d1Array(i_w_00)
            end if
         end subroutine get_gradT_partials


         subroutine get_mlt_vc_partials(s, &
               k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               dvardx0_m1, dvardx0_00, dvardx0_p1)
            type (star_info), pointer :: s
            integer, intent(in) :: k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index
            real(dp), intent(out) :: dvardx0_m1, dvardx0_00, dvardx0_p1
            dvardx0_m1 = 0d0; dvardx0_00 = 0d0; dvardx0_p1 = 0d0
            if (i_var > s% nvar_hydro) then
               dvardx0_00 = 0d0
            else if (i_var == s% i_lnd) then
               dvardx0_m1 = s% mlt_vc_ad(k)%d1Array(i_lnd_m1)
               dvardx0_00 = s% mlt_vc_ad(k)%d1Array(i_lnd_00)
            else if (i_var == s% i_lnT) then
               dvardx0_m1 = s% mlt_vc_ad(k)%d1Array(i_lnT_m1)
               dvardx0_00 = s% mlt_vc_ad(k)%d1Array(i_lnT_00)
            else if (i_var == s% i_lnR) then
               dvardx0_00 = s% mlt_vc_ad(k)%d1Array(i_lnR_00)
            else if (i_var == s% i_lum) then
               dvardx0_00 = s% mlt_vc_ad(k)%d1Array(i_L_00)
            end if
         end subroutine get_mlt_vc_partials


         subroutine get_opacity_partials(s, &
               k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               dvardx0_m1, dvardx0_00, dvardx0_p1)
            type (star_info), pointer :: s
            integer, intent(in) :: k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index
            real(dp), intent(out) :: dvardx0_m1, dvardx0_00, dvardx0_p1
            dvardx0_m1 = 0d0; dvardx0_00 = 0d0; dvardx0_p1 = 0d0
            if (i_var > s% nvar_hydro) then
               dvardx0_00 = 0d0  ! s% d_opacity_dx(i_var_xa_index,k) - s% d_opacity_dx(i_var_sink_xa_index,k)
            else if (i_var == s% i_lnd) then
               dvardx0_00 = s% d_opacity_dlnd(k)
            else if (i_var == s% i_lnT) then
               dvardx0_00 = s% d_opacity_dlnT(k)
            end if
         end subroutine get_opacity_partials


         subroutine test3_partials(s, &
               i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               k, save_dx, save_equ, ierr)
            type (star_info), pointer :: s
            integer, intent(in) :: &
               i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, k
            real(dp), pointer, dimension(:,:) :: save_dx, save_equ
            integer, intent(out) :: ierr
            real(dp) :: dvardx0_m1, dvardx0_00, dvardx0_p1
            dvardx0_m1 = 0d0
            dvardx0_00 = 0d0
            dvardx0_p1 = 0d0
            if (i_equ > 0) then
               if (i_var > s% nvar_hydro) then  ! testing abundance
                  if (k > 1) dvardx0_m1 = &
                     s% lblk(i_equ,i_var,k)/s% x_scale(i_var,k-1) - s% lblk(i_equ,i_var_sink,k)/s% x_scale(i_var_sink,k-1)
                  dvardx0_00 = &
                     s% dblk(i_equ,i_var,k)/s% x_scale(i_var,k) - s% dblk(i_equ,i_var_sink,k)/s% x_scale(i_var_sink,k)
                  if (k < s% nz) dvardx0_p1 = &
                     s% ublk(i_equ,i_var,k)/s% x_scale(i_var,k+1) - s% ublk(i_equ,i_var_sink,k)/s% x_scale(i_var_sink,k+1)
               else
                  if (k > 1) dvardx0_m1 = s% lblk(i_equ,i_var,k)/s% x_scale(i_var,k-1)
                  dvardx0_00 = s% dblk(i_equ,i_var,k)/s% x_scale(i_var,k)
                  if (k < s% nz) dvardx0_p1 = s% ublk(i_equ,i_var,k)/s% x_scale(i_var,k+1)
               end if
            else if (i_equ == -1) then  ! 'lnE'
               call get_lnE_partials(s, &
                  k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                  dvardx0_m1, dvardx0_00, dvardx0_p1)
            elseif (i_equ == -2) then  ! 'eps_nuc'
               call get_eps_nuc_partials(s, &
                  k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                  dvardx0_m1, dvardx0_00, dvardx0_p1)
            else if (i_equ == -3) then  ! 'opacity'
               call get_opacity_partials(s, &
                  k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                  dvardx0_m1, dvardx0_00, dvardx0_p1)
            else if (i_equ == -4) then  ! 'lnP'
               call get_lnP_partials(s, &
                  k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                  dvardx0_m1, dvardx0_00, dvardx0_p1)
            else if (i_equ == -5) then  ! 'non_nuc_neu'
               call get_non_nuc_neu_partials(s, &
                  k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                  dvardx0_m1, dvardx0_00, dvardx0_p1)
            else if (i_equ == -6) then  ! 'gradT'
               call get_gradT_partials(s, &
                  k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                  dvardx0_m1, dvardx0_00, dvardx0_p1)
            else if (i_equ == -7) then  ! 'mlt_vc'
               call get_mlt_vc_partials(s, &
                  k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                  dvardx0_m1, dvardx0_00, dvardx0_p1)
            else if (i_equ == -8) then  ! 'grad_ad'
               call get_grad_ad_partials(s, &
                  k, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                  dvardx0_m1, dvardx0_00, dvardx0_p1)
            end if
            if (k > 1) then
               call test1_partial(s, &
                  i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                  k, -1, dvardx0_m1, save_dx, save_equ, ierr)
               if (ierr /= 0) call mesa_error(__FILE__,__LINE__,'test3_partials')
            end if
            call test1_partial(s, &
               i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               k, 0, dvardx0_00, save_dx, save_equ, ierr)
            if (ierr /= 0) call mesa_error(__FILE__,__LINE__,'test3_partials')
            if (k < s% nz) then
               call test1_partial(s, &
                  i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                  k, 1, dvardx0_p1, save_dx, save_equ, ierr)
               if (ierr /= 0) call mesa_error(__FILE__,__LINE__,'test3_partials')
            end if
         end subroutine test3_partials


         subroutine test1_partial(s, &
               i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               k, k_off, dvardx_0, save_dx, save_equ, ierr)
            use chem_def, only: chem_isos
            type (star_info), pointer :: s
            integer, intent(in) :: &
               i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, k, k_off
            real(dp), intent(in) :: dvardx_0
            real(dp), pointer, dimension(:,:) :: save_dx, save_equ
            character (len=3) :: k_off_str
            integer, intent(out) :: ierr
            character (len = 32) :: equ_str
            real(dp) :: dx_0, err, dvardx, xdum, uncertainty
            include 'formats'
            ierr = 0

            if (i_var > s% nvar_hydro) then  ! testing abundance
               dx_0 = s% solver_test_partials_dx_0 * &
                  max(abs(s% xa_start(i_var_xa_index,k) + s% solver_dx(i_var,k)), &
                      abs(s% xa_start(i_var_xa_index,k)), &
                      1d-99)
               write(*,1) 'var name ' // chem_isos% name(s% chem_id(i_var_xa_index))
               write(*,1) 'sink name ' // chem_isos% name(s% chem_id(i_var_sink_xa_index))
            else
               dx_0 = s% solver_test_partials_dx_0 * &
                  max(abs(s% xh_start(i_var,k) + s% solver_dx(i_var,k)), &
                      abs(s% xh_start(i_var,k)))
               if (dx_0 == 0d0) dx_0 = s% solver_test_partials_dx_0
            end if
            dvardx = dfridr(s, &
               i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               k, k_off, dx_0, save_dx, err)
            if (dvardx == 0d0 .and. abs(dvardx_0) < 1d-14) then
               xdum = 0d0
            else if (dvardx_0 == 0d0 .and. abs(dvardx) < 1d-14) then
               xdum = 0d0
            else if (dvardx == 0d0 .or. dvardx_0 == 0d0) then
               xdum = 1d0
            else
               xdum = abs(dvardx - dvardx_0)/min(abs(dvardx),abs(dvardx_0))
            end if
            if (ierr /= 0) then
               write(*,*) 'test1_partial failed'
               call mesa_error(__FILE__,__LINE__,'setmatrix')
            end if
            if (i_equ /= 0) then
               if (k_off == 0) then
                  k_off_str = ')  '
               else if (k_off == -1) then
                  k_off_str = '-1)'
               else if (k_off == 1) then
                  k_off_str = '+1)'
               end if
               if (dvardx /= 0d0) then
                  uncertainty = abs(err/dvardx)
               else
                  uncertainty = 0d0
               end if
               if (xdum > 1d-5 .and. uncertainty < 1d-6) then
                  write(*, '(a5,1x)', advance='no') '*****'
               else if (uncertainty > 1d-7) then
                  write(*, '(a5,1x)', advance='no') '?????'
               else
                  write(*, '(6x)', advance='no')
               end if
               if (i_equ > 0) then
                  equ_str = s% nameofequ(i_equ)
               else if (i_equ == -1) then
                  equ_str = 'lnE'
               else if (i_equ == -2) then
                  equ_str = 'eps_nuc'
               else if (i_equ == -3) then
                  equ_str = 'opacity'
               else if (i_equ == -4) then
                  equ_str = 'lnP'
               else if (i_equ == -5) then
                  equ_str = 'non_nuc_neu'
               else if (i_equ == -6) then
                  equ_str = 'gradT'
               else if (i_equ == -7) then
                  equ_str = 'mlt_vc'
               else if (i_equ == -8) then
                  equ_str = 'grad_ad'
               else
                  equ_str = 'unknown'
               end if
               write(*,'(a25,3x,i5,4x,a,f12.5,4x,a,f12.5,99(4x,a,1pe22.12))') &
                  'd_' // trim(equ_str) // '(k)/d_' // trim(s% nameofvar(i_var)) // &
                  '(k' // trim(k_off_str), &
                  k, 'lg rel diff', safe_log10(xdum), 'lg uncertainty', safe_log10(uncertainty), &
                  'Analytic', dvardx_0, 'Numeric', dvardx
!               write(*,'(a70,2x,i5,f10.3,3x,a,f10.3,99(3x,a,1pe26.16))') &
!                  'log dfridr rel_diff partials wrt  '  // trim(s% nameofvar(i_var)) // &
!                  '(k' // k_off_str // ' of ' // trim(equ_str) // '(k)', &
!                  k, safe_log10(xdum), 'log uncertainty', safe_log10(uncertainty), &
!                  'analytic', dvardx_0, 'numeric', dvardx, &
!                  'analytic/numeric', abs(dvardx_0)/max(1d-99,abs(dvardx))

            else
               write(*,'(A)')
               write(*,1) 'analytic and numeric partials wrt ' // trim(s% nameofvar(i_var)), &
                  dvardx_0, dvardx
               write(*,1) 'log dfridr relative uncertainty for numeric partial', &
                  safe_log10(err/max(1d-99,abs(dvardx)))
               if (dvardx_0 /= 0d0) write(*,1) 'rel_diff', xdum
            end if
         end subroutine test1_partial


         real(dp) function dfridr_func(s, &
               i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               k, k_off, delta_x, save_dx) result(val)
            type (star_info), pointer :: s
            integer, intent(in) :: &
               i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, k, k_off
            real(dp), intent(in) :: delta_x
            real(dp), pointer, dimension(:,:) :: save_dx
            include 'formats'
            s% solver_dx(i_var,k+k_off) = save_dx(i_var,k+k_off) + delta_x
            if (i_var_xa_index > 0) then  ! changing abundance
               !write(*,2) 'new dx, x for abundance', i_var, &
               !     dx(i_var,k+k_off), s% xa(i_var - s% nvar_hydro,k+k_off)
               if (i_var_sink_xa_index <= 0 .or. i_var_sink_xa_index > s% species) then
                  write(*,2) 'bad i_var_sink_xa_index', i_var_sink_xa_index
                  call mesa_error(__FILE__,__LINE__,'star_solver dfridr_func')
               end if
               s% solver_dx(i_var_sink,k+k_off) = save_dx(i_var_sink,k+k_off) - delta_x
            end if
            call do_equations(ierr)
            if (ierr /= 0) then
               !exit
               write(*,3) 'call eval_equations failed in dfridr_func'
               call mesa_error(__FILE__,__LINE__,'setmatrix')
            end if
            if (i_equ > 0) then
               val = equ(i_equ,k)  ! testing partial of residual for cell k equation
            else if (i_equ == 0) then
               val = s% solver_test_partials_val
            else if (i_equ == -1) then
               val = s% lnE(k)
            else if (i_equ == -2) then
               val = s% eps_nuc(k)
            else if (i_equ == -3) then
               val = s% opacity(k)
            else if (i_equ == -4) then
               val = s% lnPeos(k)
            else if (i_equ == -5) then
               val = s% non_nuc_neu(k)
            else if (i_equ == -6) then
               val = s% gradT(k)
            else if (i_equ == -7) then
               val = s% mlt_vc(k)
            else if (i_equ == -8) then
               val = s% grada(k)
            else
               val = 0d0
            end if
            s% solver_dx(i_var,k+k_off) = save_dx(i_var,k+k_off)
            if (i_var_sink > 0) &  ! restore sink abundance
               s% solver_dx(i_var_sink,k+k_off) = save_dx(i_var_sink,k+k_off)
         end function dfridr_func


         real(dp) function dfridr(s, &
               i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               k, k_off, hx, save_dx, err)
            type (star_info), pointer :: s
            integer, intent(in) :: &
               i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, k, k_off
            real(dp), intent(in) :: hx
            real(dp), pointer, dimension(:,:) :: save_dx
            real(dp), intent(out) :: err
            !  this routine returns the first derivative of a function func(x)
            !  at the point x, by ridders method of polynomial extrapolation.
            !  value hx is the initial step size;
            !  it should be an increment for which func changes substantially.
            !  an estimate of the error in the first derivative is returned in err.
            integer, parameter :: ntab = 20
            integer :: i,j
            real(dp) :: errt,fac,hh,a(ntab,ntab),f1,f2
            real(dp), parameter :: con2=2d0, con=sqrt(con2), big=1d50, safe=2d0
            include 'formats'
            dfridr = 0d0
            hh = hx
            ! 2nd order central difference
            f1 = dfridr_func(s, &
               i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               k, k_off, hh, save_dx)
            !write(*,2) 'f1', 1, f1, save_dx(i_var,k) + hh
            f2 = dfridr_func(s, &
               i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
               k, k_off, -hh, save_dx)
            !write(*,2) 'f2', 1, f2, save_dx(i_var,k) - hh
            a(1,1) = (f1 - f2)/(2d0*hh)
            !write(*,2) 'dfdx', 1, a(1,1), &
            !   hh, (save_dx(s% solver_test_partials_var,s% solver_test_partials_k) + hh)/ln10, &
            !   save_dx(s% solver_test_partials_var,s% solver_test_partials_k)/ln10
            err = big
            ! successive columns in the neville tableu will go to smaller stepsizes
            ! and higher orders of extrapolation
            do i=2,ntab
               hh = hh/con
               f1 = dfridr_func(s, &
                  i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                  k, k_off, hh, save_dx)
               !write(*,2) 'f1', i, f1, save_dx(i_var,k) + hh
               f2 = dfridr_func(s, &
                  i_equ, i_var, i_var_sink, i_var_xa_index, i_var_sink_xa_index, &
                  k, k_off, -hh, save_dx)
               !write(*,2) 'f2', i, f2, save_dx(i_var,k) - hh
               a(1,i) = (f1 - f2)/(2d0*hh)
               !write(*,2) 'dfdx', i, a(1,i), &
               !   hh, (save_dx(s% solver_test_partials_var,s% solver_test_partials_k) + hh)/ln10, &
               !   save_dx(s% solver_test_partials_var,s% solver_test_partials_k)/ln10
               ! compute extrapolations of various orders; the error strategy is to compare
               ! each new extrapolation to one order lower but both at the same stepsize
               ! and at the previous stepsize
               fac = con2
               do j=2,i
                  a(j,i) = (a(j-1,i)*fac - a(j-1,i-1))/(fac-1d0)
                  fac = con2*fac
                  errt = max(abs(a(j,i)-a(j-1,i)),abs(a(j,i)-a(j-1,i-1)))
                  if (errt <= err) then
                     err = errt
                     dfridr = a(j,i)
                     !write(*,1) 'dfridr', err/dfridr
                  end if
               end do
               ! if higher order is worse by a significant factor safe, then bail
               if (abs(a(i,i) - a(i-1,i-1)) >= safe*err) then
                  !write(*,1) 'higher order is worse'
                  return
               end if
            end do
         end function dfridr


         subroutine set_xtras(x,num_xtra)
            real(dp) :: x(:,:)
            integer, intent(in) :: num_xtra
            integer :: k
            include 'formats'
            if (.not. s% u_flag) then
               x(1,1:nz) = 0
               x(2,1:nz) = 0
               return
            end if
            do k=1,nz
               x(1,k) = s% u_face_ad(k)%val
               if (is_bad_num(x(1,k))) then
                  write(*,2) 'exit_setmatrix x(1,k)', k, x(1,k)
                  stop
               end if
            end do
            do k=1,nz
               x(2,k) = s% P_face_ad(k)%val
               if (is_bad_num(x(2,k))) then
                  write(*,2) 'exit_setmatrix x(2,k)', k, x(2,k)
                  stop
               end if
            end do
         end subroutine set_xtras


         subroutine store_mix_type_str(str, integer_string, i, k)
            character (len=5) :: str
            character (len=10) :: integer_string
            integer, intent(in) :: i, k
            integer :: mix_type, j
            if (k < 1 .or. k > s% nz) then
               str(i:i) = 'x'
               return
            end if
            mix_type = s% mixing_type(k)
            if (mix_type < 10) then
               j = mix_type+1
               str(i:i) = integer_string(j:j)
            else
               str(i:i) = '?'
            end if
         end subroutine store_mix_type_str


         subroutine save_rsp2_flux_state
            integer :: k, i_equ

            i_equ = s% i_rsp2_flux
            rsp2_flux_dx = s% solver_dx(1:nvar,1:nz)
            rsp2_flux_resid = equ(i_equ,1:nz)
            rsp2_flux_Y = s% Y_face(1:nz)
            rsp2_flux_gradL = s% gradL(1:nz)
            rsp2_flux_Peos = s% Peos(1:nz)
            rsp2_flux_T = s% T(1:nz)
            rsp2_flux_L(1,:) = s% L(1:nz)
            rsp2_flux_L(2,:) = s% Lr(1:nz)
            rsp2_flux_L(3,:) = s% Lc(1:nz)
            rsp2_flux_L(4,:) = s% Lt(1:nz)
            if (rsp2_flux_equ_iter == 0) then
               rsp2_flux_scale = max(1d0, abs(s% L(1:nz)), 1d-3*maxval(abs(s% L(1:nz))))
            else
               rsp2_flux_scale = max(1d0, abs(s% L_start(1:nz)), 1d-3*maxval(abs(s% L_start(1:nz))))
            end if
            ! Save the assembled, column-scaled row before matrix factorization.
            do k=2,nz
               rsp2_flux_jac(:,-1,k) = lblk(i_equ,:,k)
               rsp2_flux_jac(:,0,k) = dblk(i_equ,:,k)
               if (k < nz) rsp2_flux_jac(:,1,k) = ublk(i_equ,:,k)
            end do
         end subroutine save_rsp2_flux_state


         subroutine save_rsp2_flux_correction
            integer :: k

            rsp2_flux_dY = soln(s% i_Y,1:nz)*s% x_scale(s% i_Y,1:nz)
            do k=2,nz
               rsp2_flux_linear(k) = rsp2_flux_resid(k) + dot_product(rsp2_flux_jac(:,0,k),soln(:,k)) + &
                  dot_product(rsp2_flux_jac(:,-1,k),soln(:,k-1))
               if (k < nz) rsp2_flux_linear(k) = rsp2_flux_linear(k) + &
                  dot_product(rsp2_flux_jac(:,1,k),soln(:,k+1))
            end do
         end subroutine save_rsp2_flux_correction


         subroutine report_rsp2_flux_trial(coeff, eval_ierr)
            real(dp), intent(in) :: coeff
            integer, intent(in) :: eval_ierr
            integer :: k, j, indices(2)
            real(dp) :: delta_scaled(nvar,nz), dR(nvar), L_scale, scale_ratio, R_predicted
            character(len=*), parameter :: fmt = '(a,6(1x,i0),*(1x,es24.16e3))'

            if (eval_ierr /= 0) then
               write(*,'(a,5(1x,i0),2(1x,es24.16e3),1x,a)') 'RSP2_flux_trial_failed', &
                  s% model_number, s% solver_call_number, iter, s% solver_adjust_iter, eval_ierr, &
                  coeff, s% dt, trim(s% retry_message)
               return
            end if
            indices(1) = 1 + maxloc(abs(rsp2_flux_resid(2:nz)),dim=1)
            indices(2) = 1 + maxloc(abs(equ(s% i_rsp2_flux,2:nz)),dim=1)
            delta_scaled = (s% solver_dx(1:nvar,1:nz) - rsp2_flux_dx)/s% x_scale(1:nvar,1:nz)
            do j=1,2
               if (j == 2 .and. indices(2) == indices(1)) cycle
               k = indices(j)
               L_scale = max(1d0, abs(s% L_start(k)), 1d-3*maxval(abs(s% L_start(1:nz))))
               scale_ratio = rsp2_flux_scale(k)/L_scale
               dR = rsp2_flux_jac(:,0,k)*delta_scaled(:,k) + &
                  rsp2_flux_jac(:,-1,k)*delta_scaled(:,k-1)
               if (k < nz) dR = dR + rsp2_flux_jac(:,1,k)*delta_scaled(:,k+1)
               R_predicted = (rsp2_flux_resid(k) + sum(dR))*scale_ratio
               write(*,fmt) 'RSP2_flux_residual', s% model_number, s% solver_call_number, &
                  iter, s% solver_adjust_iter, k, s% retry_cnt, coeff, s% dt, &
                  rsp2_flux_resid(k), equ(s% i_rsp2_flux,k), R_predicted, rsp2_flux_linear(k)*scale_ratio, &
                  rsp2_flux_scale(k), L_scale, rsp2_flux_resid(k)*rsp2_flux_scale(k), &
                  equ(s% i_rsp2_flux,k)*L_scale, tol_max_residual
               write(*,fmt) 'RSP2_flux_Y', s% model_number, s% solver_call_number, &
                  iter, s% solver_adjust_iter, k, s% retry_cnt, &
                  s% xh_start(s% i_Y,k), rsp2_flux_Y(k), s% Y_face(k), s% x_scale(s% i_Y,k), &
                  rsp2_flux_dY(k), coeff*soln(s% i_Y,k)*s% x_scale(s% i_Y,k), s% Y_face(k)-rsp2_flux_Y(k), &
                  rsp2_flux_jac(s% i_Y,0,k)/s% x_scale(s% i_Y,k)*scale_ratio, &
                  rsp2_flux_gradL(k), s% gradL(k), s% gradT(k)
               write(*,fmt) 'RSP2_flux_before', s% model_number, s% solver_call_number, &
                  iter, s% solver_adjust_iter, k, s% retry_cnt, rsp2_flux_L(:,k), &
                  rsp2_flux_Peos(k-1), rsp2_flux_Peos(k), rsp2_flux_T(k-1), rsp2_flux_T(k), &
                  s% dq(k-1), s% dq(k)
               write(*,fmt) 'RSP2_flux_after', s% model_number, s% solver_call_number, &
                  iter, s% solver_adjust_iter, k, s% retry_cnt, &
                  s% L(k), s% Lr(k), s% Lc(k), s% Lt(k), s% Peos(k-1), s% Peos(k), &
                  s% T(k-1), s% T(k), s% dq(k-1), s% dq(k)
               write(*,fmt) 'RSP2_flux_dR', s% model_number, s% solver_call_number, &
                  iter, s% solver_adjust_iter, k, s% retry_cnt, dR*scale_ratio
            end do
         end subroutine report_rsp2_flux_trial


         subroutine write_msg(msg)
            use const_def, only: secyer
            character(*)  :: msg

            integer :: k
            character (len=64) :: max_resid_str, max_corr_str
            character (len=5) :: max_resid_mix_type_str, max_corr_mix_type_str
            character (len=10) :: integer_string
            include 'formats'

            if (.not. dbg_msg) return

            if (max_resid_j < 0) then
               call sizequ(s, nvar, residual_norm, max_residual, max_resid_k, max_resid_j, ierr)
            end if

            if (max_resid_j > 0) then
               write(max_resid_str,*) 'max resid ' // trim(s% nameofequ(max_resid_j))
            else
               max_resid_str = ''
            end if

            if (max_corr_j < 0) then
               call sizeB(s, nvar, B, &
                  max_correction, correction_norm, max_corr_k, max_corr_j, ierr)
            end if

            if (max_corr_j > 0) then
               write(max_corr_str,*) 'max corr ' // trim(s% nameofvar(max_corr_j))
            else
               max_corr_str = ''
            end if

            integer_string = '0123456789'
            k = max_corr_k
            call store_mix_type_str(max_corr_mix_type_str, integer_string, 1, k-2)
            call store_mix_type_str(max_corr_mix_type_str, integer_string, 2, k-1)
            call store_mix_type_str(max_corr_mix_type_str, integer_string, 3, k)
            call store_mix_type_str(max_corr_mix_type_str, integer_string, 4, k+1)
            call store_mix_type_str(max_corr_mix_type_str, integer_string, 5, k+2)

            k = max_resid_k
            call store_mix_type_str(max_resid_mix_type_str, integer_string, 1, k-2)
            call store_mix_type_str(max_resid_mix_type_str, integer_string, 2, k-1)
            call store_mix_type_str(max_resid_mix_type_str, integer_string, 3, k)
            call store_mix_type_str(max_resid_mix_type_str, integer_string, 4, k+1)
            call store_mix_type_str(max_resid_mix_type_str, integer_string, 5, k+2)

  111       format(i6, i3, 2x, a, f7.4, &
               1x, a, 1x, e10.3, 2x, a18, 1x, i5, e13.5, a, &
               1x, a, 1x, e10.3, 2x, a16, 1x, i5, e13.5, a, &
               1x, a)
!  111       format(i6, 2x, i3, 2x, a, f8.4, &
!               2x, a, 1x, e10.3, 2x, a19, 1x, i5, e11.3, 2x, a, &
!               2x, a, 1x, e10.3, 2x, a14, 1x, i5, e11.3, 2x, a, &
!               2x, a)
            write(*,111) &
               s% model_number, iter, &
               'coeff', coeff,  &
               'avg resid', residual_norm,  &
!               '   avg resid', residual_norm,  &
               trim(max_resid_str), max_resid_k, max_residual, &
               ' mix type ' // trim(max_resid_mix_type_str),  &
               'avg corr', correction_norm,  &
!               'mix type ' // trim(max_resid_mix_type_str),  &
!               '   avg corr', correction_norm,  &
               trim(max_corr_str), max_corr_k, max_correction,  &
               ' mix type ' // trim(max_corr_mix_type_str),  &
               ' ' // trim(msg)
!               'mix type ' // trim(max_corr_mix_type_str),  &
!               '   ' // trim(msg)

            if (is_bad(slope)) call mesa_error(__FILE__,__LINE__,'write_msg')

         end subroutine write_msg


         subroutine pointers(ierr)
            use utils_lib, only: fill_with_NaNs, fill_with_NaNs_2D

            integer, intent(out) :: ierr

            integer :: i

            ierr = 0

            i = 1

            if(allocated(s% equ1)) then
               if(size(s% equ1,dim=1) /= neq) then
                  deallocate(s% equ1)
                  allocate(s% equ1(1:neq))
               end if
            else
               allocate(s% equ1(1:neq))
            end if

            s% equ(1:nvar,1:nz) => s% equ1(1:neq)
            equ1 => s% equ1
            equ => s% equ

            allocate(dxsave1(1:neq))
            allocate(ddxsave1(1:neq))
            allocate(B1(1:neq))
            allocate(soln1(1:neq))
            allocate(grad_f1(1:neq))
            allocate(rhs(1:nvar,1:nz))
            allocate(xder(1:nvar,1:nz))
            allocate(ddx(1:nvar,1:nz))
            allocate(row_scale_factors1(1:neq))
            allocate(col_scale_factors1(1:neq))
            allocate(save_ublk1(1:nvar*neq))
            allocate(save_dblk1(1:nvar*neq))
            allocate(save_lblk1(1:nvar*neq))

            if (report_rsp2_flux) then
               allocate(rsp2_flux_jac(nvar,-1:1,nz), rsp2_flux_dx(nvar,nz), rsp2_flux_L(4,nz), &
                  rsp2_flux_resid(nz), rsp2_flux_scale(nz), rsp2_flux_Y(nz), rsp2_flux_gradL(nz), &
                  rsp2_flux_Peos(nz), rsp2_flux_T(nz), rsp2_flux_dY(nz), rsp2_flux_linear(nz))
               write(*,'(a)') 'RSP2_flux_keys: model solver_call iteration trial k retry'
               write(*,'(a)') 'RSP2_flux_residual_columns: coeff dt R_before R_after R_predicted R_Newton ' // &
                  'L_scale_before L_scale_after delta_L_before delta_L_after tol_max'
               write(*,'(a)') 'RSP2_flux_Y_columns: Y_start Y_before Y_after x_scale ' // &
                  'dY_Newton dY_requested dY_applied dR_dY gradL_before gradL_after gradT_after'
               write(*,'(a)') 'RSP2_flux_state_columns: L Lr Lc Lt P_outer P_cell T_outer T_cell dq_outer dq_cell'
               write(*,'(a,*(1x,a))') 'RSP2_flux_dR_columns:', (trim(s% nameofvar(i)), i=1,nvar)
               write(*,'(a)') 'RSP2_flux_iteration_columns: model solver_call iteration ' // &
                  'passed_tolerances coeff max_residual residual_norm'
               write(*,'(a)') 'RSP2_flux_options_columns: model solver_call dynamic_gradL u_flag matrix_solver'
               write(*,'(a)') 'RSP2_flux_trial_failed_columns: model solver_call iteration trial ierr coeff dt message'
               write(*,'(a,2(1x,i0),2(1x,l1),1x,a)') 'RSP2_flux_options', &
                  s% model_number, s% solver_call_number, s% TDC_use_dynamical_gradL, &
                  s% u_flag, trim(s% hydro_matrix_solver)
            end if

            band_kl = 2*nvar
            band_ku = 2*nvar
            band_ldab = 2*band_kl + band_ku + 1
            band_diag = band_kl + band_ku + 1
            if (trim(s% hydro_matrix_solver) == 'banded') then
               allocate(band1(1:band_ldab*neq))
               band(1:band_ldab,1:neq) => band1(1:band_ldab*neq)
            end if

            if (s% fill_arrays_with_NaNs) then
               call fill_with_NaNs(dxsave1)
               call fill_with_NaNs(ddxsave1)
               call fill_with_NaNs(B1)
               call fill_with_NaNs(soln1)
               call fill_with_NaNs_2D(rhs)
               call fill_with_NaNs_2D(xder)
               call fill_with_NaNs_2D(ddx)
               call fill_with_NaNs(row_scale_factors1)
               call fill_with_NaNs(col_scale_factors1)
               call fill_with_NaNs(save_ublk1)
               call fill_with_NaNs(save_dblk1)
               call fill_with_NaNs(save_lblk1)
               if (associated(band1)) call fill_with_NaNs(band1)
            end if

            ddx = 0d0
            dxsave(1:nvar,1:nz) => dxsave1(1:neq)
            ddxsave(1:nvar,1:nz) => ddxsave1(1:neq)
            B(1:nvar,1:nz) => B1(1:neq)
            soln(1:nvar,1:nz) => soln1(1:neq)
            grad_f(1:nvar,1:nz) => grad_f1(1:neq)

            allocate(ipiv1(1:neq))

            ipiv_blk1(1:neq) => ipiv1(1:neq)

            allocate(ublk1(1:nvar*neq),dblk1(1:nvar*neq),lblk1(1:nvar*neq))

            lblk(1:nvar,1:nvar,1:nz) => lblk1(1:nvar*neq)
            dblk(1:nvar,1:nvar,1:nz) => dblk1(1:nvar*neq)
            ublk(1:nvar,1:nvar,1:nz) => ublk1(1:nvar*neq)

            allocate(ublkF1(1:nvar*neq),dblkF1(1:nvar*neq),lblkF1(1:nvar*neq))

            lblkF(1:nvar,1:nvar,1:nz) => lblkF1(1:nvar*neq)
            dblkF(1:nvar,1:nvar,1:nz) => dblkF1(1:nvar*neq)
            ublkF(1:nvar,1:nvar,1:nz) => ublkF1(1:nvar*neq)

            if (s% fill_arrays_with_NaNs) then
               call fill_with_NaNs(lblk1)
               call fill_with_NaNs(dblk1)
               call fill_with_NaNs(ublk1)
               call fill_with_NaNs(lblkF1)
               call fill_with_NaNs(dblkF1)
               call fill_with_NaNs(ublkF1)
            end if

         end subroutine pointers

         subroutine cleanup()

            if(associated(dxsave1)) deallocate(dxsave1)
            if(associated(ddxsave)) deallocate(ddxsave)
            if(associated(ddxsave)) deallocate(ddxsave)
            if(associated(B1)) deallocate(B1)
            if(associated(soln1)) deallocate(soln1)
            if(associated(grad_f1)) deallocate(grad_f1)
            if(associated(rhs)) deallocate(rhs)
            if(associated(xder)) deallocate(xder)
            if(associated(ddx)) deallocate(ddx)
            if(associated(row_scale_factors1)) deallocate(row_scale_factors1)
            if(associated(col_scale_factors1)) deallocate(col_scale_factors1)
            if(associated(save_ublk1)) deallocate(save_ublk1)
            if(associated(save_dblk1)) deallocate(save_dblk1)
            if(associated(save_lblk1)) deallocate(save_lblk1)
            if(associated(band1)) deallocate(band1)
            if(associated(ipiv1)) deallocate(ipiv1)

            if(associated(ublk1)) deallocate(ublk1)
            if(associated(dblk1)) deallocate(dblk1)
            if(associated(lblk1)) deallocate(lblk1)
            if(associated(ublkF1)) deallocate(ublkF1)
            if(associated(dblkF1)) deallocate(dblkF1)
            if(associated(lblkF1)) deallocate(lblkF1)


            nullify(equ, equ1, dxsave1,dxsave, ddxsave, B1, &
                     soln1, grad_f1, rhs, xder, ddx, row_scale_factors1,&
                     col_scale_factors1, save_ublk1, save_dblk1, save_lblk1, band1,&
                     B, soln, grad_f,ipiv1, ublk1, dblk1, lblk1, ublkF1,dblkF1, lblkF1, band)

         end subroutine cleanup


         real(dp) function eval_slope(nvar, nz, grad_f, B)
            integer, intent(in) :: nvar, nz
            real(dp), intent(in), dimension(:,:) :: grad_f, B
            integer :: i
            eval_slope = 0
            do i=1,nvar
               eval_slope = eval_slope + dot_product(grad_f(i,1:nz),B(i,1:nz))
            end do
         end function eval_slope


         real(dp) function eval_f(nvar, nz, equ)
            integer, intent(in) :: nvar, nz
            real(dp), intent(in), dimension(:,:) :: equ
            integer :: k, i
            real(dp) :: q
            include 'formats'
            eval_f = 0
            do k = 1, nz
               do i = 1, nvar
                  q = equ(i,k)
                  eval_f = eval_f + q*q
               end do
            end do
            eval_f = eval_f/2
         end function eval_f

      end subroutine do_solver

      end module star_solver
