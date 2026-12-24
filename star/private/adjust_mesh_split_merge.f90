! ***********************************************************************
!
!   Copyright (C) 2016-2019  The MESA Team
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

      module adjust_mesh_split_merge

      use star_private_def
      use const_def, only: dp, ln10, pi4, four_thirds_pi, crad
      use chem_def, only: ih1, ihe3, ihe4
      use math_lib, only: log1p
      use utils_lib
      use auto_diff_support
      use star_utils, only: superad_history_integral, rotation_weight, rotation_dm

      implicit none

      private
      public :: remesh_split_merge
      public :: remap_tdc_merge

      type split_partials
         type(auto_diff_real_2var_order1) :: lnd, lnE, pressure, lnT
      end type split_partials

      real(dp), parameter :: numerical_dlnR_floor = 64d0*epsilon(1d0)

      contains

      ! makes new mesh and sets new values for xh and xa.
      integer function remesh_split_merge(s)
         use star_utils, only: total_angular_momentum, set_dm_bar

         type (star_info), pointer :: s
         real(dp) :: old_J, new_J, abs_J
         integer :: ierr, k

         include 'formats'

         s% amr_split_merge_has_undergone_remesh(:) = .false.

         remesh_split_merge = keep_going
         if (.not. s% okay_to_remesh) return

         if (s% rotation_flag) old_J = total_angular_momentum(s)

         call amr(s,ierr)
         if (ierr /= 0) then
            s% retry_message = 'remesh_split_merge failed'
            if (s% report_ierr) write(*, *) s% retry_message
            s% result_reason = adjust_mesh_failed
            s% termination_code = t_adjust_mesh_failed
            remesh_split_merge = terminate
            return
         end if

         call set_dm_bar(s, s% nz, s% dm, s% dm_bar)

         if (s% rotation_flag) then
            new_J = total_angular_momentum(s)
            ! Oppositely rotating shells can have zero net angular momentum.
            abs_J = 0d0
            do k = 1, s% nz
               abs_J = abs_J + rotation_dm(s,k)*abs(s% j_rot(k))
            end do
            if (abs(old_J-new_J) > 1d-14*abs_J) then
               write(*,*) "Error in angular momentum conservation from amr split merge"
               s% result_reason = adjust_mesh_failed
               s% termination_code = t_adjust_mesh_failed
               remesh_split_merge = terminate
               return
            end if
         end if

      end function remesh_split_merge


      subroutine amr(s,ierr)
         use hydro_rotation, only: w_div_w_roche_jrot, update1_i_rot_from_xh
         use star_utils, only: get_r_from_xh
         type (star_info), pointer :: s
         integer, intent(out) :: ierr
         real(dp) :: TooBig, TooSmall, MaxTooBig, MaxTooSmall
         real(dp) :: grad_xa(s% species), new_xa(s% species), &
            tau_center, r00
         integer :: iTooBig, iTooSmall, iter, k, species, &
            nz, num_split, num_merge, nz_old
         include 'formats'
         species = s% species
         nz_old = s% nz
         ierr = 0
         num_split = 0
         num_merge = 0
         MaxTooSmall = s% split_merge_amr_MaxShort
         MaxTooBig = s% split_merge_amr_MaxLong
         k = nz_old
         tau_center = s% tau(k) + &
            s% dm(k)*s% opacity(k)/(pi4*s% rmid(k)*s% rmid(k))
         call enforce_surface_dq_min
         if (ierr /= 0) return
         call enforce_numerical_dlnR_floor
         if (ierr /= 0) return
         do iter = 1, s% split_merge_amr_max_iters
            call biggest_smallest(s, tau_center, TooBig, TooSmall, iTooBig, iTooSmall)
            if (mod(iter,2) == 0) then
               if (MaxTooSmall > 0d0 .and. iTooSmall > 0 .and. TooSmall > MaxTooSmall) then
                  call split1
               else if (MaxTooBig > 0d0 .and. iTooBig > 0 .and. TooBig > MaxTooBig) then
                  call merge1
               else
                  exit
               end if
            else
               if (MaxTooBig > 0d0 .and. iTooBig > 0 .and. TooBig > MaxTooBig) then
                  call merge1
               else if (MaxTooSmall > 0d0 .and. iTooSmall > 0 .and. TooSmall > MaxTooSmall) then
                  call split1
               else
                  exit
               end if
            end if
            if (ierr /= 0) return
         end do
         do iter = 1, 100
            call emergency_merge(s, iTooSmall)
            if (iTooSmall == 0) exit
            if (s% split_merge_amr_avoid_repeated_remesh .and. &
                  s% amr_split_merge_has_undergone_remesh(iTooSmall)) exit
            if (s% trace_split_merge_amr) &
               write(*,2) 'emergency_merge', iTooSmall, s% dq(iTooSmall)
            call do_merge(s, iTooSmall, species, new_xa, .false., ierr)
            if (ierr /= 0) return
            num_merge = num_merge + 1
            if (s% trace_split_merge_amr) then
               call report_energies(s,'after emergency_merge')
               !write(*,*)
            end if
         end do
         do iter = 1, 100
            call emergency_split(s, iTooBig)
            if (iTooBig == 0) exit
            if (s% split_merge_amr_avoid_repeated_remesh .and. &
                  s% amr_split_merge_has_undergone_remesh(iTooBig)) exit
            if (s% trace_split_merge_amr) &
               write(*,2) 'emergency_split', iTooBig, s% dq(iTooBig)
            call do_split(s, iTooBig, species, tau_center, grad_xa, new_xa, ierr)
            if (ierr /= 0) return
            num_split = num_split + 1
            if (s% trace_split_merge_amr) then
               call report_energies(s,'after emergency_split')
               !write(*,*)
            end if
         end do
         call enforce_surface_dq_min
         if (ierr /= 0) return
         s% mesh_call_number = s% mesh_call_number + 1
         nz = s% nz
         s% q(nz) = s% dq(nz)
         s% m(nz) = s% dm(nz) + s% m_center
         if (s% show_mesh_changes) then
            write(*,*) 'doing mesh_call_number', s% mesh_call_number
            write(*,*) '                nz_old', nz_old
            write(*,*) '                nz_new', nz
            write(*,*) '                 split', num_split
            write(*,*) '                merged', num_merge
         end if
         if (s% rotation_flag) then  !update moments of inertia and omega
            do k=1, s% nz
               r00 = get_r_from_xh(s,k)
               s% w_div_w_crit_roche(k) = &
                  w_div_w_roche_jrot(r00,s% m(k),s% j_rot(k),s% cgrav(k), &
                  s% w_div_wcrit_max, s% w_div_wcrit_max2, s% w_div_wc_flag)
               call update1_i_rot_from_xh(s, k)
               s% omega(k) = s% j_rot(k)/s% i_rot(k)% val
            end do
         end if
         if (s% model_number == -6918) call mesa_error(__FILE__,__LINE__,'amr')

         contains

         subroutine enforce_surface_dq_min
            include 'formats'
            do while (s% nz > 1 .and. &
                  s% dq(1) < s% split_merge_amr_min_surface_cell_dq)
               if (.not. allow_floor_merge(s, 1)) exit
               if (s% trace_split_merge_amr) &
                  write(*,2) 'surface dq merge', 1, s% dq(1)
               call do_merge(s, 1, species, new_xa, .true., ierr)
               if (ierr /= 0) return
               num_merge = num_merge + 1
            end do
         end subroutine enforce_surface_dq_min


         subroutine enforce_numerical_dlnR_floor
            integer :: j, j_merge
            real(dp) :: dlnR, min_dlnR
            include 'formats'

            if (.not. s% merge_if_dlnR_too_small .or. s% mesh_min_dlnR <= 0d0) return

            do while (s% nz > 1)
               j_merge = 0
               min_dlnR = huge(1d0)
               do j = 1, s% nz
                  dlnR = cell_dlnR(s, j)
                  if (dlnR > numerical_dlnR_floor .or. dlnR >= min_dlnR) cycle
                  if (.not. allow_floor_merge(s, j)) cycle
                  j_merge = j
                  min_dlnR = dlnR
               end do
               if (j_merge == 0) exit
               if (s% trace_split_merge_amr) &
                  write(*,2) 'numerical dlnR floor merge', j_merge, min_dlnR
               call do_merge(s, j_merge, species, new_xa, .true., ierr)
               if (ierr /= 0) return
               num_merge = num_merge + 1
            end do
         end subroutine enforce_numerical_dlnR_floor


         subroutine split1  ! ratio of desired/actual is too large
            include 'formats'
            if (s% trace_split_merge_amr) then
               write(*,4) 'do_merge TooSmall', &
                  iTooSmall, s% nz, s% model_number, &
                  TooSmall, MaxTooSmall, s% dq(iTooSmall)
               call report_energies(s,'before merge TooSmall')
            end if
            call do_merge(s, iTooSmall, species, new_xa, .false., ierr)
            if (ierr /= 0) return
            num_merge = num_merge + 1
            if (s% trace_split_merge_amr) then
               call report_energies(s,'after merge')
               !write(*,*)
            end if
         end subroutine split1

         subroutine merge1  ! ratio of actual/desired is too large
            include 'formats'
            if (s% trace_split_merge_amr) then
               write(*,4) 'do_split TooBig', iTooBig, &
                  s% nz, s% model_number, TooBig, MaxTooBig, s% dq(iTooBig)
               call report_energies(s,'before split')
            end if
            call do_split(s, iTooBig, species, tau_center, grad_xa, new_xa, ierr)
            if (ierr /= 0) return
            num_split = num_split + 1
            if (s% trace_split_merge_amr) then
               call report_energies(s,'after split')
               !write(*,*)
            end if
         end subroutine merge1

      end subroutine amr


      real(dp) function dlnR_between(r_outer, r_inner) result(dlnR)
         real(dp), intent(in) :: r_outer, r_inner

         if (r_inner <= 0d0) then
            dlnR = huge(1d0)
         else if (r_outer <= 0d0) then
            dlnR = -huge(1d0)
         else
            dlnR = log1p((r_outer - r_inner)/r_inner)
         end if
      end function dlnR_between


      real(dp) function cell_dlnR(s, k) result(dlnR)
         type (star_info), pointer :: s
         integer, intent(in) :: k
         real(dp) :: r_inner

         if (k == s% nz) then
            if (s% R_center <= 0d0) then
               dlnR = huge(1d0)
               return
            end if
            r_inner = s% R_center
         else
            r_inner = s% r(k+1)
         end if
         dlnR = dlnR_between(s% r(k), r_inner)
      end function cell_dlnR


      logical function split_respects_dlnR_min(s, k)
         type (star_info), pointer :: s
         integer, intent(in) :: k
         real(dp) :: r_inner, r_mid, dlnR_inner, dlnR_outer

         split_respects_dlnR_min = .true.
         if (s% mesh_min_dlnR <= 0d0) return
         if (k == s% nz) then
            if (s% R_center <= 0d0) return
            r_inner = s% R_center
         else
            r_inner = s% r(k+1)
         end if
         r_mid = 0.5d0*(s% r(k) + r_inner)
         dlnR_outer = dlnR_between(s% r(k), r_mid)
         dlnR_inner = dlnR_between(r_mid, r_inner)
         split_respects_dlnR_min = &
            min(dlnR_outer, dlnR_inner) >= 2d0*s% mesh_min_dlnR
      end function split_respects_dlnR_min


      real(dp) function cell_dq_limit(s, k, nz) result(dq_limit)
         type (star_info), pointer :: s
         integer, intent(in) :: k, nz
         real(dp) :: log_center_limit

         dq_limit = s% split_merge_amr_dq_max
         if (s% split_merge_amr_max_center_cell_dq > 0d0 .and. &
               s% split_merge_amr_max_center_cell_dq < dq_limit) then
            log_center_limit = log(s% split_merge_amr_max_center_cell_dq) + &
               real(nz-k, dp)*log(s% split_merge_amr_center_dq_ratio)
            if (log_center_limit < log(dq_limit)) dq_limit = exp(log_center_limit)
         end if
         if (k == 1 .and. s% split_merge_amr_max_surface_cell_dq > 0d0) &
            dq_limit = min(dq_limit, s% split_merge_amr_max_surface_cell_dq)
      end function cell_dq_limit


      logical function allow_floor_merge(s, i_merge)
         type (star_info), pointer :: s
         integer, intent(in) :: i_merge
         integer :: i, ip
         logical :: remap_tdc

         allow_floor_merge = s% nz > 1
         if (.not. allow_floor_merge) return
         call get_reconstruction_flags(s, remap_tdc)
         if (.not. remap_tdc .and. s% split_merge_amr_max_surface_cell_dq <= 0d0) return
         call select_merge_pair(s, i_merge, i, ip)
         if (i == 1 .and. s% split_merge_amr_max_surface_cell_dq > 0d0) &
            allow_floor_merge = s% dq(i) + s% dq(ip) <= cell_dq_limit(s, i, s% nz-1)
         if (allow_floor_merge .and. remap_tdc) allow_floor_merge = merge_preserves_tdc(s, i, ip)
      end function allow_floor_merge


      subroutine emergency_merge(s, iTooSmall)
         type (star_info), pointer :: s
         integer, intent(out) :: iTooSmall
         integer :: k
         real(dp) :: min_dq
         include 'formats'
         iTooSmall = 0
         min_dq = huge(1d0)
         do k = 1, s% nz
            if (s% dq(k) >= s% split_merge_amr_dq_min) cycle
            if (s% dq(k) >= min_dq) cycle
            if (.not. allow_floor_merge(s, k)) cycle
            iTooSmall = k
            min_dq = s% dq(k)
         end do
      end subroutine emergency_merge


      subroutine emergency_split(s, iTooBig)
         type (star_info), pointer :: s
         integer, intent(out) :: iTooBig
         integer :: k
         real(dp) :: dq_limit, oversize_ratio, max_oversize_ratio
         include 'formats'
         iTooBig = 0
         max_oversize_ratio = 0d0
         do k = 1, s% nz
            dq_limit = cell_dq_limit(s, k, s% nz)
            if (s% dq(k) <= dq_limit) cycle
            if (.not. split_respects_dlnR_min(s, k)) cycle
            oversize_ratio = s% dq(k)/dq_limit
            if (oversize_ratio > max_oversize_ratio) then
               max_oversize_ratio = oversize_ratio
               iTooBig = k
            end if
         end do
      end subroutine emergency_split


      subroutine biggest_smallest( &
            s, tau_center, TooBig, TooSmall, iTooBig, iTooSmall)
         type (star_info), pointer :: s
         real(dp), intent(in) :: tau_center
         real(dp), intent(out) :: TooBig, TooSmall
         integer, intent(out) :: iTooBig, iTooSmall
         real(dp) :: &
            oversize_ratio, undersize_ratio, dlnR, dlnR_ratio, abs_du_div_cs, &
            xmin, xmax, dx_actual, xR, xL, dq_min, dq_min_k, dq_max, dq_max_k, dx_baseline, &
            outer_dx_baseline, inner_dx_baseline, inner_outer_q, r_core_cm, &
            target_dr_core, target_dlnR_envelope, target_dlnR_core, target_dr_envelope, &
            metric_logR_weight, metric_logtau_weight, metric_logT_weight, metric_weight_sum, &
            metric_delta_lnR, metric_delta_lntau, metric_delta_lnT, &
            guarded_undersize_ratio
         real(dp) :: cell_metric(3), pair_metric(3), guarded_pair_metric(3)
         integer :: metric_nz(3)
         logical :: independent_zoning, remap_tdc
         logical :: hydrid_zoning, flipped_hydrid_zoning, log_zoning, logtau_zoning, &
            du_div_cs_limit_flag, metric_zoning, metric_merge_guard, dq_merge_guard
         integer :: nz, nz_baseline, k, nz_r_core, i_merge, ip_merge, &
            num_metric_guard_rejections, guarded_i_merge, guarded_ip_merge
         real(dp), pointer :: v(:), r_for_v(:)

         include 'formats'

         nz = s% nz
         call get_reconstruction_flags(s, remap_tdc)
         hydrid_zoning = s% split_merge_amr_hybrid_zoning
         flipped_hydrid_zoning = s% split_merge_amr_flipped_hybrid_zoning
         log_zoning = s% split_merge_amr_log_zoning
         logtau_zoning = s% split_merge_amr_logtau_zoning
         nz_baseline = s% split_merge_amr_nz_baseline
         nz_r_core = s% split_merge_amr_nz_r_core
         if (s% split_merge_amr_mesh_delta_coeff /= 1d0) then
            nz_baseline = int(dble(nz_baseline)/s% split_merge_amr_mesh_delta_coeff)
            nz_r_core = int(dble(nz_r_core)/s% split_merge_amr_mesh_delta_coeff)
         end if
         if (s% split_merge_amr_r_core_cm > 0d0) then
            r_core_cm = s% split_merge_amr_r_core_cm
         else if (s% split_merge_amr_nz_r_core_fraction > 0d0) then
            r_core_cm = s% R_center + &
               s% split_merge_amr_nz_r_core_fraction*(s% r(1) - s% R_center)
         else
            r_core_cm = s% R_center
         end if
         dq_min = s% split_merge_amr_dq_min
         dq_max = s% split_merge_amr_dq_max
         inner_outer_q = 0d0
         if (s% u_flag) then
            v => s% u
            r_for_v => s% rmid
         else if (s% v_flag) then
            v => s% v
            r_for_v => s% r
         else
            nullify(v,r_for_v)
         end if

         metric_nz = 0
         if (s% u_flag .and. s% split_merge_amr_use_metric_zoning_for_u_flag) then
            metric_nz = max(0, [s% split_merge_amr_nz_logR, s% split_merge_amr_nz_logtau, &
               s% split_merge_amr_nz_logT])
            where (metric_nz > 0) metric_nz = max(1, int(dble(metric_nz)/s% split_merge_amr_mesh_delta_coeff))
         end if
         independent_zoning = any(metric_nz > 0)
         if (independent_zoning) then
            metric_logR_weight = dble(metric_nz(1))
            metric_logtau_weight = dble(metric_nz(2))
            metric_logT_weight = dble(metric_nz(3))
         else
            metric_logR_weight = max(0d0, s% split_merge_amr_metric_logR_weight)
            metric_logtau_weight = max(0d0, s% split_merge_amr_metric_logtau_weight)
            metric_logT_weight = max(0d0, s% split_merge_amr_metric_logT_weight)
         end if
         ! A logarithmic coordinate requires positive optical-depth boundaries.
         if (metric_logtau_weight > 0d0) then
            if (tau_center <= 0d0 .or. is_bad(tau_center)) then
               metric_logtau_weight = 0d0
            else
               do k = 1, nz
                  if (s% tau(k) <= 0d0 .or. is_bad(s% tau(k))) then
                     metric_logtau_weight = 0d0
                     exit
                  end if
               end do
            end if
         end if
         metric_delta_lnT = 1d0
         if (metric_logT_weight > 0d0) then
            ! xh moves with the cells and contains remapped temperatures; the
            ! derived lnT cache is not shifted for every earlier AMR operation.
            if (any(is_bad(s% xh(s% i_lnT,1:nz)))) then
               metric_logT_weight = 0d0
            else
               metric_delta_lnT = 0d0
               do k = 1, nz
                  metric_delta_lnT = metric_delta_lnT + metric_dlnT(k)
               end do
               ! An isothermal mesh has no temperature coordinate to resolve.
               ! Do not dilute the other metric terms with an inactive weight.
               if (metric_delta_lnT <= 0d0) metric_logT_weight = 0d0
               metric_delta_lnT = max(metric_delta_lnT, &
                  max(tiny(1d0), s% split_merge_amr_metric_min_delta_lnT))
            end if
         end if
         metric_weight_sum = metric_logR_weight + metric_logtau_weight + metric_logT_weight
         metric_zoning = s% split_merge_amr_use_metric_zoning_for_u_flag .and. &
            s% u_flag .and. metric_weight_sum > 0d0

         if (metric_zoning) then
            metric_delta_lnR = 1d0
            if (metric_logR_weight > 0d0) then
               metric_delta_lnR = 0d0
               do k = 1, nz
                  metric_delta_lnR = metric_delta_lnR + metric_dlnR(k)
               end do
               metric_delta_lnR = max(metric_delta_lnR, &
                  max(tiny(1d0), s% split_merge_amr_metric_min_delta_lnR))
            end if

            metric_delta_lntau = 1d0
            if (metric_logtau_weight > 0d0) then
               metric_delta_lntau = 0d0
               do k = 1, nz
                  metric_delta_lntau = metric_delta_lntau + metric_dlntau(k)
               end do
               metric_delta_lntau = max(metric_delta_lntau, &
                  max(tiny(1d0), s% split_merge_amr_metric_min_delta_lntau))
            end if

            if (independent_zoning) then
               inner_dx_baseline = 1d0
            else
               inner_dx_baseline = metric_weight_sum/dble(max(1,nz_baseline))
            end if
            outer_dx_baseline = inner_dx_baseline
            xmin = 0d0
            xmax = metric_weight_sum
         else if (hydrid_zoning) then
            target_dr_core = (r_core_cm - s% R_center)/nz_r_core
            target_dlnR_envelope = &
               (s% lnR(1) - log(max(1d0,r_core_cm)))/(nz_baseline - nz_r_core)
            xmin = s% R_center
            inner_dx_baseline = target_dr_core
            outer_dx_baseline = target_dlnR_envelope
         else if (flipped_hydrid_zoning) then
            xmin = log(max(1d0,s% R_center))
            target_dlnR_core = (log(max(1d0,r_core_cm)) - xmin)/(nz_baseline - nz_r_core)
            target_dr_envelope = (s% r(1) - r_core_cm)/nz_r_core
            inner_dx_baseline = target_dlnR_core
            outer_dx_baseline = target_dr_envelope
         else if (logtau_zoning) then
            k = nz
            xmin = log(tau_center)
            xmax = log(s% tau(1))
            inner_dx_baseline = (xmin - xmax)/nz_baseline  ! keep it > 0
            outer_dx_baseline = inner_dx_baseline
         else if (log_zoning) then
            xmin = log(max(1d0,s% R_center))
            xmax = s% lnR(1)
            inner_dx_baseline = (xmax - xmin)/nz_baseline
            outer_dx_baseline = inner_dx_baseline
         else
            xmin = s% R_center
            xmax = s% r(1)
            inner_dx_baseline = (xmax - xmin)/nz_baseline
            outer_dx_baseline = inner_dx_baseline
         end if
         dx_baseline = outer_dx_baseline

         TooBig = 0d0
         TooSmall = 0d0
         iTooBig = -1
         iTooSmall = -1
         guarded_undersize_ratio = 0d0
         guarded_pair_metric = 0d0
         num_metric_guard_rejections = 0
         guarded_i_merge = -1
         guarded_ip_merge = -1
         xR = xmin  ! start at center
         do k = nz, 1, -1

            xL = xR
            dx_baseline = inner_dx_baseline
            dq_min_k = dq_min
            dq_max_k = cell_dq_limit(s, k, nz)
            if (k == 1) dq_min_k = &
               max(dq_min_k, s% split_merge_amr_min_surface_cell_dq)
            if (metric_zoning) then
               call metric_cell(k, cell_metric)
               dx_actual = sum(cell_metric)
            else if (hydrid_zoning) then
               if (s% r(k) < r_core_cm) then
                  xR = s% r(k)
                  if (k == nz) then
                     xL = s% R_center
                  else
                     xL = s% r(k+1)
                  end if
                  dx_baseline = target_dr_core
               else
                  xR = log(s% r(k))
                  if (k == nz) then
                     xL = log(max(1d0,s% R_center))
                  else
                     xL = log(s% r(k+1))
                  end if
                  dx_baseline = target_dlnR_envelope
               end if
            else if (flipped_hydrid_zoning) then
               if (s% r(k) <= r_core_cm) then
                  xR = log(s% r(k))
                  if (k == nz) then
                     xL = log(max(1d0,s% R_center))
                  else
                     xL = log(s% r(k+1))
                  end if
                  dx_baseline = target_dlnR_core
               else
                  xR = s% r(k)
                  if (k == nz) then
                     xL = s% R_center
                  else
                     xL = s% r(k+1)
                  end if
                  dx_baseline = target_dr_envelope
               end if
            else if (logtau_zoning) then
               xR = log(s% tau(k))
            else if (log_zoning) then
               xR = log(s% r(k))  ! s% lnR(k) may not be set since making many changes
            else
               xR = s% r(k)
            end if

            if (s% split_merge_amr_avoid_repeated_remesh .and. &
                  (s% split_merge_amr_avoid_repeated_remesh .and. &
                     s% amr_split_merge_has_undergone_remesh(k))) cycle
            if (.not. metric_zoning) then
               dx_actual = xR - xL
               if (logtau_zoning) dx_actual = -dx_actual  ! make dx_actual > 0
            end if


            if (s% split_amr_ignore_core_cells .and. &
            s%lnT(k)/ln10 >= s% split_amr_logT_for_ignore_core_cells) then
               cycle
            end if

            ! first check for cells that are too big and need to be split
            oversize_ratio = dx_actual/dx_baseline
            if (s% split_merge_amr_max_center_cell_dq > 0d0 .or. &
                  (k == 1 .and. s% split_merge_amr_max_surface_cell_dq > 0d0)) &
               oversize_ratio = max(oversize_ratio, s% dq(k)/dq_max_k)
            if (TooBig < oversize_ratio .and. s% dq(k) > 5d0*dq_min_k .and. &
                  split_respects_dlnR_min(s, k)) then
               if (k < nz .or. s% split_merge_amr_okay_to_split_nz) then
                  if (k > 1 .or. s% split_merge_amr_okay_to_split_1) then
                     TooBig = oversize_ratio; iTooBig = k
                  end if
               end if
            end if

            ! next check for cells that are too small and need to be merged

            ! surface cells
            if (s% merge_amr_ignore_surface_cells .and. &
                  k<=s% merge_amr_k_for_ignore_surface_cells) cycle

            ! core cells
            if (s% merge_amr_ignore_core_cells .and. &
                  s%lnT(k)/ln10>= s% merge_amr_logT_for_ignore_core_cells) cycle

            if (abs(dx_actual)>0d0) then
               undersize_ratio = max(dx_baseline/dx_actual, dq_min_k/s% dq(k))
            else
               undersize_ratio = dq_min_k/s% dq(k)
            end if

            if (s% merge_if_dlnR_too_small .and. s% mesh_min_dlnR > 0d0) then
               dlnR = cell_dlnR(s, k)
               if (dlnR < s% mesh_min_dlnR) then
                  dlnR_ratio = s% mesh_min_dlnR/max(dlnR, numerical_dlnR_floor)
                  undersize_ratio = max(undersize_ratio, &
                     max(1d0, s% split_merge_amr_MaxShort)*dlnR_ratio)
               end if
            end if

            call select_merge_pair(s, k, i_merge, ip_merge)
            if (s% merge_amr_ignore_surface_cells .and. &
                  i_merge <= s% merge_amr_k_for_ignore_surface_cells) cycle
            dq_merge_guard = .false.
            if (s% split_merge_amr_max_center_cell_dq > 0d0 .or. &
                  (i_merge == 1 .and. s% split_merge_amr_max_surface_cell_dq > 0d0)) &
               dq_merge_guard = s% dq(i_merge) + s% dq(ip_merge) > &
                  cell_dq_limit(s, i_merge, nz-1)

            metric_merge_guard = .false.
            ! Do not merge a pair that the split criterion would immediately reject.
            if (metric_zoning .and. s% split_merge_amr_MaxLong > 0d0) then
               call metric_merge_pair(k, i_merge, ip_merge, pair_metric)
               metric_merge_guard = sum(pair_metric) > &
                  s% split_merge_amr_MaxLong*dx_baseline
               if (metric_merge_guard .and. &
                     undersize_ratio > s% split_merge_amr_MaxShort .and. &
                     s% dq(k) < dq_max/5d0) then
                  num_metric_guard_rejections = num_metric_guard_rejections + 1
                  if (undersize_ratio > guarded_undersize_ratio) then
                     guarded_undersize_ratio = undersize_ratio
                     guarded_i_merge = i_merge
                     guarded_ip_merge = ip_merge
                     guarded_pair_metric = pair_metric
                  end if
               end if
            end if

            if (.not. metric_merge_guard .and. .not. dq_merge_guard) then
               if (remap_tdc .and. undersize_ratio > TooSmall) then
                  if (.not. merge_preserves_tdc(s, i_merge, ip_merge)) cycle
               end if
               if (s% merge_amr_max_abs_du_div_cs >= 0d0) then
                  call check_merge_limits
               else if (TooSmall < undersize_ratio .and. s% dq(k) < dq_max/5d0) then
                  TooSmall = undersize_ratio; iTooSmall = k
               end if
            end if

         end do

         if (s% trace_split_merge_amr .and. metric_zoning) call trace_metric_zoning


         contains

         real(dp) function metric_dlnR(j)
            integer, intent(in) :: j

            if (j == nz .and. s% R_center <= 0d0) then
               metric_dlnR = abs(log(s% r(j)) - log(1d0))
            else
               metric_dlnR = abs(cell_dlnR(s, j))
            end if
         end function metric_dlnR


         real(dp) function metric_dlntau(j)
            integer, intent(in) :: j
            real(dp) :: x_inner, x_outer

            if (j == nz) then
               x_inner = log(tau_center)
            else
               x_inner = log(s% tau(j+1))
            end if
            x_outer = log(s% tau(j))
            metric_dlntau = abs(x_inner - x_outer)
         end function metric_dlntau


         real(dp) function metric_dlnT(j)
            integer, intent(in) :: j

            ! Temperature is cell-centered. Share each center-to-center jump
            ! equally between its adjacent cells; boundary cells get one half
            ! jump. Sum absolute jumps so a temperature extremum cannot cancel.
            metric_dlnT = 0d0
            if (j > 1) metric_dlnT = metric_dlnT + &
               0.5d0*abs(s% xh(s% i_lnT,j) - s% xh(s% i_lnT,j-1))
            if (j < nz) metric_dlnT = metric_dlnT + &
               0.5d0*abs(s% xh(s% i_lnT,j+1) - s% xh(s% i_lnT,j))
         end function metric_dlnT


         subroutine metric_cell(j, component)
            integer, intent(in) :: j
            real(dp), intent(out) :: component(3)

            component = 0d0

            if (metric_logR_weight > 0d0) then
               component(1) = metric_logR_weight*metric_dlnR(j)/metric_delta_lnR
            end if

            if (metric_logtau_weight > 0d0) then
               component(2) = metric_logtau_weight*metric_dlntau(j)/metric_delta_lntau
            end if

            if (metric_logT_weight > 0d0) then
               component(3) = metric_logT_weight*metric_dlnT(j)/metric_delta_lnT
            end if
         end subroutine metric_cell


         subroutine metric_merge_pair(j, i, ip, component)
            integer, intent(in) :: j
            integer, intent(out) :: i, ip
            real(dp), intent(out) :: component(3)
            real(dp) :: neighbor_component(3)

            call select_merge_pair(s, j, i, ip)
            call metric_cell(i, component)
            call metric_cell(ip, neighbor_component)
            component = component + neighbor_component
         end subroutine metric_merge_pair


         subroutine trace_metric_zoning
            real(dp) :: component(3)
            integer :: i, ip

            if (independent_zoning) then
               write(*,'(a,3(1x,es14.6))') 'split_merge metric targets logR logtau logT', &
                  metric_logR_weight, metric_logtau_weight, metric_logT_weight
            else
               write(*,'(a,3(1x,es14.6))') 'split_merge metric weights logR logtau logT', &
                  metric_logR_weight, metric_logtau_weight, metric_logT_weight
            end if
            write(*,'(a,3(1x,es14.6))') 'split_merge metric ranges dlnR dlntau dlnT', &
               metric_delta_lnR, metric_delta_lntau, metric_delta_lnT
            write(*,'(a,1x,es14.6)') 'split_merge metric target', inner_dx_baseline

            if (iTooBig > 0) then
               call metric_cell(iTooBig, component)
               write(*,'(a,i8,a,3(1x,es14.6),a,1x,es14.6,a,1x,es14.6)') &
                  'split_merge metric split cell ', iTooBig, ' components', component, &
                  ' total', sum(component), ' ratio', TooBig
            end if

            if (iTooSmall > 0) then
               call metric_merge_pair(iTooSmall, i, ip, component)
               write(*,'(a,i8,a,i8,1x,i8,a,3(1x,es14.6),a,1x,es14.6,a,1x,es14.6)') &
                  'split_merge metric merge cell ', iTooSmall, ' pair ', i, ip, &
                  ' components', component, ' total', sum(component), ' ratio', TooSmall
            end if

            if (num_metric_guard_rejections > 0) then
               write(*,'(a,i8,a,i8,1x,i8,a,3(1x,es14.6),a,1x,es14.6,a,1x,es14.6)') &
                  'split_merge metric guard rejected ', num_metric_guard_rejections, &
                  ' strongest pair ', guarded_i_merge, guarded_ip_merge, &
                  ' components', guarded_pair_metric, &
                  ' limit', s% split_merge_amr_MaxLong*inner_dx_baseline, &
                  ' ratio', guarded_undersize_ratio
            end if
         end subroutine trace_metric_zoning

         subroutine check_merge_limits
            ! Pablo's additions to modify when merge
            ! merge_amr_max_abs_du_div_cs
            ! merge_amr_du_div_cs_limit_only_for_compression
            ! merge_amr_inhibit_at_jumps

            du_div_cs_limit_flag = .false.

            if (.not. s% merge_amr_du_div_cs_limit_only_for_compression) then
               du_div_cs_limit_flag = .true.
            else if (associated(v)) then
               if (k < nz) then
                  if (v(k+1)*pow2(r_for_v(k+1)) > v(k)*pow2(r_for_v(k))) then
                     du_div_cs_limit_flag = .true.
                  end if
               end if
               if (.not. du_div_cs_limit_flag .and. k > 1) then
                  if (v(k)*pow2(r_for_v(k)) > v(k-1)*pow2(r_for_v(k-1))) then
                     du_div_cs_limit_flag = .true.
                  end if
               end if
            end if

            if (du_div_cs_limit_flag .and. associated(v)) then
               if (k == 1) then
                  abs_du_div_cs = abs(v(k) - v(k+1))/s% csound(k)
               else if (k == nz) then
                  abs_du_div_cs = abs(v(nz-1) - v(nz))/s% csound(nz)
               else
                  abs_du_div_cs = max(abs(v(k) - v(k+1)), &
                            abs(v(k) - v(k-1)))/s% csound(k)
               end if
            else
               abs_du_div_cs = 0d0
            end if

            if (du_div_cs_limit_flag) then
               if (s% merge_amr_inhibit_at_jumps) then
                  ! reduce undersize_ratio for large jumps
                  ! i.e. large jumps inhibit merges but don't prohibit completely
                  if (abs_du_div_cs > s% merge_amr_max_abs_du_div_cs) &
                     undersize_ratio = undersize_ratio * &
                        s% merge_amr_max_abs_du_div_cs/abs_du_div_cs
                  if (TooSmall < undersize_ratio .and. s% dq(k) < dq_max/5d0) then  ! switch
                     TooSmall = undersize_ratio; iTooSmall = k
                  end if
               else if (TooSmall < undersize_ratio .and. &
                        abs_du_div_cs <= s% merge_amr_max_abs_du_div_cs .and. &
                        s% dq(k) < dq_max/5d0) then
                  TooSmall = undersize_ratio; iTooSmall = k
               end if
            else
               if (TooSmall < undersize_ratio .and. s% dq(k) < dq_max/5d0) then
                  TooSmall = undersize_ratio; iTooSmall = k
               end if
            end if
         end subroutine check_merge_limits


      end subroutine biggest_smallest


      subroutine select_merge_pair(s, i_merge, i, ip)
         type (star_info), pointer :: s
         integer, intent(in) :: i_merge
         integer, intent(out) :: i, ip
         integer :: qi_max, qim_max
         real(dp) :: drR, drL

         i = i_merge
         if (i > 1 .and. i < s% nz) then
            ! don't merge across change in most abundance species
            qi_max = maxloc(s% xa(1:s% species,i), dim=1)
            qim_max = maxloc(s% xa(1:s% species,i-1), dim=1)
            if (qi_max == qim_max) then  ! merge with smaller neighbor
               if (i+1 == s% nz) then
                  drL = s% r(s% nz) - s% R_center
               else
                  drL = s% r(i) - s% r(i+1)
               end if
               drR = s% r(i-1) - s% r(i)
               if (drR < drL) i = i-1
            ! else i-1 has different most abundant species,
               ! so don't consider merging with it
            end if
         end if

         if (i == s% nz) i = i-1
         ip = i+1
      end subroutine select_merge_pair


      subroutine rotation_pair(s, i, mid_weight, from_outer)
         ! The new face takes mass from the two original faces. Use the same
         ! weights for splitting, merging and the change in rotational energy.
         type (star_info), pointer :: s
         integer, intent(in) :: i
         real(dp), intent(out) :: mid_weight, from_outer
         real(dp) :: dm

         dm = s% dm(i) + s% dm(i+1)
         mid_weight = rotation_dm(s,i+1)
         from_outer = dm*rotation_weight(s,i+1,dm) - s% dm(i)*rotation_weight(s,i,s% dm(i))
      end subroutine rotation_pair


      subroutine do_merge(s, i_merge, species, new_xa, bypass_repeated_remesh, ierr)
         use mesh_adjust, only: set_lnT_for_energy
         use star_utils, only: set_rmid
         type (star_info), pointer :: s
         integer, intent(in) :: i_merge, species
         real(dp), intent(inout) :: new_xa(species)
         logical, intent(in) :: bypass_repeated_remesh
         integer, intent(out) :: ierr
         integer :: i, ip, i0, im, q, nz, nh
         logical :: remap_tdc, use_volume, local_merge
         real(dp) :: volume, delta_E, new_vc(2)
         real(dp) :: &
            v, momentum, delta_KE, &
            dm, dm_i, dm_ip, star_PE0, star_PE1, &
            cell_ie, cell_etrb, &
            Esum_i, KE_i, PE_i, IE_i, Etrb_i, &
            Esum_ip, KE_ip, PE_ip, IE_ip, Etrb_ip, &
            j_rot_new, j_rot_p1_new, mid_weight, from_outer, delta_J, &
            dmbar_new, dmbar_p1_new, ratio, dj
         include 'formats'

         ierr = 0
         s% need_to_setvars = .true.
         nh = s% num_superad_reduction_history
         nz = s% nz

         s% num_hydro_merges = s% num_hydro_merges+1
         call select_merge_pair(s, i_merge, i, ip)
         if (.not. bypass_repeated_remesh .and. &
               s% split_merge_amr_avoid_repeated_remesh .and. &
               (s% amr_split_merge_has_undergone_remesh(i) .or. &
                  s% amr_split_merge_has_undergone_remesh(ip))) then
            s% amr_split_merge_has_undergone_remesh(i) = .true.
            s% amr_split_merge_has_undergone_remesh(ip) = .true.

            return
         end if

         ! merge contents of zone ip into zone i; remove zone ip
         ! get energies for i and ip before merge
         call get_cell_energies(s, i, Esum_i, KE_i, PE_i, IE_i, Etrb_i)
         call get_cell_energies(s, ip, Esum_ip, KE_ip, PE_ip, IE_ip, Etrb_ip)

         j_rot_new = 0d0
         j_rot_p1_new = 0d0
         if (s% rotation_flag) then
            ! Conserve angular momentum by distributing the excess on the
            ! removed face over the two surviving faces in proportion to r^2.
            call rotation_pair(s,i,mid_weight,from_outer)
            if (ip /= nz) j_rot_p1_new = s% j_rot(ip+1)
            delta_J = mid_weight*(s% j_rot(ip)-j_rot_p1_new) - &
               from_outer*(s% j_rot(i)-j_rot_p1_new)
            dmbar_new = rotation_dm(s,i) + from_outer
            dmbar_p1_new = 0d0
            ratio = 0d0
            if (ip /= nz) then
               dmbar_p1_new = rotation_dm(s,ip+1) + (mid_weight-from_outer)
               ratio = pow2(s% r(ip+1)/s% r(i))
            end if
            dj = delta_J/(dmbar_new + ratio*dmbar_p1_new)
            j_rot_new = s% j_rot(i) + dj
            j_rot_p1_new = j_rot_p1_new + ratio*dj
         end if

         dm_i = s% dm(i)
         dm_ip = s% dm(ip)
         dm = dm_i + dm_ip
         call get_reconstruction_flags(s, remap_tdc, use_volume)
         if (remap_tdc) then
            if (.not. merge_preserves_tdc(s, i, ip, new_vc)) return
            s% mlt_vc(i) = new_vc(1)
            if (ip < nz) s% mlt_vc(ip+1) = new_vc(2)
         end if
         if (use_volume) then
            volume = shell_volume(s, i) + shell_volume(s, ip)
            delta_E = split_delta_energy(s, i, dm_i/dm, s% r(ip), [j_rot_new, j_rot_p1_new])
         end if

         if (s% RTI_flag) &
            s% alpha_RTI(i) = (dm_i*s% alpha_RTI(i) + dm_ip*s% alpha_RTI(ip))/dm
         do q=1,species
            s% xa(q,i) = (dm_i*s% xa(q,i) + dm_ip*s% xa(q,ip))/dm
         end do

         cell_ie = IE_i + IE_ip
         if (s% u_flag) then
            ! Preserve momentum and put unresolved velocity variance into internal energy.
            momentum = dm_i*s% u(i) + dm_ip*s% u(ip)
            v = momentum/dm
            delta_KE = 0.5d0*dm_i*dm_ip*pow2(s% u(i) - s% u(ip))/dm
            s% u(i) = v
            cell_ie = cell_ie + delta_KE
         else if (s% v_flag .and. s% RSP2_flag) then
            v = s% v_center
            if (ip < nz) v = s% v(ip+1)
            cell_ie = cell_ie + KE_i + KE_ip - 0.25d0*dm*(pow2(s% v(i)) + pow2(v))
            if (cell_ie <= 0d0) then
               ierr = -1
               return
            end if
         end if

         ! In RSP2 with v_flag the change in kinetic energy can reduce cell_ie.
         local_merge = .false.
         if (use_volume) local_merge = volume > 0d0 .and. &
            min(s% energy(i), s% energy(ip), cell_ie/dm) + delta_E > 0d0
         if (.not. local_merge) star_PE0 = get_star_PE(s)
         s% dm(i) = dm
         s% dq(i) = dm/s% xmstar
         s% energy(i) = cell_ie/dm
         if (local_merge) s% energy(i) = s% energy(i) + delta_E

         if (s% RSP2_flag) then
            cell_etrb = Etrb_i + Etrb_ip
            s% w(i) = sqrt(cell_etrb/dm)
         end if

         if (s% rotation_flag) then
            s% j_rot(i) = j_rot_new
            if (ip/=nz) then
               s% j_rot(ip+1) = j_rot_p1_new
            end if
         end if

         ! shift ip+1...nz down by 1 to ip...nz-1
         do i0 = ip+1, nz
            im = i0-1
            !write(*,3) 'shift to im from i0', im, i0
            do q=1,species
               s% xa(q,im) = s% xa(q,i0)
            end do
            do q=1,s% nvar_hydro
               s% xh(q,im) = s% xh(q,i0)
            end do
            s% r(im) = s% r(i0)
            s% rmid(im) = s% rmid(i0)
            s% dm(im) = s% dm(i0)
            s% m(im) = s% m(i0)
            s% dq(im) = s% dq(i0)
            s% q(im) = s% q(i0)
            if (s% u_flag) then
               s% u(im) = s% u(i0)
            else if (s% v_flag) then
               s% v(im) = s% v(i0)
            end if
            if (s% RSP2_flag) then
               s% w(im) = s% w(i0)
               s% Y_face(im) = s% Y_face(i0)
            end if
            s% energy(im) = s% energy(i0)
            s% dPdr_dRhodr_info(im) = s% dPdr_dRhodr_info(i0)
            s% cgrav(im) = s% cgrav(i0)
            s% alpha_mlt(im) = s% alpha_mlt(i0)
            s% lnT(im) = s% lnT(i0)
            s% D_mix(im) = s% D_mix(i0)
            s% mlt_vc(im) = s% mlt_vc(i0)
            s% superad_reduction_factor(im) = s% superad_reduction_factor(i0)
            s% superad_reduction_history_du(1:nh,im) = s% superad_reduction_history_du(1:nh,i0)
            s% superad_reduction_history_eta_du(1:nh,im) = s% superad_reduction_history_eta_du(1:nh,i0)
            s% csound(im) = s% csound(i0)
            s% tau(im) = s% tau(i0)
            s% opacity(im) = s% opacity(i0)
            s% amr_split_merge_has_undergone_remesh(im) = s% amr_split_merge_has_undergone_remesh(i0)
            if (s% RTI_flag) s% alpha_RTI(im) = s% alpha_RTI(i0)
            if (s% rotation_flag) s% j_rot(im) = s% j_rot(i0)
         end do
         s% amr_split_merge_has_undergone_remesh(i) = .true.

         nz = nz - 1
         s% nz = nz

         if (s% u_flag) then
            s% xh(s% i_u,i) = s% u(i)
         else if (s% v_flag) then
            s% xh(s% i_v,i) = s% v(i)
         end if

         if (s% RTI_flag) s% xh(s% i_alpha_RTI,i) = s% alpha_RTI(i)

         if (s% RSP2_flag) then
            s% xh(s% i_w,i) = s% w(i)
            s% xh(s% i_Y,i) = s% Y_face(i)
         end if

         ! do this after move cells since need new r(ip) to calc new rho(i).
         if (.not. local_merge) volume = get_dV(s,i)
         call update_xh_eos_and_kap(s,i,species,new_xa,ierr,dm/volume)
         if (ierr /= 0) return  ! call mesa_error(__FILE__,__LINE__,'update_xh_eos_and_kap failed in do_merge')

         s% rmid_start(i) = -1
         call set_rmid(s, i, i, ierr)
         if (ierr /= 0) return  ! call mesa_error(__FILE__,__LINE__,'update_xh_eos_and_kap failed in do_merge')
         if (local_merge) then
            if (s% trace_split_merge_amr) write(*,'(a,i8,es16.7)') 'merge volume and energy reconstruction', i, delta_E
            return
         end if

         star_PE1 = get_star_PE(s)
         call revise_star_radius(s, star_PE0, star_PE1, ierr)
         if (ierr /= 0) return

      end subroutine do_merge


      subroutine revise_star_radius(s, star_PE0, star_PE1, ierr)
         use star_utils, only: store_r_in_xh, get_lnR_from_xh
         type (star_info), pointer :: s
         real(dp), intent(in) :: star_PE0, star_PE1
         integer, intent(out) :: ierr
         integer :: k
         real(dp) :: frac
         logical :: keep_R_center_fixed
         include 'formats'
         ierr = 0
         if (star_PE1 == 0d0 .or. star_PE0 == star_PE1) return
         keep_R_center_fixed = &
            s% split_merge_amr_keep_R_center_fixed .and. s% R_center > 0d0
         if (keep_R_center_fixed) then
            call get_fixed_R_center_radius_scale(s, star_PE0, star_PE1, frac, ierr)
            if (ierr /= 0) return
         else
            frac = star_PE1/star_PE0
         end if
         if (s% model_number == -6918) write(*,1) 'frac', frac
         if (s% model_number == -6918) write(*,1) 'star_PE0', star_PE0
         if (s% model_number == -6918) write(*,1) 'star_PE1', star_PE1
         do k=1,s% nz
            if (keep_R_center_fixed) then
               s% r(k) = s% R_center + frac*(s% r(k) - s% R_center)
            else
               s% r(k) = s% r(k)*frac
            end if
            if (s% model_number == -6918) write(*,2) 's% r(k)', k, s% r(k)
            call store_r_in_xh(s, k, s% r(k))
            s% lnR(k) = get_lnR_from_xh(s,k)
         end do
         if (.not. keep_R_center_fixed) s% r_center = frac*s% r_center
      end subroutine revise_star_radius


      subroutine get_fixed_R_center_radius_scale(s, target_PE, current_PE, frac, ierr)
         type (star_info), pointer :: s
         real(dp), intent(in) :: target_PE, current_PE
         real(dp), intent(out) :: frac
         integer, intent(out) :: ierr
         integer :: iter
         real(dp) :: frac_lo, frac_hi, PE_lo, PE_hi, PE_mid

         ierr = 0
         frac = 1d0
         frac_lo = 0d0
         PE_lo = get_star_PE(s, frac_lo)
         if (target_PE >= 0d0 .or. PE_lo >= target_PE) then
            if (s% report_ierr) write(*,*) &
               'failed to bracket fixed R_center split/merge AMR PE correction'
            ierr = -1
            return
         end if

         frac_hi = 1d0
         PE_hi = current_PE
         do iter = 1, 100
            if (PE_hi >= target_PE) exit
            frac_hi = 2d0*frac_hi
            PE_hi = get_star_PE(s, frac_hi)
         end do
         if (PE_hi < target_PE) then
            if (s% report_ierr) write(*,*) &
               'failed to bracket fixed R_center split/merge AMR PE correction'
            ierr = -1
            return
         end if

         do iter = 1, 100
            frac = 0.5d0*(frac_lo + frac_hi)
            PE_mid = get_star_PE(s, frac)
            if (abs(PE_mid - target_PE) <= 1d-14*abs(target_PE)) return
            if (PE_mid < target_PE) then
               frac_lo = frac
            else
               frac_hi = frac
            end if
         end do
         frac = 0.5d0*(frac_lo + frac_hi)
      end subroutine get_fixed_R_center_radius_scale


      real(dp) function face_potential(s, k, scale) result(phi)
         type (star_info), pointer :: s
         integer, intent(in) :: k
         real(dp), intent(in) :: scale
         real(dp) :: r

         if (k > s% nz) then
            phi = 0d0
            if (s% R_center > 0d0) phi = -s% cgrav(s% nz)*s% M_center/s% R_center
            return
         end if
         r = s% r(k)
         if (scale /= 1d0) r = s% R_center + scale*(r - s% R_center)
         phi = -s% cgrav(k)*s% m(k)/r
      end function face_potential


      real(dp) function get_star_PE(s, frac, i_split, cell_PE_old) result(totPE)
         type (star_info), pointer :: s
         real(dp), optional, intent(in) :: frac, cell_PE_old
         integer, optional, intent(in) :: i_split
         integer :: k
         real(dp) :: scale, phi_inner, phi_outer, cell_PE

         scale = 1d0
         if (present(frac)) scale = frac

         ! Use the same face potentials as the energy equation.
         totPE = 0d0
         phi_inner = face_potential(s, s% nz+1, scale)
         do k=s% nz, 1, -1
            phi_outer = face_potential(s, k, scale)
            cell_PE = 0.5d0*s% dm(k)*(phi_inner + phi_outer)
            ! For the pre-split sum use the original shell in place of the two new cells.
            if (present(i_split) .and. present(cell_PE_old)) then
               if (k == i_split+1) cell_PE = 0d0
               if (k == i_split) cell_PE = cell_PE_old
            end if
            totPE = totPE + cell_PE
            phi_inner = phi_outer
         end do
      end function get_star_PE


      subroutine get_cell_energies(s, k, Etot, KE, PE, IE, Etrb)
         type (star_info), pointer :: s
         integer, intent(in) :: k
         real(dp), intent(out) :: Etot, KE, PE, IE, Etrb
         real(dp) :: dm, v0, v1
         include 'formats'
         dm = s% dm(k)
         if (s% u_flag) then
            KE = 0.5d0*dm*s% u(k)**2
         else if (s% v_flag) then
            v0 = s% v(k)
            if (k < s% nz) then
               v1 = s% v(k+1)
            else
               v1 = s% v_center
            end if
            KE = 0.25d0*dm*(v0**2 + v1**2)
         else
            KE = 0d0
         end if
         IE = s% energy(k)*dm
         if (s% RSP2_flag) then
            Etrb = pow2(s% w(k))*dm
         else
            Etrb = 0d0
         end if
         PE = 0.5d0*dm*(face_potential(s, k, 1d0) + face_potential(s, k+1, 1d0))
         Etot = IE + KE + PE + Etrb
         if (is_bad(Etot + IE + KE + PE) .or. &
             IE <= 0 .or. KE < 0) then
            write(*,2) 'nz', s% nz
            write(*,2) 'Etot', k, Etot
            write(*,2) 'IE', k, IE
            write(*,2) 'KE', k, KE
            write(*,2) 'PE', k, PE
            call mesa_error(__FILE__,__LINE__,'get_cell_energies')
         end if
      end subroutine get_cell_energies


      subroutine split1_non_negative( &
            val, grad, dr, dV, dVR, dVL, new_valL, new_valR)
         real(dp), intent(in) :: val, grad, dr, dV, dVR, dVL
         real(dp), intent(out) :: new_valL, new_valR
         real(dp) :: xL, xR, xML, xMR, xM, f
         include 'formats'
         new_valR = val
         new_valL = val
         if (val < 1d-99 .or. grad == 0d0) return
         xL = max(0d0, min(1d0, val - grad*dr/4))
         xR = max(0d0, min(1d0, val + grad*dr/4))
         xML = xL*dVL
         xMR = xR*dVR
         xM = val*dV
         if (xM < 1d-99 .or. xML + xMR < 1d-99) then
            new_valR = val
            new_valL = val
         else
            f = xM/(xML + xMR)
            new_valR = f*xR
            new_valL = f*xL
         end if
      end subroutine split1_non_negative


      subroutine split1_non_negative_mass_weighted( &
            val, grad, dr, dm, dmR, dmL, min_val, max_val, new_valL, new_valR)
         real(dp), intent(in) :: val, grad, dr, dm, dmR, dmL, min_val, max_val
         real(dp), intent(out) :: new_valL, new_valR
         real(dp) :: delta_val, f

         new_valR = val
         new_valL = val
         if (val <= 0d0 .or. grad == 0d0) return

         delta_val = 0.5d0*grad*dr
         new_valR = val + dmL*delta_val/dm
         new_valL = val - dmR*delta_val/dm
         f = 1d0
         if (new_valR < min_val) f = min(f, (val - min_val)/(val - new_valR))
         if (new_valR > max_val) f = min(f, (max_val - val)/(new_valR - val))
         if (new_valL < min_val) f = min(f, (val - min_val)/(val - new_valL))
         if (new_valL > max_val) f = min(f, (max_val - val)/(new_valL - val))
         delta_val = max(0d0, f)*delta_val
         new_valR = val + dmL*delta_val/dm
         new_valL = val - dmR*delta_val/dm
      end subroutine split1_non_negative_mass_weighted


      subroutine do_split(s, i_split, species, tau_center, grad_xa, new_xa, ierr)
         use alloc, only: reallocate_star_info_arrays
         use star_utils, only: set_rmid, store_r_in_xh
         type (star_info), pointer :: s
         integer, intent(in) :: i_split, species
         real(dp) :: tau_center, grad_xa(species), new_xa(species)
         integer, intent(out) :: ierr
         integer :: i, ip, j, jp, q, nz, nz_old, &
            iR, iC, iL, nh
         real(dp) :: &
            cell_Esum_old, cell_KE_old, cell_PE_old, cell_IE_old, cell_Etrb_old, &
            rho_RR, rho_iR, rR, rL, dr, dr_old, rC, dV, dVR, dVL, dM, dML, dMR, rho, &
            v, energy, v2_R, energy_R, rho_R, energy_C, rho_C, v2_L, energy_L, rho_L, &
            dLeft, dRght, dCntr, grad_rho, grad_energy, grad_v, &
            sumx, sumxp, new_xaL, new_xaR, star_PE0, star_PE1, &
            grad_alpha, min_alpha, max_alpha, f, new_alphaL, new_alphaR, v_R, v_C, v_L, min_dm, &
            mlt_vcL, mlt_vcR, tauL, tauR, etrb, etrb_L, etrb_C, etrb_R, grad_etrb, &
            u_R, u_L, delta_u, delta_KE, delta_KE_div_dm, &
            min_stencil_energy, max_stencil_energy, max_delta_KE_div_dm, &
            pressure_R, pressure_C, pressure_L, grad_pressure, pressure_difference_target, &
            lnT_R, lnT_C, lnT_L, &
            min_stencil_pressure, max_stencil_pressure, min_stencil_lnT, max_stencil_lnT, &
            superad_reduction_factorL, superad_reduction_factorR, Y_faceL, Y_faceR
         logical :: done, use_new_grad_rho, use_pressure_reconstruction, pressure_reconstructed
         logical :: remap_tdc, use_volume, fit_volume, volume_reconstructed, local_energy
         real(dp) :: volume, delta_E, delta_P, delta_lnT, dP1, dP2, dlnT1, dlnT2
         real(dp) :: mid_weight, from_outer, j_inner
         include 'formats'

         ierr = 0
         call get_reconstruction_flags(s, remap_tdc, use_volume, use_pressure_reconstruction)
         s% need_to_setvars = .true.
         nz = s% nz
         nh = s% num_superad_reduction_history
         s% num_hydro_splits = s% num_hydro_splits + 1
         done = .false.
         nz_old = nz

         i = i_split
         ip = i+1

         call get_cell_energies( &
            s, i, cell_Esum_old, cell_KE_old, cell_PE_old, cell_IE_old, cell_Etrb_old)

         rR = s% r(i)
         mlt_vcR = s% mlt_vc(i)
         superad_reduction_factorR = s% superad_reduction_factor(i)
         if (i == nz) then
            rL = s% R_center
            mlt_vcL = 0d0
            superad_reduction_factorL = 1d0
            tauL = tau_center
         else
            rL = s% r(ip)
            mlt_vcL = s% mlt_vc(ip)
            superad_reduction_factorL = s% superad_reduction_factor(ip)
            tauL = s% tau(ip)
         end if

         Y_faceR = 0d0
         Y_faceL = 0d0
         if (s% RSP2_flag) then
            Y_faceR = s% Y_face(i)
            Y_faceL = Y_faceR
            if (i < nz) Y_faceL = s% Y_face(ip)
         end if

         tauR = s% tau(i)
         if (i == nz) then
            tauL = tau_center
         else
            tauL = s% tau(ip)
         end if
         if (is_bad(tauL+tauR)) then
            !$omp critical (adjust_mesh_split_merge_crit1)
            write(*,2) 'tauL', ip, tauL
            write(*,2) 'tauR', i, tauR
            write(*,2) 'nz', nz
            call mesa_error(__FILE__,__LINE__,'do_split')
            !$omp end critical (adjust_mesh_split_merge_crit1)
         end if

         dr = rR - rL
         dr_old = dr
         rC = 0.5d0*(rR + rL)  ! split at center by radius

         dV = four_thirds_pi*(rR*rR*rR - rL*rL*rL)
         dVR = four_thirds_pi*(rR*rR*rR - rC*rC*rC)
         dVL = dV - dVR

         dm = s% dm(i)
         rho = dm/dV

         if (s% u_flag) then
            v = s% u(i)
         else  ! not used
            v = 0d0
         end if

         energy = s% energy(i)
         etrb = 0d0
         if (s% RSP2_flag) etrb = pow2(s% w(i))

         ! use iR, iC, and iL for getting values to determine slopes
         if (i > 1 .and. i < nz_old) then
            iR = i-1
            iC = i
            iL = i+1
         else if (i == 1) then
            iR = 1
            iC = 2
            iL = 3
         else  ! i == nz_old
            iR = nz_old-2
            iC = nz_old-1
            iL = nz_old
         end if

         energy_R = s% energy(iR)
         energy_C = s% energy(iC)
         energy_L = s% energy(iL)
         fit_volume = use_volume .and. i > 1 .and. i < nz_old
         if (fit_volume) then
            volume = shell_volume(s, i)
            rho_R = s% dm(iR)/shell_volume(s, iR)
            rho_C = s% dm(iC)/volume
            rho_L = s% dm(iL)/shell_volume(s, iL)
         else
            rho_R = s% dm(iR)/get_dV(s,iR)
            rho_C = s% dm(iC)/get_dV(s,iC)
            rho_L = s% dm(iL)/get_dV(s,iL)
         end if
         min_stencil_energy = min(energy_R, energy_C, energy_L)
         max_stencil_energy = max(energy_R, energy_C, energy_L)

         ! Pressure reconstruction needs a fresh thermodynamic stencil.
         min_stencil_pressure = 0d0
         max_stencil_pressure = 0d0
         min_stencil_lnT = 0d0
         max_stencil_lnT = 0d0
         if (use_pressure_reconstruction) then
            ! Earlier AMR operations can move cells and rescale radii without
            ! refreshing Peos or lnT. Evaluate the current stencil from rho/e/xa.
            call eval_split_pressure( &
               s, iR, rho_R, energy_R, s% lnT(iR), pressure_R, lnT_R, ierr)
            if (ierr /= 0) return
            call eval_split_pressure( &
               s, iC, rho_C, energy_C, s% lnT(iC), pressure_C, lnT_C, ierr)
            if (ierr /= 0) return
            call eval_split_pressure( &
               s, iL, rho_L, energy_L, s% lnT(iL), pressure_L, lnT_L, ierr)
            if (ierr /= 0) return
            min_stencil_pressure = min(pressure_R, pressure_C, pressure_L)
            max_stencil_pressure = max(pressure_R, pressure_C, pressure_L)
            min_stencil_lnT = min(lnT_R, lnT_C, lnT_L)
            max_stencil_lnT = max(lnT_R, lnT_C, lnT_L)
            if (fit_volume) then
               ! The two new cell centers are separated by half the original mass.
               dP1 = (pressure_C - pressure_R)*dm/(dm + s% dm(iR))
               dP2 = (pressure_L - pressure_C)*dm/(dm + s% dm(iL))
               dlnT1 = (lnT_C - lnT_R)*dm/(dm + s% dm(iR))
               dlnT2 = (lnT_L - lnT_C)*dm/(dm + s% dm(iL))
               delta_P = minmod(0.5d0*(dP1 + dP2), 2d0*dP1, 2d0*dP2)
               delta_lnT = minmod(0.5d0*(dlnT1 + dlnT2), 2d0*dlnT1, 2d0*dlnT2)
            end if
         end if

         ! get gradients before move cell contents

         if (iL == nz_old) then
            dLeft = 0.5d0*(s% r(iC) - s% R_center)
         else
            dLeft = 0.5d0*(s% r(iC) - s% r(iL+1))
         end if
         dRght = 0.5d0*(s% r(iR) - s% r(iL))
         dCntr = dLeft + dRght

         if (s% equal_split_density_amr) then  ! same density in both parts
            rho_RR = 0
            grad_rho = 0d0
            use_new_grad_rho = .false.
         else if (.false.) then
            rho_RR = s% dm(iR-1)/get_dV(s,iR-1)
            grad_rho = 2*(rho_RR - rho_R)/(s% r(iR-1) - s% r(iR+1))
            use_new_grad_rho = .true.
         else
            rho_RR = 0
            grad_rho = get1_grad(rho_L, rho_C, rho_R, dLeft, dCntr, dRght)
            use_new_grad_rho = .false.
         end if

         grad_energy = get1_grad(energy_L, energy_C, energy_R, dLeft, dCntr, dRght)
         if (use_pressure_reconstruction) then
            grad_pressure = get1_grad(pressure_L, pressure_C, pressure_R, dLeft, dCntr, dRght)
            pressure_difference_target = -0.5d0*grad_pressure*dr_old
         end if

         if (s% RTI_flag) then
            grad_alpha = get1_grad( &
               s% alpha_RTI(iL), s% alpha_RTI(iC), s% alpha_RTI(iR), dLeft, dCntr, dRght)
            min_alpha = max(0d0, min( &
               s% alpha_RTI(iL), s% alpha_RTI(iC), s% alpha_RTI(iR)))
            max_alpha = max(s% alpha_RTI(iL), s% alpha_RTI(iC), s% alpha_RTI(iR))
         end if

         grad_etrb = 0d0
         if (s% RSP2_flag) then
            etrb_R = pow2(s% w(iR))
            etrb_C = pow2(s% w(iC))
            etrb_L = pow2(s% w(iL))
            grad_etrb = get1_grad(etrb_L, etrb_C, etrb_R, dLeft, dCntr, dRght)
         end if

         if (s% u_flag) then
            v_R = s% u(iR)
            v_C = s% u(iC)
            v_L = s% u(iL)
            grad_v = get1_grad(v_L, v_C, v_R, dLeft, dCntr, dRght)
         else if (s% v_flag) then
            if (s% RSP2_flag) then
               v_L = s% v_center
               if (i < nz_old) v_L = s% v(ip)
            else if (iL == s% nz) then
               v_L = s% v_center
            else
               v_L = s% v(ip)
            end if
            v2_L = v_L*v_L
            v_R = s% v(i)
            v2_R = v_R*v_R
         end if

         do q = 1, species
            grad_xa(q) = get1_grad( &
               s% xa(q,iL), s% xa(q,iC), s% xa(q,iR), dLeft, dCntr, dRght)
         end do

         nz = nz + 1
         s% nz = nz
         call reallocate_star_info_arrays(s, ierr)
         if (ierr /= 0) then
            write(*,2) 'reallocate_star_info_arrays ierr', ierr
            call mesa_error(__FILE__,__LINE__,'split failed')
         end if

         if (i_split < nz_old) then  ! move i_split..nz-1 to i_split+1..nz
            do j=nz-1,i_split,-1
               jp = j+1
               do q=1,species
                  s% xa(q,jp) = s% xa(q,j)
               end do
               do q=1,s% nvar_hydro
                  s% xh(q,jp) = s% xh(q,j)
               end do
               s% r(jp) = s% r(j)
               s% rmid(jp) = s% rmid(j)
               s% dm(jp) = s% dm(j)
               s% m(jp) = s% m(j)
               s% dq(jp) = s% dq(j)
               s% q(jp) = s% q(j)
               if (s% u_flag) then
                  s% u(jp) = s% u(j)
               else if (s% v_flag) then
                  s% v(jp) = s% v(j)
               end if
               if (s% RSP2_flag) then
                  s% w(jp) = s% w(j)
                  s% Y_face(jp) = s% Y_face(j)
               end if
               s% energy(jp) = s% energy(j)
               s% dPdr_dRhodr_info(jp) = s% dPdr_dRhodr_info(j)
               s% cgrav(jp) = s% cgrav(j)
               s% alpha_mlt(jp) = s% alpha_mlt(j)
               s% lnT(jp) = s% lnT(j)
               s% D_mix(jp) = s% D_mix(j)
               s% mlt_vc(jp) = s% mlt_vc(j)
               s% superad_reduction_factor(jp) = s% superad_reduction_factor(j)
               s% superad_reduction_history_du(1:nh,jp) = s% superad_reduction_history_du(1:nh,j)
               s% superad_reduction_history_eta_du(1:nh,jp) = s% superad_reduction_history_eta_du(1:nh,j)
               s% csound(jp) = s% csound(j)
               s% tau(jp) = s% tau(j)
               s% opacity(jp) = s% opacity(j)
               s% amr_split_merge_has_undergone_remesh(jp) = s% amr_split_merge_has_undergone_remesh(j)
               if (s% RTI_flag) s% alpha_RTI(jp) = s% alpha_RTI(j)
               if (s% rotation_flag) s% j_rot(jp) = s% j_rot(j)
            end do
         end if
         s% amr_split_merge_has_undergone_remesh(i) = .true.
         s% amr_split_merge_has_undergone_remesh(ip) = .true.

         dM = rho*dV
         if (.not. use_new_grad_rho) then  ! do it the old way

            rho_L = rho - grad_rho*dr/4
            rho_R = rho + grad_rho*dr/4
            if (grad_rho == 0d0 .or. &
                  rho_L <= 0d0 .or. &
                  rho_R <= 0d0) then
               rho_R = rho
               rho_L = rho
               dML = rho_L*dVL
               dMR = dM - dML  ! should = rhoR*dVR
            else
               dML = rho_L*dVL
               dMR = rho_R*dVR
               f = dM/(dML + dMR)
               rho_L = f*rho_L
               rho_R = f*rho_R
               dML = rho_L*dVL
               dMR = rho_R*dVR
               if (abs(dML + dMR - dM) > 1d-14*dM) then
                  write(*,2) '(dML + dMR - dM)/dM', i, (dML + dMR - dM)/dM
                  call mesa_error(__FILE__,__LINE__,'split')
               end if
               dMR = dM - dML
            end if

         else

            ! at this point, rho_R is the density of the cell iR
            ! we are about to redefine it as the density of the right 1/2 of the split
            ! similarly for rho_L
            rho_iR = rho_R
            dR = -(dRght/4 + (s% r(iR) - s% r(iC))/2)
            rho_R = rho_iR + grad_rho*dR
            dMR = rho_R*dVR
            dML = dM - dMR
            rho_L = dML/dVL
            if (rho_R <= 1d-16 .or. rho_L <= 1d-16) then
   !$omp critical (adjust_mesh_split_merge_crit2)
               write(*,'(A)')
               write(*,2) 'nz', nz
               write(*,2) 'rho_RR', iR-1, rho_RR
               write(*,2) 'rho_iR', iR, rho_iR
               write(*,2) 'rho', iC, rho
               write(*,2) 's% r(iR-1)', iR-1, s% r(iR-1)
               write(*,2) 's% r(iR)', iR, s% r(iR)
               write(*,2) 's% r(iR+1)', iR+1, s% r(iR+1)
               write(*,2) 'rho_RR', iR-1, rho_RR
               write(*,2) 'rho_iR', iR, rho_iR
               write(*,2) 'rho_RR - rho_iR', iR, rho_RR - rho_iR
               write(*,2) 'dr for right', iR, (s% r(iR-1) - s% r(iR+1))/2
               write(*,2) 'grad_rho', iR, grad_rho
               write(*,'(A)')
               write(*,2) 's% r(iL)', iL, s% r(iL)
               write(*,2) 'dR', iC, dR
               write(*,2) 'dRho', iC, grad_rho*dR
               write(*,2) 'rho_R', iC, rho_R
               write(*,2) 'rho_L', iC, rho_L
               write(*,'(A)')
               call mesa_error(__FILE__,__LINE__,'failed in do_split extrapolation of density from above')
   !$omp end critical  (adjust_mesh_split_merge_crit2)
            end if

         end if

         min_dm = s% split_merge_amr_dq_min*s% xmstar
         if (dML < min_dm .or. dMR < min_dm) then
            rho_R = rho
            rho_L = rho
            dM = rho*dV
            dML = rho_L*dVL
            dMR = dM - dML  ! should = rhoR*dVR
         end if
         dMR = dm - dML

         energy_R = energy + grad_energy*dr/4
         energy_L = (dm*energy - dmR*energy_R)/dmL
         if (energy_R < 0d0 .or. energy_L < 0d0) then
            energy_R = energy
            energy_L = energy
         end if

         s% energy(i) = energy_R
         s% energy(ip) = energy_L

         if (s% RSP2_flag) then
            etrb_R = etrb + grad_etrb*dr/4
            etrb_L = (dm*etrb - dmR*etrb_R)/dmL
            if (etrb_R < 0d0 .or. etrb_L < 0d0) then
               etrb_R = etrb
               etrb_L = etrb
            end if
            s% w(i) = sqrt(max(0d0,etrb_R))
            s% w(ip) = sqrt(max(0d0,etrb_L))
         end if

         if (s% u_flag) then
            ! Preserve momentum and take the resolved velocity variance from internal energy.
            delta_u = 0.5d0*grad_v*dr
            delta_KE = 0.5d0*dMR*dML*pow2(delta_u)/dm
            delta_KE_div_dm = delta_KE/dm
            ! Do not let the kinetic-energy correction create a new internal-energy minimum.
            max_delta_KE_div_dm = max(0d0, &
               min(s% energy(i), s% energy(ip)) - min_stencil_energy)
            if (delta_KE_div_dm > max_delta_KE_div_dm) then
               if (max_delta_KE_div_dm > 0d0) then
                  delta_u = delta_u*sqrt(max_delta_KE_div_dm/delta_KE_div_dm)
                  delta_KE_div_dm = max_delta_KE_div_dm
               else
                  delta_u = 0d0
                  delta_KE_div_dm = 0d0
               end if
            end if
            u_R = v + dML*delta_u/dm
            u_L = v - dMR*delta_u/dm
            s% u(i) = u_R
            s% u(ip) = u_L
            s% energy(i) = s% energy(i) - delta_KE_div_dm
            s% energy(ip) = s% energy(ip) - delta_KE_div_dm
         else if (s% v_flag) then
            if (s% RSP2_flag) then
               s% v(ip) = v_R + (v_L - v_R)*dMR/dm
               delta_KE = cell_KE_old - 0.25d0*( &
                  dMR*(v2_R + pow2(s% v(ip))) + dML*(pow2(s% v(ip)) + v2_L))
               s% energy(i) = s% energy(i) + delta_KE/dm
               s% energy(ip) = s% energy(ip) + delta_KE/dm
            else
               s% v(ip) = sqrt(0.5d0*(v2_L + v2_R))
            end if
         end if

         if (s% RTI_flag) then  ! set new alpha
            if (i == 1) then
               s% alpha_RTI(ip) = s% alpha_RTI(i)
            else
               ! Preserve the mass-weighted RTI scalar when child densities differ.
               call split1_non_negative_mass_weighted( &
                  s% alpha_RTI(i), grad_alpha, &
                  dr, dm, dMR, dML, min_alpha, max_alpha, new_alphaL, new_alphaR)
               s% alpha_RTI(i) = new_alphaR
               s% alpha_RTI(ip) = new_alphaL
            end if
            s% dPdr_dRhodr_info(ip) = s% dPdr_dRhodr_info(i)
         end if

         if (s% RSP2_flag) then
            s% Y_face(ip) = Y_faceR + (Y_faceL - Y_faceR)*dMR/dM
            s% xh(s% i_Y,i) = s% Y_face(i)
            s% xh(s% i_Y,ip) = s% Y_face(ip)
            s% xh(s% i_w,i) = s% w(i)
            s% xh(s% i_w,ip) = s% w(ip)
         end if

         ! These are face-based, so a split creates new interior face values here.
         ! Interpolate using the same left/right orientation as tau(ip).
         if (remap_tdc) then
            ! The mass integral of turbulent energy uses the squared face velocities.
            f = dMR/dM
            s% mlt_vc(ip) = sqrt((1d0-f)*pow2(mlt_vcR) + f*pow2(mlt_vcL))
         else
            s% mlt_vc(ip) = mlt_vcR + (mlt_vcL - mlt_vcR)*dMR/dM
         end if
         ! Derive the applied factor from the interpolated history.
         if (nh > 0) then
            f = dMR/dM
            if (i < nz_old) then
               ! The shift leaves the original inner face at ip+1.
               s% superad_reduction_history_du(1:nh,ip) = &
                  (1d0-f)*s% superad_reduction_history_du(1:nh,i) + f*s% superad_reduction_history_du(1:nh,ip+1)
               s% superad_reduction_history_eta_du(1:nh,ip) = &
                  (1d0-f)*s% superad_reduction_history_eta_du(1:nh,i) + f*s% superad_reduction_history_eta_du(1:nh,ip+1)
            else
               ! The inner boundary has no reduction.
               s% superad_reduction_history_du(1:nh,ip) = s% superad_reduction_history_du(1:nh,i)
               s% superad_reduction_history_eta_du(1:nh,ip) = &
                  (1d0-f)*s% superad_reduction_history_eta_du(1:nh,i) + f*s% superad_reduction_history_du(1:nh,i)
            end if
            s% superad_reduction_factor(ip) = &
               1d0/superad_history_integral( &
                  s% superad_reduction_history_du(1:nh,ip), s% superad_reduction_history_eta_du(1:nh,ip), 1d0)
         else
            s% superad_reduction_factor(ip) = superad_reduction_factorR + &
               (superad_reduction_factorL - superad_reduction_factorR)*dMR/dM
         end if

         s% tau(ip) = tauR + (tauL - tauR)*dMR/dM
         if (is_bad(s% tau(ip))) then
            write(*,2) 'tau', ip, s% tau(ip), tauL, tauR, dMR/dM
            call mesa_error(__FILE__,__LINE__,'split')
         end if

         if (i == 1) then
            do q=1,species
               s% xa(q,ip) = s% xa(q,i)
            end do
         else  ! split mass fractions
            ! check that sum of grads for mass fractions is 0
            sumx = sum(grad_xa)
            if (sumx > 0) then  ! reduce largest grad
               j = maxloc(grad_xa, dim=1)
            else  ! increase smallest grad
               j = minloc(grad_xa, dim=1)
            end if
            grad_xa(j) = 0
            grad_xa(j) = -sum(grad_xa)
            if (s% u_flag .or. s% RSP2_flag) then
               ! A common slope limiter preserves sum(xa) and each species mass.
               f = 1d0
               do q = 1, species
                  new_xaR = grad_xa(q)*dr/4d0
                  new_xaL = -dMR*new_xaR/dML
                  if (new_xaR > 0d0) f = min(f, (1d0-s% xa(q,i))/new_xaR)
                  if (new_xaR < 0d0) f = min(f, -s% xa(q,i)/new_xaR)
                  if (new_xaL > 0d0) f = min(f, (1d0-s% xa(q,i))/new_xaL)
                  if (new_xaL < 0d0) f = min(f, -s% xa(q,i)/new_xaL)
               end do
               do q = 1, species
                  new_xaR = f*grad_xa(q)*dr/4d0
                  s% xa(q,ip) = s% xa(q,i) - dMR*new_xaR/dML
                  s% xa(q,i) = s% xa(q,i) + new_xaR
               end do
            else
               do q = 1, species
                  call split1_non_negative( &
                     s% xa(q,i), grad_xa(q), &
                     dr, dV, dVR, dVL, new_xaL, new_xaR)
                  s% xa(q,i) = new_xaR
                  s% xa(q,ip) = new_xaL
               end do
            end if
            !check mass fractions >= 0 and <= 1 and sum to 1.0
            do q = 1, species
               s% xa(q,i) = min(1d0, max(0d0, s% xa(q,i)))
               s% xa(q,ip) = min(1d0, max(0d0, s% xa(q,ip)))
            end do
            sumx = sum(s% xa(1:species,i))
            sumxp = sum(s% xa(1:species,ip))
            do q = 1, species
               s% xa(q,i) = s% xa(q,i)/sumx
               s% xa(q,ip) = s% xa(q,ip)/sumxp
            end do
         end if

         if (s% u_flag) s% u_face_ad(ip)%val = 0.5d0*(s% u(i) + s% u(ip))
            ! just for setting u_face_start so don't need partials

         ! r, q, m, u_face unchanged for face i
         dVR = dV - dVL
         dmR = s% dm(i) - dmL
         s% dm(i) = dmR
         s% dq(i) = s% dm(i)/s% xmstar

         s% r(ip) = rC
         s% m(ip) = s% m(i) - s% dm(i)  ! <<< using new value dm(i)
         s% q(ip) = s% q(i) - s% dq(i)  ! <<< using new value dq(i)
         s% dm(ip) = dmL
         s% dq(ip) = s% dm(ip)/s% xmstar
         ! Set the central face mass before evaluating the rotation weights.
         if (s% rotation_flag .and. i == nz_old .and. s% R_center == 0d0) then
            s% m(ip) = s% M_center + dmL
            s% q(ip) = s% dq(ip)
         end if

         s% cgrav(ip) = s% cgrav(i)
         s% alpha_mlt(ip) = s% alpha_mlt(i)
         s% lnT(ip) = s% lnT(i)
         s% T(ip) = s% T(i)
         s% D_mix(ip) = s% D_mix(i)
         s% csound(ip) = s% csound(i)
         s% opacity(ip) = s% opacity(i)
         if (s% RTI_flag) s% alpha_RTI(ip) = s% alpha_RTI(i)

         if (s% rotation_flag) then
            ! Keep j_rot on the original faces. At the center j_rot is zero.
            call rotation_pair(s,i,mid_weight,from_outer)
            j_inner = 0d0
            if (i < nz_old) j_inner = s% j_rot(ip+1)
            s% j_rot(ip) = j_inner + from_outer/mid_weight*(s% j_rot(i)-j_inner)
         end if

         volume_reconstructed = .false.
         if (fit_volume) then
            f = dmR/(dmR + dmL)
            call reconstruct_split_volume_and_energy( &
               s, i, f, volume, pressure_C, delta_P, delta_lnT, min_stencil_pressure, max_stencil_pressure, &
               min_stencil_lnT, max_stencil_lnT, min_stencil_energy, max_stencil_energy, volume_reconstructed)
         end if

         if (s% i_lum /= 0) then
            if (volume_reconstructed) then
               ! The new face can move away from the radial midpoint. Interpolate L in mass.
               s% xh(s% i_lum,ip) = (1d0-f)*s% xh(s% i_lum,i) + f*s% xh(s% i_lum,ip+1)
            else if (ip < nz_old) then
               s% xh(s% i_lum,ip) = &
                  0.5d0*(s% xh(s% i_lum,i) + s% xh(s% i_lum,ip+1))
            else
               s% xh(s% i_lum,ip) = &
                  0.5d0*(s% xh(s% i_lum,i) + s% L_center)
            end if
         end if

         call store_r_in_xh(s, ip, s% r(ip))
         if (s% u_flag) then
            s% xh(s% i_u,i) = s% u(i)
            s% xh(s% i_u,ip) = s% u(ip)
         else if (s% v_flag) then
            s% xh(s% i_v,i) = s% v(i)
            s% xh(s% i_v,ip) = s% v(ip)
         end if
         if (s% RTI_flag) then
            s% xh(s% i_alpha_RTI,i) = s% alpha_RTI(i)
            s% xh(s% i_alpha_RTI,ip) = s% alpha_RTI(ip)
         end if

         s% rmid_start(i) = -1
         s% rmid_start(ip) = -1
         call set_rmid(s, i, ip, ierr)
         if (ierr /= 0 .or. volume_reconstructed) return

         ! At fixed split volumes, balance the energy locally before matching pressure.
         local_energy = .false.
         if (use_volume) then
            delta_E = split_delta_energy(s, i, dmR/dm, s% r(ip))
            local_energy = minval(s% energy(i:ip)) > delta_E
            if (local_energy) s% energy(i:ip) = s% energy(i:ip) - delta_E
         end if

         call update_xh_eos_and_kap(s,i,species,new_xa,ierr)
         if (ierr /= 0) return  ! call mesa_error(__FILE__,__LINE__,'update_xh_eos_and_kap failed in do_split')

         call update_xh_eos_and_kap(s,ip,species,new_xa,ierr)
         if (ierr /= 0) return  ! call mesa_error(__FILE__,__LINE__,'update_xh_eos_and_kap failed in do_split')

         if (.not. local_energy) then
            star_PE0 = get_star_PE(s, i_split=i, cell_PE_old=cell_PE_old)
            star_PE1 = get_star_PE(s)
            call revise_star_radius(s, star_PE0, star_PE1, ierr)
            if (ierr /= 0) return
         end if

         pressure_reconstructed = .false.
         if (use_pressure_reconstruction) then
            call reconstruct_split_pressure( &
               s, i, ip, pressure_difference_target, &
               min_stencil_energy, max_stencil_energy, &
               min_stencil_pressure, max_stencil_pressure, &
               min_stencil_lnT, max_stencil_lnT, pressure_reconstructed)
         end if
         if (pressure_reconstructed) then
            call update_xh_eos_and_kap(s,i,species,new_xa,ierr)
            if (ierr /= 0) return
            call update_xh_eos_and_kap(s,ip,species,new_xa,ierr)
            if (ierr /= 0) return
         end if

      end subroutine do_split


      subroutine get_reconstruction_flags(s, remap_tdc, use_volume, use_pressure)
         type (star_info), pointer :: s
         logical, intent(out) :: remap_tdc
         logical, optional, intent(out) :: use_volume, use_pressure
         logical :: pressure, volume

         pressure = s% split_merge_amr_reconstruct_volume_and_energy .and. &
            (s% u_flag .or. (s% RSP2_flag .and. s% v_flag))
         volume = pressure .and. (s% RSP2_flag .or. s% mlt_Pturb_factor == 0d0) .and. &
            .not. (s% RTI_flag .or. s% use_mass_corrections .or. s% equal_split_density_amr)
         ! A custom or tidal moment of inertia need not be a function of local radius and j.
         if (s% rotation_flag .and. s% include_rotation_in_total_energy) &
            volume = volume .and. .not. (s% use_other_eval_i_rot .or. associated(s% binary_other_irot))

         ! RSP2 evolves w and Y even when MLT_option is TDC.
         remap_tdc = volume .and. .not. s% RSP2_flag .and. s% MLT_option == 'TDC'
         if (present(use_volume)) use_volume = volume
         if (present(use_pressure)) use_pressure = pressure
      end subroutine get_reconstruction_flags


      logical function merge_preserves_tdc(s, i, ip, new_vc)
         type (star_info), pointer :: s
         integer, intent(in) :: i, ip
         real(dp), optional, intent(out) :: new_vc(2)
         real(dp) :: dm(4), vc(3), after(2)

         ! Missing neighbors contribute no mass. The inner boundary has zero speed.
         dm = [0d0, s% dm(i:ip), 0d0]
         vc = [s% mlt_vc(i:ip), 0d0]
         if (i > 1) dm(1) = s% dm(i-1)
         if (ip < s% nz) then
            dm(4) = s% dm(ip+1)
            vc(3) = s% mlt_vc(ip+1)
         end if
         ! A merge can always redistribute the energy if both faces are free.
         merge_preserves_tdc = .true.
         if (.not. present(new_vc) .and. i > 1 .and. vc(1) /= 0d0 .and. vc(3) /= 0d0) return
         call remap_tdc_merge(dm, vc, after, merge_preserves_tdc)
         if (present(new_vc)) new_vc = after
      end function merge_preserves_tdc


      subroutine remap_tdc_merge(dm, vc, new_vc, can_merge)
         ! Include the mass of each neighbor that shares a surviving face.
         real(dp), intent(in) :: dm(4), vc(3)
         real(dp), intent(out) :: new_vc(2)
         logical, intent(out) :: can_merge
         real(dp) :: mass, v2(2), mid, weight(2), delta, goal(2), capacity, fraction

         new_vc = [vc(1), vc(3)]
         can_merge = .true.
         mass = dm(2) + dm(3)
         v2 = pow2(new_vc)
         mid = pow2(vc(2))
         ! The common factor 3/4 cancels in the turbulent energy balance.
         delta = dm(3)*(mid - v2(1)) + dm(2)*(mid - v2(2))
         if (delta == 0d0) return

         weight = [dm(1) + mass, dm(4) + mass]
         goal = max(mid, maxval(v2))
         if (delta < 0d0) goal = min(mid, minval(v2))
         ! Do not extend convection across a face where the velocity vanishes.
         where (v2 == 0d0) goal = 0d0
         if (dm(1) == 0d0) goal(1) = v2(1)  ! keep the surface speed fixed
         capacity = dot_product(weight, goal - v2)
         can_merge = abs(delta) <= abs(capacity)
         if (.not. can_merge) return

         fraction = delta/capacity
         if (fraction <= 0.5d0) then
            v2 = v2 + fraction*(goal - v2)
         else
            ! Evaluate from the other endpoint to avoid loss of precision near zero.
            fraction = ((dm(1) + dm(2))*(goal(1) - v2(1)) + &
               (dm(3) + dm(4))*(goal(2) - v2(2)) + &
               dm(3)*(goal(1) - mid) + dm(2)*(goal(2) - mid))/capacity
            v2 = goal + max(0d0, fraction)*(v2 - goal)
         end if
         new_vc = sqrt(v2)
      end subroutine remap_tdc_merge


      real(dp) function shell_volume(s, k) result(volume)
         use star_utils, only: get_rho_and_lnd_from_xh
         type (star_info), pointer :: s
         integer, intent(in) :: k
         real(dp) :: ro, ri, rho, lnd, mass_volume, err

         ro = s% r(k)
         ri = s% R_center
         if (k < s% nz) ri = s% r(k+1)
         volume = four_thirds_pi*(ro - ri)*(ro*ro + ri*(ro + ri))
         if (ri <= 0d0) return
         ! Prefer dm/rho when rounding lnR accounts for the difference in a thin shell.
         call get_rho_and_lnd_from_xh(s, k, rho, lnd)
         if (rho <= 0d0) return
         mass_volume = s% dm(k)/rho
         err = log(ro) - log(ri) - log1p(mass_volume/(four_thirds_pi*pow3(ri)))/3d0
         if (abs(err) <= 0.5d0*(spacing(log(ro)) + spacing(log(ri)))) volume = mass_volume
      end function shell_volume


      real(dp) function split_delta_energy(s, i, f, r_mid, merged_j, dE_dlnR) result(delta)
         ! Specific mechanical energy of the split pair minus that of the unsplit shell.
         ! The velocity remap has already accounted for the radial kinetic energy.
         use hydro_rotation, only: w_div_w_roche_jrot, eval_i_rot
         type (star_info), pointer :: s
         integer, intent(in) :: i
         real(dp), intent(in) :: f, r_mid
         real(dp), optional, intent(in) :: merged_j(2)
         real(dp), optional, intent(out) :: dE_dlnR
         real(dp) :: ro, ri, mi, inner_term, outer, middle, inner, dm, dErot_dlnR
         real(dp) :: G_mid, dG_outer, dG_inner, mid_weight, from_outer, w

         ! Use radius and gravity differences to avoid cancellation in thin shells.
         G_mid = s% cgrav(i+1)
         dG_outer = s% cgrav(i) - G_mid
         ro = s% r(i)
         ri = s% R_center
         mi = s% M_center
         if (i+1 < s% nz) then
            ri = s% r(i+2)
            mi = s% m(i+2)
            dG_inner = f*(s% cgrav(i+2) - G_mid)
         else
            ! At R_center the potential uses cgrav of the innermost cell on each mesh.
            dG_inner = dG_outer
         end if
         inner_term = -f*mi
         if (ri > 0d0) then
            inner_term = f*mi*(r_mid-ri)/ri
         else if (s% rotation_flag) then
            ! Use the actual mass of the new face at the center.
            inner_term = (1d0-f)*s% m(i) - s% m(i+1)
         end if
         delta = 0.5d0*G_mid/r_mid*((1d0-f)*s% m(i)*(r_mid-ro)/ro + inner_term)
         delta = delta + 0.5d0*(1d0-f)*dG_outer*s% m(i)/ro
         if (ri > 0d0) delta = delta + 0.5d0*dG_inner*mi/ri
         if (present(dE_dlnR)) dE_dlnR = 0.5d0*G_mid*s% m(i+1)/r_mid
         if (.not. (s% rotation_flag .and. s% include_rotation_in_total_energy)) return

         outer = face_energy(i, ro, s% j_rot(i))
         inner = 0d0
         if (i+1 < s% nz) inner = face_energy(i+2, ri, s% j_rot(i+2))
         call rotation_pair(s,i,mid_weight,from_outer)
         dm = s% dm(i) + s% dm(i+1)
         middle = face_energy(i+1, r_mid, s% j_rot(i+1), dErot_dlnR)
         delta = delta + (mid_weight*(middle-inner) - from_outer*(outer-inner))/dm
         if (present(dE_dlnR)) dE_dlnR = dE_dlnR + mid_weight*dErot_dlnR/dm
         if (present(merged_j)) then
            w = rotation_dm(s,i) + from_outer
            delta = delta + w/dm*(outer - face_energy(i,ro,merged_j(1)))
            if (i+1 < s% nz) then
               w = rotation_dm(s,i+2) + (mid_weight-from_outer)
               delta = delta + w/dm*(inner - face_energy(i+2,ri,merged_j(2)))
            end if
         end if

         contains

         real(dp) function face_energy(k, r, j, deriv)
            integer, intent(in) :: k
            real(dp), intent(in) :: r, j
            real(dp), optional, intent(out) :: deriv
            real(dp) :: w
            type(auto_diff_real_star_order1) :: inertia

            ! Apply the face masses separately in split_delta_energy.
            w = w_div_w_roche_jrot(r, s% m(k), j, s% cgrav(k), &
               s% w_div_wcrit_max, s% w_div_wcrit_max2, s% w_div_wc_flag, deriv)
            call eval_i_rot(s% id, r, w, inertia)
            face_energy = 0.5d0*pow2(j)/inertia% val
            if (present(deriv)) deriv = -face_energy*(inertia% d1Array(i_lnR_00) + &
               inertia% d1Array(i_w_div_wc_00)*deriv)/inertia% val
         end function face_energy
      end function split_delta_energy


      subroutine reconstruct_split_volume_and_energy( &
            s, i, f, volume, p0, delta_P, delta_lnT, p_min, p_max, lnT_min, lnT_max, e_min, e_max, accepted)
         use star_utils, only: store_rho_in_xh, store_lnT_in_xh
         type (star_info), pointer :: s
         integer, intent(in) :: i
         real(dp), intent(in) :: f, volume, p0, delta_P, delta_lnT, p_min, p_max, lnT_min, lnT_max, e_min, e_max
         logical, intent(out) :: accepted
         integer :: ip, iter, j, ls
         integer, parameter :: max_iters = 10
         real(dp) :: x(2), dx(2), trial(2), residual(2), perturbed(2), jac(2,2), det, step
         real(dp) :: e0, r_outer, r_inner, r_mid, rho(2), energy(2), pressure(2), lnT(2)
         logical :: valid

         accepted = .false.
         ip = i + 1
         r_outer = s% r(i)
         r_inner = s% r(ip+1)
         ! The split has already accounted for the change in radial kinetic energy.
         e0 = f*s% energy(i) + (1d0-f)*s% energy(ip)
         if (min(r_inner, volume, p0, e0, f, 1d0-f) <= 0d0) return

         ! Solve for the outer volume fraction and the specific energy contrast.
         x = [f, (s% energy(i) - e0)/e0]
         call evaluate(x, residual, valid)
         if (.not. valid) return
         do iter = 0, max_iters
            if (maxval(abs(residual)) < 2d-11) exit
            if (iter == max_iters) return
            det = jac(1,1)*jac(2,2) - jac(1,2)*jac(2,1)
            if (abs(det) < 1d-13) return
            dx = [jac(1,2)*residual(2) - jac(2,2)*residual(1), &
               jac(2,1)*residual(1) - jac(1,1)*residual(2)]/det
            step = 1d0
            do ls = 1, 10
               trial = x + step*dx
               call evaluate(trial, perturbed, valid)
               if (valid) then
                  if (maxval(abs(perturbed)) < maxval(abs(residual))) exit
               end if
               step = 0.5d0*step
            end do
            if (ls > 10) return
            x = trial
            residual = perturbed  ! reuse both EOS states from the accepted trial
         end do
         if (any(pressure < p_min - 1d-10*p0 .or. pressure > p_max + 1d-10*p0)) return
         if (any(lnT < lnT_min - 1d-10 .or. lnT > lnT_max + 1d-10)) return
         if (any(energy < e_min - 1d-10*e0 .or. energy > e_max + 1d-10*e0)) return
         if (min(dlnR_between(r_outer, r_mid), dlnR_between(r_mid, r_inner)) < s% mesh_min_dlnR) return

         ! Leave the original split intact until both cells satisfy the bounds.
         s% r(ip) = r_mid
         s% lnR(ip) = log(r_mid)
         s% energy(i:ip) = energy
         s% rho(i:ip) = rho
         s% lnd(i:ip) = log(rho)
         s% lnT(i:ip) = lnT
         s% T(i:ip) = exp(lnT)
         do j = i, ip
            call store_rho_in_xh(s, j, s% rho(j))
            call store_lnT_in_xh(s, j, s% lnT(j))
         end do
         accepted = .true.
         if (s% trace_split_merge_amr) write(*,'(a,i8,2es16.7)') &
            'split volume and energy reconstruction', i, residual

         contains

         subroutine evaluate(z, y, ok)
            real(dp), intent(in) :: z(2)
            real(dp), intent(out) :: y(2)
            logical, intent(out) :: ok
            integer :: k, eos_ierr
            real(dp) :: delta_E, dE_dlnR, de_dx
            type(split_partials) :: d(2)
            type(auto_diff_real_2var_order1) :: dy(2)

            ok = .false.
            if (z(1) <= 0d0 .or. z(1) >= 1d0) return
            r_mid = exp(log(r_inner) + log1p((1d0-z(1))*volume/(four_thirds_pi*pow3(r_inner)))/3d0)
            if (r_mid <= r_inner .or. r_mid >= r_outer) return
            rho = s% dm(i:ip)/(volume*[z(1), 1d0-z(1)])
            delta_E = split_delta_energy(s, i, f, r_mid, dE_dlnR=dE_dlnR)
            energy(1) = e0*(1d0+z(2)) - delta_E
            energy(2) = e0*(1d0-f*z(2)/(1d0-f)) - delta_E
            if (minval(energy) <= 0d0) return

            ! Differentiate with respect to the outer volume fraction and energy contrast.
            ! Both cells share the change in mechanical energy of the moving face.
            de_dx = dE_dlnR*volume/(pi4*pow3(r_mid))
            d(1)% lnd = auto_diff_real_2var_order1(0d0, -1d0/z(1), 0d0)
            d(2)% lnd = auto_diff_real_2var_order1(0d0, 1d0/(1d0-z(1)), 0d0)
            d(1)% lnE = auto_diff_real_2var_order1(0d0, de_dx, e0)/energy(1)
            d(2)% lnE = auto_diff_real_2var_order1(0d0, de_dx, -f*e0/(1d0-f))/energy(2)
            do k = 1, 2
               call eval_split_pressure(s, i+k-1, rho(k), energy(k), s% lnT(i+k-1), pressure(k), lnT(k), eos_ierr, d(k))
               if (eos_ierr /= 0) return
            end do
            dy = [(d(2)% pressure - d(1)% pressure - delta_P)/p0, d(2)% lnT - d(1)% lnT - delta_lnT]
            y = dy% val
            jac(:,1) = dy% d1val1
            jac(:,2) = dy% d1val2
            ok = .not. (any(is_bad(y)) .or. any(is_bad(jac)))
         end subroutine evaluate

      end subroutine reconstruct_split_volume_and_energy


      subroutine reconstruct_split_pressure( &
            s, i, ip, pressure_difference_target, &
            min_stencil_energy, max_stencil_energy, &
            min_stencil_pressure, max_stencil_pressure, &
            min_stencil_lnT, max_stencil_lnT, accepted)
         type (star_info), pointer :: s
         integer, intent(in) :: i, ip
         real(dp), intent(in) :: pressure_difference_target, &
            min_stencil_energy, max_stencil_energy, &
            min_stencil_pressure, max_stencil_pressure, &
            min_stencil_lnT, max_stencil_lnT
         logical, intent(out) :: accepted

         integer :: iter
         real(dp) :: dm_outer, dm_inner, mass_ratio, total_internal_energy, &
            energy_outer0, energy_inner0, energy_min, energy_max, energy_tol, &
            delta_lo, delta_hi, delta_mid, f0, f_lo, f_hi, f_mid, &
            pressure_outer, pressure_inner, lnT_outer, lnT_inner, &
            pressure_scale, pressure_tol, extremum_pressure_tol, lnT_tol
         logical :: valid0, valid_lo, valid_hi, valid_mid
         include 'formats'

         accepted = .false.
         dm_outer = s% dm(i)
         dm_inner = s% dm(ip)
         if (dm_outer <= 0d0 .or. dm_inner <= 0d0) return

         energy_outer0 = s% energy(i)
         energy_inner0 = s% energy(ip)
         energy_min = max(tiny(1d0), min_stencil_energy)
         energy_max = max_stencil_energy
         if (energy_max <= energy_min) return

         energy_tol = 1d-12*energy_max
         if (energy_outer0 < energy_min - energy_tol .or. &
               energy_outer0 > energy_max + energy_tol .or. &
               energy_inner0 < energy_min - energy_tol .or. &
               energy_inner0 > energy_max + energy_tol) return

         mass_ratio = dm_outer/dm_inner
         delta_lo = max(energy_min - energy_outer0, &
            (energy_inner0 - energy_max)/mass_ratio)
         delta_hi = min(energy_max - energy_outer0, &
            (energy_inner0 - energy_min)/mass_ratio)
         if (delta_lo >= delta_hi) return

         total_internal_energy = &
            dm_outer*energy_outer0 + dm_inner*energy_inner0
         call eval_pair(0d0, f0, pressure_outer, pressure_inner, &
            lnT_outer, lnT_inner, valid0)
         if (.not. valid0) return

         pressure_scale = max(1d0, abs(pressure_outer), abs(pressure_inner), &
            abs(pressure_difference_target))
         pressure_tol = 1d-10*pressure_scale
         if (abs(f0) <= pressure_tol) return

         call eval_pair(delta_lo, f_lo, pressure_outer, pressure_inner, &
            lnT_outer, lnT_inner, valid_lo)
         call eval_pair(delta_hi, f_hi, pressure_outer, pressure_inner, &
            lnT_outer, lnT_inner, valid_hi)
         if (.not. valid_lo .or. .not. valid_hi) return
         if (.not. brackets_root(f_lo, f_hi)) return

         do iter = 1, 80
            delta_mid = 0.5d0*(delta_lo + delta_hi)
            call eval_pair(delta_mid, f_mid, pressure_outer, pressure_inner, &
               lnT_outer, lnT_inner, valid_mid)
            if (.not. valid_mid) return
            if (abs(f_mid) <= pressure_tol) exit
            if (brackets_root(f_lo, f_mid)) then
               delta_hi = delta_mid
               f_hi = f_mid
            else
               delta_lo = delta_mid
               f_lo = f_mid
            end if
         end do
         if (abs(f_mid) > pressure_tol) return

         extremum_pressure_tol = 1d-10*max(1d0, &
            abs(min_stencil_pressure), abs(max_stencil_pressure))
         if (pressure_outer < min_stencil_pressure - extremum_pressure_tol .or. &
               pressure_outer > max_stencil_pressure + extremum_pressure_tol .or. &
               pressure_inner < min_stencil_pressure - extremum_pressure_tol .or. &
               pressure_inner > max_stencil_pressure + extremum_pressure_tol) return

         lnT_tol = 1d-10*max(1d0, abs(min_stencil_lnT), abs(max_stencil_lnT))
         if (lnT_outer < min_stencil_lnT - lnT_tol .or. &
               lnT_outer > max_stencil_lnT + lnT_tol .or. &
               lnT_inner < min_stencil_lnT - lnT_tol .or. &
               lnT_inner > max_stencil_lnT + lnT_tol) return

         s% energy(i) = energy_outer0 + delta_mid
         s% energy(ip) = &
            (total_internal_energy - dm_outer*s% energy(i))/dm_inner
         accepted = .true.

         if (s% trace_split_merge_amr) then
            write(*,'(a,i8,3(1x,es14.6))') &
               'split pressure reconstruction', i, f0, f_mid, delta_mid
         end if

         contains

         subroutine eval_pair( &
               delta, mismatch, P_outer, P_inner, lnT_out, lnT_in, valid)
            real(dp), intent(in) :: delta
            real(dp), intent(out) :: mismatch, P_outer, P_inner, lnT_out, lnT_in
            logical, intent(out) :: valid
            real(dp) :: energy_outer, energy_inner, rho_outer, rho_inner
            integer :: eos_ierr

            valid = .false.
            energy_outer = energy_outer0 + delta
            energy_inner = &
               (total_internal_energy - dm_outer*energy_outer)/dm_inner
            if (energy_outer < energy_min .or. energy_outer > energy_max .or. &
                  energy_inner < energy_min .or. energy_inner > energy_max) return

            rho_outer = dm_outer/get_dV(s,i)
            rho_inner = dm_inner/get_dV(s,ip)
            call eval_split_pressure( &
               s, i, rho_outer, energy_outer, s% lnT(i), P_outer, lnT_out, eos_ierr)
            if (eos_ierr /= 0) return
            call eval_split_pressure( &
               s, ip, rho_inner, energy_inner, s% lnT(ip), P_inner, lnT_in, eos_ierr)
            if (eos_ierr /= 0) return

            mismatch = P_inner - P_outer - pressure_difference_target
            valid = .not. is_bad(mismatch + P_outer + P_inner + lnT_out + lnT_in)
         end subroutine eval_pair


         logical function brackets_root(fa, fb)
            real(dp), intent(in) :: fa, fb
            brackets_root = (fa <= 0d0 .and. fb >= 0d0) .or. &
               (fa >= 0d0 .and. fb <= 0d0)
         end function brackets_root

      end subroutine reconstruct_split_pressure


      subroutine eval_split_pressure(s, k, rho, energy, lnT_guess, pressure, lnT, ierr, d)
         use eos_def, only: num_eos_basic_results, num_eos_d_dxa_results, i_lnPgas, i_lnE
         use eos_support, only: solve_eos_given_DE
         type (star_info), pointer :: s
         integer, intent(in) :: k
         real(dp), intent(in) :: rho, energy, lnT_guess
         real(dp), intent(out) :: pressure, lnT
         integer, intent(out) :: ierr
         type(split_partials), optional, intent(inout) :: d
         real(dp) :: logT, T, Pgas, Prad, Pturb, &
            res(num_eos_basic_results), &
            d_dlnd(num_eos_basic_results), d_dlnT(num_eos_basic_results), &
            d_dxa(num_eos_d_dxa_results, s% species)

         ! Share the EOS and turbulent-pressure convention between the current
         ! pre-split stencil and trial children; do not use derived EOS caches.
         ierr = 0
         if (rho <= 0d0 .or. energy <= 0d0 .or. is_bad(rho + energy + lnT_guess)) then
            ierr = -1
            return
         end if
         call solve_eos_given_DE( &
            s, k, s% xa(:,k), log10(rho), log10(energy), lnT_guess/ln10, &
            1d-11, 1d-11, logT, res, d_dlnd, d_dlnT, d_dxa, ierr)
         if (ierr /= 0) return

         lnT = logT*ln10
         T = exp(lnT)
         Pgas = exp(res(i_lnPgas))
         Prad = crad*pow4(T)/3d0
         pressure = Pgas + Prad
         if (pressure <= 0d0 .or. is_bad(pressure + lnT)) then
            ierr = -1
            return
         end if
         Pturb = get_split_mlt_Pturb(s, k, rho, lnT)
         pressure = pressure + Pturb
         if (is_bad(pressure)) ierr = -1
         if (ierr /= 0 .or. .not. present(d)) return

         ! Fixed composition and, for RSP2, fixed turbulent velocity.
         if (d_dlnT(i_lnE) <= 0d0) then
            ierr = -1
            return
         end if
         d% lnT = (d% lnE - d_dlnd(i_lnE)*d% lnd)/d_dlnT(i_lnE)
         d% pressure = (Pgas*d_dlnd(i_lnPgas) + Pturb)*d% lnd + (Pgas*d_dlnT(i_lnPgas) + 4d0*Prad)*d% lnT
         d% lnT% val = lnT
         d% pressure% val = pressure
      end subroutine eval_split_pressure


      real(dp) function get_split_mlt_Pturb(s, k, rho_00, lnT) result(Pturb)
         use star_utils, only: get_face_weights
         type (star_info), pointer :: s
         integer, intent(in) :: k
         real(dp), intent(in) :: rho_00, lnT
         real(dp) :: alfa, beta, rho_m1, rho_face, theta

         Pturb = 0d0
         if (s% RSP2_flag) then
            if (s% mixing_length_alpha == 0d0 .or. &
                  k <= s% RSP2_num_outermost_cells_forced_nonturbulent .or. &
                  k > s% nz - int(s% nz/s% RSP2_nz_div_IBOTOM)) return
            Pturb = (2d0/3d0)*s% RSP2_alfap*rho_00*pow2(s% w(k))
            return
         end if
         if (s% mlt_Pturb_factor <= 0d0 .or. k <= 1) return

         rho_m1 = s% dm(k-1)/get_dV(s,k-1)
         call get_face_weights(s, k, alfa, beta)
         rho_face = alfa*rho_00 + beta*rho_m1

         if (s% using_velocity_time_centering .and. &
               s% include_P_in_velocity_time_centering .and. &
               lnT/ln10 <= s% max_logT_for_include_P_and_L_in_velocity_time_centering) then
            theta = s% P_theta_for_velocity_time_centering
            rho_face = theta*rho_face + (1d0 - theta)*0.5d0*(rho_00 + rho_m1)
         end if

         ! This remapped face velocity becomes mlt_vc_old for the next solve.
         Pturb = s% mlt_Pturb_factor*pow2(s% mlt_vc(k))*rho_face/3d0
      end function get_split_mlt_Pturb


      subroutine update_xh_eos_and_kap(s,i,species,new_xa,ierr,merged_rho)
         use mesh_adjust, only: set_lnT_for_energy
         use micro, only: do_kap_for_cell
         use eos_lib, only: eos_gamma_DE_get_PT
         use chem_lib, only: basic_composition_info
         use star_utils, only: store_lnT_in_xh, get_T_and_lnT_from_xh, &
            store_rho_in_xh, get_rho_and_lnd_from_xh
         type (star_info), pointer :: s
         integer, intent(in) :: i, species
         real(dp) :: new_xa(species)
         integer, intent(out) :: ierr
         real(dp) :: rho, logRho, new_lnT, revised_energy
         real(dp), optional, intent(in) :: merged_rho
         integer :: q
         include 'formats'
         ierr = 0
         if (present(merged_rho)) then
            rho = merged_rho
         else
            rho = s% dm(i)/get_dV(s,i)
         end if
         call store_rho_in_xh(s, i, rho)
         call get_rho_and_lnd_from_xh(s, i, s% rho(i), s% lnd(i))
         logRho = s% lnd(i)/ln10
         do q=1,species
            new_xa(q) = s% xa(q,i)
         end do
         call set_lnT_for_energy(s, i, &
            s% net_iso(ih1), s% net_iso(ihe3), s% net_iso(ihe4), &
            species, new_xa, rho, logRho, s% energy(i), s% lnT(i), &
            new_lnT, revised_energy, ierr)
         if (ierr /= 0) return
         call store_lnT_in_xh(s, i, new_lnT)
         call get_T_and_lnT_from_xh(s, i, s% T(i), s% lnT(i))
      end subroutine update_xh_eos_and_kap


      real(dp) function get_dV(s,k)
         type (star_info), pointer :: s
         integer, intent(in) :: k
         if (k == s% nz) then
            get_dV = four_thirds_pi*(s% r(k)*s% r(k)*s% r(k) - s% R_center*s% R_center*s% R_center)
         else
            get_dV = four_thirds_pi*(s% r(k)*s% r(k)*s% r(k) - s% r(k+1)*s% r(k+1)*s% r(k+1))
         end if
      end function get_dV


      real(dp) function minmod(a, b, c) result(m)
         real(dp), intent(in) :: a, b, c
         m = a
         if (a*b < 0d0) then
            m = 0d0
            return
         end if
         if (abs(b) < abs(m)) m = b
         if (b*c < 0d0) then
            m = 0d0
            return
         end if
         if (abs(c) < abs(m)) m = c
      end function minmod


      real(dp) function get1_grad(vL, vC, vR, dLeft, dCntr, dRght) &
            result(grad)
         real(dp), intent(in) :: vL, vC, vR, dLeft, dCntr, dRght
         real(dp) :: sL, sR, sC
         include 'formats'
         if (dLeft <= 0d0 .or. dCntr <= 0d0 .or. dRght <= 0d0) then
            grad = 0d0
            return
         end if
         sL = (vC - vL)/dLeft
         sR = (vR - vC)/dRght
         sC = (vR - vL)/dCntr
         grad = minmod(sL, sC, sR)
      end function get1_grad


      real(dp) function total_KE(s)
         type (star_info), pointer :: s
         integer :: k
         include 'formats'
         total_KE = 0
         if (s% u_flag) then
            do k=1,s% nz
               total_KE = total_KE + 0.5d0*s% dm(k)*s% u(k)**2
            end do
         else if (s% v_flag) then
            do k=1,s% nz-1
               total_KE = total_KE + &
                  0.25d0*s% dm(k)*(s% v(k)**2 + s% v(k+1)**2)
            end do
            k = s% nz
            total_KE = total_KE + &
               0.25d0*s% dm(k)*(s% v(k)**2 + s% v_center**2)
         end if
      end function total_KE


      real(dp) function total_IE(s)
         type (star_info), pointer :: s
         integer :: k
         real(dp) :: specific_ie
         total_IE = 0
         do k=1,s% nz
            specific_ie = s% energy(k)
            total_IE = total_IE + specific_ie*s% dm(k)
         end do
      end function total_IE


      subroutine report_energies(s, str)
         type (star_info), pointer :: s
         character (len=*), intent(in) :: str
         real(dp) :: KE, IE, PE, Etot
         include 'formats'

         return


         KE = total_KE(s)
         IE = total_IE(s)
         PE = get_star_PE(s)
         Etot = KE + IE + PE
         write(*,1) 'Etot, KE, IE, PE ' // trim(str), Etot, KE, IE, PE
      end subroutine report_energies


      end module adjust_mesh_split_merge
