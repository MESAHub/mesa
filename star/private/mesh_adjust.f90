 ! ***********************************************************************
!
!   Copyright (C) 2010-2019  The MESA Team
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

      module mesh_adjust

      use const_def, only: dp, ln10, one_third, four_thirds_pi
      use star_private_def
      use chem_def
      use interp_1d_def, only: pm_work_size
      use utils_lib
      use star_utils, only: get_r_from_xh, store_r_in_xh, store_rho_in_xh, &
         get_lnT_from_xh, store_lnT_in_xh, store_lnd_in_xh

      implicit none

      private
      public :: do_mesh_adjust, do_prune_mesh_surface, &
         set_lnT_for_energy_with_tol, set_lnT_for_energy

      integer, parameter :: nwork = pm_work_size

      real(dp), parameter :: eta_limit = -1d-6


      logical, parameter :: dbg = .false.

      contains

      subroutine do_mesh_adjust( &
            s, nz, nz_old, xh_old, xa_old, &
            energy_old, eta_old, lnd_old, lnPeos_old, &
            j_rot_old, i_rot_old, omega_old, D_omega_old, &
            mlt_vc_old, lnT_old, w_old, specific_PE_old, specific_KE_old, &
            old_m, old_r, old_rho, cgrav_old, dPdr_dRhodr_info_old, D_mix_old, &
            cell_type, comes_from, old_face, dq_old, xq_old, xh, xa, dq, xq, ierr)
         use chem_lib, only: basic_composition_info
         use interp_1d_def
         use interp_1d_lib
         use star_utils, only: set_m_grav_and_grav
         use auto_diff_support
         type (star_info), pointer :: s
         integer, intent(in) :: nz, nz_old
         integer, dimension(:) :: cell_type, comes_from
         integer, intent(in) :: old_face(:)
         real(dp), dimension(:), pointer :: &
            dq_old, xq_old, dq, xq, energy_old, eta_old, &
            lnd_old, lnPeos_old, mlt_vc_old, lnT_old, w_old, &
            specific_PE_old, specific_KE_old, &
            old_m, old_r, old_rho, cgrav_old, dPdr_dRhodr_info_old, &
            j_rot_old, omega_old, D_omega_old, D_mix_old
         type(auto_diff_real_star_order1), dimension(:), pointer :: i_rot_old
         real(dp), dimension(:,:), pointer :: xh_old, xa_old
         real(dp), dimension(:,:), pointer :: xh, xa
         integer, intent(out) :: ierr

         real(dp) :: dxa, xmstar, mstar, sumx, j_rot_center, &
            total_internal_energy1, total_internal_energy2, err
         character (len=strlen) :: message
         integer :: k, j, op_err, nzlo, nzhi, nzlo_old, nzhi_old, species
         real(dp), pointer :: work(:)
         real(dp), dimension(:), allocatable :: &
            dqbar, dqbar_old, new_r, Vol_new, xq_old_plus1, &
            xout_old, xout_new, xq_new, tmp1, tmp2, tmp3, tmp4, tmp5, tmp6, tmp7, &
            energy_new, density_new
         logical :: split_state_set(nz)
         real(dp), dimension(:,:), allocatable :: xa_c0, xa_c1, xa_c2

         include 'formats'

         ierr = 0
         species = s% species

         xmstar = s% xmstar
         mstar = xmstar + s% M_center

         ! check xq's
         do k=1,nz
            if (xq(k) < 0 .or. xq(k) > 1) then
               ierr = -1
               return

               write(*,*) 'k', k
               write(*,*) 'xq(k)', xq(k)
               call mesa_error(__FILE__,__LINE__,'debug: do_mesh_adjust')
            end if
         end do

         if (dbg) write(*,*) 'enter do_mesh_adjust'

         nzlo = 0
         do k = 1, nz
            if (cell_type(k) /= unchanged_type) then
               if (dbg) write(*,2) 'nzlo changed', k
               nzlo = k; exit
            end if
         end do
         if (nzlo == 0) then
            if (dbg) write(*,2) 'no cells changed'
            nzlo = nz
         end if

         nzhi = nzlo
         do k = nz, nzlo, -1
            if (cell_type(k) /= unchanged_type) then
               if (dbg) write(*,2) 'nzhi changed', k
               nzhi = k; exit
            end if
         end do

         ! extend range for purposes of interpolation
         if (nzhi < nz) nzhi = nzhi+1
         if (nzlo > 1) nzlo = nzlo-1

         nzlo_old = comes_from(nzlo)
         if (nzhi == nz) then
            nzhi_old = nz_old
         else
            nzhi_old = comes_from(nzhi+1)
         end if

         call do_alloc(ierr)
         if (ierr /= 0) return

         do k=2,nz-1
            dqbar(k) = 0.5d0*(dq(k-1) + dq(k))
         end do
         dqbar(1) = 0.5d0*dq(1)
         dqbar(nz) = 0.5d0*dq(nz-1) + dq(nz)

         do k=2,nz_old-1
            dqbar_old(k) = 0.5d0*(dq_old(k-1) + dq_old(k))
         end do
         dqbar_old(1) = 0.5d0*dq_old(1)
         dqbar_old(nz_old) = 0.5d0*dq_old(nz_old-1) + dq_old(nz_old)

         do k=1,nz_old
            xq_old_plus1(k) = xq_old(k)
         end do
         ! add point at true center so can interpolate xq_new > xq_old(nz_old)
         xq_old_plus1(nz_old+1) = 1

         do k = 1, nzhi - nzlo + 1
            xq_new(k) = xq(nzlo+k-1)
         end do

         xout_old(1) = xq_old(1)
         do k=2,nz_old
            xout_old(k) = xout_old(k-1) + dqbar_old(k-1)
         end do

         xout_new(1) = xq(1)
         do k=2,nz
            xout_new(k) = xout_new(k-1) + dqbar(k-1)
         end do

         if (dbg) write(*,*) 'call do_L'
         call do_L( &
            s, nz, nz_old, nzlo, nzhi, comes_from, &
            xh, xh_old, xq, xq_old_plus1, xq_new, &
            work, tmp1, tmp2, ierr)
         if (failed('do_L')) return

         if (s% RTI_flag) then
            if (dbg) write(*,*) 'call do_alpha_RTI'
            call do_alpha_RTI( &
               s, nz, nz_old, nzlo, nzhi, comes_from, &
               xh, xh_old, xq, xq_old_plus1, xq_new, &
               work, tmp1, tmp2, ierr)
            if (failed('do_alpha_RTI')) return
            call do_interp_pt_val( &
               s, nz, nz_old, nzlo, nzhi, s% dPdr_dRhodr_info, dPdr_dRhodr_info_old, &
               0d0, xq, xq_old_plus1, xq_new, .true., work, tmp1, tmp2, ierr)
            if (failed('dPdr_dRhodr_info')) return
         end if

         if (dbg) write(*,*) 'call do_lnR_and_lnd'
         call do_lnR_and_lnd( &
            s, nz, nz_old, nzlo, nzhi, cell_type, comes_from, &
            xh, xh_old, xmstar, lnd_old, &
            dqbar, dqbar_old, old_r, old_m, old_rho, &
            dq, dq_old, xq, xq_old_plus1, density_new, work, &
            tmp1, tmp2, tmp3, tmp4, tmp5, tmp6, tmp7, ierr)
         if (failed('do_lnR_and_lnd')) return

         if (s% v_flag) then  ! calculate new v to conserve kinetic energy
            if (dbg) write(*,*) 'call do_v'
            call do_v( &
               s, nz, nz_old, cell_type, comes_from, &
               xq_old, xq, dq_old, dq, xh, xh_old, &
               xout_old, xout_new, dqbar_old, dqbar, tmp1, ierr)
            if (failed('do_v')) return
         end if

         if (s% u_flag) then  ! calculate new u to conserve kinetic energy
            if (dbg) write(*,*) 'call do_u'
            call do_u( &
               s, nz, nz_old, cell_type, comes_from, &
               xq_old, xq, dq_old, dq, xh, xh_old, &
               xout_old, xout_new, tmp1, ierr)
            if (failed('do_u')) return
         end if

         if (s% RSP2_flag) then  ! calculate new etrb to conserve turbulent energy
            if (dbg) write(*,*) 'call do_etrb'
            call do_etrb( &
               s, nz, nz_old, cell_type, comes_from, &
               xq_old, xq, dq_old, dq, xh, xh_old, &
               xout_old, xout_new, tmp1, ierr)
            if (failed('do_etrb')) return
            if (dbg) write(*,*) 'call do_Hp_face'
            call do_Hp_face( &
               s, nz, nz_old, nzlo, nzhi, comes_from, &
               xh, xh_old, xq, xq_old_plus1, xq_new, &
               work, tmp1, tmp2, ierr)
            if (failed('do_Hp_face')) return
         end if

         if (s% rotation_flag) then
            ! adjust_omega needs i_rot before it can set omega = j_rot/i_rot
            ! in tidal binaries i_rot depends on omega, so interpolate omega to the new mesh first
            call do_interp_pt_val( &
               s, nz, nz_old, nzlo, nzhi, s% omega, omega_old, omega_old(nz_old), &
               xq, xq_old_plus1, xq_new, .false., work, tmp1, tmp2, ierr)
            if (failed('omega')) return
            j_rot_center = j_rot_old(nz_old)
            if (s% R_center == 0d0) j_rot_center = 0d0
            call do_interp_pt_val( &
               s, nz, nz_old, nzlo, nzhi, s% j_rot, j_rot_old, j_rot_center, &
               xq, xq_old_plus1, xq_new, .false., work, tmp1, tmp2, ierr)
            if (failed('j_rot')) return
            if (s% D_omega_flag) then
               call do_interp_pt_val( &
                  s, nz, nz_old, nzlo, nzhi, s% D_omega, D_omega_old, &
                  0d0, xq, xq_old_plus1, xq_new, .true., work, tmp1, tmp2, ierr)
               if (failed('D_omega')) return
            end if
         end if

         call do_interp_pt_val( &
            s, nz, nz_old, nzlo, nzhi, s% mlt_vc, mlt_vc_old, &
            0d0, xq, xq_old_plus1, xq_new, .true., work, tmp1, tmp2, ierr)
         if (failed('mlt_cv')) return

         call do_interp_pt_val( &
            s, nz, nz_old, nzlo, nzhi, s% D_mix, D_mix_old, &
            0d0, xq, xq_old_plus1, xq_new, .true., work, tmp1, tmp2, ierr)
         if (failed('D_mix')) return

         do k=nzlo_old,nzhi_old  ! 1,nz_old  !

            ! since we must adjust things to make the sum of xa's = 1,
            ! only do linear reconstruction.
            do j=1,species
               call get1_lpp(k, species, nz_old, j, dq_old, xa_old, &
                              .false., xa_c0(:,j), xa_c1(:,j), xa_c2(:,j))
            end do

            sumx = sum(xa_old(1:species,k))
            do j=1,species
               xa_c0(k,j) = xa_old(j,k)/sumx  ! make sure that adds to 1
               xa_c2(k,j) = 0  ! no curvature terms
            end do

            ! only reduce magnitude of slopes
            ! so don't risk producing values out of [0..1] range
            if (sum(xa_c1(k,:)) > 0) then
               j = maxloc(xa_c1(k,:), dim=1)
            else
               j = minloc(xa_c1(k,:), dim=1)
            end if
            xa_c1(k,j) = 0
            xa_c1(k,j) = -sum(xa_c1(k,:))
            ! check for valid fractions at boundaries; set slopes to 0 if find a bad one.
            do j=1,species
               dxa = abs(xa_c1(k,j))*dq_old(k)/2
               if (xa_c0(k,j) + dxa > 1 .or. xa_c0(k,j) - dxa < 0) then
                  xa_c1(k,:) = 0
                  exit
               end if
            end do

         end do

         if (failed('adjust_mesh nz_old parallel loop')) return

         if (dbg) write(*,*) 'do xa and lnT'

         total_internal_energy1 = &
            dot_product(dq_old(1:nz_old), energy_old(1:nz_old))

         do k = 1, nz

            op_err = 0

            ! calculate new abundances to conserve species
            call do_xa( &
               s, nz, nz_old, k, species, cell_type, comes_from, xa, xa_old, &
               xa_c0, xa_c1, xa_c2, xq, dq, xq_old, dq_old, &
               .true., op_err)
            if (op_err /= 0) then
               write(*,2) 'failed for do_xa', k
               stop
               write(message,*) 'do_xa for k', k
               ierr = op_err
            end if

         end do

         ! ensure the things we need to calculate m_grav and grav are up to date
         do k = 1, nz

            op_err = 0

            ! ensure that mass corrections are up to date
            call basic_composition_info( &
                 species, s% chem_id, xa(1:species,k), s% X(k), s% Y(k), s% Z(k), &
                 s% abar(k), s% zbar(k), s% z2bar(k), s% z53bar(k), &
                 s% ye(k), s% mass_correction(k), sumx)

            ! Update radii and velocities before evaluating PE and KE on the new mesh.
            s% r(k) = exp(s% xh(s% i_lnr,k))
            if (s% u_flag) s% u(k) = xh(s% i_u,k)
            if (s% v_flag) s% v(k) = xh(s% i_v,k)

         end do

         if (s% use_other_cgrav) then
            ! Use the old gravity field during remeshing. The hook runs again after the EOS update.
            call do_interp_pt_val( &
               s, nz, nz_old, nzlo, nzhi, s% cgrav, cgrav_old, cgrav_old(nz_old), &
               xq, xq_old_plus1, xq_new, .false., work, tmp1, tmp2, ierr)
            if (failed('cgrav')) return
            do k = nzlo, nzhi
               if (old_face(k) > 0) s% cgrav(k) = cgrav_old(old_face(k))
            end do
         end if
         ! needed because do1_lnT evaluates PE
         call set_m_grav_and_grav(s)

         split_state_set = .false.
         if (s% mesh_adjust_get_T_from_E .and. .not. (s% RSP_flag .or. s% RSP2_flag)) then
            call set_split_states
            ! TO DO: add optional flag so set_m_grav_and_grav can skip recomputing m_grav when only the face radii change.
            if (any(split_state_set)) call set_m_grav_and_grav(s)
         end if

         if (s% rotation_flag) then
            call adjust_omega(s, nz, nz_old, nzlo, nzhi, j_rot_old, &
               dq_old, dq, dqbar_old, dqbar, ierr)
            if (failed('adjust_omega')) return
         end if

         do k = 1, nz

            op_err = 0

            if (split_state_set(k)) cycle
            ! calculate new temperatures to conserve energy
            call do1_lnT( &
               s, nz_old, k, species, cell_type, comes_from, &
               xa, xh, xh_old, &
               xq, dq, xq_old, dq_old, eta_old, energy_old, lnT_old, &
               specific_PE_old, specific_KE_old, w_old, &
               density_new, energy_new, op_err)
            if (op_err /= 0) then
               write(*,2) 'failed for do1_lnT', k
               write(message,*) 'do1_lnT for k', k
               ierr = op_err
               call mesa_error(__FILE__,__LINE__,'mesh adjust: do1_lnT')
            end if
            if (is_bad(energy_new(k)) .or. is_bad(dq(k))) then
               write(*,2) 'energy_new', k, energy_new(k)
               write(*,2) 'dq', k, dq(k)
               call mesa_error(__FILE__,__LINE__,'mesh adjust: bad energy_new or dq')
            end if

         end do

         if (failed(message)) return

         total_internal_energy2 = dot_product(dq(1:nz), energy_new(1:nz))
         err = abs(total_internal_energy1 - total_internal_energy2)/ &
               max(abs(total_internal_energy1),abs(total_internal_energy2),1d0)
         s% mesh_adjust_IE_conservation = err

         if (s% trace_mesh_adjust_error_in_conservation) then

            write(*,2) 'mesh adjust error in conservation of IE', &
               s% model_number, err, total_internal_energy2, total_internal_energy1
            if (err > 1d-8) then
               call show_errors
               write(*,*) 'err too large'
               call mesa_error(__FILE__,__LINE__,'mesh adjust')
            end if

         end if

         if (dbg) write(*,*) 'call check_species_conservation'
         call check_species_conservation(species,ierr)
         if (ierr /= 0) then
            write(*,*) 'failed in check_species_conservation'
            stop
         end if

         call dealloc

         contains

         subroutine set_split_states
            integer :: first, last, parent

            last = nzlo - 1
            do while (last < min(nzhi,nz-1))
               first = last + 1
               last = first
               if (cell_type(first) /= split_type) cycle
               parent = comes_from(first)
               do while (last < nz-1)
                  if (comes_from(last+1) /= parent) exit
                  last = last + 1
               end do
               if (last == first .or. parent == 1 .or. parent == nz_old) cycle
               ! Use the overlap remap unless the daughters span the parent's original outer and inner faces.
               if (old_face(first) /= parent .or. old_face(last+1) /= parent+1) cycle
               call set_split_pressure_and_energy(s, first, last, xa(:,first:last), xmstar*dq(first:last), &
                  xmstar*dq_old(parent), energy_old(parent), specific_PE_old(parent), specific_KE_old(parent), &
                  lnPeos_old(parent), limited_slope(lnPeos_old,parent), lnT_old(parent), limited_slope(lnT_old,parent), &
                  xh_old(s% i_lnR,parent:parent+1), xh(:,first:last+1), density_new(first:last), &
                  energy_new(first:last), split_state_set(first:last))
            end do
         end subroutine set_split_states


         real(dp) function limited_slope(y, parent)
            real(dp), intent(in) :: y(:)
            integer, intent(in) :: parent
            real(dp) :: h_left, h_right, dy_left, dy_right, centered

            ! Change across one parent mass, increasing inward.
            dy_left = y(parent) - y(parent-1)
            dy_right = y(parent+1) - y(parent)
            limited_slope = 0d0
            if (sign(1d0,dy_left) /= sign(1d0,dy_right)) return
            h_left = 0.5d0*(1d0 + dq_old(parent-1)/dq_old(parent))
            h_right = 0.5d0*(1d0 + dq_old(parent+1)/dq_old(parent))
            centered = (h_right*(dy_left/h_left) + h_left*(dy_right/h_right))/(h_left+h_right)
            ! Keep both parent edge values within the adjacent cell values.
            limited_slope = sign(min(abs(centered),2d0*abs(dy_left),2d0*abs(dy_right)),dy_left)
         end function limited_slope


         subroutine show_errors
            integer :: k0, k0_from, k, k_from, k_outer
            real(dp) :: new_sum, old_sum

            include 'formats'

            k0 = 1
            k0_from = 1
            k_outer = 2
            write(*,'(A)')
            do
               if (cell_type(k_outer) == unchanged_type .and. k_outer /= nz) then
                  k_outer = k_outer + 1
                  cycle
               end if
               k0 = k_outer
               k0_from = comes_from(k_outer)
               do k = k0+1, nz
                  if (cell_type(k) /= unchanged_type .and. k /= nz) cycle
                  new_sum = dot_product(dq(k0:k),energy_new(k0:k))
                  k_from = comes_from(k)
                  old_sum = &
                     dot_product(dq_old(k0_from:k_from),energy_old(k0_from:k_from))
                  write(*,5) 'section err', k0, k, k0_from, k_from, &
                     abs(old_sum - new_sum)/max(abs(old_sum),abs(new_sum),1d0), &
                     old_sum, new_sum
                  k_outer = k
                  exit
               end do
               if (k_outer == nz) exit
               k_outer = k_outer + 1
            end do
            write(*,2) 'nz_old', nz_old
            write(*,2) 'nz', nz
            write(*,'(A)')

         end subroutine show_errors

         subroutine do_alloc(ierr)
            integer, intent(out) :: ierr
            integer :: sz
            sz = max(nz, nz_old) + 1
            call do_work_arrays(.true.,ierr)
            allocate( &
               dqbar(sz), dqbar_old(sz), new_r(sz), Vol_new(sz), xq_old_plus1(sz), &
               xout_old(sz), xout_new(sz), xq_new(sz), energy_new(sz), density_new(sz), &
               tmp1(sz), tmp2(sz), tmp3(sz), tmp4(sz), tmp5(sz), tmp6(sz), tmp7(sz), &
               xa_c0(sz,species), xa_c1(sz,species), xa_c2(sz,species))
         end subroutine do_alloc

         subroutine dealloc
            call do_work_arrays(.false.,ierr)
         end subroutine dealloc

         subroutine do_work_arrays(alloc_flag, ierr)
            use interp_1d_def
            use alloc
            logical, intent(in) :: alloc_flag
            integer, intent(out) :: ierr
            logical, parameter :: crit = .false.
            ierr = 0
            call work_array(s, alloc_flag, crit, &
                work, (nz_old+1)*pm_work_size, nz_alloc_extra, 'mesh_adjust', ierr)
            if (ierr /= 0) return
         end subroutine do_work_arrays


         logical function failed(msg)
            character (len=*) :: msg
            if (ierr == 0) then
               failed = .false.
               return
            end if
            failed = .true.
            if (dbg) write(*, *) 'mesh_revisions failed in ' // trim(msg)
            call dealloc
            return
         end function failed


         subroutine check_species_conservation(species,ierr)
            integer, intent(in) :: species
            integer, intent(out) :: ierr
            integer :: j, k, jbad
            real(dp) :: old_total, new_total
            logical :: okay
            include 'formats'
            ierr = 0
            okay = .true.
            jbad = -1
            do j=1,species
               old_total = dot_product(xa_old(j,1:nz_old),dq_old(1:nz_old))
               if (old_total < 1d-9) cycle
               new_total = dot_product(xa(j,1:nz),dq(1:nz))
               if (abs(new_total - old_total) > 1d-4) then  ! check for major problems
                  ierr = -1
                  jbad = j
                  okay = .false.
                  if (dbg) then
                     write(*,*) 'problem with conservation of species ' //  &
                        chem_isos% name(s% chem_id(j))
                     write(*,1) 'new mass fraction', new_total
                     write(*,1) 'old mass fraction', old_total
                     write(*,1) 'new - old', new_total - old_total
                     write(*,1) '(new - old)/old', (new_total - old_total) / old_total
                     write(*,'(A)')
                  end if
               end if
            end do
            if (okay) return
            ierr = -1
            write(*,'(A)')
            do j=1,species
               old_total = dot_product(xa_old(j,1:nz_old),dq_old(1:nz_old))
               if (old_total < 1d-9) cycle
               new_total = dot_product(xa(j,1:nz),dq(1:nz))
               write(*,2) 'new - old mass fraction ' // chem_isos% name(s% chem_id(j)), &
                     j, new_total-old_total
            end do
            write(*,'(A)')
            j = jbad
            do k=2, nz
               if (comes_from(k) == comes_from(k-1)) cycle
               old_total = dot_product(xa_old(j,1:comes_from(k)-1),dq_old(1:comes_from(k)-1))
               if (old_total < 1d-9) cycle
               new_total = dot_product(xa(j,1:k-1),dq(1:k-1))
               write(*,2) 'partial new - old ' // chem_isos% name(s% chem_id(j)), k, &
                  new_total-old_total, new_total, old_total
            end do
            write(*,'(A)')
            do k=415, nz
               write(*,'(a30,99i6)') 'cell_type(k)', k, cell_type(k), comes_from(k)
            end do
            write(*,'(A)')
            write(*,2) 'xq', 439, xq(439)
            write(*,2) 'xq_old', 429, xq_old(429)
            write(*,2) 'dq_old', 429, dq_old(429)
            write(*,2) 'dq', 439, dq(439)
            write(*,'(A)')
            write(*,2) 'xq', 424, xq(424)
            write(*,2) 'xq_old', 428, xq_old(428)
            write(*,2) 'dq_old', 428, dq_old(428)
            write(*,2) 'sum dq', 424, sum(dq(424:438))
            write(*,'(A)')
            write(*,2) 'xq_old + dq_old', 428, xq_old(428) + dq_old(428)
            write(*,2) 'xq_old', 429, xq_old(429)
            write(*,'(A)')
            write(*,2) 'xq + sum dq', 424, xq(424) + sum(dq(424:438))
            write(*,2) 'xq', 439, xq(439)
            write(*,'(A)')
            write(*,1) 'sum dq_old', sum(dq_old(1:nz_old))

            write(*,2) 'dq_old', 427, dq_old(427)
            write(*,2) 'sum new', 416, sum(dq(416:423))
            write(*,2) 'dq_old - sum new', 427, dq_old(427) - sum(dq(416:423))
            write(*,2) 'dq_old', 428, dq_old(428)
            write(*,2) 'sum new', 424, sum(dq(424:438))
            write(*,2) 'dq_old - sum new', 428, dq_old(428) - sum(dq(424:438))
         end subroutine check_species_conservation


      end subroutine do_mesh_adjust


      subroutine do_prune_mesh_surface( &
            s, nz, nz_old, xh_old, xa_old, &
            j_rot_old, i_rot_old, omega_old, D_omega_old, am_nu_rot_old, &
            mlt_vc_old, lnT_old, &
            dPdr_dRhodr_info_old, nu_ST_old, D_ST_old, D_DSI_old, D_SH_old, &
            D_SSI_old, D_ES_old, D_GSF_old, D_mix_old, &
            xh, xa, ierr)
         use auto_diff_support
         type (star_info), pointer :: s
         integer, intent(in) :: nz, nz_old
         real(dp), dimension(:), pointer :: &
            j_rot_old, omega_old, &
            D_omega_old, am_nu_rot_old, mlt_vc_old, lnT_old, &
            dPdr_dRhodr_info_old, nu_ST_old, D_ST_old, D_DSI_old, D_SH_old, &
            D_SSI_old, D_ES_old, D_GSF_old, D_mix_old
         type(auto_diff_real_star_order1), dimension(:), pointer :: i_rot_old
         real(dp), dimension(:,:), pointer :: xh_old, xa_old
         real(dp), dimension(:,:), pointer :: xh, xa
         integer, intent(out) :: ierr

         integer :: skip, k, k_old, j

         include 'formats'

         ierr = 0
         skip = nz_old - nz
         if (skip < 0) then
            write(*,3) 'bad nz prune_surface do_prune_mesh_surface', nz_old, nz
            ierr = -1
            return
         end if

         do k = 1, nz
            k_old = k + skip
            do j = 1, s% nvar_hydro
               xh(j,k) = xh_old(j,k_old)
            end do
            do j = 1, s% species
               xa(j,k) = xa_old(j,k_old)
            end do
         end do

         call prune1(s% lnT, lnT_old, skip)
         call prune1(s% D_mix, D_mix_old, skip)
         call prune1(s% mlt_vc, mlt_vc_old, skip)

         if (s% rotation_flag) then
            call prune1(s% j_rot, j_rot_old, skip)
            call prune1_ad(s% i_rot, i_rot_old, skip)
            call prune1(s% omega, omega_old, skip)
            call prune1(s% nu_ST, nu_ST_old, skip)
            call prune1(s% D_ST, D_ST_old, skip)
            call prune1(s% D_DSI, D_DSI_old, skip)
            call prune1(s% D_SH, D_SH_old, skip)
            call prune1(s% D_SSI, D_SSI_old, skip)
            call prune1(s% D_ES, D_ES_old, skip)
            call prune1(s% D_GSF, D_GSF_old, skip)
         end if

         if (s% D_omega_flag) then
            call prune1(s% D_omega, D_omega_old, skip)
         end if

         if (s% RTI_flag) then
            call prune1(s% dPdr_dRhodr_info, dPdr_dRhodr_info_old, skip)
         end if

         contains

         subroutine prune1(p,p_old,skip)
            real(dp), dimension(:), pointer :: p, p_old
            integer, intent(in) :: skip
            integer :: k
            do k=1,nz
               p(k) = p_old(k+skip)
            end do
         end subroutine prune1

         subroutine prune1_ad(p,p_old,skip)
            type(auto_diff_real_star_order1), dimension(:), pointer :: p, p_old
            integer, intent(in) :: skip
            integer :: k
            do k=1,nz
               p(k) = p_old(k+skip)
            end do
         end subroutine prune1_ad

      end subroutine do_prune_mesh_surface


      subroutine do_xh_pt_var( &
            s, i_var, nz, nz_old, nzlo, nzhi, comes_from, xh, xh_old, center_val, &
            xq, xq_old_plus1, xq_new, work, var_old_plus1, var_new, ierr)
         use interp_1d_def
         use interp_1d_lib
         type (star_info), pointer :: s
         integer, intent(in) :: i_var, nz, nz_old, nzlo, nzhi, comes_from(:)
         real(dp),intent(in) :: center_val
         real(dp), dimension(:,:), pointer :: xh, xh_old
         real(dp), dimension(:), pointer :: work
         real(dp), dimension(:) :: &
            xq, xq_old_plus1, var_old_plus1, var_new, xq_new
         integer, intent(out) :: ierr

         integer :: n, k

         include 'formats'

         ierr = 0
         n = nzhi - nzlo + 1

         do k=1,nz_old
            var_old_plus1(k) = xh_old(i_var,k)
         end do
         var_old_plus1(nz_old+1) = center_val

         call interpolate_vector( &
            nz_old+1, xq_old_plus1, n, xq_new, &
            var_old_plus1, var_new, interp_pm, nwork, work, &
            'mesh_adjust do_xh_pt_var', ierr)
         if (ierr /= 0) then
            return
         end if

         do k=nzlo,nzhi
            xh(i_var,k) = max(0d0,var_new(k+1-nzlo))
         end do

         n = nzlo - 1
         if (n > 0) then
            do k=1,n
               xh(i_var,k) = xh_old(i_var,k)
            end do
         end if

         if (nzhi < nz) then
            n = nz - nzhi - 1  ! nz-n = nzhi+1
            do k=0,n
               xh(i_var,nz-k) = xh_old(i_var,nz_old-k)
            end do
         end if

      end subroutine do_xh_pt_var


      subroutine do_L( &
            s, nz, nz_old, nzlo, nzhi, comes_from, xh, xh_old, &
            xq, xq_old_plus1, xq_new, work, L_old_plus1, L_new, ierr)
         use interp_1d_def
         use interp_1d_lib
         type (star_info), pointer :: s
         integer, intent(in) :: nz, nz_old, nzlo, nzhi, comes_from(:)
         real(dp), dimension(:,:), pointer :: xh, xh_old
         real(dp), dimension(:), pointer :: work
         real(dp), dimension(:) :: &
            xq, xq_old_plus1, L_old_plus1, L_new, xq_new
         integer, intent(out) :: ierr

         integer :: n, i_lum, k

         include 'formats'

         ierr = 0
         i_lum = s% i_lum
         if (i_lum == 0) return
         n = nzhi - nzlo + 1

         do k=1,nz_old
            L_old_plus1(k) = xh_old(i_lum,k)
         end do
         L_old_plus1(nz_old+1) = s% L_center

         call interpolate_vector( &
               nz_old+1, xq_old_plus1, n, xq_new, &
               L_old_plus1, L_new, interp_pm, nwork, work, &
               'mesh_adjust do_L', ierr)
         if (ierr /= 0) then
            return

            write(*,*) 'interpolate_vector failed in do_L for remesh'
            call mesa_error(__FILE__,__LINE__,'debug: mesh adjust: do_L')
         end if

         do k=nzlo,nzhi
            xh(i_lum,k) = L_new(k+1-nzlo)
         end do

         n = nzlo - 1
         if (n > 0) then
            do k=1,n
               xh(i_lum,k) = xh_old(i_lum,k)
            end do
         end if

         if (nzhi < nz) then
            n = nz - nzhi - 1  ! nz-n = nzhi+1
            do k=0,n
               xh(i_lum,nz-k) = xh_old(i_lum,nz_old-k)
            end do
         end if

      end subroutine do_L


      subroutine do_alpha_RTI( &
            s, nz, nz_old, nzlo, nzhi, comes_from, xh, xh_old, &
            xq, xq_old_plus1, xq_new, work, alpha_RTI_old_plus1, alpha_RTI_new, ierr)
         use interp_1d_def
         use interp_1d_lib
         type (star_info), pointer :: s
         integer, intent(in) :: nz, nz_old, nzlo, nzhi, comes_from(:)
         real(dp), dimension(:,:), pointer :: xh, xh_old
         real(dp), dimension(:), pointer :: work
         real(dp), dimension(:) :: &
            xq, xq_old_plus1, alpha_RTI_old_plus1, alpha_RTI_new, xq_new
         integer, intent(out) :: ierr

         integer :: n, i_alpha_RTI, k

         include 'formats'

         ierr = 0
         i_alpha_RTI = s% i_alpha_RTI
         n = nzhi - nzlo + 1

         do k=1,nz_old
            alpha_RTI_old_plus1(k) = xh_old(i_alpha_RTI,k)
         end do
         alpha_RTI_old_plus1(nz_old+1) = 0

         call interpolate_vector( &
               nz_old+1, xq_old_plus1, n, xq_new, &
               alpha_RTI_old_plus1, alpha_RTI_new, interp_pm, nwork, work, &
               'mesh_adjust do_alpha_RTI', ierr)
         if (ierr /= 0) then
            return
         end if

         do k=nzlo,nzhi
            xh(i_alpha_RTI,k) = max(0d0,alpha_RTI_new(k+1-nzlo))
         end do

         n = nzlo - 1
         if (n > 0) then
            do k=1,n
               xh(i_alpha_RTI,k) = xh_old(i_alpha_RTI,k)
            end do
         end if

         if (nzhi < nz) then
            n = nz - nzhi - 1  ! nz-n = nzhi+1
            do k=0,n
               xh(i_alpha_RTI,nz-k) = xh_old(i_alpha_RTI,nz_old-k)
            end do
         end if

      end subroutine do_alpha_RTI


      subroutine do_interp_pt_val( &
            s, nz, nz_old, nzlo, nzhi, val, val_old, center_val, &
            xq, xq_old_plus1, xq_new, force_non_negative, &
            work, val_old_plus1, val_new, ierr)
         use interp_1d_def
         use interp_1d_lib
         type (star_info), pointer :: s
         integer, intent(in) :: nz, nz_old, nzlo, nzhi
         real(dp), dimension(:), pointer :: val, val_old
         real(dp), intent(in) :: center_val
         real(dp), dimension(:), pointer :: work
         real(dp), dimension(:) :: &
            xq, xq_old_plus1, xq_new, val_old_plus1, val_new
         logical, intent(in) :: force_non_negative
         integer, intent(out) :: ierr
         integer :: n, k

         include 'formats'

         ierr = 0
         n = nzhi - nzlo + 1

         do k=1,nz_old
            val_old_plus1(k) = val_old(k)
         end do
         val_old_plus1(nz_old+1) = center_val

         call interpolate_vector( &
               nz_old+1, xq_old_plus1, n, xq_new, &
               val_old_plus1, val_new, interp_pm, nwork, work, &
               'mesh_adjust do_interp_pt_val', ierr)
         if (ierr /= 0) then
            return
         end if

         do k=nzlo,nzhi
            val(k) = val_new(k+1-nzlo)
         end do

         n = nzlo - 1
         if (n > 0) then
            do k=1,n
               val(k) = val_old(k)
            end do
         end if

         if (nzhi < nz) then
            n = nz - nzhi - 1  ! nz-n = nzhi+1
            do k=0,n
               val(nz-k) = val_old(nz_old-k)
            end do
         end if

         if (force_non_negative) then
            do k=nzlo,nzhi
               if (val(k) < 0) val(k) = 0
            end do
         end if

      end subroutine do_interp_pt_val


      subroutine do_interp_cell_val( &
            s, nz, nz_old, nzlo, nzhi, val_new_out, val_old, &
            xq, xq_old_plus1, dq, dq_old, work, val_old_plus1, val_new, ierr)
         use interp_1d_def
         use interp_1d_lib
         type (star_info), pointer :: s
         integer, intent(in) :: nz, nz_old, nzlo, nzhi
         real(dp), dimension(:), pointer :: val_new_out, val_old
         real(dp), dimension(:), pointer :: work
         real(dp), dimension(:) :: &
            xq, xq_old_plus1, dq, dq_old, val_old_plus1, val_new
         integer, intent(out) :: ierr

         real(dp), pointer, dimension(:) :: &
            mid_xq_new, mid_xq_old_plus1
         integer :: n, i, k

         ierr = 0
         n = nzhi - nzlo + 1
         call do_alloc(ierr)
         if (ierr /= 0) return

         do k=1,nz_old
            val_old_plus1(k) = val_old(k)
            mid_xq_old_plus1(k) = xq_old_plus1(k) + 0.5d0*dq_old(k)
         end do
         val_old_plus1(nz_old+1) = val_old_plus1(nz_old)
         mid_xq_old_plus1(nz_old+1) = 1
         do i=1,n
            mid_xq_new(i) = xq(nzlo+i-1) + 0.5d0*dq(nzlo+i-1)
         end do

         call interpolate_vector( &
               nz_old+1, mid_xq_old_plus1, n, mid_xq_new, &
               val_old_plus1, val_new, interp_pm, nwork, work, &
               'mesh_adjust do_interp_cell_val', ierr)
         if (ierr /= 0) then
            call dealloc
            return
         end if

         do i=1,n
            val_new_out(nzlo+i-1) = val_new(i)
         end do

         n = nzlo - 1
         if (n > 0) then
            do i=1,n
               val_new_out(i) = val_old(i)
            end do
         end if

         if (nzhi < nz) then
            n = nz - nzhi - 1  ! nz-n = nzhi+1
            do i=0,n
               val_new_out(nz-i) = val_old(nz_old-i)
            end do
         end if

         call dealloc

         contains

         subroutine do_alloc(ierr)
            integer, intent(out) :: ierr
            call do_work_arrays(.true.,ierr)
         end subroutine do_alloc

         subroutine dealloc
            integer :: ierr
            call do_work_arrays(.false.,ierr)
         end subroutine dealloc

         subroutine do_work_arrays(alloc_flag, ierr)
            use alloc, only: work_array
            logical, intent(in) :: alloc_flag
            integer, intent(out) :: ierr
            logical, parameter :: crit = .false.
            ierr = 0
            call work_array(s, alloc_flag, crit, &
                mid_xq_old_plus1, nz_old+1, nz_alloc_extra, 'mesh_adjust', ierr)
            if (ierr /= 0) return
            call work_array(s, alloc_flag, crit, &
                mid_xq_new, n, nz_alloc_extra, 'mesh_adjust', ierr)
            if (ierr /= 0) return
         end subroutine do_work_arrays

      end subroutine do_interp_cell_val


      subroutine set_split_pressure_and_energy(s, first, last, xa, dm, old_dm, energy, old_PE, old_KE, &
            old_lnP, slope_P, old_lnT, slope_T, old_lnR, xh, density_new, energy_new, state_set)
         use math_lib, only: pow3
         use star_utils, only: cell_specific_KE
         type(star_info), pointer :: s
         integer, intent(in) :: first, last
         real(dp), intent(in) :: xa(:,:), dm(:), old_dm, energy, old_PE, old_KE
         real(dp), intent(in) :: old_lnP, slope_P, old_lnT, slope_T, old_lnR(2)
         real(dp), intent(inout) :: xh(:,:), density_new(:), energy_new(:)
         logical, intent(inout) :: state_set(:)
         integer :: j, n, iter
         real(dp), dimension(size(dm)) :: target, pressure_error, chi_rho, chi_T, step_r, lnd, lnT, &
            e, rho, shell_volume, ke, lnd0, lnT0
         real(dp), dimension(size(dm)+1) :: lnR, r, energy_dlnR
         real(dp) :: cumulative_dm, dm_sum, offset
         real(dp) :: dV_dP, dV_dT, dE_dP, dE_dT, rhs_volume, rhs_energy, det, step_p, step_t
         real(dp) :: volume_error, energy_error, volume, inner_volume, pos, dE_dV_face
         real(dp) :: error, old_error, fraction, offset0
         real(dp) :: limit, d_outer, d_inner, v_p, v_t, v_res
         character(len=strlen) :: saved_retry_message
         real(dp) :: ln_min, ln_max
         real(dp), parameter :: tol = 3d-13

         ! Two common offsets preserve limited slopes of lnP and lnT while
         ! satisfying the donor's volume and the remesher's energy balance.
         n = size(dm)
         ln_min = log(tiny(1d0))
         ln_max = log(huge(1d0))
         lnR(1) = old_lnR(1)
         lnR(n+1) = old_lnR(2)
         r(1) = exp(lnR(1))
         r(n+1) = exp(lnR(n+1))
         volume = four_thirds_pi*(r(1)-r(n+1))*(r(1)*r(1) + r(n+1)*(r(1)+r(n+1)))
         if (volume <= 0d0 .or. energy <= 0d0 .or. old_dm <= 0d0 .or. any(dm <= 0d0)) return
         inner_volume = four_thirds_pi*pow3(r(n+1))
         saved_retry_message = s% retry_message
         dm_sum = sum(dm)
         cumulative_dm = 0d0
         limit = energy*s% max_rel_delta_IE_for_mesh_total_energy_balance
         do j = 1, n
            pos = (cumulative_dm + 0.5d0*dm(j))/dm_sum - 0.5d0
            target(j) = old_lnP + slope_P*pos
            lnT(j) = old_lnT + slope_T*pos
            cumulative_dm = cumulative_dm + dm(j)
            if (limit > 0d0) ke(j) = cell_specific_KE(s,first+j-1,d_outer,d_inner)
         end do
         lnd = log(dm_sum/volume)
         offset = 0d0
         call evaluate_trial(error)
         if (error == huge(1d0)) return
         do iter = 1, 12
            if (error < tol) then
               xh(s% i_lnR,1:n+1) = lnR
               s% r(first:last+1) = r
               xh(s% i_lnd,1:n) = lnd
               xh(s% i_lnT,1:n) = lnT
               density_new = rho
               energy_new = e
               state_set = .true.
               return
            end if
            if (iter == 12) return
            ! A change in any inner daughter volume moves every overlying internal face.
            v_p = 0d0
            v_t = 0d0
            v_res = 0d0
            do j = n, 2, -1
               v_p = v_p + shell_volume(j)/chi_rho(j)
               v_t = v_t + shell_volume(j)*chi_T(j)/chi_rho(j)
               v_res = v_res + shell_volume(j)*pressure_error(j)/chi_rho(j)
               dE_dV_face = energy_dlnR(j)/(3d0*four_thirds_pi*pow3(r(j)))
               dE_dP = dE_dP - dE_dV_face*v_p
               dE_dT = dE_dT + dE_dV_face*v_t
               rhs_energy = rhs_energy - dE_dV_face*v_res
            end do
            det = dV_dP*dE_dT - dE_dP*dV_dT
            if (abs(det) <= epsilon(1d0)*(abs(dV_dP*dE_dT) + abs(dE_dP*dV_dT))) return
            rhs_volume = rhs_volume - volume_error
            rhs_energy = rhs_energy - energy_error
            step_p = (rhs_volume*dE_dT - rhs_energy*dV_dT)/det
            step_t = (dV_dP*rhs_energy - dE_dP*rhs_volume)/det
            step_r = (step_p - pressure_error - chi_T*step_t)/chi_rho
            if (is_bad(step_p) .or. is_bad(step_t) .or. any(is_bad(step_r))) return
            lnd0 = lnd
            lnT0 = lnT
            offset0 = offset
            old_error = error
            fraction = 1d0
            ! Try the full Newton correction first. Backtrack until the residual decreases.
            do
               lnd = lnd0 + fraction*step_r
               lnT = lnT0 + fraction*step_t
               if (all(lnd == lnd0) .and. all(lnT == lnT0)) return
               offset = offset0 + fraction*step_p
               call evaluate_trial(error)
               if (error < old_error) exit
               fraction = 0.5d0*fraction
            end do
         end do

         contains

         subroutine evaluate_trial(trial_error)
            use eos_support, only: get_eos
            use eos_def, only: i_lnPgas, i_lnE, num_eos_basic_results, num_eos_d_dxa_results
            use const_def, only: crad
            use math_lib, only: pow4, log1p
            use star_utils, only: cell_specific_PE
            real(dp), intent(out) :: trial_error
            integer :: j, k, ierr
            real(dp) :: res(num_eos_basic_results), dr(num_eos_basic_results), dt(num_eos_basic_results)
            real(dp) :: dx(num_eos_d_dxa_results,s% species)
            real(dp) :: cumulative_volume, t, prad, pgas, p, volume_fraction, energy_fraction, energy_weight
            real(dp) :: pe, delta, change, d_outer, d_inner, max_pressure_error

            trial_error = huge(1d0)
            ! Evaluate PE on exactly the rounded face radii which will be stored.
            if (any(lnd < ln_min) .or. any(lnd >= ln_max)) return
            if (any(lnT < ln_min) .or. any(lnT >= ln_max/4d0)) return
            rho = exp(lnd)
            do j = 1, n
               if (rho(j) < 1d0) then
                  if (dm(j) >= huge(1d0)*rho(j)) return
               end if
            end do
            shell_volume = dm/rho
            cumulative_volume = 0d0
            do j = n, 2, -1
               if (shell_volume(j) >= volume-cumulative_volume) return
               cumulative_volume = cumulative_volume + shell_volume(j)
               if (cumulative_volume < inner_volume) then
                  lnR(j) = old_lnR(2) + log1p(cumulative_volume/inner_volume)/3d0
               else
                  lnR(j) = log((inner_volume + cumulative_volume)/four_thirds_pi)/3d0
               end if
               r(j) = exp(lnR(j))
            end do
            if (.not. all(r(1:n) > r(2:n+1))) return
            dV_dP = 0d0
            dV_dT = 0d0
            dE_dP = 0d0
            dE_dT = 0d0
            rhs_volume = 0d0
            rhs_energy = 0d0
            volume_error = -1d0
            energy_error = -1d0
            energy_dlnR = 0d0
            do j = 1, n
               k = first+j-1
               t = exp(lnT(j))
               call get_eos(s,k,xa(:,j),rho(j),lnd(j)/ln10,t,lnT(j)/ln10,res,dr,dt,dx,ierr)
               if (ierr /= 0) then
                  s% retry_message = saved_retry_message
                  return
               end if
               if (is_bad(res(i_lnPgas)) .or. is_bad(res(i_lnE))) return
               if (res(i_lnPgas) >= ln_max .or. res(i_lnE) >= ln_max .or. res(i_lnE) < ln_min) return
               pgas = exp(res(i_lnPgas))
               prad = crad*pow4(t)/3d0
               if (pgas >= huge(1d0)-prad) return
               p = pgas + prad
               if (p <= 0d0) return
               pressure_error(j) = (log(p)-target(j))-offset
               chi_rho(j) = (pgas/p)*dr(i_lnPgas)
               chi_T(j) = (pgas*dt(i_lnPgas) + 4d0*prad)/p
               if (chi_rho(j) <= 0d0 .or. is_bad(chi_rho(j))) return
               e(j) = exp(res(i_lnE))
               volume_fraction = shell_volume(j)/volume
               energy_weight = (dm(j)/old_dm)/energy
               energy_fraction = energy_weight*e(j)
               volume_error = volume_error + volume_fraction
               energy_error = energy_error + energy_fraction
               if (limit > 0d0) then
                  pe = cell_specific_PE(s,k,d_outer,d_inner,r(j:j+1))
                  delta = (old_PE + old_KE) - (pe + ke(j))
                  change = mesh_delta_energy(energy,delta,limit)
                  energy_error = energy_error - energy_weight*change
                  if (abs(delta) < limit .and. energy+delta > 0d0) then
                     energy_dlnR(j) = energy_dlnR(j) + energy_weight*d_outer
                     energy_dlnR(j+1) = energy_dlnR(j+1) + energy_weight*d_inner
                  end if
               end if
               ! Eliminate each density correction using its pressure equation.
               dV_dP = dV_dP - volume_fraction/chi_rho(j)
               dV_dT = dV_dT + volume_fraction*chi_T(j)/chi_rho(j)
               dE_dP = dE_dP + energy_fraction*dr(i_lnE)/chi_rho(j)
               dE_dT = dE_dT + energy_fraction*(dt(i_lnE) - dr(i_lnE)*chi_T(j)/chi_rho(j))
               rhs_volume = rhs_volume - volume_fraction*pressure_error(j)/chi_rho(j)
               rhs_energy = rhs_energy + energy_fraction*dr(i_lnE)*pressure_error(j)/chi_rho(j)
            end do
            ! The smallest maximum residual over the free common offset is half the range.
            if (is_bad(volume_error) .or. is_bad(energy_error) .or. any(is_bad(pressure_error))) return
            max_pressure_error = 0.5d0*(maxval(pressure_error)-minval(pressure_error))
            trial_error = max(abs(volume_error),abs(energy_error),max_pressure_error)
         end subroutine evaluate_trial
      end subroutine set_split_pressure_and_energy


      real(dp) function mesh_delta_energy(energy,delta,limit) result(change)
         real(dp), intent(in) :: energy, delta, limit
         change = delta
         if (abs(change) > limit) change = sign(limit,change)
         if (energy + change <= 0d0) change = 0d0
      end function mesh_delta_energy


      subroutine do_lnR_and_lnd( &
            s, nz, nz_old, nzlo, nzhi, cell_type, comes_from, &
            xh, xh_old, xmstar, lnd_old, &
            dqbar, dqbar_old, old_r, old_m, old_rho, &
            dq, dq_old, xq, xq_old_plus1, density_new, work, &
            Vol_old_plus1, Vol_new, new_r, Vol_init, &
            interp_Vol_new, interp_xq, density_init, ierr)
         use interp_1d_def
         use interp_1d_lib
         use num_lib
         type (star_info), pointer :: s
         integer, intent(in) :: nz, nz_old, nzlo, nzhi, comes_from(:)
         integer :: cell_type(:)
         real(dp), dimension(:,:), pointer :: xh, xh_old
         real(dp), intent(in) :: xmstar
         real(dp), dimension(:), pointer :: work
         real(dp), dimension(:) :: &
            lnd_old, dqbar, dqbar_old, old_r, old_m, old_rho, &
            xq, dq, dq_old, xq_old_plus1, density_new, &
            Vol_old_plus1, Vol_new, new_r, Vol_init, &
            interp_Vol_new, interp_xq, density_init
         integer, intent(out) :: ierr

         integer :: k, from_k, n, interp_lo, interp_hi, interp_n
         real(dp) :: Vol_min, Vol_max, cell_Vol, Vol_center, Vm1, V00, Vp1

         logical, parameter :: dbg = .false., trace_PE_residual = .false.

         include 'formats'

         ! NOTE: for interpolating volume, need to add point at center

         ierr = 0

         interp_lo = max(1, nzlo-1)
         interp_hi = min(nz, nzhi+1)
         interp_n = interp_hi - interp_lo + 1

         do k=1,nz_old
            Vol_old_plus1(k) = four_thirds_pi*old_r(k)*old_r(k)*old_r(k)
         end do
         Vol_center = four_thirds_pi*s% R_center*s% R_center*s% R_center
         Vol_old_plus1(nz_old+1) = Vol_center

         ! testing -- check for Vol_old_plus1 strictly decreasing
         do k = 2, nz_old+1
            if (Vol_old_plus1(k) >= Vol_old_plus1(k-1)) then
               ierr = -1
               if (.not. dbg) return
               write(*,3) 'bad old vol', k, nz_old
               write(*,1) 'Vol_old_plus1(k)', Vol_old_plus1(k)
               write(*,1) 'Vol_old_plus1(k-1)', Vol_old_plus1(k-1)
               write(*,'(A)')
               call mesa_error(__FILE__,__LINE__,'debug: mesh adjust: do_lnR_and_lnd')
            end if
         end do

         ! testing -- check for q strictly decreasing
         do k = 2, nz
            if (xq(k) <= xq(k-1)) then
               ierr = -1
               if (.not. dbg) return

               write(*,3) 'bad xq', k, nz, xq(k), xq(k-1)
               call mesa_error(__FILE__,__LINE__,'debug: mesh adjust: do_lnR_and_lnd')
            end if
         end do

         do k=1,interp_n
            interp_xq(k) = xq(interp_lo+k-1)
         end do

         call interpolate_vector( &
               nz_old+1, xq_old_plus1, interp_n, interp_xq, Vol_old_plus1, &
               interp_Vol_new, interp_pm, nwork, work, 'mesh_adjust do_lnR_and_lnd', ierr)
         if (ierr /= 0) then
            if (.not. dbg) return
            write(*,*) 'failed in interpolate_vector'
            call mesa_error(__FILE__,__LINE__,'debug: mesh_adjust')
         end if

         do k=1,interp_n
            Vol_new(interp_lo+k-1) = interp_Vol_new(k)
         end do

         if (Vol_new(interp_lo+1) >= Vol_new(interp_lo)) then
            Vol_new(interp_lo+1) = (Vol_new(interp_lo) + Vol_new(interp_lo+2))/2
            if (dbg) write(*,2) 'fix Vol_new at lo+1', interp_lo+1, Vol_new(interp_lo+1)
            if (Vol_new(interp_lo+1) >= Vol_new(interp_lo)) then
               ierr = -1
               if (.not. dbg) return
               write(*,*) '(Vol_new(interp_lo+1) >= Vol_new(interp_lo))'
               call mesa_error(__FILE__,__LINE__,'debug: mesh_adjust')
            end if
         end if

         do k = interp_lo+1, interp_hi-1
            if (Vol_new(k+1) >= Vol_new(k) .or. Vol_new(k) >= Vol_new(k-1)) then
               if (dbg) write(*,2) 'fix interpolated Vol_new', &
                  k, Vol_new(k+1), Vol_new(k), Vol_new(k-1)
               Vol_min = minval(Vol_new(k-1:k+1))
               Vol_max = maxval(Vol_new(k-1:k+1))
               if (Vol_min == Vol_max .or. is_bad(Vol_min) .or. is_bad(Vol_max)) then
                  ierr = -1
                  if (s% stop_for_bad_nums) then
                     write(*,2) 'Vol_min', k, Vol_min
                     write(*,2) 'Vol_max', k, Vol_max
                     call mesa_error(__FILE__,__LINE__,'mesh_adjust')
                  end if
                  if (.not. dbg) return
                  write(*,1) 'Vol_min', Vol_min
                  write(*,1) 'Vol_max', Vol_max
                  call mesa_error(__FILE__,__LINE__,'debug: mesh_adjust')
               end if
               Vm1 = Vol_new(k-1)
               V00 = Vol_new(k)
               Vp1 = Vol_new(k+1)
               Vol_new(k-1) = Vol_max
               Vol_new(k) = (Vol_max + Vol_min)/2
               Vol_new(k+1) = Vol_min
               if (dbg) write(*,2) 'new Vol_new',  &
                  k, Vol_new(k+1), Vol_new(k), Vol_new(k-1)
               if (Vol_new(k+1) >= Vol_new(k) .or. Vol_new(k) >= Vol_new(k-1)) then
                  ierr = -1
                  if (.not. dbg) return
                  write(*,1) 'Vol_new(k-1)', Vol_new(k-1)
                  write(*,1) 'Vol_new(k)', Vol_new(k)
                  write(*,1) 'Vol_new(k+1)', Vol_new(k+1)
                  call mesa_error(__FILE__,__LINE__,'debug: do_lnR_and_lnd in mesh adjust: interpolation gave non-pos volume')
               end if
            end if
         end do

         call set1_new_r(nzlo)
         do k = nzlo, min(nzhi,nz-1)
            if (ierr /= 0) cycle

            call set1_new_r(k+1)

            if (cell_type(k) == unchanged_type) then
               call store_lnd_in_xh(s, k, lnd_old(comes_from(k)), xh)
               density_new(k) = old_rho(comes_from(k))
               cycle
            end if

            if (new_r(k) <= new_r(k+1)) then
               if (dbg) then
                  write(*,*) 'do_lnR_and_lnd: (new_r(k) <= new_r(k+1))'
                  stop
               end if
               ierr = -1; cycle
            end if

            cell_Vol = Vol_new(k)-Vol_new(k+1)
            if (cell_Vol <= 0) then
               if (dbg) then
                  write(*,2) 'do_lnR_and_lnd: cell_Vol <= 0', k
               end if
               ierr = -1; cycle
            end if
            if (dq(k) <= 0) then
               if (dbg) then
                  write(*,2) 'do_lnR_and_lnd: dq(k) <= 0', k
               end if
               ierr = -1; cycle
            end if
            density_new(k) = xmstar*dq(k)/cell_Vol
            call store_rho_in_xh(s, k, density_new(k), xh)

         end do

         if (ierr /= 0) then
            if (.not. dbg) return
            call mesa_error(__FILE__,__LINE__,'debug: failed in mesh adjust do_lnR_and_lnd')
         end if

         n = nzlo - 1
         if (n > 0) then
            do k=1,n
               new_r(k) = old_r(k)
               density_new(k) = old_rho(k)
               Vol_new(k) = four_thirds_pi*new_r(k)*new_r(k)*new_r(k)
            end do
         end if

         if (nzhi < nz) then
            n = nz - nzhi - 1  ! nz-n = nzhi+1
            do k=0,n
               new_r(nz-k) = old_r(nz_old-k)
               density_new(nz-k) = old_rho(nz_old-k)
               Vol_new(nz-k) = four_thirds_pi*new_r(nz-k)*new_r(nz-k)*new_r(nz-k)
            end do
         else  ! nzhi == nz
            density_new(nz) = xmstar*dq(nz)/(Vol_new(nz) - Vol_center)
            new_r(nz) = pow(Vol_new(nz)/four_thirds_pi, one_third)

            if (dbg) then
               write(*,2) 'old_rho(nz_old)', nz_old, old_rho(nz_old)
               write(*,2) 'density_new(nz)', nz, density_new(nz)
            end if

         end if

         do k=1,nz
            Vol_init(k) = Vol_new(k)
            density_init(k) = density_new(k)
         end do

         do k=1,nz
            from_k = comes_from(k)
            if (new_r(k) == old_r(from_k)) then
               xh(s%i_lnR,k) = xh_old(s%i_lnR,from_k)
            else
               call store_r_in_xh(s,k,new_r(k),xh)
            end if
            if (density_new(k) == old_rho(from_k)) then
               xh(s%i_lnd,k) = xh_old(s%i_lnd,from_k)
            else
               call store_rho_in_xh(s,k,density_new(k),xh)
            end if
         end do


         contains

         subroutine set1_new_r(k)
            integer, intent(in) :: k
            include 'formats'
            if (cell_type(k) == unchanged_type) then
               new_r(k) = old_r(comes_from(k))
            else
               new_r(k) = pow(Vol_new(k)/four_thirds_pi, one_third)
            end if
         end subroutine set1_new_r


      end subroutine do_lnR_and_lnd


      subroutine do_xa( &
            s, nz, nz_old, k, species, cell_type, comes_from, &
            xa, xa_old, xa_c0, xa_c1, xa_c2, &
            xq, dq, xq_old,  dq_old, mesh_adjust_use_quadratic, ierr)
         use chem_def, only: chem_isos
         type (star_info), pointer :: s
         integer, intent(in) :: nz, nz_old, species, k, cell_type(:), comes_from(:)
         real(dp), dimension(:,:), pointer :: xa, xa_old
         real(dp), dimension(:,:) :: xa_c0, xa_c1, xa_c2
         real(dp), dimension(:), pointer :: xq, dq, xq_old, dq_old
         logical, intent(in) :: mesh_adjust_use_quadratic
         integer, intent(out) :: ierr

         integer :: j, jj, k_old, k_old_last, kdbg, order
         real(dp) :: xq_outer, cell_dq, xa_sum, total(species)
         logical :: dbg_get_integral

         include 'formats'

         ierr = 0

         kdbg = -1074

         if (mesh_adjust_use_quadratic) then
            order = 2
         else
            order = 1
         end if

         if (cell_type(k) == unchanged_type .or. &
               cell_type(k) == revised_type) then
            do j=1,species
               xa(j,k) = xa_old(j,comes_from(k))
            end do
            return
         end if

         xq_outer = xq(k)
         if (k == nz) then
            cell_dq = 1 - xq_outer
         else
            cell_dq = dq(k)
         end if

         k_old = max(comes_from(k)-1,1)

         ! sum the old abundances between xq_outer and xq_inner
         dbg_get_integral = .false.
         total(:) = 0
         do j=1,species
            dbg_get_integral = (k == kdbg) .and. (j == 1)  ! h1
            if (dbg_get_integral) write(*,2) trim(chem_isos% name(s% chem_id(j)))
            call get_xq_integral( &
               k_old, nz_old, xq_old, xq_outer, cell_dq, &
               order, xa_c0(:,j), xa_c1(:,j), xa_c2(:,j), &
               total(j), dbg_get_integral, k_old_last, ierr)
         end do

         xa(:,k) = total(:)/cell_dq

         if (k == kdbg) then
            do j=1,species
               write(*,2) 'new ' // trim(chem_isos% name(s% chem_id(j))), k, xa(j,k)
            end do
         end if

         do j=1,species
            if (xa(j,k) > 1 + 1d-8 .or. xa(j,k) < -1d-8) then
               ierr = -1
               return

               do jj=1,species
                  write(*,1) 'xa ' // trim(chem_isos% name(s% chem_id(jj))), xa(jj,k)
               end do
               write(*,'(A)')
               write(*,2) 'sum xa', k, sum(xa(:,k))
               write(*,'(A)')
               write(*,2) 'xa ' // trim(chem_isos% name(s% chem_id(j))), k, xa(j,k)
               write(*,'(A)')
               write(*,2) 'xq_outer', k, xq_outer
               write(*,2) 'xq_inner', k, xq_outer + cell_dq
               write(*,2) 'cell_dq', k, cell_dq
               write(*,'(A)')
               write(*,2) 'xq_old(k_old)', k_old, xq_old(k_old)
               write(*,2) 'xq_inner(k_old)', k_old, xq_old(k_old)+dq_old(k_old)
               write(*,2) 'dq_old(k_old)', k_old, dq_old(k_old)
               write(*,'(A)')
               write(*,2) 'xa_c0(k_old,j)', k_old, xa_c0(k_old,j)
               write(*,2) 'xa_c1(k_old,j)', k_old, xa_c1(k_old,j)
               write(*,2) 'xa_c2(k_old,j)', k_old, xa_c2(k_old,j)
               write(*,'(A)')
               write(*,2) 'old outer', k_old, xa_c0(k_old,j) + xa_c1(k_old,j)*dq_old(k_old)/2
               write(*,2) 'old inner', k_old, xa_c0(k_old,j) - xa_c1(k_old,j)*dq_old(k_old)/2
               write(*,'(A)')
               call mesa_error(__FILE__,__LINE__,'debug: mesh adjust: do_xa')
            end if
         end do

         xa_sum = sum(xa(:,k))
         !write(*,1) 'xa_sum', xa_sum

         if (is_bad(xa_sum)) then
            ierr = -1
            if (s% stop_for_bad_nums) then
               write(*,2) 'xa_sum', k, xa_sum
               call mesa_error(__FILE__,__LINE__,'mesh adjust: do_xa')
            end if
            return

            write(*,*) 'xa_sum', xa_sum
            write(*,*) 'bug in revise mesh, do_xa bad num: k', k
            call mesa_error(__FILE__,__LINE__,'debug: mesh adjust: do_xa')
         end if

         if (abs(1-xa_sum) > 1d-3) then
            ierr = -1
            return
         end if

         xa(:,k) = xa(:,k) / xa_sum

      end subroutine do_xa


      subroutine do1_lnT( &
            s, nz_old, k, &
            species, cell_type, comes_from, &
            xa, xh, xh_old, &
            xq, dq, xq_old, dq_old, eta_old, energy_old, lnT_old, &
            specific_PE_old, specific_KE_old, w_old, &
            density_new, energy_new, ierr)
         use eos_def
         use star_utils, only: set_rmid, cell_specific_PE, cell_specific_KE
         type (star_info), pointer :: s
         integer, intent(in) :: nz_old, k, species, cell_type(:), comes_from(:)
         real(dp), dimension(:,:), pointer :: xa, xh, xh_old
         real(dp), dimension(:) :: &
            xq, dq, xq_old, dq_old, eta_old, energy_old, lnT_old, &
            specific_PE_old, specific_KE_old, w_old, density_new, energy_new
         integer, intent(out) :: ierr

         integer :: k_old
         real(dp) :: &
            Rho, logRho, xq_outer, cell_dq, avg_energy, avg_PE, avg_KE, &
            new_PE, new_KE, max_delta_energy, delta_energy, revised_energy, &
            sum_lnT, avg_lnT, new_lnT, sum_energy, new_xa(species), &
            d_dlnR00, d_dlnRp1, d_dv00, d_dvp1

         include 'formats'

         ierr = 0
         new_xa(:) = xa(:,k)
         k_old = comes_from(k)

         if (cell_type(k) == unchanged_type) then
            xh(s%i_lnT, k) = xh_old(s%i_lnT, k_old)
            energy_new(k) = energy_old(k_old)
            if (is_bad(energy_old(k_old))) then
               write(*,2) 'energy_old(k_old)', k_old, energy_old(k_old)
               call mesa_error(__FILE__,__LINE__,'debug: mesh adjust: do1_lnT')
            end if
            return
         end if

         xq_outer = xq(k)
         cell_dq = dq(k)

         if (cell_type(k) == revised_type) then
            avg_lnT = get_lnT_from_xh(s, k, xh_old)
         else  ! find average lnT between xq_outer and xq_inner
            call get_old_value_integral( &
               k, k_old, nz_old, xq_old, dq_old, xq_outer, cell_dq, &
               lnT_old, sum_lnT, dbg, ierr)
            if (ierr /= 0) then
               if (dbg) write(*,*) 'get_old_value_integral lnT failed for do1_lnT'
               if (.not. dbg) return
               call mesa_error(__FILE__,__LINE__,'debug: mesh adjust: do1_lnT')
            end if
            avg_lnT = sum_lnT/cell_dq
         end if

         if (is_bad(avg_lnT) .or. avg_lnT < 0 .or. avg_lnT > 100) then
            ierr = -1
            if (s% stop_for_bad_nums) then
               write(*,2) 'avg_lnT', k, avg_lnT
               call mesa_error(__FILE__,__LINE__,'mesh adjust: do1_lnT')
            end if
            return
         end if

         if (.not. s% mesh_adjust_get_T_from_E) then
            call store_lnT_in_xh(s, k, avg_lnT, xh)
            energy_new(k) = energy_old(k_old)
            if (is_bad(energy_old(k_old))) then
               write(*,2) 'energy_old(k_old)', k_old, energy_old(k_old)
               call mesa_error(__FILE__,__LINE__,'debug: mesh adjust: do1_lnT')
            end if
            return
         end if

         if (eta_old(k_old) >= eta_limit) then
            call store_lnT_in_xh(s, k, avg_lnT, xh)
            energy_new(k) = energy_old(k_old)
            if (is_bad(energy_old(k_old))) then
               write(*,2) 'eta_old(k_old)', k_old, eta_old(k_old)
               write(*,2) 'energy_old(k_old)', k_old, energy_old(k_old)
               call mesa_error(__FILE__,__LINE__,'debug: mesh adjust: do1_lnT')
            end if
            return
         end if

         if (dbg) write(*,2) 'eta_old(k_old)', k_old, eta_old(k_old)

         if (cell_type(k) == revised_type) then
            avg_energy = energy_old(k_old)
         else  ! find average internal energy between q_outer and q_inner
            call get_old_value_integral( &
               k, k_old, nz_old, xq_old, dq_old, xq_outer, cell_dq, &
               energy_old, sum_energy, dbg, ierr)
            if (ierr /= 0) then
               if (dbg) write(*,*) 'get_old_value_integral failed for do1_lnT'
               if (.not. dbg) return
               call mesa_error(__FILE__,__LINE__,'debug: mesh adjust: energy_old do1_lnT')
            end if
            avg_energy = sum_energy/cell_dq
         end if

         if (s% max_rel_delta_IE_for_mesh_total_energy_balance == 0d0) then

            energy_new(k) = avg_energy

         else

            if (cell_type(k) == revised_type) then
               avg_PE = specific_PE_old(k_old)
            else  ! find average potential energy between q_outer and q_inner
               call get_old_value_integral( &
                  k, k_old, nz_old, xq_old, dq_old, xq_outer, cell_dq, &
                  specific_PE_old, sum_energy, dbg, ierr)
               if (ierr /= 0) then
                  if (dbg) write(*,*) 'get_old_value_integral failed for do1_lnT'
                  if (.not. dbg) return
                  call mesa_error(__FILE__,__LINE__,'debug: mesh adjust: specific_PE_old do1_lnT')
               end if
               avg_PE = sum_energy/cell_dq
            end if

            if (cell_type(k) == revised_type) then
               avg_KE = specific_KE_old(k_old)
            else  ! find average kinetic energy between q_outer and q_inner
               call get_old_value_integral( &
                  k, k_old, nz_old, xq_old, dq_old, xq_outer, cell_dq, &
                  specific_KE_old, sum_energy, dbg, ierr)
               if (ierr /= 0) then
                  if (dbg) write(*,*) 'get_old_value_integral failed for do1_lnT'
                  if (.not. dbg) return
                  call mesa_error(__FILE__,__LINE__,'debug: mesh adjust: specific_KE_old do1_lnT')
               end if
               avg_KE = sum_energy/cell_dq
            end if

            if (ierr /= 0) return
            new_PE = cell_specific_PE(s,k,d_dlnR00,d_dlnRp1)
            new_KE = cell_specific_KE(s,k,d_dv00,d_dvp1)

            max_delta_energy = avg_energy*s% max_rel_delta_IE_for_mesh_total_energy_balance
            delta_energy = avg_PE + avg_KE - (new_PE + new_KE)
            energy_new(k) = avg_energy + mesh_delta_energy(avg_energy,delta_energy,max_delta_energy)

         end if

         ! call eos to calculate lnT from new internal energy

         Rho = density_new(k)
         logRho = log10(Rho)
         call set_lnT_for_energy( &
            s, k, &
            s% net_iso(ih1), s% net_iso(ihe3), s% net_iso(ihe4), species, new_xa, &
            Rho, logRho, energy_new(k), avg_lnT, new_lnT, revised_energy, ierr)
         if (ierr /= 0) then
            if (dbg) write(*,*) 'set_lnT_for_energy failed', k
            new_lnT = avg_lnT
            energy_new(k) = energy_old(k_old)
            ierr = 0
         end if

         call store_lnT_in_xh(s, k, new_lnT, xh)

         if (ierr /= 0) then
            write(*,2) 'mesh_adjust do1_lnT ierr', ierr
            call mesa_error(__FILE__,__LINE__,'do1_lnT')
         end if

      end subroutine do1_lnT


      subroutine get_old_value_integral( &
            k_new, k_old_in, nz_old, xq_old, dq_old, xq_outer, dq_range, &
            value_old, integral, dbg, ierr)
         integer, intent(in) :: k_new, k_old_in, nz_old
         real(dp), intent(in) :: xq_old(:), dq_old(:), xq_outer, dq_range
         real(dp), intent(in), dimension(:) :: value_old
         real(dp), intent(out) :: integral
         logical, intent(in) :: dbg
         integer, intent(out) :: ierr
         real(dp), pointer :: p(:,:)
         nullify(p)
         call get_old_integral( &
            k_new, k_old_in, nz_old, xq_old, dq_old, xq_outer, dq_range, &
            value_old, p, integral, dbg, ierr)
      end subroutine get_old_value_integral


      subroutine get_old_integral( &
            k_new, k_old_in, nz_old, xq_old, dq_old, xq_outer, dq_range, &
            value_old, xh_old, integral, dbg, ierr)
         integer, intent(in) :: k_new, k_old_in, nz_old
         real(dp), intent(in) :: xq_old(:), dq_old(:), xq_outer, dq_range
         real(dp), intent(in) :: value_old(:)
         real(dp), intent(in), pointer :: xh_old(:,:)
         real(dp), intent(out) :: integral
         logical, intent(in) :: dbg
         integer, intent(out) :: ierr

         integer :: k, k_old
         real(dp) :: xq_inner, sum_dqs, old_xq_outer, old_xq_inner, &
            dq_overlap, val

         include 'formats'

         if (dbg) write(*,*)

         ierr = 0

         k_old = k_old_in
         ! move starting k_old if necessary
         do
            if (k_old <= 1) exit
            if (xq_old(k_old) <= xq_outer) exit
            k_old = k_old - 1
         end do

         xq_inner = xq_outer + dq_range
         old_xq_inner = xq_old(k_old)
         sum_dqs = 0
         integral = 0d0

         if (dbg) write(*,*)
         if (dbg) write(*,3) 'k_new k_old xq_outer xq_inner dq_range', &
            k_new, k_old, xq_outer, xq_inner, dq_range

         do k = k_old, nz_old

            if (dq_range <= sum_dqs) exit
            old_xq_outer = old_xq_inner
            if (k == nz_old) then
               old_xq_inner = 1
            else
               old_xq_inner = xq_old(k+1)
            end if

            if (dbg) write(*,3) 'k_new k_old old_xq_outer old_xq_inner', &
               k_new, k, old_xq_outer, old_xq_inner

            val = value_old(k)

            if (old_xq_inner <= xq_inner .and. old_xq_outer >= xq_outer) then

               if (dbg) write(*,1) 'entire old cell is in new range'

               sum_dqs = sum_dqs + dq_old(k)
               integral = integral + val*dq_old(k)

            else if (old_xq_inner >= xq_inner .and. old_xq_outer <= xq_outer) then

               if (dbg) write(*,1) 'entire new range is in this old cell'

               sum_dqs = dq_range
               integral = val*dq_range

            else  ! only use the part of old cell that is in new range

               if (xq_inner <= old_xq_inner) then

                  if (dbg) write(*,1) 'last part of the new range'

                  integral = integral + val*(dq_range - sum_dqs)
                  sum_dqs = dq_range

               else  ! partial overlap -- general case

                  dq_overlap = max(0d0, old_xq_inner - xq_outer)
                  sum_dqs = sum_dqs + dq_overlap
                  integral = integral + val*dq_overlap

                  if (dbg) write(*,1) 'partial overlap'

               end if

            end if

         end do

         if (dbg) write(*,2) 'integral/dq_range', &
            k_new, integral/dq_range, integral, dq_range
         if (dbg) write(*,*)

      end subroutine get_old_integral


      subroutine set_lnT_for_energy( &
            s, k, h1, he3, he4, species, xa, &
            Rho, logRho, energy, lnT_guess, lnT, result_energy, ierr)
         type (star_info), pointer :: s
         integer, intent(in) :: k, h1, he3, he4, species
         real(dp), intent(in) :: xa(species), Rho, logRho, energy, lnT_guess
         real(dp), intent(out) :: lnT, result_energy
         integer, intent(out) :: ierr
         call set_lnT_for_energy_with_tol( &
            s, k, h1, he3, he4, species, xa, 1d-11, &
            Rho, logRho, energy, lnT_guess, lnT, result_energy, ierr)
      end subroutine set_lnT_for_energy


      subroutine set_lnT_for_energy_with_tol( &
            s, k, h1, he3, he4, species, xa, tol, &
            Rho, logRho, energy, lnT_guess, lnT, result_energy, ierr)
         use eos_support, only: solve_eos_given_DE
         use eos_def, only: num_eos_basic_results, num_eos_d_dxa_results, i_lnE
         use chem_lib, only: basic_composition_info
         type (star_info), pointer :: s
         integer, intent(in) :: k, h1, he3, he4, species
         real(dp), intent(in) :: xa(species), tol, Rho, logRho, energy, lnT_guess
         real(dp), intent(out) :: lnT, result_energy
         integer, intent(out) :: ierr

         real(dp) :: &
            logT, res(num_eos_basic_results), &
            d_dlnd(num_eos_basic_results), d_dlnT(num_eos_basic_results), &
            d_dxa(num_eos_d_dxa_results, s% species), &
            logT_tol, logE_tol

         include 'formats'

         ierr = 0

         logT_tol = tol  ! 1d-11
         logE_tol = tol  ! 1d-11
         call solve_eos_given_DE( &
            s, k, xa(:), &
            logRho, log10(energy), lnT_guess/ln10, &
            logT_tol, logE_tol, &
            logT, res, d_dlnd, d_dlnT, &
            d_dxa, &
            ierr)
         lnT = logT*ln10

         result_energy = exp(res(i_lnE))

         if (ierr /= 0 .or. is_bad_num(lnT)) then
            ierr = -1
            if (s% stop_for_bad_nums) then
               write(*,2) 'lnT', k, lnT
               call mesa_error(__FILE__,__LINE__,'mesh adjust: do1_lnT')
            end if
            return
         end if

         contains

         subroutine show
            include 'formats'
            write(*,'(A)')
            write(*,*) 'set_lnT_for_energy ierr', ierr
            write(*,*) 'k', k
            write(*,'(A)')
            write(*,1) 'lnT =', lnT
            write(*,'(A)')
            write(*,1) 'logRho =', logRho
            write(*,1) 'logT_guess =', lnT_guess/ln10
            write(*,1) 'energy =', energy
            write(*,'(A)')
            write(*,'(A)')
         end subroutine show

      end subroutine set_lnT_for_energy_with_tol


      ! Stiriba, Youssef, Appl, Numer. Math. 45, 499-511. 2003.

         ! LPP-HARMOD -- local piecewise parabolic reconstruction

         ! interpolant is derived to conserve integral of v in cell k
         ! interpolant slope at cell midpoint is harmonic mean of slopes between adjacent cells
         ! where these slopes between cells are defined as the difference between cell averages
         ! divided by the distance between cell midpoints.
         ! interpolant curvature based on difference between the midpoint slope
         ! and the smaller in magnitude of the slopes between adjacent cells.

         ! interpolant f(dq) = a + b*dq + (c/2)*dq^2, with dq = q - q_midpoint
         ! c0 holds a's, c1 holds b's, and c2 holds c's.


      subroutine get1_lpp(k, ldv, nz, j, dq, v, quad, c0, c1, c2)
         integer, intent(in) :: k, ldv, nz, j
         real(dp), intent(in) :: dq(:)  ! (nz)
         real(dp), intent(in) :: v(:,:)  ! (ldv,nz)
         logical, intent(in) :: quad
         real(dp), dimension(:) :: c0, c1, c2

         real(dp) :: vbdy1, vbdy2, dqhalf, sm1, s00, sprod
         real(dp), parameter :: rel_curvature_limit = 0.1d0

         logical :: dbg

         include 'formats'

         if (k == 1 .or. k == nz) then
            call set_const
            return
         end if

         dbg = .false.
         !dbg = (k == 30 .and. j == 3) ! .false.

         sm1 = (v(j,k-1) - v(j,k)) / ((dq(k-1) + dq(k))/2)
         s00 = (v(j,k) - v(j,k+1)) / ((dq(k) + dq(k+1))/2)

         sprod = sm1*s00
         if (sprod <= 0) then
            ! at local min or max, so set slope and curvature to 0.
            call set_const
            return
         end if

         if (.not. quad) then
            c0(k) = v(j,k)
            c1(k) = (sm1 + s00)/2  ! use average to smooth abundance transitions
            c2(k) = 0  ! Yan Wang fixed this -- it was left out initially.
         else
            c1(k) = sprod*2/(s00 + sm1)  ! harmonic mean slope
            if (abs(sm1) <= abs(s00)) then
               c2(k) = (sm1 - c1(k))/(2*dq(k))
            else
               c2(k) = (c1(k) - s00)/(2*dq(k))
            end if
            c0(k) = v(j,k) - c2(k)*dq(k)*dq(k)/24
         end if

         ! check values at edges for monotonicity
         dqhalf = dq(k)/2
         vbdy1 = c0(k) + c1(k)*dqhalf + c2(k)/2*dqhalf*dqhalf  ! value at face(k)
         vbdy2 = c0(k) - c1(k)*dqhalf + c2(k)/2*dqhalf*dqhalf  ! value at face(k+1)
         if ((v(j,k-1) - vbdy1)*(vbdy1 - v(j,k)) < 0 .or. &
             (v(j,k) - vbdy2)*(vbdy2 - v(j,k+1)) < 0) then
            if (dbg) then
               write(*,*) 'non-monotonic'
               write(*,2) 'v(j,k-1)', k-1, v(j,k-1)
               write(*,2) 'vbdy1', k, vbdy1
               write(*,2) 'v(j,k)', k, v(j,k)
               write(*,2) 'vbdy2', k, vbdy2
               write(*,2) 'v(j,k+1)', k+1, v(j,k+1)
               write(*,'(A)')
               write(*,2) 'v(j,k-1) - vbdy1', k, v(j,k-1) - vbdy1
               write(*,2) 'vbdy1 - v(j,k+1)', k, vbdy1 - v(j,k+1)
               write(*,'(A)')
               write(*,2) 'v(j,k-1) - vbdy2', k, v(j,k-1) - vbdy2
               write(*,2) 'vbdy2 - v(j,k+1)', k, vbdy2 - v(j,k+1)
               write(*,'(A)')
               write(*,2) 'sm1', k, sm1
               write(*,2) 's00', k, s00
               write(*,'(A)')
               call mesa_error(__FILE__,__LINE__,'debug: get1_lpp')
            end if
            c2(k) = 0
            if (abs(sm1) <= abs(s00)) then
               c1(k) = sm1
            else
               c1(k) = s00
            end if
         end if

         contains

         subroutine set_const
            c0(k) = v(j,k)
            c1(k) = 0
            if (quad) c2(k) = 0
         end subroutine set_const

      end subroutine get1_lpp


      subroutine get_xq_integral( &
            k_old_in, nz_old, xq_old, xq_outer, dq, &
            order, c0, c1, c2, integral, dbg, k_old_last, ierr)
         ! integrate val(j,:) from xq_inner to xq_outer, with xq_inner = xq_outer + dq
         integer, intent(in) :: k_old_in, nz_old
         real(dp), intent(in) :: xq_old(:), xq_outer, dq
         integer, intent(in) :: order  ! 0, 1, 2
         real(dp), intent(in), dimension(:) :: c0, c1, c2  ! coefficients
         real(dp), intent(out) :: integral
         logical, intent(in) :: dbg
         integer, intent(out) :: k_old_last, ierr

         integer :: k, k_old
         real(dp) :: a, b, c, old_xq_inner, old_xq_outer, xq_inner, &
            xq_overlap_outer, xq_overlap_inner, dq1, sum_dqs, old_xq_mid, &
            v_overlap_outer, v_overlap_inner, dq_outer, dq_inner, avg_value

         include 'formats'

         if (dbg) write(*,*)

         ierr = 0
         k_old = k_old_in
         ! move starting k_old if necessary
         do
            if (k_old <= 1) exit
            if (xq_old(k_old) <= xq_outer) exit
            k_old = k_old - 1
         end do
         xq_inner = xq_outer + dq
         old_xq_inner = xq_old(k_old)
         sum_dqs = 0
         integral = 0d0

         do k = k_old, nz_old
            if (dq <= sum_dqs) exit
            old_xq_outer = old_xq_inner
            if (k == nz_old) then
               old_xq_inner = 1
            else
               old_xq_inner = xq_old(k+1)
            end if
            xq_overlap_outer = max(xq_outer, old_xq_outer)
            xq_overlap_inner = min(xq_inner, old_xq_inner)

            if (dbg) then
               write(*,2) 'xq_overlap_outer', k, xq_overlap_outer
               write(*,2) 'xq_outer', k, xq_outer
               write(*,2) 'old_xq_outer', k, old_xq_outer
               write(*,2) 'xq_overlap_inner', k, xq_overlap_inner
               write(*,2) 'xq_inner', k, xq_inner
               write(*,2) 'old_xq_inner', k, old_xq_inner
            end if

            if (sum_dqs == 0 .and. xq_overlap_outer == xq_outer .and.  &
               xq_overlap_inner == xq_inner) then
               ! fully contained
               xq_inner = xq_outer + dq
               xq_overlap_inner = xq_inner
               dq1 = dq
            else if (old_xq_inner >= xq_inner) then  ! this is the last one
               dq1 = dq - sum_dqs
            else
               dq1 = max(0d0, xq_overlap_inner-xq_overlap_outer)
            end if
            sum_dqs = sum_dqs + dq1
            ! interpolant f(dq) = a + b*dq + (c/2)*dq^2, with dq = q - q_midpoint
            a = c0(k)
            b = c1(k)
            if (order == 2) then
               c = c2(k)
            else
               c = 0
            end if

            if (dq1 == 0 .or. (b==0 .and. c==0)) then
               avg_value = a
            else
               old_xq_mid = (old_xq_outer + old_xq_inner)/2
               dq_outer = old_xq_mid - xq_overlap_outer
               dq_inner = old_xq_mid - xq_overlap_inner

               if (order == 0) then
                  avg_value = a
               else if (order == 1 .or. c == 0) then
                  ! use slope to estimate average value in the region being used
                  if (dbg) write(*,*) 'use slope to estimate average value'
                  v_overlap_outer = a + dq_outer*b
                  v_overlap_inner = a + dq_inner*b
                  avg_value = (v_overlap_outer + v_overlap_inner)/2
               else  ! use quadratic reconstruction
                  if (dbg) write(*,*) 'use quadratic reconstruction'
                  avg_value = &
                     a + b*(dq_inner + dq_outer)/2 + &
                        c*(dq_inner*dq_inner + dq_inner*dq_outer + dq_outer*dq_outer)/6
               end if
            end if
            integral = integral + dq1*avg_value
            if (dbg) then
               write(*,2) 'a', k, a
               write(*,2) 'b', k, b
               write(*,2) 'c', k, c
               write(*,2) 'dq1', k, dq1
               write(*,2) 'avg_value', k, avg_value
               write(*,2) 'integral', k, integral
               write(*,'(A)')
            end if
            k_old_last = k
            if (old_xq_inner >= xq_inner) exit  ! this is the last one

         end do

         if (dbg) write(*,1) 'integral/dq', integral/dq, integral, dq

      end subroutine get_xq_integral


      subroutine adjust_omega(s, nz, nz_old, nzlo, nzhi, old_j_rot, &
            old_dq, new_dq, old_dqbar, new_dqbar, ierr)
         use hydro_rotation, only: w_div_w_roche_jrot, update1_i_rot_from_xh
         use const_def, only: qp
         use accurate_sum, only: accurate_real, assignment(=), operator(+), operator(-)
         type (star_info), pointer :: s
         integer, intent(in) :: nz, nz_old, nzlo, nzhi
         real(dp), dimension(:), intent(in) :: &
            old_j_rot, old_dq, new_dq, old_dqbar, new_dqbar
         integer, intent(out) :: ierr
         type(accurate_real) :: j_error
         real(dp) :: correction_norm, domega, r00
         integer :: k

         ierr = 0

!$OMP PARALLEL DO PRIVATE(k, r00) SCHEDULE(dynamic,2)
         do k = 1, nz
            r00 = get_r_from_xh(s,k)
            s% w_div_w_crit_roche(k) = &
               w_div_w_roche_jrot(r00,s% m(k),s% j_rot(k),s% cgrav(k), &
               s% w_div_wcrit_max, s% w_div_wcrit_max2, s% w_div_wc_flag)
            call update1_i_rot_from_xh(s, k)
            s% omega(k) = s% j_rot(k)/s% i_rot(k)% val
         end do
!$OMP END PARALLEL DO

         ! Accumulate old minus new in one sum to avoid subtracting rounded totals.
         j_error = 0.0_qp
         do k = 1, nz_old
            j_error = j_error + real(old_dqbar(k),qp)*real(old_j_rot(k),qp)
         end do
         do k = 1, nz
            j_error = j_error - real(new_dqbar(k),qp)*real(s% j_rot(k),qp)
         end do
         correction_norm = 0d0
         do k = nzlo, nzhi
            correction_norm = correction_norm + &
               new_dqbar(k)*s% i_rot(k)% val
         end do

         ! RSP uses half of the innermost cell in its dm_bar definition.
         if (s% rsp_flag .or. s% RSP2_flag) then
            j_error = j_error - &
               0.5_qp*real(old_dq(nz_old),qp)*real(old_j_rot(nz_old),qp)
            j_error = j_error + &
               0.5_qp*real(new_dq(nz),qp)*real(s% j_rot(nz),qp)
            if (nzhi == nz) correction_norm = correction_norm - &
               0.5d0*new_dq(nz)*s% i_rot(nz)% val
         end if

         if (correction_norm <= 0d0 .or. is_bad(correction_norm)) then
            ierr = -1
            return
         end if
         domega = real(j_error%value()/real(correction_norm,qp),dp)
         if (is_bad(domega)) then
            ierr = -1
            return
         end if

         ! A constant omega correction restores the discrete total angular momentum.
!$OMP PARALLEL DO PRIVATE(k, r00) SCHEDULE(dynamic,2)
         do k = nzlo, nzhi
            s% j_rot(k) = s% j_rot(k) + domega*s% i_rot(k)% val
            r00 = get_r_from_xh(s,k)
            s% w_div_w_crit_roche(k) = &
               w_div_w_roche_jrot(r00,s% m(k),s% j_rot(k),s% cgrav(k), &
               s% w_div_wcrit_max, s% w_div_wcrit_max2, s% w_div_wc_flag)
            call update1_i_rot_from_xh(s, k)
            s% omega(k) = s% j_rot(k)/s% i_rot(k)% val
         end do
!$OMP END PARALLEL DO

      end subroutine adjust_omega


      ! like adjust_omega.  conserve kinetic energy
      subroutine do_v( &
            s, nz, nz_old, cell_type, comes_from, &
            old_xq, new_xq, old_dq, new_dq, xh, xh_old, &
            xout_old, xout_new, old_dqbar, new_dqbar, old_ke, ierr)
         use alloc
         type (star_info), pointer :: s
         integer, intent(in) :: nz, nz_old
         integer, dimension(:) :: cell_type, comes_from
         real(dp), dimension(:) :: &
            xout_old, xout_new, old_dqbar, new_dqbar, &
            old_xq, new_xq, old_dq, new_dq, old_ke
         real(dp), dimension(:,:) :: xh, xh_old
         integer, intent(out) :: ierr

         integer :: k, op_err, i_v
         real(dp) :: old_ke_tot, new_ke_tot, xmstar, err

         include 'formats'
         ierr = 0
         i_v = s% i_v
         xmstar = s% xmstar

         old_ke_tot = 0d0
         do k=1,nz_old  ! skip common factor 1/2 xmstar in ke
            old_ke(k) = old_dqbar(k)*xh_old(i_v,k)*xh_old(i_v,k)
            old_ke_tot = old_ke_tot + old_ke(k)
         end do

!$OMP PARALLEL DO PRIVATE(k,op_err) SCHEDULE(dynamic,2)
         do k = 1, nz
            op_err = 0
            call adjust1_v( &
               s, k, nz, nz_old, cell_type, comes_from, xout_old, xout_new, &
               old_dqbar, new_dqbar, old_ke, i_v, xh, xh_old, op_err)
            if (op_err /= 0) ierr = op_err
         end do
!$OMP END PARALLEL DO
         if (ierr /= 0) then
            return
         end if

         new_ke_tot = 0
         do k=1,nz
            new_ke_tot = new_ke_tot + new_dqbar(k)*xh(i_v,k)*xh(i_v,k)
         end do

         if (abs(old_ke_tot - new_ke_tot) > 1d-7*new_ke_tot) then
            ierr = -1
            s% retry_message = 'failed in mesh_adjust do_v'
            if (s% report_ierr) write(*, *) s% retry_message
            !call mesa_error(__FILE__,__LINE__,'do_v')
            return
         end if

         err = abs(old_ke_tot - new_ke_tot)/max(new_ke_tot,old_ke_tot,1d0)
         s% mesh_adjust_KE_conservation = err

         if (s% trace_mesh_adjust_error_in_conservation) then
            write(*,2) 'mesh adjust error in conservation of KE', s% model_number, &
               err, new_ke_tot, old_ke_tot
            if (err > 1d-10) then
               write(*,*) 'err too large'
               call mesa_error(__FILE__,__LINE__,'do_v')
            end if
         end if

      end subroutine do_v


      subroutine adjust1_v( &
            s, k, nz, nz_old, cell_type, comes_from, xout_old, xout_new, &
            old_dqbar, new_dqbar, old_ke, i_v, xh, xh_old, ierr)
         ! set new value for s% v(k) to conserve kinetic energy
         type (star_info), pointer :: s
         integer, intent(in) :: k, nz, nz_old, i_v
         integer, dimension(:) :: cell_type, comes_from
         real(dp), dimension(:), intent(in) :: &
            xout_old, xout_new, old_dqbar, new_dqbar, old_ke
         real(dp), dimension(:,:) :: xh, xh_old
         integer, intent(out) :: ierr

         real(dp) :: xq_outer, xq_inner, ke_sum, &
            xq0, xq1, new_point_dqbar, dq_sum, dq
         integer :: kk, k_outer

         integer, parameter :: k_dbg = -1

         include 'formats'

         ierr = 0

         if (cell_type(k) == unchanged_type .or. &
               cell_type(k) == revised_type) then
            if (k == 1) then
               xh(i_v,k) = xh_old(i_v,comes_from(k))
               return
            end if
            if (cell_type(k-1) == unchanged_type) then
               xh(i_v,k) = xh_old(i_v,comes_from(k))
               return
            end if
         end if

         xq_outer = xout_new(k)
         new_point_dqbar = new_dqbar(k)
         if (k < nz) then
            xq_inner = xq_outer + new_point_dqbar
         else
            xq_inner = 1d0
         end if

         if (k == k_dbg) then
            write(*,2) 'xq_outer', k, xq_outer
            write(*,2) 'xq_inner', k, xq_inner
            write(*,2) 'new_point_dqbar', k, new_point_dqbar
         end if

         dq_sum = 0d0
         ke_sum = 0
         if (xq_outer >= xout_old(nz_old)) then
            ! new contained entirely in old center zone
            k_outer = nz_old
            if (k == k_dbg) &
               write(*,2) 'new contained in old center', &
                  k_outer, xout_old(k_outer)
         else if (k == 1) then
            k_outer = 1
         else
            k_outer = comes_from(k-1)
         end if

         do kk = k_outer, nz_old  ! loop until reach xq_inner

            if (kk == nz_old) then
               xq1 = 1d0
            else
               xq1 = xout_old(kk+1)
            end if
            if (xq1 <= xq_outer) cycle

            xq0 = xout_old(kk)
            if (xq0 >= xq_inner) then
               if (dq_sum < new_point_dqbar .and. kk > 1) then
                  ! need to add a bit more from the previous source
                  dq = new_point_dqbar - dq_sum
                  dq_sum = new_point_dqbar
                  ke_sum = ke_sum + old_ke(kk-1)*dq/old_dqbar(kk-1)

                  if (k == k_dbg) &
                     write(*,3) 'new k contains some of old kk-1', &
                        k, kk, old_ke(kk-1)*dq, dq_sum

                  end if
               exit
            end if

            if (xq1 < xq_outer) then
               ierr = -1
               return
            end if

            if (xq0 >= xq_outer .and. xq1 <= xq_inner) then  ! entire old kk is in new k

               dq = old_dqbar(kk)
               dq_sum = dq_sum + dq

               if (dq_sum > new_point_dqbar) then
                  ! dq too large -- numerical roundoff problems
                  dq = dq - (new_point_dqbar - dq_sum)
                  dq_sum = new_point_dqbar
               end if

               ke_sum = ke_sum + old_ke(kk)*dq/old_dqbar(kk)

               if (k == k_dbg) &
                  write(*,3) 'new k contains all of old kk', &
                     k, kk, old_ke(kk)*dq, ke_sum

            else if (xq0 <= xq_outer .and. xq1 >= xq_inner) then  ! entire new k is in old kk

               dq = new_dqbar(k)
               dq_sum = dq_sum + dq
               ke_sum = ke_sum + old_ke(kk)*dq/old_dqbar(kk)

               if (k == k_dbg) &
                  write(*,3) 'all new k is in old kk', &
                     k, kk, old_ke(kk)*dq, ke_sum

            else  ! only use the part of old kk that is in new k

               if (k == k_dbg) then
                  write(*,*) 'only use the part of old kk that is in new k', xq_inner <= xq1
                  write(*,1) 'xq_outer', xq_outer
                  write(*,1) 'xq_inner', xq_inner
                  write(*,1) 'xq0', xq0
                  write(*,1) 'xq1', xq1
                  write(*,1) 'dq_sum', dq_sum
                  write(*,1) 'new_point_dqbar', new_point_dqbar
                  write(*,1) 'new_point_dqbar - dq_sum', new_point_dqbar - dq_sum
               end if

               if (xq_inner <= xq1) then  ! this is the last part of new k

                  dq = new_point_dqbar - dq_sum
                  dq_sum = new_point_dqbar

               else  ! we avoid this case if possible because of numerical roundoff

                  if (k == k_dbg) write(*,3) 'we avoid this case if possible', k, kk

                  dq = max(0d0, xq1 - xq_outer)
                  if (dq_sum + dq > new_point_dqbar) dq = new_point_dqbar - dq_sum
                  dq_sum = dq_sum + dq

               end if

               if (k == k_dbg) then
                  write(*,3) 'new k use only part of old kk', k, kk
                  write(*,2) 'dq_sum', k, dq_sum
                  write(*,2) 'dq', k, dq
                  write(*,2) 'old_ke(kk)', kk, old_ke(kk)
                  write(*,2) 'old ke_sum', k, ke_sum
                  write(*,2) 'new ke_sum', k, ke_sum + old_ke(kk)*dq
               end if

               ke_sum = ke_sum + old_ke(kk)*dq/old_dqbar(kk)

               if (dq <= 0) then
                  ierr = -1
                  !return
                  write(*,*) 'dq <= 0', dq
                  call mesa_error(__FILE__,__LINE__,'debugging: adjust1_v')
               end if

            end if

            if (dq_sum >= new_point_dqbar) then
               exit
            end if

         end do

         xh(i_v,k) = sqrt(ke_sum/new_point_dqbar)  ! we have skipped the 1/2 xmstar factor
         if (xh_old(i_v,comes_from(k)) < 0d0) xh(i_v,k) = -xh(i_v,k)

         if (k == k_dbg) then
!$OMP critical (adjust1_v_dbg)
            write(*,2) 'xh(i_v,k) new_dqbar', k, xh(i_v,k), new_dqbar(k)
            write(*,2) 'xh_old(i_v,comes_from(k)) old_dqbar', &
               comes_from(k), xh_old(i_v,comes_from(k)), old_dqbar(comes_from(k))
            if (k == k_dbg) call mesa_error(__FILE__,__LINE__,'adjust1_v')
!$OMP end critical (adjust1_v_dbg)
            !stop
         end if

      end subroutine adjust1_v


      subroutine do_u( &
            s, nz, nz_old, cell_type, comes_from, &
            old_xq, new_xq, old_dq, new_dq, xh, xh_old, &
            xout_old, xout_new, old_ke, ierr)
         use alloc
         type (star_info), pointer :: s
         integer, intent(in) :: nz, nz_old
         integer, dimension(:) :: cell_type, comes_from
         real(dp), dimension(:) :: &
            xout_old, xout_new, old_xq, new_xq, old_dq, new_dq, old_ke
         real(dp), dimension(:,:) :: xh, xh_old
         integer, intent(out) :: ierr

         integer :: k, op_err, i_u
         real(dp) :: old_ke_tot, new_ke_tot, xmstar, err

         include 'formats'
         ierr = 0
         i_u = s% i_u
         xmstar = s% xmstar

         old_ke_tot = 0d0
         do k=1,nz_old  ! skip common factor 1/2 xmstar in ke
            old_ke(k) = old_dq(k)*xh_old(i_u,k)*xh_old(i_u,k)
            old_ke_tot = old_ke_tot + old_ke(k)
         end do

!$OMP PARALLEL DO PRIVATE(k,op_err) SCHEDULE(dynamic,2)
         do k = 1, nz
            op_err = 0
            call adjust1_u( &
               s, k, nz, nz_old, cell_type, comes_from, xout_old, xout_new, &
               old_dq, new_dq, old_ke, i_u, xh, xh_old, op_err)
            if (op_err /= 0) ierr = op_err
         end do
!$OMP END PARALLEL DO
         if (ierr /= 0) then
            return
         end if

         new_ke_tot = 0
         do k=1,nz
            new_ke_tot = new_ke_tot + new_dq(k)*xh(i_u,k)*xh(i_u,k)
         end do

         err = abs(old_ke_tot - new_ke_tot)/max(new_ke_tot,old_ke_tot,1d0)
         s% mesh_adjust_KE_conservation = err

         if (s% trace_mesh_adjust_error_in_conservation) then
            write(*,2) 'mesh adjust error in conservation of KE', s% model_number, &
               err, new_ke_tot, old_ke_tot
            if (err > 1d-10) then
               write(*,*) 'err too large'
               call mesa_error(__FILE__,__LINE__,'do_u')
            end if
         end if

      end subroutine do_u


      subroutine adjust1_u( &
            s, k, nz, nz_old, cell_type, comes_from, xout_old, xout_new, &
            old_dq, new_dq, old_ke, i_u, xh, xh_old, ierr)
         ! set new value for s% u(k) to conserve kinetic energy
         type (star_info), pointer :: s
         integer, intent(in) :: k, nz, nz_old, i_u
         integer, dimension(:) :: cell_type, comes_from
         real(dp), dimension(:), intent(in) :: &
            xout_old, xout_new, old_dq, new_dq, old_ke
         real(dp), dimension(:,:) :: xh, xh_old
         integer, intent(out) :: ierr

         real(dp) :: xq_outer, xq_inner, ke_sum, &
            xq0, xq1, new_cell_dq, dq_sum, dq
         integer :: kk, k_outer

         integer, parameter :: k_dbg = -1

         include 'formats'

         ierr = 0

         if (cell_type(k) == unchanged_type .or. &
               cell_type(k) == revised_type) then
            if (k == 1) then
               xh(i_u,k) = xh_old(i_u,comes_from(k))
               return
            end if
            if (cell_type(k-1) == unchanged_type) then
               xh(i_u,k) = xh_old(i_u,comes_from(k))
               return
            end if
         end if

         xq_outer = xout_new(k)
         new_cell_dq = new_dq(k)
         if (k < nz) then
            xq_inner = xq_outer + new_cell_dq
         else
            xq_inner = 1d0
         end if

         if (k == k_dbg) then
            write(*,2) 'xq_outer', k, xq_outer
            write(*,2) 'xq_inner', k, xq_inner
            write(*,2) 'new_cell_dq', k, new_cell_dq
         end if

         dq_sum = 0d0
         ke_sum = 0
         if (xq_outer >= xout_old(nz_old)) then
            ! new contained entirely in old center zone
            k_outer = nz_old
            if (k == k_dbg) &
               write(*,2) 'new contained in old center', &
                  k_outer, xout_old(k_outer)
         else if (k == 1) then
            k_outer = 1
         else
            k_outer = comes_from(k-1)
         end if

         do kk = k_outer, nz_old  ! loop until reach xq_inner

            if (kk == nz_old) then
               xq1 = 1d0
            else
               xq1 = xout_old(kk+1)
            end if
            if (xq1 <= xq_outer) cycle

            if (xq1 < xq_outer) then
               ierr = -1
               return
            end if

            xq0 = xout_old(kk)
            if (xq0 >= xq_outer .and. xq1 <= xq_inner) then  ! entire old kk is in new k

               dq = old_dq(kk)
               dq_sum = dq_sum + dq

               if (dq_sum > new_cell_dq) then
                  ! dq too large -- numerical roundoff problems
                  dq = dq - (new_cell_dq - dq_sum)
                  dq_sum = new_cell_dq
               end if

               ke_sum = ke_sum + old_ke(kk)*dq/old_dq(kk)

               if (k == k_dbg) &
                  write(*,3) 'new k contains all of old kk', &
                     k, kk, old_ke(kk)*dq, ke_sum

            else if (xq0 <= xq_outer .and. xq1 >= xq_inner) then  ! entire new k is in old kk

               dq = new_dq(k)
               dq_sum = dq_sum + dq
               ke_sum = ke_sum + old_ke(kk)*dq/old_dq(kk)

               if (k == k_dbg) &
                  write(*,3) 'all new k is in old kk', &
                     k, kk, old_ke(kk)*dq, ke_sum

            else  ! only use the part of old kk that is in new k

               if (k == k_dbg) then
                  write(*,*) 'only use the part of old kk that is in new k', xq_inner <= xq1
                  write(*,1) 'xq_outer', xq_outer
                  write(*,1) 'xq_inner', xq_inner
                  write(*,1) 'xq0', xq0
                  write(*,1) 'xq1', xq1
                  write(*,1) 'dq_sum', dq_sum
                  write(*,1) 'new_cell_dq', new_cell_dq
                  write(*,1) 'new_cell_dq - dq_sum', new_cell_dq - dq_sum
               end if

               if (xq_inner <= xq1) then  ! this is the last part of new k

                  dq = new_cell_dq - dq_sum
                  dq_sum = new_cell_dq

               else  ! we avoid this case if possible because of numerical roundoff

                  if (k == k_dbg) write(*,3) 'we avoid this case if possible', k, kk

                  dq = max(0d0, xq1 - xq_outer)
                  if (dq_sum + dq > new_cell_dq) dq = new_cell_dq - dq_sum
                  dq_sum = dq_sum + dq

               end if

               if (k == k_dbg) then
                  write(*,3) 'new k use only part of old kk', k, kk
                  write(*,2) 'dq_sum', k, dq_sum
                  write(*,2) 'dq', k, dq
                  write(*,2) 'old_ke(kk)', kk, old_ke(kk)
                  write(*,2) 'old ke_sum', k, ke_sum
                  write(*,2) 'new ke_sum', k, ke_sum + old_ke(kk)*dq
               end if

               ke_sum = ke_sum + old_ke(kk)*dq/old_dq(kk)

               if (dq <= 0) then
                  ierr = -1
                  !return
                  write(*,*) 'dq <= 0', dq
                  call mesa_error(__FILE__,__LINE__,'debugging: adjust1_u')
               end if

            end if

            if (dq_sum >= new_cell_dq) then
               exit
            end if

         end do

         xh(i_u,k) = sqrt(ke_sum/new_cell_dq)  ! we have skipped the 1/2 xmstar factor
         if (xh_old(i_u,comes_from(k)) < 0d0) xh(i_u,k) = -xh(i_u,k)

         if (k == k_dbg) then
!$OMP critical (adjust1_u_dbg)
            write(*,2) 'xh(i_u,k) new_dq', k, xh(i_u,k), new_dq(k)
            write(*,2) 'xh_old(i_u,comes_from(k)) old_dq', &
               comes_from(k), xh_old(i_u,comes_from(k)), old_dq(comes_from(k))
            if (k == k_dbg) call mesa_error(__FILE__,__LINE__,'adjust1_u')
!$OMP end critical (adjust1_u_dbg)
            !stop
         end if

      end subroutine adjust1_u


      subroutine do_Hp_face( &
            s, nz, nz_old, nzlo, nzhi, comes_from, xh, xh_old, &
            xq, xq_old_plus1, xq_new, work, Hp_face_old_plus1, Hp_face_new, ierr)
         use interp_1d_def
         use interp_1d_lib
         type (star_info), pointer :: s
         integer, intent(in) :: nz, nz_old, nzlo, nzhi, comes_from(:)
         real(dp), dimension(:,:), pointer :: xh, xh_old
         real(dp), dimension(:), pointer :: work
         real(dp), dimension(:) :: &
            xq, xq_old_plus1, Hp_face_old_plus1, Hp_face_new, xq_new
         integer, intent(out) :: ierr

         integer :: n, i_Hp, k

         include 'formats'

         ierr = 0
         i_Hp = s% i_Hp
         if (i_Hp == 0) return
         n = nzhi - nzlo + 1

         do k=1,nz_old
            Hp_face_old_plus1(k) = xh_old(i_Hp,k)
         end do
         Hp_face_old_plus1(nz_old+1) = Hp_face_old_plus1(nz_old)

         call interpolate_vector( &
               nz_old+1, xq_old_plus1, n, xq_new, &
               Hp_face_old_plus1, Hp_face_new, interp_pm, nwork, work, &
               'mesh_adjust do_Hp_face', ierr)
         if (ierr /= 0) then
            return
            write(*,*) 'interpolate_vector failed in do_Hp_face for remesh'
            call mesa_error(__FILE__,__LINE__,'debug: mesh adjust: do_Hp_face')
         end if

         do k=nzlo,nzhi
            xh(i_Hp,k) = Hp_face_new(k+1-nzlo)
         end do

         n = nzlo - 1
         if (n > 0) then
            do k=1,n
               xh(i_Hp,k) = xh_old(i_Hp,k)
            end do
         end if

         if (nzhi < nz) then
            n = nz - nzhi - 1  ! nz-n = nzhi+1
            do k=0,n
               xh(i_Hp,nz-k) = xh_old(i_Hp,nz_old-k)
            end do
         end if

      end subroutine do_Hp_face


      subroutine do_etrb( &  ! same logic as do_u
            s, nz, nz_old, cell_type, comes_from, &
            old_xq, new_xq, old_dq, new_dq, xh, xh_old, &
            xout_old, xout_new, old_eturb, ierr)
         use alloc
         type (star_info), pointer :: s
         integer, intent(in) :: nz, nz_old
         integer, dimension(:) :: cell_type, comes_from
         real(dp), dimension(:) :: &
            xout_old, xout_new, old_xq, new_xq, old_dq, new_dq, old_eturb
         real(dp), dimension(:,:) :: xh, xh_old
         integer, intent(out) :: ierr

         integer :: k, op_err, i_w
         real(dp) :: old_eturb_tot, new_eturb_tot, xmstar, err

         include 'formats'
         ierr = 0
         i_w = s% i_w
         xmstar = s% xmstar

         old_eturb_tot = 0d0
         do k=1,nz_old
            old_eturb(k) = old_dq(k)*pow2(xh_old(i_w,k))
            old_eturb_tot = old_eturb_tot + old_eturb(k)
         end do

!$OMP PARALLEL DO PRIVATE(k,op_err) SCHEDULE(dynamic,2)
         do k = 1, nz
            op_err = 0
            call adjust1_etrb( &
               s, k, nz, nz_old, cell_type, comes_from, xout_old, xout_new, &
               old_dq, new_dq, old_eturb, i_w, xh, xh_old, op_err)
            if (op_err /= 0) ierr = op_err
         end do
!$OMP END PARALLEL DO
         if (ierr /= 0) then
            return
         end if

         new_eturb_tot = 0
         do k=1,nz
            new_eturb_tot = new_eturb_tot + new_dq(k)*pow2(xh(i_w,k))
         end do

         err = abs(old_eturb_tot - new_eturb_tot)/max(new_eturb_tot,old_eturb_tot,1d0)
         s% mesh_adjust_Eturb_conservation = err

         if (s% trace_mesh_adjust_error_in_conservation) then
            write(*,2) 'mesh adjust error in conservation of turbulent energy', s% model_number, &
               err, new_eturb_tot, old_eturb_tot
            if (err > 1d-10) then
               write(*,*) 'err too large'
               call mesa_error(__FILE__,__LINE__,'do_etrb')
            end if
         end if

      end subroutine do_etrb


      subroutine adjust1_etrb( &
            s, k, nz, nz_old, cell_type, comes_from, xout_old, xout_new, &
            old_dq, new_dq, old_eturb, i_w, xh, xh_old, ierr)
         ! set new value for s% w(k) to conserve turbulent energy
         type (star_info), pointer :: s
         integer, intent(in) :: k, nz, nz_old, i_w
         integer, dimension(:) :: cell_type, comes_from
         real(dp), dimension(:), intent(in) :: &
            xout_old, xout_new, old_dq, new_dq, old_eturb
         real(dp), dimension(:,:) :: xh, xh_old
         integer, intent(out) :: ierr

         real(dp) :: xq_outer, xq_inner, eturb_sum, &
            xq0, xq1, new_cell_dq, dq_sum, dq
         integer :: kk, k_outer

         integer, parameter :: k_dbg = -1

         include 'formats'

         ierr = 0

         if (cell_type(k) == unchanged_type .or. &
               cell_type(k) == revised_type) then
            ! just copy the old value
            if (k == 1) then
               xh(i_w,k) = xh_old(i_w,comes_from(k))
               return
            end if
            if (cell_type(k-1) == unchanged_type) then
               xh(i_w,k) = xh_old(i_w,comes_from(k))
               return
            end if
         end if

         xq_outer = xout_new(k)
         new_cell_dq = new_dq(k)
         if (k < nz) then
            xq_inner = xq_outer + new_cell_dq
         else
            xq_inner = 1d0
         end if

         if (k == k_dbg) then
            write(*,2) 'xq_outer', k, xq_outer
            write(*,2) 'xq_inner', k, xq_inner
            write(*,2) 'new_cell_dq', k, new_cell_dq
         end if

         dq_sum = 0d0
         eturb_sum = 0
         if (xq_outer >= xout_old(nz_old)) then
            ! new contained entirely in old center zone
            k_outer = nz_old
            if (k == k_dbg) &
               write(*,2) 'new contained in old center', &
                  k_outer, xout_old(k_outer)
         else if (k == 1) then
            k_outer = 1
         else
            k_outer = comes_from(k-1)
         end if

         do kk = k_outer, nz_old  ! loop until reach xq_inner

            if (kk == nz_old) then
               xq1 = 1d0
            else
               xq1 = xout_old(kk+1)
            end if
            if (xq1 <= xq_outer) cycle

            if (xq1 < xq_outer) then
               ierr = -1
               return
            end if

            xq0 = xout_old(kk)
            if (xq0 >= xq_outer .and. xq1 <= xq_inner) then  ! entire old kk is in new k

               dq = old_dq(kk)
               dq_sum = dq_sum + dq

               if (dq_sum > new_cell_dq) then
                  ! dq too large -- numerical roundoff problems
                  dq = dq - (new_cell_dq - dq_sum)
                  dq_sum = new_cell_dq
               end if

               eturb_sum = eturb_sum + old_eturb(kk)*dq/old_dq(kk)

               if (k == k_dbg) &
                  write(*,3) 'new k contains all of old kk', &
                     k, kk, old_eturb(kk)*dq, eturb_sum

            else if (xq0 <= xq_outer .and. xq1 >= xq_inner) then  ! entire new k is in old kk

               dq = new_dq(k)
               dq_sum = dq_sum + dq
               eturb_sum = eturb_sum + old_eturb(kk)*dq/old_dq(kk)

               if (k == k_dbg) &
                  write(*,3) 'all new k is in old kk', &
                     k, kk, old_eturb(kk)*dq, eturb_sum

            else  ! only use the part of old kk that is in new k

               if (k == k_dbg) then
                  write(*,*) 'only use the part of old kk that is in new k', xq_inner <= xq1
                  write(*,1) 'xq_outer', xq_outer
                  write(*,1) 'xq_inner', xq_inner
                  write(*,1) 'xq0', xq0
                  write(*,1) 'xq1', xq1
                  write(*,1) 'dq_sum', dq_sum
                  write(*,1) 'new_cell_dq', new_cell_dq
                  write(*,1) 'new_cell_dq - dq_sum', new_cell_dq - dq_sum
               end if

               if (xq_inner <= xq1) then  ! this is the last part of new k

                  dq = new_cell_dq - dq_sum
                  dq_sum = new_cell_dq

               else  ! we avoid this case if possible because of numerical roundoff

                  if (k == k_dbg) write(*,3) 'we avoid this case if possible', k, kk

                  dq = max(0d0, xq1 - xq_outer)
                  if (dq_sum + dq > new_cell_dq) dq = new_cell_dq - dq_sum
                  dq_sum = dq_sum + dq

               end if

               if (k == k_dbg) then
                  write(*,3) 'new k use only part of old kk', k, kk
                  write(*,2) 'dq_sum', k, dq_sum
                  write(*,2) 'dq', k, dq
                  write(*,2) 'old_eturb(kk)', kk, old_eturb(kk)
                  write(*,2) 'old eturb_sum', k, eturb_sum
                  write(*,2) 'new eturb_sum', k, eturb_sum + old_eturb(kk)*dq
               end if

               eturb_sum = eturb_sum + old_eturb(kk)*dq/old_dq(kk)

               if (dq <= 0) then
                  ierr = -1
                  !return
                  write(*,*) 'dq <= 0', dq
                  call mesa_error(__FILE__,__LINE__,'debugging: adjust1_etrb')
               end if

            end if

            if (dq_sum >= new_cell_dq) then
               exit
            end if

         end do

         xh(i_w,k) = sqrt(max(0d0,eturb_sum/new_cell_dq))

      end subroutine adjust1_etrb

      end module mesh_adjust
