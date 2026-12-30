! ***********************************************************************
!
!   Copyright (C) 2009  Bill Paxton, Frank Timmes & The MESA Team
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

module mod_test_net

   implicit none

contains

   subroutine test(quiet)
      use net_def
      use net_lib
      use mod_one_zone_burn, only: do_one_burn
      use test_net_support
      use utils_lib, only: mesa_error

      logical, intent(in) :: quiet

      integer :: ierr

      qt = quiet

      call load_libs

      test_logT = 7.833d0
      test_logRho = 2d0
      screening_mode = extended_screening

      if (.false.) then
         call Do_One_Test('approx21_cr60_plus_co56.net', .false.)
         stop
      end if

      if (.false.) then
         write (*, *) 'inlist_one_zone_burn'
         call do_one_burn('inlist_one_zone_burn', qt)
         stop
      end if

      if (.false.) then
         write (*, *) 'test_one_zone_burn_const_density'
         call do_one_burn('inlist_one_zone_burn_const_density', qt)
         stop
      end if

      if (.false.) then
         write (*, *) 'test_one_zone_burn_const_P'
         call do_one_burn('inlist_test_one_zone_burn_const_P', qt)
         stop
      end if

      if (.false.) then
         call Do_One_Test('pp_extras_alternate.net', .false.)
         stop
      end if

      if (.false.) then
         test_logRho = 6d0
         test_logT = 9.6d0
         call Do_One_Test('approx21.net', .false.)
         stop
      end if

      if (.false.) then
         call Do_One_Test('approx21.net', .false.); stop
      end if

      if (.false.) then
         call Do_One_Test_and_show_Qs('pp_and_cno_extras.net', .false.)
         stop
      end if

      if (.false.) then
         call Do_One_Test('wd_o_ne_ignite.net', .false.)
         stop
      end if

      if (.not. qt) write (*, *) ' **************** basic **************** '

      ! 1st one calls test_net_setup -- after than call change_net
      call test_net_setup('basic.net')
      call do_test_net(.false., .false.)

      if (.not. qt) write (*, *)
      if (.not. qt) write (*, *)
      if (.not. qt) write (*, *) ' **************** o18_and_ne22 **************** '

      call change_net('o18_and_ne22.net')
      call do_test_net(.false., .false.)

      if (.not. qt) write (*, *)
      if (.not. qt) write (*, *)
      if (.not. qt) write (*, *) ' **************** pp_extras **************** '

      call change_net('pp_extras.net')
      call do_test_net(.false., .false.)

      if (.not. qt) write (*, *)
      if (.not. qt) write (*, *)
      if (.not. qt) write (*, *) ' **************** cno_extras **************** '

      call change_net('cno_extras.net')
      call do_test_net(.false., .false.)

      if (.not. qt) write (*, *)
      if (.not. qt) write (*, *)
      if (.not. qt) write (*, *) ' **************** approx21 **************** '

      call change_net('approx21.net')
      test_logRho = 6d0
      test_logT = 9.6d0
      call do_test_net(.false., .false.)

      if (.not. qt) write (*, *)
      if (.not. qt) write (*, *)
      if (.not. qt) write (*, *) ' **************** approx21_plus_co56 **************** '

      call change_net('approx21_plus_co56.net')
      test_logRho = 6d0
      test_logT = 9.6d0
      call do_test_net(.false., .false.)

      if (.not. qt) write (*, *)
      if (.not. qt) write (*, *)
      if (.not. qt) write (*, *) ' **************** approx21_cr60_plus_co56 **************** '

      call change_net('approx21_cr60_plus_co56.net')
      call do_test_net(.false., .false.)

      if (.not. qt) write (*, *)
      if (.not. qt) write (*, *)

      if (.not. qt) write (*, *) 'test_one_zone_burn_small_net'
      call do_one_burn('inlist_test_one_zone_burn_small_net', qt)
!
!         if (.not. qt) write(*,*) 'test_one_zone_burn_big_net'
!         call do_one_burn('inlist_test_one_zone_burn_big_net',qt)
!
      if (.not. qt) write (*, *) 'test_one_zone_burn_const_P'
      call do_one_burn('inlist_test_one_zone_burn_const_P', qt)

      call test_approx21_cno_categories(qt)
      call test_approx21_d_epsneu_dy(qt)

      call test_net_cleanup
      call net_shutdown
      if (.not. qt) write (*, *)

   end subroutine test

   subroutine test_approx21_cno_categories(quiet)
      use chem_def
      use chem_lib, only: composition_info
      use const_def, only: dp
      use math_lib
      use net_def
      use net_lib
      use rates_def, only: chugunov_screening, std_reaction_Qs, std_reaction_neuQs
      use test_net_support, only: change_net, net_handle, species, num_reactions, chem_id
      use utils_lib, only: mesa_error

      logical, intent(in) :: quiet

      type(Net_Info) :: n
      real(dp), allocatable :: x(:), d_eps_nuc_dx(:), dxdt(:), d_dxdt_dRho(:), d_dxdt_dT(:), &
                               d_dxdt_dx(:, :), dabar_dx(:), dzbar_dx(:), dmc_dx(:)
      real(dp), pointer :: rate_factors(:), eps_nuc_categories(:)
      real(dp) :: logTs(3), logRhos(3), T, Rho, logT, logRho
      real(dp) :: xh, xhe, xz, abar, zbar, z2bar, z53bar, ye, mc, sumx
      real(dp) :: eps_nuc, d_eps_nuc_dRho, d_eps_nuc_dT, eps_neu_total, sum_cat, rel_err
      integer :: i, k, ierr

      logTs = [7.3d0, 7.5d0, 7.7d0]
      logRhos = [1.5d0, 1.0d0, 1.0d0]

      call change_net('approx21.net')

      allocate ( &
         x(species), d_eps_nuc_dx(species), dxdt(species), &
         d_dxdt_dRho(species), d_dxdt_dT(species), d_dxdt_dx(species, species), &
         rate_factors(num_reactions), eps_nuc_categories(num_categories), &
         dabar_dx(species), dzbar_dx(species), dmc_dx(species), stat=ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__)

      x = 1d-30
      do i = 1, species
         if (chem_id(i) == ih1) x(i) = 0.70d0
         if (chem_id(i) == ihe4) x(i) = 0.28d0
         if (chem_id(i) == ic12) x(i) = 1.0d-4
         if (chem_id(i) == in14) x(i) = 1.2d-2
         if (chem_id(i) == io16) x(i) = 3.0d-3
         if (chem_id(i) == ihe3) x(i) = 1.0d-6
      end do
      x = x/sum(x)

      call composition_info( &
         species, chem_id(1:species), x, xh, xhe, xz, abar, zbar, z2bar, z53bar, &
         ye, mc, sumx, dabar_dx, dzbar_dx, dmc_dx)

      rate_factors = 1d0
      do k = 1, size(logTs)
         logT = logTs(k)
         logRho = logRhos(k)
         T = exp10(logT)
         Rho = exp10(logRho)
         call net_get( &
            net_handle, .false., n, species, num_reactions, &
            x, T, logT, Rho, logRho, &
            abar, zbar, z2bar, ye, 0.5d0, 0d0, 0d0, &
            rate_factors, 1d0, std_reaction_Qs, std_reaction_neuQs, &
            eps_nuc, d_eps_nuc_dRho, d_eps_nuc_dT, d_eps_nuc_dx, &
            dxdt, d_dxdt_dRho, d_dxdt_dT, d_dxdt_dx, &
            chugunov_screening, eps_nuc_categories, eps_neu_total, ierr)
         if (ierr /= 0) call mesa_error(__FILE__, __LINE__)

         sum_cat = sum(eps_nuc_categories)
         rel_err = abs(sum_cat - eps_nuc)/abs(eps_nuc)
         if (rel_err > 1d-10) then
            write (*, '(a,f6.2,a,es15.7,a,es15.7,a,es12.4)') &
               'test_approx21_cno_categories failed at logT=', logT, &
               ' eps_nuc=', eps_nuc, ' sum(categories)=', sum_cat, ' rel_err=', rel_err
            call mesa_error(__FILE__, __LINE__)
         end if
      end do

      if (.not. quiet) write (*, '(a)') 'test_approx21_cno_categories passed'

      deallocate ( &
         x, d_eps_nuc_dx, dxdt, d_dxdt_dRho, d_dxdt_dT, d_dxdt_dx, &
         rate_factors, eps_nuc_categories, dabar_dx, dzbar_dx, dmc_dx)

   end subroutine test_approx21_cno_categories

   subroutine test_approx21_d_epsneu_dy(quiet)
      use chem_def
      use chem_lib, only: composition_info
      use const_def, only: dp
      use math_lib
      use net_def
      use net_lib
      use rates_def, only: chugunov_screening, std_reaction_Qs, std_reaction_neuQs
      use test_net_support, only: change_net, net_handle, species, num_reactions, chem_id
      use utils_lib, only: mesa_error

      logical, intent(in) :: quiet

      type(Net_Info), allocatable :: n
      real(dp), allocatable :: x(:), xp(:), d_eps_nuc_dx(:), d_eps_nuc_dx0(:), dxdt(:), &
                               d_dxdt_dRho(:), d_dxdt_dT(:), d_dxdt_dx(:, :), &
                               dabar_dx(:), dzbar_dx(:), dmc_dx(:)
      real(dp), pointer :: rate_factors(:), eps_nuc_categories(:)
      real(dp) :: T, Rho, logT, logRho, h, eps0, eps_p, eps_m, fd, ana, rel_err, scale
      real(dp) :: xh, xhe, xz, abar, zbar, z2bar, z53bar, ye, mc, sumx
      real(dp) :: d_eps_nuc_dRho, d_eps_nuc_dT, eps_neu_total
      integer :: i, j, inet, ierr
      character(len=32) :: nets(2)

      nets = [character(len=32) :: 'approx21.net', 'approx21_plus_co56.net']
      h = 1d-5

      do inet = 1, 2
         call change_net(trim(nets(inet)))

         allocate (n, &
            x(species), xp(species), d_eps_nuc_dx(species), d_eps_nuc_dx0(species), dxdt(species), &
            d_dxdt_dRho(species), d_dxdt_dT(species), d_dxdt_dx(species, species), &
            rate_factors(num_reactions), eps_nuc_categories(num_categories), &
            dabar_dx(species), dzbar_dx(species), dmc_dx(species), stat=ierr)
         if (ierr /= 0) call mesa_error(__FILE__, __LINE__)

         do i = 1, species
            x(i) = 1d-3*(1d0 + 0.3d0*sin(7.3d0*dble(i)))
            if (chem_id(i) == ih1) x(i) = 0.6d0
            if (chem_id(i) == ihe4) x(i) = 0.35d0
         end do
         x = x/sum(x)

         call composition_info( &
            species, chem_id(1:species), x, xh, xhe, xz, abar, zbar, z2bar, z53bar, &
            ye, mc, sumx, dabar_dx, dzbar_dx, dmc_dx)
         rate_factors = 1d0

         ! Low T: ni56 (and co56) electron-capture neutrino losses dominate d_eps_nuc_dx
         logT = 6.9d0
         logRho = 1.5d0
         T = exp10(logT)
         Rho = exp10(logRho)
         call eval_one(x, eps0)
         d_eps_nuc_dx0 = d_eps_nuc_dx
         do j = 1, species
            if (chem_id(j) /= ini56 .and. chem_id(j) /= ico56) cycle
            xp = x
            xp(j) = x(j)*(1d0 + h)
            call eval_one(xp, eps_p)
            xp(j) = x(j)*(1d0 - h)
            call eval_one(xp, eps_m)
            fd = (eps_p - eps_m)/(2d0*h)
            ana = d_eps_nuc_dx0(j)*x(j)
            scale = max(abs(fd), 1d-3*abs(eps0))
            rel_err = abs(ana - fd)/scale
            if (rel_err > 1d-4) then
               write (*, '(a,a,1x,a,a,es15.7,a,es15.7,a,es12.4)') &
                  'test_approx21_d_epsneu_dy failed ', trim(nets(inet)), &
                  trim(chem_isos% name(chem_id(j))), ' ana=', ana, ' fd=', fd, ' rel=', rel_err
               call mesa_error(__FILE__, __LINE__)
            end if
         end do

         ! logT = 8.3: beta-limited he3+he4 (dratdumdy1) and CNO ifa branching
         logT = 8.3d0
         logRho = 4.0d0
         T = exp10(logT)
         Rho = exp10(logRho)
         call eval_one(x, eps0)
         d_eps_nuc_dx0 = d_eps_nuc_dx
         do j = 1, species
            if (chem_id(j) /= ihe4 .and. chem_id(j) /= in14) cycle
            xp = x
            xp(j) = x(j)*(1d0 + h)
            call eval_one(xp, eps_p)
            xp(j) = x(j)*(1d0 - h)
            call eval_one(xp, eps_m)
            fd = (eps_p - eps_m)/(2d0*h)
            ana = d_eps_nuc_dx0(j)*x(j)
            scale = max(abs(fd), 1d-3*abs(eps0))
            rel_err = abs(ana - fd)/scale
            if (rel_err > 1d-3) then
               write (*, '(a,a,1x,a,a,es15.7,a,es15.7,a,es12.4)') &
                  'test_approx21_d_epsneu_dy failed ', trim(nets(inet)), &
                  trim(chem_isos% name(chem_id(j))), ' ana=', ana, ' fd=', fd, ' rel=', rel_err
               call mesa_error(__FILE__, __LINE__)
            end if
         end do

         deallocate (n, &
            x, xp, d_eps_nuc_dx, d_eps_nuc_dx0, dxdt, d_dxdt_dRho, d_dxdt_dT, d_dxdt_dx, &
            rate_factors, eps_nuc_categories, dabar_dx, dzbar_dx, dmc_dx)
      end do

      if (.not. quiet) write (*, '(a)') 'test_approx21_d_epsneu_dy passed'

   contains

      subroutine eval_one(xx, eps_out)
         real(dp), intent(in) :: xx(:)
         real(dp), intent(out) :: eps_out
         call net_get( &
            net_handle, .false., n, species, num_reactions, &
            xx, T, logT, Rho, logRho, &
            abar, zbar, z2bar, ye, 0.5d0, 0d0, 0d0, &
            rate_factors, 1d0, std_reaction_Qs, std_reaction_neuQs, &
            eps_out, d_eps_nuc_dRho, d_eps_nuc_dT, d_eps_nuc_dx, &
            dxdt, d_dxdt_dRho, d_dxdt_dT, d_dxdt_dx, &
            chugunov_screening, eps_nuc_categories, eps_neu_total, ierr)
         if (ierr /= 0) call mesa_error(__FILE__, __LINE__)
      end subroutine eval_one

   end subroutine test_approx21_d_epsneu_dy

end module mod_test_net
