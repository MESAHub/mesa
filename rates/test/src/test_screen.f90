! ***********************************************************************
!
!   Copyright (C) 2011-2020  Bill Paxton & The MESA Team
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

module test_screen

   use const_def, only: dp
   use rates_lib
   use rates_def
   use utils_lib, only: mesa_error

   implicit none

contains

   subroutine do_test_screen
      use chem_def
      use chem_lib
      use const_lib, only: const_init
      use math_lib

      integer, parameter :: num_isos = 8, max_z_to_cache = 12
      integer :: chem_id(num_isos), i1, i2, ierr
      integer, pointer :: net_iso(:)
      real(dp) :: xin(num_isos), y(num_isos), iso_z(num_isos), xz, abar, zbar, z2bar, z53bar, ye, sumx, &
                  dabar_dx(num_isos), dzbar_dx(num_isos), temp, den, logT, logRho, &
                  sc1a, sc1adt, sc1add, xh, xhe, dmc_dx(num_isos), iso_z158(num_isos)
      type(Screen_Info) :: sc
      real(dp) :: zs13, zhat, zhat2, lzav, aznut, zs13inv, mass_correction  !approx_abar, approx_zbar
      integer :: i
      integer :: h1, he3, he4, c12, n14, o16, ne20, mg24
      character(len=32) :: my_mesa_dir

      include 'formats'

      ierr = 0
      my_mesa_dir = '../..'
      call const_init(my_mesa_dir, ierr)
      if (ierr /= 0) then
         write (*, *) 'const_init failed'
         call mesa_error(__FILE__, __LINE__)
      end if
      call math_init()

      call chem_init('isotopes.data', ierr)
      if (ierr /= 0) then
         write (*, *) 'chem_init failed'
         call mesa_error(__FILE__, __LINE__)
      end if

      h1 = 1
      he3 = 2
      he4 = 3
      c12 = 4
      n14 = 5
      o16 = 6
      ne20 = 7
      mg24 = 8

      allocate (net_iso(num_chem_isos))

      net_iso = 0

      net_iso(ih1) = h1; chem_id(h1) = ih1
      net_iso(ihe3) = he3; chem_id(he3) = ihe3
      net_iso(ihe4) = he4; chem_id(he4) = ihe4
      net_iso(ic12) = c12; chem_id(c12) = ic12
      net_iso(in14) = n14; chem_id(n14) = in14
      net_iso(io16) = o16; chem_id(o16) = io16
      net_iso(ine20) = ne20; chem_id(ne20) = ine20
      net_iso(img24) = mg24; chem_id(mg24) = img24

      logT = 7.7110722845770692D+00
      logRho = 4.5306372623742392D+00

      xin(net_iso(ih1)) = 9.1649493293186402D-22
      xin(net_iso(ihe3)) = 1.8583723770506327D-24
      xin(net_iso(ihe4)) = 9.8958688392029037D-01
      xin(net_iso(ic12)) = 7.3034226840994307D-04
      xin(net_iso(in14)) = 6.2231918940828723D-03
      xin(net_iso(io16)) = 3.6335428720509150D-04
      xin(net_iso(ine20)) = 1.0527812894109640D-03
      xin(net_iso(img24)) = 2.0434463406007555D-03

      i1 = ihe4
      i2 = ic12

      if (.false.) then  ! TESTING

         xin = 0
         xin(net_iso(ih1)) = 0.72d0
         xin(net_iso(ihe4)) = 0.26d0
         xin(net_iso(in14)) = 0.02d0

         i1 = ih1
         i2 = in14

         write (*, 1) 'sum(xin)', sum(xin(:))

         logT = 7d0
         logRho = 1d0

      end if

      call composition_info( &
         num_isos, chem_id, xin, xh, xhe, xz, abar, zbar, z2bar, z53bar, &
         ye, mass_correction, sumx, dabar_dx, dzbar_dx, dmc_dx)

      iso_z(:) = chem_isos%Z(chem_id(:))

      do i = 1, num_isos
         iso_z158(i) = pow(real(chem_isos%Z(chem_id(i)), kind=dp), 1.58d0)
      end do
      y(:) = xin(:)/chem_isos%Z_plus_N(chem_id(:))

      call do1(salpeter_screening, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__)

      call do1(extended_screening, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__)

      call do1(chugunov_screening, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__)

      call do1(no_screening, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__)

      deallocate (net_iso)

      write (*, *) 'done'

   contains

      subroutine do1(sc_mode, ierr)
         use math_lib
         integer, intent(in) :: sc_mode
         integer, intent(out) :: ierr
         character(len=64) :: sc_str
         include 'formats'
         call screening_option_str(sc_mode, sc_str, ierr)
         if (ierr /= 0) return
         write (*, *) trim(sc_str)

         temp = exp10(logT)
         den = exp10(logRho)

         call screen_init_AZ_info( &
            chem_isos%W(i1), dble(chem_isos%Z(i1)), &
            chem_isos%W(i2), dble(chem_isos%Z(i2)), &
            zs13, &
            zhat, zhat2, lzav, aznut, zs13inv, &
            ierr)
         if (ierr /= 0) return

         ! set the context for the reactions
         call screen_set_context( &
            sc, temp, den, logT, logRho, zbar, abar, z2bar, &
            sc_mode, num_isos, y, iso_z158)

         call screen_pair( &
            sc, &
            chem_isos%W(i1), dble(chem_isos%Z(i1)), &
            chem_isos%W(i2), dble(chem_isos%Z(i2)), &
            sc_mode, &
            zs13, zhat, zhat2, lzav, aznut, zs13inv, rattab_tlo, &
            sc1a, sc1adt, sc1add, ierr)
         if (ierr /= 0) return

         write (*, 1) 'logT = ', logT
         write (*, 1) 'logRho = ', logRho
         write (*, 1) 'zbar = ', zbar
         write (*, 1) 'abar = ', abar
         write (*, 1) 'z2bar = ', z2bar
         write (*, 1) 'sc1a = ', sc1a
         write (*, 1) 'sc1adt = ', sc1adt
         write (*, 1) 'sc1add = ', sc1add
         write (*, '(A)')

      end subroutine do1

   end subroutine do_test_screen

   subroutine do_test_screen_chugunov_low_zbar
      use math_lib

      type(Screen_Info) :: sc
      real(dp) :: temp, den, logT, logRho
      real(dp) :: zs13, zhat, zhat2, lzav, aznut, zs13inv
      real(dp) :: sc_near, sc_pure, sc_neut, scdt, scdd
      real(dp) :: y(2), z158(2), ytot, zbar, abar, z2bar
      integer :: ierr

      ierr = 0
      temp = 1.5d7
      den = 150d0
      logT = log10(temp)
      logRho = log10(den)
      zs13 = 0d0
      zhat = 0d0
      zhat2 = 0d0
      lzav = 0d0
      aznut = 0d0
      zs13inv = 0d0

      ! Nearly pure H (zbar just above 1)
      y = [0.999999d0, 1d-6/4d0]
      z158 = [1d0, pow(2d0, 1.58d0)]
      ytot = sum(y)
      abar = 1d0/ytot
      zbar = (y(1) + 2d0*y(2))/ytot
      z2bar = (y(1) + 4d0*y(2))/ytot
      call screen_set_context(sc, temp, den, logT, logRho, zbar, abar, z2bar, &
                              chugunov_screening, 2, y, z158)
      call screen_pair(sc, 1d0, 1d0, 1d0, 1d0, chugunov_screening, &
                       zs13, zhat, zhat2, lzav, aznut, zs13inv, 0d0, sc_near, scdt, scdd, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__)

      ! Pure H (zbar = 1)
      y = [1d0, 0d0]
      ytot = 1d0
      abar = 1d0
      zbar = 1d0
      z2bar = 1d0
      call screen_set_context(sc, temp, den, logT, logRho, zbar, abar, z2bar, &
                              chugunov_screening, 2, y, z158)
      call screen_pair(sc, 1d0, 1d0, 1d0, 1d0, chugunov_screening, &
                       zs13, zhat, zhat2, lzav, aznut, zs13inv, 0d0, sc_pure, scdt, scdd, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__)

      ! 90% protons + 10% neutrons (zbar = 0.9 < 1)
      y = [0.9d0, 0.1d0]
      z158 = [1d0, 0d0]
      ytot = 1d0
      abar = 1d0
      zbar = 0.9d0
      z2bar = 0.9d0
      call screen_set_context(sc, temp, den, logT, logRho, zbar, abar, z2bar, &
                              chugunov_screening, 2, y, z158)
      call screen_pair(sc, 1d0, 1d0, 1d0, 1d0, chugunov_screening, &
                       zs13, zhat, zhat2, lzav, aznut, zs13inv, 0d0, sc_neut, scdt, scdd, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__)

      if (abs(sc_pure - sc_near) > 1d-4 .or. sc_pure <= 1.03d0 .or. sc_neut <= 1.03d0) then
         write (*, '(a,3f10.6)') &
            'do_test_screen_chugunov_low_zbar failed: near/pure/neut =', sc_near, sc_pure, sc_neut
         call mesa_error(__FILE__, __LINE__)
      end if

      write (*, '(a)') 'do_test_screen_chugunov_low_zbar passed'

   end subroutine do_test_screen_chugunov_low_zbar

end module test_screen

