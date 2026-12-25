! ***********************************************************************
!
!   Copyright (C) 2022  The MESA Team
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

module skye_coulomb_solid
   use math_lib
   use math_def
   use auto_diff, skye_real => auto_diff_real_2var_order3
   use const_def, only: dp, pi, fine, eulernum

   implicit none

   contains

   include 'skye_solid.inc'

   !> Computes the correction deltaG to the linear mixing rule for a two-component Coulomb solid mixture.
   !! From Shuji Ogata, Hiroshi Iyetomi, and Setsuo Ichimaru 1993
   !!
   !! Based on simulations done for charge ratio 4/3 <= Rz <= 4 and 163 <= Gamma <= 383, where
   !! Gamma here is the ionic interaction strength measured for the lower-charge species.
   !! deltaG is defined as deltaF / (x1*x2*Gamma), where deltaF is a free energy per kT per ion
   !! and x1 is the abundance of species 1.
   !!
   !! @param x2 Abundance of the higher-charge species
   !! @param Rz Charge ratio of species (> 1 by definition).
   real(dp) function deltaG_Ogata93(x2, Rz) result(dG)
      ! Inputs
      real(dp), intent(in) :: x2
      real(dp), intent(in) :: Rz

      ! Intermediates
      real(dp) :: CR

      CR = 0.05d0 * pow2(Rz - 1d0) / ((1d0 + 0.64d0 * (Rz - 1d0)) * (1d0 + 0.5d0 * pow2(Rz - 1d0)))
      dG = CR / (1 + &
           (sqrt(x2) * (sqrt(x2) - 0.3d0) * (sqrt(x2) - 0.7d0) * (sqrt(x2) - 1d0)) &
           * 27d0 * (Rz - 1d0) / (1d0 + 0.1d0 * (Rz - 1d0)))

   end function deltaG_Ogata93

   !> Computes the correction deltaG to the linear mixing rule for a two-component Coulomb solid mixture.
   !! Originally from PhysRevE.79.016411 (Equation of state of classical Coulomb plasma mixtures)
   !! by Potekhin, Alexander Y. and Chabrier, Gilles and Rogers, Forrest J.
   !! https://link.aps.org/doi/10.1103/PhysRevE.79.016411
   !!
   !! @param x Abundance of the higher-charge species
   !! @param Rz Charge ratio of species (> 1 by definition).
   real(dp) function deltaG_PC13(x2, Rz) result(dG)
      ! Inputs
      real(dp), intent(in) :: x2
      real(dp), intent(in) :: Rz

      ! Intermediates
      real(dp) :: x

      x = x2 / Rz + (1d0 - 1d0 / Rz) * pow(x2, Rz)
      dG = 0.012d0 * ((x*(1d0-x)) / (x2*(1d0-x2))) * (1d0 - 1d0/pow2(Rz)) * (1d0 - x2 + x2 * pow(Rz,5d0/3d0))

   end function deltaG_PC13

   !> Calculates the correction to the linear mixing rule for a Coulomb solid mixture
   !! by extending a two-component deltaG prescription to the multi-component case, using the
   !! prescription of Medin & Cumming 2010.
   !!
   !! @param n Number of species
   !! @param AY Array of length NMIX holding the masses of species
   !! @param AZion Array of length NMIX holding the charges of species
   !! @param GAME election interaction parameter
   !! @param F mixing free energy correction per ion per kT.
   function solid_mixing_rule_correction(Skye_solid_mixing_rule, n, AY, AZion, GAME) result(F)
      ! Inputs
      character(len=128), intent(in) :: Skye_solid_mixing_rule
      integer, intent(in) :: n
      real(dp), intent(in) :: AZion(:), AY(:)
      type(skye_real), intent(in) :: GAME

      ! Intermediates
      integer :: i,j, num_unique_charges
      real(dp) :: unique_charges(n), charge_abundances(n)
      logical :: found, use_Ogata, use_PC
      integer :: found_index
      real(dp) :: RZ, aj, dG
      type(skye_real) :: GAMI

      ! Output
      type(skye_real) :: F

      ! Parameters
      real(dp), parameter :: C = 0.012d0
      real(dp), parameter :: eps = 1d-40

      ! Identify and group unique charges
      num_unique_charges = 0
      do i=1,n
         found = .false.

         do j=1,num_unique_charges
            if (unique_charges(j) == AZion(i)) then
               found = .true.
               found_index = j
               exit
            end if
         end do

         if (.not. found) then
            num_unique_charges = num_unique_charges + 1
            unique_charges(num_unique_charges) = AZion(i)
            charge_abundances(num_unique_charges) = AY(i)
         else
            charge_abundances(found_index) = charge_abundances(found_index) + AY(i)
         end if
      end do

      use_Ogata = Skye_solid_mixing_rule == 'Ogata'
      use_PC = Skye_solid_mixing_rule == 'PC'
      F = 0d0
      do i=1,num_unique_charges
         if (unique_charges(i) == 0d0) cycle
         GAMI = pre_z(int(unique_charges(i)))% z5_3 * GAME
         do j=1,num_unique_charges
            if (unique_charges(j) == 0d0) cycle

            ! Expression needs R > 1.
            ! From PC2013: 'dF_sol = Sum_i Sum_{j>i} ... where the indices are arranged so that Z_j < Z_{j+1}'
            ! So if j > i then Z_j > Z_i, which means R = Z_j / Z_i > 1.
            ! We extend to the case of equality by grouping equal-charge species together, as above.
            if (unique_charges(j) < unique_charges(i)) cycle

            RZ = unique_charges(j)/unique_charges(i)  ! Charge ratio

            ! max avoids divergence.
            ! The contribution to F scales as abundance_sum^2, so in cases where the max returns eps
            ! we don't care much about the error this incurs.
            aj = charge_abundances(j) / max(eps, charge_abundances(i) + charge_abundances(j))  ! = x2 / (x1 + x2) in MC10's language
            if (use_Ogata) then
               dG = deltaG_Ogata93(aj, RZ)
            else if (use_PC) then
               dG = deltaG_PC13(aj, RZ)
            else
               write(*,*) 'Error: Invalid choice for Skye_solid_mixing_rule.'
               stop
            end if

            F = F +  GAMI * (charge_abundances(i) * charge_abundances(j) * dG)
         end do
      end do
   end function solid_mixing_rule_correction


end module skye_coulomb_solid

module skye_solid_phase
   use math_lib
   use math_def
   use auto_diff, skye_real => auto_diff_real_2var_order1
   use const_def, only: dp, pi, fine, eulernum

   implicit none
   private
   public :: ocp_solid_free_energy, ocp_solid_screening_free_energy_correction, first_order

   contains

   function first_order(x) result(y)
      type(auto_diff_real_2var_order3), intent(in) :: x
      type(skye_real) :: y

      y = skye_real(x%val, x%d1val1, x%d1val2)
   end function first_order

   include 'skye_solid.inc'
end module skye_solid_phase
