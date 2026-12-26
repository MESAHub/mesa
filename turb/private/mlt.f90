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

module MLT
use const_def, only: dp

implicit none

private
public :: calc_MLT_Gamma

   ! Coefficients of the local luminosity relation at a steady MLT face.
   type, public :: MLT_luminosity
      real(dp) :: Y, gradT, A, a0, L0
      real(dp) :: dY_struct_dlnT_m1, dY_struct_dlnT_00
      logical :: valid = .false.
   end type MLT_luminosity

contains

   !> Compute the convective efficiency for MLT and TDC.
   !! Only MLT needs Q, A and Bcubed to compute the velocity and temperature gradient.
   !!
   !! @param MLT_option A string specifying which MLT option to use. Currently supported are Cox, Henyey, ML1, ML2, Mihalas. Note that 'TDC' is also a valid input and will return the Cox result. This is for use when falling back from TDC -> MLT, as Cox is the most-similar prescription to TDC.
   !! @param mixing_length_alpha The mixing length parameter.
   !! @param Henyey_MLT_nu_param The nu parameter in Henyey's MLT prescription.
   !! @param Henyey_MLT_y_param The y parameter in Henyey's MLT prescription.
   !! @param chiT dlnP/dlnT|rho
   !! @param chiRho dlnP/dlnRho|T
   !! @param Cp Specific heat at constant pressure (erg/g/K).
   !! @param grav The acceleration due to gravity (cm/s^2).
   !! @param Lambda The mixing length (cm).
   !! @param rho density (g/cm^3).
   !! @param T temperature (K).
   !! @param opacity opacity (cm^2/g)
   !! @param gradr The radiative temperature gradient dlnT/dlnP_{rad}
   !! @param gradL The Ledoux temperature gradient dlnT/dlnP
   !! @param Gamma The convective efficiency parameter (output).
   !! @param Q Thermodynamic derivative chiT/chiRho in a convection zone.
   !! @param A Ratio of convective to radiative conductivity.
   !! @param Bcubed Driving term in the cubic for Gamma (C&G 14.81).
   !! @param luminosity Convective coefficients for the Newton correction.
   subroutine calc_MLT_Gamma(MLT_option, mixing_length_alpha, Henyey_MLT_nu_param, &
                             Henyey_MLT_y_param, chiT, chiRho, Cp, grav, Lambda, rho, &
                             P, T, opacity, gradr, gradL, Gamma, Q, A, Bcubed, luminosity)
      use const_def, only: dp, clight, crad, two_13, four_13, one_third
      use math_lib, only: pow, pow2, pow3, powm1
      use num_lib
      use utils_lib
      use auto_diff
      type(auto_diff_real_star_order1), intent(in) :: &
         mixing_length_alpha, chiT, chiRho, Cp, grav, Lambda, rho, P, T, opacity, gradr, gradL
      character(len=*), intent(in) :: MLT_option
      real(dp), intent(in) :: Henyey_MLT_nu_param, Henyey_MLT_y_param
      type(auto_diff_real_star_order1), intent(out) :: Gamma, Q, A, Bcubed

      type(MLT_luminosity), intent(out), optional :: luminosity
      integer :: i
      real(dp) :: ff1, ff2, ff3, ff4, f, f0, f1, f2, residual, dlnGamma
      type(auto_diff_real_star_order1) :: &
         omega, a0, ff4_omega2_plus_1, A_1, A_2, &
         A_numerator, A_denom, delta, &
         radiative_conductivity, convective_conductivity
      include 'formats'
      if (gradr > gradL) then
         ! Convection zone

         Q = chiT/chiRho  ! 'Q' param  C&G 14.24
         if (MLT_option == 'Cox' .or. MLT_option == 'TDC') then  ! this assumes optically thick
            a0 = 9d0/4d0
            convective_conductivity = &
               Cp*grav*pow2(Lambda)*rho*(sqrt(Q*rho/(2d0*P)))/9d0  ! erg / (K cm sec)
            radiative_conductivity = &
               (4d0/3d0*crad*clight)*pow3(T)/(opacity*rho)  ! erg / (K cm sec)
            A = convective_conductivity / radiative_conductivity  !  unitless.
         else
            select case(trim(MLT_option))
            case ('Henyey')
               ff1=1.0d0/Henyey_MLT_nu_param
               ff2=0.5d0
               ff3=8.0d0/Henyey_MLT_y_param
               ff4=1.0d0/Henyey_MLT_y_param
            case ('ML1')
               ff1=0.125d0
               ff2=0.5d0
               ff3=24.0d0
               ff4=0.0d0
            case ('ML2')
               ff1=1.0d0
               ff2=2.0d0
               ff3=16.0d0
               ff4=0.0d0
            case ('Mihalas')
               ff1=0.125d0
               ff2=0.5d0
               ff3=16.0d0
               ff4=2.0d0
            case default
               write(*,'(3a)') 'Error: ', trim(MLT_option), ' is not an allowed MLT option'
               call mesa_error(__FILE__,__LINE__)
            end select

            omega = Lambda*rho*opacity
            ff4_omega2_plus_1 = ff4/pow2(omega) + 1d0
            a0 = (3d0/16d0)*ff2*ff3/ff4_omega2_plus_1
            A_1 = 4d0*Cp*sqrt(ff1*P*Q*rho)
            A_2 = mixing_length_alpha*omega*ff4_omega2_plus_1
            A_numerator = A_1*A_2
            A_denom = ff3*crad*clight*pow3(T)
            A = A_numerator/A_denom
         end if

         if (present(luminosity)) then
            luminosity%A = A%val
            luminosity%a0 = a0%val
            luminosity%valid = A%val > 0d0 .and. a0%val > 0d0
         end if

         ! 'B' param  C&G 14.81
         Bcubed = (pow2(A)/a0)*(gradr - gradL)

         ! now solve cubic equation for convective efficiency, Gamma
         ! a0*Gamma^3 + Gamma^2 + Gamma - a0*Bcubed == 0   C&G 14.82,
         ! leave it to Mathematica to find an expression for the root we want
         delta = a0*Bcubed
         Gamma%val = 0d0
         if (delta%val <= 1d100) then
            f = -2d0 + 9d0*a0%val + 27d0*a0%val*a0%val*delta%val
            f0 = pow2(f) + 4d0*(-1d0 + 3d0*a0%val)*(-1d0 + 3d0*a0%val)*(-1d0 + 3d0*a0%val)
            if (f0 > 0d0) then
               f1 = f + sqrt(f0)
               if (f1 > 0d0) then
                  f1 = pow(f1,one_third)
                  ! Match the reciprocal multiplications in auto_diff.
                  f2 = 2d0*two_13*(1d0 - 3d0*a0%val)*powm1(f1)
                  Gamma%val = (four_13*f1 + f2 - 2d0)*powm1(6d0*a0%val)
               end if
            end if
         end if

         ! The analytic root can lose precision by cancellation, or require a
         ! complex square root. There is just one positive root. Each term
         ! on the left of C&G 14.82 gives an upper bound for it.
         associate (g => Gamma%val, a => a0%val, d => delta%val)
            residual = g*(1d0 + g*(1d0 + a*g)) - d
            if (d > 0d0 .and. (g <= 0d0 .or. abs(residual) > 64d0*epsilon(1d0)*d)) then
               g = min(d, sqrt(d), pow(Bcubed%val,one_third))
               ! Newton converges from above. Divide the residual by Gamma to avoid overflow.
               do i = 1, 10
                  dlnGamma = (1d0 + g*(1d0 + a*g) - d/g)/(1d0 + g*(2d0 + 3d0*a*g))
                  if (abs(dlnGamma) <= epsilon(1d0)) exit
                  g = g - g*dlnGamma
               end do
            end if

            ! Differentiate the cubic at the root. The optical depth can change a0.
            Gamma%d1Array = (delta%d1Array - pow3(g)*a0%d1Array)/ &
               (1d0 + 2d0*g + 3d0*a*pow2(g))
         end associate
      else
         ! Radiative zone, because this means that gradr <= gradL
         Gamma = -1d99
      end if

   end subroutine calc_MLT_Gamma

end module MLT
