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

module turb
   use const_def, only: dp, pi, boltz_sigma, sqrt_2_div_3, crad, clight, no_mixing, convective_mixing, thermohaline_mixing
   use num_lib
   use utils_lib
   use auto_diff
   use tdc_support, only: tdc_info
   use mlt, only: calc_MLT_Gamma, MLT_luminosity

   implicit none

   private
   public :: set_thermohaline
   public :: set_mlt
   public :: set_tdc
   public :: TDC_luminosity_correction
   public :: MLT_luminosity, MLT_luminosity_correction
   public :: set_TDC_LNA
   public :: set_semiconvection

   ! The luminosity relation at one face before a Newton correction.
   type, public :: TDC_luminosity
      type(tdc_info) :: info
      real(dp) :: Y, gradT
      real(dp) :: dY_struct_dlnT_m1, dY_struct_dlnT_00
      real(dp) :: superad_reduction_factor = 1d0
      logical :: valid = .false.
   end type TDC_luminosity

   contains

   !> Computes the diffusivity of thermohaline mixing when the
   !! thermal gradient is stable and the composition gradient is unstable.
   !!
   !! @param thermohaline_option A string specifying which thermohaline prescription to use.
   !! @param grada Adiabatic gradient dlnT/dlnP
   !! @param gradr Radiative temperature gradient dlnT/dlnP, equals the actual gradient because there's no convection
   !! @param T Temperature
   !! @param opacity opacity
   !! @param rho Density
   !! @param Cp Heat capacity at constant pressure
   !! @param gradL_composition_term dlnMu/dlnP where Mu is the mean molecular weight.
   !! @param iso The index of the species that drives thermohaline mixing.
   !! @param XH1 Mass fraction of H1.
   !! @param thermohaline_coeff Free parameter multiplying the thermohaline diffusivity.
   !! @param D_thrm Output, diffusivity.
   !! @param ierr Output, error index.
   subroutine set_thermohaline(thermohaline_option, Lambda, grada, gradr, T, opacity, rho, Cp, gradL_composition_term, &
                              iso, XH1, thermohaline_coeff, &
                              D, gradT, Y_face, conv_vel, mixing_type, ierr)
      use thermohaline
      character(len=*), intent(in) :: thermohaline_option
      type(auto_diff_real_star_order1), intent(in) :: Lambda, grada, gradr, T, opacity, rho, Cp
      real(dp), intent(in) :: gradL_composition_term, XH1, thermohaline_coeff
      integer, intent(in) :: iso

      type(auto_diff_real_star_order1), intent(out) :: gradT, Y_face, conv_vel, D
      integer, intent(out) :: mixing_type, ierr

      real(dp) :: D_thrm

      call get_D_thermohaline(&
         thermohaline_option, grada%val, gradr%val, T%val, opacity%val, rho%val, &
         Cp%val, gradL_composition_term, &
         iso, XH1, thermohaline_coeff, D_thrm, ierr)

      D = D_thrm
      gradT = gradr
      Y_face = gradT - grada
      conv_vel = 3d0*D/Lambda
      mixing_type = thermohaline_mixing
   end subroutine set_thermohaline

   !> Computes the outputs of time-dependent convection theory following the model specified in
   !! Radek Smolec's thesis [https://users.camk.edu.pl/smolec/phd_smolec.pdf], which in turn
   !! follows the model of Kuhfuss 1986.
   !!
   !! Internally this solves the equation L = L_conv + L_rad.
   !!
   !! @param conv_vel_start The convection speed at the start of the step.
   !! @param mixing_length_alpha The mixing length parameter.
   !! @param TDC_alpha_D TDC turbulent damping parameter
   !! @param TDC_alpha_R TDC radiative damping parameter
   !! @param TDC_alpha_Pt TDC coefficient on P_turb*dV/dt. Physically should probably be 1.
   !! @param The time-step (s).
   !! @param cgrav gravitational constant (erg*cm/g^2).
   !! @param m Mass inside the face (g).
   !! @param report Write debug output if true, not if false.
   !! @param mixing_type Set to semiconvective if convection operates (output).
   !! @param scale The scale for computing residuals to the luminosity equation (erg/s).
   !! @param chiT dlnP/dlnT|rho
   !! @param chiRho dlnP/dlnRho|T
   !! @param gradr Radiative temperature gradient.
   !! @param r radial coordinate of the face (cm).
   !! @param P pressure (erg/cm^3).
   !! @param T temperature (K).
   !! @param rho density (g/cm^3).
   !! @param dV The change in specific volume of the face (cm^3/g) since the start of the step.
   !! @param Cp Specific heat at constant pressure (erg/g/K).
   !! @param opacity opacity (cm^2/g).
   !! @param scale_height The pressure scale-height (cm).
   !! @param gradL The Ledoux temperature gradient dlnT/dlnP
   !! @param grada The adiabatic temperature gradient dlnT/dlnP|s
   !! @param conv_vel The convection speed (cm/s).
   !! @param D The chemical diffusion coefficient (cm^2/s).
   !! @param Y_face The superadiabaticity (dlnT/dlnP - grada, output).
   !! @param gradT The temperature gradient dlnT/dlnP (output).
   !! @param tdc_num_iters Number of iterations taken in the TDC solver.
   !! @param ierr Tracks errors (output).
   !! @param Y_face_guess Candidate superadiabaticity for the local solve. Non-positive values disable seeding.
   !! @param Y_structure Superadiabaticity required by the stellar temperature equation, if available.
   !! @param have_structure_constraint False disables structural root selection. Defaults to present(Y_structure).
   !! @param use_time_averaged_convective_flux Use the mean turbulent speed in the luminosity equation.
   !! @param mlt_vc_eff Convective velocity for heat transport (cm/s), zero when TDC_alpha_C is zero.
   !! @param luminosity Face inputs for a finite change in luminosity at fixed TDC coefficients.
   subroutine set_TDC( &
            conv_vel_start, mixing_length_alpha, Lambda, TDC_alpha_D, TDC_alpha_R, TDC_alpha_Pt, dt, cgrav, m, report, &
            mixing_type, scale, chiT, chiRho, gradr, r, P, T, rho, dV, Cp, opacity, &
            scale_height, gradL, grada, conv_vel, D, Y_face, gradT, tdc_num_iters, &
            max_conv_vel, Eq_div_w, grav, include_mlt_corr_to_TDC, TDC_alpha_C, &
            TDC_alpha_S, use_TDC_enthalpy_flux_limiter, energy, Y_face_guess, ierr, Y_structure, have_structure_constraint, &
            use_time_averaged_convective_flux, mlt_vc_eff, luminosity)
      use tdc
      use tdc_support
      real(dp), intent(in) :: conv_vel_start, TDC_alpha_D, TDC_alpha_R, TDC_alpha_Pt
      real(dp), intent(in) :: dt, cgrav, m, scale, max_conv_vel, TDC_alpha_C, TDC_alpha_S
      type(auto_diff_real_star_order1), intent(in) :: &
         mixing_length_alpha, Lambda, chiT, chiRho, gradr, r, P, T, rho, dV, Cp, opacity, &
         scale_height, gradL, grada, Eq_div_w, grav, energy
      logical, intent(in) :: report, include_mlt_corr_to_TDC, use_TDC_enthalpy_flux_limiter
      real(dp), intent(in) :: Y_face_guess
      real(dp), intent(in), optional :: Y_structure
      logical, intent(in), optional :: have_structure_constraint, use_time_averaged_convective_flux
      type(auto_diff_real_star_order1), intent(out), optional :: mlt_vc_eff
      type(TDC_luminosity), intent(out), optional :: luminosity
      type(auto_diff_real_star_order1),intent(out) :: conv_vel, Y_face, gradT, D
      integer, intent(out) :: tdc_num_iters, mixing_type, ierr
      type(tdc_info) :: info
      type(auto_diff_real_star_order1) :: L, L0, Gamma, Q, A, Bcubed, vc_eff
      real(dp), parameter :: alpha_c = (1d0/2d0)*sqrt_2_div_3
      real(dp), parameter :: lower_bound_Z = -1d2
      real(dp), parameter :: upper_bound_Z = 1d2
      real(dp), parameter :: eps = 1d-2 ! Threshold in logY for separating multiple solutions.
      type(auto_diff_real_tdc) :: Zub, Zlb
      include 'formats'

      !grav = cgrav * m / pow2(r)
      L = 64d0 * pi * boltz_sigma * pow4(T) * grav * pow2(r) * gradr / (3d0 * P * opacity)
      if (include_mlt_corr_to_TDC) then
         call calc_MLT_Gamma('Cox', mixing_length_alpha, 0d0, 0d0, chiT, chiRho, Cp, grav, Lambda, &
                             rho, P, T, opacity, gradr, gradL, Gamma, Q, A, Bcubed)
      else
         Gamma = 0d0
      end if

      ! Pack TDC info
      info%report = report
      info%include_mlt_corr_to_TDC = include_mlt_corr_to_TDC
      info%use_TDC_enthalpy_flux_limiter = use_TDC_enthalpy_flux_limiter
      info%mixing_length_alpha = mixing_length_alpha
      info%Lambda = Lambda
      info%TDC_alpha_D = TDC_alpha_D
      info%TDC_alpha_R = TDC_alpha_R
      info%TDC_alpha_Pt = TDC_alpha_Pt
      info%dt = dt
      info%L = L
      info%gradL = gradL
      info%grada = grada
      info%c0 = TDC_alpha_C * mixing_length_alpha * alpha_c * rho * T * Cp * 4d0 * pi * pow2(r)
      L0 = (16d0*pi*crad*clight/3d0)*cgrav*m*pow4(T)/(P*opacity)  ! assumes QHSE for dP/dm
      info%L0 = L0
      info%A0 = conv_vel_start/sqrt_2_div_3
      info%h = energy + P/rho ! actual enthalpy
      info%T = T
      info%rho = rho
      info%dV = dV
      info%Cp = Cp
      info%kap = opacity
      info%Hp = scale_height
      info%Gamma = Gamma
      info%Eq_div_w = Eq_div_w
      info%TDC_alpha_C = TDC_alpha_C
      info%TDC_alpha_S = TDC_alpha_S
      if (present(use_time_averaged_convective_flux)) then
         info%use_time_averaged_convective_flux = use_time_averaged_convective_flux
         if (use_time_averaged_convective_flux .and. max_conv_vel < huge(1d0)*sqrt_2_div_3) &
            info%max_flux_amplitude = max_conv_vel/sqrt_2_div_3
      end if

      ! Get solution
      Zub = upper_bound_Z
      Zlb = lower_bound_Z
      call get_TDC_solution(info, scale, Zlb, Zub, conv_vel, Y_face, tdc_num_iters, Y_face_guess, &
         ierr, Y_structure, have_structure_constraint, vc_eff)
      if (ierr /= 0) return

      ! Cap conv_vel at max_conv_vel_div_csound*cs
      if (info%use_time_averaged_convective_flux) then
         ! The mean speed was limited in the luminosity equation.
         if (conv_vel%val > max_conv_vel) conv_vel = max_conv_vel
         if (vc_eff%val > max_conv_vel) vc_eff = max_conv_vel
      else if (conv_vel%val > max_conv_vel) then
         conv_vel = max_conv_vel
         vc_eff = conv_vel
         ! if max_conv_vel = csound,
         ! L = L0 * (gradL + Y) + c0 * Af * Y_env
         ! L = L0 * (gradL + Y) + c0 * sqrt_2_div_3 * csound * (Gamma / (1 + Gamma)) * Y
         ! L - L0 * gradL = Y * (L0 + c0 * sqrt_2_div_3 * csound * (Gamma / (1 + Gamma)))
         if (include_mlt_corr_to_TDC) then
            Y_face = (info%L - info%L0 * info%gradL) / &
               (info%L0 + info%c0 * sqrt_2_div_3 * max_conv_vel * (info%Gamma / (1d0 + info%Gamma)))
         else
            Y_face = (info%L - info%L0 * info%gradL) / &
               (info%L0 + info%c0 * sqrt_2_div_3 * max_conv_vel)
         end if
      end if

      ! Unpack output
      if (info%c0 == 0d0) vc_eff = 0d0
      if (vc_eff == 0d0) then
         ! Avoid cancellation when a stabilizing composition gradient makes
         ! Y_face and gradL large compared with the radiative gradient.
         gradT = L/L0
         Y_face = gradT - gradL
      else
         gradT = Y_face + gradL
      end if
      if (present(mlt_vc_eff)) mlt_vc_eff = vc_eff
      if (present(luminosity)) then
         luminosity%info = info
         luminosity%Y = Y_face%val
         luminosity%gradT = gradT%val
         luminosity%valid = info%c0%val /= 0d0
         ! For the instantaneous flux the velocity cap replaces the solution of Q = 0.
         if (.not. info%use_time_averaged_convective_flux) then
            if (conv_vel%val >= max_conv_vel) luminosity%valid = .false.
            if (max_conv_vel < huge(1d0)*sqrt_2_div_3) &
               luminosity%info%max_flux_amplitude = max_conv_vel/sqrt_2_div_3
         end if
      end if
      D = conv_vel*Lambda/3d0     ! diffusion coefficient [cm^2/sec]
      if (conv_vel > 0d0) then
         mixing_type = convective_mixing
      else
         mixing_type = no_mixing
      end if
   end subroutine set_TDC

   ! Apply the Newton correction in Y, then evaluate the luminosity on the
   ! same curve F(Y) = L - Q(Y). The tangent alone can greatly overestimate
   ! the inward luminosity when the correction takes a face through extinction.
   ! The two neighboring temperatures respond to the change in luminosity.
   ! Return the slope at the trial gradient for that thermal correction.
   ! The stellar Newton step includes the tangent, so return only the
   ! departure from it.
   real(dp) function TDC_luminosity_correction(face, dY_N, dL_dY_trial) result(dL)
      use tdc_support, only: tdc_coefficients, eval_xis
      use tdc_search, only: compute_Q_with_coeffs
      type(TDC_luminosity), intent(in) :: face
      real(dp), intent(in) :: dY_N
      real(dp), intent(out) :: dL_dY_trial
      type(tdc_coefficients) :: coeffs
      type(auto_diff_real_1var_order1) :: Y, Q, Af, A_flux, Y_trial, Q_trial, A_trial
      real(dp) :: dL_dY

      dL = 0d0
      dL_dY_trial = 0d0
      if (.not. face%valid) return
      associate (info => face%info)
         ! A radiative Cox solution provides no efficiency for growth.
         if (face%Y > 0d0 .and. info%include_mlt_corr_to_TDC .and. info%Gamma%val <= 0d0) return

         ! Extrapolating from braking to growth can greatly overestimate the
         ! change in convective luminosity. Keep the stellar Newton step here.
         Y_trial%val = face%Y + dY_N
         if (is_bad(Y_trial%val)) return
         if (face%Y <= 0d0 .and. Y_trial%val > 0d0) return

         call eval_xis(info, coeffs)
         Y%val = face%Y
         Y%d1val1 = 1d0
         call compute_Q_with_coeffs(info, coeffs, Y, Q, Af, A_flux)
         dL_dY = -Q%d1val1
         ! At instantaneous extinction set_TDC uses the radiative gradient.
         if (.not. info%use_time_averaged_convective_flux .and. A_flux%val == 0d0) dL_dY = info%L0%val
         ! A fixed reduction divides gradr - gradL by this factor. Convert
         ! both slopes and the luminosity difference back to stellar units.
         dL_dY = face%superad_reduction_factor*dL_dY
         if (is_bad(dL_dY) .or. dL_dY <= 0d0) return

         if (Y_trial%val == face%Y) then
            dL_dY_trial = dL_dY
            return
         end if
         Y_trial%d1val1 = 1d0
         call compute_Q_with_coeffs(info, coeffs, Y_trial, Q_trial, Af, A_trial)
         if (A_trial%val > info%max_flux_amplitude) return
         if (.not. info%use_time_averaged_convective_flux .and. A_trial%val == 0d0) Q_trial%d1val1 = -info%L0%val
         if (is_bad(Q_trial%val) .or. is_bad(Q_trial%d1val1)) return
         if (Q_trial%d1val1 >= 0d0) return
         dL_dY_trial = -face%superad_reduction_factor*Q_trial%d1val1
         ! Radiation alone gives a linear relation. Otherwise subtract both
         ! residuals so that a finite root tolerance cannot shift L at zero dY.
         if (A_flux%val == 0d0 .and. A_trial%val == 0d0) return
         dL = face%superad_reduction_factor*(Q%val - Q_trial%val)
         dL = dL - dL_dY*dY_N
      end associate
   end function TDC_luminosity_correction

   !> Returns the luminosity residual and convective velocity equation for the
   !! static TDC linearization. Here A = conv_vel/sqrt(2/3).
   subroutine set_TDC_LNA( &
            mixing_length_alpha, Lambda, TDC_alpha_D, TDC_alpha_R, TDC_alpha_Pt, &
            cgrav, m, chiT, chiRho, L_total, gradT_actual, r, P, T, rho, Cp, opacity, &
            scale_height, gradL, grada, A, Eq_div_w, grav, include_mlt_corr_to_TDC, &
            TDC_alpha_C, TDC_alpha_S, use_TDC_enthalpy_flux_limiter, energy, &
            luminosity_resid, velocity_rhs, velocity_inertia, L_rad, L_conv, ierr)
      real(dp), intent(in) :: TDC_alpha_D, TDC_alpha_R, TDC_alpha_Pt
      real(dp), intent(in) :: cgrav, m, TDC_alpha_C, TDC_alpha_S
      type(auto_diff_real_star_order1), intent(in) :: &
         mixing_length_alpha, Lambda, chiT, chiRho, L_total, gradT_actual, r, P, T, rho, Cp, opacity, &
         scale_height, gradL, grada, A, Eq_div_w, grav, energy
      logical, intent(in) :: include_mlt_corr_to_TDC, use_TDC_enthalpy_flux_limiter
      type(auto_diff_real_star_order1), intent(out) :: &
         luminosity_resid, velocity_rhs, velocity_inertia, L_rad, L_conv
      integer, intent(out) :: ierr
      real(dp), parameter :: alpha_c = 0.5d0*sqrt_2_div_3
      real(dp), parameter :: x_ALFAS = 0.5d0*sqrt_2_div_3
      real(dp), parameter :: x_CEDE = (8d0/3d0)*sqrt_2_div_3
      real(dp), parameter :: x_ALFAP = 2d0/3d0
      real(dp), parameter :: x_GAMMAR = 2d0*sqrt(3d0)
      type(auto_diff_real_star_order1) :: L0, Gamma, Q, A_mlt, Bcubed, &
         gradr, Y, Y_env, h, scale, X, FL, &
         S0, D0, gammar_div_alfa, DR0, xi0, xi1, xi2

      ierr = 0
      luminosity_resid = 0d0
      velocity_rhs = 0d0
      velocity_inertia = 0d0
      L_rad = 0d0
      L_conv = 0d0

      L0 = (16d0*pi*crad*clight/3d0)*cgrav*m*pow4(T)/(P*opacity)
      if (mixing_length_alpha <= 0d0 .or. Lambda <= 0d0) then
         L_rad = L0*gradT_actual
         L_conv = 0d0
         luminosity_resid = L_rad - L_total
         return
      end if

      Y = gradT_actual - gradL
      if (Y > 0d0 .and. include_mlt_corr_to_TDC) then
         gradr = L_total/L0
         call calc_MLT_Gamma('Cox', mixing_length_alpha, 0d0, 0d0, chiT, chiRho, Cp, grav, Lambda, &
                             rho, P, T, opacity, gradr, gradL, Gamma, Q, A_mlt, Bcubed)
         Y_env = Y*Gamma/(1d0 + Gamma)
      else
         Y_env = Y
      end if

      if (Y_env > 0d0 .and. use_TDC_enthalpy_flux_limiter) then
         h = energy + P/rho
         X = Cp*T/h*mixing_length_alpha*TDC_alpha_S*x_ALFAS*Y_env/sqrt_2_div_3
         FL = TDC_LNA_flux_limiter_function(X)
         if (abs(X%val) >= 0.95d0) then
            scale = FL/X
         else
            scale = 1d0
         end if
      else
         scale = 1d0
      end if

      S0 = TDC_alpha_S*x_ALFAS*mixing_length_alpha*Cp*T/scale_height*grada
      if (use_TDC_enthalpy_flux_limiter) then
         S0 = S0*(scale*Y_env) + Eq_div_w
      else
         S0 = S0*Y_env + Eq_div_w
      end if

      D0 = TDC_alpha_D*x_CEDE/Lambda
      gammar_div_alfa = TDC_alpha_R*x_GAMMAR/Lambda
      DR0 = 4d0*boltz_sigma*pow2(gammar_div_alfa)*pow3(T)/(pow2(rho)*Cp*opacity)

      xi0 = S0
      xi1 = -DR0
      xi2 = -D0

      L_rad = L0*gradT_actual
      L_conv = TDC_alpha_C*mixing_length_alpha*alpha_c*rho*T*Cp*4d0*pi*pow2(r)*A*Y_env
      luminosity_resid = L_rad + L_conv - L_total
      velocity_rhs = xi0 + A*xi1 + pow2(A)*xi2
      velocity_inertia = 2d0*A
      if (TDC_alpha_Pt /= 0d0) &
         velocity_inertia = velocity_inertia + &
            A%val*TDC_alpha_Pt*x_ALFAP*rho%val/rho
   end subroutine set_TDC_LNA


   type(auto_diff_real_star_order1) function TDC_LNA_flux_limiter_function(X) result(FL)
      type(auto_diff_real_star_order1), intent(in) :: X
      real(dp), parameter :: X0 = 0.95d0
      real(dp), parameter :: X1 = 1d0
      type(auto_diff_real_star_order1) :: s, p

      if (X%val < X0) then
         FL = X
      else if (X%val >= X1) then
         FL = 1d0
      else
         s = (X - X0)/(X1 - X0)
         p = pow3(s)*(10d0 + s*(-15d0 + 6d0*s))
         FL = X + (1d0 - X)*p
      end if
   end function TDC_LNA_flux_limiter_function


   !> Calculates the outputs of semiconvective mixing theory.
   !!
   !! @param L Luminosity across a face (erg/s).
   !! @param Lambda The mixing length (cm).
   !! @param m Mass inside the face (g).
   !! @param T temperature (K).
   !! @param P pressure (erg/cm^3).
   !! @param Pr radiation pressure (erg/cm^3).
   !! @param beta ratio of gas pressure to radiation pressure.
   !! @param opacity opacity (cm^2/g).
   !! @param rho density (g/cm^3).
   !! @param alpha_semiconvection The semiconvective alpha parameter.
   !! @param semiconvection_option A string specifying which semiconvection theory to use.
   !!                              Currently supported are 'Langer_85 mixing; gradT = gradr' and 'Langer_85'.
   !! @param cgrav gravitational constant (erg*cm/g^2).
   !! @param Cp Specific heat at constant pressure (erg/g/K).
   !! @param gradr The radiative temperature gradient dlnT/dlnP_{rad}
   !! @param grada The adiabatic temperature gradient dlnT/dlnP|s
   !! @param gradL The Ledoux temperature gradient dlnT/dlnP
   !! @param gradL_composition_term The contribution of composition gradients to the Ledoux temperature gradient.
   !! @param gradT The temperature gradient dlnT/dlnP (output).
   !! @param Y_face The superadiabaticity (dlnT/dlnP - grada, output).
   !! @param conv_vel The convection speed (cm/s).
   !! @param D The chemical diffusion coefficient (cm^2/s).
   !! @param mixing_type Set to semiconvective if convection operates (output).
   !! @param ierr Tracks errors (output).
   subroutine set_semiconvection(L, Lambda, m, T, P, Pr, beta, opacity, rho, alpha_semiconvection, &
                                 semiconvection_option, cgrav, Cp, gradr, grada, gradL, &
                                 gradL_composition_term, &
                                 gradT, Y_face, conv_vel, D, mixing_type, ierr)
      use semiconvection
      type(auto_diff_real_star_order1), intent(in) :: L, Lambda, T, P, Pr, beta, opacity, rho
      type(auto_diff_real_star_order1), intent(in) :: Cp, gradr, grada, gradL
      character(len=*), intent(in) :: semiconvection_option
      real(dp), intent(in) :: alpha_semiconvection, cgrav, gradL_composition_term, m
      type(auto_diff_real_star_order1), intent(out) :: gradT, Y_face, conv_vel, D
      integer, intent(out) :: mixing_type, ierr

      call calc_semiconvection(L, Lambda, m, T, P, Pr, beta, opacity, rho, alpha_semiconvection, &
                                 semiconvection_option, cgrav, Cp, gradr, grada, gradL, &
                                 gradL_composition_term, &
                                 gradT, Y_face, conv_vel, D, mixing_type, ierr)
   end subroutine set_semiconvection

   ! The MLT cubic and zeta = Gamma^3/B^3 give A^2 Y = Gamma*(1 + Gamma).
   ! At fixed face coefficients, L_conv = L0*a0*Gamma^3/A^2 for Y > 0.
   real(dp) function MLT_luminosity_correction(face, dY_N, dL_dY_trial) result(dL)
      use math_lib, only: pow2
      type(MLT_luminosity), intent(in) :: face
      real(dp), intent(in) :: dY_N
      real(dp), intent(out) :: dL_dY_trial
      real(dp) :: Y_trial, A2, x, Gamma, Gamma_trial, dGamma, dY

      dL = 0d0
      dL_dY_trial = 0d0
      if (.not. face%valid) return
      Y_trial = face%Y + dY_N
      if (is_bad(Y_trial)) return
      ! The radiative tangent can greatly overestimate Y at the onset of
      ! convection. Use it for the thermal response only if Y stays nonpositive.
      if (face%Y <= 0d0) then
         if (Y_trial <= 0d0) dL_dY_trial = face%L0
         return
      end if

      ! Use the positive root without subtracting nearly equal numbers.
      A2 = pow2(face%A)
      x = A2*face%Y
      Gamma = x/(0.5d0 + sqrt(0.25d0 + x))
      x = A2*max(0d0,Y_trial)
      Gamma_trial = x/(0.5d0 + sqrt(0.25d0 + x))
      dL_dY_trial = face%L0*(1d0 + 3d0*face%a0*pow2(Gamma_trial)/(1d0 + 2d0*Gamma_trial))

      ! Factor out the tangent already included in the Newton step.
      ! Gamma vanishes at Y = 0 even if the trial lies farther into the radiative region.
      dY = dY_N
      if (Y_trial <= 0d0) dY = -face%Y
      dGamma = A2*dY/(1d0 + Gamma + Gamma_trial)
      dL = face%L0*face%a0*(pow2(dGamma/face%A)*(Gamma_trial + Gamma*(2d0 + Gamma)/(1d0 + 2d0*Gamma)) + &
         3d0*pow2(Gamma)*max(0d0,-Y_trial)/(1d0 + 2d0*Gamma))
      if (is_bad(dL) .or. is_bad(dL_dY_trial)) then
         dL = 0d0
         dL_dY_trial = 0d0
      end if
   end function MLT_luminosity_correction

   !> Calculates the outputs of convective mixing length theory.
   !!
   !! @param MLT_option A string specifying which MLT option to use. Currently supported are Cox, Henyey, ML1, ML2, Mihalas.
   !!                   Note that 'TDC' is also a valid input and will return the Cox result.
   !!                   This is for use when falling back from TDC -> MLT, as Cox is the most-similar prescription to TDC.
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
   !! @param grada The adiabatic temperature gradient dlnT/dlnP|s
   !! @param gradL The Ledoux temperature gradient dlnT/dlnP
   !! @param Gamma The convective efficiency parameter (output).
   !! @param gradT The temperature gradient dlnT/dlnP (output).
   !! @param Y_face The superadiabaticity (dlnT/dlnP - grada, output).
   !! @param conv_vel The convection speed (cm/s).
   !! @param D The chemical diffusion coefficient (cm^2/s).
   !! @param mixing_type Set to convective if convection operates (output).
   !! @param ierr Tracks errors (output).
   !! @param luminosity Optional local relation for the stellar Newton correction.
   subroutine set_MLT(MLT_option, mixing_length_alpha, Henyey_MLT_nu_param, Henyey_MLT_y_param, &
                     chiT, chiRho, Cp, grav, Lambda, rho, P, T, opacity, &
                     gradr, grada, gradL, &
                     Gamma, gradT, Y_face, conv_vel, D, mixing_type, max_conv_vel, ierr, luminosity)
      type(auto_diff_real_star_order1), intent(in) :: &
         mixing_length_alpha, chiT, chiRho, Cp, grav, Lambda, rho, P, T, opacity, gradr, grada, gradL
      character(len=*), intent(in) :: MLT_option
      real(dp), intent(in) :: Henyey_MLT_nu_param, Henyey_MLT_y_param, max_conv_vel

      type(auto_diff_real_star_order1), intent(out) :: Gamma, gradT, Y_face, conv_vel, D
      integer, intent(out) :: mixing_type, ierr

      type(MLT_luminosity), intent(out), optional :: luminosity
      type(auto_diff_real_star_order1) :: Q, A, Bcubed, Zeta

      ierr = 0
      mixing_type = no_mixing
      call calc_MLT_Gamma(MLT_option, mixing_length_alpha, Henyey_MLT_nu_param, Henyey_MLT_y_param, &
                          chiT, chiRho, Cp, grav, Lambda, rho, P, T, opacity, gradr, gradL, Gamma, Q, A, Bcubed, luminosity)

      if (Gamma <= 0d0) then
         conv_vel = 0d0
         D = 0d0
         gradT = gradr
         Y_face = gradT - gradL
         if (present(luminosity)) then
            luminosity%Y = Y_face%val
            luminosity%gradT = gradT%val
            luminosity%valid = gradr <= gradL
         end if
         return
      end if

      ! average convection velocity   C&G 14.86b
      conv_vel = mixing_length_alpha*sqrt(Q*P/(8d0*rho))*Gamma / A

      ! convective velocity limiter
      if (conv_vel%val > max_conv_vel) conv_vel%val = max_conv_vel

      D = conv_vel*Lambda/3d0     ! diffusion coefficient [cm^2/sec]

      !Zeta = pow3(Gamma)/Bcubed  ! C&G 14.80
      Zeta = exp(3d0*log(Gamma) - log(Bcubed))  ! write it this way to avoid overflow problems

      ! Zeta must be >= 0 and <= 1.
      ! By construction (above) it cannot be less than zero,
      ! so we just check that it is a valid number and is not greater
      ! than one.
      if (is_bad(Zeta%val)) then
         ierr = -1
         return
      end if
      if (Zeta > 1d0) then
         Zeta = 1d0
      end if

      gradT = (1d0 - Zeta)*gradr + Zeta*gradL  ! C&G 14.79
      Y_face = gradT - gradL

      if (present(luminosity)) then
         luminosity%Y = Y_face%val
         luminosity%gradT = gradT%val
         luminosity%valid = luminosity%valid .and. Zeta < 1d0 .and. Y_face > 0d0
      end if
      if (Y_face > 0d0) then
         mixing_type = convective_mixing
      end if

   end subroutine set_MLT

end module turb
