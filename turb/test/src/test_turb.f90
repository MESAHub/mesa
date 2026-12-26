program test_turb

   use math_lib
   use auto_diff
   use const_def, only: dp, pi, rsun, lsun, msun, kerg, mp, boltz_sigma, standard_cgrav, sqrt_2_div_3
   use turb
   use const_def, only: crad, clight, no_mixing
   use utils_lib, only: mesa_error

   implicit none

   call check_efficient_MLT_scaling()
   call check_TDC()
   call check_TDC_zero_start()
   call check_TDC_degenerate()
   call check_TDC_radiative_root()
   call check_TDC_structure_guard()
   call check_TDC_far_active_branch()
   call compare_TDC_and_Cox_MLT()

contains

   subroutine header(text)
      character(len=*), intent(in) :: text

      write (*, '(a)') ' ----------------------------------------------------------------'
      write (*, '(a)') ' '
      write (*, '(a)') ' '//text
      write (*, '(a)') ' '
      write (*, '(a)') ' ----------------------------------------------------------------'

   end subroutine header

   subroutine check_efficient_MLT_scaling()
      type(auto_diff_real_star_order1) :: &
         mixing_length_alpha, chiT, chiRho, Cp, grav, Lambda, rho, P, T, opacity, gradr, grada, gradL
      character(len=3) :: MLT_option
      real(dp) :: Henyey_MLT_nu_param, Henyey_MLT_y_param, max_conv_vel
      type(auto_diff_real_star_order1) :: Gamma, gradT, Y_face, conv_vel, conv_vel2, D, r, L
      integer :: mixing_type, ierr

      include 'formats'

      call header('Test MLT')

      MLT_option = 'Cox'
      mixing_length_alpha = 1d0
      Henyey_MLT_nu_param = 0d0
      Henyey_MLT_y_param = 0d0
      chiT = 1d0
      chiRho = 1d0

      T = 1d5
      rho = 1d-5
      grav = 1d4
      r = Rsun
      Cp = 2.5d0*kerg/mp
      P = rho*T*kerg/mp
      Lambda = P/(rho*grav)
      opacity = 1d0
      grada = 0.4d0
      gradL = grada

      L = 1d5*Lsun
      gradr = 3d0*P*opacity*L/(64*pi*boltz_sigma*pow4(T)*grav*pow2(r))

      max_conv_vel = 1d99

      call set_MLT(MLT_option, mixing_length_alpha, Henyey_MLT_nu_param, Henyey_MLT_y_param, &
                   chiT, chiRho, Cp, grav, Lambda, rho, P, T, opacity, &
                   gradr, grada, gradL, &
                   Gamma, gradT, Y_face, conv_vel, D, mixing_type, max_conv_vel, ierr)

      write (*, 1) 'vc at 1d5 Lsun', conv_vel%val

      L = 1d8*Lsun
      gradr = 3d0*P*opacity*L/(64*pi*boltz_sigma*pow4(T)*grav*pow2(r))

      call set_MLT(MLT_option, mixing_length_alpha, Henyey_MLT_nu_param, Henyey_MLT_y_param, &
                   chiT, chiRho, Cp, grav, Lambda, rho, P, T, opacity, &
                   gradr, grada, gradL, &
                   Gamma, gradT, Y_face, conv_vel2, D, mixing_type, max_conv_vel, ierr)

      write (*, 1) 'vc at 1d8 Lsun', conv_vel2%val

      write (*, 1) 'Ratio:', conv_vel2%val/conv_vel%val
      write (*, '(a)') 'Expected ~10 because in the efficient limit vc ~ L^{1/3}'
   end subroutine check_efficient_MLT_scaling

   subroutine compare_TDC_and_Cox_MLT()
      real(dp) :: conv_vel_start, &
         TDC_alpha_D, TDC_alpha_R, TDC_alpha_Pt, dt, cgrav, m, scale, L_start, TDC_alpha_C, TDC_alpha_S
      type(auto_diff_real_star_order1) :: &
         mixing_length_alpha, r, L, T, P, opacity, rho, dV, chiRho, chiT, Cp, gradr, grada, &
         scale_height, gradL, grav, Lambda
      type(auto_diff_real_star_order1) :: gradT, Y_face, conv_vel, D, Gamma, Eq_div_w, energy
      real(dp) :: Henyey_MLT_nu_param, Henyey_MLT_y_param, max_conv_vel

      character(len=3) :: MLT_option
      integer :: mixing_type, ierr, tdc_num_iters
      logical :: report, include_mlt_corr_to_TDC, use_TDC_enthalpy_flux_limiter

      include 'formats'

      call header('Compare TDC with MLT Cox')

      ! For limiting the conv_vel coming out of mlt/TDC with Csound.
      max_conv_vel = 1d99 ! we don't limit the conv_vel for testing.

      ! General
      mixing_length_alpha = 2.0d0
      chiT = 1d0
      chiRho = 1d0
      T = 1d5
      rho = 1d-5
      r = Rsun
      m = Msun
      cgrav = standard_cgrav
      grav = m*cgrav/pow2(r)
      Cp = 2.5d0*kerg/mp
      P = rho*T*kerg/mp
      scale_height = P/(rho*grav)
      Lambda = mixing_length_alpha*scale_height
      opacity = 1d0
      grada = 0.4d0
      gradL = grada

      L = 70*Lsun
      gradr = 3d0*P*opacity*L/(64*pi*boltz_sigma*pow4(T)*grav*pow2(r))

      ! Adjust L down to get just slightly superadiabatic gradR)
      L = L*(1d0 + 1d-5)*(grada/gradr)
      gradr = 3d0*P*opacity*L/(64*pi*boltz_sigma*pow4(T)*grav*pow2(r))

      ! TDC
      TDC_alpha_D = 1.0d0
      TDC_alpha_R = 0.0d0
      TDC_alpha_Pt = 0.0d0
      TDC_alpha_C = 1.0d0
      TDC_alpha_S = 1.0d0
      dV = 0d0
      energy = 0d0
      conv_vel_start = 0d0  !1d10
      scale = L%val*1d-3
      report = .false.
      dt = 1d40 ! Long time-step so we get into equilibrium
      Eq_div_w = 0d0 ! TDC_alpha_M is implicit in this term
      include_mlt_corr_to_TDC = .true.
      use_TDC_enthalpy_flux_limiter = .false.

      ! MLT
      MLT_option = 'Cox'
      Henyey_MLT_nu_param = 0d0
      Henyey_MLT_y_param = 0d0

      write (*, 1) 'gradR - gradA', gradr%val - grada%val

      call set_TDC( &
         conv_vel_start, mixing_length_alpha, Lambda, TDC_alpha_D, TDC_alpha_R, TDC_alpha_Pt, dt, cgrav, m, report, &
         mixing_type, scale, chiT, chiRho, gradr, r, P, T, rho, dV, Cp, opacity, &
         scale_height, gradL, grada, conv_vel, D, Y_face, gradT, tdc_num_iters, max_conv_vel, &
         Eq_div_w, grav, include_mlt_corr_to_TDC, TDC_alpha_C, TDC_alpha_S, use_TDC_enthalpy_flux_limiter, &
         energy, 0d0, ierr)


      write (*, 1) 'TDC: Y, conv_vel_start, conv_vel, dt   ', Y_face%val, conv_vel_start, conv_vel%val, dt

      call set_MLT(MLT_option, mixing_length_alpha, Henyey_MLT_nu_param, Henyey_MLT_y_param, &
                   chiT, chiRho, Cp, grav, Lambda, rho, P, T, opacity, &
                   gradr, grada, gradL, &
                   Gamma, gradT, Y_face, conv_vel, D, mixing_type, max_conv_vel, ierr)

      write (*, 1) 'MLT: Y, conv_vel_start, conv_vel, Gamma', Y_face%val, conv_vel_start, conv_vel%val, Gamma%val

   end subroutine compare_TDC_and_Cox_MLT

   subroutine check_TDC_radiative_root()
      ! Stable face at the helium-flash remesh failure (model 10011).
      ! Long steps admit both active and radiative roots. Short steps must
      ! retain the starting turbulent velocity rather than force radiation.
      type(auto_diff_real_star_order1) :: &
         mixing_length_alpha, Lambda, r, T, P, opacity, rho, dV, chiRho, chiT, Cp, gradr, grada, &
         scale_height, gradL, grav, gradT, Y_face, conv_vel, D, Eq_div_w, energy
      type(auto_diff_real_star_order1) :: mlt_vc_eff
      type(TDC_luminosity) :: face
      real(dp) :: cgrav, m, conv_vel_start, L0, c0, expected_Y, dt, drive, expected_vc_eff
      integer :: j, mixing_type, ierr, tdc_num_iters

      cgrav = standard_cgrav
      m = 8.8836249890374269d32
      r = 1.7294445833353324d9
      T = 3.2863823906154651d7
      P = 1.3538674774076137d19
      rho = 5.6379903213572588d3
      opacity = 8.3687119532310605d-1
      Cp = 1.2298073267445153d8
      scale_height = 1.2113487345139594d8
      mixing_length_alpha = 2d0
      Lambda = mixing_length_alpha*scale_height
      grav = cgrav*m/pow2(r)
      chiRho = 1d0
      chiT = 1d0
      grada = 3.9264489938751634d-1
      gradL = grada
      gradr = 3.3550225088181102d-1
      gradr%d1Array(1) = 1d0
      dV = 0d0
      Eq_div_w = 0d0
      energy = 0d0
      conv_vel_start = 8.5914510924155285d4
      L0 = (16d0*pi*crad*clight/3d0)*cgrav*m*pow4(T%val)/(P%val*opacity%val)
      c0 = 0.5d0*sqrt_2_div_3*mixing_length_alpha%val*rho%val*T%val*Cp%val*4d0*pi*pow2(r%val)
      expected_Y = L0*(gradr%val - gradL%val)/(L0 + c0*conv_vel_start/sqrt_2_div_3)

      do j = 1, 2
         dt = 1d-20
         if (j == 2) dt = 2477.8759383372562d0
         call set_TDC( &
            conv_vel_start, mixing_length_alpha, Lambda, 1d0, 0d0, 0d0, dt, cgrav, m, .false., &
            mixing_type, L0, chiT, chiRho, gradr, r, P, T, rho, dV, Cp, opacity, &
            scale_height, gradL, grada, conv_vel, D, Y_face, gradT, tdc_num_iters, 1d99, &
            Eq_div_w, grav, .false., 1d0, 1d0, .false., energy, 0d0, ierr, gradr%val - gradL%val, &
            mlt_vc_eff=mlt_vc_eff, luminosity=face)
         if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'TDC stable-face solve failed')
         if (.not. face%valid .or. face%info%use_time_averaged_convective_flux) &
            call mesa_error(__FILE__, __LINE__, 'Missing instantaneous TDC luminosity relation')
         if (mlt_vc_eff%val /= conv_vel%val .or. any(mlt_vc_eff%d1Array /= conv_vel%d1Array)) &
            call mesa_error(__FILE__, __LINE__, 'Instantaneous TDC velocity mismatch')
         if (j == 1) then
            if (abs(conv_vel%val/conv_vel_start - 1d0) > 1d-10 .or. &
                  abs(Y_face%val/expected_Y - 1d0) > 1d-7) &
               call mesa_error(__FILE__, __LINE__, 'TDC short step lost convective memory')
         else
            if (conv_vel%val /= 0d0 .or. D%val /= 0d0 .or. &
                  abs(gradT%val - gradr%val) > 1d-12 .or. &
                  abs(gradT%d1Array(1) - 1d0) > 1d-12) &
               call mesa_error(__FILE__, __LINE__, 'TDC did not select the valid radiative root')
         end if
      end do

      ! With constant braking, Y*mean(A) = -A0**2/(dt*drive) after extinction.
      ! The mean heat flux must survive the conversion to gradT at zero final speed.
      dt = 1d9
      drive = 0.5d0*sqrt_2_div_3*mixing_length_alpha%val*Cp%val*T%val*grada%val/scale_height%val
      expected_Y = gradr%val - gradL%val + (c0/L0)*pow2(conv_vel_start/sqrt_2_div_3)/(dt*drive)
      expected_vc_eff = -pow2(conv_vel_start)/(sqrt_2_div_3*dt*drive*expected_Y)
      call set_TDC( &
         conv_vel_start, mixing_length_alpha, Lambda, 0d0, 0d0, 0d0, dt, cgrav, m, .false., &
         mixing_type, L0, chiT, chiRho, gradr, r, P, T, rho, dV, Cp, opacity, &
         scale_height, gradL, grada, conv_vel, D, Y_face, gradT, tdc_num_iters, 1d99, &
         Eq_div_w, grav, .false., 1d0, 1d0, .false., energy, 0d0, ierr, &
         use_time_averaged_convective_flux=.true., mlt_vc_eff=mlt_vc_eff)
      if (ierr /= 0 .or. conv_vel%val /= 0d0 .or. D%val /= 0d0 .or. &
            abs(mlt_vc_eff%val/expected_vc_eff - 1d0) > 1d-6 .or. &
            abs(Y_face%val - expected_Y) > 1d-8 .or. mixing_type /= no_mixing .or. &
            abs(gradT%val - gradL%val - expected_Y) > 1d-8 .or. abs(gradT%d1Array(1) - 1d0) > 1d-6) &
         call mesa_error(__FILE__, __LINE__, 'TDC lost the convective flux at zero final speed')

      ! Turning off heat transport leaves the endpoint velocity and mixing active.
      call set_TDC( &
         conv_vel_start, mixing_length_alpha, Lambda, 0d0, 0d0, 0d0, 1d-20, cgrav, m, .false., &
         mixing_type, L0, chiT, chiRho, gradr, r, P, T, rho, dV, Cp, opacity, &
         scale_height, gradL, grada, conv_vel, D, Y_face, gradT, tdc_num_iters, 1d99, &
         Eq_div_w, grav, .false., 0d0, 1d0, .false., energy, 0d0, ierr, &
         use_time_averaged_convective_flux=.true., mlt_vc_eff=mlt_vc_eff)
      if (ierr /= 0 .or. conv_vel%val <= 0d0 .or. D%val <= 0d0 .or. mlt_vc_eff%val /= 0d0 .or. &
            any(mlt_vc_eff%d1Array /= 0d0) .or. abs(gradT%val - gradr%val) > 1d-12) &
         call mesa_error(__FILE__, __LINE__, 'Incorrect TDC velocity for TDC_alpha_C = 0')
   end subroutine check_TDC_radiative_root

   subroutine check_TDC_structure_guard()
      ! Recorded millisecond trial: active and radiative roots coexist, but
      ! only the active root matches the stellar temperature gradient.
      type(auto_diff_real_star_order1) :: mixing_length_alpha, Lambda, r, T, P, opacity, rho, dV, &
         chiRho, chiT, Cp, gradr, grada, scale_height, gradL, grav, gradT, Y_face, conv_vel, D, Eq_div_w, energy
      real(dp) :: cgrav, m, v_start, L0, c0, L, residual, Y_structure
      integer :: j, mixing_type, ierr, tdc_num_iters

      cgrav = standard_cgrav
      m = 8.883624989037365d32
      r = 1.726807947376931d9
      T = 3.284365522706588d7
      P = 1.3617767634326184d19
      rho = 5.658725701446729d3
      opacity = 8.320572356602799d-1
      Cp = 1.2315419542635994d8
      scale_height = 1.2102620447360665d8
      mixing_length_alpha = 2d0
      Lambda = mixing_length_alpha*scale_height
      grav = cgrav*m/pow2(r)
      chiRho = 1d0
      chiT = 1d0
      grada = 3.926951774730907d-1
      gradL = grada
      gradr = -4.1122551917529997d5
      dV = 0d0
      Eq_div_w = 0d0
      energy = 0d0
      v_start = 8.591451092415529d4
      Y_structure = 3.9256603764530656d-1 - gradL%val
      L0 = (16d0*pi*crad*clight/3d0)*cgrav*m*pow4(T%val)/(P%val*opacity%val)
      c0 = 0.5d0*sqrt_2_div_3*mixing_length_alpha%val*rho%val*T%val*Cp%val*4d0*pi*pow2(r%val)
      L = L0*gradr%val

      do j = 1, 2
         call set_TDC( &
            v_start, mixing_length_alpha, Lambda, 1d0, 0d0, 0d0, 1d-3, cgrav, m, .false., &
            mixing_type, abs(L), chiT, chiRho, gradr, r, P, T, rho, dV, Cp, opacity, &
            scale_height, gradL, grada, conv_vel, D, Y_face, gradT, tdc_num_iters, 1d99, &
            Eq_div_w, grav, .false., 1d0, 1d0, .false., energy, 0d0, ierr, Y_structure)
         if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'TDC structure guard solve failed')
         if (j == 1) then
            if (abs(conv_vel%val - 8.591390530398137d4) > 1d-4 .or. &
                  abs(Y_face%val + 1.291406056182205d-4) > 1d-10) &
               call mesa_error(__FILE__, __LINE__, 'TDC structure guard discarded a valid active root')
            residual = L - L0*(gradL%val + Y_face%val) - c0*conv_vel%val/sqrt_2_div_3*Y_face%val
            if (abs(residual)/abs(L) > 1d-8) &
               call mesa_error(__FILE__, __LINE__, 'TDC guarded active-root luminosity closure failed')
         else
            if (conv_vel%val /= 0d0 .or. abs(gradT%val/gradr%val - 1d0) > 1d-12) &
               call mesa_error(__FILE__, __LINE__, 'TDC structure guard failed to permit quenching')
         end if
         Y_structure = gradr%val - gradL%val
      end do
   end subroutine check_TDC_structure_guard

   subroutine check_TDC_far_active_branch()
      ! Late decay at the recorded equL failure in cell 1183. Construct the
      ! luminosity from the temperature gradient, which lies beyond the fold.
      type(auto_diff_real_star_order1) :: mixing_length_alpha, Lambda, r, T, P, opacity, rho, dV, &
         chiRho, chiT, Cp, gradr, grada, scale_height, gradL, grav, gradT, Y_face, conv_vel, D, Eq_div_w, energy
      real(dp) :: cgrav, m, v_start, dt, Y_structure, L0, c0, S0, D0, A0, J0, expected_Af, L, selection_Y
      integer :: j, mixing_type, ierr, tdc_num_iters

      cgrav = standard_cgrav
      m = 9.218977444390872d32
      r = 2.6113190958022785d9
      T = 3.545580611754425d7
      P = 4.7170213391744184d16
      rho = 1.1765569185679698d1
      opacity = 2.769445570492667d-1
      Cp = 4.6573048478812575d8
      scale_height = 4.443102293673566d8
      mixing_length_alpha = 2d0
      Lambda = mixing_length_alpha*scale_height
      grav = cgrav*m/pow2(r)
      chiRho = 1d0
      chiT = 1d0
      grada = 3.326410377083683d-1
      gradL = grada
      dV = 0d0
      Eq_div_w = 0d0
      energy = 0d0
      v_start = 4.5848688619071245d0
      dt = 1.0935d-6
      Y_structure = -3.947322779852037d-1 - gradL%val
      A0 = v_start/sqrt_2_div_3
      S0 = 0.5d0*sqrt_2_div_3*mixing_length_alpha%val*Cp%val*T%val/scale_height%val*grada%val
      D0 = (8d0/3d0)*sqrt_2_div_3/Lambda%val
      J0 = sqrt(-4d0*S0*Y_structure*D0)
      expected_Af = -J0*tan(J0*dt/4d0 - atan(2d0*A0*D0/J0))/(2d0*D0)
      L0 = (16d0*pi*crad*clight/3d0)*cgrav*m*pow4(T%val)/(P%val*opacity%val)
      c0 = 0.5d0*sqrt_2_div_3*mixing_length_alpha%val*rho%val*T%val*Cp%val*4d0*pi*pow2(r%val)
      L = L0*(gradL%val + Y_structure) + c0*expected_Af*Y_structure
      gradr = L/L0
      gradr%d1Array(1) = 1d0

      do j = 1, 3
         selection_Y = Y_structure
         if (j == 2) selection_Y = 0d0 ! No structural preference: retain the original closest root.
         ! An unavailable constraint must also retain the original branch,
         ! even when the numerical value would select the far active root.
         call set_TDC( &
            v_start, mixing_length_alpha, Lambda, 1d0, 0d0, 0d0, dt, cgrav, m, .false., &
            mixing_type, abs(L), chiT, chiRho, gradr, r, P, T, rho, dV, Cp, opacity, &
            scale_height, gradL, grada, conv_vel, D, Y_face, gradT, tdc_num_iters, 1d99, &
            Eq_div_w, grav, .false., 1d0, 1d0, .false., energy, 0d0, ierr, selection_Y, j /= 3)
         if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'TDC far active-branch solve failed')
         if (j == 1) then
            if (abs(Y_face%val/Y_structure - 1d0) > 1d-6 .or. &
                  abs(conv_vel%val/(sqrt_2_div_3*expected_Af) - 1d0) > 1d-6 .or. Y_face%d1Array(1) >= 0d0) &
               call mesa_error(__FILE__, __LINE__, 'TDC discarded the active branch required by the temperature equation')
         else
            if (Y_face%val <= Y_structure .or. conv_vel%val <= 0d0 .or. Y_face%d1Array(1) <= 0d0) &
               call mesa_error(__FILE__, __LINE__, 'TDC original closest-root fallback changed')
         end if
      end do
   end subroutine check_TDC_far_active_branch

   subroutine check_TDC()
      real(dp) :: conv_vel_start
      real(dp) :: TDC_alpha_D, TDC_alpha_R, TDC_alpha_Pt, dt, cgrav, m, scale, max_conv_vel, L_start, TDC_alpha_C, TDC_alpha_S
      type(auto_diff_real_star_order1) :: &
         mixing_length_alpha, Lambda, r, L, T, P, opacity, rho, dV, chiRho, chiT, Cp, gradr, grada, scale_height, gradL
      type(auto_diff_real_star_order1) :: gradT, Y_face, conv_vel, D, Eq_div_w, grav, energy
      integer :: mixing_type, ierr, tdc_num_iters
      logical :: report, include_mlt_corr_to_TDC, use_TDC_enthalpy_flux_limiter
      integer :: j

      include 'formats'

      call header('Test TDC')

      ! For limiting the conv_vel coming out of mlt/TDC with Csound.
      max_conv_vel = 1d99 ! we don't limit the conv_vel for testing.

      conv_vel_start = 52320587.415154047d0

      mixing_length_alpha = 2.0d0
      TDC_alpha_D = 1.0d0
      TDC_alpha_R = 0.0d0
      TDC_alpha_Pt = 0.0d0
      TDC_alpha_C = 1.0d0
      TDC_alpha_S = 1.0d0
      cgrav = 6.6743000000000004d-8
      m = 5.8707400456875664d34
      scale = 5.0386519362246294d45
      L = 1.0941528815883500015d0*(-5.0386519362246294d45)
      r = 10314294541.567163d0
      P = 5.0581587249808894d20
      T = 613193666.51783681d0
      rho = 5204.5732574745753d0
      dV = 3.8256494463482604d-7
      Cp = 6628075118.4606590d0
      opacity = 9.0750171231469945d-2
      scale_height = 2638686602.0063782d0
      Lambda = mixing_length_alpha*scale_height
      gradL = 0.25207587267343501d0
      grada = 0.25204697256872738d0
      report = .false.
      chiT = 1d0
      chiRho = 1d0

      gradr = 3d0 * P * opacity * L / (64 * pi * boltz_sigma * pow4(T) * cgrav * m)
      grav = m * cgrav / pow2(r)
      Eq_div_w = 0d0 ! TDC_alpha_M is implicit in this term
      energy = 0d0
      include_mlt_corr_to_TDC = .true.
      use_TDC_enthalpy_flux_limiter = .false.

      write (*, *) "####################################"
      write (*, *) "Running dt test"

      do j = 0, 30
         dt = 500d0*pow(1.02d0, j)
         call set_TDC( &
            conv_vel_start, mixing_length_alpha, Lambda, TDC_alpha_D, TDC_alpha_R, TDC_alpha_Pt, dt, cgrav, m, report, &
            mixing_type, scale, chiT, chiRho, gradr, r, P, T, rho, dV, Cp, opacity, &
            scale_height, gradL, grada, conv_vel, D, Y_face, gradT, tdc_num_iters, max_conv_vel, &
            Eq_div_w, grav, include_mlt_corr_to_TDC, TDC_alpha_C, TDC_alpha_S, use_TDC_enthalpy_flux_limiter, &
            energy, 0d0, ierr)


         write (*, 1) 'dt, gradT, conv_vel_start, conv_vel', dt, gradT%val, conv_vel_start, conv_vel%val
         if (report) stop
      end do

   end subroutine check_TDC

   subroutine check_TDC_zero_start()
      use const_def, only: ln2
      use tdc, only: get_TDC_solution
      use tdc_support, only: tdc_info, compute_Q, convert
      type(tdc_info) :: info
      type(TDC_luminosity) :: face
      type(auto_diff_real_tdc) :: Zlb, Zub, Y, Q, Af
      type(auto_diff_real_star_order1) :: conv_vel, Y_face, shear_Y, shear_v
      real(dp), parameter :: shear_x(3) = [3d0 - sqrt(0.6d0), 3d0 + sqrt(0.6d0), 4.2d0]
      real(dp), parameter :: compression_x(3) = [0.8371993779332654d0, 1.6325775370269215d0, 3.9068799124264446d0]
      real(dp) :: expected_Y, expected_Af, x, t, mean_A, dmean_dx, dY_dL, dL, dL_dY
      integer :: i, j, ierr, tdc_num_iters

      info%report = .false.
      info%include_mlt_corr_to_TDC = .false.
      info%use_TDC_enthalpy_flux_limiter = .false.
      info%mixing_length_alpha = 1d0
      info%Lambda = 1d0
      info%TDC_alpha_C = 1d0
      info%TDC_alpha_S = 2d0/sqrt_2_div_3
      info%TDC_alpha_D = 0d0
      info%TDC_alpha_R = 0d0
      info%TDC_alpha_Pt = 0d0
      info%dt = 1d0
      info%e = 0d0
      info%c0 = 1d0
      info%L = -1d0
      info%L%d1Array(1) = 1d0
      info%L0 = 1d0
      info%gradL = 0d0
      info%grada = 1d0
      info%T = 1d0
      info%rho = 1d0
      info%dV = 0d0
      info%Cp = 1d0
      info%kap = 1d0
      info%Hp = 1d0
      info%Gamma = 0d0
      info%P = 1d0
      info%h = 1d0
      Zlb = -50d0
      Zub = 50d0
      Zlb%d1val1 = 1d0
      Zub%d1val1 = 1d0

      do j = 1, 7
         info%A0 = 0d0
         info%Eq_div_w = 4d0
         info%L = -1d0
         info%L%d1Array(1) = 1d0
         if (j == 2) info%A0 = 5d-11
         if (j == 3) info%Eq_div_w = 0d0
         if (j == 4) info%Eq_div_w = 0.5d0
         if (j >= 5) info%L%val = 0d0
         if (j == 6) info%Eq_div_w = 0d0
         if (j == 7) info%A0 = 1d0
         call get_TDC_solution(info, 1d0, Zlb, Zub, conv_vel, Y_face, tdc_num_iters, 0d0, ierr)
         if (ierr /= 0) stop 1
         if (j == 1) then
            shear_Y = Y_face
            shear_v = conv_vel
            call get_TDC_solution(info, 1d0, Zlb, Zub, conv_vel, Y_face, tdc_num_iters, 0d0, ierr, -1d0)
            if (ierr /= 0) stop 1
            if (Y_face%val /= shear_Y%val .or. any(Y_face%d1Array /= shear_Y%d1Array) .or. &
                  conv_vel%val /= shear_v%val .or. any(conv_vel%d1Array /= shear_v%d1Array)) stop 1
         end if
         Y = convert(Y_face)
         call compute_Q(info, Y, Q, Af)
         expected_Af = max(0d0, info%A0%val + 0.5d0*(Y_face%val + info%Eq_div_w%val))
         if (abs(Af%val - expected_Af) > 1d-12 .or. &
               abs(conv_vel%val/sqrt_2_div_3 - expected_Af) > 1d-12) stop 1
         if (abs(Q%val) > 1d-7 .or. maxval(abs(Q%d1Array)) > 1d-6) then
            write(*,*) 'Zero-start TDC luminosity closure failed', j, Q%val
            stop 1
         end if
         if (j <= 2) then
            ! Af = A0 + (4 + Y)/2, so Q = -1 - (3 + A0)*Y - Y**2/2.
            expected_Y = -(3d0 + info%A0%val) + sqrt(pow2(3d0 + info%A0%val) - 2d0)
            if (abs(Y_face%val - expected_Y) > 1d-7 .or. conv_vel%val <= 0d0) stop 1
         else if (j <= 4) then
            if (Y_face%val /= -1d0 .or. conv_vel%val /= 0d0 .or. tdc_num_iters /= 0) stop 1
         else
            if (Y_face%val /= 0d0 .or. tdc_num_iters /= 0) stop 1
            if (j == 6) then
               if (conv_vel%val /= 0d0) stop 1
            else
               if (conv_vel%val <= 0d0) stop 1
            end if
         end if
      end do

      ! With x = -Y and Af = max(0, 2 - x/2), the two active roots of
      ! x*(1 + Af) = 4.375 are 2.5 and 3.5. The third root is radiative.
      info%Eq_div_w = 0d0
      info%A0 = 2d0
      call check_TDC_root(info, Zlb, Zub, -4.375d0, -2.5d0, 0.75d0, 2d0)
      call check_TDC_root(info, Zlb, Zub, -4.375d0, -3.5d0, 0.25d0, -2d0, -3.6d0)
      call check_TDC_root(info, Zlb, Zub, -4.375d0, -4.375d0, 0d0, 1d0, -4.25d0)
      ! The branch selected by the temperature equation may have no root.
      call check_TDC_root(info, Zlb, Zub, -3.375d0, -1.5d0, 1.25d0, 2d0/3d0, -3.6d0)
      call check_TDC_root(info, Zlb, Zub, -5d0, -5d0, 0d0, 1d0, -2.5d0)

      ! At Y = -4 the velocity reaches zero exactly at the end of the step.
      ! The radiative solution has dY/dL = 1. The adjacent active branch has dY/dL = -1.
      ! Set A0 = 2*S0 so roundoff cannot move the root off the boundary.
      info%A0 = info%TDC_alpha_S*sqrt_2_div_3
      info%L = -4d0
      info%L%d1Array(1) = 1d0
      call get_TDC_solution(info, 1d0, Zlb, Zub, conv_vel, Y_face, tdc_num_iters, 0d0, ierr, -4.25d0)
      if (ierr /= 0 .or. tdc_num_iters /= 0 .or. Y_face%val /= -4d0 .or. Y_face%d1Array(1) /= 1d0) &
         call mesa_error(__FILE__, __LINE__, 'Incorrect radiative TDC solution at extinction')
      face%info = info
      face%Y = Y_face%val
      face%valid = .true.
      dL = TDC_luminosity_correction(face, 0d0, dL_dY)
      if (dL /= 0d0 .or. dL_dY /= 1d0) &
         call mesa_error(__FILE__, __LINE__, 'Incorrect radiative slope at instantaneous extinction')

      ! On the decreasing branch at Y = -3.5 keep the ordinary Newton correction.
      face%info%L = -4.375d0
      face%Y = -3.5d0
      dL = TDC_luminosity_correction(face, 1d0, dL_dY)
      if (dL /= 0d0 .or. dL_dY /= 0d0) &
         call mesa_error(__FILE__, __LINE__, 'Nonzero extra luminosity on the decreasing TDC branch')
      info%A0 = 2d0

      ! The far active root can be within the bisection tolerance of Af = 0.
      x = 4d0 - 1d-5
      call check_TDC_root(info, Zlb, Zub, -x*(3d0 - x/2d0), -x, 2d0 - x/2d0, 1d0/(3d0 - x), -3.9d0)

      ! Preserve the radiative shortcut for negligible initial speed, even with shear.
      info%A0 = 5d-11
      info%Eq_div_w = 4d0
      call check_TDC_root(info, Zlb, Zub, -4.375d0, -4.375d0, 0d0, 1d0, -2.5d0)

      ! For dt = 1, A = max(0, A0 + Y*t/2). Only the heat flux uses the mean.
      info%use_time_averaged_convective_flux = .true.
      info%Eq_div_w = 0d0
      info%A0 = 1d0
      call check_TDC_root(info, Zlb, Zub, -5d0, -4d0, 0d0, 1d0)
      call check_TDC_root(info, Zlb, Zub, -1.75d0, -1d0, 0.5d0, 2d0/3d0)
      call check_TDC_root(info, Zlb, Zub, 0d0, 0d0, 1d0, 0.5d0)
      info%A0 = 0d0
      call check_TDC_root(info, Zlb, Zub, 3d0, 2d0, 1d0, 0.5d0)

      ! Starting at rest, F(Y) = Y + Y*max(Y,0)/4. At Y = 2 the slope is 2.
      ! Apply each correction from the same root, including a change to radiation.
      face%info = info
      face%info%L = 3d0
      face%Y = 2d0
      face%valid = .true.
      ! The thermal response uses the slope at the proposed Y, here 4, -2 and 2.
      ! The stellar Newton step already includes 2*dY. Only the excess remains.
      dL = TDC_luminosity_correction(face, 2d0, dL_dY)
      if (abs(dL - 1d0) > 1d-12 .or. abs(dL_dY - 3d0) > 1d-12) &
         call mesa_error(__FILE__, __LINE__, 'Incorrect extra TDC luminosity during growth')
      dL = TDC_luminosity_correction(face, -4d0, dL_dY)
      if (abs(dL - 3d0) > 1d-12 .or. abs(dL_dY - 1d0) > 1d-12) &
         call mesa_error(__FILE__, __LINE__, 'Incorrect extra TDC luminosity across Y = 0')
      dL = TDC_luminosity_correction(face, 0d0, dL_dY)
      if (dL /= 0d0 .or. abs(dL_dY - 2d0) > 1d-12) &
         call mesa_error(__FILE__, __LINE__, 'Incorrect TDC luminosity or slope at zero correction')

      ! Halving gradr - gradL doubles the stellar increment and slope at the same proposed Y = 4.
      face%superad_reduction_factor = 2d0
      dL = TDC_luminosity_correction(face, 2d0, dL_dY)
      if (abs(dL - 2d0) > 1d-12 .or. abs(dL_dY - 6d0) > 1d-12) &
         call mesa_error(__FILE__, __LINE__, 'Incorrect TDC luminosity correction with reduced superadiabaticity')
      face%superad_reduction_factor = 1d0

      ! With the final speed F(Y) = Y + Y*max(Y,0)/2. From Y = 2 to 4,
      ! the tangent gives 6 and the luminosity increases from 4 to 12.
      face%info%use_time_averaged_convective_flux = .false.
      face%info%L = 4d0
      dL = TDC_luminosity_correction(face, 2d0, dL_dY)
      if (abs(dL - 2d0) > 1d-12 .or. abs(dL_dY - 5d0) > 1d-12) &
         call mesa_error(__FILE__, __LINE__, 'Incorrect instantaneous TDC luminosity correction')
      face%info%max_flux_amplitude = 1.5d0
      dL = TDC_luminosity_correction(face, 2d0, dL_dY)
      if (dL /= 0d0 .or. dL_dY /= 0d0) &
         call mesa_error(__FILE__, __LINE__, 'Incorrect instantaneous TDC correction above the velocity cap')

      ! A radiative Cox solution has no efficiency for the proposed growth.
      ! Keep the Newton increment and omit the extra thermal correction.
      face%info = info
      face%info%include_mlt_corr_to_TDC = .true.
      face%info%Gamma = -1d99
      face%info%L = -2d0
      face%Y = -2d0
      dL = TDC_luminosity_correction(face, 4d0, dL_dY)
      if (dL /= 0d0 .or. dL_dY /= 0d0) &
         call mesa_error(__FILE__, __LINE__, 'Incorrect TDC tangent across the radiative boundary')

      ! With the Cox factor off, braking can give a finite mean speed.
      ! At Y = -1 the mean amplitude is 3/4. Keep the Newton step to Y = 1.
      face%info = info
      face%info%A0 = 1d0
      face%info%L = -1.75d0
      face%Y = -1d0
      dL = TDC_luminosity_correction(face, 2d0, dL_dY)
      if (dL /= 0d0 .or. dL_dY /= 0d0) &
         call mesa_error(__FILE__, __LINE__, 'Extra TDC luminosity from braking to growth')
      face%info%L = 0d0
      face%Y = 0d0
      dL = TDC_luminosity_correction(face, 1d0, dL_dY)
      if (dL /= 0d0 .or. dL_dY /= 0d0) &
         call mesa_error(__FILE__, __LINE__, 'Extra TDC luminosity from neutral to positive Y')

      ! With Gamma = 1 and Y = 4 the limiter saturates. Radiative damping
      ! gives A' = sqrt(2/3)/2 - ln(2)*A, independent of Y near this root.
      info%include_mlt_corr_to_TDC = .true.
      info%Gamma = 1d0
      info%use_TDC_enthalpy_flux_limiter = .true.
      info%TDC_alpha_R = sqrt(ln2/(24d0*boltz_sigma))
      expected_Af = sqrt_2_div_3/(4d0*ln2)
      mean_A = expected_Af*(2d0 - 1d0/ln2)
      call check_TDC_root(info, Zlb, Zub, 4d0 + 2d0*mean_A, 4d0, expected_Af, 1d0/(1d0 + mean_A/2d0))
      info%include_mlt_corr_to_TDC = .false.
      info%use_TDC_enthalpy_flux_limiter = .false.
      info%TDC_alpha_R = 0d0

      ! At Y = 0, A = max(0, 1 - 2*t). The flux vanishes but its derivative uses mean(A) = 1/4.
      info%A0 = 1d0
      info%Eq_div_w = -4d0
      call check_TDC_root(info, Zlb, Zub, 0d0, 0d0, 0d0, 0.8d0)

      ! At Y = -2, A = tan(pi/4 - t) until extinction, giving mean(A) = ln(2)/2.
      info%Eq_div_w = 0d0
      info%TDC_alpha_D = 0.75d0/sqrt_2_div_3
      call check_TDC_root(info, Zlb, Zub, -2d0 - ln2, -2d0, 0d0, 1d0/(0.75d0 + ln2/2d0))

      ! With shear and x = -Y, -L = x*(1 + max(0, 4-x)/2). Both active roots
      ! and the radiative root must be accessible from the temperature equation.
      info%TDC_alpha_D = 0d0
      info%dt = 2d0
      info%A0 = 0d0
      info%Eq_div_w = 4d0
      info%Eq_div_w%d1Array(2) = 1d0
      do j = 1, size(shear_x)
         x = shear_x(j)
         expected_Af = max(0d0, 4d0 - x)
         dY_dL = 1d0
         if (expected_Af > 0d0) dY_dL = 1d0/(3d0 - x)
         call check_TDC_root(info, Zlb, Zub, -4.2d0, -x, expected_Af, dY_dL, -0.99d0*x)
      end do

      ! In units of the timestep, compression gives A' = ln(2)*A - x.
      ! Solve x*(1 + 16*mean(A)) = 13. The two larger roots have Af = 0.
      ! The cap moves the first root past extinction and leaves the other two unchanged.
      info%Eq_div_w = 0d0
      info%A0 = 1d0
      info%TDC_alpha_Pt = 1d0
      info%dV = -3d0*ln2
      info%dV%d1Array(2) = 1d0
      info%c0 = 16d0
      do i = 1, 2
         if (i == 2) info%max_flux_amplitude = 0.45d0
         do j = 1, size(compression_x)
            x = compression_x(j)
            if (i == 2 .and. j == 1) x = 13d0/(1d0 + 16d0*info%max_flux_amplitude)
            expected_Af = max(0d0, 2d0 - x/ln2)
            if (expected_Af > 0d0) then
               t = 1d0
               dmean_dx = (1d0 - 1d0/ln2)/ln2
            else
               t = -log1p(-ln2/x)/ln2
               dmean_dx = (t - 1d0/(x - ln2))/ln2
            end if
            mean_A = (expected_Af - 1d0 + x*t)/ln2
            if (mean_A > info%max_flux_amplitude) then
               mean_A = info%max_flux_amplitude
               dmean_dx = 0d0
            end if
            dY_dL = 1d0/(1d0 + 16d0*(mean_A + x*dmean_dx))
            call check_TDC_root(info, Zlb, Zub, -13d0, -x, expected_Af, dY_dL, -0.99d0*x)
         end do
      end do

      ! Without a temperature constraint the first root is preferred.
      ! Reducing the cap from 0.45 to 0.40 leaves only the root beyond the minimum.
      call check_TDC_root(info, Zlb, Zub, -13d0, -65d0/41d0, 0d0, 5d0/41d0)
      info%max_flux_amplitude = 0.4d0
      call check_TDC_root(info, Zlb, Zub, -13d0, -compression_x(3), 0d0, 1.478650040420534d0)
   end subroutine check_TDC_zero_start


   subroutine check_TDC_root(info, Zlb, Zub, L, expected_Y, expected_Af, dY_dL, Y_structure)
      use tdc, only: get_TDC_solution
      use tdc_support, only: tdc_info, compute_Q, convert
      use utils_lib, only: is_bad
      type(tdc_info), intent(inout) :: info
      type(auto_diff_real_tdc), intent(in) :: Zlb, Zub
      real(dp), intent(in) :: L, expected_Y, expected_Af, dY_dL
      real(dp), intent(in), optional :: Y_structure
      type(auto_diff_real_tdc) :: Q, Af, A_flux
      type(auto_diff_real_star_order1) :: conv_vel, Y_face, mlt_vc_eff
      integer :: ierr, tdc_num_iters

      info%L = L
      info%L%d1Array(1) = 1d0
      call get_TDC_solution(info, 1d0, Zlb, Zub, conv_vel, Y_face, tdc_num_iters, 0d0, ierr, Y_structure, &
         mlt_vc_eff=mlt_vc_eff)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'TDC solve failed')
      if (is_bad(Y_face%val) .or. is_bad(conv_vel%val) .or. &
            abs(Y_face%val - expected_Y) > 1d-7 .or. abs(conv_vel%val/sqrt_2_div_3 - expected_Af) > 1d-7) &
         call mesa_error(__FILE__, __LINE__, 'Incorrect TDC root or final velocity')
      call compute_Q(info, convert(Y_face), Q, Af, A_flux)
      if (is_bad(mlt_vc_eff%val) .or. any(is_bad(mlt_vc_eff%d1Array)) .or. &
            abs(mlt_vc_eff%val - sqrt_2_div_3*A_flux%val) > 1d-12 .or. &
            maxval(abs(mlt_vc_eff%d1Array - sqrt_2_div_3*A_flux%d1Array)) > 1d-10) &
         call mesa_error(__FILE__, __LINE__, 'Incorrect effective TDC velocity or partials')
      if (is_bad(Q%val) .or. any(is_bad(Q%d1Array)) .or. abs(Q%val) > 1d-7 .or. maxval(abs(Q%d1Array)) > 1d-11 .or. &
            abs(Y_face%d1Array(1) - dY_dL) > 1d-6) &
         call mesa_error(__FILE__, __LINE__, 'TDC luminosity or partials failed')
   end subroutine check_TDC_root


   subroutine check_TDC_degenerate()
      use tdc_support, only: eval_Af
      type(auto_diff_real_tdc) :: A0, xi0, xi1, xi2, Af, A_mean, Af_only

      xi0 = -1d0
      xi1 = 2d0
      xi2 = -1d0
      A0 = 0.5d0
      ! This solution reaches zero before the pole of its continuation.
      Af = eval_Af(10d0, A0, xi0, xi1, xi2)
      if (Af%val /= 0d0 .or. maxval(abs(Af%d1Array)) /= 0d0) stop 1
      A0 = 2d0
      Af = eval_Af(10d0, A0, xi0, xi1, xi2)
      if (abs(Af%val - 7d0/6d0) > 1d-14) stop 1

      ! For J2 = 1, A reaches zero at 2*ln(3/2). Check both sides of the pole at 2*ln(3).
      xi1 = 3d0
      xi2 = -2d0
      A0 = 0.25d0
      A0%d1Array(1) = 1d0
      Af = eval_Af(1d0, A0, xi0, xi1, xi2)
      if (Af%val /= 0d0 .or. Af%d1Array(1) /= 0d0) stop 1
      Af_only = eval_Af(3d0, A0, xi0, xi1, xi2)
      if (Af_only%val /= 0d0 .or. Af_only%d1Array(1) /= 0d0) stop 1
      ! The integral up to the first zero is ln(9/8). Divide by the full timestep.
      Af = eval_Af(3d0, A0, xi0, xi1, xi2, A_mean)
      if (Af%val /= Af_only%val .or. any(Af%d1Array /= Af_only%d1Array) .or. &
            abs(A_mean%val - log(9d0/8d0)/3d0) > 1d-14 .or. abs(A_mean%d1Array(1) - 4d0/9d0) > 1d-14) &
         call mesa_error(__FILE__, __LINE__, 'Incorrect TDC mean after extinction')

      xi0 = 1d0
      xi1 = 0d0
      xi2 = 0d0
      A0 = 0.5d0
      Af = eval_Af(2d0, A0, xi0, xi1, xi2)
      if (Af%val /= 1.5d0) stop 1

      ! A(t) = A0 - t/2 reaches zero exactly at the end of the step.
      ! The repeated-root solution retains the partials from the active side.
      A0 = 1d0
      A0%d1Array(1) = 1d0
      xi0 = -1d0
      Af = eval_Af(2d0, A0, xi0, xi1, xi2, A_mean)
      if (Af%val /= 0d0 .or. A_mean%val /= 0.5d0 .or. Af%d1Array(1) /= 1d0 .or. A_mean%d1Array(1) /= 1d0) &
         call mesa_error(__FILE__, __LINE__, 'Incorrect TDC partials at the first zero')

      ! Starting from rest, A(t) = xi0*t/2 for positive driving. At xi0 = 0
      ! retain dAf/dxi0 = dt/2 and dA_mean/dxi0 = dt/4 from this side.
      A0 = 0d0
      xi0 = 0d0
      xi0%d1Array(1) = 1d0
      Af_only = eval_Af(2d0, A0, xi0, xi1, xi2)
      Af = eval_Af(2d0, A0, xi0, xi1, xi2, A_mean)
      if (Af%val /= Af_only%val .or. any(Af%d1Array /= Af_only%d1Array) .or. &
            Af%val /= 0d0 .or. A_mean%val /= 0d0 .or. Af%d1Array(1) /= 1d0 .or. A_mean%d1Array(1) /= 0.5d0) &
         call mesa_error(__FILE__, __LINE__, 'Incorrect TDC partials at zero driving')

      ! With compression alone A(t) = exp(20*t). Here tanh(J*dt/4) rounds to 1.
      A0 = 1d0
      xi0 = 0d0
      xi1 = 40d0
      Af = eval_Af(2d0, A0, xi0, xi1, xi2, A_mean)
      if (abs(Af%val/exp(40d0) - 1d0) > 1d-14 .or. abs(40d0*A_mean%val/expm1(40d0) - 1d0) > 1d-14) &
         call mesa_error(__FILE__, __LINE__, 'Incorrect TDC solution for compression alone')
   end subroutine check_TDC_degenerate

end program test_turb
