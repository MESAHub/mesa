! The search needs only the derivative with respect to ln|Y|. At the root
! we need the stellar partials as well. Both evaluations use these equations.

   !> Q is the residual in the TDC equation, namely:
   !!
   !! Q = (L - L0 * gradL) - (L0 + c0 * Af) * Y
   !!
   !! With the MLT correction or time averaging the more general form is
   !! Q = (L - L0 * gradL) - L0 * Y - c0 * A_flux * Y_env
   !!
   !! @param info Face inputs at the current stellar trial.
   !! @param coeffs Coefficients evaluated for these inputs by eval_xis.
   !! @param Y superadiabaticity
   !! @param Q The residual of the above equation (an output).
   !! @param Af The final convection speed (an output).
   !! @param flux_amplitude Amplitude used in the convective luminosity.
   subroutine compute_Q_with_coeffs(info, coeffs, Y, Q, Af, flux_amplitude)
      type(tdc_info), intent(in) :: info
      type(tdc_coefficients), intent(in) :: coeffs
      type(tdc_real), intent(in) :: Y
      type(tdc_real), intent(out) :: Q, Af
      type(tdc_real), intent(out), optional :: flux_amplitude
      type(tdc_real) :: xi0, Y_env, A_flux, Gamma, X, scale

      ! Y = grad-gradL
      ! Gamma=(grad-gradE)/(gradE-gradL)
      ! So
      ! Y_env = grad-gradE = (grad-gradL)*Gamma/(1+Gamma) = Y*Gamma/(1+Gamma)
      ! So overall we just multiply the Y by Gamma/(1+Gamma) to get Y_env.
      !
      ! We only use Y_env /= Y when Y > 0 (i.e. the system is convectively unstable)
      ! because we only have a Gamma from MLT in that case.
      ! so when Y < 0 we just use Y_env = Y.
      if (Y > 0 .and. info%include_mlt_corr_to_TDC) then
         Gamma = convert(info%Gamma)
         Y_env = Y * (Gamma/(1d0+Gamma))
      else
         Y_env = Y
      end if

      ! Y_env sets the acceleration of blobs.
      ! Flux-limiter scale factor from the Wuchterl & Feuchtinger form
      ! X is the ratio of the unmodified flux to the enthalpy flux limit.
      ! X = alpha * alpha_S * x_ALFAS * Cp*T/h * Y_env / sqrt(2/3)
      ! scale = 1       for small X  (linear regime)
      ! scale = FL(X)/X for large X  (saturating regime)
      if (info%use_TDC_enthalpy_flux_limiter .and. Y_env > 0d0) then
         X = convert(info%Cp)*convert(info%T)/convert(info%h)*convert(info%mixing_length_alpha)* &
            info%TDC_alpha_S*x_ALFAS*Y_env/sqrt_2_div_3
         scale = 1d0
         ! Avoid 0/0 or tiny/tiny. Below the transition FL(X) = X.
         if (abs(X%val) >= 0.95d0) scale = flux_limiter_function(X)/X
         xi0 = convert(coeffs%S0)*(scale*Y_env) + convert(info%Eq_div_w)
      else
         xi0 = convert(coeffs%S0)*Y_env + convert(info%Eq_div_w)
      end if

      if (info%use_time_averaged_convective_flux) then
         Af = eval_Af(info%dt, convert(info%A0), xi0, convert(coeffs%xi1), &
            convert(coeffs%xi2), A_flux)
         if (A_flux > info%max_flux_amplitude) A_flux = info%max_flux_amplitude
      else
         Af = eval_Af(info%dt, convert(info%A0), xi0, convert(coeffs%xi1), convert(coeffs%xi2))
         A_flux = Af
      end if
      if (present(flux_amplitude)) flux_amplitude = A_flux

      ! Y_env sets the convective flux but not the radiative flux.
      Q = convert(coeffs%Q0) - convert(info%L0)*Y - convert(info%c0)*A_flux*Y_env

   end subroutine compute_Q_with_coeffs


   type(tdc_real) function log1p_over_x(x) result(y)
      type(tdc_real), intent(in) :: x
      integer :: i

      if (abs(x%val) < 1d-2) then
         y = 1d0/9d0
         do i = 8, 1, -1
            y = 1d0/dble(i) - x*y
         end do
      else
         y = log1p(x)/x
      end if
   end function log1p_over_x

   type(tdc_real) function flux_limiter_function(X) result(FL) ! should be c2 continuous
     type(tdc_real), intent(in) :: X
     real(dp), parameter :: X0    = 0.95_dp         ! start of transition
     real(dp), parameter :: delta = 0.05_dp         ! width of transition
     real(dp), parameter :: X1    = 1d0 !X0 + delta      ! end of transition

     type(tdc_real) :: s, p

     ! Region 1: purely linear, FL = X
     if (X%val < X0) then ! should not be encountered
        FL = X

     ! Region 3: saturated, FL = 1
     else if (X%val >= X1) then
        FL = 1.0_dp

     ! Region 2: smooth C² transition between the two
     else
        ! Normalized coordinate in [0,1]
        s = (X - X0) / (X1 - X0)

        ! Quintic "smootherstep" polynomial:
        ! p(s) = 10 s^3 - 15 s^4 + 6 s^5
        ! p(0)=0, p(1)=1, p'(0)=p'(1)=0, p''(0)=p''(1)=0
        p = pow3(s) * (10.0_dp + s * (-15.0_dp + 6.0_dp * s))

        ! Blend between line FL=X and flat FL=1
        ! At s=0:  FL = X
        ! At s=1:  FL = 1
        ! Because p', p'' vanish at 0 and 1, FL, FL', FL'' all match.
        FL = X + (1.0_dp - X) * p
     end if
   end function flux_limiter_function



   !> Calculates the solution to the TDC velocity equation.
   !! The velocity equation is
   !!
   !! 2 dw/dt = xi0 + w * xi1 + w**2 * xi2 - Lambda
   !!
   !! where Lambda (currently set to zero) captures coupling between cells.
   !! The xi0/1/2 variables are constants for purposes of solving this equation.
   !!
   !! An important related parameter is J:
   !!
   !! J^2 = xi1^2 - 4 * xi0 * xi2
   !!
   !! When J^2 > 0 the solution for w is hyperbolic in time.
   !! When J^2 < 0 the solution is trigonometric, behaving like tan(J * t / 4 + c).
   !! When J^2 = 0 the two roots of the quadratic coincide. We take the
   !! common limit of the two solutions, including their partial derivatives.
   !!
   !! In any of these branches, once a decaying solution passes through its first
   !! root the solution for all later times is w(t) = 0. This is not a solution to the
   !! convective velocity equation as written above, but *is* a solution to the convective
   !! energy equation (multiply the velocity equation by w), which is the one we actually
   !! want to solve (per Radek Smolec's thesis). We just solve the velocity form
   !! because it's more convenient.
   !!
   !! @param dt Time-step
   !! @param A0 convection speed from the start of the step (cm/s)
   !! @param xi0 The constant term in the convective velocity equation.
   !! @param xi1 The prefactor of the linear term in the convective velocity equation.
   !! @param xi2 The prefactor of the quadratic term in the convective velocity equation.
   !! @param Af Output, the convection speed at the end of the step (cm/s)
   !! @param A_mean If requested, the mean amplitude over the full timestep (cm/s).
   function eval_Af(dt, A0, xi0, xi1, xi2, A_mean) result(Af)
      real(dp), intent(in) :: dt
      type(tdc_real), intent(in) :: A0, xi0, xi1, xi2
      type(tdc_real), intent(out), optional :: A_mean
      type(tdc_real) :: Af
      type(tdc_real) :: J2, J, Jt4, y_for_atan, a, h, c, t, p, x, C_t, S_t, den
      type(tdc_real) :: steady, decay, difference, integral, prev, term, next
      integer :: i
      logical :: extinct, growing

      ! A face starting from rest with no driving stays at rest. For A0 = xi0 = xi1 = 0
      ! use the repeated-root limit below to retain dAf/dxi0 = dt/2 from the growing side.
      if (A0 == 0d0 .and. (xi0 < 0d0 .or. (xi0 == 0d0 .and. xi1 /= 0d0))) then
         Af = 0d0
         if (present(A_mean)) A_mean = 0d0
         return
      end if

      ! Measure time t in units of dt. Then dA/dt = a + 2*h*A + c*A**2.
      ! Shear contributes to a. Compression can make h positive.
      a = (dt/2d0)*xi0
      h = (dt/4d0)*xi1
      c = (dt/2d0)*xi2
      J2 = pow2(xi1) - 4d0*xi0*xi2
      if (J2 /= 0d0) then
         J = sqrt(abs(J2))  ! Only compute once we know J2 is not 0
         Jt4 = 0.25d0*dt*J
      end if

      ! Decaying solutions that reach A = 0 switch onto the 'zero' branch.
      ! Check the numerator since the continuation can have a pole after A reaches zero.
      ! Only a < 0 can bring a positive amplitude to zero in finite time.
      t = huge(1d0)
      if (a < 0d0) then
         p = -a - h*A0
         ! At J2 = 0 the numerator is A0 - p*t. Expand the time of the first
         ! zero about A0/p so that we retain its derivatives at J2 = 0.
         x = pow2(0.25d0*dt)*J2
         if (p > 0d0 .and. abs(x%val)*pow2(A0%val) < 1d-3*pow2(p%val)) then
            x = x*pow2(A0/p)
            t = (A0/p)*(1d0 + x*(1d0/3d0 + x*(1d0/5d0 + x*(1d0/7d0 + x/9d0))))
         else if (J2 > 0d0) then
            ! Hyperbolic branch. A zero requires tanh(Jt4*t) = Jt4*A0/p < 1.
            den = p - Jt4*A0
            if (h <= 0d0) den = -a*(1d0 - c*A0/(Jt4 - h))
            if (den > 0d0) t = log1p(2d0*Jt4*A0/den)/(2d0*Jt4)
         else if (J2 < 0d0) then
            ! The root enters into a tangent, so we can freely shift it by pi and
            ! get another root. We care about the first positive root. Choose the
            ! angle in (0,pi) satisfying tan(Jt4*t) = Jt4*A0/p.
            if (p > 0d0) then
               t = atan(Jt4*A0/p)/Jt4
            else
               t = (pi/2d0 - atan(p/(Jt4*A0)))/Jt4
            end if
         end if
      end if

      ! At a zero exactly at the end of the step the repeated-root solution
      ! retains the active-side partials. After extinction all partials of Af vanish.
      extinct = t < 1d0 .or. (t == 1d0 .and. J2 /= 0d0)
      if (extinct .and. .not. present(A_mean)) then
         Af = 0d0
         return
      end if
      if (t >= 1d0) t = 1d0

      ! We need A at t and, optionally, its integral from 0 to t. Since time
      ! is in units of dt this integral is the mean over the entire timestep,
      ! including the time spent at A = 0.
      !
      ! With u(0) = 1 and u' = -c*A*u, the integral is -log(u)/c.
      ! Then u'' = 2*h*u' - a*c*u. The sign of x = J2*(dt*t/4)**2
      ! determines which solution to use away from the repeated root.
      x = pow2(0.25d0*dt)*J2*pow2(t)
      if (x > 1d-2) then  ! Hyperbolic branch
         ! Factor out the growing exponential. Choose the equilibrium root
         ! that remains finite as the quadratic damping goes to zero.
         decay = exp(-2d0*Jt4*t)
         growing = h > 0.5d0*Jt4
         if (growing) then
            steady = -2d0*xi0/(J + xi1)
         else
            steady = 2d0*xi0/(J - xi1)
         end if
         difference = (A0 - steady)*(1d0 - decay)/(2d0*Jt4)
         den = decay - c*difference
         if (growing .and. den%val < tiny(1d0)) then
            ! Exponential growth beyond machine range. An exact fixed
            ! point stays fixed. Otherwise both speeds exceed the cap.
            Af = merge(A0%val, huge(1d0), A0 == steady)
            if (present(A_mean)) A_mean = Af
         else if (growing .and. abs(c*difference) > 0.5d0*decay) then
            Af = steady + (A0 - steady)/den
            if (present(A_mean)) A_mean = steady*t - (2d0*Jt4*t + log(den))/c
         else
            if (growing) then
               ! Avoid differentiating a quotient with an exponentially small denominator.
               decay = exp(2d0*Jt4*t)
               difference = difference*decay
            end if
            Af = steady + (A0 - steady)*decay/(1d0 - c*difference)
            if (present(A_mean)) A_mean = steady*t + difference*log1p_over_x(-c*difference)
         end if
      else if (x < -1d-2) then  ! Trigonometric branch
         y_for_atan = xi1 + 2d0 * A0 * xi2
         if (extinct) then
            Af = 0d0
         else
            Af = (-xi1 + J * tan(Jt4 + atan(y_for_atan / J))) / (2d0 * xi2)
         end if
         if (present(A_mean)) then
            den = cos(Jt4*t) - (h + c*A0)*sin(Jt4*t)/Jt4
            A_mean = -(h*t + log(den))/c
         end if
      else
         ! Limit as J2 goes to zero, retaining the AD derivatives. For J2 < 0,
         ! C_t = cos(Jt4*t) and S_t = sin(Jt4*t)/Jt4. For J2 > 0 replace
         ! cos and sin by cosh and sinh. In both cases u = exp(h*t)*den.
         C_t = 1d0 + x*(0.5d0 + x*(1d0/24d0 + x*(1d0/720d0 + x*(1d0/40320d0 + x/3628800d0))))
         S_t = t*(1d0 + x*(1d0/6d0 + x*(1d0/120d0 + x*(1d0/5040d0 + x*(1d0/362880d0 + x/39916800d0)))))
         den = C_t - (h + c*A0)*S_t
         Af = (A0*C_t + (a + h*A0)*S_t)/den
         if (present(A_mean)) then
            if (abs(h*t) <= 0.2d0) then
               ! For short steps u is close to 1. Expand (1-u)/c instead
               ! of subtracting nearly equal numbers. This also works at c = 0.
               prev = A0*t
               term = a*pow2(t)/2d0 + h*t*prev
               integral = prev + term
               h = 2d0*h*t
               a = -a*c*pow2(t)
               do i = 3, 14
                  next = (h*term + (a/dble(i-1))*prev)/dble(i)
                  integral = integral + next
                  prev = term
                  term = next
               end do
               A_mean = integral*log1p_over_x(-c*integral)
            else
               A_mean = -(h*t + log(den))/c
            end if
         end if
      end if
      if (extinct .or. Af < 0d0) Af = 0d0
   end function eval_Af
