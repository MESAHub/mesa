module test_binary_orbit

   use test_binary_support
   use binary_evolve, only: binarydata_init, binary_prepare_to_retry, binary_set_old_to_current
   use binary_edot, only: edot_tidal, edot_enhancement_isotropic
   use binary_wind, only: Tout_enhance_wind
   use run_binary_support, only: do_binary_job_controls_after
   implicit none

   real(dp), parameter :: test_eccentricities(5) = [0d0, 0.25d0, 0.9d0, 0.99d0, 0.999d0]

contains

   ! Kepler's third law for a 1 + 2 Msun binary gives P^2 = 4*pi^2*a^3/(3*G*Msun).
   ! At fixed semimajor axis, the period is independent of eccentricity.
   ! Both orbits have two compact objects with radii of 12 km, detached at periastron even for e = 0.999.
   subroutine test_set_separation_eccentricity
      real(dp), parameter :: a = 3d0*Rsun
      real(dp), parameter :: expected_period = sqrt(4*pi2*a**3/(3*mu_sun))
      type(binary_info), pointer :: b
      real(dp) :: e
      integer :: i, ierr

      write (*, '(/,1x,a)') "check binary_set_separation_eccentricity against Kepler's third law"
      write (*, *) 'Two compact objects, M1 = 1 Msun, M2 = 2 Msun, R1 = R2 = 12 km, a = 3 Rsun'
      write (*, '(a7,4a20)') 'e', 'Kepler P (days)', 'MESA P (days)', '|dP|/P_Kepler', 'J/J_circ'
      do i = 1, size(test_eccentricities)
         e = test_eccentricities(i)
         call new_binary(b)
         b% m = [1d0, 2d0]*Msun
         b% r = 1.2d6
         b% separation = 2d0*Rsun
         b% period = 0d0
         b% eccentricity = 0.5d0
         b% angular_momentum_j = 0d0
         b% rl_relative_gap = 0d0

         call binary_set_separation_eccentricity(b% binary_id, a, e, ierr)
         if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to set separation')
         if (b% separation /= a) call mesa_error(__FILE__, __LINE__, 'wrong separation')
         if (b% eccentricity /= e) call mesa_error(__FILE__, __LINE__, 'wrong eccentricity')
         call check_keplers_law(b, expected_period/secday, b% period/secday)
         call free_binary(b)
      end do
   end subroutine test_set_separation_eccentricity


   subroutine test_set_period_eccentricity
      real(dp), parameter :: period = secday
      real(dp), parameter :: expected_separation = (3*mu_sun*period**2/(4*pi2))**one_third
      type(binary_info), pointer :: b
      real(dp) :: e
      integer :: i, ierr

      write (*, '(/,1x,a)') "check binary_set_period_eccentricity against Kepler's third law"
      write (*, *) 'Two compact objects, M1 = 1 Msun, M2 = 2 Msun, R1 = R2 = 12 km, P = 1 day'
      write (*, '(a7,4a20)') 'e', 'Kepler a (Rsun)', 'MESA a (Rsun)', '|da|/a_Kepler', 'J/J_circ'
      do i = 1, size(test_eccentricities)
         e = test_eccentricities(i)
         call new_binary(b)
         b% m = [1d0, 2d0]*Msun
         b% r = 1.2d6
         b% period = 2d0*secday
         b% separation = 0d0
         b% eccentricity = 0.5d0
         b% angular_momentum_j = 0d0
         b% rl_relative_gap = 0d0

         call binary_set_period_eccentricity(b% binary_id, period, e, ierr)
         if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to set period')
         if (b% period /= period) call mesa_error(__FILE__, __LINE__, 'wrong period')
         if (b% eccentricity /= e) call mesa_error(__FILE__, __LINE__, 'wrong eccentricity')
         call check_keplers_law(b, expected_separation/Rsun, b% separation/Rsun)
         call free_binary(b)
      end do
   end subroutine test_set_period_eccentricity


   subroutine check_keplers_law(b, expected, actual)
      type(binary_info), pointer :: b
      real(dp), intent(in) :: expected, actual
      real(dp), parameter :: tol = 1d-12
      real(dp) :: e, rel_err, j_circ, j_ratio

      if (is_bad(actual)) call mesa_error(__FILE__, __LINE__, 'invalid orbital period or separation')
      rel_err = abs(actual - expected)/expected
      if (b% separation <= 0d0) call mesa_error(__FILE__, __LINE__, 'nonpositive separation')

      ! For the same masses and semimajor axis, J/J_circ = sqrt(1 - e^2).
      e = b% eccentricity
      j_circ = (2d0*Msun/3d0)*sqrt(3d0*mu_sun*b% separation)
      j_ratio = b% angular_momentum_j/j_circ
      write (*, '(f7.3,4(1pd20.10))') e, expected, actual, rel_err, j_ratio
      if (rel_err > tol) call mesa_error(__FILE__, __LINE__, "inconsistent with Kepler's third law")
      if (is_bad(j_ratio) .or. abs(j_ratio/sqrt((1d0-e)*(1d0+e)) - 1d0) > tol) &
         call mesa_error(__FILE__, __LINE__, 'wrong orbital angular momentum')
      if (is_bad(b% rl_relative_gap(1)) .or. b% rl_relative_gap(1) >= 0d0) &
         call mesa_error(__FILE__, __LINE__, 'expected star 1 to be detached at periastron')
      if (is_bad(b% rl_relative_gap(2)) .or. b% rl_relative_gap(2) >= 0d0) &
         call mesa_error(__FILE__, __LINE__, 'expected star 2 to be detached at periastron')
   end subroutine check_keplers_law


   subroutine test_roche_lobe
      real(dp) :: rl

      write (*, '(/,1x,a)') 'check the Roche lobe radius for equal masses'
      rl = binary_eval_rlobe(Msun, Msun, 10*Rsun)
      call check_value('Eggleton RL/a', rl/(10*Rsun), 0.49d0/(0.6d0 + log(2d0)))
   end subroutine test_roche_lobe


   subroutine test_radiative_damping
      type(binary_info), pointer :: b
      real(dp) :: donor, accretor
      integer :: ierr

      ! For fixed masses and separation the radiative k/T is proportional to R.
      write (*, '(/,1x,a)') 'check radiative damping for equal masses with R2 = 2*R1'
      call new_pair(b)
      b% r(2) = 2*Rsun
      donor = binary_compute_k_div_T(b% binary_id, .true., .false., ierr)
      if (ierr /= 0 .or. donor <= 0d0) call mesa_error(__FILE__, __LINE__, 'invalid donor k/T for star 1')
      accretor = binary_compute_k_div_T(b% binary_id, .false., .false., ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'invalid accretor k/T for star 2')
      call check_value('(k/T)_2 / (k/T)_1', accretor/donor, 2d0)
      call free_pair(b)
   end subroutine test_radiative_damping


   subroutine test_tidal_circularization(circ_type)
      character(len=*), intent(in) :: circ_type
      type(binary_info), pointer :: b
      real(dp) :: both, first, second
      integer :: ierr

      write (*, '(/,1x,a)') 'check tidal circularization for identical nonrotating stars, ' // circ_type
      call new_pair(b)
      b% circ_type_1 = circ_type
      b% circ_type_2 = circ_type
      if (circ_type == 'Hut_conv') then
         call set_convective_envelope(b% s1)
         call set_convective_envelope(b% s2)
      end if
      b% Ftid_1 = 1d0
      b% Ftid_2 = 1d0
      call edot_tidal(b% binary_id, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to calculate tides')
      both = b% edot_tidal
      call check_result(circ_type // ', tides should reduce eccentricity', both < 0d0)

      ! Each star should account for half the circularization.
      b% Ftid_2 = 0d0
      call edot_tidal(b% binary_id, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to calculate tides for star 1')
      first = b% edot_tidal
      b% Ftid_1 = 0d0
      b% Ftid_2 = 1d0
      call edot_tidal(b% binary_id, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to calculate tides for star 2')
      second = b% edot_tidal
      if (both < 0d0) then
         call check_value(circ_type // ', star 1, edot/edot_both', first/both, 0.5d0)
         call check_value(circ_type // ', star 2, edot/edot_both', second/both, 0.5d0)
      end if
      if (circ_type == 'Hut_conv') then
         deallocate(b% s1% m, b% s1% r, b% s1% rho, b% s1% mixing_type)
         deallocate(b% s2% m, b% s2% r, b% s2% rho, b% s2% mixing_type)
      end if
      call free_pair(b)

   contains

      subroutine set_convective_envelope(s)
         type(star_info), pointer :: s

         ! One fully convective zone supplies the envelope mass and radius for k/T.
         s% nz = 1
         allocate(s% m(1), s% r(1), s% rho(1), s% mixing_type(1))
         s% m(1) = Msun
         s% r(1) = Rsun
         s% rho(1) = Msun/(4*pi*Rsun**3/3)
         s% mixing_type(1) = convective_mixing
         s% L_phot = 1d0
      end subroutine set_convective_envelope

   end subroutine test_tidal_circularization


   subroutine new_orbit(b, e, n)
      type(binary_info), pointer :: b
      real(dp), intent(in) :: e
      integer, intent(in) :: n

      call new_pair(b)
      b% initial_period_in_days = -1d0
      b% initial_separation_in_Rsuns = 10d0/(1d0 - e)  ! keep periastron at 10 Rsun
      b% initial_eccentricity = e
      b% anomaly_steps = n
      b% model_number = 1
      b% binary_age = 0d0
      b% dt = 1d0
      b% dt_why_reason = b_Tlim_roche
      b% env = 0d0
      b% ignore_rlof_flag = .false.
      b% CE_years_detached = 0d0
      call binarydata_init(b, doing_restart=.false.)
   end subroutine new_orbit


   subroutine free_orbit(b)
      type(binary_info), pointer :: b

      deallocate(b% theta_co, b% time_co, b% mdot_donor_theta, b% edot_theta, b% e1, b% e2, b% e3)
      call free_pair(b)
   end subroutine free_orbit


   subroutine test_constant_wind
      type(binary_info), pointer :: b

      write (*, '(/,1x,a)') 'check the average of a constant wind over one orbit, e = 0, N = 500'
      call new_orbit(b, 0d0, 500)
      ! Keep the integration enabled but set the tidal enhancement to zero.
      b% do_enhance_wind_1 = .true.
      b% tout_B_wind_1 = 0d0
      b% s1% mstar_dot = saved_mdot
      call Tout_enhance_wind(b, b% s1)
      call check_value('star 1, mean wind / input wind', b% s1% mstar_dot/saved_mdot, 1d0)
      call free_orbit(b)
   end subroutine test_constant_wind


   subroutine test_orbital_phases
      type(binary_info), pointer :: b
      integer :: n, i
      real(dp) :: e, f, E_anomaly, t, err
      character(len=96) :: message

      write (*, '(/,1x,a)') 'check orbital times against Kepler''s equation, e = 0.99'
      e = 0.99d0
      do n = 500, 501
         call new_orbit(b, e, n)
         ! An odd grid need not contain apastron. Use the quadrant of the true anomaly.
         err = 0d0
         do i = 1, n
            f = b% theta_co(i)
            E_anomaly = 2*atan2(sqrt(1d0-e)*sin(f/2), sqrt(1d0+e)*cos(f/2))
            t = (E_anomaly - e*sin(E_anomaly))/(2*pi)
            err = max(err, abs(b% time_co(i) - t))
         end do
         write (*, '(1x,a,i0,a)') 'N = ', n, '   require increasing times and max |t - t_Kepler|/P < 1d-12'
         write (message, '(a,i0,a,1pe16.8)') 'N = ', n, ', max |t - t_Kepler|/P   expected < 1d-12   got ', err
         call check_result(trim(message), err < 1d-12)
         do i = 2, n
            if (b% time_co(i) > b% time_co(i-1)) cycle
            write (message, '(3(a,i0),a,1pe16.8)') 'N = ', n, ', samples ', i-1, ' to ', i, &
               ', dt/P   expected > 0   got ', b% time_co(i) - b% time_co(i-1)
            call check_result(trim(message), .false.)
            exit
         end do
         call free_orbit(b)
      end do
   end subroutine test_orbital_phases


   subroutine test_orbit_change
      type(binary_info), pointer :: b
      integer :: ierr, i
      real(dp), parameter :: e = 0.5d0
      real(dp) :: f, E_anomaly

      write (*, '(/,1x,a)') 'check orbital times after binary_job changes eccentricity'
      call new_orbit(b, 0d0, 500)
      b% job% change_separation_eccentricity = .true.
      b% job% new_separation = b% separation/Rsun
      b% job% new_eccentricity = e
      call do_binary_job_controls_after(b% binary_id, b, restart=.false., ierr=ierr)
      if (ierr /= 0 .or. b% eccentricity /= e) call mesa_error(__FILE__, __LINE__, 'failed to change orbit')
      ! Check the sample nearest quadrature even if the grid spacing changes.
      i = minloc(abs(b% theta_co - pi/2), dim=1)
      f = b% theta_co(i)
      E_anomaly = acos((e + cos(f))/(1d0 + e*cos(f)))
      call check_value('t/P near quadrature after changing e from 0 to 0.5', &
         b% time_co(i), (E_anomaly - e*sin(E_anomaly))/(2*pi))
      call free_orbit(b)
   end subroutine test_orbit_change


   subroutine test_eccentric_retry
      type(binary_info), pointer :: b
      integer :: i, ierr, res
      real(dp) :: edot

      write (*, '(/,1x,a)') 'check the phase-dependent mass transfer rate on retry'
      call new_orbit(b, 0.25d0, 500)
      ! The orbital mean of cos(theta) is -e, so this profile has mean saved_mdot.
      do i = 1, b% anomaly_steps
         b% mdot_donor_theta(i) = saved_mdot*(1d0 + 0.5d0*(cos(b% theta_co(i)) + b% eccentricity))
      end do
      b% doing_first_model_of_run = .false.
      b% mdot_scheme = 'Ritter'
      b% use_eccentricity_enhancement = .true.
      b% mtransfer_rate = saved_mdot
      call binary_set_old_to_current(b)
      call edot_enhancement_isotropic(b% binary_id, ierr)
      if (ierr /= 0 .or. b% edot_enhance <= 0d0) call mesa_error(__FILE__, __LINE__, 'invalid reference edot')
      edot = b% edot_enhance

      b% mdot_donor_theta = 2*b% mdot_donor_theta
      b% mtransfer_rate = 2*saved_mdot
      res = binary_prepare_to_retry(b)
      if (res /= retry) call mesa_error(__FILE__, __LINE__, 'expected retry')
      call edot_enhancement_isotropic(b% binary_id, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to calculate edot on retry')
      call check_value('mdot on retry / saved mdot', b% mtransfer_rate/saved_mdot, 1d0)
      call check_value('edot on retry / saved edot', b% edot_enhance/edot, 1d0)
      call free_orbit(b)
   end subroutine test_eccentric_retry

end module test_binary_orbit
