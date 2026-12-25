module test_binary_transfer

   use test_binary_support
   use binary_timestep, only: binary_pick_next_timestep
   use binary_wind, only: Tout_enhance_wind
   use binary_mdot, only: adjust_mdots
   implicit none

contains

   !> Check how time_delta_coeff scales the timestep limit from the donor's Roche lobe gap.
   !! The fractional change is 0.002/0.1 = 0.02, twice fr. The next timestep should be 5 yr
   !! for time_delta_coeff = 1 and 2.5 yr for time_delta_coeff = 0.5.
   subroutine test_time_delta_coeff
      type(binary_info), pointer :: b
      type(star_info), pointer :: s
      integer :: res
      include 'formats'

      write (*, '(/,1x,a)') 'check time_delta_coeff behavior'
      call new_binary(b)
      call new_star(s)
      b% s_donor => s  ! set donor star
      b%d_i = 1
      b%a_i = 2
      b%point_mass_i = 2  ! no second star
      b%doing_first_model_of_run = .false.
      b%rl_relative_gap_old(2) = 0d0
      b%rl_relative_gap(2) = 0d0

      b%max_timestep = 10d0  ! current max timestep
      s%time_step = 10d0  ! current time step

      ! Disable the other timestep limits.
      s%star_mass = 1d0
      s%he_core_mass = 1d0
      b%env_old(b%d_i) = 0d0
      b%angular_momentum_j_old = 0d0
      b%separation_old = 0d0
      b%eccentricity_old = 0d0
      b%fa = -1d0
      b%fe = -1d0
      b%fj = -1d0
      b%fm = -1d0
      b%fdm = -1d0
      b%mtransfer_rate = 0d0
      b%s_donor%center_h1 = 0d0
      b%varcontrol_ms = 0d0
      b%varcontrol_post_ms = 0d0

      b%rl_relative_gap_old(b%d_i) = -0.102d0
      b%rl_relative_gap(b%d_i) = -0.100d0  ! old gap minus current gap = -2d-3
      b%fr = 1d-2
      b%fr_limit = 1d-2
      b%fr_dt_limit = 0d0
      b%fr_hard = -1d0
      b%ignore_hard_limits_this_step = .true.

      b%dt_softening_factor = 0d0  ! no softening
      b%time_delta_coeff = 1d0
      ! A relative change of 2d-2 is twice fr, so cut the timestep in half.
      res = binary_pick_next_timestep(b)
      if (res /= keep_going) call mesa_error(__FILE__, __LINE__, 'failed with time_delta_coeff = 1')

      write (*, 1) 'dt (yr) for time_delta_coeff = 1 (expect 5)', b%max_timestep/secyer  ! should be 5

      b%max_timestep = 10d0
      b%time_delta_coeff = 0.5d0
      ! The allowed change is now fr*time_delta_coeff = 5d-3.
      res = binary_pick_next_timestep(b)
      if (res /= keep_going) call mesa_error(__FILE__, __LINE__, 'failed with time_delta_coeff = 0.5')

      write (*, 1) 'dt (yr) for time_delta_coeff = 0.5 (expect 2.5)', b%max_timestep/secyer  ! should be 2.5

      nullify(b% s_donor)
      call release_star(s)
      call free_binary(b)
   end subroutine test_time_delta_coeff


   !> Check the fraction lost through L2 at two transfer rates against the disk solutions in test_output.
   !! For the 20 + 10 Msun binary, fL2 is about 0.90 at 1d-3 Msun/yr and 0.21 at 1d-4 Msun/yr.
   !! With no mass transfer, fL2 should be zero.
   subroutine test_L2_mass_loss_fraction
      integer :: ierr
      real(dp) :: fL2
      include 'formats'

      write (*, '(/,1x,a)') 'check L2_mass_loss_fraction behavior'
      write (*, *) 'The fraction of transferred mass lost through L2 is between 0 and 1.'

      fL2 = binary_L2_mass_loss_fraction(20.0_dp, 10.0_dp, 0.001_dp, 2.0_dp, 0.1_dp, 1.3_dp/2.4_dp, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'L2 mass loss at 1d-3 Msun/yr')

      write (*, 1) 'fL2 for mdot = 1d-3 Msun/yr', fL2  ! should be ~0.9

      fL2 = binary_L2_mass_loss_fraction(20.0_dp, 10.0_dp, 0.0001_dp, 2.0_dp, 0.1_dp, 1.3_dp/2.4_dp, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'L2 mass loss at 1d-4 Msun/yr')

      write (*, 1) 'fL2 for mdot = 1d-4 Msun/yr', fL2  ! should be ~0.2

      fL2 = binary_L2_mass_loss_fraction(20.0_dp, 18.0_dp, 0.0_dp, 304.0_dp, 0.1_dp, 0.64_dp, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'L2 mass loss without mass transfer')

      write (*, 1) 'fL2 without mass transfer', fL2  ! should be 0.0
   end subroutine test_L2_mass_loss_fraction


   !> Use a 10 Msun black hole as star 1 and then as star 2.
   !! In either case it should be the accretor and the period should reflect the total mass of 11 Msun.
   !! For zero spin, eta = 1 - sqrt(8/9) and eta*mdot_Edd*c^2 = L_Edd.
   subroutine test_point_mass_accretion
      type(binary_info), pointer :: b
      real(dp) :: mdot, eta, L_edd
      integer :: i, ierr
      character(len=6) :: star

      write (*, '(/,1x,a)') 'check accretion onto a 10 Msun point mass in either component'
      do i = 1, 2
         call new_pair(b)
         write (star, '(a,i0)') 'star ', i
         call binary_set_point_mass_i(b% binary_id, i, ierr)
         if (ierr /= 0) call mesa_error(__FILE__, __LINE__, star // ', failed to set point mass')
         call check_result(star // ', point mass is the accretor', b% a_i == i .and. b% d_i == 3-i .and. &
            b% s_donor% id == b% star_ids(3-i) .and. b% s_accretor% id == b% star_ids(i))
         if (i == 1) then
            call binary_set_m1(b% binary_id, 10d0, ierr)
         else
            call binary_set_m2(b% binary_id, 10d0, ierr)
         end if
         if (ierr /= 0) call mesa_error(__FILE__, __LINE__, star // ', failed to change point mass')
         call check_result(star // ', period after changing mass', abs(b% period/ &
            (2*pi*sqrt((10*Rsun)**3/(11*mu_sun))) - 1d0) < 1d-12)

         ! For electron scattering, eta*mdot_Edd*c^2 = 4*pi*G*M*c/kappa.
         b% s_donor% surface_h1 = 0.7d0
         b% use_es_opacity_for_mdot_edd = .true.
         b% eq_initial_bh_mass = 10*Msun
         call binary_eval_mdot_edd(b% binary_id, mdot, eta, ierr)
         if (ierr /= 0) call mesa_error(__FILE__, __LINE__, star // ', failed to calculate Eddington limit')
         L_edd = 4*pi*10*mu_sun*clight/0.34d0
         call check_value(star // ', efficiency at zero spin', eta, 1d0 - sqrt(8d0/9d0))
         call check_value(star // ', eta*mdot_Edd*c^2/L_Edd', eta*mdot*clight**2/L_edd, 1d0)
         call free_pair(b)
      end do
   end subroutine test_point_mass_accretion


   !> Vary the accretor radius across the stream's distance of closest approach, r_min.
   !! At R2 = r_min/2 a disk supplies j_Kep at the surface. At R2 = 2*r_min the stream hits star 2
   !! directly and j/j_Kep = sqrt(1.7*r_min/R2).
   subroutine test_accreted_material_j
      type(binary_info), pointer :: b
      real(dp) :: r_min, j_kep
      integer :: ierr

      write (*, '(/,1x,a)') 'check specific angular momentum of accreted material'
      call new_pair(b)
      ! For equal masses the distance of closest approach is 0.0425*2^(1/4)*a.
      r_min = 0.0425d0*2d0**0.25d0*b% separation
      b% r(2) = 0.5d0*r_min
      call binary_eval_accreted_material_j(b% binary_id, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'disk accretion')
      j_kep = sqrt(mu_sun*b% r(2))
      call check_value('star 2, disk, j/j_Kep', b% s2% accreted_material_j/j_kep, 1d0)
      b% r(2) = 2*r_min
      call binary_eval_accreted_material_j(b% binary_id, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'direct impact')
      j_kep = sqrt(mu_sun*b% r(2))
      call check_value('star 2, direct impact, j/j_Kep', b% s2% accreted_material_j/j_kep, sqrt(1.7d0/2))
      call free_pair(b)
   end subroutine test_accreted_material_j


   !> Check that each star uses its own Bondi-Hoyle efficiency and wind transfer limit.
   !! For identical stars, doubling wind_BH_alpha_2 should double the fraction of star 2's wind captured.
   !! Then disable transfer from star 1 and limit star 2 to 1d-3. Expect f1 = 0 and f2 = 1d-3.
   subroutine test_wind_transfer
      type(binary_info), pointer :: b
      integer :: ierr

      write (*, '(/,1x,a)') 'check Bondi-Hoyle wind transfer for identical stars'
      call new_pair(b)
      b% do_wind_mass_transfer_1 = .true.
      b% do_wind_mass_transfer_2 = .true.
      b% wind_BH_beta_1 = 0.125d0
      b% wind_BH_beta_2 = 0.125d0
      b% max_wind_transfer_fraction_1 = 1d0
      b% max_wind_transfer_fraction_2 = 1d0
      b% wind_BH_alpha_1 = 1d0
      b% wind_BH_alpha_2 = 2d0
      call binary_eval_wind_xfer_fractions(b% binary_id, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to calculate wind transfer')
      if (b% wind_xfer_fraction(1) <= 0d0) call mesa_error(__FILE__, __LINE__, 'expected wind transfer from star 1')
      call check_value('f2/f1 for alpha2 = 2*alpha1', b% wind_xfer_fraction(2)/b% wind_xfer_fraction(1), 2d0)

      b% do_wind_mass_transfer_1 = .false.
      b% max_wind_transfer_fraction_2 = 1d-3
      call binary_eval_wind_xfer_fractions(b% binary_id, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to limit wind transfer')
      call check_value('star 1 disabled', b% wind_xfer_fraction(1), 0d0)
      call check_value('star 2 limited', b% wind_xfer_fraction(2), 1d-3)
      call free_pair(b)
   end subroutine test_wind_transfer


   !> Check that each star uses its own wind controls, including when its companion is a point mass.
   !! The enhancement is 1 + B_wind*min(R/RL, 1/2)^6. Turning it off for one star should leave
   !! the other star's wind unchanged.
   subroutine test_wind_enhancement
      real(dp), parameter :: wind_1 = 1d0 + 128d0/2**6, wind_2 = 1d0 + 64d0/4**6
      type(binary_info), pointer :: b
      type(star_info), pointer :: s1, s2

      write (*, '(/,1x,a)') 'check wind enhancement'
      write (*, *) 'Expect 1 + B_wind*min(R/RL, 1/2)^6 when enabled and 1 otherwise.'
      call new_binary(b)
      call new_star(s1)
      call new_star(s2)
      b% anomaly_steps = 2
      allocate(b% theta_co(2), b% time_co(2))
      b% theta_co = [0d0, pi]
      b% time_co = [0d0, 1d0]
      b% eccentricity = 0d0

      b% r = [1d0, 0.75d0]
      b% rl = [2d0, 3d0]
      b% tout_B_wind_1 = 128d0
      b% tout_B_wind_2 = 64d0
      b% point_mass_i = 0
      b% have_star_1 = .true.
      b% have_star_2 = .true.
      b% star_ids = [s1% id, s2% id]
      b% s1 => s1
      b% s2 => s2

      b% do_enhance_wind_1 = .true.
      b% do_enhance_wind_2 = .true.
      call check_wind(b, s1, wind_1, 'star 1 (both enabled)')
      call check_wind(b, s2, wind_2, 'star 2 (both enabled)')

      b% r(1) = 0.75d0*b% rl(1)
      call check_wind(b, s1, wind_1, 'star 1 (saturated)')
      b% r(1) = 1d0

      ! Switching off one wind must not disable the other.
      b% do_enhance_wind_2 = .false.
      call check_wind(b, s1, wind_1, 'star 1 (only star 1 enabled)')
      call check_wind(b, s2, 1d0, 'star 2 (only star 1 enabled)')
      b% do_enhance_wind_1 = .false.
      b% do_enhance_wind_2 = .true.
      call check_wind(b, s1, 1d0, 'star 1 (only star 2 enabled)')
      call check_wind(b, s2, wind_2, 'star 2 (only star 2 enabled)')

      ! Check each wind with a point mass companion.
      b% do_enhance_wind_1 = .true.
      b% do_enhance_wind_2 = .true.
      b% point_mass_i = 2
      b% have_star_1 = .true.
      b% have_star_2 = .false.
      nullify(b% s2)
      call check_wind(b, s1, wind_1, 'star 1 (point mass companion)')

      b% point_mass_i = 1
      b% have_star_1 = .false.
      b% have_star_2 = .true.
      nullify(b% s1)
      b% s2 => s2
      b% star_ids(1) = s2% id  ! a stale ID must not select star 1's wind
      call check_wind(b, s2, wind_2, 'star 2 (point mass companion)')

      deallocate(b% theta_co, b% time_co)
      nullify(b% s2)
      call release_star(s1)
      call release_star(s2)
      call free_binary(b)
   end subroutine test_wind_enhancement


   subroutine check_wind(b, s, expected, which)
      type(binary_info), pointer :: b
      type(star_info), pointer :: s
      real(dp), intent(in) :: expected
      character(len=*), intent(in) :: which
      real(dp), parameter :: mdot = -1d-8*Msun/secyer
      real(dp) :: enhancement
      character(len=64) :: values

      s% mstar_dot = mdot
      call Tout_enhance_wind(b, s)
      enhancement = s% mstar_dot/mdot
      write (values, '(1p,2(a,d20.10))') 'expected ', expected, '   got ', enhancement
      call check_result('wind enhancement, ' // which, abs(enhancement - expected) <= 1d-12, values)
   end subroutine check_wind


   !> Exchange donor and accretor to check that adjust_mdots counts the transferred mass once.
   !! The donor loses the full amount. If the accretor was at the implicit wind limit, it already
   !! received this material. The donor's wind flag should have no effect.
   subroutine test_implicit_wind
      type(binary_info), pointer :: b
      integer :: i, j
      real(dp) :: expected
      character(len=64) :: label

      ! TODO: Check the same decisions in both parts of the evolution loop and on redo (#1166).
      write (*, '(/,1x,a)') 'check conservative mass transfer with opposite implicit wind flags'
      call new_pair(b)
      b% num_tries = 1
      b% mtransfer_rate = saved_mdot
      b% do_j_accretion = .false.
      b% mass_transfer_alpha = 0d0
      b% mass_transfer_beta = 0d0
      b% mass_transfer_delta = 0d0
      do i = 1, 2
         b% d_i = i
         b% a_i = 3-i
         if (i == 2) then
            b% s_donor => b% s2
            b% s_accretor => b% s1
         end if
         do j = 1, 2
            b% s_donor% mstar_dot = 0d0
            b% s_accretor% mstar_dot = 0d0
            b% s1% was_in_implicit_wind_limit = j == 1
            b% s2% was_in_implicit_wind_limit = j == 2
            call adjust_mdots(b)
            expected = merge(0d0, 1d0, j == b% a_i)
            write (label, '(3(a,i0))') 'donor = ', i, ', accretor = ', b% a_i, ', star at wind limit = ', j
            call check_result(trim(label) // ', donor mass loss', b% s_donor% mstar_dot == saved_mdot)
            call check_value(trim(label) // ', accreted fraction added', b% s_accretor% mstar_dot/(-saved_mdot), expected)
         end do
      end do
      call free_pair(b)
   end subroutine test_implicit_wind

end module test_binary_transfer
