module test_binary_mod

   use binary_lib
   use binary_evolve, only: binary_set_old_to_current, binary_prepare_to_redo, binary_prepare_to_retry
   use binary_photos, only: binary_photo_read
   use run_binary_support, only: binary_controls
   use binary_timestep, only: binary_pick_next_timestep
   use binary_wind, only: Tout_enhance_wind
   use binary_def
   use binary_private_def
   use star_def
   use star_lib
   use const_def
   use math_lib
   use utils_lib, only: mesa_error
   implicit none

contains

   subroutine do_test
      integer :: binary_id, id, id2, ierr, res, point_mass_i, iounit
      real(dp), parameter :: mdot = -1d-8*Msun/secyer
      real(dp) :: fL2
      type(binary_info), pointer :: b
      type(star_info), pointer :: s, s2

      include 'formats'

      call math_init  ! we need this for exp10

      write (*, *) 'check time_delta_coeff behavior'
      binary_id = alloc_binary(ierr)
      call binary_ptr(binary_id, b, ierr)
      call alloc_star(id, ierr)
      call star_ptr(id, s, ierr)
      b%s_donor => s  ! set donor star
      b%d_i = 1
      b%a_i = 2
      b%point_mass_i = 1  ! no second star
      b%rl_relative_gap_old(2) = 0d0
      b%rl_relative_gap(2) = 0d0

      b%max_timestep = 10d0  ! current max timestep
      s%time_step = 10d0  ! current time step

      ! these are dummy vals so function doesn't give nans
      s%star_mass = 1d0
      s%he_core_mass = 1d0
      b%mtransfer_rate = 0d0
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

      ! test for rl
      b%rl_relative_gap_old(b%d_i) = -0.102d0
      b%rl_relative_gap(b%d_i) = -0.100d0  ! so change = -2d-3
      b%fr = 1d-2
      b%fr_limit = 1d-2
      b%fr_dt_limit = 0d0
      b%fr_hard = -1d0
      b%ignore_hard_limits_this_step = .true.

      b%dt_softening_factor = 0d0  ! no softening
      b%time_delta_coeff = 1d0
      ! rel change is 2d-2 so timestep should be cut in half
      ! max(rel_change, fr_limit) / fr = 2d0 = cut factor
      res = binary_pick_next_timestep(b)

      write (*, 1) 'b% max_timestep / secyer', b%max_timestep/secyer  ! should be 5

      b%max_timestep = 10d0
      b%time_delta_coeff = 0.5d0
      ! now fr is effectively 0.5d-2, so timestep cut in 4 this time
      res = binary_pick_next_timestep(b)

      write (*, 1) 'b% max_timestep / secyer', b%max_timestep/secyer  ! should be 2.5

      ! Test accretion disk functions
      write (*, *) 'check L2_mass_loss_fraction behavior'

      fL2 = binary_L2_mass_loss_fraction(20.0_dp, 10.0_dp, 0.001_dp, 2.0_dp, 0.1_dp, 1.3_dp/2.4_dp, ierr)

      write (*, 1) 'fL2', fL2  ! should be ~0.9

      fL2 = binary_L2_mass_loss_fraction(20.0_dp, 10.0_dp, 0.0001_dp, 2.0_dp, 0.1_dp, 1.3_dp/2.4_dp, ierr)

      write (*, 1) 'fL2', fL2  ! should be ~0.2

      fL2 = binary_L2_mass_loss_fraction(20.0_dp, 18.0_dp, 0.0_dp, 304.0_dp, 0.1_dp, 0.64_dp, ierr)

      write (*, 1) 'fL2', fL2  ! should be 0.0

      write (*, *) 'check stellar assignments on restart'
      b% m1 = 1d0
      b% m2 = 2d0
      b% photo_digits = 3
      do point_mass_i = 1, 2
         nullify(b% s1, b% s2)
         b% point_mass_i = point_mass_i
         b% have_star_1 = point_mass_i /= 1
         b% have_star_2 = point_mass_i /= 2
         b% donor_id = -1
         b% accretor_id = -1
         call binary_controls(id, binary_id, ierr)
         if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'binary_controls failed')
         if (b% have_star_1) then
            if (.not. associated(b% s1, s) .or. associated(b% s2) .or. s% initial_mass /= b% m1) &
               call mesa_error(__FILE__, __LINE__, 'wrong star 1 assignment')
         else
            if (.not. associated(b% s2, s) .or. associated(b% s1) .or. s% initial_mass /= b% m2) &
               call mesa_error(__FILE__, __LINE__, 'wrong star 2 assignment')
         end if
      end do

      write (*, *) 'check wind enhancement'
      ! At R/RL = 1/2 the wind enhancement factor is 1 + B_wind/64.
      call alloc_star(id2, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to allocate star 2')
      call star_ptr(id2, s2, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to get star 2')
      b% anomaly_steps = 2
      allocate(b% theta_co(2), b% time_co(2))
      b% theta_co = [0d0, pi]
      b% time_co = [0d0, 1d0]
      b% eccentricity = 0d0
      b% r = 1d0
      b% rl = 2d0
      b% do_enhance_wind_1 = .true.
      b% do_enhance_wind_2 = .true.
      b% tout_B_wind_1 = 128d0
      b% tout_B_wind_2 = 64d0

      ! Check that each star uses its own wind controls whether its companion
      ! is a stellar model or a point mass.
      do point_mass_i = 0, 2
         b% point_mass_i = point_mass_i
         b% have_star_1 = point_mass_i /= 1
         b% have_star_2 = point_mass_i /= 2
         b% star_ids = [id, id2]
         b% s1 => s
         b% s2 => s2
         if (.not. b% have_star_1) then
            nullify(b% s1)
            b% star_ids(1) = id2  ! a stale ID must not select star 1's wind
         end if
         if (.not. b% have_star_2) nullify(b% s2)

         if (b% have_star_1) then
            s% mstar_dot = -1d0
            call Tout_enhance_wind(b, s)
            if (abs(s% mstar_dot + 3d0) > 1d-12) call mesa_error(__FILE__, __LINE__, 'wrong wind for star 1')
         end if
         if (b% have_star_2) then
            s2% mstar_dot = -1d0
            call Tout_enhance_wind(b, s2)
            if (abs(s2% mstar_dot + 2d0) > 1d-12) call mesa_error(__FILE__, __LINE__, 'wrong wind for star 2')
         end if
      end do
      deallocate(b% theta_co, b% time_co)
      nullify(b% s1, b% s2, s2)
      call free_star(id2, ierr)

      write (*, *) 'check retry and redo on restart'
      b% m = [b% m1, b% m2]*Msun
      b% r = [Rsun, 0d0]
      call binary_set_separation_eccentricity(binary_id, 3*Rsun, 0d0, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to set binary orbit')
      b% model_number = 10
      b% dt = 1d0
      b% env = [1d0, 0d0]
      b% using_jdot_mb = .false.
      b% ignore_rlof_flag = .false.
      b% model_twins_flag = .false.
      b% CE_flag = .false.
      b% CE_init = .false.
      b% CE_num1 = 0
      b% CE_num2 = 0
      b% CE_lambda1 = 0d0
      b% CE_lambda2 = 0d0
      b% CE_Ebind1 = 0d0
      b% CE_Ebind2 = 0d0
      b% CE_years_detached = 0d0
      b% ixtra = 0
      b% xtra = 0d0
      b% lxtra = .false.

      ! A photo saved at termination can have stale _old values.
      b% binary_age_old = 9d0
      b% binary_age = 10d0
      b% mtransfer_rate = mdot
      b% change_factor = 1.25d0
      call binary_set_old_to_current(b)

      ! Keep the trial mdot on redo and restore the saved mdot on retry.
      b% num_tries = 1
      b% binary_age = 11d0
      b% separation = 3.01d0*Rsun
      b% mtransfer_rate = 2*mdot
      res = binary_prepare_to_redo(b)
      if (res /= redo .or. b% binary_age /= 10d0 .or. b% separation /= 3*Rsun .or. &
          b% mtransfer_rate /= 2*mdot .or. b% change_factor /= 1.25d0) &
         call mesa_error(__FILE__, __LINE__, 'wrong state after redo')

      b% binary_age = 11d0
      b% separation = 3.01d0*Rsun
      b% change_factor = 2d0
      res = binary_prepare_to_retry(b)
      if (res /= retry .or. b% binary_age /= 10d0 .or. b% separation /= 3*Rsun .or. &
          b% mtransfer_rate /= mdot .or. b% change_factor /= 1.25d0) &
         call mesa_error(__FILE__, __LINE__, 'wrong state after retry')

      write (*, *) 'check truncated binary photo (expect error)'
      ! The next read would return EOF.
      open(newunit=iounit, status='scratch', form='unformatted')
      write(iounit) 0d0
      rewind(iounit)
      call binary_photo_read(binary_id, iounit, ierr)
      close(iounit)
      if (ierr <= 0) call mesa_error(__FILE__, __LINE__, 'expected a short record error')

      write (*, '(a)') 'done'

   end subroutine do_test

end module test_binary_mod

program test_binary
   use test_binary_mod
   implicit none
   call do_test
end program test_binary
