module test_binary_photos

   use test_binary_support
   use binary_evolve, only: binary_finish_step, binary_prepare_to_redo, binary_prepare_to_retry
   use binary_photos, only: binary_photo_read, binary_photo_write
   use mod_other_binary_photos, only: default_other_binary_photo_write
   use run_binary_support, only: binary_controls, do_binary_job_controls_after
   implicit none

contains

   !> Check how stellar models are assigned when either component can be a point mass.
   !! Star 2 should get its own initial mass, ID and pointer even when it is the only model loaded.
   !! If star 2 has become the donor, restart should point s_donor to star 2 and s_accretor to star 1.
   subroutine test_restart_stellar_assignments
      use binary_evolve, only: binarydata_init
      type(binary_info), pointer :: b
      type(star_info), pointer :: s1, s2
      integer :: point_mass_i, ierr

      write (*, '(/,1x,a)') 'check stellar assignments on restart'
      do point_mass_i = 0, 2
         call new_binary(b)
         b% m1 = 1d0
         b% m2 = 2d0
         b% photo_digits = 3
         b% point_mass_i = point_mass_i
         b% have_star_1 = point_mass_i /= 1
         b% have_star_2 = point_mass_i /= 2
         b% donor_id = -1
         b% accretor_id = -1

         ! Load the stellar models in order. Star 2 can be the first one loaded.
         if (b% have_star_1) then
            call new_star(s1)
            s1% initial_mass = -1d0
            call binary_controls(s1% id, b% binary_id, ierr)
            if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to load star 1')
         end if
         if (b% have_star_2) then
            call new_star(s2)
            s2% initial_mass = -1d0
            call binary_controls(s2% id, b% binary_id, ierr)
            if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to load star 2')
         end if

         if (point_mass_i == 1) then
            if (associated(b% s1)) call mesa_error(__FILE__, __LINE__, 'point mass assigned to s1')
         else
            if (.not. associated(b% s1, s1)) call mesa_error(__FILE__, __LINE__, 'wrong s1 pointer')
            if (s1% initial_mass /= b% m1) call mesa_error(__FILE__, __LINE__, 'wrong initial mass for star 1')
            if (b% donor_id /= s1% id) call mesa_error(__FILE__, __LINE__, 'wrong donor_id for star 1')
         end if
         if (point_mass_i == 2) then
            if (associated(b% s2)) call mesa_error(__FILE__, __LINE__, 'point mass assigned to s2')
         else
            if (.not. associated(b% s2, s2)) call mesa_error(__FILE__, __LINE__, 'wrong s2 pointer')
            if (s2% initial_mass /= b% m2) call mesa_error(__FILE__, __LINE__, 'wrong initial mass for star 2')
            if (b% accretor_id /= s2% id) call mesa_error(__FILE__, __LINE__, 'wrong accretor_id for star 2')
         end if

         ! Check the donor pointers if star 2 has taken over mass transfer.
         if (point_mass_i == 0) then
            b% job% evolve_both_stars = .true.
            b% d_i = 2
            b% a_i = 1
            call binarydata_init(b, doing_restart=.true.)
            call check_result('star 2 as donor after restart', associated(b% s_donor, s2))
            call check_result('star 1 as accretor after restart', associated(b% s_accretor, s1))
            deallocate(b% theta_co, b% time_co, b% mdot_donor_theta, b% edot_theta, b% e1, b% e2, b% e3)
         end if
         nullify(b% s1, b% s2, b% s_donor, b% s_accretor)
         if (point_mass_i /= 1) call release_star(s1)
         if (point_mass_i /= 2) call release_star(s2)
         call free_binary(b)
      end do
   end subroutine test_restart_stellar_assignments


   !> A redo continues the implicit mass transfer iteration after a photo restart.
   !! Return to model 10 but keep the trial mass transfer rate, change_factor and num_tries.
   subroutine test_restart_redo
      type(binary_info), pointer :: b
      integer :: res

      write (*, '(/,1x,a)') 'check redo after a binary photo restart'
      write (*, *) 'A redo keeps the trial mass transfer rate.'
      call start_trial_step(b)
      res = binary_prepare_to_redo(b)

      if (res /= redo) call mesa_error(__FILE__, __LINE__, 'expected redo')
      call check_saved_model(b, 'redo')
      write (*, '(a55,1pd20.10)') 'mass transfer rate after redo (Msun/yr)', b% mtransfer_rate/(Msun/secyer)
      if (b% num_tries /= 1) call mesa_error(__FILE__, __LINE__, 'redo reset num_tries')
      if (b% mtransfer_rate /= 2*saved_mdot) call mesa_error(__FILE__, __LINE__, 'redo changed trial mdot')
      if (b% change_factor /= 2d0) call mesa_error(__FILE__, __LINE__, 'redo changed trial change_factor')
      call free_binary(b)
   end subroutine test_restart_redo


   !> On retry, start a new implicit mass transfer iteration from the model saved in the photo.
   !! Return to model 10, restore its mass transfer rate and change_factor, and reset num_tries to zero.
   subroutine test_restart_retry
      type(binary_info), pointer :: b
      integer :: res

      write (*, '(/,1x,a)') 'check retry after a binary photo restart'
      write (*, *) 'A retry restores the mass transfer rate from the photo.'
      call start_trial_step(b)
      res = binary_prepare_to_retry(b)

      if (res /= retry) call mesa_error(__FILE__, __LINE__, 'expected retry')
      call check_saved_model(b, 'retry')
      write (*, '(a55,1pd20.10)') 'mass transfer rate after retry (Msun/yr)', b% mtransfer_rate/(Msun/secyer)
      if (b% num_tries /= 0) call mesa_error(__FILE__, __LINE__, 'retry did not reset num_tries')
      if (b% mtransfer_rate /= saved_mdot) call mesa_error(__FILE__, __LINE__, 'retry did not restore mdot')
      if (b% change_factor /= 1.25d0) call mesa_error(__FILE__, __LINE__, 'retry did not restore change_factor')
      call free_binary(b)
   end subroutine test_restart_retry


   !> The photo was written at model 10 before updating the _old values from model 9.
   !! On redo or retry, the separation, age and ixtra(1) should all correspond to model 10.
   subroutine check_saved_model(b, action)
      type(binary_info), pointer :: b
      character(len=*), intent(in) :: action

      if (b% model_number /= 10) call mesa_error(__FILE__, __LINE__, action // ' did not restore model_number')
      if (b% binary_age /= 10d0) call mesa_error(__FILE__, __LINE__, action // ' did not restore binary_age')
      if (b% separation /= 3*Rsun) call mesa_error(__FILE__, __LINE__, action // ' did not restore separation')
      if (b% ixtra(1) /= 10) call mesa_error(__FILE__, __LINE__, action // ' did not restore ixtra')
   end subroutine check_saved_model


   ! TODO: In binary/test_suite, restart an eccentric binary from periodic and termination photos.
   !       Compare both winds, mdot_donor_theta and the change in eccentricity on the first step
   !       with an uninterrupted run (#1177).
   subroutine start_trial_step(b)
      type(binary_info), pointer :: b
      integer :: iounit, ierr

      call new_binary(b)
      call write_test_photo(iounit, with_CE=.false.)
      call read_test_photo(b, iounit, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to read binary photo')
      call check_saved_model(b, 'photo read')
      if (b% mtransfer_rate /= saved_mdot) call mesa_error(__FILE__, __LINE__, 'wrong mdot in photo')
      if (b% change_factor /= 1.25d0) call mesa_error(__FILE__, __LINE__, 'wrong change_factor in photo')
      if (b% binary_age_old /= 9d0) call mesa_error(__FILE__, __LINE__, 'expected previous age in photo')

      ! Finishing a step here would change the saved factor from 1.25 to 2.
      b% doing_first_model_of_run = .false.
      b% implicit_lambda = 1d0
      b% change_factor_fraction = 1d0
      b% min_change_factor = 1d0
      b% max_change_factor = 3d0
      call do_binary_job_controls_after(b% binary_id, b, restart=.true., ierr=ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'binary restart setup failed')
      if (b% change_factor /= 1.25d0) call mesa_error(__FILE__, __LINE__, 'restart changed change_factor')

      b% num_tries = 1
      b% model_number = 11
      b% binary_age = 11d0
      b% separation = 3.01d0*Rsun
      b% ixtra(1) = 11
      b% mtransfer_rate = 2*saved_mdot
      b% change_factor = 2d0
   end subroutine start_trial_step


   !> Change the orbit in binary_job when restarting from a photo.
   !! A retry should return to the orbit requested on restart, P = 5 days and e = 0.25.
   subroutine test_restart_job_changes
      type(binary_info), pointer :: b
      integer :: iounit, ierr, res

      write (*, '(/,1x,a)') 'check that a retry keeps the orbit set in binary_job on restart'
      call new_binary(b)
      call write_test_photo(iounit, with_CE=.false.)
      call read_test_photo(b, iounit, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to read binary photo')
      call new_star(b% s1)
      b% doing_first_model_of_run = .false.
      b% job% change_period_eccentricity = .true.
      b% job% new_period = 5d0
      b% job% new_eccentricity = 0.25d0
      call do_binary_job_controls_after(b% binary_id, b, restart=.true., ierr=ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to change the period on restart')
      call binary_set_period_eccentricity(b% binary_id, 4*secday, 0.2d0, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to set trial orbit')
      res = binary_prepare_to_retry(b)
      if (res /= retry) call mesa_error(__FILE__, __LINE__, 'expected retry')
      call check_value('period on retry (days)', b% period/secday, 5d0)
      call check_value('eccentricity on retry', b% eccentricity, 0.25d0)
      call release_star(b% s1)
      call free_binary(b)
   end subroutine test_restart_job_changes


   !> A reused binary handle may still request a new history file.
   !! Restart should leave open_new_history_file false so the next write appends to the history.
   subroutine test_restart_history
      use binary_evolve, only: binarydata_init
      type(binary_info), pointer :: b
      integer :: iounit, ierr
      character(len=32) :: values

      write (*, '(/,1x,a)') 'check the history append flag on restart'
      ! Set the flag on the previous handle so allocation can clear it.
      call new_binary(b)
      b% open_new_history_file = .true.
      call free_binary(b)

      call new_binary(b)
      call write_test_photo(iounit, with_CE=.false.)
      call read_test_photo(b, iounit, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to read history photo')
      call new_star(b% s1)
      call binarydata_init(b, doing_restart=.true.)
      call do_binary_job_controls_after(b% binary_id, b, restart=.true., ierr=ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to restart binary')
      write (values, '(a,l1)') 'expected F   got ', b% open_new_history_file
      call check_result('open_new_history_file on restart', .not. b% open_new_history_file, values)
      deallocate(b% theta_co, b% time_co, b% mdot_donor_theta, b% edot_theta, b% e1, b% e2, b% e3)
      nullify(b% s_donor)
      call release_star(b% s1)
      call free_binary(b)
   end subroutine test_restart_history


   !> Advance the same eccentric orbit by one step with and without a photo restart.
   !! With the stellar model held fixed, tides should reduce e by the same amount in both cases.
   !! If doing_first_model_of_run is true on restart, binary skips the first orbital update.
   subroutine test_first_orbit_after_restart
      use binary_evolve, only: binarydata_init, binary_evolve_step
      type(binary_info), pointer :: b
      type(star_info), pointer :: s
      real(dp), parameter :: e = 0.2d0
      real(dp) :: de(2)
      integer :: i, iounit, ierr, res

      write (*, '(/,1x,a)') 'check tidal circularization on the first step after a photo restart'
      call new_star(s)
      s% mstar = Msun
      s% photosphere_r = 1d0
      s% omega_avg_surf = 0d0
      s% mstar_dot = 0d0
      s% time_step = 1d0
      s% dt = secyer

      do i = 1, 2
         call new_binary(b)
         b% s1 => s
         b% star_ids(1) = s% id
         b% anomaly_steps = 2
         b% do_tidal_circ = .true.
         b% circ_type_1 = 'Hut_rad'
         b% do_jdot_gr = .false.
         b% do_jdot_ml = .false.
         b% do_jdot_ls = .false.
         b% do_jdot_mb = .false.
         b% mdot_wind_transfer = 0d0
         b% component_mdot = 0d0
         if (i == 1) then
            call set_test_photo_data(b, with_CE=.false.)
            b% s_donor => s
            b% mtransfer_rate = 0d0
            b% doing_first_model_of_run = .false.
            call binary_set_separation_eccentricity(b% binary_id, 5*Rsun, e, ierr)
            if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to set eccentric orbit')
            open(newunit=iounit, status='scratch', form='unformatted')
            call binary_photo_write(b% binary_id, iounit)
            allocate(b% theta_co(2), b% time_co(2))
         else
            call read_test_photo(b, iounit, ierr)
            if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to read eccentric orbit')
            call binarydata_init(b, doing_restart=.true.)
            call do_binary_job_controls_after(b% binary_id, b, restart=.true., ierr=ierr)
            if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to restart eccentric orbit')
         end if

         ! Use the same two phases to isolate the first step flag from the phase grid.
         b% theta_co = [0d0, pi]
         min_binary_period = b% period
         res = binary_evolve_step(b)
         if (res /= keep_going) call mesa_error(__FILE__, __LINE__, 'failed to advance orbit')
         de(i) = b% eccentricity - e
         deallocate(b% theta_co, b% time_co)
         if (i == 2) deallocate(b% mdot_donor_theta, b% edot_theta, b% e1, b% e2, b% e3)
         nullify(b% s1, b% s_donor)
         ! A fresh run can leave the first-model flag set on a released handle.
         if (i == 1) b% doing_first_model_of_run = .true.
         call free_binary(b)
      end do
      if (de(1) >= 0d0) call mesa_error(__FILE__, __LINE__, 'expected tidal circularization')
      write (*, '(1x,a,1pe16.8)') 'change in eccentricity without restart', de(1)
      write (*, '(1x,a,1pe16.8)') 'change in eccentricity after restart  ', de(2)
      call check_value('delta e after restart / uninterrupted delta e', de(2)/de(1), 1d0)
      call release_star(s)
   end subroutine test_first_orbit_after_restart


   !> Resume star 1's first common envelope (CE) episode from a photo.
   !! The CE arrays should be unchanged. Resuming the episode should leave CE_num1 = 1 and CE_num2 = 0.
   subroutine test_CE_restart
      type(binary_info), pointer :: b
      type(star_info), pointer :: donor
      integer :: iounit, ierr
      character(len=32) :: values

      write (*, '(/,1x,a)') 'check restart during a common envelope'
      call new_binary(b)
      call write_test_photo(iounit, with_CE=.true.)
      call read_test_photo(b, iounit, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to read common envelope photo')
      if (.not. associated(b% CE_m)) call mesa_error(__FILE__, __LINE__, 'missing common envelope arrays')

      call new_star(donor)
      b% s1 => donor
      b% s_donor => donor
      b% use_other_CE_init = .false.
      call do_binary_job_controls_after(b% binary_id, b, restart=.true., ierr=ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'common envelope restart failed')

      write (values, '(a,i0)') 'expected 1   got ', b% CE_num1
      call check_result('CE episode count, star 1', b% CE_num1 == 1, values)
      write (values, '(a,i0)') 'expected 0   got ', b% CE_num2
      call check_result('CE episode count, star 2', b% CE_num2 == 0, values)
      call check_result('CE arrays for star 1', b% CE_nz == 1 .and. b% CE_m(1) == Msun .and. &
         all(b% CE_entropy == 1d9) .and. all(b% CE_U_in == 2d47) .and. all(b% CE_U_out == 3d47) .and. &
         all(b% CE_Omega_in == -4d47) .and. all(b% CE_Omega_out == -5d47))

      deallocate(b% CE_m, b% CE_entropy, b% CE_U_in, b% CE_U_out, b% CE_Omega_in, b% CE_Omega_out)
      nullify(b% s1, b% s_donor)
      call release_star(donor)
      call free_binary(b)
   end subroutine test_CE_restart


   !> After detachment CE_flag can be false while CE_init is still true.
   !! Read past the CE arrays so the photo hook reads star 2's mass (2 Msun).
   subroutine test_detached_CE_photo
      type(binary_info), pointer :: b
      integer :: iounit, ierr
      character(len=64) :: values

      write (*, '(/,1x,a)') 'check the photo hook after common envelope detachment'
      call new_binary(b)
      call write_test_photo(iounit, with_CE=.true., detached=.true.)
      b% other_binary_photo_read => read_companion_mass
      call read_test_photo(b, iounit, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to read detached binary photo')

      ! If the reader skips the CE record, the hook reads CE_m(1) instead.
      write (values, '(1p,2(a,e16.8))') 'expected ', b% m(2)/Msun, '   got ', b% xtra(1)/Msun
      call check_result('photo hook, star 2 mass (Msun)', b% xtra(1) == b% m(2), values)
      if (associated(b% CE_m)) then
         deallocate(b% CE_m, b% CE_entropy, b% CE_U_in, b% CE_U_out, b% CE_Omega_in, b% CE_Omega_out)
      end if
      call free_binary(b)
   end subroutine test_detached_CE_photo


   subroutine write_companion_mass(binary_id, iounit)
      integer, intent(in) :: binary_id, iounit
      type(binary_info), pointer :: b
      integer :: ierr

      call binary_ptr(binary_id, b, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'binary_ptr failed')
      write(iounit) b% m(2)
   end subroutine write_companion_mass


   subroutine read_companion_mass(binary_id, iounit, ierr)
      integer, intent(in) :: binary_id, iounit
      integer, intent(out) :: ierr
      type(binary_info), pointer :: b

      call binary_ptr(binary_id, b, ierr)
      if (ierr /= 0) return
      read(iounit, iostat=ierr) b% xtra(1)
   end subroutine read_companion_mass


   !> Check that a short binary state record stops the photo read.
   !! The reader should return a positive I/O error before a later read reaches end of file.
   subroutine test_truncated_binary_photo
      type(binary_info), pointer :: b
      integer :: iounit, ierr

      ! TODO: Use separate photo directories and check that a missing required photo
      !       or a failed save for either star returns an error (#1177).
      write (*, '(/,1x,a)') 'check truncated binary photo (expect error)'
      call new_binary(b)
      call write_test_photo(iounit, with_CE=.false.)

      rewind(iounit)
      read(iounit)  ! skip the version number
      write(iounit) 0d0
      call read_test_photo(b, iounit, ierr)
      if (ierr <= 0) call mesa_error(__FILE__, __LINE__, 'expected a short record error')
      call free_binary(b)
   end subroutine test_truncated_binary_photo


   !> Shorten the CE record in an otherwise valid binary photo.
   !! The reader should return a positive I/O error before the default photo hook can clear ierr.
   subroutine test_truncated_CE_arrays
      type(binary_info), pointer :: b
      integer :: iounit, ierr

      write (*, '(/,1x,a)') 'check truncated common envelope arrays (expect error)'
      call new_binary(b)
      call write_test_photo(iounit, with_CE=.true.)

      backspace(iounit)
      write(iounit) 0d0
      call read_test_photo(b, iounit, ierr)
      if (.not. associated(b% CE_m)) call mesa_error(__FILE__, __LINE__, 'read failed before the CE record')
      if (ierr <= 0) call mesa_error(__FILE__, __LINE__, 'expected a short CE record error')
      deallocate(b% CE_m, b% CE_entropy, b% CE_U_in, b% CE_U_out, b% CE_Omega_in, b% CE_Omega_out)
      call free_binary(b)
   end subroutine test_truncated_CE_arrays


   subroutine read_test_photo(b, iounit, ierr)
      type(binary_info), pointer :: b
      integer, intent(in) :: iounit
      integer, intent(out) :: ierr
      integer :: version

      ! TODO: Check that a restart restores the binary history columns and rejects changes
      !       when appending to an existing history file (#1177).

      ! binary_load_photo reads the version before calling binary_photo_read.
      rewind(iounit)
      read(iounit) version
      if (version /= star_def_version) call mesa_error(__FILE__, __LINE__, 'wrong binary photo version')
      ! A reused binary handle can still contain the previous test's values.
      b% model_number = -1
      b% binary_age = -1d0
      b% binary_age_old = -1d0
      b% separation = -1d0
      b% mtransfer_rate = 0d0
      b% change_factor = 0d0
      b% ixtra = -1
      nullify(b% CE_m, b% CE_entropy, b% CE_U_in, b% CE_U_out, b% CE_Omega_in, b% CE_Omega_out)
      call binary_photo_read(b% binary_id, iounit, ierr)
      close(iounit)
   end subroutine read_test_photo


   ! Most restart tests use the same termination photo, so write it in one place.
   subroutine write_test_photo(iounit, with_CE, detached)
      integer, intent(out) :: iounit
      logical, intent(in) :: with_CE
      logical, intent(in), optional :: detached
      type(binary_info), pointer :: b

      ! Use a separate binary so the reader cannot inherit the writer's state.
      call new_binary(b)
      call set_test_photo_data(b, with_CE)
      if (present(detached)) then
         b% CE_flag = .not. detached
         if (detached) b% other_binary_photo_write => write_companion_mass
      end if
      open(newunit=iounit, status='scratch', form='unformatted')
      call binary_photo_write(b% binary_id, iounit)
      if (with_CE) deallocate(b% CE_m, b% CE_entropy, b% CE_U_in, b% CE_U_out, b% CE_Omega_in, b% CE_Omega_out)
      call free_binary(b)
   end subroutine write_test_photo


   subroutine set_test_photo_data(b, with_CE)
      type(binary_info), pointer :: b
      logical, intent(in) :: with_CE
      integer :: ierr, res

      b% have_star_1 = .true.
      b% have_star_2 = .false.
      b% d_i = 1
      b% a_i = 2
      b% point_mass_i = 2
      b% m = [1d0, 2d0]*Msun
      b% r = [Rsun, 0d0]
      b% eq_initial_bh_mass = b% m(2)
      b% min_binary_separation = 3d0*Rsun
      b% dt = 1d0
      b% max_timestep = 10d0
      b% dt_why_reason = b_Tlim_roche
      b% env = [1d0, 0d0]
      b% using_jdot_mb = .false.
      b% ignore_rlof_flag = .false.
      b% model_twins_flag = .false.

      ! The photo includes the CE scalars even when there is no common envelope.
      b% CE_flag = with_CE
      b% CE_init = with_CE
      b% CE_nz = 0
      b% CE_initial_radius = 0d0
      b% CE_initial_separation = 0d0
      b% CE_initial_Mdonor = 0d0
      b% CE_initial_Maccretor = 0d0
      b% CE_initial_age = 0d0
      b% CE_initial_model_number = 0d0
      b% CE_b_initial_age = 0d0
      b% CE_b_initial_model_number = 0d0
      b% CE_num1 = merge(1, 0, with_CE)
      b% CE_num2 = 0
      b% CE_lambda1 = 0d0
      b% CE_lambda2 = 0d0
      b% CE_Ebind1 = 0d0
      b% CE_Ebind2 = 0d0
      b% CE_years_detached = 0d0

      b% ixtra = 0
      b% xtra = 0d0
      b% lxtra = .false.
      b% generations = 2
      nullify(b% binary_history_column_spec)
      b% number_of_binary_history_columns = 0
      b% model_number_of_binary_history_values = 0
      b% need_to_set_binary_history_names_etc = .false.
      b% other_binary_photo_write => default_other_binary_photo_write

      ! Finish model 9, then save model 10 at termination before updating _old.
      b% doing_first_model_of_run = .true.
      b% model_number = 9
      b% binary_age = 9d0
      b% ixtra(1) = 9
      b% mtransfer_rate = 0.5d0*saved_mdot
      b% change_factor = 1d0
      call binary_set_separation_eccentricity(b% binary_id, 4*Rsun, 0d0, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to set previous orbit')
      res = binary_finish_step(b)
      if (res /= keep_going) call mesa_error(__FILE__, __LINE__, 'failed to finish previous model')

      b% model_number = 10
      b% binary_age = 10d0
      b% ixtra(1) = 10
      b% mtransfer_rate = saved_mdot
      b% change_factor = 1.25d0
      call binary_set_separation_eccentricity(b% binary_id, 3*Rsun, 0d0, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to set saved orbit')

      if (with_CE) then
         b% CE_nz = 1
         allocate(b% CE_m(1), b% CE_entropy(4), b% CE_U_in(4), b% CE_U_out(4), &
            b% CE_Omega_in(4), b% CE_Omega_out(4))
         b% CE_m = Msun
         b% CE_entropy = 1d9
         b% CE_U_in = 2d47
         b% CE_U_out = 3d47
         b% CE_Omega_in = -4d47
         b% CE_Omega_out = -5d47
      end if
   end subroutine set_test_photo_data


end module test_binary_photos
