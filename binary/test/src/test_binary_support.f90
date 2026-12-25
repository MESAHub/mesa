module test_binary_support

   use binary_lib
   use binary_def
   use binary_private_def, only: alloc_binary, free_binary
   use star_def
   use star_lib
   use const_def
   use math_lib
   use utils_lib, only: mesa_error, is_bad
   implicit none

   real(dp), parameter :: saved_mdot = -1d-8*Msun/secyer
   integer :: num_failed = 0

contains

   ! Report all failed checks before stopping. Setup errors are fatal.
   subroutine check_result(label, passed, values)
      character(len=*), intent(in) :: label
      logical, intent(in) :: passed
      character(len=*), optional, intent(in) :: values
      character(len=:), allocatable :: message

      if (passed .and. .not. present(values)) return
      message = label
      if (present(values)) message = message // '   ' // trim(values)
      if (.not. passed) then
         message = 'FAIL  ' // message
         num_failed = num_failed + 1
      end if
      write (*, '(1x,a)') message
   end subroutine check_result


   subroutine check_value(label, actual, expected)
      character(len=*), intent(in) :: label
      real(dp), intent(in) :: actual, expected
      logical :: passed
      character(len=64) :: values

      write (values, '(1p,2(a,e16.8))') 'expected ', expected, '   got ', actual
      passed = .not. is_bad(actual)
      if (passed) passed = abs(actual - expected) <= 1d-12*max(1d0, abs(expected))
      call check_result(label, passed, values)
   end subroutine check_value


   subroutine new_binary(b)
      use binary_ctrls_io, only: set_default_binary_controls, store_binary_controls, log_directory, photo_directory
      use binary_job_ctrls_io, only: set_default_binary_job_controls, store_binary_job_controls
      use mod_other_binary_photos, only: default_other_binary_photo_read
      type(binary_info), pointer :: b
      integer :: binary_id, ierr

      binary_id = alloc_binary(ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'alloc_binary failed')
      call binary_ptr(binary_id, b, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'binary_ptr failed')
      nullify(b% s1, b% s2, b% s_donor, b% s_accretor)
      b% extra_binary_terminal_iounit = 0

      ! A reused binary handle can still have the previous test's controls.
      call set_default_binary_controls
      log_directory = '.'
      photo_directory = '.'
      call store_binary_controls(b)
      call set_default_binary_job_controls
      call store_binary_job_controls(b)
      b% other_binary_photo_read => default_other_binary_photo_read
   end subroutine new_binary


   subroutine new_star(s)
      type(star_info), pointer :: s
      integer :: id, ierr

      call alloc_star(id, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'alloc_star failed')
      call star_ptr(id, s, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'star_ptr failed')
   end subroutine new_star


   subroutine release_star(s)
      type(star_info), pointer :: s
      integer :: id, ierr

      id = s% id
      nullify(s)
      call free_star(id, ierr)
      nullify(s)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'free_star failed')
   end subroutine release_star


   ! Two identical nonrotating stars. Tests that distinguish them change one input at a time.
   subroutine new_pair(b)
      type(binary_info), pointer :: b
      integer :: ierr

      call new_binary(b)
      call new_star(b% s1)
      call new_star(b% s2)
      b% have_star_1 = .true.
      b% have_star_2 = .true.
      b% star_ids = [b% s1% id, b% s2% id]
      b% job% evolve_both_stars = .true.
      b% point_mass_i = 0
      b% model_twins_flag = .false.
      b% CE_flag = .false.
      b% CE_init = .false.
      b% d_i = 1
      b% a_i = 2
      b% s_donor => b% s1
      b% s_accretor => b% s2
      b% m1 = 1d0
      b% m2 = 1d0
      b% m = Msun
      b% r = Rsun
      b% s1% mstar = Msun
      b% s2% mstar = Msun
      b% s1% photosphere_r = 1d0
      b% s2% photosphere_r = 1d0
      b% s1% omega_avg_surf = 0d0
      b% s2% omega_avg_surf = 0d0
      call binary_set_separation_eccentricity(b% binary_id, 10*Rsun, 0.25d0, ierr)
      if (ierr /= 0) call mesa_error(__FILE__, __LINE__, 'failed to set orbit')
   end subroutine new_pair


   subroutine free_pair(b)
      type(binary_info), pointer :: b

      nullify(b% s_donor, b% s_accretor)
      call release_star(b% s1)
      call release_star(b% s2)
      nullify(b% s1, b% s2)
      call free_binary(b)
   end subroutine free_pair

end module test_binary_support
