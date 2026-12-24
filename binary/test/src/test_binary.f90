! Ideally, binary/test should cover most public functions and wrappers in binary_lib
! and catch errors in photo restarts before they affect binary evolution.

program test_binary

   use test_binary_support
   use test_binary_orbit
   use test_binary_transfer
   use test_binary_photos
   implicit none

   call math_init  ! we need this for exp10

   write (*, '(a)') 'Orbits and tides'
   call test_set_separation_eccentricity
   call test_set_period_eccentricity
   call test_roche_lobe
   call test_radiative_damping
   call test_tidal_circularization('Hut_rad')
   call test_tidal_circularization('Hut_conv')

   write (*, '(/,a)') 'Mass transfer and winds'
   call test_time_delta_coeff
   call test_L2_mass_loss_fraction
   call test_point_mass_accretion
   call test_accreted_material_j
   call test_wind_transfer
   call test_wind_enhancement
   call test_implicit_wind

   write (*, '(/,a)') 'Orbit averaging'
   call test_constant_wind
   call test_orbital_phases
   call test_orbit_change
   call test_eccentric_retry

   write (*, '(/,a)') 'Photo restarts'
   call test_restart_stellar_assignments
   call test_restart_redo
   call test_restart_retry
   call test_restart_job_changes
   call test_restart_history
   call test_first_orbit_after_restart
   call test_CE_restart
   call test_detached_CE_photo
   call test_truncated_binary_photo
   call test_truncated_CE_arrays

   if (num_failed > 0) then
      write (*, '(/,a,i0)') 'Failed checks = ', num_failed
      call mesa_error(__FILE__, __LINE__, 'binary checks failed')
   end if
   write (*, '(/,a)') 'done'

end program test_binary
