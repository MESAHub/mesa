program binary_run
   use binary_lib, only: run1_binary
   use run_star_extras
   use run_binary_extras

   implicit none

   integer :: ierr

   call run1_binary(.true., &
      ! star extras
      extras_controls, &
      ! binary extras
      extras_binary_controls, &
      ierr)

end program binary_run
