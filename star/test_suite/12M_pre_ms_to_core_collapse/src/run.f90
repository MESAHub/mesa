program run

   use run_star_support, only: do_read_star_job, run1_star
   use run_star_extras, only: extras_controls
   use star_lib, only: starlib_shutdown

   implicit none

   ! id and restart are technically intent(inout), but are not actually read in this case
   integer :: ierr, id
   logical :: restart
   character(len=32) :: inlist_fname

   ierr = 0
   inlist_fname = 'inlist'

   call do_read_star_job(inlist_fname, ierr)
   if (ierr /= 0) stop 1

   call run1_star( &
      .true., &
      .true., &
      .true., &
      id, restart, &
      extras_controls, &
      ierr, &
      inlist_fname)

   call starlib_shutdown
end program run
