! ***********************************************************************
!
!   Copyright (C) 2010  Bill Paxton
!
!   This program is free software: you can redistribute it and/or modify
!   it under the terms of the GNU Lesser General Public License
!   as published by the Free Software Foundation,
!   either version 3 of the License, or (at your option) any later version.
!
!   This program is distributed in the hope that it will be useful,
!   but WITHOUT ANY WARRANTY; without even the implied warranty of
!   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
!   See the GNU Lesser General Public License for more details.
!
!   You should have received a copy of the GNU Lesser General Public License
!   along with this program. If not, see <https://www.gnu.org/licenses/>.
!
! ***********************************************************************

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
