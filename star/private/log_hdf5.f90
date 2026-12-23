! ***********************************************************************
!
!   Copyright (C) 2026  The MESA Team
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

module log_hdf5

   ! low-level support for writing the history and profile logs as HDF5
   ! (log_file_format = 'hdf5'). history.f90 and profile.f90 decide what to write;
   ! this module only knows about the file layout:
   !
   !    data           float64 [rows, columns]  (history rows or profile zones)
   !    column_names   string  [columns]
   !    column_is_int  int32   [columns]        (1 for columns holding integers)
   !
   ! plus the header items, as attributes of the root group.
   !
   ! The dimensions are given as seen from C or python; they are reversed in Fortran.

   use star_private_def, only: star_info
   use const_def, only: dp, strlen
   use utils_lib, only: StrLowCase, mv
   use hdf5

   implicit none

   private
   public :: log_hdf5_t
   public :: valid_log_file_format
   public :: use_hdf5_logs
   public :: log_file_name
   public :: can_append_hdf5_log
   public :: move_hdf5_log_aside

   ! ierr is sticky: after a failure the remaining calls do nothing,
   ! so callers only need to check the value returned by close.
   !
   ! Do not call other MESA or user routines between create/open and close.
   ! They may use ForUM, which shuts down the HDF5 library (and with it
   ! any file that is still open here) when it is done with its last file.
   type :: log_hdf5_t
      private
      integer(HID_T) :: file_id = -1
      logical :: is_open = .false.
      integer :: ierr = 0
   contains
      procedure :: create => create_log
      procedure :: open => open_log
      procedure :: close => close_log
      procedure :: write_columns
      procedure :: write_table
      procedure :: create_growing_table
      procedure :: append_row
      procedure, private :: write_attr_dbl
      procedure, private :: write_attr_int
      procedure, private :: write_attr_str
      generic :: write_attr => write_attr_dbl, write_attr_int, write_attr_str
   end type log_hdf5_t

   character (len=*), parameter :: data_name = 'data'

   ! approximate size of one chunk of a growing table
   integer, parameter :: chunk_bytes = 65536

contains

   logical function valid_log_file_format(format)
      character (len=*), intent(in) :: format
      select case (trim(StrLowCase(format)))
      case ('ascii', 'hdf5', 'h5')
         valid_log_file_format = .true.
      case default
         valid_log_file_format = .false.
      end select
   end function valid_log_file_format


   logical function use_hdf5_logs(s)
      type (star_info), intent(in) :: s
      select case (trim(StrLowCase(s% log_file_format)))
      case ('hdf5', 'h5')
         use_hdf5_logs = .true.
      case default
         use_hdf5_logs = .false.
      end select
   end function use_hdf5_logs


   ! name of the file actually written for a log called name in the controls.
   ! with HDF5 logs, a trailing '.data' becomes '.h5', and
   ! '.h5' is appended to names with some other ending.
   function log_file_name(s, name) result(file_name)
      type (star_info), intent(in) :: s
      character (len=*), intent(in) :: name
      character (len=strlen) :: file_name
      integer :: n
      file_name = name
      if (.not. use_hdf5_logs(s)) return
      n = len_trim(name)
      if (n >= 3) then
         if (name(n-2:n) == '.h5') return
      end if
      if (n >= 5) then
         if (name(n-4:n) == '.data') n = n - 5
      end if
      file_name = name(1:n) // '.h5'
   end function log_file_name


   ! true if file_name is an HDF5 log whose table has num_cols columns.
   ! false if, for example, the run was killed in the middle of a write.
   logical function can_append_hdf5_log(file_name, num_cols)
      character (len=*), intent(in) :: file_name
      integer, intent(in) :: num_cols
      type (log_hdf5_t) :: h5
      integer(HID_T) :: dset_id
      integer(HSIZE_T) :: dims(2)
      integer :: ierr

      can_append_hdf5_log = .false.
      call h5open_f(ierr)
      if (ierr /= 0) return
      call h5eset_auto_f(0, ierr)  ! failing is fine here, so no HDF5 messages
      call h5% open(file_name)
      if (h5% ierr == 0) then
         call open_table(h5% file_id, dset_id, dims, ierr)
         if (ierr == 0) then
            can_append_hdf5_log = (dims(1) == int(num_cols, HSIZE_T))
            call h5dclose_f(dset_id, ierr)
         end if
      end if
      call h5% close(ierr)
      if (ierr /= 0) can_append_hdf5_log = .false.
      call h5eset_auto_f(1, ierr)
   end function can_append_hdf5_log


   ! rename a log that cannot be appended to, rather than overwriting it
   subroutine move_hdf5_log_aside(file_name, model_number)
      character (len=*), intent(in) :: file_name
      integer, intent(in) :: model_number
      character (len=strlen) :: new_name
      write(new_name, '(a,i0)') trim(file_name) // '.before_model_', model_number
      write(*,'(a)') 'WARNING: cannot append to ' // trim(file_name) // &
         ' (damaged, or the number of columns has changed).'
      write(*,'(a)') 'It is now ' // trim(new_name) // ', and a new file is started.'
      call mv(file_name, new_name)
   end subroutine move_hdf5_log_aside


   ! create a file, replacing any existing one
   subroutine create_log(self, file_name)
      class (log_hdf5_t), intent(inout) :: self
      character (len=*), intent(in) :: file_name
      integer(HID_T) :: fcpl_id, fapl_id
      integer :: ierr

      call h5open_f(self% ierr)
      if (self% ierr /= 0) return

      ! keep the header items in the order in which they are written
      call h5pcreate_f(H5P_FILE_CREATE_F, fcpl_id, self% ierr)
      if (self% ierr /= 0) return
      call h5pset_attr_creation_order_f(fcpl_id, &
         ior(H5P_CRT_ORDER_TRACKED_F, H5P_CRT_ORDER_INDEXED_F), self% ierr)
      if (self% ierr == 0) call create_access_plist(fapl_id, self% ierr)
      if (self% ierr == 0) then
         call h5fcreate_f(trim(file_name), H5F_ACC_TRUNC_F, self% file_id, self% ierr, &
            creation_prp=fcpl_id, access_prp=fapl_id)
         self% is_open = (self% ierr == 0)
         call h5pclose_f(fapl_id, ierr)
      end if
      call h5pclose_f(fcpl_id, ierr)
   end subroutine create_log


   ! open an existing file for appending
   subroutine open_log(self, file_name)
      class (log_hdf5_t), intent(inout) :: self
      character (len=*), intent(in) :: file_name
      integer(HID_T) :: fapl_id
      integer :: ierr

      call h5open_f(self% ierr)
      if (self% ierr /= 0) return
      call create_access_plist(fapl_id, self% ierr)
      if (self% ierr /= 0) return
      call h5fopen_f(trim(file_name), H5F_ACC_RDWR_F, self% file_id, self% ierr, &
         access_prp=fapl_id)
      self% is_open = (self% ierr == 0)
      call h5pclose_f(fapl_id, ierr)
   end subroutine open_log


   ! without this, the run could not write to a log
   ! while, for example, a plotting script is reading it
   subroutine create_access_plist(fapl_id, ierr)
      integer(HID_T), intent(out) :: fapl_id
      integer, intent(out) :: ierr
      integer :: ierr2
      call h5pcreate_f(H5P_FILE_ACCESS_F, fapl_id, ierr)
      if (ierr /= 0) return
      call h5pset_file_locking_f(fapl_id, .false., .true., ierr)
      if (ierr /= 0) call h5pclose_f(fapl_id, ierr2)
   end subroutine create_access_plist


   ! ierr /= 0 if this or any of the previous calls failed
   subroutine close_log(self, ierr)
      class (log_hdf5_t), intent(inout) :: self
      integer, intent(out) :: ierr
      if (self% is_open) then
         call h5fclose_f(self% file_id, ierr)
         if (self% ierr == 0) self% ierr = ierr
         self% is_open = .false.
      end if
      ierr = self% ierr
   end subroutine close_log


   subroutine write_columns(self, names, is_int)
      class (log_hdf5_t), intent(inout) :: self
      character (len=*), intent(in) :: names(:)
      logical, intent(in) :: is_int(:)
      integer(HID_T) :: space_id, dset_id, type_id
      integer(HSIZE_T) :: dims(1)
      character (len=:), allocatable :: buf(:)
      integer, allocatable :: int_flags(:)
      integer :: width, j, n, ierr

      if (self% ierr /= 0) return

      n = size(names)
      width = max(1, maxval(len_trim(names)))
      allocate(character(len=width) :: buf(n))
      allocate(int_flags(n))
      do j = 1, n
         buf(j) = null_padded(names(j), width)
         int_flags(j) = merge(1, 0, is_int(j))
      end do
      dims(1) = n

      call h5screate_simple_f(1, dims, space_id, self% ierr)
      if (self% ierr /= 0) return

      call create_string_type(width, type_id, self% ierr)
      if (self% ierr == 0) then
         call h5dcreate_f(self% file_id, 'column_names', type_id, space_id, dset_id, self% ierr)
         if (self% ierr == 0) then
            call h5dwrite_f(dset_id, type_id, buf, dims, self% ierr)
            call h5dclose_f(dset_id, ierr)
         end if
         call h5tclose_f(type_id, ierr)
      end if

      if (self% ierr == 0) call h5dcreate_f( &
         self% file_id, 'column_is_int', H5T_STD_I32LE, space_id, dset_id, self% ierr)
      if (self% ierr == 0) then
         call h5dwrite_f(dset_id, H5T_NATIVE_INTEGER, int_flags, dims, self% ierr)
         call h5dclose_f(dset_id, ierr)
      end if

      call h5sclose_f(space_id, ierr)
   end subroutine write_columns


   ! write a complete table
   subroutine write_table(self, vals)
      class (log_hdf5_t), intent(inout) :: self
      real(dp), intent(in) :: vals(:,:)  ! (columns, rows)
      integer(HID_T) :: space_id, dset_id
      integer(HSIZE_T) :: dims(2)
      integer :: ierr

      if (self% ierr /= 0) return
      dims = shape(vals)
      call h5screate_simple_f(2, dims, space_id, self% ierr)
      if (self% ierr /= 0) return
      call h5dcreate_f(self% file_id, data_name, H5T_IEEE_F64LE, space_id, dset_id, self% ierr)
      if (self% ierr == 0) then
         call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, vals, dims, self% ierr)
         call h5dclose_f(dset_id, ierr)
      end if
      call h5sclose_f(space_id, ierr)
   end subroutine write_table


   ! create a table without any rows, to be filled by append_row
   subroutine create_growing_table(self, num_cols)
      class (log_hdf5_t), intent(inout) :: self
      integer, intent(in) :: num_cols
      integer(HID_T) :: space_id, dset_id, dcpl_id
      integer(HSIZE_T) :: dims(2), max_dims(2), chunk_dims(2)
      integer :: ierr

      if (self% ierr /= 0) return
      dims = [int(num_cols, HSIZE_T), 0_HSIZE_T]
      max_dims = [int(num_cols, HSIZE_T), H5S_UNLIMITED_F]
      chunk_dims = [int(num_cols, HSIZE_T), int(max(1, chunk_bytes/(8*num_cols)), HSIZE_T)]

      call h5screate_simple_f(2, dims, space_id, self% ierr, max_dims)
      if (self% ierr /= 0) return
      call h5pcreate_f(H5P_DATASET_CREATE_F, dcpl_id, self% ierr)
      if (self% ierr == 0) then
         call h5pset_chunk_f(dcpl_id, 2, chunk_dims, self% ierr)
         if (self% ierr == 0) call h5dcreate_f(self% file_id, data_name, &
            H5T_IEEE_F64LE, space_id, dset_id, self% ierr, dcpl_id=dcpl_id)
         if (self% ierr == 0) call h5dclose_f(dset_id, self% ierr)
         call h5pclose_f(dcpl_id, ierr)
      end if
      call h5sclose_f(space_id, ierr)
   end subroutine create_growing_table


   subroutine append_row(self, vals)
      class (log_hdf5_t), intent(inout) :: self
      real(dp), intent(in) :: vals(:)
      integer(HID_T) :: dset_id, file_space_id, mem_space_id
      integer(HSIZE_T) :: dims(2), start(2), count(2)
      integer :: ierr

      if (self% ierr /= 0) return
      call open_table(self% file_id, dset_id, dims, self% ierr)
      if (self% ierr /= 0) return

      start = [0_HSIZE_T, dims(2)]
      count = [int(size(vals), HSIZE_T), 1_HSIZE_T]
      dims(2) = dims(2) + 1

      if (dims(1) /= count(1)) self% ierr = -1
      if (self% ierr == 0) call h5dset_extent_f(dset_id, dims, self% ierr)
      if (self% ierr == 0) call h5dget_space_f(dset_id, file_space_id, self% ierr)
      if (self% ierr == 0) then
         call h5sselect_hyperslab_f(file_space_id, H5S_SELECT_SET_F, start, count, self% ierr)
         if (self% ierr == 0) call h5screate_simple_f(2, count, mem_space_id, self% ierr)
         if (self% ierr == 0) then
            call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, vals, count, self% ierr, &
               mem_space_id=mem_space_id, file_space_id=file_space_id)
            call h5sclose_f(mem_space_id, ierr)
         end if
         call h5sclose_f(file_space_id, ierr)
      end if
      call h5dclose_f(dset_id, ierr)
      if (self% ierr == 0) self% ierr = ierr
   end subroutine append_row


   subroutine open_table(file_id, dset_id, dims, ierr)
      integer(HID_T), intent(in) :: file_id
      integer(HID_T), intent(out) :: dset_id
      integer(HSIZE_T), intent(out) :: dims(2)
      integer, intent(out) :: ierr
      integer(HID_T) :: space_id
      integer(HSIZE_T) :: max_dims(2)
      integer :: rank, ierr2

      dims = 0
      call h5dopen_f(file_id, data_name, dset_id, ierr)
      if (ierr /= 0) return
      call h5dget_space_f(dset_id, space_id, ierr)
      if (ierr == 0) then
         call h5sget_simple_extent_ndims_f(space_id, rank, ierr)
         if (ierr == 0 .and. rank /= 2) ierr = -1
         if (ierr == 0) then
            call h5sget_simple_extent_dims_f(space_id, dims, max_dims, ierr)
            if (ierr == rank) ierr = 0  ! it returns the rank on success
         end if
         call h5sclose_f(space_id, ierr2)
      end if
      if (ierr /= 0) call h5dclose_f(dset_id, ierr2)
   end subroutine open_table


   subroutine write_attr_dbl(self, name, val)
      class (log_hdf5_t), intent(inout) :: self
      character (len=*), intent(in) :: name
      real(dp), intent(in) :: val
      integer(HID_T) :: attr_id
      integer :: ierr
      call create_attr(self, name, H5T_IEEE_F64LE, attr_id)
      if (attr_id < 0) return
      call h5awrite_f(attr_id, H5T_NATIVE_DOUBLE, val, [1_HSIZE_T], self% ierr)
      call h5aclose_f(attr_id, ierr)
   end subroutine write_attr_dbl


   subroutine write_attr_int(self, name, val)
      class (log_hdf5_t), intent(inout) :: self
      character (len=*), intent(in) :: name
      integer, intent(in) :: val
      integer(HID_T) :: attr_id
      integer :: ierr
      call create_attr(self, name, H5T_STD_I32LE, attr_id)
      if (attr_id < 0) return
      call h5awrite_f(attr_id, H5T_NATIVE_INTEGER, val, [1_HSIZE_T], self% ierr)
      call h5aclose_f(attr_id, ierr)
   end subroutine write_attr_int


   subroutine write_attr_str(self, name, val)
      class (log_hdf5_t), intent(inout) :: self
      character (len=*), intent(in) :: name, val
      integer(HID_T) :: attr_id, type_id
      integer :: width, ierr
      if (self% ierr /= 0) return
      width = max(1, len_trim(val))
      call create_string_type(width, type_id, self% ierr)
      if (self% ierr /= 0) return
      call create_attr(self, name, type_id, attr_id)
      if (attr_id >= 0) then
         call h5awrite_f(attr_id, type_id, null_padded(val, width), [1_HSIZE_T], self% ierr)
         call h5aclose_f(attr_id, ierr)
      end if
      call h5tclose_f(type_id, ierr)
   end subroutine write_attr_str


   ! attr_id < 0 on return if there is nothing to write
   subroutine create_attr(self, name, type_id, attr_id)
      class (log_hdf5_t), intent(inout) :: self
      character (len=*), intent(in) :: name
      integer(HID_T), intent(in) :: type_id
      integer(HID_T), intent(out) :: attr_id
      integer(HID_T) :: space_id
      logical :: exists
      integer :: ierr
      attr_id = -1
      if (self% ierr /= 0) return
      ! attribute names are unique, unlike those of the extra header items.
      ! keep the first one.
      call h5aexists_f(self% file_id, trim(name), exists, self% ierr)
      if (self% ierr /= 0 .or. exists) return
      call h5screate_f(H5S_SCALAR_F, space_id, self% ierr)
      if (self% ierr /= 0) return
      call h5acreate_f(self% file_id, trim(name), type_id, space_id, attr_id, self% ierr)
      if (self% ierr /= 0) attr_id = -1
      call h5sclose_f(space_id, ierr)
   end subroutine create_attr


   subroutine create_string_type(width, type_id, ierr)
      integer, intent(in) :: width
      integer(HID_T), intent(out) :: type_id
      integer, intent(out) :: ierr
      integer :: ierr2
      call h5tcopy_f(H5T_FORTRAN_S1, type_id, ierr)
      if (ierr /= 0) return
      call h5tset_size_f(type_id, int(width, SIZE_T), ierr)
      if (ierr == 0) call h5tset_strpad_f(type_id, H5T_STR_NULLPAD_F, ierr)
      if (ierr /= 0) call h5tclose_f(type_id, ierr2)
   end subroutine create_string_type


   pure function null_padded(str, width) result(padded)
      character (len=*), intent(in) :: str
      integer, intent(in) :: width
      character (len=width) :: padded
      padded = trim(str) // repeat(char(0), max(0, width - len_trim(str)))
   end function null_padded

end module log_hdf5
