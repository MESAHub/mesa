! ***********************************************************************
!
!   Copyright (C) 2026 The MESA Team
!
!   This program is free software: you can redistribute it and/or modify
!   it under the terms of the GNU Lesser General Public License
!   as published by the Free Software Foundation, either version 3 of the
!   License, or (at your option) any later version.
!
!   This program is distributed in the hope that it will be useful,
!   but WITHOUT ANY WARRANTY; without even the implied warranty of
!   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
!   GNU Lesser General Public License for more details.
!
!   You should have received a copy of the GNU Lesser General Public License
!   along with this program. If not, see <https://www.gnu.org/licenses/>.
!
! ***********************************************************************

      module star_partitioned_lu
      use const_def, only: dp, i8
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      !$ use omp_lib, only: omp_get_max_threads, omp_get_num_threads, omp_get_thread_limit
      implicit none
      private
      public :: partitioned_lu_solve

      integer, parameter :: max_partitions = 8
      integer, parameter :: response_panel_width = 64, parallel_separator_min_width = 64
      integer, parameter :: auxiliary_min_width = 64

      ! Many entries in the band are zero, especially in the abundance rows.
      ! Unblocked LU (DGBTF2) lets BLAS skip column updates for zeros in the pivot row.
      type :: band_chunk
         integer :: n, kl, ku, ldab
         integer :: aux_slot = 0
         integer, allocatable :: pivots(:), first_columns(:), second_columns(:)
         real(dp), allocatable :: first_weights(:,:), second_weights(:,:)
         real(dp), allocatable :: band(:,:), rhs(:,:), response(:,:)
      end type band_chunk

      contains

      subroutine partitioned_lu_solve(nvar, nz, lower, diag, upper, rhs, x, ierr, energy_row, used_partitioning)
         integer, intent(in) :: nvar, nz, energy_row
         real(dp), intent(in) :: lower(nvar,nvar,nz), diag(nvar,nvar,nz), upper(nvar,nvar,nz), rhs(nvar,nz)
         real(dp), intent(out) :: x(nvar,nz)
         integer, intent(out) :: ierr
         logical, intent(out) :: used_partitioning
         type(band_chunk) :: left, right
         real(dp) :: interface_matrix(nvar,nvar), interface_rhs(nvar)
         real(dp) :: sep_lower(nvar,nvar), sep_upper(nvar,nvar), row_max(nvar)
         real(dp) :: left_tip(nvar,nvar+1), right_tip(nvar,nvar+1)
         integer :: separator, left_status, right_status, pivots(nvar), parts, threads

         used_partitioning = .false.
         ierr = -1
         if (nvar < 1 .or. nz < 1) return
         if (int(nvar,i8)*nz >= huge(0) .or. 6_i8*nvar > huge(0)) return
         if (.not. all(ieee_is_finite(rhs))) return

         ! Each partition and each separator needs at least one zone.
         ! Keep the same separators and elimination order with any thread count.
         parts = min(max_partitions, 1+(nz-1)/2)
         threads = 1
         !$ threads = min(parts, omp_get_max_threads(), omp_get_thread_limit())
         if (parts == 1) then
            call solve_unpartitioned(nvar, nz, lower, diag, upper, rhs, x, left, ierr)
            return
         end if

         used_partitioning = .true.
         if (parts > 2) then
            if (int(parts-1,i8)*nvar > huge(0)) return
            call solve_multiple_partitions(nvar, nz, parts, threads, lower, diag, upper, rhs, x, ierr, energy_row)
            return
         end if

         separator = 1 + (nz-1)/2
         !$omp parallel sections num_threads(threads)
         !$omp section
         call prepare_chunk(nvar, separator-1, lower(:,:,:separator-1), diag(:,:,:separator-1), &
            upper(:,:,:separator-1), rhs(:,:separator-1), upper(:,:,separator-1), &
            .false., left, left_tip, left_status, energy_row)
         !$omp section
         call prepare_chunk(nvar, nz-separator, lower(:,:,separator+1:), diag(:,:,separator+1:), &
            upper(:,:,separator+1:), rhs(:,separator+1:), lower(:,:,separator+1), &
            .true., right, right_tip, right_status, energy_row)
         !$omp end parallel sections
         ierr = left_status
         if (ierr == 0) ierr = right_status
         if (ierr /= 0) return
         ! Eliminate both interiors from the separator equation. The right chunk
         ! is reversed internally, so its response rows are reversed here too.
         call separator_row_max(nvar, lower(:,:,separator), diag(:,:,separator), upper(:,:,separator), &
            rhs(:,separator), row_max, ierr)
         if (ierr /= 0) return
         sep_lower = lower(:,:,separator)/spread(row_max, 2, nvar)
         sep_upper = upper(:,:,separator)/spread(row_max, 2, nvar)
         interface_matrix = diag(:,:,separator)/spread(row_max, 2, nvar) &
            - matmul(sep_lower, left_tip(:,:nvar)) &
            - matmul(sep_upper, right_tip(nvar:1:-1,:nvar))
         interface_rhs = rhs(:,separator)/row_max &
            - matmul(sep_lower, left_tip(:,nvar+1)) &
            - matmul(sep_upper, right_tip(nvar:1:-1,nvar+1))
         if (.not. all(ieee_is_finite(interface_matrix)) .or. .not. all(ieee_is_finite(interface_rhs))) then
            ierr = -1
            return
         end if
         call dgetrf(nvar, nvar, interface_matrix, nvar, pivots, ierr)
         if (ierr /= 0) return
         call dgetrs('N', nvar, 1, interface_matrix, nvar, pivots, interface_rhs, nvar, ierr)
         if (ierr /= 0) return
         x(:,separator) = interface_rhs
         !$omp parallel sections num_threads(threads)
         !$omp section
         call finish_chunk(nvar, separator-1, left, interface_rhs, .false., x(:,:separator-1))
         !$omp section
         call finish_chunk(nvar, nz-separator, right, interface_rhs, .true., x(:,separator+1:))
         !$omp end parallel sections
         if (.not. all(ieee_is_finite(x))) ierr = -1
      end subroutine partitioned_lu_solve


      subroutine solve_multiple_partitions(nvar, nz, parts, threads, lower, diag, upper, rhs, x, ierr, energy_row)
         integer, intent(in) :: nvar, nz, parts, threads, energy_row
         real(dp), intent(in) :: lower(nvar,nvar,nz), diag(nvar,nvar,nz), upper(nvar,nvar,nz), rhs(nvar,nz)
         real(dp), intent(out) :: x(nvar,nz)
         integer, intent(out) :: ierr
         integer :: separators(0:parts), status(parts), pivots((parts-1)*nvar), separator_status(parts-1)
         integer :: part, first, last, j, s, row, next, width
         integer(i8) :: remaining
         logical :: reversed(parts)
         type(band_chunk) :: chunks(parts)
         real(dp) :: end_tips(nvar,nvar+1,2)
         real(dp) :: left_tips(nvar,2*nvar+1,parts-2), right_tips(nvar,2*nvar+1,parts-2)
         real(dp), allocatable :: interface_matrix(:,:)
         real(dp) :: interface_rhs(nvar,parts-1), row_max(nvar)
         real(dp) :: sep_lower(nvar,nvar,parts-1), sep_upper(nvar,nvar,parts-1)

         reversed = .false.
         separators(0) = 0
         separators(parts) = nz+1
         ! Reserve one zone per partition and separator, then divide the rest evenly.
         remaining = nz - (2_i8*parts-1)
         do j = 1, parts-1
            separators(j) = 2*j + int(remaining*j/parts)
         end do

         !$omp parallel do num_threads(threads) schedule(static,1) private(first,last)
         do part = 1, parts
            first = separators(part-1)+1
            last = separators(part)-1
            if (part == 1) then
               call prepare_chunk(nvar, last-first+1, lower(:,:,first:last), diag(:,:,first:last), &
                  upper(:,:,first:last), rhs(:,first:last), upper(:,:,last), .false., &
                  chunks(part), end_tips(:,:,1), status(part), energy_row)
            else if (part == parts) then
               call prepare_chunk(nvar, last-first+1, lower(:,:,first:last), diag(:,:,first:last), &
                  upper(:,:,first:last), rhs(:,first:last), lower(:,:,first), .true., &
                  chunks(part), end_tips(:,:,2), status(part), energy_row)
            else
               call prepare_middle_chunk(nvar, last-first+1, lower(:,:,first:last), diag(:,:,first:last), &
                  upper(:,:,first:last), rhs(:,first:last), lower(:,:,first), upper(:,:,last), &
                  chunks(part), left_tips(:,:,part-1), right_tips(:,:,part-1), status(part), reversed(part), energy_row)
            end if
         end do
         !$omp end parallel do
         do part = 1, parts
            ierr = status(part)
            if (ierr /= 0) return
         end do

         width = (parts-1)*nvar
         allocate(interface_matrix(width,width), stat=ierr)
         if (ierr /= 0) then
            ierr = -1
            return
         end if
         ! Small separator blocks cost less to assemble serially than to start a team.
         if (nvar >= parallel_separator_min_width) then
            ! Each worker owns all rows for one separator. Apply its two
            ! chunk contributions in their original order.
            !$omp parallel do num_threads(threads) private(row,next,s,row_max)
            do j = 1, parts-1
               row = (j-1)*nvar
               next = row+nvar
               s = separators(j)
               call separator_row_max(nvar, lower(:,:,s), diag(:,:,s), upper(:,:,s), rhs(:,s), &
                  row_max, separator_status(j))
               if (separator_status(j) /= 0) cycle
               interface_matrix(row+1:next,:) = 0d0
               interface_matrix(row+1:next,row+1:next) = diag(:,:,s)/spread(row_max, 2, nvar)
               interface_rhs(:,j) = rhs(:,s)/row_max
               sep_lower(:,:,j) = lower(:,:,s)/spread(row_max, 2, nvar)
               sep_upper(:,:,j) = upper(:,:,s)/spread(row_max, 2, nvar)

               if (j == 1) then
                  interface_matrix(:nvar,:nvar) = interface_matrix(:nvar,:nvar) &
                     - matmul(sep_lower(:,:,1), end_tips(:,:nvar,1))
                  interface_rhs(:,1) = interface_rhs(:,1) - matmul(sep_lower(:,:,1), end_tips(:,nvar+1,1))
               else if (j == parts-1) then
                  interface_matrix(row+1:,row+1:) = interface_matrix(row+1:,row+1:) &
                     - matmul(sep_upper(:,:,j), end_tips(nvar:1:-1,:nvar,2))
                  interface_rhs(:,j) = interface_rhs(:,j) - matmul(sep_upper(:,:,j), end_tips(nvar:1:-1,nvar+1,2))
               end if
               if (j > 1) then
                  interface_matrix(row+1:next,row-nvar+1:next) = interface_matrix(row+1:next,row-nvar+1:next) &
                     - matmul(sep_lower(:,:,j), right_tips(:,:2*nvar,j-1))
                  interface_rhs(:,j) = interface_rhs(:,j) - matmul(sep_lower(:,:,j), right_tips(:,2*nvar+1,j-1))
               end if
               if (j < parts-1) then
                  interface_matrix(row+1:next,row+1:next+nvar) = interface_matrix(row+1:next,row+1:next+nvar) &
                     - matmul(sep_upper(:,:,j), left_tips(:,:2*nvar,j))
                  interface_rhs(:,j) = interface_rhs(:,j) - matmul(sep_upper(:,:,j), left_tips(:,2*nvar+1,j))
               end if
               if (.not. all(ieee_is_finite(interface_matrix(row+1:next,:))) .or. &
                   .not. all(ieee_is_finite(interface_rhs(:,j)))) separator_status(j) = -1
            end do
            !$omp end parallel do
            do j = 1, parts-1
               ierr = separator_status(j)
               if (ierr /= 0) return
            end do
         else
            interface_matrix = 0d0
            do j = 1, parts-1
               row = (j-1)*nvar
               s = separators(j)
               call separator_row_max(nvar, lower(:,:,s), diag(:,:,s), upper(:,:,s), rhs(:,s), row_max, ierr)
               if (ierr /= 0) return
               interface_matrix(row+1:row+nvar,row+1:row+nvar) = diag(:,:,s)/spread(row_max, 2, nvar)
               interface_rhs(:,j) = rhs(:,s)/row_max
               sep_lower(:,:,j) = lower(:,:,s)/spread(row_max, 2, nvar)
               sep_upper(:,:,j) = upper(:,:,s)/spread(row_max, 2, nvar)
            end do
            interface_matrix(:nvar,:nvar) = interface_matrix(:nvar,:nvar) - matmul(sep_lower(:,:,1), end_tips(:,:nvar,1))
            interface_rhs(:,1) = interface_rhs(:,1) - matmul(sep_lower(:,:,1), end_tips(:,nvar+1,1))
            row = width-nvar
            interface_matrix(row+1:,row+1:) = interface_matrix(row+1:,row+1:) &
               - matmul(sep_upper(:,:,parts-1), end_tips(nvar:1:-1,:nvar,2))
            interface_rhs(:,parts-1) = interface_rhs(:,parts-1) - matmul(sep_upper(:,:,parts-1), end_tips(nvar:1:-1,nvar+1,2))

            ! Adjacent separators couple only through the chunk between them.
            do j = 1, parts-2
               row = (j-1)*nvar
               next = row+nvar
               interface_matrix(row+1:next,row+1:next+nvar) = interface_matrix(row+1:next,row+1:next+nvar) &
                  - matmul(sep_upper(:,:,j), left_tips(:,:2*nvar,j))
               interface_rhs(:,j) = interface_rhs(:,j) - matmul(sep_upper(:,:,j), left_tips(:,2*nvar+1,j))
               interface_matrix(next+1:next+nvar,row+1:next+nvar) = interface_matrix(next+1:next+nvar,row+1:next+nvar) &
                  - matmul(sep_lower(:,:,j+1), right_tips(:,:2*nvar,j))
               interface_rhs(:,j+1) = interface_rhs(:,j+1) - matmul(sep_lower(:,:,j+1), right_tips(:,2*nvar+1,j))
            end do
            if (.not. all(ieee_is_finite(interface_matrix)) .or. .not. all(ieee_is_finite(interface_rhs))) then
               ierr = -1
               return
            end if
         end if
         ! The recursive solve preserves the matrix and RHS if a local pivot
         ! fails, so the dense solve can still pivot across separator blocks.
         if (nvar >= parallel_separator_min_width) then
            call solve_recursive_interface_parallel(nvar, parts-1, interface_matrix, interface_rhs, ierr, threads)
         else
            call solve_recursive_interface(nvar, parts-1, interface_matrix, interface_rhs, ierr)
         end if
         if (ierr /= 0) then
            call dgetrf(width, width, interface_matrix, width, pivots, ierr)
            if (ierr /= 0) return
            call dgetrs('N', width, 1, interface_matrix, width, pivots, interface_rhs, width, ierr)
            if (ierr /= 0) return
         end if
         do j = 1, parts-1
            x(:,separators(j)) = interface_rhs(:,j)
         end do
         !$omp parallel do num_threads(threads) schedule(static,1) private(first,last)
         do part = 1, parts
            first = separators(part-1)+1
            last = separators(part)-1
            if (part == 1) then
               call finish_chunk(nvar, last-first+1, chunks(part), interface_rhs(:,1), .false., x(:,first:last))
            else if (part == parts) then
               call finish_chunk(nvar, last-first+1, chunks(part), interface_rhs(:,parts-1), .true., &
                  x(:,first:last))
            else
               call finish_middle_chunk(nvar, last-first+1, chunks(part), interface_rhs(:,part-1), &
                  interface_rhs(:,part), x(:,first:last), reversed(part))
            end if
         end do
         !$omp end parallel do
         if (.not. all(ieee_is_finite(x))) ierr = -1
      end subroutine solve_multiple_partitions


      subroutine active_coupling_columns(coupling, columns, count)
         real(dp), intent(in) :: coupling(:,:)
         integer, intent(out) :: columns(:), count
         integer :: j

         count = 0
         do j = 1, size(coupling,2)
            if (.not. any(coupling(:,j) /= 0d0)) cycle
            count = count+1
            columns(count) = j
         end do
      end subroutine active_coupling_columns


      recursive subroutine prepare_chunk(nvar, nz, lower, diag, upper, rhs, coupling, reversed, chunk, tip, ierr, energy_row)
         integer, intent(in) :: nvar, nz
         real(dp), intent(in) :: lower(nvar,nvar,nz), diag(nvar,nvar,nz), upper(nvar,nvar,nz), rhs(nvar,nz)
         real(dp), intent(in) :: coupling(nvar,nvar)
         logical, intent(in) :: reversed
         type(band_chunk), intent(out) :: chunk
         real(dp), intent(out) :: tip(nvar,nvar+1)
         integer, intent(out) :: ierr
         integer, intent(in), optional :: energy_row
         integer :: j, k, local_width, positions(nvar), tip_start, response_start, offset, num_columns, columns(nvar)
         real(dp) :: row_max(nvar,nz), tail(nvar+1)

         call pack_band(nvar, nz, lower, diag, upper, rhs, reversed, .not. reversed, reversed, &
            row_max, chunk, ierr, energy_row=energy_row)
         if (ierr /= 0) return
         local_width = chunk% n/nz
         call chunk_zone_positions(nvar, local_width, chunk% aux_slot, reversed, positions)
         tip_start = chunk% n - local_width + 1
         response_start = max(1, tip_start - chunk% kl)
         call active_coupling_columns(coupling, columns, num_columns)
         allocate(chunk% rhs(chunk% n,1), chunk% response(chunk% n-response_start+1,num_columns), &
            chunk% first_columns(num_columns), stat=ierr)
         if (ierr /= 0) then
            ierr = -1
            return
         end if
         chunk% first_columns(:) = columns(:num_columns)
         offset = tip_start-response_start
         chunk% response = 0d0
         call pack_physical_rhs(nvar, nz, local_width, chunk% aux_slot, rhs, row_max, reversed, &
             chunk% rhs(:,1))
         if (reversed) then
            chunk% response(offset+positions,:) = coupling(nvar:1:-1,columns(:num_columns)) / &
               spread(row_max(nvar:1:-1,1), 2, num_columns)
         else
            chunk% response(offset+positions,:) = coupling(:,columns(:num_columns)) / &
               spread(row_max(:,nz), 2, num_columns)
         end if
         call dgbtf2(chunk% n, chunk% n, chunk% kl, chunk% ku, chunk% band, chunk% ldab, chunk% pivots, ierr)
         if (ierr /= 0 .and. chunk% aux_slot > 0) then
            call prepare_chunk(nvar, nz, lower, diag, upper, rhs, coupling, reversed, chunk, tip, ierr)
            return
         end if
         if (ierr /= 0) return

         call forward_substitute(chunk, 1, chunk% rhs)
         ! A nonzero interface RHS starts in the last zone. Each pivot exchanges
         ! rows j and ipiv(j), with ipiv(j) <= j+kl. All earlier lower steps act on zeros.
         if (num_columns > 0) call forward_substitute(chunk, response_start, chunk% response)
         tip(:,:nvar) = 0d0
         do j = 1, num_columns
            k = columns(j)
            tail(:local_width) = chunk% response(offset+1:,j)
            call dtbsv('U', 'N', 'N', local_width, chunk% kl+chunk% ku, &
               chunk% band(1,tip_start), chunk% ldab, tail, 1)
            tip(:,k) = tail(positions)
         end do
         tail(:local_width) = chunk% rhs(tip_start:,1)
         call dtbsv('U', 'N', 'N', local_width, chunk% kl+chunk% ku, &
            chunk% band(1,tip_start), chunk% ldab, tail, 1)
         tip(:,nvar+1) = tail(positions)
      end subroutine prepare_chunk


      recursive subroutine prepare_middle_chunk(nvar, nz, lower, diag, upper, rhs, left_coupling, right_coupling, &
            chunk, left_tip, right_tip, ierr, reversed, energy_row)
         integer, intent(in) :: nvar, nz
         logical, intent(inout) :: reversed
         integer, intent(in), optional :: energy_row
         logical :: orientation, original_reversed
         integer :: local_width, positions(nvar)
         real(dp), intent(in) :: lower(nvar,nvar,nz), diag(nvar,nvar,nz), upper(nvar,nvar,nz), rhs(nvar,nz)
         real(dp), intent(in) :: left_coupling(nvar,nvar), right_coupling(nvar,nvar)
         type(band_chunk), intent(out) :: chunk
         real(dp), intent(out) :: left_tip(nvar,2*nvar+1), right_tip(nvar,2*nvar+1)
         integer, intent(out) :: ierr
         integer :: n, nrhs, right_start, first_end
         integer :: num_first, num_second, first_columns(nvar), second_columns(nvar)
         real(dp) :: first_rhs(nvar,nvar), second_rhs(nvar,nvar), row_max(nvar,nz)

         original_reversed = reversed
         call pack_band(nvar, nz, lower, diag, upper, rhs, reversed, .true., .true., row_max, chunk, ierr, &
            orientation=orientation, energy_row=energy_row)
         if (ierr /= 0) return
         reversed = orientation
         n = chunk% n
         local_width = n/nz
         call chunk_zone_positions(nvar, local_width, chunk% aux_slot, reversed, positions)
         if (reversed) then
            call coupling_rhs(right_coupling(nvar:1:-1,:), row_max(nvar:1:-1,nz), &
               first_rhs, first_columns, num_first, chunk% first_weights, ierr)
            if (ierr /= 0) return
            call coupling_rhs(left_coupling(nvar:1:-1,:), row_max(nvar:1:-1,1), &
               second_rhs, second_columns, num_second, chunk% second_weights, ierr)
         else
            call coupling_rhs(left_coupling, row_max(:,1), &
               first_rhs, first_columns, num_first, chunk% first_weights, ierr)
            if (ierr /= 0) return
            call coupling_rhs(right_coupling, row_max(:,nz), &
               second_rhs, second_columns, num_second, chunk% second_weights, ierr)
         end if
         if (ierr /= 0) return
         first_end = 1+num_first
         nrhs = first_end+num_second
         allocate(chunk% response(nrhs,n), chunk% first_columns(num_first), chunk% second_columns(num_second), stat=ierr)
         if (ierr /= 0) then
            ierr = -1
            return
         end if
         chunk% first_columns(:) = first_columns(:num_first)
         chunk% second_columns(:) = second_columns(:num_second)
         chunk% response = 0d0
         call pack_physical_rhs(nvar, nz, local_width, chunk% aux_slot, rhs, row_max, reversed, &
             chunk% response(1,:))
         chunk% response(2:first_end,positions) = transpose(first_rhs(:,:num_first))
         chunk% response(first_end+1:,n-local_width+positions) = transpose(second_rhs(:,:num_second))

         call dgbtf2(n, n, chunk% kl, chunk% ku, chunk% band, chunk% ldab, chunk% pivots, ierr)
         if (ierr /= 0 .and. chunk% aux_slot > 0) then
            ! The auxiliary changes pivot order. Retry the physical band before reporting failure.
            reversed = original_reversed
            call prepare_middle_chunk(nvar, nz, lower, diag, upper, rhs, left_coupling, right_coupling, &
               chunk, left_tip, right_tip, ierr, reversed)
            return
         end if
         if (ierr /= 0) return

         right_start = max(1, n-local_width+1-chunk% kl)
         call solve_chunk_responses(chunk, first_end, right_start, ierr)
         if (ierr /= 0) return
         if (reversed) then
            call build_tip(chunk% response(:,n-local_width+positions(nvar:1:-1)), left_tip)
            call build_tip(chunk% response(:,positions(nvar:1:-1)), right_tip)
         else
            call build_tip(chunk% response(:,positions), left_tip)
            call build_tip(chunk% response(:,n-local_width+positions), right_tip)
         end if
      contains

         subroutine build_tip(response, tip)
            real(dp), intent(in) :: response(:,:)
            real(dp), intent(out) :: tip(:,:)
            integer :: first_offset, second_offset

            first_offset = 0
            second_offset = nvar
            if (reversed) then
               first_offset = nvar
               second_offset = 0
            end if
            call expand_tip(response(2:first_end,:), chunk% first_columns, chunk% first_weights, &
               tip(:,first_offset+1:first_offset+nvar))
            call expand_tip(response(first_end+1:,:), chunk% second_columns, chunk% second_weights, &
               tip(:,second_offset+1:second_offset+nvar))
            tip(:,2*nvar+1) = response(1,:)
         end subroutine build_tip

      end subroutine prepare_middle_chunk


      subroutine solve_chunk_responses(chunk, first_end, right_start, ierr)
         type(band_chunk), intent(inout) :: chunk
         integer, intent(in) :: first_end, right_start
         integer, intent(out) :: ierr
         integer :: nrhs, panel_count, panel, lo, hi, n, omp_workers
         integer :: panel_status(size(chunk% response,1))

         ierr = 0
         nrhs = size(chunk% response,1)
         omp_workers = 1
         !$ omp_workers = omp_get_num_threads()
         if (omp_workers <= 1 .or. nrhs <= response_panel_width) then
            call band_response_sweep(nrhs, chunk% n, chunk% kl, chunk% ku, chunk% band, &
               chunk% pivots, first_end, right_start, chunk% response)
            return
         end if
         panel_count = 1 + (nrhs-1)/response_panel_width
         panel_status(:panel_count) = 0
         n = chunk% n
         ! Tasks share the completed LU and write disjoint RHS panels.
         ! Finish them before the caller gathers the two interface responses.
         !$omp taskgroup
         do panel = 1, panel_count
            lo = (panel-1)*response_panel_width + 1
            hi = min(nrhs, lo+response_panel_width-1)
            !$omp task firstprivate(panel,lo,hi,n) shared(chunk,panel_status,first_end,right_start)
            call solve_panel(lo, hi, panel_status(panel))
            !$omp end task
         end do
         !$omp end taskgroup
         if (any(panel_status(:panel_count) /= 0)) ierr = -1

      contains

         subroutine solve_panel(lo, hi, status)
            integer, intent(in) :: lo, hi
            integer, intent(out) :: status
            real(dp), allocatable :: panel_data(:,:)

            allocate(panel_data(hi-lo+1,n), stat=status)
            if (status /= 0) return
            panel_data = chunk% response(lo:hi,:)
            call band_response_sweep(hi-lo+1, n, chunk% kl, chunk% ku, chunk% band, chunk% pivots, &
               max(0,min(hi,first_end)-lo+1), right_start, panel_data)
            chunk% response(lo:hi,:) = panel_data
         end subroutine solve_panel

      end subroutine solve_chunk_responses


      subroutine band_response_sweep(nrhs, n, kl, ku, band, pivots, first_end, right_start, response)
         integer, intent(in) :: nrhs, n, kl, ku, first_end, right_start
         integer, intent(in) :: pivots(n)
         real(dp), intent(in) :: band(2*kl+ku+1,n)
         real(dp), intent(inout) :: response(nrhs,n)
         integer :: i, j, k, p, diag_row, active
         real(dp) :: pivot_value, multiplier

         diag_row = kl + ku + 1
         ! A pivot reaches at most kl later rows, so the trailing RHS stays zero before right_start.
         if (kl > 0) then
            do j = 1, n-1
               active = first_end
               if (j >= right_start) active = nrhs
               if (active == 0) cycle
               p = pivots(j)
               if (p /= j) then
                  !$omp simd private(pivot_value)
                  do k = 1, active
                     pivot_value = response(k,p)
                     response(k,p) = response(k,j)
                     response(k,j) = pivot_value
                  end do
               end if
               do i = j+1, min(n,j+kl)
                  multiplier = band(diag_row+i-j,j)
                  if (multiplier == 0d0) cycle
                  !$omp simd
                  do k = 1, active
                     response(k,i) = response(k,i) - multiplier*response(k,j)
                  end do
               end do
            end do
         end if
         do j = n, 1, -1
            pivot_value = band(diag_row,j)
            !$omp simd
            do k = 1, nrhs
               response(k,j) = response(k,j)/pivot_value
            end do
            do i = max(1,j-diag_row+1), j-1
               multiplier = band(diag_row+i-j,j)
               if (multiplier == 0d0) cycle
               !$omp simd
               do k = 1, nrhs
                  response(k,i) = response(k,i) - multiplier*response(k,j)
               end do
            end do
         end do
      end subroutine band_response_sweep


      subroutine coupling_rhs(coupling, row_max, rhs, columns, num_rhs, weights, ierr)
         real(dp), intent(in) :: coupling(:,:), row_max(:)
         real(dp), intent(out) :: rhs(:,:)
         real(dp), allocatable, intent(out) :: weights(:,:)
         integer, intent(out) :: columns(:), num_rhs
         integer, intent(out) :: ierr
         integer :: rows(size(row_max)), num_rows, i, j

         call active_coupling_columns(coupling, columns, num_rhs)
         ierr = 0
         num_rows = 0
         do i = 1, size(row_max)
            if (.not. any(coupling(i,:) /= 0d0)) cycle
            num_rows = num_rows+1
            rows(num_rows) = i
         end do
         if (num_rows < num_rhs) then
            ! Write the equilibrated coupling as E*weights, with E selecting
            ! its nonzero equation rows. Only the columns of E need solves.
            num_rhs = num_rows
            allocate(weights(num_rhs,size(coupling,2)), stat=ierr)
            if (ierr /= 0) then
               ierr = -1
               return
            end if
            rhs(:,:num_rhs) = 0d0
            do j = 1, num_rhs
               i = rows(j)
               rhs(i,j) = 1d0
               weights(j,:) = coupling(i,:)/row_max(i)
               columns(j) = i
            end do
         else
            do j = 1, num_rhs
               rhs(:,j) = coupling(:,columns(j))/row_max
            end do
         end if
      end subroutine coupling_rhs


      subroutine expand_tip(response, columns, weights, tip)
         real(dp), intent(in) :: response(:,:)
         real(dp), allocatable, intent(in) :: weights(:,:)
         integer, intent(in) :: columns(:)
         real(dp), intent(out) :: tip(:,:)

         if (allocated(weights)) then
            tip = matmul(transpose(response), weights)
         else
            tip = 0d0
            tip(:,columns) = transpose(response)
         end if
      end subroutine expand_tip


      subroutine interface_values(rhs, columns, weights, values)
         real(dp), intent(in) :: rhs(:)
         integer, intent(in) :: columns(:)
         real(dp), allocatable, intent(in) :: weights(:,:)
         real(dp), intent(out) :: values(:)

         if (allocated(weights)) then
            values = matmul(weights, rhs)
         else
            values = rhs(columns)
         end if
      end subroutine interface_values


      subroutine finish_middle_chunk(nvar, nz, chunk, left_interface, right_interface, x, reversed)
         integer, intent(in) :: nvar, nz
         logical, intent(in) :: reversed
         type(band_chunk), intent(in) :: chunk
         real(dp), intent(in) :: left_interface(nvar), right_interface(nvar)
         real(dp), intent(out) :: x(nvar,nz)
         real(dp) :: correction, first_values(size(chunk% first_columns)), second_values(size(chunk% second_columns))
         integer :: i, k, column, first_end, local_width, positions(nvar)

         first_end = 1+size(chunk% first_columns)
         if (reversed) then
            call interface_values(right_interface, chunk% first_columns, chunk% first_weights, first_values)
            call interface_values(left_interface, chunk% second_columns, chunk% second_weights, second_values)
         else
            call interface_values(left_interface, chunk% first_columns, chunk% first_weights, first_values)
            call interface_values(right_interface, chunk% second_columns, chunk% second_weights, second_values)
         end if
         local_width = chunk% n/nz
         call chunk_zone_positions(nvar, local_width, chunk% aux_slot, .false., positions)
         do k = 1, nz
            do i = 1, nvar
               column = (k-1)*local_width+positions(i)
               if (reversed) column = chunk% n + 1 - column
               correction = dot_product(chunk% response(2:first_end,column), first_values) &
                  + dot_product(chunk% response(first_end+1:,column), second_values)
               x(i,k) = chunk% response(1,column) - correction
            end do
         end do
      end subroutine finish_middle_chunk


      subroutine finish_chunk(nvar, nz, chunk, interface_rhs, reversed, x)
         integer, intent(in) :: nvar, nz
         type(band_chunk), intent(inout) :: chunk
         real(dp), intent(in) :: interface_rhs(nvar)
         logical, intent(in) :: reversed
         real(dp), intent(out) :: x(nvar,nz)
         integer :: first, i, k, local_width, positions(nvar)

         ! Update just the forward-solved tail before one upper sweep.
         first = chunk% n-size(chunk% response,1)+1
         if (size(chunk% first_columns) > 0) &
            chunk% rhs(first:,1) = chunk% rhs(first:,1) - matmul(chunk% response, interface_rhs(chunk% first_columns))
         call dtbsv('U', 'N', 'N', chunk% n, chunk% kl+chunk% ku, chunk% band, chunk% ldab, chunk% rhs, 1)
         local_width = chunk% n/nz
         call chunk_zone_positions(nvar, local_width, chunk% aux_slot, reversed, positions)
         if (reversed) then
            do k = 1, nz
               i = (nz-k)*local_width
               x(nvar:1:-1,k) = chunk% rhs(i+positions,1)
            end do
         else
            do k = 1, nz
               i = (k-1)*local_width
               x(:,k) = chunk% rhs(i+positions,1)
            end do
         end if
      end subroutine finish_chunk


      subroutine solve_unpartitioned(nvar, nz, lower, diag, upper, rhs, x, chunk, ierr)
         integer, intent(in) :: nvar, nz
         real(dp), intent(in) :: lower(nvar,nvar,nz), diag(nvar,nvar,nz), upper(nvar,nvar,nz), rhs(nvar,nz)
         real(dp), intent(out) :: x(nvar,nz)
         type(band_chunk), intent(out) :: chunk
         integer, intent(out) :: ierr
         real(dp) :: row_max(nvar,nz)

         call pack_band(nvar, nz, lower, diag, upper, rhs, .false., .false., .false., row_max, chunk, ierr)
         if (ierr /= 0) return
         call dgbtf2(chunk% n, chunk% n, chunk% kl, chunk% ku, chunk% band, chunk% ldab, chunk% pivots, ierr)
         if (ierr /= 0) return
         x = rhs/row_max
         call dgbtrs('N', chunk% n, chunk% kl, chunk% ku, 1, chunk% band, chunk% ldab, chunk% pivots, x, chunk% n, ierr)
         if (ierr == 0 .and. .not. all(ieee_is_finite(x))) ierr = -1
      end subroutine solve_unpartitioned


      subroutine pack_band(nvar, nz, lower, diag, upper, rhs, reversed, has_left, has_right, row_max, chunk, ierr, &
            orientation, energy_row)
         integer, intent(in) :: nvar, nz
         real(dp), intent(in) :: lower(nvar,nvar,nz), diag(nvar,nvar,nz), upper(nvar,nvar,nz)
         real(dp), intent(in) :: rhs(nvar,nz)
         logical, intent(in) :: reversed, has_left, has_right
         real(dp), intent(out) :: row_max(nvar,nz)
         type(band_chunk), intent(out) :: chunk
         integer, intent(out) :: ierr
         integer :: k, kl, ku, ku_long, kl_aux, ku_aux, row, pivot_width, aux_pivot_width
         logical, intent(out), optional :: orientation
         integer, intent(in), optional :: energy_row
         logical :: finite, reverse_band, consider_aux, choose_orientation

         row = 0
         if (present(energy_row)) row = energy_row
         consider_aux = nvar >= auxiliary_min_width .and. nz > 1 .and. row >= 1 .and. row <= nvar &
            .and. (int(nvar,i8)+1)*nz <= huge(0)
         choose_orientation = present(orientation)
         ku_long = 0

         kl = 0
         ku = 0
         finite = .true.
         ierr = -1
         row_max = 0d0
         do k = 1, nz
            call scan_block(diag(:,:,k), 0, .true., kl, ku, row_max(:,k), finite)
            if (k > 1 .or. has_left) call scan_block(lower(:,:,k), nvar, k > 1, kl, ku, row_max(:,k), finite)
            if (consider_aux .and. k < nz) then
               ! Track the bandwidth set by the upper energy row separately.
               if (row > 1) call scan_block(upper(:row-1,:,k), -nvar, .true., kl, ku, row_max(:row-1,k), finite)
               call scan_block(upper(row:row,:,k), row-1-nvar, .true., kl, ku_long, row_max(row:row,k), finite)
               if (row < nvar) call scan_block(upper(row+1:,:,k), row-nvar, .true., kl, ku, row_max(row+1:,k), finite)
            else if (k < nz .or. has_right) then
               call scan_block(upper(:,:,k), -nvar, k < nz, kl, ku, row_max(:,k), finite)
            end if
            if (.not. finite) return
            call guard_row_max(rhs(:,k), row_max(:,k))
         end do
         ! The inserted slot can expand any original off-diagonal offset by at most two.
         chunk% n = nvar*nz
         if (consider_aux .and. ku_long > ku) then
            kl_aux = kl + 2
            ku_aux = max(ku+2, nvar+2)
            ! End chunks keep the separator at the trailing end for the short solve.
            pivot_width = kl
            aux_pivot_width = kl_aux
            if (choose_orientation) then
               pivot_width = min(kl,ku_long)
               aux_pivot_width = min(kl_aux,ku_aux)
            else if (reversed) then
               pivot_width = ku_long
               aux_pivot_width = ku_aux
            end if
            if (real(aux_pivot_width,dp)*(kl_aux+ku_aux)*(nvar+1) < &
                real(pivot_width,dp)*(kl+ku_long)*nvar) then
               chunk% aux_slot = row+1
               chunk% n = (nvar+1)*nz
               kl = kl_aux
               ku_long = ku_aux
            end if
         end if
         ku = max(ku,ku_long)
         reverse_band = reversed
         ! A smaller lower half bandwidth leaves less room for pivot fill.
         if (choose_orientation .and. kl /= ku) reverse_band = kl > ku
         if (present(orientation)) orientation = reverse_band
         if (reverse_band) then
            chunk% kl = ku
            chunk% ku = kl
         else
            chunk% kl = kl
            chunk% ku = ku
         end if
         chunk% ldab = 2*chunk% kl + chunk% ku + 1
         call materialize_band(nvar, nz, lower, diag, upper, row_max, reverse_band, chunk, ierr)
      end subroutine pack_band


      subroutine materialize_band(nvar, nz, lower, diag, upper, row_max, reversed, chunk, ierr)
         integer, intent(in) :: nvar, nz
         real(dp), intent(in) :: lower(nvar,nvar,nz), diag(nvar,nvar,nz), upper(nvar,nvar,nz), row_max(nvar,nz)
         logical, intent(in) :: reversed
         type(band_chunk), intent(inout) :: chunk
         integer, intent(out) :: ierr
         integer :: k, kl, ku, direction, first_col

         if (reversed) then
            kl = chunk% ku
            ku = chunk% kl
            direction = -1
         else
            kl = chunk% kl
            ku = chunk% ku
            direction = 1
         end if
         allocate(chunk% band(chunk% ldab,chunk% n), chunk% pivots(chunk% n), stat=ierr)
         if (ierr /= 0) then
            ierr = -1
            return
         end if
         chunk% band = 0d0
         if (chunk% aux_slot > 0) then
            call fill_aux_band(nvar, nz, lower, diag, upper, row_max, direction, kl, ku, chunk)
            return
         end if
         ! Apply the same equation scale to the band entries and RHS.
         do k = 1, nz
            first_col = (k-1)*nvar + 1
            call store_block(diag(:,:,k), 0, first_col, kl, ku, direction, row_max(:,k), chunk)
            if (k > 1) call store_block(lower(:,:,k), nvar, first_col-nvar, kl, ku, direction, row_max(:,k), chunk)
            if (k < nz) call store_block(upper(:,:,k), -nvar, first_col+nvar, kl, ku, direction, row_max(:,k), chunk)
         end do
      end subroutine materialize_band


      subroutine chunk_zone_positions(nvar, local_width, aux_slot, reversed, positions)
         integer, intent(in) :: nvar, local_width, aux_slot
         logical, intent(in) :: reversed
         integer, intent(out) :: positions(nvar)
         integer :: i

         do i = 1, nvar
            positions(i) = i
         end do
         if (aux_slot == 0) return
         if (reversed) then
            positions(local_width+1-aux_slot:) = positions(local_width+1-aux_slot:) + 1
         else
            positions(aux_slot:) = positions(aux_slot:) + 1
         end if
      end subroutine chunk_zone_positions


      subroutine pack_physical_rhs(nvar, nz, local_width, aux_slot, rhs, row_max, reversed, packed_rhs)
         integer, intent(in) :: nvar, nz, local_width, aux_slot
         real(dp), intent(in) :: rhs(nvar,nz), row_max(nvar,nz)
         logical, intent(in) :: reversed
         real(dp), intent(out) :: packed_rhs(:)
         integer :: k, i, src, positions(nvar)

         call chunk_zone_positions(nvar, local_width, aux_slot, reversed, positions)
         packed_rhs = 0d0
         do k = 1, nz
            i = (k-1)*local_width
            if (reversed) then
               src = nz+1-k
               packed_rhs(i+positions) = rhs(nvar:1:-1,src)/row_max(nvar:1:-1,src)
            else
               packed_rhs(i+positions) = rhs(:,k)/row_max(:,k)
            end if
         end do
      end subroutine pack_physical_rhs


      subroutine fill_aux_band(nvar, nz, lower, diag, upper, row_max, direction, kl, ku, chunk)
         integer, intent(in) :: nvar, nz, direction, kl, ku
         real(dp), intent(in) :: lower(nvar,nvar,nz), diag(nvar,nvar,nz), upper(nvar,nvar,nz), row_max(nvar,nz)
         type(band_chunk), intent(inout) :: chunk
         integer :: k, j, col, first_col, offset, slot, local_width, pos(nvar), energy_row, diagonal

         slot = chunk% aux_slot
         energy_row = slot-1
         local_width = nvar+1
         diagonal = chunk% kl+chunk% ku+1
         call chunk_zone_positions(nvar, local_width, slot, .false., pos)
         do k = 1, nz
            first_col = (k-1)*local_width
            call store_aux_block(diag(:,:,k), 0, first_col, row_max(:,k), 0)
            if (k > 1) call store_aux_block(lower(:,:,k), local_width, first_col-local_width, row_max(:,k), 0)
            if (k < nz) call store_aux_block(upper(:,:,k), -local_width, first_col+local_width, row_max(:,k), energy_row)

            ! In the source zone, impose q = U_energy*x/row_scale. The previous
            ! zone's energy row uses +q, so substitution restores the scaled coupling.
            col = first_col+slot
            if (direction < 0) col = chunk% n+1-col
            chunk% band(diagonal,col) = 1d0
            if (k == 1) cycle
            if (.not. any(upper(energy_row,:,k-1) /= 0d0)) cycle
            offset = energy_row-slot-local_width
            chunk% band(diagonal+direction*offset,col) = 1d0
            do j = 1, nvar
               col = first_col+pos(j)
               if (direction < 0) col = chunk% n+1-col
               offset = slot-pos(j)
               chunk% band(diagonal+direction*offset,col) = -upper(energy_row,j,k-1)/row_max(energy_row,k-1)
            end do
         end do

      contains

         subroutine store_aux_block(block, shift, start_col, scales, skip_row)
            real(dp), intent(in) :: block(:,:), scales(:)
            integer, intent(in) :: shift, start_col, skip_row
            integer :: i, j, jband, shift_col, ilo, ihi, mapped

            do j = 1, nvar
               jband = start_col+pos(j)
               if (direction < 0) jband = chunk% n+1-jband
               shift_col = shift-pos(j)
               ilo = max(1,-ku-shift_col-1)
               ihi = min(nvar,kl-shift_col)
               do i = ilo, ihi
                  if (i == skip_row) cycle
                  mapped = shift_col+pos(i)
                  if (mapped < -ku .or. mapped > kl) cycle
                  chunk% band(diagonal+direction*mapped,jband) = block(i,j)/scales(i)
               end do
            end do
         end subroutine store_aux_block

      end subroutine fill_aux_band


      subroutine scan_block(block, shift, inside_chunk, kl, ku, row_max, finite)
         real(dp), intent(in) :: block(:,:)
         integer, intent(in) :: shift
         logical, intent(in) :: inside_chunk
         integer, intent(inout) :: kl, ku
         real(dp), intent(inout) :: row_max(:)
         logical, intent(inout) :: finite
         integer :: i, j, offset

         if (.not. all(ieee_is_finite(block))) then
            finite = .false.
            return
         end if
         ! Couplings to separator zones set the equation scale without adding
         ! entries to the local band factorization.
         if (.not. inside_chunk) then
            row_max = max(row_max, maxval(abs(block), dim=2))
            return
         end if
         do j = 1, size(block,2)
            do i = 1, size(block,1)
               row_max(i) = max(row_max(i), abs(block(i,j)))
               if (block(i,j) == 0d0) cycle
               offset = shift + i-j
               kl = max(kl, offset)
               ku = max(ku, -offset)
            end do
         end do
      end subroutine scan_block


      subroutine store_block(block, shift, first_col, kl, ku, direction, row_max, chunk)
         real(dp), intent(in) :: block(:,:)
         integer, intent(in) :: shift, first_col, kl, ku, direction
         real(dp), intent(in) :: row_max(:)
         type(band_chunk), intent(inout) :: chunk
         integer :: i, j, column, band_row, offset

         do j = 1, size(block,2)
            column = first_col + j-1
            if (direction < 0) column = chunk% n + 1-column
            offset = shift-j
            band_row = chunk% kl + chunk% ku + 1 + direction*offset
            do i = max(1, -ku-offset), min(size(block,1), kl-offset)
               chunk% band(band_row+direction*i,column) = block(i,j)/row_max(i)
            end do
         end do
      end subroutine store_block


      subroutine separator_row_max(nvar, lower, diag, upper, rhs, row_max, ierr)
         integer, intent(in) :: nvar
         real(dp), intent(in) :: lower(nvar,nvar), diag(nvar,nvar), upper(nvar,nvar), rhs(nvar)
         real(dp), intent(out) :: row_max(nvar)
         integer, intent(out) :: ierr

         ierr = -1
         if (.not. all(ieee_is_finite(lower))) return
         if (.not. all(ieee_is_finite(diag))) return
         if (.not. all(ieee_is_finite(upper))) return
         row_max = max(maxval(abs(lower), dim=2), maxval(abs(diag), dim=2), maxval(abs(upper), dim=2))
         call guard_row_max(rhs, row_max)
         ierr = 0
      end subroutine separator_row_max


      subroutine guard_row_max(rhs, row_max)
         real(dp), intent(in) :: rhs(:)
         real(dp), intent(inout) :: row_max(:)
         integer :: i

         ! Keep an empty row or an otherwise overflowing RHS in its original units.
         where (row_max < tiny(1d0)) row_max = 1d0
         do i = 1, size(rhs)
            if (row_max(i) < 1d0) then
               if (abs(rhs(i)) > huge(1d0)*row_max(i)) row_max(i) = 1d0
            end if
         end do
      end subroutine guard_row_max


      subroutine forward_substitute(chunk, first, b)
         type(band_chunk), intent(in) :: chunk
         integer, intent(in) :: first
         real(dp), intent(inout) :: b(:,:)
         integer :: j, col, index, pivot_index, length, band_row
         real(dp) :: old_pivot

         ! DGBTF2 stores interchanges and the multipliers for each lower sweep
         ! together. Apply the same pivot-then-update order as DGBTRS.
         if (chunk% kl == 0) return
         band_row = chunk% kl + chunk% ku + 2
         do j = first, chunk% n-1
            index = j-first+1
            pivot_index = chunk% pivots(j)-first+1
            length = min(chunk% kl, chunk% n-j)
            do col = 1, size(b,2)
               old_pivot = b(pivot_index,col)
               b(pivot_index,col) = b(index,col)
               b(index,col) = old_pivot
               call daxpy(length, -old_pivot, chunk% band(band_row,j), 1, b(index+1:index+length,col), 1)
            end do
         end do
      end subroutine forward_substitute


      subroutine solve_recursive_interface(nvar, blocks, matrix, rhs, ierr)
         integer, intent(in) :: nvar, blocks
         real(dp), intent(in) :: matrix(nvar*blocks,nvar*blocks)
         real(dp), intent(inout) :: rhs(nvar,blocks)
         integer, intent(out) :: ierr
         real(dp) :: diagonal(nvar,nvar,blocks), responses(nvar,2*nvar+1,blocks)
         real(dp) :: solution(nvar,blocks), coupling(nvar,nvar)
         integer :: pivots(nvar), stride, block, first, last, left, right, rhs_column

         ierr = -1
         if (blocks < 1) return
         rhs_column = 2*nvar+1
         responses = 0d0
         do block = 1, blocks
            first = (block-1)*nvar+1
            last = block*nvar
            diagonal(:,:,block) = matrix(first:last,first:last)
            if (block > 1) responses(:,:nvar,block) = matrix(first:last,first-nvar:first-1)
            if (block < blocks) responses(:,nvar+1:2*nvar,block) = matrix(first:last,last+1:last+nvar)
            responses(:,rhs_column,block) = rhs(:,block)
         end do

         ! At each level the odd active blocks are independent. Retain their
         ! responses to both neighboring blocks and eliminate them from the
         ! even rows. The remaining Schur complement is block tridiagonal.
         stride = 1
         do
            do block = stride, blocks, 2*stride
               call dgetrf(nvar, nvar, diagonal(:,:,block), nvar, pivots, ierr)
               if (ierr /= 0) return
               call dgetrs('N', nvar, rhs_column, diagonal(:,:,block), nvar, pivots, responses(:,:,block), nvar, ierr)
               if (ierr /= 0) return
            end do
            if (2*stride > blocks) exit

            do block = 2*stride, blocks, 2*stride
               left = block-stride
               right = block+stride
               call dgemm('N', 'N', nvar, nvar, nvar, -1d0, responses(:,:nvar,block), nvar, &
                  responses(:,nvar+1:2*nvar,left), nvar, 1d0, diagonal(:,:,block), nvar)
               if (right <= blocks) call dgemm('N', 'N', nvar, nvar, nvar, -1d0, responses(:,nvar+1:2*nvar,block), nvar, &
                  responses(:,:nvar,right), nvar, 1d0, diagonal(:,:,block), nvar)
               call dgemv('N', nvar, nvar, -1d0, responses(:,:nvar,block), nvar, &
                  responses(:,rhs_column,left), 1, 1d0, responses(:,rhs_column,block), 1)
               if (right <= blocks) call dgemv('N', nvar, nvar, -1d0, responses(:,nvar+1:2*nvar,block), nvar, &
                  responses(:,rhs_column,right), 1, 1d0, responses(:,rhs_column,block), 1)

               call dgemm('N', 'N', nvar, nvar, nvar, -1d0, responses(:,:nvar,block), nvar, &
                  responses(:,:nvar,left), nvar, 0d0, coupling, nvar)
               responses(:,:nvar,block) = coupling
               if (right <= blocks) then
                  call dgemm('N', 'N', nvar, nvar, nvar, -1d0, responses(:,nvar+1:2*nvar,block), nvar, &
                     responses(:,nvar+1:2*nvar,right), nvar, 0d0, coupling, nvar)
                  responses(:,nvar+1:2*nvar,block) = coupling
               else
                  responses(:,nvar+1:2*nvar,block) = 0d0
               end if
            end do
            stride = 2*stride
         end do

         solution = responses(:,rhs_column,:)
         do while (stride > 1)
            stride = stride/2
            do block = stride, blocks, 2*stride
               left = block-stride
               right = block+stride
               if (left >= 1) call dgemv('N', nvar, nvar, -1d0, responses(:,:nvar,block), nvar, &
                  solution(:,left), 1, 1d0, solution(:,block), 1)
               if (right <= blocks) call dgemv('N', nvar, nvar, -1d0, responses(:,nvar+1:2*nvar,block), nvar, &
                  solution(:,right), 1, 1d0, solution(:,block), 1)
            end do
         end do
         if (.not. all(ieee_is_finite(solution))) then
            ierr = -1
            return
         end if
         rhs = solution
      end subroutine solve_recursive_interface


      subroutine solve_recursive_interface_parallel(nvar, blocks, matrix, rhs, ierr, threads)
         integer, intent(in) :: nvar, blocks, threads
         real(dp), intent(in) :: matrix(nvar*blocks,nvar*blocks)
         real(dp), intent(inout) :: rhs(nvar,blocks)
         integer, intent(out) :: ierr
         real(dp) :: diagonal(nvar,nvar,blocks), responses(nvar,2*nvar+1,blocks)
         real(dp) :: solution(nvar,blocks), coupling(nvar,nvar)
         integer :: pivots(nvar), stride, block, first, last, left, right, rhs_column
         integer :: block_status(blocks)

         ierr = -1
         if (blocks < 1) return
         rhs_column = 2*nvar+1
         responses = 0d0
         do block = 1, blocks
            first = (block-1)*nvar+1
            last = block*nvar
            diagonal(:,:,block) = matrix(first:last,first:last)
            if (block > 1) responses(:,:nvar,block) = matrix(first:last,first-nvar:first-1)
            if (block < blocks) responses(:,nvar+1:2*nvar,block) = matrix(first:last,last+1:last+nvar)
            responses(:,rhs_column,block) = rhs(:,block)
         end do

         ! At each level the odd active blocks are independent. Retain their
         ! responses to both neighboring blocks and eliminate them from the
         ! even rows. The remaining Schur complement is block tridiagonal.
         stride = 1
         do
            ! Complete this level's pivots before adjacent rows form their Schur updates.
            !$omp parallel do num_threads(threads) if(threads > 1 .and. 3*stride <= blocks) private(pivots)
            do block = stride, blocks, 2*stride
               call dgetrf(nvar, nvar, diagonal(:,:,block), nvar, pivots, block_status(block))
               if (block_status(block) /= 0) cycle
               call dgetrs('N', nvar, rhs_column, diagonal(:,:,block), nvar, pivots, &
                  responses(:,:,block), nvar, block_status(block))
            end do
            !$omp end parallel do
            do block = stride, blocks, 2*stride
               ierr = block_status(block)
               if (ierr /= 0) return
            end do
            if (2*stride > blocks) exit

            !$omp parallel do num_threads(threads) if(threads > 1 .and. 4*stride <= blocks) &
            !$omp private(left,right,coupling)
            do block = 2*stride, blocks, 2*stride
               left = block-stride
               right = block+stride
               call dgemm('N', 'N', nvar, nvar, nvar, -1d0, responses(:,:nvar,block), nvar, &
                  responses(:,nvar+1:2*nvar,left), nvar, 1d0, diagonal(:,:,block), nvar)
               if (right <= blocks) call dgemm('N', 'N', nvar, nvar, nvar, -1d0, responses(:,nvar+1:2*nvar,block), nvar, &
                  responses(:,:nvar,right), nvar, 1d0, diagonal(:,:,block), nvar)
               call dgemv('N', nvar, nvar, -1d0, responses(:,:nvar,block), nvar, &
                  responses(:,rhs_column,left), 1, 1d0, responses(:,rhs_column,block), 1)
               if (right <= blocks) call dgemv('N', nvar, nvar, -1d0, responses(:,nvar+1:2*nvar,block), nvar, &
                  responses(:,rhs_column,right), 1, 1d0, responses(:,rhs_column,block), 1)

               call dgemm('N', 'N', nvar, nvar, nvar, -1d0, responses(:,:nvar,block), nvar, &
                  responses(:,:nvar,left), nvar, 0d0, coupling, nvar)
               responses(:,:nvar,block) = coupling
               if (right <= blocks) then
                  call dgemm('N', 'N', nvar, nvar, nvar, -1d0, responses(:,nvar+1:2*nvar,block), nvar, &
                     responses(:,nvar+1:2*nvar,right), nvar, 0d0, coupling, nvar)
                  responses(:,nvar+1:2*nvar,block) = coupling
               else
                  responses(:,nvar+1:2*nvar,block) = 0d0
               end if
            end do
            !$omp end parallel do
            stride = 2*stride
         end do

         solution = responses(:,rhs_column,:)
         do while (stride > 1)
            stride = stride/2
            !$omp parallel do num_threads(threads) if(threads > 1 .and. 3*stride <= blocks) private(left,right)
            do block = stride, blocks, 2*stride
               left = block-stride
               right = block+stride
               if (left >= 1) call dgemv('N', nvar, nvar, -1d0, responses(:,:nvar,block), nvar, &
                  solution(:,left), 1, 1d0, solution(:,block), 1)
               if (right <= blocks) call dgemv('N', nvar, nvar, -1d0, responses(:,nvar+1:2*nvar,block), nvar, &
                  solution(:,right), 1, 1d0, solution(:,block), 1)
            end do
            !$omp end parallel do
         end do
         if (.not. all(ieee_is_finite(solution))) then
            ierr = -1
            return
         end if
         rhs = solution
      end subroutine solve_recursive_interface_parallel


      end module star_partitioned_lu
