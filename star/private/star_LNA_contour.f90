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

      module star_lna_contour

      use const_def, only: dp, pi
      use num_lib, only: qsort
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

      implicit none
      private
      public :: contour_mode, solve_star_LNA_contour, star_LNA_fixed_zeros

      type contour_mode
         complex(dp) :: sigma
         complex(dp), allocatable :: x(:)
         real(dp) :: residual
         logical :: velocity_ok = .false.
      end type contour_mode

      integer, parameter :: cap = 6, max_factors = 60000

      contains

      ! Count roots of det(A - sigma*B) on two padded contours. Only expose a
      ! frequency-ordered list after checking both sets of eigenpairs.
      subroutine solve_star_LNA_contour(A, B, nv, kl, ku, fmin, fmax, eta_min, eta_max, &
            tolerance, modes, count, factors, ierr, velocity_slot, peak_velocity)
         real(dp), intent(in) :: A(:,:), B(:,:), fmin, fmax, eta_min, eta_max, tolerance
         integer, intent(in) :: nv, kl, ku
         type(contour_mode), allocatable, intent(out) :: modes(:)
         integer, intent(out) :: count, factors, ierr
         integer, intent(in), optional :: velocity_slot
         logical, intent(in), optional :: peak_velocity
         integer :: n, ld, i, iv
         integer, allocatable :: ipiv(:)
         logical, allocatable :: fixed_zero(:)
         real(dp) :: unit
         real(dp), allocatable :: scale(:), As(:,:)
         complex(dp), allocatable :: lu(:,:), Bs(:,:)

         count = 0
         factors = 0
         ierr = -1
         if (.not. all(ieee_is_finite([fmin, fmax, eta_min, eta_max, tolerance]))) return
         if (fmin <= 0d0 .or. fmax <= fmin .or. eta_max <= eta_min .or. tolerance <= 0d0) return
         if (fmin/fmax < 4*tiny(1d0)) return
         n = size(A,1)
         if (n < 1 .or. nv < 1 .or. size(A,2) /= n .or. any(shape(B) /= shape(A))) return
         if (mod(n,nv) /= 0 .or. min(kl,ku) < 0 .or. max(kl,ku) >= n) return
         iv = 0
         if (present(velocity_slot)) iv = velocity_slot
         if (iv < 0 .or. iv > nv) return
         ld = kl + ku + 1
         unit = 2*pi*1d-6*fmax
         if (unit < tiny(1d0) .or. .not. ieee_is_finite(unit)) return
         allocate(scale(n), As(ld,n), Bs(ld,n), lu(kl+ld,n), ipiv(n), fixed_zero(n), modes(n), stat=ierr)
         if (ierr /= 0) return
         call scale_bands(ierr)
         if (ierr /= 0) return
         call star_LNA_fixed_zeros(A, B, kl, ku, fixed_zero)
         call search(fmin/fmax, 1d0, 0, ierr)
         if (ierr /= 0) then
            count = 0
            return
         end if
         do i = 1, count
            modes(i)%sigma = unit*modes(i)%sigma
            modes(i)%x = scale*modes(i)%x
         end do

      contains

         subroutine scale_bands(ierr)
            integer, intent(out) :: ierr
            integer :: i, j, k, l, nr
            integer, allocatable :: idx(:)
            real(dp), allocatable :: peak(:,:), row(:), ratios(:)
            real(dp) :: value, slot(nv)

            ! Use the median ratio to the first variable in rows containing both.
            allocate(peak(n,nv), row(n), ratios(n), idx(n), stat=ierr)
            if (ierr /= 0) return
            ierr = -1
            peak = 0d0
            do j = 1, n
               k = mod(j-1,nv) + 1
               do i = max(1,j-ku), min(n,j+kl)
                  value = abs(A(i,j)) + unit*abs(B(i,j))
                  if (.not. ieee_is_finite(value)) return
                  peak(i,k) = max(peak(i,k), value)
               end do
            end do
            if (any(maxval(peak,dim=2) < tiny(1d0))) return
            slot = 1d0
            do k = 2, nv
               nr = 0
               do i = 1, n
                  if (min(peak(i,1),peak(i,k)) <= 0d0) cycle
                  nr = nr + 1
                  ratios(nr) = log(peak(i,1)) - log(peak(i,k))
               end do
               if (nr == 0) cycle
               call qsort(idx, nr, ratios)
               value = (ratios(idx((nr+1)/2)) + ratios(idx(nr/2+1)))/2
               if (value < log(tiny(1d0)) .or. value >= log(huge(1d0))) return
               slot(k) = exp(value)
            end do

            ! z = sigma/unit, x = scale*v. Store R*A*D and unit*R*B*D in bands.
            row = 0d0
            As = 0d0
            Bs = 0d0
            do j = 1, n
               scale(j) = slot(mod(j-1,nv)+1)
               do i = max(1,j-ku), min(n,j+kl)
                  row(i) = row(i) + (abs(A(i,j)) + unit*abs(B(i,j)))*scale(j)
               end do
            end do
            if (any(row < tiny(1d0)) .or. .not. all(ieee_is_finite(row))) return
            do j = 1, n
               do i = max(1,j-ku), min(n,j+kl)
                  l = ku + 1 + i - j
                  As(l,j) = A(i,j)*scale(j)/row(i)
                  Bs(l,j) = B(i,j)*unit*scale(j)/row(i)
               end do
               if (maxval(abs(As(:,j)) + abs(Bs(:,j))) == 0d0) return
            end do
            ierr = 0
         end subroutine scale_bands


         subroutine factor(z, ierr)
            complex(dp), intent(in) :: z
            integer, intent(out) :: ierr

            ierr = -1
            if (factors >= max_factors .or. .not. ieee_is_finite(abs(z))) return
            factors = factors + 1
            lu(kl+1:,:) = As - z*Bs
            call ZGBTRF(n, n, kl, ku, lu, kl+ld, ipiv, ierr)
         end subroutine factor


         subroutine logdet_delta(z, dz, delta, ierr)
            complex(dp), intent(in) :: z, dz
            complex(dp), intent(out) :: delta
            integer, intent(out) :: ierr
            integer :: j, side, parity
            real(dp) :: length, angle, magnitude
            complex(dp) :: u

            ! Take the difference of the pivot logs, including row permutation parity.
            ierr = -1
            if (z+dz == z .or. z-dz == z) return
            length = 0d0
            angle = 0d0
            parity = 0
            do side = -1, 1, 2
               call factor(z + side*dz, ierr)
               if (ierr /= 0) return
               do j = 1, n
                  u = lu(ld,j)
                  magnitude = abs(u)
                  if (magnitude < tiny(1d0) .or. .not. ieee_is_finite(magnitude)) then
                     ierr = -1
                     return
                  end if
                  length = length + side*log(magnitude)
                  angle = angle + side*atan2(aimag(u),real(u,dp))
                  if (ipiv(j) /= j) parity = parity + 1
               end do
            end do
            angle = angle + mod(parity,2)*pi
            delta = cmplx(length, modulo(angle + pi, 2*pi) - pi, kind=dp)
         end subroutine logdet_delta


         ! For the root count and power sums, see Delves and Lyness (1967),
         ! Math. Comp. 21, 543, https://doi.org/10.1090/S0025-5718-1967-0228165-4
         subroutine contour_moments(lo, hi, emin, emax, order, h, nroots, m, center, pole, ierr)
            real(dp), intent(in) :: lo, hi, emin, emax, h
            integer, intent(in) :: order
            integer, intent(out) :: nroots, ierr
            complex(dp), intent(out) :: m(0:cap+1), center, pole
            integer :: nf, ne, i, k, n
            real(dp) :: step, eta, width, nodes(order), weights(order), tail(2,order)
            real(dp), allocatable :: freq(:)
            complex(dp) :: slope(27), q, term
            complex(dp), allocatable :: edge(:), z(:), w(:)

            ierr = -1
            nroots = 0
            if (lo <= 0d0 .or. hi <= lo .or. emin >= emax .or. h <= 0d0 .or. order < 2) return
            call contour_gauss_rule(order, nodes, weights, tail, ierr)
            if (ierr /= 0) return

            ! Space the frequency panels geometrically. Resolve small growth rates at both ends.
            nf = max(1, ceiling(log(hi/lo)/log(2d0)))
            allocate(freq(0:nf), z(max_factors/2), w(max_factors/2), stat=ierr)
            if (ierr /= 0) return
            freq(0) = lo
            do i = 1, nf - 1
               freq(i) = lo*exp(i*log(hi/lo)/nf)
            end do
            freq(nf) = hi
            step = min(2d0, 4*pi*(hi - lo)/hi/3)
            ne = 1
            slope(1) = cmplx(emin/(4*pi), 1d0, kind=dp)
            do i = -12, 12
               eta = 0d0
               if (i /= 0) eta = sign(step*4d0**(abs(i) - 1), real(i,dp))
               if (eta <= emin .or. eta >= emax) cycle
               ne = ne + 1
               slope(ne) = cmplx(eta/(4*pi), 1d0, kind=dp)
            end do
            ne = ne + 1
            slope(ne) = cmplx(emax/(4*pi), 1d0, kind=dp)
            edge = [lo*slope(1:ne), freq(1:nf)*slope(ne), hi*slope(ne-1:1:-1), freq(nf-1:0:-1)*slope(1)]

            n = 0
            do i = 1, size(edge) - 1
               call contour_panel(edge(i), edge(i+1), 0, h, nodes, weights, tail, z, w, n, ierr)
               if (ierr /= 0) return
            end do

            ierr = -1
            m = 0d0
            m(0) = sum(w(:n))
            if (.not. (abs(m(0)) < real(huge(nroots),dp))) return
            nroots = nint(real(m(0),dp))
            if (nroots < 0 .or. abs(m(0) - nroots) >= 1d-3) return

            ! Use the first unmapped moment to widen the map for strongly damped roots.
            center = cmplx(0d0, (lo + hi)/2, kind=dp)
            width = abs(real(sum(w(:n)*z(:n)),dp))/max(1, nroots)
            pole = center - cmplx(0d0, min(hi + lo, max(hi - lo, width)), kind=dp)
            do i = 1, n
               q = (z(i) - center)/(z(i) - pole)
               term = w(i)
               do k = 1, cap + 1
                  term = term*q
                  m(k) = m(k) + term
               end do
            end do
            if (.not. all(abs(m) <= huge(1d0))) return
            ierr = 0
         end subroutine contour_moments


         subroutine contour_gauss_rule(order, nodes, weights, tail, ierr)
            integer, intent(in) :: order
            real(dp), intent(out) :: nodes(order), weights(order), tail(2,order)
            integer, intent(out) :: ierr
            integer :: i, k, iter
            real(dp) :: t, p0, p1, p2, deriv, dt

            ! The last two Legendre polynomials test convergence on each panel.
            ierr = -1
            do i = 1, order
               t = -cos(pi*(i - 0.25d0)/(order + 0.5d0))
               do iter = 1, 20
                  p1 = 1d0
                  p2 = t
                  do k = 2, order
                     p0 = p1
                     p1 = p2
                     p2 = ((2*k - 1)*t*p1 - (k - 1)*p0)/k
                  end do
                  deriv = order*(p1 - t*p2)/(1d0 - t*t)
                  dt = p2/deriv
                  if (abs(dt) <= epsilon(t)) exit
                  t = t - dt
               end do
               if (iter > 20) return
               nodes(i) = t
               weights(i) = 2d0/((1d0 - t*t)*deriv*deriv)
               tail(:,i) = [p0, p1]
            end do
            ierr = 0
         end subroutine contour_gauss_rule


         recursive subroutine contour_panel(a, b, level, h, nodes, weights, tail, z, w, n, ierr)
            complex(dp), intent(in) :: a, b
            integer, intent(in) :: level
            real(dp), intent(in) :: h, nodes(:), weights(:), tail(:,:)
            complex(dp), intent(inout) :: z(:), w(:)
            integer, intent(inout) :: n
            integer, intent(out) :: ierr
            integer :: i, last
            complex(dp) :: mid, dz, d
            real(dp) :: phase

            ierr = -1
            last = n + size(nodes)
            if (last > size(z)) return
            mid = (a + b)/2
            dz = (b - a)/2
            phase = 0d0
            do i = 1, size(nodes)
               z(n+i) = mid + dz*nodes(i)
               call logdet_delta(z(n+i), h*dz, d, ierr)
               if (ierr /= 0) return
               phase = max(phase, abs(aimag(d)))
               w(n+i) = weights(i)*d/cmplx(0d0, 4*pi*h, kind=dp)
            end do
            ierr = -1
            if (.not. all(abs(w(n+1:last)) <= huge(1d0))) return
            if (phase >= pi/4 .or. maxval(abs(matmul(tail, w(n+1:last)))) > 6d-4) then
               if (level >= 10) return
               ! The two children replace all samples from this panel.
               call contour_panel(a, mid, level+1, h, nodes, weights, tail, z, w, n, ierr)
               if (ierr /= 0) return
               call contour_panel(mid, b, level+1, h, nodes, weights, tail, z, w, n, ierr)
               return
            end if
            n = last
            ierr = 0
         end subroutine contour_panel


         subroutine contour_seeds(nroots, m, center, pole, z, ierr)
            integer, intent(in) :: nroots
            complex(dp), intent(in) :: m(0:cap+1), center, pole
            complex(dp), intent(out) :: z(cap)
            integer, intent(out) :: ierr
            integer :: k
            real(dp) :: rwork(2*cap)
            complex(dp) :: coef(0:cap), companion(cap,cap), q(cap), vl(1,1), vr(1,1), work(4*cap)

            ierr = -1
            z = 0d0
            if (nroots < 0 .or. nroots > cap) return
            ierr = 0
            if (nroots == 0) return

            ! Newton identities for the monic polynomial in the mapped frequency.
            coef(0) = 1d0
            do k = 1, nroots
               coef(k) = -sum(coef(0:k-1)*m(k:1:-1))/k
            end do
            companion = 0d0
            companion(1,1:nroots) = -coef(1:nroots)
            do k = 2, nroots
               companion(k,k-1) = 1d0
            end do
            call ZGEEV('N', 'N', nroots, companion, cap, q, vl, 1, vr, 1, work, size(work), rwork, ierr)
            if (ierr /= 0) return
            if (.not. all(abs(q(:nroots)) < 1d0)) then
               ierr = -1
               return
            end if
            z(:nroots) = (center - pole*q(:nroots))/(1d0 - q(:nroots))
         end subroutine contour_seeds


         subroutine refine(z, scan, mode, ierr)
            complex(dp), intent(inout) :: z
            integer, intent(in) :: scan
            type(contour_mode), intent(out) :: mode
            integer, intent(out) :: ierr
            integer :: iter, i, j, k
            real(dp) :: h, err, norm(n)
            complex(dp) :: delta, step, s, v(n), y(n), ax(n), bx(n)

            ! First take Newton steps with F/F' from the log derivative.
            do iter = 1, 8
               h = 1d-10*abs(z)
               call logdet_delta(z, cmplx(h,0d0,kind=dp), delta, ierr)
               if (ierr /= 0) return
               ierr = -1
               if (abs(delta) <= tiny(1d0)) return
               step = 2*h/delta
               if (abs(step) < 1d-9*abs(z)) exit
               z = z - step
            end do

            ! Use independent deterministic starts without changing the model RNG.
            z = z + 1d-12*abs(z)
            do i = 1, n
               v(i) = cmplx(sin(real(i*scan,dp)), cos(real(i*(scan+1),dp)), kind=dp)
            end do
            mode%residual = huge(1d0)
            do iter = 1, 8
               if (iter == 1 .or. iter > 3) then
                  call factor(z, ierr)
                  if (ierr /= 0) return
               end if
               call ZGBMV('N', n, n, kl, ku, (1d0,0d0), Bs, ld, v, 1, (0d0,0d0), y, 1)
               call ZGBTRS('N', n, kl, ku, 1, lu, kl+ld, ipiv, y, n, ierr)
               if (ierr /= 0) return
               ierr = -1
               where (fixed_zero) y = 0d0
               k = maxloc(abs(y),dim=1)
               if (abs(y(k)) <= tiny(1d0) .or. .not. ieee_is_finite(abs(y(k)))) return
               if (iter >= 3) z = z + v(k)/y(k)
               v = y/y(k)
               if (iter < 3) cycle

               ! Check the original equations, including all algebraic rows.
               s = unit*z
               y = scale*v
               ax = 0d0
               bx = 0d0
               norm = 0d0
               do j = 1, n
                  do i = max(1,j-ku), min(n,j+kl)
                     ax(i) = ax(i) + A(i,j)*y(j)
                     bx(i) = bx(i) + B(i,j)*y(j)
                     norm(i) = norm(i) + (abs(A(i,j)) + abs(s)*abs(B(i,j)))*abs(y(j))
                  end do
               end do
               if (.not. all(ieee_is_finite(norm)) .or. maxval(norm) == 0d0) return
               ax = ax - s*bx
               if (.not. all(ieee_is_finite(abs(ax)))) return
               if (any(norm == 0d0 .and. abs(ax) /= 0d0)) return
               where (norm == 0d0) norm = 1d0
               err = maxval(abs(ax)/norm)
               if (err < mode%residual) then
                  mode%sigma = z
                  mode%x = v
                  mode%residual = err
               end if
               if (err < min(3d-11,tolerance)) exit
            end do
            if (mode%residual < min(1d-8,tolerance)) ierr = 0
         end subroutine refine


         logical function valid(roots, nr, m, center, pole)
            type(contour_mode), intent(in) :: roots(:)
            integer, intent(in) :: nr
            complex(dp), intent(in) :: m(0:cap+1), center, pole
            complex(dp) :: q(nr), z
            integer :: j

            valid = .false.
            if (size(roots) /= nr) return
            do j = 1, nr
               z = roots(j)%sigma
               if (aimag(z) <= 0d0 .or. .not. ieee_is_finite(abs(z))) return
               if (any(abs(roots(:j-1)%sigma - z) <= 1d-8*abs(z))) return
               if (abs(z - center) >= abs(z - pole)) return
               q(j) = (z - center)/(z - pole)
            end do
            do j = 1, cap + 1
               if (abs(sum(q**j) - m(j)) >= 2d-3) return
            end do
            valid = .true.
         end function valid


         logical function agree(left, right)
            type(contour_mode), intent(in) :: left, right
            complex(dp) :: z, t
            real(dp) :: overlap

            z = left%sigma
            t = right%sigma
            overlap = abs(dot_product(left%x,right%x))/(norm2(abs(left%x))*norm2(abs(right%x)))
            agree = abs(aimag(z)-aimag(t)) < 1d-7*aimag(z) .and. &
               4*pi*abs(real(z,dp)/aimag(z) - real(t,dp)/aimag(t)) < 1d-6 .and. &
               min(abs(real(z,dp)),abs(real(t,dp))) > 3*abs(real(z-t,dp)) .and. overlap > 0.999999d0
         end function agree


         logical function same_velocity(left, right)
            type(contour_mode), intent(in) :: left, right
            complex(dp) :: v, w
            integer :: j, pivot

            ! The slot scale cancels. Both passes must agree on the phase reference.
            same_velocity = .false.
            pivot = iv
            if (present(peak_velocity)) then
               if (peak_velocity) then
                  j = maxloc(abs(left%x(iv::nv)),dim=1)
                  if (j /= maxloc(abs(right%x(iv::nv)),dim=1)) return
                  pivot = iv + (j-1)*nv
               end if
            end if
            if (min(abs(left%x(pivot)),abs(right%x(pivot))) <= tiny(1d0)) return
            if (min(abs(left%x(pivot)),abs(right%x(pivot)))*scale(iv) <= 1d-99) return
            do j = iv, n, nv
               v = left%x(j)/left%x(pivot)
               w = right%x(j)/right%x(pivot)
               if (.not. (abs(v-w) <= 1d-6*max(1d0,abs(v),abs(w)))) return
            end do
            same_velocity = .true.
         end function same_velocity


         recursive subroutine search(lo, hi, depth, ierr)
            real(dp), intent(in) :: lo, hi
            integer, intent(in) :: depth
            integer, intent(out) :: ierr
            integer :: nr, scan, mult, order, j, k, op_err, parts, first, kept, previous
            real(dp) :: low, high, pad, margin, f, eta, df, de, l, r
            complex(dp) :: m(0:cap+1), center, pole, seeds(cap)
            type(contour_mode) :: roots(cap), trial(cap), tmp

            ierr = -1
            parts = 2
            previous = 0
            scans: do scan = 1, 2
               margin = merge(0.025d0,0.045d0,scan == 1)
               low = lo - margin*min(lo,hi-lo)
               high = hi + margin*(hi-lo)
               pad = min(0.2d0 + 0.3d0*scan, (0.05d0 + 0.05d0*scan)*(eta_max-eta_min))
               do mult = 1, 2
                  order = merge(14,22,scan == 1)*mult
                  call contour_moments(low, high, eta_min-pad, eta_max+pad, order, &
                     1d-4/(scan*mult), nr, m, center, pole, op_err)
                  if (op_err /= 0) cycle
                  if (nr > cap) then
                     parts = (nr + 3)/4
                     exit
                  end if
                  call contour_seeds(nr, m, center, pole, seeds, op_err)
                  if (op_err /= 0) cycle
                  do j = 1, nr
                     call refine(seeds(j), scan, trial(j), op_err)
                     if (op_err /= 0) exit
                  end do
                  if (op_err /= 0) cycle
                  if (.not. valid(trial(:nr), nr, m, center, pole)) cycle

                  ! Discard only the padding. Roots too close to a cut have ambiguous ownership.
                  kept = 0
                  do j = 1, nr
                     f = aimag(trial(j)%sigma)
                     eta = 4*pi*real(trial(j)%sigma,dp)/f
                     if (f <= low .or. f >= high .or. eta <= eta_min-pad .or. eta >= eta_max+pad) exit
                     df = min(f-lo, hi-f)
                     de = min(eta-eta_min, eta_max-eta)
                     if (df < -1d-7*f .or. de < -1d-6) cycle
                     if (df <= 1d-7*f .or. de <= 1d-6) return
                     kept = kept + 1
                     tmp = trial(j)
                     k = kept
                     do while (k > 1)
                        if (aimag(trial(k-1)%sigma) <= f) exit
                        trial(k) = trial(k-1)
                        k = k - 1
                     end do
                     trial(k) = tmp
                  end do
                  if (j <= nr) cycle
                  do k = 2, kept
                     if (aimag(trial(k)%sigma-trial(k-1)%sigma) <= 1d-7*aimag(trial(k)%sigma)) return
                  end do
                  if (scan == 1) then
                     previous = kept
                     roots(:kept) = trial(:kept)
                     cycle scans
                  end if
                  if (kept /= previous .or. count+kept > n) return
                  do k = 1, kept
                     if (.not. agree(roots(k),trial(k))) return
                     if (iv > 0) trial(k)%velocity_ok = same_velocity(roots(k),trial(k))
                  end do
                  modes(count+1:count+kept) = trial(:kept)
                  count = count + kept
                  ierr = 0
                  return
               end do
               exit scans
            end do scans

            if (depth >= 7 .or. factors >= max_factors) return
            ! Compare children to the exact parent interval, without its margins.
            call contour_moments(lo, hi, eta_min, eta_max, 18, 7.5d-5, nr, m, center, pole, op_err)
            if (op_err /= 0 .or. nr > n) return
            first = count + 1
            l = lo
            do j = 1, parts
               r = lo + (hi-lo)*j/parts
               if (j == parts) r = hi
               call search(l, r, depth+1, op_err)
               if (op_err /= 0) return
               l = r
            end do
            if (valid(modes(first:count), nr, m, center, pole)) ierr = 0
         end subroutine search

      end subroutine solve_star_LNA_contour


      subroutine star_LNA_fixed_zeros(A, B, kl, ku, fixed_zero)
         real(dp), intent(in) :: A(:,:), B(:,:)
         integer, intent(in) :: kl, ku
         logical, intent(out) :: fixed_zero(:)
         integer :: i, j, n, column(size(A,1))
         logical :: changed

         ! For real A, B and nonreal sigma, a row with one remaining variable
         ! forces it to zero. A fixed surface velocity also fixes delta lnR.
         n = size(A,1)
         fixed_zero = .false.
         do
            changed = .false.
            column = 0
            do j = 1, n
               if (fixed_zero(j)) cycle
               do i = max(1,j-ku), min(n,j+kl)
                  if (A(i,j) == 0d0 .and. B(i,j) == 0d0) cycle
                  column(i) = merge(j,-1,column(i) == 0)
               end do
            end do
            do i = 1, n
               if (column(i) <= 0) cycle
               fixed_zero(column(i)) = .true.
               changed = .true.
            end do
            if (.not. changed) exit
         end do
      end subroutine star_LNA_fixed_zeros


      end module star_lna_contour
