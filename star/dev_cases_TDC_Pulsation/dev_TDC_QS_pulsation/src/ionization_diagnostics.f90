! Atomic H/He LTE diagnostics. These do not modify the stellar EOS or energy equation.
module ionization_diagnostics

   use const_def, only: dp, avo, kerg, ev2erg, me, planck_h, pi, ln10
   use math_lib, only: exp, log
   use utils_lib, only: is_bad
   use chem_def, only: chem_isos
   use star_def, only: star_info
   use star_lib, only: star_ptr

   implicit none
   private
   public :: ion_num_profile_columns, ion_num_history_columns
   public :: ion_profile_columns, ion_history_columns, solve_hhe_ionization

   integer, parameter :: ion_num_profile_columns = 20, ion_num_history_columns = 20
   ! Successive ionization energies, consistent with MESA's ionization_potentials.
   real(dp), parameter :: chi(3) = [13.598d0, 24.587d0, 54.416d0]*ev2erg
   integer, parameter :: i_energy = 6, i_eps = 10
   integer, parameter :: i_charge_err = 17, i_valid = 18, i_rate_valid = 19, i_metals = 20
   character(len=32), parameter :: profile_names(ion_num_profile_columns) = [character(len=32) :: &
      'ion_H0', 'ion_Hp', 'ion_He0', 'ion_Hep', 'ion_Hepp', &
      'ion_e_H', 'ion_e_HeI', 'ion_e_HeII', 'ion_e_total', &
      'eps_rec_H', 'eps_rec_HeI', 'eps_rec_HeII', 'eps_rec_total', &
      'ion_free_e', 'ion_log_free_e', 'ion_dlog_free_e', &
      'ion_charge_err', 'ion_valid', 'ion_rate_valid', 'ion_metal_mass_frac']
   character(len=32), parameter :: history_names(ion_num_history_columns) = [character(len=32) :: &
      'E_ion_H', 'E_ion_HeI', 'E_ion_HeII', 'E_ion_total', &
      'L_rec_H', 'L_rec_HeI', 'L_rec_HeII', 'L_rec_total', &
      'L_rec_pos_H', 'L_rec_pos_HeI', 'L_rec_pos_HeII', 'L_rec_pos_total', &
      'L_ion_H', 'L_ion_HeI', 'L_ion_HeII', 'L_ion_total', &
      'ion_bad_mass_frac', 'ion_rate_bad_mass_frac', &
      'ion_max_charge_err', 'ion_metal_mass_frac']

contains

   subroutine solve_hhe_ionization(T, rho, yH, yHe, fractions, energy, log_free_e, charge_err, ierr)
      ! yH and yHe are sums of X_i/A_i for each element, in MESA's baryon convention.
      real(dp), intent(in) :: T, rho, yH, yHe
      real(dp), intent(out) :: fractions(5), energy(3), log_free_e, charge_err
      integer, intent(out) :: ierr
      real(dp) :: log_s(3), log_nfull, ymax, wH, wHe, lo, hi, x, q, qions
      integer :: iter

      ierr = 0
      fractions = 0d0
      energy = 0d0
      log_free_e = -99d0
      charge_err = 0d0
      if (is_bad(T) .or. is_bad(rho) .or. is_bad(yH) .or. is_bad(yHe)) then
         ierr = -1
         return
      end if
      if (T <= 0d0 .or. rho <= 0d0 .or. yH < 0d0 .or. yHe < 0d0) then
         ierr = -1
         return
      end if
      ymax = yH + 2d0*yHe
      if (ymax <= 0d0) then
         ierr = -1
         return
      end if

      ! Ground-state partition functions: 2 U_(j+1)/U_j = 1, 4, 1.
      log_s = 1.5d0*(log(2d0*pi*me*kerg/(planck_h*planck_h)) + log(T)) - chi/(kerg*T)
      log_s(2) = log_s(2) + log(4d0)
      log_nfull = log(rho) + log(avo) + log(ymax)
      wH = yH/ymax
      wHe = yHe/ymax

      ! Solve in log(ne/ne_full). The neutrality residual is monotone.
      lo = -700d0
      hi = 0d0
      do iter = 1, 64
         x = 0.5d0*(lo + hi)
         call fractions_at_ne(log_s, log_nfull + x, fractions)
         q = exp(x)
         qions = wH*fractions(2) + wHe*(fractions(4) + 2d0*fractions(5))
         if (q > qions) then
            hi = x
         else
            lo = x
         end if
         if (hi - lo < 1d-12) exit
      end do
      x = 0.5d0*(lo + hi)
      call fractions_at_ne(log_s, log_nfull + x, fractions)
      q = exp(x)
      qions = wH*fractions(2) + wHe*(fractions(4) + 2d0*fractions(5))
      charge_err = abs(q - qions)/max(q, qions, 1d-300)
      if (charge_err > 1d-9 .or. is_bad(charge_err)) then
         ierr = -2
         return
      end if
      log_free_e = (log(ymax) + x)/ln10
      energy(1) = avo*yH*chi(1)*fractions(2)
      energy(2) = avo*yHe*chi(2)*(fractions(4) + fractions(5))
      energy(3) = avo*yHe*chi(3)*fractions(5)
   end subroutine solve_hhe_ionization


   subroutine fractions_at_ne(log_s, log_ne, f)
      real(dp), intent(in) :: log_s(3), log_ne
      real(dp), intent(out) :: f(5)
      real(dp) :: a(2), b(3)

      a = [0d0, log_s(1) - log_ne]
      b = [0d0, log_s(2) - log_ne, log_s(2) + log_s(3) - 2d0*log_ne]
      a = exp(max(-700d0, a - maxval(a)))
      b = exp(max(-700d0, b - maxval(b)))
      f(1:2) = a/sum(a)
      f(3:5) = b/sum(b)
   end subroutine fractions_at_ne


   subroutine get_abundances(s, xa, yH, yHe, metals, ierr)
      type(star_info), pointer :: s
      real(dp), intent(in) :: xa(:)
      real(dp), intent(out) :: yH, yHe, metals
      integer, intent(out) :: ierr
      integer :: j, cid

      ierr = 0
      yH = 0d0
      yHe = 0d0
      metals = 0d0
      do j = 1, s% species
         if (is_bad(xa(j)) .or. xa(j) < 0d0) then
            ierr = -1
            return
         end if
         cid = s% chem_id(j)
         select case(chem_isos% Z(cid))
         case(1)
            yH = yH + xa(j)/real(chem_isos% Z_plus_N(cid), dp)
         case(2)
            yHe = yHe + xa(j)/real(chem_isos% Z_plus_N(cid), dp)
         case default
            metals = metals + xa(j)
         end select
      end do
   end subroutine get_abundances


   subroutine cell_diagnostics(s, k, rates_ready, v)
      type(star_info), pointer :: s
      integer, intent(in) :: k
      logical, intent(in) :: rates_ready
      real(dp), intent(out) :: v(ion_num_profile_columns)
      real(dp) :: yH, yHe, metals, f(5), e(3), f_start(5), e_start(3)
      real(dp) :: log_free_e, charge_err, unused_log_free_e, unused_charge_err
      real(dp) :: lnT_start, lnd_start
      integer :: ierr

      ! Invalid diagnostics are zero with validity flags cleared, never silently treated as valid.
      v = 0d0
      call get_abundances(s, s% xa(:,k), yH, yHe, metals, ierr)
      if (ierr /= 0) return
      v(i_metals) = metals
      call solve_hhe_ionization(s% T(k), s% rho(k), yH, yHe, f, e, log_free_e, charge_err, ierr)
      if (ierr /= 0) return
      v(1:5) = f
      v(i_energy:i_energy+2) = e
      v(i_energy+3) = sum(e)
      v(14) = exp(ln10*log_free_e)
      v(15) = log_free_e
      v(16) = log_free_e - s% lnfree_e(k)/ln10
      v(i_charge_err) = charge_err
      v(i_valid) = 1d0

      ! xh_start is saved on the solver mesh in struct_burn_mix::save_start_values.
      if (.not. rates_ready) return
      if (is_bad(s% dt) .or. s% dt <= 0d0) return
      if (.not. associated(s% xh_start) .or. .not. associated(s% xa_start)) return
      if (s% i_lnT <= 0 .or. s% i_lnd <= 0) return
      lnT_start = s% xh_start(s% i_lnT,k)
      lnd_start = s% xh_start(s% i_lnd,k)
      if (is_bad(lnT_start) .or. is_bad(lnd_start)) return
      if (abs(lnT_start) > 700d0 .or. abs(lnd_start) > 700d0) return
      call get_abundances(s, s% xa_start(:,k), yH, yHe, metals, ierr)
      if (ierr /= 0) return
      call solve_hhe_ionization(exp(lnT_start), exp(lnd_start), yH, yHe, &
         f_start, e_start, unused_log_free_e, unused_charge_err, ierr)
      if (ierr /= 0) return
      v(i_eps:i_eps+2) = (e_start - e)/s% dt
      v(i_eps+3) = sum(v(i_eps:i_eps+2))
      v(i_rate_valid) = 1d0
   end subroutine cell_diagnostics


   subroutine ion_profile_columns(id, n, nz, names, vals, rates_ready, ierr, enabled)
      integer, intent(in) :: id, n, nz
      character(len=*), intent(out) :: names(n)
      real(dp), intent(out) :: vals(nz,n)
      logical, intent(in) :: rates_ready
      integer, intent(out) :: ierr
      logical, intent(in), optional :: enabled
      type(star_info), pointer :: s
      real(dp) :: v(ion_num_profile_columns)
      integer :: k

      ierr = 0
      if (n /= ion_num_profile_columns) then
         ierr = -1
         return
      end if
      names = profile_names
      vals = 0d0
      if (present(enabled)) then
         if (.not. enabled) return
      end if
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      if (nz /= s% nz) then
         ierr = -1
         return
      end if
      do k = 1, nz
         call cell_diagnostics(s, k, rates_ready, v)
         vals(k,:) = v
      end do
   end subroutine ion_profile_columns


   subroutine ion_history_columns(id, n, names, vals, rates_ready, ierr, enabled)
      integer, intent(in) :: id, n
      character(len=*), intent(out) :: names(n)
      real(dp), intent(out) :: vals(n)
      logical, intent(in) :: rates_ready
      integer, intent(out) :: ierr
      logical, intent(in), optional :: enabled
      type(star_info), pointer :: s
      real(dp) :: v(ion_num_profile_columns), dm, mass
      integer :: k

      ierr = 0
      if (n /= ion_num_history_columns) then
         ierr = -1
         return
      end if
      names = history_names
      vals = 0d0
      if (present(enabled)) then
         if (.not. enabled) then
            ! Disabled diagnostics have no valid envelope mass.
            vals(17:18) = 1d0
            return
         end if
      end if
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      mass = sum(s% dm(1:s% nz))
      if (mass <= 0d0) then
         ierr = -1
         return
      end if
      do k = 1, s% nz
         call cell_diagnostics(s, k, rates_ready, v)
         dm = s% dm(k)
         vals(1:3) = vals(1:3) + v(i_energy:i_energy+2)*dm
         vals(5:7) = vals(5:7) + v(i_eps:i_eps+2)*dm
         vals(9:11) = vals(9:11) + max(0d0, v(i_eps:i_eps+2))*dm
         vals(13:15) = vals(13:15) + max(0d0, -v(i_eps:i_eps+2))*dm
         vals(17) = vals(17) + (1d0 - v(i_valid))*dm/mass
         vals(18) = vals(18) + (1d0 - v(i_rate_valid))*dm/mass
         vals(19) = max(vals(19), v(i_charge_err))
         vals(20) = vals(20) + v(i_metals)*dm/mass
      end do
      vals(4) = sum(vals(1:3))
      vals(8) = sum(vals(5:7))
      vals(12) = sum(vals(9:11))
      vals(16) = sum(vals(13:15))
   end subroutine ion_history_columns

end module ionization_diagnostics
