# Quasi-star pulsation at model 1100

This short development case follows a quasi-star envelope from model 1000 to
1105. It tests the Star LNA contour solver during evolution, the work
integral, a single velocity kick and the first five steps after the kick.
The calculation is too short to measure nonlinear growth.

## Run

Use a MESA installation with the contour solver and set `MESA_DIR` to its
checkout. From this case directory, use the reference thread settings.

```sh
export OMP_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
make
./rn > run.log 2>&1
```

[`rn`](rn) copies [the header](inlist_pulses_header) to `inlist`.
[`rn1`](rn1) copies [the model 1000 photo](mod_dir/x00001000) to
`restart_photo` before invoking MESA. Check for `read restart_photo` and
model 1001 as the first accepted step in `run.log`. A direct launch without
that photo starts a fresh relaxation from [the QUEST model](mod_dir/1142_2p5d5_BH30.mod).
The photo uses the native binary format of the reference build. Use a
compatible MESA build and platform.

## Inputs

The original model has initial mass $2.5\times10^5\,M_\odot$. The source
files, model, column lists and PGSTAR settings come from
`QS_models/zenodo/test/2p5d5_Msun`. The [case Makefile](Makefile) uses
`MESA_DIR` and builds the local ionization diagnostics. Both pulsation
includes are in [src](src). Keep them with the photo because the
[pulsation hooks](src/run_star_extras_TDC_pulsation.inc) restore its cycle data.

The photo and [evolution controls](inlist_pulses) come from
`QS_models/zenodo/test/atmosphere_2d5/runs/comoving_2p5d5_alpha2` at MESA
revision `ea229dd35`. This preserves the original model 1000 background,
cell velocity `u`, time-dependent convection with `TDC_alpha_M = 2d0`,
SPIKE hydro solve and comoving atmosphere matched at model 1100. The
current QS template starts LNA earlier and uses different mesh weights.
Relative to the archived run, this case changes the solver to `contour`,
sets the upper frequency to $6\times10^{-4}$ microhertz, disables raw mode
output and lowers `max_model_number` to 1105. It sets
`split_merge_amr_nz_baseline = 583` to obtain 1000 active zones at model
1100. PGSTAR stays off.

## Check the 1000-zone calculation

[`maybe_do_star_LNA`](../../job/run_star_support.f90) runs after model 1100
has been accepted and before advancing to 1101. Check for a single kick
from mode 1 with fraction 1 and surface speed 5 km/s. The terminal period
index starts at zero. The measured peak was 5.049344 km/s at zone 826.
The next accepted history entry at model 1101 had `v_surf_km_s` near
5.003958. The mesh reached 1001 zones at model 1105.

These values use the default `star_LNA_kick_normalization = 'surface'`.
With `'peak'`, the largest absolute velocity in the envelope is 5 km/s
and the surface velocity depends on the mode shape and phase.

For the selected root $\sigma=\sigma_R+i\sigma_I$ in inverse seconds,

$$
\nu_{\mu\mathrm{Hz}}=10^6\frac{\sigma_I}{2\pi},\qquad
P_{\mathrm{days}}=\frac{2\pi}{86400\sigma_I},\qquad
\eta=4\pi\frac{\sigma_R}{\sigma_I}.
$$

Check the selected root in `LNA/star_LNA_period_growth.data` and the
sum of `total_work` in `LNA/star_LNA_work_1.data`. Require a residual
at most $2\times10^{-7}$. The [work routine](../../private/star_LNA_support.f90)
includes surface, eddy-viscous and Riemann work. The luminosity columns
are separate diagnostics.

| Quantity | This contour run | Archived run with baseline 500 |
| --- | ---: | ---: |
| Zones at model 1100 | 1000 | 925 |
| Period (days) | 26433.59204 | 26432.01872 |
| `logKE_per_cycle` | 0.07251672111 | 0.07159500314 |
| Maximum eigenvector residual | 1.33e-10 | 2.43e-8 |
| Sum of `total_work` | 0.07251671711 | 0.07159500075 |

For a matched comparison, change only `star_LNA_solver` to
`'inverse_iteration'` in a second copy. Leave raw output off. The upper
frequency is a search bound and has no effect on the reduced solver.
To reproduce the original 925-zone mesh, change the AMR baseline back to
500. Changing the mesh changes the background and growth rate. At 1000
zones the two solvers agreed in period to a relative difference below
1e-10 and in the reconstructed kick to 5e-8 km/s. Confirm that
`LOGS/history.data` reaches model 1105 and that `mod_dir/final.mod` is saved.
