# Star LNA Kick Diagnostics

Run from the test case directory.

```sh
conda run -n base python plotting/plot_star_lna_kick.py
```

The script reads the kick model number from `inlist_pulses` and the saved
kick controls from `LNA/star_LNA_period_growth.data` and the eigenfunction
files. It works with `star_LNA_write_raw_modes = .false.`. The history
columns used here are `model_number`, `day`, `time_step_sec`, `v_surf_km_s`,
`v_div_csound_surf` and `num_retries`. The history row at the kick model
precedes the kick. The next row includes the first step of evolution.

[`velocity_kick`](plot_star_lna_kick.py#L98) combines the complex velocities
$V_{mk}$ (`re_v + i im_v`) of the selected modes with fractions $w_m$.
The eigenfunction header identifies face velocity `v` or cell velocity `u`.
The signed target $K$ is `star_LNA_kick_vsurf_km_per_sec` in km/s.

$$
C_k = \frac{1}{\sum_m w_m}\sum_m w_m\frac{V_{mk}}{V_{m j_m}}.
$$

- With `star_LNA_kick_normalization = 'surface'`, $j_m = 1$ and the kick
  is $K\,\mathrm{Re}(C_k/C_1)$. Older files without this control use
  `surface`.
- With `'peak'`, $j_m$ is the first zone maximizing $|V_{mk}|$ for each
  mode. The kick is $K\,\mathrm{Re}(C_k)/\max_j|\mathrm{Re}(C_j)|$.
  The surface velocity can be zero.

The kick is zero below the active LNA envelope.

- `kick_history.png` shows timesteps, surface velocities and retries.
- `kick_profile.png` shows the reconstructed kick, its phase and the first
  accepted steps. It overlays only profiles saved at the requested models.
- `mode_quality.png` shows displacement nodes and growth, with the face
  kinematic check for `v` or the solver residual for `u`.
- `kick_diagnostics.txt` reports the normalization, surface velocity, peak
  speed, peak zone, missing profiles and mode diagnostics.

It does not run or compile MESA.
