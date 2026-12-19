# Star LNA Kick Diagnostics

Run from the test case directory.

```sh
conda run -n base python plotting/plot_star_lna_kick.py
```

The script reads the kick model number from `inlist_pulses`. It uses the saved
LNA mode numbers, fractions and amplitude to reconstruct the kick in km/s.
For one mode the profile is $v_{\rm surf}\,\mathrm{Re}(V_k/V_1)$, where
$V_k$ is `re_v + i im_v`. For several modes it combines the complex ratios
with the specified weights before taking the real part. The eigenfunction
header identifies face velocity `v` or cell velocity `u`.

- `kick_history.png` shows timesteps, surface velocities and retries.
- `kick_profile.png` shows the reconstructed kick, its phase and the first
  accepted steps. It overlays only profiles saved at the requested models.
- `mode_quality.png` shows displacement nodes and growth, with the face
  kinematic check for `v` or the solver residual for `u`.
- `kick_diagnostics.txt` reports the peak speed, its zone, missing profiles
  and the mode diagnostics.

It does not run or compile MESA.
