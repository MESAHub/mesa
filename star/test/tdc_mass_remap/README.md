# Turbulent energy during mass adjustment and cell merges

## Mass adjustment

This regression calls the private `adjust_mass` implementation in the current
source build. It checks identity, zero turbulence, cold accretion, wind energy
export, the limit of vanishing mass change, repeated calls from an unchanged
checkpoint, and the face shared by changed and unchanged cells. Independent cell
averaging checks the total turbulent-energy budget. Additional intersection
checks cover incoming and outgoing mass, including a single cell.

The four-cell tests keep the innermost cell mass fixed. Accreted material
carries zero turbulent energy. The single-cell tests check accretion and
mass intersections at the boundaries.

## Cell merges

The 15 `check_merge` cases call `remap_tdc_merge` in
`star/private/adjust_mesh_split_merge.f90`. The three convective speeds
correspond to the outer face, the shared face removed by the merge, and the
inner face. The second argument gives the expected decision (`.true.` to
merge, `.false.` to reject).

The test includes the neighboring cells because they share the two surviving
faces. It checks conservation of turbulent energy to a relative tolerance of
$5 \times 10^{-14}$ using

$$
E_{\rm turb} = \frac{3}{4}\sum_k \Delta m_k (v_{c,k}^2 + v_{c,k+1}^2).
$$

The surviving speeds must stay within the original range. A face with zero
speed must stay at zero. For `[0, 2, 0]` the routine must reject the merge
because only the disappearing face carries turbulent energy. The surface
speed stays fixed. The speed at the inner boundary is zero.

## Running the regression

Build the star library with the same SDK and build settings as the test.

```sh
export MESA_DIR=/path/to/mesa
make -C "$MESA_DIR/star/test/tdc_mass_remap" run
```

These tests call the remap routines directly. Cell splits, retries, and
photo restarts require stellar model tests.
