# Star LNA contour regression

After installing MESA, run the test against the private Star module.

```sh
make -C "$MESA_DIR/star/test/star_lna_contour" run
```

The test compares the recovered roots with known complex pairs. It
recomputes the row residuals of $Ax=\sigma Bx$ using the original matrices.
Cases cover unequal bandwidths, singular $B$, close and crowded roots,
changes of units, a fixed surface and both kick normalizations. An empty
window succeeds with no roots. Ambiguous boundary roots, repeated roots,
invalid matrices and tied frequencies must return failure without any
partial result so the driver can retry with a reduced solve.
