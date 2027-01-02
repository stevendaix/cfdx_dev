# BFS experiment: three velocity-block Jacobi sweeps

This experiment changes only the two approximate momentum inverses in the
full BlockLocal or SIMPLE coupled preconditioner. The pressure Schur
operator, pressure AMG, assembled coupled system, restart policy and all
linear and nonlinear gates stay unchanged. It neither activates SST nor
qualifies a physical case.

For a signed frozen velocity block B and the existing cell-block inverse M,
the experiment computes x = M r and then applies x += M (r - B x) twice.
The momentum-only CSR products exclude the pressure columns. The Schur is
still assembled with the original local inverse. The selector
`CFDX_COUPLED_VELOCITY_SWEEPS_V1=3` is explicit and off by default; unset
or `1` gives the original path. PCD and alternative factorizations are
not silently switched.

## Matched reduced BFS checks

Both arms used the same HDF5 case, SST settings, initial guess, outer budget,
BlockLocal Schur and production pressure AMG. For each mesh, the capture
of A, b and x0 at the linear solve matches byte for byte between arms.
The serial HDF5 production executable was built without optimization for
these functional tests. It ran one outer iteration per case.

| Cells | Local inverse | First FGMRES result | Reported true relative residual |
| --- | --- | --- | --- |
| 192 | One pass | 65 iterations, converged | 8.22e-13 |
| 192 | Three passes | 28 iterations, converged | 4.72e-13 |
| 768 | One pass | 2,000 iterations, not converged | 6.17e-3 |
| 768 | Three passes | 71 iterations, converged | 7.83e-13 |

The accepted linear solves did not make the one-iteration runs satisfy the
nonlinear SST/continuity gates. This is not a production speedup or a
qualification on the 20,540-cell mesh.

In a separate pinned CPU frozen-system replay, the same native FGMRES and
pressure AMG were used with restart 50, a 300-iteration cap, and relative
tolerance 1e-10. Five alternating pairs on 768 cells took a median 194.7 ms
with one velocity action (target not reached) and 36.7 ms with three
(50 iterations, independent full residual 7.96e-11). This measures setup
plus linear solve on one frozen system, not the physical simulation.

For reproducibility, start with BlockLocal and a fixed one-outer-iteration
budget, set `CFDX_BFS_STAGE_TRACE=1`, set a unique
`CFDX_CAPTURE_COUPLED_PREFIX` per reduced run, and compare
`COUPLED_LINEAR_END` and the three capture hashes. Change only
`CFDX_COUPLED_VELOCITY_SWEEPS_V1` from `1` to `3`. The current capture
helper has a 6,000-unknown cap and should not be enabled on the full mesh.
