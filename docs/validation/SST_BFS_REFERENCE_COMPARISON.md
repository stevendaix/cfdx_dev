# BFS 20,540: SST reference comparison and a sequential-pass experiment

**Status: research only; not a CFDX SST validation.** The inputs below
refer to the archived OpenCFD/OpenFOAM v2606 mesh, not a reconstruction of
the original Driver and Seegmiller experiment.

## Reference contract

| Check | Archived OpenFOAM v2606 case / reference | CFDX A/B case |
| --- | --- | --- |
| Mesh and inlet | 20,540 cells; inlet U = 44.2 m/s, k = 0.00109 m²/s², ω = 181728 s⁻¹ | Same mesh datasets. Imported inlet and uniform internal values are verified against 0.orig. |
| Reynolds number | Nominal tutorial Re_h = 36,000; experimental TMR configuration is distinct | ν = 1.56e-5 m²/s. Use the actual step height and bulk/reference velocity stated for each comparator, not an interchangeable Reynolds label. |
| Lower / upper solid walls | kqRWallFunction, omegaWallFunction, and nutUBlendedWallFunction | wall_k_zero, legacy fixed face omega with factor 6, no v17 owner/G refresh in this A/B. **Not equivalent.** |
| Model | OpenFOAM SST. The Foundation v13 code is a separate implementation reference, not a substitute for the OpenCFD v2606 version. | Experimental SST; keep the stress/production convention, current upwind configuration and all acceptance gates unchanged. |
| Pressure/velocity | OpenFOAM tutorial uses segregated SIMPLE | A/B uses CFDX BlockLocal and the three-pass velocity option from #1287. Compare original-equation residuals rather than iteration counts between codes. |
| Physical reference | TMR gives Driver–Seegmiller reattachment x_r/H = 6.26 ± 0.10, Cf/Cp and profiles. | Not evaluated until carrier and turbulence convergence and balances are demonstrated. This is not a result of a scalar iteration benchmark. |

- [Archived tutorial structure, OpenFOAM-v2606](https://gitlab.com/openfoam/core/openfoam/-/tree/OpenFOAM-v2606/tutorials/incompressible/simpleFoam/backwardFacingStep2D)
- [OpenCFD validation case and wall choices](https://doc.openfoam.com/2606/examples/verification-validation/turbulent/backward-facing-step/)
- [OpenCFD wall functions](https://doc.openfoam.com/2606/tools/processing/models/turbulence/ras/wall-functions/)
- [TMR 2DBFS independent experimental reference](https://tmbwg.github.io/turbmodels/backstep_val.html) and [TMR SST equations/variants](https://tmbwg.github.io/turbmodels/sst.html)
- [OpenFOAM Foundation v13 SST correction order](https://cpp.openfoam.org/v13/kOmegaSSTBase_8C_source.html#l00343)

## Separate numerical method from work elision

The Foundation SST source solves ω before k. It constructs blending and
the cross-diffusion term for the ω step; the k production cap and
destruction use the newly bounded ω, with the model's other prescribed
quantities frozen for the correction. CFDX already has an omega-first
path; this comparison does **not** make CFDX freeze production or change
the wall treatment to match that implementation.

In CFDX the initial outer gradient contraction already used for F1/F2 can
be read again by the first scalar step only if the fields and boundary
epoch are exactly unchanged. In sequential mode the initial k matrix
is discarded before any k solve; a newly assembled k equation uses the
updated ω. The updated k source, sink and diffusion terms in CFDX do not
depend on the cross gradient (it is an ω source). The experiment avoids
that unused calculation, but still recomputes the original omega source
and the returned-state residual. No new model coefficients, tolerances,
wall settings, or convergence criteria are introduced.

## Present BFS evidence

The serial Release A/B in [#1287](https://github.com/stevendaix/cfdx_dev/pull/1287)
reduced first FGMRES time from 23.67 s to 14.71 s. Both arms then entered
SST. This is a linear-stage result only.

The same initial state with the read-only, extra-cost SST diagnostics
reached iteration 200 before the 150 s stop. Both scalar solvers reported
converged; the **nonlinear returned** equation/update gates did not.
The row-scaled ω defect was 7.40e-3 and max ω update 2.84e-2 against
the unchanged 1e-8 absolute target. Local normalized defects were
1.10e-6 (k) and 2.71e-7 (ω). The ω worst cell was 3078, an interior
cell with no wall constraint, rather than the peak-ω wall cell 20539.
The last sampled trend is decreasing; the capped run cannot establish
a permanent stall, global convergence, or qualification.

For an implementation parity test, keep the same carrier state and
separately fingerprint BC epoch, k/ω, F1/F2, signed cross term, limiter
branch, production/destruction and actual unrelaxed residual at interior
cell 3078 and near-wall cell 20539. Apply wall parity as a distinct
experiment (v17 plus owner constraints), not as part of CPU timing.

## Signed-row oracle

The read-only row audit accepts plain solver logs and logs prefixed by
monotonic seconds. A time-censored first SST transport may be audited only
with an explicit flag. It rejects duplicate or malformed rows, a wrong-sign
or missing term, and apparent cross diffusion in the k row. No numerical
acceptance field is derived from this audit.

```bash
python scripts/audit_bfs_sst_progress_rows.py diagnostic.log --allow-censored \
  --mesh bfs20540-block-local.cfdx.h5 \
  --mesh-sha256 b04c5600183265972d63290c2ae92608a0e4d1fb17534ed50e10f6ecaefca3d1
```

Actual frozen log: 46 signed row samples through iteration 200; maximum
closure error divided by the sum of absolute terms = 6.59e-15. The
geometric lookup gives approximate vertex-mean x/H of -15.17 for ω row
3078, -43.57 for k row 3232, and +47.28 for the near-upper-wall peak-ω
cell 20539. The first two samples are upstream of the step, not points
from which to claim a downstream reattachment length. These are vertex
means for location only, not replacements for the CFDX centroids.

## Bounded sequential-work timing

Only for this A/B, use the same serial Release binary, the same pinned CPU,
the same published mesh SHA and thresholds, and the same three-pass velocity
preconditioner. Unset the SST experiment for the control; set
CFDX_SST_REUSE_INITIAL_CROSS_V1=2 for the combined candidate. Mode 1 tests
only reuse of the first contraction. Mode 2 also defers the unused initial
k assembly and discards the unnecessary k-only recomputation of the cross
gradient after the omega update. The nonsequential solvers do not skip
assembly or source work. Both modes are off by default.

Two alternating pairs were stopped after SST iteration 50. Reported gate,
velocity linear-solve, and SST progress lines (iterations 1, 10 and 50)
matched exactly after removing timestamps. The median diagnostic SST
interval was 24.10 s without the change and 22.74 s with mode 2
(5.7% reduction in this bounded run). Mode 1 alone measured about
1% and is not an established performance win. This is diagnostic-on
elapsed time, not a whole-run speedup, and no new physical gate passed.
