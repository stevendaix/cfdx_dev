# Native smoothed aggregation: strength profile by level

CFDX already implements tentative aggregation, Jacobi-smoothed prolongation,
constant-mode preservation and Galerkin coarse operators in C++. This change
adds a native tuning option inspired by PETSc's
[PCGAMGSetThreshold](https://petsc.org/release/manualpages/PC/PCGAMGSetThreshold/).
It is not a PETSc binding, code import, or a numerical reproduction of all
PCGAMG algorithms. There is no new runtime/build dependency.

## Contract

- `LinearSolverRequest::aggregation_strength_profile` is optional, for scalar
  `SmoothedAggregationAMG` or `AnisotropicSmoothedAggregationAMG`.
  Direct preconditioner users can call `configure_aggregation_strength_profile`.
- Entries are finite and in [0, 1), with at most 25 entries. Apply the first at
  the finest level and repeat the last as needed. Empty keeps the current
  strength rule and its default 0.25 threshold.
- This controls the existing CFDX strength graph used for aggregation, not
  matrix coefficients, iterative tolerances, or the prolongator-entry filter.
  Equal PETSc and CFDX numeric values need not produce equal graphs.
- A changed profile invalidates the hierarchy. With a nonempty profile,
  numeric-only refresh fails without modifying the old hierarchy; call setup
  on the new matrix. The reusable linear-solver context rebuilds after a
  profile change even when the operator is identical. With both profile and
  operator unchanged, it reuses the prepared hierarchy.
- The option is not a new default. General near-null-space bases, aggressive
  coarsening, distributed coarse-grid redistribution and GPU execution are
  outside this slice.

```cpp
LinearSolverRequest request;
request.krylov = KrylovModel::FGMRES;
request.preconditioner = PreconditionerModel::SmoothedAggregationAMG;
request.aggregation_strength_profile = {0.0, 0.65};
// Experimental profile, not a recommended universal setting.
```

The regression compares the default hierarchy with an explicit legacy
threshold, exercises distinct finest and coarse thresholds on manufactured
anisotropic diffusion, rejects invalid or inapplicable profiles, checks
constant preservation and verifies true residual and solution accuracy through
the public dispatch.

## First CPU experiment

Manufactured scalar diffusion with a reaction term, one CPU core, native
FGMRES (restart 35, at most 250 iterations), same starting vector and physical
acceptance (`||A x - b||₂ / ||b||₂ <= 1e-9`, relative solution error <= 1e-3).
Four profiles, 64² and 128² matrices, x-direction weight ratios 1, 16 and
1,000, five repeated solves per configuration. All 120 solves passed those
gates. Measured setup plus solve excludes matrix construction.

| 128² case | Legacy (ms) | Explicit {0.25, 0.65} (ms) |
| --- | ---: | ---: |
| Isotropic | 41.42 | 41.22 |
| Directional ratio 16 | 1408.74 | 246.75 |
| Directional ratio 1,000 | 111.99 | 137.27 |

These are medians, not full CFD runtimes. The profile helped one regime and
hurt another; the native default is unchanged. Before selecting a profile
automatically, validate on captured pressure and thermal matrices, including
an unanchored pressure case and coefficients that change between time steps.
