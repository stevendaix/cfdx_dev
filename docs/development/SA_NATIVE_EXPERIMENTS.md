# Scalar SA experiment on top of #1283

Use LinearSolverRequest::sa_options or NativeAMGPreconditioner::configure_sa.
All options are off by default. Keep the original residual on the physical CSR
and check the manufactured solution independently.

* chebyshev_degree (1–4) replaces nonterminal Jacobi sweeps with a polynomial
  on [0.1 G, G], G the normalized absolute row-sum bound per level. Supply an
  elliptic SPD operator or a compatible Neumann system. The symmetry and
  diagonal checks do not prove definiteness. The terminal relaxation stays
  unchanged. With theta the midpoint and delta the half-width, the recurrence
  starts at alpha=1/theta. Subsequent shifts are delta² alpha / 2 on step two,
  then delta² alpha / 4. Set alpha_new=1/(theta-shift), beta=shift alpha_new.
  The independent test checks the residual polynomial for degrees 1 through 4.
* mis2_finest selects a deterministic distance-two maximal independent set.
  Only the first graph is affected. Attach one-hop neighbours before assigning
  the remaining vertices via a one-hop parent. No squared graph is stored.
* normalized_strength uses abs(a_ij)/sqrt(abs(a_ii a_jj)). Thresholds have
  a different meaning from the opposite-sign row-relative graph. A large
  threshold can leave only singletons. Inspect the hierarchy before use.
* reuse_interpolation permits fixed-P Galerkin refresh with an explicit
  profile. Compare directed strength graphs at every retained transfer.
  Reject changed graphs, incompatible CSR products or failed terminal pivots.
  The context then rebuilds. Frozen interpolation need not equal freshly
  smoothed interpolation. Measure cost on real sequences before adoption.
* CoupledBlockSchurOptions::pressure_method selects the native pressure AMG
  where the Schur implementation uses pressure_amg_. PCD callbacks and their
  operator order remain unchanged. No polynomial assumption on nonsymmetric
  Schur operators.

The tiny dense solve caches elimination multipliers and interleaved pivot
indices, including the zero-mean augmented system. A numerical refresh stages
fresh factors before committing. Matvec buffers are shared within a cycle.
Some recursive workspace allocations remain.

Run test_petsc_hypre_native_port_anisotropy --benchmark 64 64.
Modes 0–4 are Jacobi, polynomial, MIS-2 Jacobi, MIS-2 polynomial and normalized
polynomial respectively. The normalized graph uses 0.08 and the others 0.25.
The last comparison changes two parameters. Timing is diagnostic only.
Run test_mms_scalar_diffusion and test_coupled_block_schur_amg as well.

Outstanding work includes same-host PETSc comparisons, real pressure sequences,
PCD inner solve profiling, and full CFD qualification before any default change.
