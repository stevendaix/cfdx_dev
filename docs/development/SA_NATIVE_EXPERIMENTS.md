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
The follow-up below reuses recursive workspace buffers across native serial applications.

Run test_petsc_hypre_native_port_anisotropy --benchmark 64 64.
Modes 0–4 are Jacobi, polynomial, MIS-2 Jacobi, MIS-2 polynomial and normalized
polynomial respectively. The normalized graph uses 0.08 and the others 0.25.
The last comparison changes two parameters. Timing is diagnostic only.
Run test_mms_scalar_diffusion and test_coupled_block_schur_amg as well.

Outstanding work includes same-host PETSc comparisons, real pressure sequences,
PCD inner solve profiling, and full CFD qualification before any default change.

## Latency investigation — cold versus warm

The follow-up preserves the existing Schur/PCD operators. The native AMG
inner cycle now reuses its per-level vectors across serial applications;
the zero start skips the first Chebyshev SpMV, and validated CSR and
contiguous vector kernels avoid repeated index checks. A separate workspace
can be supplied to the matrix-free preconditioner for independent invocations.
A NativeAMG instance remains a serial mutable context; do not share one
instance among concurrent solves. The spectral bound is computed once for
each hierarchy or refresh. The refreshed strength graph is compared row by
row with reused buffers, not by building two entire adjacency structures.

`SAOptions::coarse_direct_limit` (16 by default; 16–128 inclusive)
allows a larger cached dense terminal factor as a separate experiment.
The Neumann terminal still uses an augmented zero-mean system. Increasing
the terminal size, changing smoothing degree, or enabling MIS-2 is not a
general default recommendation.

### Reproduce the reference

Compile the standalone benchmark from the repository root:

```sh
g++ -std=c++20 -O3 -DNDEBUG -Isrc -Itests \
  tools/benchmarks/benchmark_native_sa.cpp src/cfdx/core/linalg/hypre_amg.cpp \
  -o /tmp/native-sa
/tmp/native-sa 24 5 2 /tmp/native-sa-cases
python tools/benchmarks/compare_native_sa_petsc.py /tmp/native-sa-cases --repeats 5
```

The Python driver requires SciPy and **real FP64** PETSc/petsc4py and one rank.
It uses FGMRES(35), PCGAMG defaults and exactly the exported 3D CSR/RHS/oracle,
not a separate Laplacian implementation. Both drivers use an initial zero,
rtol 1e-10, max 250 iterations, physical CSR residual <= 1e-9 and relative
algebraic error <= 1e-7 (modulo a constant for pure Neumann). Setup and solve
are measured separately; input assembly, I/O and external oracles excluded.
PETSc may perform lazy work on the first solve, so record both cold and warm.
The CSR input to the conduction cases comes from the FV energy assembler
on a sheared cube with a conductivity jump of 16, reversed in the second
case, with manufactured algebraic RHS. This is not a flow-level qualification.

| Mode | Fine aggregation | Strength threshold | Chebyshev degree | Dense limit |
|---|---|---:|---:|---:|
| 0 | Greedy | 0.25 | Jacobi | 16 |
| 1 | Greedy | 0.25 | 3 | 16 |
| 2 | MIS-2 | 0.25 | 3 | 16 |
| 3 | Greedy, normalized | 0.08 | 3 | 16 |
| 4 | MIS-2, normalized | 0.08 | 3 | 16 |
| 5 / 6 | Greedy | 0.25 | 2 / 4 | 16 |
| 7 / 8 / 9 | MIS-2 | 0.25 | 3 | 48 / 64 / 128 |
| 10 / 11 | MIS-2 | 0.25 | 2 / 1 | 64 |
| 12 | MIS-2 | 0.25 | 3 | 64 |

Mode 12 also explicitly refreshes the hierarchy on 2A and solves 2b.
Use -1 for all modes. Inspect operator complexity and iteration count before
comparing total latency. In particular, normalized threshold 0.08 generated
operator complexity 11.6–13.0 on the 24³ examples without MIS-2, compared
with approximately 1.6–1.75 for mode 2. A threshold copied between strength
definitions is not comparable; sparse interpolation is important.

### Local A/B

Serial GCC 14.2 -O3 -DNDEBUG, 5 alternations (3 repetitions per process,
median of the process medians), pinned CPU; shared host subject to noise.
Comparison between the #1285 starting point and the workspace/CSR/smoother
kernel changes, mode 2 (identical hierarchy and iteration count):

| Matrix | Unknowns | Setup before / after (ms) | Warm before / after (ms) | PC time before / after (ms) |
|---|---:|---:|---:|---:|
| Neumann pressure | 4096 | 12.48 / 11.83 | 12.80 / 12.30 | 8.07 / 7.70 |
| Conduction A | 4096 | 15.24 / 18.70 | 10.93 / 9.35 | 7.27 / 6.20 |
| Conduction B | 4096 | 12.10 / 15.03 | 13.65 / 9.50 | 8.36 / 5.64 |
| Neumann pressure | 13824 | 49.67 / 49.29 | 53.00 / 36.84 | 35.52 / 25.76 |
| Conduction A | 13824 | 62.49 / 53.47 | 50.04 / 34.61 | 33.26 / 23.30 |
| Conduction B | 13824 | 50.93 / 51.72 | 56.15 / 36.02 | 32.53 / 23.39 |

All 13824 cases had 11 iterations, same observed maximum true relative
residual before and after (8.85e-11, 1.34e-11, 2.04e-11 in table order).
The warm solve improvements are around 30–36% in this batch; setup
improvement is not established across all cases. Smaller cases were noisy.
Larger terminals shorten the hierarchy but did not consistently reduce
latency. Degree 1/2 increased iteration counts, so there is no evidence for
a universal shorter polynomial. No timing criterion is used as a correctness
test. PETSc is not installed on this host; the alleged 5 ms is not verified.

For mode 12 (24³, five repetitions), guarded refresh on the particularly
favourable uniform scaling 2A took 27.1, 26.6 and 28.7 ms respectively,
versus 54.3, 65.2 and 60.5 ms for full setup in the same batch. All refreshed
systems passed the same independent residual/error gates. This is a
controlled refresh oracle, not evidence that an actual evolving momentum
or pressure matrix will retain its strength graph or achieve these savings.

### Second aggregation level (opt-in)

`SAOptions::mis2_second_level` extends MIS-2 to one additional level and
requires `mis2_finest`. A change invalidates the previously installed
hierarchy. Benchmark mode 13 is mode 2 plus that single extension, with
the same direct coarse solve limit. It does not alter defaults, Schur or PCD.

Serial same-CSR experiment on 4,096 and 13,824 unknowns: GCC 14.2,
PETSc 3.26.2, one pinned logical CPU, three alternating batches of five
repeats. Both FGMRES implementations use restart 35, cap 250, and relative
tolerance 1e-10. Independent gates use true relative residual <= 1e-9 and
manufactured relative error <= 1e-7, modulo the constant pressure gauge.
All six case/size combinations passed in each method. Timings are batch
medians in milliseconds, not end-to-end CFD or a universal ranking.

| Unknowns / case | Native setup / warm | Native + level 2 setup / warm | PETSc setup / warm |
| --- | ---: | ---: | ---: |
| 4,096 pressure | 7.27 / 5.69 | 6.05 / 5.85 | 10.79 / 3.53 |
| 4,096 conduction A | 7.94 / 4.70 | 6.38 / 4.48 | 10.34 / 2.70 |
| 4,096 conduction B | 8.11 / 4.77 | 6.40 / 4.57 | 10.58 / 2.76 |
| 13,824 pressure | 27.15 / 19.69 | 22.93 / 22.52 | 37.41 / 12.85 |
| 13,824 conduction A | 31.96 / 19.20 | 17.82 / 14.94 | 33.79 / 8.01 |
| 13,824 conduction B | 30.17 / 19.08 | 22.41 / 15.74 | 38.84 / 10.81 |

The second level reduced setup on this bank and lowered conduction
complexity from 1.71–1.74 to 1.56 at 13,824 unknowns. Pressure took one
extra iteration (11 to 12) and was slower once setup was amortized, so
do not promote this option wholesale. Extending MIS-2 beyond level two
did not show a consistent win. The PETSc warm solver timing excludes setup.
A separate numeric-update control preserved CSR topology but varied symmetric
edge weights by 0.01%, 1% and 20% while preserving row sums. It accepted only
the two 0.01% conduction cases (six of 27 trials); all 21 refusals
reconverged after rebuild at unchanged tolerances. The uniform 2x scaling
benchmark does not establish reuse frequency on evolving MOL operators.

### Follow-up audit: extreme spectra and overlapping vectors

The standalone Chebyshev smoother keeps its ordinary FP64 recurrence. For
explicit spectra near overflow/underflow, it uses dimensionless recurrence
coefficients and an exponent-scaled correction so an intermediate midpoint
or reciprocal cannot break an otherwise representable update. The analytical
polynomial regression spans degrees 1–8 and standard, small and large
spectra. The generic power-iteration estimate is still an estimate, not a
certified upper bound; it is not the bound used by native scalar SA.

The bounded native AMG action checks its correction against the original
residual, including when input and output are the same Vector. The overlapping
path copies only that input; the ordinary path incurs no extra allocation.
The matrix, residual thresholds, ability to rebuild, and default policies do
not change. Concurrent calls on one NativeAMG instance remain outside its
documented contract. Independent workspaces/callers remain distinct.
