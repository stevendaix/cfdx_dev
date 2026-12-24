# Experimental Eikonal: orthogonal multistencils and separated fronts

Owner direction (2026-12-16): #946, #1271. Develop Eikonal as the priority
PDE alternative; keep SEARCH_BASED/BVH as the production default and reference.
This experiment does not repair or qualify signed advection-diffusion, and
does not remove, replace or weaken any existing gate.

## Mathematical contract

For distance to the wall, solve |grad d|=1, with d=0 on the wall.
On Cartesian samples the existing exact BVH seed band (1.6 times the
largest spacing) provides Dirichlet samples. No BVH value overwrites
an active sample. For an orthogonal frame with unit directions e_j and
lengths h_j, a_j is the smaller admissible value in directions +/-e_j.
The causal update is the unique root above min(a_j) of

    sum_j [max(t-a_j,0)/h_j]^2 = 1.

A direction with no finite admissible neighbour contributes zero.
The sorted active-set quadratic is centered at the newest active value,
avoiding cancellation of absolute squared distances. Each root is
nondecreasing in every a_j (for fixed admissibility). The minimum over
a fixed family of frames is also nondecreasing. This is monotonicity of
the **operator**, not proof of ordering of its numerical field against
the exact distance.

Use the axial frame plus three 45-degree rotated orthogonal frames
when the corresponding pair of grid spacings is equal. On cubic grids
also use body-diagonal/orthogonal-face-diagonal two-direction frames.
Do not place nonorthogonal directions in the orthogonal quadratic.
Exclude a diagonal when any intermediate corner of its mask box is
solid. This is conservative for an unresolved wall corner; a cell mask
is not an exact segment/triangle intersection test.

For performance, cache the mask admissibility in 32 bits per grid sample.
Test the positive-part gradient at the current best root before solving
another frame. In exact arithmetic a frame can lower that root iff the
gradient there exceeds one. Body-diagonal candidates with one active
direction are considered separately; a face-only candidate is already
covered by a full frame. The test compares this pruning to exhaustive
frame evaluation over 4096 randomized neighbourhoods.

Eight Gauss-Seidel sweep directions decrease from +infinity, keeping
seeds immutable. A small update is not sufficient for acceptance:
re-evaluate the **returned field** with the same full stencil, and
require max |d-T(d)| / h_min < 1e-8 and finite nonnegative fluid data.
An unseeded disconnected region fails closed. Report the seed and
active counts (all-seed cases do not exercise the discrete PDE).
This is a dimensionless *fixed-point defect*, not the existing
first-order gradient residual or the signed AD residual.

## Multiple obstacles

Different closest-wall fronts can be mixed by one wide stencil even
when that stencil is monotone. Counterexamples below show underestimation
and geometric ordering inversions despite a zero fixed-point defect.
For explicit complete wall components, solve their scalar fields
independently, then take the pointwise minimum (the continuous distance
to a union is the minimum of the distances to its parts). Preserve
each component's convergence status; an invalid component is not
silently certified even if another yields finite values. The maximum
of component defects certifies the individual discrete fixed points,
not the fused stencil. No automated surface-component partition or
production integration is claimed. Seed counts for separated mode
count queries/samples per component, not necessarily distinct nodes.

## Reproduction on base c8a9ec27

GCC 14.2, local serial, direct header-level C++17 builds (not a full
CFDX CMake build). Exact triangulated BVH and independent analytic
fields are compared separately; no geometric correction of active
cells. The raw existing monotonicity metric can count differing
roundoff at theoretically equal distances. Report that count without
alteration, and additionally report strict analytic ordering using a
1e-12 reference difference. Underestimates are counted when
d_candidate + 1e-12 < d_analytic (these benchmarks have unit-scale
geometry). These are diagnostics, not replacement qualification gates.

```sh
g++ -std=c++17 -O2 -Wall -Wextra -Werror -Isrc \
  tests/unit/test_wall_distance_eikonal_multistencil.cpp -o /tmp/eikonal_test
/tmp/eikonal_test
g++ -std=c++17 -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer \
  -Isrc tests/unit/test_wall_distance_eikonal_multistencil.cpp -o /tmp/eikonal_asan
ASAN_OPTIONS=detect_leaks=0 /tmp/eikonal_asan
g++ -std=c++17 -O3 -Wall -Wextra -Werror -Isrc \
  tests/benchmarks/wall_distance_eikonal_multistencil.cpp -o /tmp/eikonal_bench
/tmp/eikonal_bench > coarse.csv
/tmp/eikonal_bench --fine > fine.csv
```

Unit test and Address/Undefined sanitizer runs succeeded (leak detection
not exercised). CMake registers the new short test; complete target
build/CTest and validation-total are not claimed. Raw results are in
the accompanying CSVs, including unfavorable cases; wall-clock
measurements are local, single runs and not production rankings.

## Results and decisions

| N128 geometry | Eikonal O1 L2 | Multistencil L2 | Separated L2 | Candidate fixed-point defect |
|---|---:|---:|---:|---:|
| aligned cube | 2.635% | 1.024% | n/a | 7.05e-15 |
| 30-degree rotated cube | 1.760% | 0.669% | n/a | 7.05e-15 |
| shifted plane | roundoff | roundoff | n/a | 0 |
| two cubes | 1.979% | 0.845% | 0.871% | 9.40e-15 (separated) |

All N128 witnesses reached the candidate fixed-point gate; none had
invalid fluid samples. The rotated cube had zero strict analytic
inversions but 1,752 raw BVH inversions (roundoff reference ties);
keep both metrics visible. On two cubes, the fused method produced
16,240 underestimates at N128, while the separated method produced
zero underestimates and zero raw/strict inversions in this benchmark.
At N17/N33, the fused method also had 48/16 strict inversions, removed
by separation. This does not prove generality for concave connected
surfaces, thin slits, arbitrarily curved walls or unstructured meshes.

The candidate is slower than O1: on aligned N128, O1 0.81 s vs
multistencil 11.50 s; on two cubes N128, O1 0.77 s vs multistencil
11.86 s vs separated 45.54 s. Precomputing mask bits and pruning losing
frames improves the initial prototype (35.25 s on the aligned cube
before pruning; timing passes not CPU-pinned). No claim of speedup
over production BVH or a full CFD solve. In the N65 cube/rotated
cube/two-cube tests O2 had lower L2 but did not satisfy its existing
residual gate in 100 sweeps. Do not equate method-specific defects.

Next:
1. Propagate fronts/labels without solving every component globally;
   preserve the two-source counterexample and raw geometry gates.
2. Compare rotated and curved/thin/concave/multi-component geometries
   at fixed seeds; include NACA and the existing complex N128 benchmark
   (different from these manufactured N128 grids), then N256.
3. Investigate narrow-band/fast marching or ordered sweeping and
   measure all stages, peak RSS and equivalent accuracy versus BVH/O1.
4. Only after independent geometry accuracy is qualified, evaluate
   SST wall distance, y+, stresses and wall friction. Until then keep
   the production default unchanged.

## Reciprocal link construction

The stencil validates each Cartesian grid-box link once, then stores both
orientations. Reversing the step visits the same set of corners; the current cell
is already known to be fluid. The regression checks each bit against both old
directional checks on 512 masked cubic and stretched grids.

The pinned-CPU comparison on a faceted cylinder (ten alternating pairs) with the
stabilized Eikonal header produced bit-identical distance fields at N24, N48 and
N64. Median setup times were 9.56 → 5.35 ms (N48) and 23.85 → 12.82 ms (N64).
The full experimental distance calculation was 362 → 363 ms and 800 → 765 ms,
respectively. This is a setup improvement, not a 40% improvement for wall
distance or for a CFD solve. It does not change the production BVH selection.

## Reusing the incumbent slope during sweeps

For each body diagonal, the squared positive-part slope is evaluated once per
incumbent value and refreshed when a face-diagonal pair lowers that value.
A face at or beyond the incumbent cannot reduce the causal root: the
one-body-direction candidate has already been considered. No relaxation,
root formula, seed band, or convergence tolerance is changed.

Exact local A/B against d8b29712: 2,627,008 identical sampled cell updates,
including masks, missing neighbors and near ties (Release and ASan/UBSan).
Full distance fields were bit-identical on the cylinder and the separated
two-obstacle case at N24, N48 and N64. On N64, ten pinned alternating pairs give
median standalone distance times of 789 → 715 ms (cylinder) and
934 → 870 ms (cube). At N48 the cylinder went from 313 to 307 ms.
Peak RSS was about 40 MiB on both builds in three N64 pairs. No general
performance, production BVH, or complex N128 qualification is implied.
