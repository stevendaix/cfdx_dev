# Frozen transport and diffusion experiment (#946)

Research only, extending #1325. No production code, gate, boundary data or
CI changed. Baseline is the native helper exported by this prototype:
solid cube [0,1]^3, outer domain [-0.5,1.5]^3, exact fixed BVH wall seeds
and outer planes, interior non-cut active rows. The C++ header compiled
for the independent verifier has Git blob 00a35fca4cbc3abb1b0c16247aaa61e58cf9343c
(parent d8d67743451fec104dedf966d7c67a129a4946d1).

## Formulations

In q=d/h, freeze the six advection weights and row diffusion coefficients
at the start of each Picard iteration. Assemble the sparse upwind system
and solve for a correction using BiCGSTAB, then underrelax by omega.
The linear infinity residual is checked on the actual unmodified matrix.
Recompute the nonlinear infinity residual after every update. The
historical signed/constant variant has exactly the original residual
(verified against solve.py and independent C++), not a smoothed endpoint.

Factorial experiment: signed nodal upwind normal versus centered
gradient with normalized shared-face interpolation; constant gamma/h=.08
versus epsilon*q (epsilon=.1). The face flux uses the discrete
div(U*q)-q*div(U) correction; the diffusion coefficient multiplies the
Laplacian, not divergence of coefficient times gradient. Inspired by
OpenFOAM Foundation v13:
https://cpp.openfoam.org/v13/advectionDiffusionPatchDistMethod_8C_source.html
This is an independent structured prototype, **not an OpenFOAM run or
a direct port**. In particular, exact outer and seed values are unchanged
to control the comparison; face gradients across fixed data use centered
differences or one-sided on the domain boundary. The native certificate
evaluates only the historical equation. A changed-model residual is not
a historical gate pass.

## Results (2026-12-31)

Local GNU C++17 + NumPy/SciPy FP64, not portable performance claims.

|N|Direction|Diffusion|Outer iterations|Own residual inf|Native historical residual inf|Geometry L2 rel.|Monotonicity violations|
|---:|---|---|---:|---:|---:|---:|---:|
|32|signed|constant|32|5.95e-9|5.95e-9|6.04%|816|
|32|signed|distance|19|8.43e-9|0.38989|8.18%|648|
|32|face|constant|17|2.98e-9|0.57038|9.49%|2352|
|32|face|distance|18|1.56e-9|0.47257|10.65%|1032|
|64|signed|constant|44|7.75e-9|7.75e-9|4.74%|8736|
|64|signed|distance|20|6.66e-9|0.60942|8.62%|5592|
|64|face|constant|17|9.57e-9|0.66724|7.38%|14880|
|64|face|distance|19|1.76e-9|0.68382|10.43%|8208|

All eight own-equation residual/update gates pass. Only signed/constant
passes the historical two numerical gates on these meshes. All other
equations give poorer global geometry here. Native fixed drift and
analytic-versus-BVH oracle mismatch are zero. Eikonal initialization
relative L2: N32 4.85%, N64 3.72%, N128 2.51%. The analytic field itself
has nonzero discrete residual for each model (see picard_oracle.txt);
a small algebraic residual alone is not geometric certification.

### N128 historical signed equation: first full native certificate

Cold full-grid Picard at omega=.7 is still unstable within the finite
budget. To accelerate cube-specific relaxation experiments, reflect and
permute the centred Cartesian cube: 37,135 representative active rows
vs 1,712,880 full active rows. Require identical masks under the group
and fixed-value symmetry to numerical tolerance; preserve native fixed
values exactly, scatter every accepted iteration to the full cube and
recompute the full residual and update at exit. This is not a general
geometry optimization and cannot substitute for general mesh tests.

At omega=.4, 205 reduced Picard updates (~17.2 s, excluding setup),
the full independent C++ certificate returned success:

- historical residual inf = 9.1938965329774192e-9 (<1e-8);
- previous residual = 1.0454538901250032e-8;
- actual previous/current max update = 3.2028379948201291e-11 m
  (<1.5748031496062991e-10 m);
- fixed drift 0, oracle mismatch 0.

Then start a full-grid, **unreduced** global matrix solve from that
reconstructed field, omega=.4, one outer update (~10.86 s). Recompiled
native helper confirms:

- historical residual inf = 8.098155701574683e-9;
- previous residual = 9.1938965329774192e-9;
- actual update = 2.8174351740517523e-11 m;
- relative L2 = 3.209561804876%, relative near-wall L2 = 1.947770772%;
- 50,064 monotonicity violations; fixed drift and oracle difference zero.

There is thus at least one full N128 field satisfying the historical
algebraic dual gate. This is **not** a qualified wall distance: L2 is
worse than initialization, and monotonicity is not repaired. Symmetry
and relaxation were essential to this bounded run; cold full-grid
convergence on general geometries has not been demonstrated. No claim
that OpenFOAM itself converges on this geometry. The next steps are
a geometry-accurate monotone method and non-symmetric/cut-cell tests.

## Reproduce

From repository root, GNU C++17, Python/NumPy/SciPy, using fresh prefixes.
The native helper refuses cut rows; use its full certificate, not only
the prototype status. Failed historical certificates are expected
for changed equations. The commands do not change production gates.

```sh
P=prototypes/wall_distance_signed_continuation
D=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -O3 -std=c++17 -I src "$P/native.cpp" -o "$D/native"
python "$P/test_picard.py"
for n in 32 64 128; do
  "$D/native" init "$n" "$D/n$n"
  python "$P/oracle.py" "$n" "$D/n$n"
done
for n in 32 64; do
  for direction in signed face; do
    for diffusion in constant distance; do
      out="$D/n$n-$direction-$diffusion"
      python "$P/picard.py" "$n" "$D/n$n" "$out" --direction "$direction" --diffusion "$diffusion"
      "$D/native" certify "$n" "$out"
      # native exit 6 is expected for changed models
    done
  done
done
python "$P/picard.py" 128 "$D/n128" "$D/sym" --cube-symmetry --omega .4 --steps 350 --timeout 120
"$D/native" certify 128 "$D/sym"
python "$P/picard.py" 128 "$D/n128" "$D/full" --warm "$D/sym.out" --omega .4 --steps 4 --timeout 90
"$D/native" certify 128 "$D/full"
# bounded cold-start negative control:
python "$P/picard.py" 128 "$D/n128" "$D/cold" --steps 60 --timeout 180
"$D/native" certify 128 "$D/cold"
```

Unit tests (5) check analytic planar linear solution for all four equations,
historical endpoint equivalence, sparse residual consistency, isolated
diffusion change and symmetry acceptance/rejection. Text evidence in
picard_results.txt; fields are reproducible, not committed binaries.
