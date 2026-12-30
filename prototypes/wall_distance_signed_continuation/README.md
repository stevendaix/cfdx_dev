# Historical signed AD continuation (research; not a qualified method)

Refs #946, #1267, #1324, #1323. Parent 9b3be409. The code is a standalone
research prototype; it is not linked into CFDX, not a workflow and not a
change to the historical acceptance gate.

## Scope and method

The native C++ helper exports the actual Eikonal initialization (64
fast-sweep budget), exact seed and outer-boundary data, on the controlled
cube [-0.5, 1.5]^3 with solid [0,1]^3. All active rows must be interior
non-cut; the helper rejects cut cases. The Python solver uses q=d/h and
gamma/h=0.08. It assembles the piecewise analytic seven-point Jacobian.
It can continue the normalization denominator, optionally smooth the
positive-part and absolute-value switching surfaces, or start from a
Godunov blend. **At parameter zero every path evaluates the unchanged
historical signed equation**, not Godunov. Linear solves are checked
against the unshifted Jacobian, and trial steps against the true nonlinear
stage residual. A preconditioner-only diagonal shift does not alter the
equation. Rejected stages are not promoted to converged.

`twolevel.py` implements geometric aggregation with coarse operator
R J P and block ILU smoothing; it also supports recursive levels. This is
a V-cycle experimental preconditioner, not a proof of mesh-independent
convergence. `trust.py` performs bounded damped LSMR fallback on the
*original* residual and accepts only strict L2 descent. It is not a
linear-system certificate or replacement of the strict infinity gate.

The native evaluator reconstructs the source equation independently,
requires exact fixed-data preservation and finite nonnegative fields,
reports the actual previous/current update for certify mode, and compares
the independent analytic cube oracle with BVH. Evaluate mode intentionally
does not certify an update. A successful intermediate regularized stage,
a good linear solve or a reduced residual are not convergence.

## Observations (2026-12-30; local GCC + NumPy/SciPy FP64)

| Grid | Native starting residual | Best final native residual | Last update (m) | Historical update gate (m) | L2 relative | Monotonicity violations | Status |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 32 | 0.258857247046 | 4.88498130835e-15 | 1.74819048127e-11 | 6.45161290323e-10 | 0.06036577895 | 816 | Both numeric gates met; geometry not qualified |
| 64 | 0.911186769890 | 0.000212700642787 | 1.09713917573e-6 | 3.17460317460e-10 | 0.04744209931 | 8712 | Both gates fail |
| 128 | 1.675212699934 | 5.22414823103 (one intermediate step) | 0.0488249668 | 1.57480314961e-10 | 0.0277266064 | 45000 | Linear experiment only; nonlinear result rejected |

Native reference vs analytic oracle mismatch 0 on all three grids; fixed
drift 0. N32 required 54 accepted Newton updates (~7.3 s here). N64
normalization-only continuation (including smoothing) stalled; the
Godunov-to-signed homotopy produced original residual 0.0048108579 at
parameter .01 and 0.0010628039 at .002. A finer smoothed path stalled
at .0018 with historical residual 0.0007435961. Thirty LSMR steps
followed by two accepted Newton steps on the **original** equation gave
the best N64 value above; line search subsequently failed.

At the best N64 state, 648 rows have |R|>1e-4; the largest residual
occurs at cell 61250 (2,61,14), with signed gradient norm ~1.01058,
not near zero. The remaining error is not exclusively a zero-normal issue.
This does not prove a global branch bifurcation.

### First linear-system scaling test
Same starting state and regularization parameter .5, actual full rows,
not symmetry-reduced. Times are local measurements, not general rankings.

| Grid | Preconditioner | Setup (s) | Setup + linear (s) | GMRES iterations | True relative linear residual |
| --- | --- | ---: | ---: | ---: | ---: |
| 64 | global ILU (COLAMD, fill 5) | 8.25 | 9.19 | 24 | 8.80e-6 |
| 64 | two levels, block 8 | 1.049 | 1.438 | 9 | 3.66e-6 |
| 128 | two levels, block 8 | 21.67 | 27.56 | 12 | 7.40e-6 |
| 128 | three levels, block 8 | 9.78 | 15.21 | 12 | 7.01e-6 |

N128: 1,712,880 active rows, 11,868,768 matrix entries. At the accepted
intermediate trial L2 decreases (143.1594 -> 142.0737), but original
infinity residual increases. No N128 nonlinear success is claimed.

## Reproduce

From repository root, GNU C++17 and NumPy/SciPy (tested with Python 3.12).
Use fresh output prefixes in a scratch directory. Commands deliberately
keep BLAS threads fixed. Negative results below are expected to exit nonzero;
do not interpret these scripts as qualification jobs.

```sh
P=prototypes/wall_distance_signed_continuation
mkdir -p /tmp/ad-research
D=/tmp/ad-research
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -O3 -std=c++17 -I src "$P/native.cpp" -o "$D/native"
python "$P/test_research.py"
"$D/native" init 32 "$D/n32"
python "$P/solve.py" 32 "$D/n32"
"$D/native" certify 32 "$D/n32"

"$D/native" init 64 "$D/n64g"
python "$P/solve.py" 64 "$D/n64g" --homotopy godunov --smooth-ratio .05 \
  --schedule 1,.8,.6,.4,.3,.2,.1,.05,.02,.01,0 \
  --max-steps 35 --timeout 150 --refresh 5 --preconditioner twolevel
# Expected failure at epsilon=0; resume from last accepted stage.
for tag in n64f n64h n64ls n64new; do
  cp "$D/n64g.initial" "$D/$tag.initial"
  cp "$D/n64g.mask" "$D/$tag.mask"
done
python "$P/solve.py" 64 "$D/n64f" --resume "$D/n64g.eps0.01" \
  --homotopy godunov --smooth-ratio .05 \
  --schedule .005,.002,.001,.0005,.0002,.0001,.00005,0 \
  --max-steps 35 --timeout 100 --refresh 4 --preconditioner twolevel
python "$P/solve.py" 64 "$D/n64h" --resume "$D/n64f.eps0.002" \
  --homotopy godunov --smooth-ratio .05 --smooth-godunov \
  --schedule .002,.0018,.0016,.0014,.0012,.001,.0008,.0006,.0004,.0002,.0001,.00005,0 \
  --max-steps 35 --timeout 100 --refresh 4 --preconditioner twolevel
python "$P/trust.py" 64 "$D/n64ls" "$D/n64h.out" --steps 30
python "$P/solve.py" 64 "$D/n64new" --resume "$D/n64ls.out" --schedule 0 \
  --max-steps 25 --timeout 60 --preconditioner twolevel
"$D/native" certify 64 "$D/n64new" # expected exit 6

"$D/native" init 128 "$D/n128"
python "$P/bench_n128.py" "$D/n128" # one linear experiment; ~GB of RAM
"$D/native" certify 128 "$D/n128" # expected exit 6
```

Source contains no solver integration; do not merge as a production repair.
Local test_research: two tests passed (three native-derived local roots,
exact endpoint equality for both homotopies, invalid active boundary
rejected). Native N32 certificate repeated on the published prototype.
The targeted diagnostic #1324 unit regression remains separate. Ruff/full
CMake/CI of this research package have not been run locally.


## Follow-up: frozen-coefficient Picard (2026-12-31)

See [PICARD.md](PICARD.md) for the independent N128 historical dual-gate certificate, unreduced confirmation, and negative geometry findings.
