#!/usr/bin/env bash
# Independent native reference on a versioned OpenFOAM tutorial. Same mesh
# does NOT imply the same SST wall law, discretization or convergence criteria.
set -euo pipefail
solver=$(realpath "$1")
out=$(realpath "$2")
mkdir -p "$out"
variant="${3:-native}"
case "$variant" in
  native|regraded|balanced|wall-refined) ;;
  *) echo "Unknown TH03 mesh variant: $variant" >&2; exit 2 ;;
esac
profile="${4:-legacy}"
case "$profile" in
  legacy|consistent-sst-pair|direct-sst-pair|provisional-sst-pair) ;;
  *) echo "Unknown TH03 CFDX profile: $profile" >&2; exit 2 ;;
esac
source scripts/th03_native_input_profile.sh
printf '%s\n' "$variant" > "$out/mesh-variant.txt"
printf '%s\n' "$profile" > "$out/cfdx-profile.txt"
image=opencfd/openfoam-run:2606
tutorial=tutorials/incompressible/simpleFoam/backwardFacingStep2D
docker pull "$image"
docker image inspect "$image" > "$out/openfoam-image.json"
git clone --depth 1 --filter=blob:none --sparse --branch OpenFOAM-v2606 \
  https://gitlab.com/openfoam/core/openfoam.git "$out/reference-source"
git -C "$out/reference-source" sparse-checkout set "$tutorial"
git -C "$out/reference-source" rev-parse HEAD > "$out/openfoam-source-sha.txt"
cp -a "$out/reference-source/$tutorial" "$out/openfoam"
rm -rf "$out/reference-source"
case_dir="$out/openfoam"
foam() {
  docker run --rm -v "$case_dir:/case" -w /case -e OMP_NUM_THREADS=1 "$image" "$@"
}
# The OpenFOAM image entrypoint may reset its working directory. Check
# the bind mount from inside the container and use absolute case paths.
test -d "$case_dir/0.orig"
test -s "$case_dir/system/controlDict"
test -s "$case_dir/system/blockMeshDict"
# Always archive the untouched upstream dictionary. Only modify the private
# experimental case, after the generator validates both SHA-256 fingerprints.
cp "$case_dir/system/blockMeshDict" "$out/upstream-blockMeshDict"
if [[ "$variant" == regraded || "$variant" == balanced || "$variant" == wall-refined ]]; then
  grading_args=()
  if [[ "$variant" == balanced ]]; then grading_args+=(--balanced); fi
  if [[ "$variant" == wall-refined ]]; then grading_args+=(--wall-refined); fi
  python scripts/regrade_th03_openfoam_mesh.py \
    "${grading_args[@]}" "$out/upstream-blockMeshDict" "$out/regraded-blockMeshDict" \
    | tee "$out/regrade.json"
  cp "$out/regraded-blockMeshDict" "$case_dir/system/blockMeshDict"
fi
sha256sum "$out/upstream-blockMeshDict" "$case_dir/system/blockMeshDict" \
  > "$out/mesh-dictionaries.sha256"
cp -a "$case_dir/0.orig" "$case_dir/0"
foam bash -c 'pwd; ls -la /case/system /case/constant; test -s /case/system/controlDict' \
  | tee "$out/container-preflight.log"
foam foamDictionary /case/system/controlDict -entry writeFormat -set ascii
foam foamDictionary /case/system/controlDict -entry writeCompression -set off
foam foamDictionary /case/constant/turbulenceProperties -entry RAS.RASModel -set kOmegaSST
foam blockMesh -case /case 2>&1 | tee "$out/blockMesh.log"
# Record both independent checks, even when the upstream standard check
# rejects the mesh. The standard gate remains mandatory before solving.
standard_rc=0
foam checkMesh -case /case 2>&1 | tee "$out/checkMesh.log" || standard_rc=$?
extended_rc=0
foam checkMesh -case /case -allTopology -allGeometry 2>&1 \
  | tee "$out/checkMesh-extended.log" || extended_rc=$?
standard_ok=false
extended_ok=false
if [[ "$standard_rc" -eq 0 ]] && grep -q 'Mesh OK' "$out/checkMesh.log"; then
  standard_ok=true
fi
if [[ "$extended_rc" -eq 0 ]] && grep -q 'Mesh OK' "$out/checkMesh-extended.log"; then
  extended_ok=true
fi
python - "$out" "$variant" "$standard_rc" "$extended_rc" "$standard_ok" "$extended_ok" <<'PY'
import json
import sys
from pathlib import Path
out, variant, standard_rc, extended_rc, standard_ok, extended_ok = sys.argv[1:]
report = {
    "mesh_variant": variant,
    "standard_exit_code": int(standard_rc),
    "extended_exit_code": int(extended_rc),
    "standard_passed": standard_ok == "true",
    "extended_passed": extended_ok == "true",
    "physical_qualification": False,
}
(Path(out) / "mesh-quality.json").write_text(json.dumps(report, indent=2) + "\n")
PY
test "$standard_ok" = true
# An extended-check rejection permits diagnostic-only paired experiments,
# never a green physical gate. Both raw checkMesh logs are archived.
for field in points faces owner neighbour boundary; do
  test -s "$case_dir/constant/polyMesh/$field"
done
find "$case_dir/constant/polyMesh" -maxdepth 1 -type f -print0 | sort -z | xargs -0 sha256sum > "$out/native-mesh.sha256"
# Import identical native topology; reject a surrogate or a different count.
# Keep symmetric scaling and the original-system tolerance. Explicitly allow
# guarded V26 correction passes in scaled coordinates on these meshes.
# The optional profile archives a same-mesh strict-SST control and the single
# setting difference. Only the candidate is executed by this driver.
th03_native_input_profile "$profile" "$case_dir" "$out" | tee "$out/import.log"
python scripts/require_th03_native_geometry.py --case-h5 "$out/bfs.cfdx.h5" --output "$out/geometry.json"
python - "$out/bfs.cfdx.h5" "$variant" <<'PY'
import sys
import h5py
from scripts.regrade_th03_openfoam_mesh import WALL_REFINED_CELLS
expected = WALL_REFINED_CELLS if sys.argv[2] == "wall-refined" else 20540
with h5py.File(sys.argv[1]) as h:
    if int(h.attrs["n_cells"]) != expected:
        raise SystemExit(f"Expected native TH03 {expected} cells; refusing surrogate")
PY
# Preserve the original OpenFOAM configuration and log both exit statuses,
# even if one solver does not converge. No speedup claimed on unequal models.
set +e
/usr/bin/time -q -f '%e' -o "$out/openfoam-wall-seconds.txt" timeout 3600 \
  docker run --rm -v "$case_dir:/case" -w /case -e OMP_NUM_THREADS=1 "$image" simpleFoam -case /case \
  > "$out/openfoam.log" 2>&1
of_rc=$?
# The production signal handler cooperatively stops between outer
# iterations. A stalled inner solve may not observe SIGTERM, so enforce a
# hard stop before the CI job itself kills the evidence/reporting phase.
/usr/bin/time -q -f '%e' -o "$out/cfdx-wall-seconds.txt" timeout --kill-after=15s 3600s \
  env CFDX_TIMING=summary "$solver" --mesh "$out/bfs.cfdx.h5" --experimental-sst --iterations 1500 \
  --benchmark-export --output-dir "$out/cfdx" > "$out/cfdx.log" 2>&1
cfdx_rc=$?
# Reproduce a first-iteration pressure failure separately: capture I/O must
# not contaminate the measured solver time or replace the original exit code.
if [[ "$cfdx_rc" -ne 0 ]] && grep -Eq \
    '^CFDX nonlinear iteration 1 rejected;.*pressure-correction solve did not converge' "$out/cfdx.log"; then
  replay_dir="$out/pressure-replay"
  mkdir -p "$replay_dir"
  timeout --kill-after=5s 120s env CFDX_KRYLOV_DIAGNOSTICS=1 "$solver" \
    --mesh "$out/bfs.cfdx.h5" --experimental-sst --iterations 1500 --benchmark-export \
    --pressure-replay-prefix "$replay_dir/pressure" --pressure-replay-iterations 1 \
    --output-dir "$replay_dir" > "$replay_dir/solver.log" 2>&1
  printf '%s\n' "$?" > "$replay_dir/exit-code.txt"
fi
python scripts/qualify_bfs_driver_seegmiller_v10.py --run "$out/cfdx" \
  --case "$out/bfs.cfdx.h5" --algorithm simple --exit-code "$cfdx_rc" \
  --density 1.2 --u-ref 44.2 --output "$out/physical-evidence.json"
qual_rc=$?
set -e
python - "$out" "$of_rc" "$cfdx_rc" "$qual_rc" "$variant" "$extended_ok" <<'PY'
import json
import sys
from pathlib import Path
out = Path(sys.argv[1])
report = {
    "mesh_variant": sys.argv[5],
    "extended_mesh_quality_passed": sys.argv[6] == "true",
    "openfoam_exit_code": int(sys.argv[2]),
    "cfdx_exit_code": int(sys.argv[3]),
    "physical_gate_exit_code": int(sys.argv[4]),
    "openfoam_wall_seconds_raw": (out / "openfoam-wall-seconds.txt").read_text().strip(),
    "cfdx_wall_seconds_raw": (out / "cfdx-wall-seconds.txt").read_text().strip(),
    "native_mesh_verified": True,
    "physical_model_and_discretization_equivalence": "UNVERIFIED",
    "speedup": None,
    "physical_qualification": False,
}
(out / "comparison.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report, indent=2))
PY
# Preserve all attempt-level timings even if either solver is rejected.
timing_rc=0
python scripts/summarize_th03_timings.py "$out" || timing_rc=$?
# Field alignment and timing are independent from the final physical gate.
# Require genuine nonlinear convergence in both codes before comparing fields.
fields_rc=0
python scripts/compare_th03_native_fields.py "$out" || fields_rc=$?
# Only audit the returned CFDX wall solution after nonlinear certification.
# The existing resolved-wall threshold is preserved (y+ <= 1).
wall_rc=2
if python - "$out/physical-evidence.json" <<'PY'
import json
import sys
from pathlib import Path
sys.exit(0 if json.loads(Path(sys.argv[1]).read_text()).get(
    "v8_nonlinear_certificate_passed") is True else 1)
PY
then
  wall_rc=0
  python scripts/audit_th03_wall_resolution.py \
    --face-csv "$out/cfdx/benchmark_observables/face_fluxes.csv" \
    --cell-csv "$out/cfdx/benchmark_observables/cell_fields.csv" \
    --case-h5 "$out/bfs.cfdx.h5" \
    --patch lowerWall --patch upperWall --density 1.2 \
    --kinematic-viscosity 1.56e-5 --output "$out/wall-resolution.json" \
    || wall_rc=$?
fi
# An exit code alone is not a physical certificate. Extended mesh quality,
# nonlinear qualification and existing wall preflight must all pass.
test "$of_rc" -eq 0 && test "$cfdx_rc" -eq 0 && test "$qual_rc" -eq 0 \
  && test "$timing_rc" -eq 0 && test "$fields_rc" -eq 0 \
  && test "$wall_rc" -eq 0 && test "$extended_ok" = true
