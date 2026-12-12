#!/usr/bin/env bash
# Independent native reference on a versioned OpenFOAM tutorial. Same mesh
# does NOT imply the same SST wall law, discretization or convergence criteria.
set -euo pipefail
solver=$(realpath "$1")
out=$(realpath "$2")
mkdir -p "$out"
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
cp -a "$case_dir/0.orig" "$case_dir/0"
foam bash -c 'pwd; ls -la /case/system /case/constant; test -s /case/system/controlDict' \
  | tee "$out/container-preflight.log"
foam foamDictionary /case/system/controlDict -entry writeFormat -set ascii
foam foamDictionary /case/system/controlDict -entry writeCompression -set off
foam foamDictionary /case/constant/turbulenceProperties -entry RAS.RASModel -set kOmegaSST
foam blockMesh -case /case 2>&1 | tee "$out/blockMesh.log"
foam checkMesh -case /case 2>&1 | tee "$out/checkMesh.log"
grep -q 'Mesh OK' "$out/checkMesh.log"
for field in points faces owner neighbour boundary; do
  test -s "$case_dir/constant/polyMesh/$field"
done
find "$case_dir/constant/polyMesh" -maxdepth 1 -type f -print0 | sort -z | xargs -0 sha256sum > "$out/native-mesh.sha256"
# Import identical native topology; reject a surrogate or a different count.
python scripts/generate_th03_openfoam_blockmesh.py \
  --openfoam-case "$case_dir" --native-reference-fields --output "$out/bfs.cfdx.h5" \
  --max-iterations 1500 --pressure-krylov fgmres \
  --pressure-preconditioner anisotropic_line_amg --pressure-linear-tolerance 1e-11 \
  --pressure-linear-scaling symmetric_diagonal --pressure-refinement-steps 3 \
  --sst-relative-gate --sst-compensated-gate \
  --openfoam-kqr-wall-v16 --sst-molecular-wall-diffusion --v17-active-wall-operator \
  | tee "$out/import.log"
python scripts/require_th03_native_geometry.py --case-h5 "$out/bfs.cfdx.h5" --output "$out/geometry.json"
python - "$out/bfs.cfdx.h5" <<'PY'
import sys
import h5py
with h5py.File(sys.argv[1]) as h:
    if int(h.attrs["n_cells"]) != 20540:
        raise SystemExit("Expected native TH03 20540 cells; refusing surrogate")
PY
# Preserve the original OpenFOAM configuration and log both exit statuses,
# even if one solver does not converge. No speedup claimed on unequal models.
set +e
/usr/bin/time -q -f '%e' -o "$out/openfoam-wall-seconds.txt" timeout 3600 \
  docker run --rm -v "$case_dir:/case" -w /case -e OMP_NUM_THREADS=1 "$image" simpleFoam -case /case \
  > "$out/openfoam.log" 2>&1
of_rc=$?
/usr/bin/time -q -f '%e' -o "$out/cfdx-wall-seconds.txt" timeout 3600 \
  env CFDX_TIMING=1 "$solver" --mesh "$out/bfs.cfdx.h5" --experimental-sst --iterations 1500 \
  --benchmark-export --output-dir "$out/cfdx" > "$out/cfdx.log" 2>&1
cfdx_rc=$?
python scripts/qualify_bfs_driver_seegmiller_v10.py --run "$out/cfdx" \
  --case "$out/bfs.cfdx.h5" --algorithm simple --exit-code "$cfdx_rc" \
  --density 1.2 --u-ref 44.2 --output "$out/physical-evidence.json"
qual_rc=$?
set -e
python - "$out" "$of_rc" "$cfdx_rc" "$qual_rc" <<'PY'
import json
import sys
from pathlib import Path
out = Path(sys.argv[1])
report = {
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
python scripts/summarize_th03_timings.py "$out"
# Field alignment and timing are independent from the final physical gate.
# Require genuine nonlinear convergence in both codes before comparing fields.
python scripts/compare_th03_native_fields.py "$out"
# An exit code alone is not a physical certificate. Keep this gate red
# until the independent qualification is actually satisfied.
test "$of_rc" -eq 0 && test "$cfdx_rc" -eq 0 && test "$qual_rc" -eq 0
