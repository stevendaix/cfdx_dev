#!/usr/bin/env bash
# Run from the repository root. Omit the mode for fast or pass normal for the original baseline.
set -eu
binary=${1:?pass bfs_sst_ab executable}
mode=${2:-fast}
unset BFS_HIGH_LOW BFS_COMPENSATED BFS_SCALED BFS_SHORT_PRESSURE BFS_BICG BFS_LIGHT BFS_DIRECT
case "$mode" in
  normal) ;;
  compensated) export BFS_COMPENSATED=1 ;;
  high) export BFS_HIGH_LOW=1 ;;
  short) export BFS_HIGH_LOW=1 BFS_SHORT_PRESSURE=1 ;;
  light) export BFS_HIGH_LOW=1 BFS_SHORT_PRESSURE=1 BFS_LIGHT=1 ;;
  bicg) export BFS_HIGH_LOW=1 BFS_SHORT_PRESSURE=1 BFS_BICG=1 ;;
  fast) export BFS_HIGH_LOW=1 BFS_SHORT_PRESSURE=1 BFS_LIGHT=1 BFS_BICG=1 ;;
  direct) export BFS_HIGH_LOW=1 BFS_SHORT_PRESSURE=1 BFS_LIGHT=1 BFS_DIRECT=1 ;;
  combined) export BFS_HIGH_LOW=1 BFS_SCALED=1 ;;
  scaled) export BFS_SCALED=1 ;;
  *) echo "Use normal, compensated, high, short, light, bicg, fast, direct, combined or scaled" >&2; exit 2 ;;
esac
out=${BFS_OUT:-build/bfs_full_startup/$mode}
mkdir -p "$out"
export BFS_FULL_MESH="$out/full.dat"
python3 scripts/export_bfs_ab_mesh.py > "$BFS_FULL_MESH"
export CFDX_TIMING=summary CFDX_BFS_STAGE_TRACE=1 BFS_CERT_POST=1
unset BFS_GRADED
k=$(python3 -c 'from sys import path; path.insert(0,"scripts"); from generate_th03_openfoam_blockmesh import K_IN, VELOCITY; print(K_IN/VELOCITY**2)')
# First three arguments retain reduced driver syntax. Mesh dimensions come from full.dat.
status=0
{ time timeout "${BFS_TIMEOUT:-150}" "$binary" 4 tvd 1 "${BFS_ALPHA_U:-0.2}" "$k" 0.009 "${BFS_STEPS:-3}" "${BFS_ALPHA_P:-0.15}" 0.5 2 1 > "$out/startup.log" 2>&1; } 2>"$out/time.txt" || status=$?
echo "$status" > "$out/status.txt"
if [ "$status" != 0 ] && [ "$status" != 4 ]; then
    tail -5 "$out/startup.log" >&2
    exit "$status"
fi
grep -E 'PRESSURE_LINEAR_END|rejected|SST converged|did not converge' "$out/startup.log" | tail -5
exit "$status"
