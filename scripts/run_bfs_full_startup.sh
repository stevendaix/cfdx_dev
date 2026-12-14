#!/usr/bin/env bash
# Run from repository root with the compiled bfs_sst_ab executable.
set -eu
binary=${1:?pass bfs_sst_ab executable}
out=${BFS_OUT:-build/bfs_full_startup}
mkdir -p "$out"
export BFS_FULL_MESH="$out/full.dat"
python3 scripts/export_bfs_ab_mesh.py > "$BFS_FULL_MESH"
export CFDX_TIMING=summary CFDX_BFS_STAGE_TRACE=1 BFS_CERT_POST=1
unset BFS_GRADED
k=$(python3 -c 'from sys import path; path.insert(0,"scripts"); from generate_th03_openfoam_blockmesh import K_IN, VELOCITY; print(K_IN/VELOCITY**2)')
# First three arguments retain reduced driver syntax. Mesh dimensions come from full.dat.
status=0
{ time timeout 600 "$binary" 4 tvd 1 0.2 "$k" 0.009 25 0.15 0.5 2 1 > "$out/startup.log" 2>&1; } 2>"$out/time.txt" || status=$?
echo "$status" > "$out/status.txt"
tail -5 "$out/startup.log"
exit "$status"
