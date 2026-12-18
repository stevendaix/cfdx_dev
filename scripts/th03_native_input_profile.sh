# Sourced by run_th03_native_matched.sh. This only prepares CFDX inputs;
# success here says nothing about either solver or physical qualification.
th03_native_input_profile() {
  local profile="$1" case_dir="$2" out="$3"
  case "$profile" in
    legacy|consistent-sst-pair|direct-sst-pair|provisional-sst-pair) ;;
    *) echo "Unknown TH03 CFDX profile: $profile" >&2; return 2 ;;
  esac
  local common=(
    --openfoam-case "$case_dir" --native-reference-fields
    --max-iterations 1500 --pressure-krylov fgmres
    --pressure-preconditioner anisotropic_line_amg --pressure-linear-tolerance 1e-11
    --pressure-linear-scaling symmetric_diagonal --pressure-refinement-steps 3
    --sst-relative-gate --sst-compensated-gate
    --openfoam-kqr-wall-v16 --sst-molecular-wall-diffusion --v17-active-wall-operator
  )
  if [[ "$profile" == legacy ]]; then
    python scripts/generate_th03_openfoam_blockmesh.py "${common[@]}" \
      --output "$out/bfs.cfdx.h5" || return "$?"
    return 0
  fi
  local ready=(--convection-scheme second_order_upwind --certificate-ready)
  if [[ "$profile" == direct-sst-pair ]]; then
    ready+=(--v18-sparse-flux-pressure-jacobian --v19-full-pressure-flux-step
            --sst-provisional --direct-sst-progress)
  elif [[ "$profile" == provisional-sst-pair ]]; then
    ready+=(--sst-provisional --short-provisional-sst)
  fi
  python scripts/generate_th03_openfoam_blockmesh.py "${common[@]}" "${ready[@]}" \
    --output "$out/bfs-control.cfdx.h5" > "$out/import-control.json" || return "$?"
  python scripts/generate_th03_openfoam_blockmesh.py "${common[@]}" "${ready[@]}" \
    --consistent-inner-sst --output "$out/bfs.cfdx.h5" || return "$?"
  python scripts/verify_th03_sst_pair.py "$out/bfs-control.cfdx.h5" "$out/bfs.cfdx.h5" \
    > "$out/sst-comparison-inputs.json" || return "$?"
}
