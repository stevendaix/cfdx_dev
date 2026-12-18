"""Reproducible full-budget NACA/N9 and independent SST/thermal/BFS campaign.

By default no wall-clock timeout: each solver runs to its configured numerical
iteration budget. Every run has a distinct log, source/binary/mesh SHA256, and
explicit exit code. A successful CTest is NOT a physical certificate.

Examples:
  python scripts/run_cfdx_coupled_campaign.py --build build --meshes build/validation_meshes --out runs --only naca --models pcd block_local
  python scripts/run_cfdx_coupled_campaign.py --build build --meshes build/validation_meshes --out runs --only all
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

SCHUR_MODELS = ("pcd", "block_local", "lsc", "bfbt", "simple", "simplec")
N9_MODELS = SCHUR_MODELS
# (pressure-velocity algorithm, Schur approximation, outer preconditioner)
# The six default COUPLED variants are first; auxiliary PC variants follow.
# All runs use the same debug geometry, IC/BC and SST experiment settings.
BFS_VARIANTS = {
    "simple": ("simple", None, None),
    "simple_v41_two_cycle": ("simple", None, None),
    "simple_v18_jacobian": ("simple", None, None),
    "simple_v19_full_flux": ("simple", None, None),
    "simplec": ("simplec", None, None),
    "simplec_full_pressure": ("simplec", None, None),
    "pcd_auto": ("coupled", "pcd", "auto"),
    "pcd_restart_768": ("coupled", "pcd", "auto"),
    "pcd_inflow_768": ("coupled", "pcd", "auto"),
    "pcd_commutator_inflow_384": ("coupled", "pcd", "auto"),
    "pcd_commutator_inflow_768": ("coupled", "pcd", "auto"),
    # Same COUPLED/PCD setup, but explicitly selects the research commutator
    # action -Mp^-1 Fp Kp^-1. Kept opt-in: it is not part of the default matrix.
    "pcd_lumped_mass_commutator": ("coupled", "pcd", "auto"),
    "block_local_amg": ("coupled", "block_local", "coupled_block_schur"),
    "block_local_frozen1": ("coupled", "block_local", "coupled_block_schur"),
    "block_local_beta025": ("coupled", "block_local", "coupled_block_schur"),
    "block_local_beta05": ("coupled", "block_local", "coupled_block_schur"),
    "pcd_commutator_frozen1": ("coupled", "pcd", "auto"),
    "pcd_commutator_beta025": ("coupled", "pcd", "auto"),
    "pcd_commutator_beta05": ("coupled", "pcd", "auto"),
    "lsc_amg": ("coupled", "lsc", "coupled_block_schur"),
    "bfbt_amg": ("coupled", "bfbt", "coupled_block_schur"),
    "simple_schur_amg": ("coupled", "simple", "coupled_block_schur"),
    "simplec_schur_amg": ("coupled", "simplec", "coupled_block_schur"),
    "pcd_pcd": ("coupled", "pcd", "pcd"),
    "pcd_amg": ("coupled", "pcd", "coupled_block_schur"),
    "block_local_mgr": ("coupled", "block_local", "mgr"),
    "block_local_braess": ("coupled", "block_local", "braess_sarazin"),
}
PCD_RESTART_EXPERIMENTS = {
    "pcd_restart_768": {"coupled_gmres_restart": "768"},
    "pcd_inflow_768": {
        "coupled_gmres_restart": "768",
        "pcd_pressure_inflow_dirichlet_experimental": "1",
    },
    "pcd_commutator_inflow_768": {
        "coupled_gmres_restart": "768",
        "pcd_pressure_inflow_dirichlet_experimental": "1",
        "pcd_lumped_mass_commutator_experimental": "true",
    },
    "pcd_commutator_inflow_384": {
        "coupled_gmres_restart": "384",
        "pcd_pressure_inflow_dirichlet_experimental": "1",
        "pcd_lumped_mass_commutator_experimental": "true",
    },
}
COUPLED_OUTER_EXPERIMENTS = {
    f"{family}_{label}": {
        "sst_frozen_blending_sweeps": "1",
        **({"coupled_outer_step_v43_experimental": beta} if beta else {}),
    }
    for family in ("block_local", "pcd_commutator")
    for label, beta in (("frozen1", None), ("beta025", "0.25"), ("beta05", "0.5"))
}
# Same nonlinear experiment for each coupled strategy from the original matrix.
# PCD variants retain the independently tested auxiliary operator and restart.
COUPLED_OUTER_BASES = {
    variant: "pcd_commutator_inflow_384"
    if variant.startswith("pcd_")
    else "block_local_amg"
    for variant in COUPLED_OUTER_EXPERIMENTS
}
for _base in (
    "lsc_amg",
    "bfbt_amg",
    "simple_schur_amg",
    "simplec_schur_amg",
    "pcd_pcd",
    "pcd_amg",
    "block_local_mgr",
    "block_local_braess",
):
    _variant = f"{_base}_beta05"
    BFS_VARIANTS[_variant] = BFS_VARIANTS[_base]
    COUPLED_OUTER_BASES[_variant] = _base
    COUPLED_OUTER_EXPERIMENTS[_variant] = dict(
        COUPLED_OUTER_EXPERIMENTS["block_local_beta05"]
    )

PCD_RESTART_EXPERIMENTS.update(
    {
        variant: {
            **PCD_RESTART_EXPERIMENTS["pcd_commutator_inflow_384"],
            **settings,
        }
        for variant, settings in COUPLED_OUTER_EXPERIMENTS.items()
        if BFS_VARIANTS[variant][1] == "pcd"
    }
)
SEGREGATED_RELAXATION_EXPERIMENTS = {
    "simplec_full_pressure": {
        "under_relaxation_momentum": 0.5,
        "under_relaxation_pressure": 1.0,
    },
}
BFS_VARIANT_RAW_SETTINGS = {
    "simplec_full_pressure": {"sst_frozen_blending_sweeps": "1"},
    **COUPLED_OUTER_EXPERIMENTS,
    **PCD_RESTART_EXPERIMENTS,
    # Compare identical sparse pressure operators with relaxed vs full face
    # corrections. Keep the physical pressure relaxation and SST gates fixed.
    "simple_v18_jacobian": {"v18_sparse_flux_pressure_jacobian": "true"},
    "simple_v19_full_flux": {
        "v18_sparse_flux_pressure_jacobian": "true",
        "v19_full_pressure_flux_step": "true",
    },
    # Controlled SIMPLE-only experiment for the observed persistent SST
    # two-cycle. V41 changes Picard damping only; all physical gates stay fixed.
    "simple_v41_two_cycle": {"sst_two_cycle_rescue_v41_experimental": "true"},
    "pcd_lumped_mass_commutator": {"pcd_lumped_mass_commutator_experimental": "true"},
}
# Keep experimental action variants explicitly selectable but out of the
# default campaign until their cost and convergence are independently assessed.
DEFAULT_BFS_VARIANTS = tuple(
    name
    for name in BFS_VARIANTS
    if name not in PCD_RESTART_EXPERIMENTS
    and name not in COUPLED_OUTER_EXPERIMENTS
    and name not in SEGREGATED_RELAXATION_EXPERIMENTS
    and name
    not in {"pcd_lumped_mass_commutator", "simple_v18_jacobian", "simple_v19_full_flux"}
)


def apply_bfs_variant_settings(case_path: Path, variant: str) -> None:
    """Apply explicitly opted-in experimental settings to a generated case."""
    settings = BFS_VARIANT_RAW_SETTINGS.get(variant, {})
    relaxation = SEGREGATED_RELAXATION_EXPERIMENTS.get(variant, {})
    if not settings and not relaxation:
        return
    import h5py

    with h5py.File(case_path, "r+") as h5:
        setup = json.loads(h5.attrs["case_setup_json"])
        numerics = setup.setdefault("numerics", {})
        raw_settings = numerics.setdefault("raw_settings", {})
        raw_settings.update(settings)
        numerics.update(relaxation)
        del h5.attrs["case_setup_json"]
        h5.attrs["case_setup_json"] = json.dumps(setup)

    # Read back the serialized case contract before launching the solver.
    # This prevents a campaign label from being mistaken for an applied knob.
    with h5py.File(case_path, "r") as h5:
        persisted_setup = json.loads(h5.attrs["case_setup_json"])
    persisted_settings = persisted_setup.get("numerics", {}).get("raw_settings", {})
    mismatches = {
        key: {"expected": value, "actual": persisted_settings.get(key)}
        for key, value in settings.items()
        if persisted_settings.get(key) != value
    }
    mismatches.update(
        {
            key: {"expected": value, "actual": persisted_setup["numerics"].get(key)}
            for key, value in relaxation.items()
            if persisted_setup["numerics"].get(key) != value
        }
    )
    if mismatches:
        raise RuntimeError(
            f"{variant}: experimental settings did not persist in {case_path}: "
            f"{mismatches}"
        )


CTESTS = {
    "bfs": ("test_bfs_quick",),
    "sst_thermal": (
        "test_turbulence_qualification_equations",
        "test_production_sst_thermal_coupling",
        "test_thermal_vv",
        "test_radiation_vv",
        "test_s2s_radiation_vv",
    ),
}


def verify_n9_shard(content: str, schur_model: str, exit_code: int) -> dict:
    """Reuse the strict physical oracle; an EXIT_ZERO is never enough."""
    script = Path(__file__).resolve().with_name("qualify_coupled_matrix.py")
    spec = importlib.util.spec_from_file_location("cfdx_n9_physical_gate", script)
    if spec is None or spec.loader is None:
        raise RuntimeError("N9 physical certificate implementation missing")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.summarize_n9_physical_shard(content, schur_model, exit_code)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as file:
        while chunk := file.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def audit_outer_experiment_trace(content: str, settings: dict[str, str]) -> dict:
    """Check that the intended SST sweep and carrier step ran at the first state."""
    import re

    beginnings = [
        line
        for line in content.splitlines()
        if line.startswith("BFS_PHASE_V10 ") and " phase=SST_TRANSPORT_BEGIN " in line
    ]
    frozen = [
        re.findall(r"(?:^| )frozen_sweeps=(\d+)(?: |$)", line) for line in beginnings
    ]
    beta = settings.get("coupled_outer_step_v43_experimental")
    first = re.search(
        r"COUPLED_CARRIER_STEP_V43 iteration=1 retry=0 beta=([0-9.]+(?:[eE][+-]?\d+)?) "
        r"linear_candidate_certified=1 updated_linear_solution_certified=0 "
        r"flux_rederived_from_trial_state=1 physical_qualified=0",
        content,
    )
    sweep_ok = bool(frozen) and all(
        values == [settings["sst_frozen_blending_sweeps"]] for values in frozen
    )
    beta_ok = (
        first is not None and first.group(1) == beta
        if beta is not None
        else "COUPLED_CARRIER_STEP_V43 " not in content
    )
    return {
        "frozen_sweeps_verified": sweep_ok,
        "initial_carrier_step_verified": beta_ok,
        "verified": sweep_ok and beta_ok,
    }


def execute(
    tag: str,
    cmd: list[str],
    env: dict[str, str],
    out: Path,
    *,
    wall_timeout: float | None,
) -> dict:
    out.mkdir(parents=True, exist_ok=True)
    logfile = out / (tag + ".log")
    executable = Path(shutil.which(cmd[0]) or cmd[0]).resolve()
    present = executable.is_file()
    result = {
        "case": tag,
        "command": cmd,
        "binary_sha256": sha256(executable) if present else None,
        "mesh_sha256": sha256(Path(cmd[2]))
        if len(cmd) >= 3 and cmd[1] == "--single" and Path(cmd[2]).is_file()
        else (
            sha256(Path(cmd[cmd.index("--mesh") + 1]))
            if "--mesh" in cmd and Path(cmd[cmd.index("--mesh") + 1]).is_file()
            else None
        ),
        "env": {
            key: value for key, value in sorted(env.items()) if key.startswith("CFDX_")
        },
        "log": str(logfile),
        "exit_code": None,
        "wall_seconds": 0.0,
        "execution": "NOT_RUN",
        "physical_certificate": "NOT_QUALIFIED",
    }
    if not present:
        result["reason"] = "executable_missing"
        return result
    if result["mesh_sha256"] is None and len(cmd) >= 3 and cmd[1] == "--single":
        result["reason"] = "mesh_missing"
        return result
    start = time.monotonic()
    with logfile.open("w") as f:
        try:
            run = subprocess.run(
                cmd,
                env=env,
                stdout=f,
                stderr=subprocess.STDOUT,
                timeout=wall_timeout,
                check=False,
            )
            result["exit_code"] = run.returncode
            result["execution"] = "EXIT_ZERO" if run.returncode == 0 else "FAILED"
        except subprocess.TimeoutExpired:
            result["execution"] = "TIMEOUT_INCOMPLETE"
            result["reason"] = "explicit_wall_timeout"
        except OSError as exc:
            result["execution"] = "FAILED_TO_START"
            result["reason"] = str(exc)
    result["wall_seconds"] = time.monotonic() - start
    if tag.startswith("bfs_") and tag.removeprefix("bfs_") in BFS_VARIANTS:
        from diagnose_bfs_failure_v10 import classify_log

        content = (
            logfile.read_text(encoding="utf-8", errors="replace")
            if logfile.exists()
            else ""
        )
        result["first_blocker_v10"] = classify_log(
            content, execution=result["execution"], exit_code=result["exit_code"]
        )
        result["log_sha256"] = sha256(logfile) if logfile.exists() else None
        variant = tag.removeprefix("bfs_")
        algorithm, schur, preconditioner = BFS_VARIANTS[variant]
        result["bfs_variant_raw_settings"] = BFS_VARIANT_RAW_SETTINGS.get(variant, {})
        if variant in COUPLED_OUTER_EXPERIMENTS:
            result["coupled_outer_runtime_trace"] = audit_outer_experiment_trace(
                content, COUPLED_OUTER_EXPERIMENTS[variant]
            )
            if (
                not result["coupled_outer_runtime_trace"]["verified"]
                and result["execution"] == "EXIT_ZERO"
            ):
                result["execution"] = "EXIT_ZERO_BUT_COUPLED_OUTER_TRACE_INVALID"
        if variant in SEGREGATED_RELAXATION_EXPERIMENTS:
            relaxation = SEGREGATED_RELAXATION_EXPERIMENTS[variant]
            audit = audit_outer_experiment_trace(
                content, BFS_VARIANT_RAW_SETTINGS[variant]
            )
            requested = (
                f"Case under-relaxation alpha_u={relaxation['under_relaxation_momentum']:g} "
                f"alpha_p={relaxation['under_relaxation_pressure']:g}"
            )
            audit["relaxation_verified"] = requested in content.splitlines()
            audit["verified"] = audit["verified"] and audit["relaxation_verified"]
            result["segregated_runtime_trace"] = audit
            result["bfs_variant_relaxation"] = relaxation
            if not audit["verified"] and result["execution"] == "EXIT_ZERO":
                result["execution"] = "EXIT_ZERO_BUT_SEGREGATED_TRACE_INVALID"
        if variant in ("simple_v18_jacobian", "simple_v19_full_flux"):
            sparse = "V18_FULL_FLUX_OPERATOR mode=sparse iteration=1 " in content
            full = "V19 full pressure flux step, relaxed physical pressure:" in content
            verified = sparse and full == (variant == "simple_v19_full_flux")
            result["pressure_flux_runtime_trace"] = {
                "sparse_jacobian": sparse,
                "full_face_step": full,
                "verified": verified,
            }
            if not verified and result["execution"] == "EXIT_ZERO":
                result["execution"] = "EXIT_ZERO_BUT_PRESSURE_FLUX_TRACE_INVALID"
        if variant in PCD_RESTART_EXPERIMENTS:
            requested_inflow = (
                "pcd_pressure_inflow_dirichlet_experimental"
                in PCD_RESTART_EXPERIMENTS[variant]
            )
            observed_inflow = (
                "PCD auxiliary pressure-inflow Dirichlet: experimental" in content
            )
            result["pcd_inflow_trace"] = {
                "requested": requested_inflow,
                "observed": observed_inflow,
            }
            if (
                requested_inflow != observed_inflow
                and result["execution"] == "EXIT_ZERO"
            ):
                result["execution"] = "EXIT_ZERO_BUT_PCD_INFLOW_TRACE_INVALID"
        if (
            variant in ("pcd_auto", "pcd_lumped_mass_commutator")
            or variant in PCD_RESTART_EXPERIMENTS
        ):
            action_trace = "PCD research pcd_lumped_mass_commutator_experimental="
            expected_trace = (
                result["bfs_variant_raw_settings"].get(
                    "pcd_lumped_mass_commutator_experimental"
                )
                == "true"
            )
            trace_enabled = (
                f"{action_trace}1 (preconditioner only, physics criteria unchanged)"
                in content
            )
            trace_present = action_trace in content
            trace_ok = trace_enabled if expected_trace else not trace_present
            result["pcd_action_runtime_trace"] = {
                "expected": (
                    "LumpedMassCommutator"
                    if expected_trace
                    else "LegacySingleConvectionDiffusionInverse"
                ),
                "trace_present": trace_present,
                "trace_enabled": trace_enabled,
                "verified": trace_ok,
            }
            if not trace_ok:
                result["execution"] = (
                    "EXIT_ZERO_BUT_PCD_ACTION_TRACE_INVALID"
                    if result["execution"] == "EXIT_ZERO"
                    else result["execution"]
                )
                result["reason"] = "pcd_action_runtime_trace_mismatch"
        from qualify_bfs_schur_evidence import audit_bfs_mass, validate_bfs_evidence

        output_flag = cmd.index("--output-dir") + 1 if "--output-dir" in cmd else -1
        run_dir = Path(cmd[output_flag]) if output_flag > 0 else out / "missing_run_dir"
        result["bfs_mass_gate"] = audit_bfs_mass(run_dir)
        result["bfs_v8_gate"] = validate_bfs_evidence(
            run_dir,
            result["exit_code"],
            algorithm=algorithm,
            schur=schur,
            preconditioner=preconditioner,
            case_sha256=result["mesh_sha256"],
            case_path=Path(cmd[cmd.index("--mesh") + 1]) if "--mesh" in cmd else None,
        )
        if (
            result["execution"] == "EXIT_ZERO"
            and not result["bfs_v8_gate"]["nonlinear_v8_proven"]
        ):
            result["execution"] = "EXIT_ZERO_BUT_BFS_V8_EVIDENCE_INVALID"
        elif (
            result["execution"] == "EXIT_ZERO" and not result["bfs_mass_gate"]["passed"]
        ):
            result["execution"] = "EXIT_ZERO_BUT_BFS_MASS_INVALID"
    # Independently parse only current execution output. A historical log and
    # EXIT_ZERO with missing stages must not become qualification evidence.
    if tag.startswith("n9_") and result["exit_code"] is not None:
        with logfile.open(encoding="utf-8", errors="replace") as stream:
            current_log = stream.read()
        selected_model = tag.removeprefix("n9_")
        physical = verify_n9_shard(current_log, selected_model, result["exit_code"])
        result["n9_independent_shard_gate"] = physical
        result["physical_certificate"] = (
            "N9_FOUR_CASE_STRICT_GATE_PASSED_EXTERNAL_QUALIFICATION_STILL_REQUIRED"
            if physical["physical_shard_gate_complete"]
            else "NOT_QUALIFIED"
        )
        if (
            result["execution"] == "EXIT_ZERO"
            and not physical["physical_shard_gate_complete"]
        ):
            result["execution"] = "EXIT_ZERO_BUT_N9_PHYSICAL_EVIDENCE_INVALID"
    return result


def build_commands(args: argparse.Namespace):
    build = args.build.resolve()
    if args.only in ("naca", "all"):
        for n in args.levels:
            mesh = args.meshes.resolve() / f"naca0012_laminar_n{n}.h5"
            for model in args.models:
                tag = f"naca_n{n}_{model}"
                env = os.environ.copy()
                # Clear options that could silently change the numerical setup
                # between models/runs through inherited shell variables.
                for key in list(env):
                    if key.startswith(("CFDX_NACA_", "CFDX_PCD_FP_CAPTURE_")):
                        env.pop(key)
                env.update(
                    {
                        "CFDX_NACA_ALGORITHM": "COUPLED",
                        "CFDX_NACA_COUPLED_SCHUR": model,
                        "CFDX_NACA_LINEAR_TOLERANCE": "1e-12",
                        "CFDX_NACA_FARFIELD_PRESSURE_NEUMANN": "1",
                        "CFDX_NACA_REQUIRE_KINEMATIC_FACE_FLUX": "1",
                        "CFDX_NACA_CONVECTION_CELL_LIMITED": "1",
                        "CFDX_NACA_WALL_TRACTION_FACE": "1",
                        "CFDX_NACA_WALL_GRADIENT_WLS": "1",
                        "CFDX_NACA_PHYSICAL_HISTORY_CSV": str(
                            args.out.resolve() / (tag + "_history.csv")
                        ),
                        "CFDX_NACA_CONVERGED_FORCE_CSV": str(
                            args.out.resolve() / (tag + "_force.csv")
                        ),
                        "CFDX_NACA_RAW_WALL_FACES_CSV": str(
                            args.out.resolve() / (tag + "_raw_faces.csv")
                        ),
                    }
                )
                if getattr(args, "schur_action_guard", False):
                    # Same option for all six; never silently switch Schur.
                    env["CFDX_NACA_SCHUR_ACTION_GUARD"] = "1"
                if model == "pcd":
                    env["CFDX_PCD_FP_CAPTURE_PREFIX"] = str(
                        args.out.resolve() / (tag + "_Fp")
                    )
                    env["CFDX_PCD_FP_CAPTURE_DIFFICULT_PREFIX"] = str(
                        args.out.resolve() / (tag + "_difficult_Fp")
                    )
                yield (
                    tag,
                    [
                        str(build / "test_naca0012_qualification"),
                        "--single",
                        str(mesh),
                        "0.6",
                        "0.25",
                        str(args.iterations),
                    ],
                    env,
                )
    if args.only in ("n9", "all"):
        for model in args.n9_models:
            tag = f"n9_{model}"
            env = os.environ.copy()
            for key in list(env):
                if key.startswith(("CFDX_NACA_", "CFDX_PCD_FP_CAPTURE_")):
                    env.pop(key)
            env["CFDX_PCD_FP_CAPTURE_PREFIX"] = str(args.out.resolve() / (tag + "_Fp"))
            env["CFDX_PCD_FP_CAPTURE_DIFFICULT_PREFIX"] = str(
                args.out.resolve() / (tag + "_difficult_Fp")
            )
            yield (
                tag,
                [
                    str(build / "test_n9_physical_matrix"),
                    "--schur-model",
                    model,
                    "--require-independent-face",
                ],
                env,
            )
    if args.only in ("bfs", "all"):
        from generate_th03_bfs_case import reconfigure_bfs_reference_case, write_case

        reference = None
        for variant in getattr(args, "bfs_variants", list(BFS_VARIANTS)):
            algorithm, schur, preconditioner = BFS_VARIANTS[variant]
            tag = f"bfs_{variant}"
            case_file = args.out.resolve() / "bfs_cases" / f"{tag}.cfdx.h5"
            reference_case = getattr(args, "bfs_reference_case", None)
            if reference_case:
                generated = reconfigure_bfs_reference_case(
                    Path(reference_case),
                    case_file,
                    algorithm=algorithm,
                    schur=schur,
                    preconditioner=preconditioner,
                    iterations=args.iterations,
                )
            else:
                generated = write_case(
                    case_file,
                    n_up=getattr(args, "bfs_upstream", 4),
                    n_down=getattr(args, "bfs_downstream", 16),
                    ny=getattr(args, "bfs_ny", 10),
                    step_cells=getattr(args, "bfs_step_cells", 2),
                    wall_stretch=getattr(args, "bfs_wall_stretch", 0.0),
                    algorithm=algorithm,
                    schur=schur,
                    preconditioner=preconditioner,
                    iterations=args.iterations,
                )
            apply_bfs_variant_settings(case_file, variant)
            fingerprint = (generated["topology_hash"], generated["geometry_hash"])
            if reference is None:
                reference = fingerprint
            elif fingerprint != reference:
                raise ValueError(
                    "BFS cases do not share identical mesh topology and geometry"
                )
            run_dir = args.out.resolve() / "bfs_runs" / tag
            if run_dir.exists():
                # Never allow a prior successful run to satisfy this run's gate.
                shutil.rmtree(run_dir)
            env = os.environ.copy()
            for key in list(env):
                if key.startswith(("CFDX_NACA_", "CFDX_PCD_FP_CAPTURE_")):
                    env.pop(key)
            env["CFDX_BFS_STAGE_TRACE"] = "1"
            # Read-only phase timing; no solver controls or acceptance gates change.
            env["CFDX_TIMING"] = "summary"
            # On the existing fail-closed SST fixed-point stall, emit the
            # exact worst k/omega FV rows and their convection/diffusion/
            # production/destruction/cross-diffusion decomposition. This is
            # read-only and does not alter the acceptance predicate.
            env["CFDX_SST_STALL_FORENSICS_V42"] = "1"
            yield (
                tag,
                [
                    str(build / "cfdx_production_solver"),
                    "--mesh",
                    str(case_file),
                    "--output-dir",
                    str(run_dir),
                    "--iterations",
                    str(args.iterations),
                    "--experimental-sst",
                    "--benchmark-export",
                    "--momentum-budget-csv",
                    "momentum_budget.csv",
                    "--momentum-budget-every",
                    "5",
                ],
                env,
            )
    for group in ("bfs", "sst_thermal"):
        if args.only not in (group, "all"):
            continue
        for test in CTESTS[group]:
            tag = f"{group}_{test}"
            env = os.environ.copy()
            yield (
                tag,
                [
                    "ctest",
                    "--no-tests=error",
                    "--test-dir",
                    str(build),
                    "-R",
                    f"^{test}$",
                    "--output-on-failure",
                ],
                env,
            )


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--build", type=Path, required=True)
    p.add_argument("--meshes", type=Path, default=Path("build/validation_meshes"))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument(
        "--only", choices=("naca", "n9", "bfs", "sst_thermal", "all"), default="all"
    )
    p.add_argument(
        "--models", choices=SCHUR_MODELS, nargs="+", default=list(SCHUR_MODELS)
    )
    p.add_argument("--n9-models", choices=N9_MODELS, nargs="+", default=list(N9_MODELS))
    p.add_argument(
        "--levels", type=int, choices=(64, 128, 256), nargs="+", default=[64, 128, 256]
    )
    p.add_argument("--iterations", type=int, default=1500)
    p.add_argument(
        "--bfs-reference-case",
        type=Path,
        help="existing HDF5 BFS case with real inlet SST and bounded order-2 convection; preserve mesh and BCs",
    )
    p.add_argument(
        "--bfs-variants",
        choices=tuple(BFS_VARIANTS),
        nargs="+",
        default=list(DEFAULT_BFS_VARIANTS),
        help=(
            "BFS debug campaign; experimental PCD actions remain opt-in "
            "via an explicit --bfs-variants selection"
        ),
    )
    p.add_argument("--bfs-upstream", type=int, default=4)
    p.add_argument("--bfs-downstream", type=int, default=16)
    p.add_argument("--bfs-ny", type=int, default=10)
    p.add_argument("--bfs-step-cells", type=int, default=2)
    p.add_argument("--bfs-wall-stretch", type=float, default=0.0)
    p.add_argument(
        "--source-archive", type=Path, help="optional immutable source ZIP; hash only"
    )
    p.add_argument(
        "--source-revision",
        help="declared Git commit (not an independently verified build link)",
    )
    p.add_argument(
        "--schur-action-guard",
        action="store_true",
        help="experimental common original-A action bound; no fallback; default OFF",
    )
    p.add_argument(
        "--wall-timeout",
        type=float,
        default=None,
        help="optional explicit local resource cap; default NONE",
    )
    args = p.parse_args(argv)
    if (
        args.iterations < 1
        or args.iterations > 100000
        or (args.wall_timeout is not None and args.wall_timeout <= 0)
    ):
        p.error("invalid numerical budget or runtime limit")
    if len(set(args.bfs_variants)) != len(args.bfs_variants):
        p.error("duplicate BFS variant would reuse evidence folder")
    args.out.mkdir(parents=True, exist_ok=True)
    records = []
    for tag, cmd, env in build_commands(args):
        print(f"CFDX_CAMPAIGN_START: {tag}", flush=True)
        result = execute(tag, cmd, env, args.out, wall_timeout=args.wall_timeout)
        records.append(result)
        (args.out / "coupled_matrix_campaign.json").write_text(
            json.dumps(
                {
                    "schema": "cfdx-full-coupled-matrix/v1",
                    "iterations": args.iterations,
                    "source_archive_sha256": sha256(args.source_archive)
                    if args.source_archive and args.source_archive.is_file()
                    else None,
                    "declared_source_revision": args.source_revision,
                    "binary_source_correspondence_proven": False,
                    "schur_action_guard": args.schur_action_guard,
                    "wall_timeout": args.wall_timeout,
                    "cases": records,
                    "physical_validation": "UNQUALIFIED_UNTIL_INDEPENDENT_EVIDENCE",
                },
                indent=2,
                allow_nan=False,
            )
            + "\n"
        )
        print(f"CFDX_CAMPAIGN_DONE: {tag} {result['execution']}", flush=True)
    software_ok = bool(records) and all(r["execution"] == "EXIT_ZERO" for r in records)
    bfs_ok = all(
        r.get("bfs_v8_gate", {}).get("nonlinear_v8_proven", False)
        for r in records
        if r["case"].removeprefix("bfs_") in BFS_VARIANTS
        and r["case"].startswith("bfs_")
    )
    return 0 if software_ok and bfs_ok else 2


if __name__ == "__main__":
    raise SystemExit(main())
