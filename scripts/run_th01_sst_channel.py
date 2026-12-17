"""Native SST open-channel precursor for TH-01 (#882, #943).

NOT periodic DNS qualification: the axial ends use the existing production
open-channel adapter, and fixed k/omega at the ends. Preserve all raw evidence.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import subprocess
import sys
import time
from collections import deque
from pathlib import Path

import h5py

ROOT = Path(__file__).resolve().parents[1]
# Use the existing, integrity-hashed production Poiseuille mesh fixture.
sys.path.insert(0, str(ROOT / "src/cfdx/python"))
sys.path.insert(0, str(ROOT / "tests/python"))
import test_n9_poiseuille_body_force_production as channel

RE_TAU = 178.12
H = 0.5
RHO = 1.0
U_TAU = 1.0
NU = U_TAU * H / RE_TAU
FORCE = U_TAU**2 / H
ITERATIONS = 3000
MESHES = {192: 2, 384: 4, 768: 8}
LENGTHS = (1, 4, 16)


def write_case(
    path: Path,
    ny: int,
    algorithm: str = "simple",
    *,
    length: int = 1,
    pressure_mode: str = "standard",
) -> None:
    if algorithm not in ("simple", "simplec"):
        raise ValueError("unsupported diagnostic algorithm")
    if length not in LENGTHS:
        raise ValueError("unsupported axial length")
    if pressure_mode not in ("standard", "v18-v19", "high-low"):
        raise ValueError("unsupported pressure mode")
    if pressure_mode != "standard" and algorithm != "simple":
        raise ValueError("experimental pressure modes require SIMPLE")
    fixture_settings = {
        "NX": length * MESHES[ny],
        "NY": ny,
        "DENSITY": RHO,
        "DYNAMIC_VISCOSITY": RHO * NU,
        "BODY_FORCE": (FORCE, 0.0, 0.0),
        "MAX_ITERATIONS": ITERATIONS,
    }
    original = {key: getattr(channel, key) for key in fixture_settings}
    try:
        for key, value in fixture_settings.items():
            setattr(channel, key, value)
        channel._write_case(path, length=float(length))
    finally:
        for key, value in original.items():
            setattr(channel, key, value)
    # Seed turbulence independently of DNS velocity data; no fitted profile.
    k, omega = 0.1, 10.0
    with h5py.File(path, "r+") as h5:
        setup = json.loads(h5.attrs["case_setup_json"])
        setup["source"]["case_name"] = "th01_open_channel_precursor"
        for entry in setup["numerics"]["selection"]["entries"]:
            if entry["family"] == "pressure_velocity":
                entry["configuration_key"] = f"pressure_velocity.{algorithm}"
        if pressure_mode != "standard":
            settings = setup["numerics"].setdefault("raw_settings", {})
            settings["v18_sparse_flux_pressure_jacobian"] = "true"
            settings["v19_full_pressure_flux_step"] = "true"
            if pressure_mode == "high-low":
                settings["pressure_high_low_production"] = "true"
        setup["turbulence_model"] = "k_omega_sst"
        setup["materials"][0]["turbulence_model"] = "k_omega_sst"
        setup["initial_condition"]["scalar_fields"] = {"k": k, "omega": omega}
        setup["initial_condition"]["velocity"] = 10.0
        setup["initial_condition"]["velocity_vector"] = [10.0, 0.0, 0.0]
        for patch in setup["boundary_conditions"]:
            name = patch["patch_name"]
            if name in ("bottom", "top"):
                conditions = [
                    {"field": "k", "type": "wall_k_zero", "value": 0.0},
                    {"field": "omega", "type": "wall_omega_sst", "value": 0.0},
                ]
            elif name in ("front", "back"):
                conditions = [
                    {"field": field, "type": "zero_gradient", "value": 0.0}
                    for field in ("k", "omega")
                ]
            else:
                # The master outlet adapter requires fixed k for modified
                # pressure. This differs from a periodic fully developed case.
                conditions = [
                    {"field": "k", "type": "fixed_value", "value": k},
                    {"field": "omega", "type": "fixed_value", "value": omega},
                ]
            patch["sst_scalar_conditions"] = conditions
        h5.attrs["case_setup_json"] = json.dumps(setup)


def finite(row: dict, key: str) -> float:
    x = float(row[key])
    if not math.isfinite(x):
        raise ValueError(f"nonfinite {key}")
    return x


def read_rows(path: Path) -> list[dict]:
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def diagnostics(directory: Path, ny: int, *, length: int = 1) -> dict:
    obs = directory / "benchmark_observables"
    cells = read_rows(obs / "cell_fields.csv")
    faces = read_rows(obs / "face_fluxes.csv")
    if len(cells) != length * MESHES[ny] * ny:
        raise ValueError("unexpected cell count")
    ids = {int(r["cell_id"]) for r in cells}
    if ids != set(range(len(cells))):
        raise ValueError("duplicate or missing cell IDs")
    volume = [finite(r, "volume_m3") for r in cells]
    if min(volume) <= 0 or not math.isclose(sum(volume), float(length), rel_tol=1e-10):
        raise ValueError("invalid cell volumes")
    u = [finite(r, "u_x_m_s") for r in cells]
    ub = sum(v * q for v, q in zip(volume, u, strict=True)) / sum(volume)
    k = [finite(r, "k_m2_s2") for r in cells]
    omega = [finite(r, "omega_1_s") for r in cells]
    nut = [finite(r, "nu_t_m2_s") for r in cells]
    if min(k) < 0 or min(omega) <= 0 or min(nut) < 0:
        raise ValueError("inadmissible SST field")
    net = [0.0] * len(cells)
    boundary = []
    patch_fluxes: dict[str, float] = {}
    walls = []
    for row in faces:
        owner, neighbour = int(row["owner"]), int(row["neighbour"])
        if owner not in ids or (neighbour >= 0 and neighbour not in ids):
            raise ValueError("invalid face ownership")
        flux = finite(row, "mass_flux_kg_s")
        net[owner] += flux
        if neighbour >= 0:
            net[neighbour] -= flux
        else:
            boundary.append(flux)
            patch = row["patch"]
            patch_fluxes[patch] = patch_fluxes.get(patch, 0.0) + flux
            if row["patch"] in ("bottom", "top"):
                walls.append(row)
    if len(walls) != 2 * length * MESHES[ny] or not boundary:
        raise ValueError("missing wall/boundary evidence")
    throughflow = sum(abs(q) for q in boundary)
    if throughflow <= 0 or ub <= 0:
        raise ValueError("missing positive bulk flow")
    area = sum(finite(r, "area_m2") for r in walls)
    drag = sum(finite(r, "wall_shear_x_Pa") * finite(r, "area_m2") for r in walls)
    if area <= 0 or drag <= 0:
        raise ValueError("missing positive wall drag")
    tau = drag / area
    ut = math.sqrt(tau / RHO)
    # This is a developed-flow identity diagnostic, not a closed momentum
    # balance for an open channel with possible axial boundary contributions.
    forcing = RHO * FORCE * sum(volume)
    result = {
        "bulk_velocity_m_s": ub,
        "re_bulk_full_height": 2 * H * ub / NU,
        "re_tau_from_one_sided_wall_shear": ut * H / NU,
        "cf_from_one_sided_wall_shear": 2 * tau / (RHO * ub**2),
        "wall_drag_N": drag,
        "body_force_N": forcing,
        "developed_force_drag_relative_difference": abs(drag - forcing) / forcing,
        "global_mass_imbalance": abs(sum(boundary)) / throughflow,
        "boundary_mass_flux_by_patch_kg_s": patch_fluxes,
        "max_cell_net_mass_flux_kg_s": max(map(abs, net)),
        "first_cell_y_plus_target": RE_TAU / ny,
        "max_wall_y_plus_estimate": max(
            finite(r, "wall_y_plus_estimate") for r in walls
        ),
        "min_k": min(k),
        "min_omega": min(omega),
        "max_nu_t_over_nu": max(nut) / NU,
        "wall_shear_is_first_order_diagnostic": True,
    }
    # Preserve each half separately: averaging can hide asymmetric solutions.
    with (directory / "channel_profiles.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "x_over_h",
                "side",
                "y_plus_target",
                "u_plus_target",
                "k_plus_target",
                "nu_t_over_nu",
            ]
        )
        for row in sorted(cells, key=lambda r: (float(r["x_m"]), float(r["y_m"]))):
            y = finite(row, "y_m")
            writer.writerow(
                [
                    finite(row, "x_m") / H,
                    "bottom" if y <= H else "top",
                    min(y, 2 * H - y) * U_TAU / NU,
                    finite(row, "u_x_m_s") / U_TAU,
                    finite(row, "k_m2_s2") / U_TAU**2,
                    finite(row, "nu_t_m2_s") / NU,
                ]
            )
    return result


def convergence_evidence(directory: Path) -> dict:
    """Expose native stopping reason and accepted-state residual, even on failure."""
    execution = json.loads((directory / "execution.json").read_text())
    convergence = json.loads((directory / "convergence.json").read_text())
    history = convergence["history"]
    if not history:
        raise ValueError("empty native convergence history")
    if execution["iterations"] != convergence["iterations"]:
        raise ValueError("inconsistent native iteration count")
    if execution["converged"] != convergence["converged"]:
        raise ValueError("inconsistent native convergence status")
    final = history[-1]
    fields = (
        "iteration",
        "momentum_equation_residual",
        "momentum_equation_residual_rhs_relative",
        "momentum_equation_residual_relative",
        "momentum_equation_residual_internal",
        "momentum_equation_residual_boundary",
        "momentum_residual_cell",
        "momentum_residual_patch",
        "momentum_conservation_residual",
        "momentum_conservation_normalized",
        "continuity_normalized",
        "velocity_change_inf",
        "pressure_residual",
        "global_nonlinear_v8",
    )
    return {
        "converged": execution["converged"],
        "iterations": execution["iterations"],
        "reason": execution["convergence_reason"],
        "final": {key: final[key] for key in fields if key in final},
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", required=True, type=Path)
    parser.add_argument("--ny", required=True, type=int, choices=MESHES)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--algorithm", choices=("simple", "simplec"), default="simple")
    parser.add_argument(
        "--length",
        type=int,
        choices=LENGTHS,
        default=1,
        help="Axial length in full gap heights; preserves dx at fixed ny",
    )
    parser.add_argument(
        "--pressure-mode",
        choices=("standard", "v18-v19", "high-low"),
        default="standard",
    )
    args = parser.parse_args()
    if args.pressure_mode != "standard" and args.algorithm != "simple":
        parser.error("experimental pressure modes require SIMPLE")
    args.output.mkdir(parents=True, exist_ok=False)
    report = {
        "case": "TH-01-open-channel-precursor",
        "physical_qualification": "NOT_QUALIFIED",
        "forcing": "constant body force; nonperiodic axial ends",
        "ny": args.ny,
        "nx": args.length * MESHES[args.ny],
        "length_in_full_gap_heights": args.length,
        "pressure_mode": args.pressure_mode,
        "mkm_dns_comparison": {
            "status": "NOT_COMPARABLE",
            "reason": "OPEN_CHANNEL_LENGTH_INDEPENDENCE_NOT_ESTABLISHED",
            "metrics_computed": False,
        },
        "target_re_tau": RE_TAU,
        "algorithm": args.algorithm,
        "status": "FAILED",
    }
    case = args.output / "channel.cfdx.h5"
    run = args.output / "native"
    start = time.monotonic()
    try:
        write_case(
            case,
            args.ny,
            args.algorithm,
            length=args.length,
            pressure_mode=args.pressure_mode,
        )
        report["case_sha256"] = hashlib.sha256(case.read_bytes()).hexdigest()
        report["solver_sha256"] = hashlib.sha256(args.solver.read_bytes()).hexdigest()
        command = [
            str(args.solver.resolve()),
            "--mesh",
            str(case.resolve()),
            "--output-dir",
            str(run.resolve()),
            "--experimental-sst",
            "--benchmark-export",
            "--cell-hotspots",
            "--cell-hotspots-every",
            "20",
            "--iterations",
            str(ITERATIONS),
        ]
        report["command"] = command
        with (args.output / "solver.log").open("w") as log:
            completed = subprocess.run(
                command,
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=1200,
                check=False,
            )
        report["exit_code"] = completed.returncode
        if (run / "execution.json").is_file() and (run / "convergence.json").is_file():
            report["native_convergence"] = convergence_evidence(run)
        if (run / "benchmark_observables/cell_fields.csv").is_file():
            report["diagnostics"] = diagnostics(run, args.ny, length=args.length)
        if completed.returncode != 0:
            reason = report.get("native_convergence", {}).get("reason", "unknown")
            raise ValueError(f"native solver returned nonzero: {reason}")
        execution = json.loads((run / "execution.json").read_text())
        if execution.get("converged") is not True:
            raise ValueError("native solver did not converge")
        d = report["diagnostics"]
        if d["global_mass_imbalance"] > 1e-4 or d["max_nu_t_over_nu"] <= 0:
            raise ValueError("mass or positive turbulence diagnostic failed")
        report["status"] = "EXECUTED_DIAGNOSTIC"
    except (OSError, ValueError, KeyError, subprocess.TimeoutExpired) as exc:
        report["error"] = str(exc)
    finally:
        report["elapsed_seconds"] = time.monotonic() - start
        (args.output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
        print(json.dumps(report, indent=2))
        if report["status"] == "FAILED" and (args.output / "solver.log").is_file():
            with (args.output / "solver.log").open() as stream:
                print("".join(deque(stream, maxlen=15)))
    return 0 if report["status"] == "EXECUTED_DIAGNOSTIC" else 1


if __name__ == "__main__":
    raise SystemExit(main())
