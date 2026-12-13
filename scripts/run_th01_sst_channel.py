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


def write_case(path: Path, ny: int) -> None:
    channel.NX, channel.NY = MESHES[ny], ny
    channel.DENSITY = RHO
    channel.DYNAMIC_VISCOSITY = RHO * NU
    channel.BODY_FORCE = (FORCE, 0.0, 0.0)
    channel.MAX_ITERATIONS = ITERATIONS
    channel._write_case(path)
    # Seed turbulence independently of DNS velocity data; no fitted profile.
    k, omega = 0.1, 10.0
    with h5py.File(path, "r+") as h5:
        setup = json.loads(h5.attrs["case_setup_json"])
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


def diagnostics(directory: Path, ny: int) -> dict:
    obs = directory / "benchmark_observables"
    cells = read_rows(obs / "cell_fields.csv")
    faces = read_rows(obs / "face_fluxes.csv")
    if len(cells) != MESHES[ny] * ny:
        raise ValueError("unexpected cell count")
    ids = {int(r["cell_id"]) for r in cells}
    if ids != set(range(len(cells))):
        raise ValueError("duplicate or missing cell IDs")
    volume = [finite(r, "volume_m3") for r in cells]
    if min(volume) <= 0 or not math.isclose(sum(volume), 1.0, rel_tol=1e-10):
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
            if row["patch"] in ("bottom", "top"):
                walls.append(row)
    if len(walls) != 2 * MESHES[ny] or not boundary:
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


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", required=True, type=Path)
    parser.add_argument("--ny", required=True, type=int, choices=MESHES)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    report = {
        "case": "TH-01-open-channel-precursor",
        "physical_qualification": "NOT_QUALIFIED",
        "forcing": "constant body force; nonperiodic axial ends",
        "ny": args.ny,
        "nx": MESHES[args.ny],
        "target_re_tau": RE_TAU,
        "status": "FAILED",
    }
    case = args.output / "channel.cfdx.h5"
    run = args.output / "native"
    start = time.monotonic()
    try:
        write_case(case, args.ny)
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
        if (run / "benchmark_observables/cell_fields.csv").is_file():
            report["diagnostics"] = diagnostics(run, args.ny)
        if completed.returncode != 0:
            raise ValueError("native solver returned nonzero")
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
    return 0 if report["status"] == "EXECUTED_DIAGNOSTIC" else 1


if __name__ == "__main__":
    raise SystemExit(main())
