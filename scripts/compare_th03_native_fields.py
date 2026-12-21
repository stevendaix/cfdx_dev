"""Compare converged CFDX and OpenFOAM fields on the verified TH-03 mesh.

Diagnostic only: identical topology is necessary but not sufficient for
equivalence of the SST boundary treatment, discrete equations or tolerances.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import numpy as np

_FOAM_NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")


def read_foam_field(path: Path, count: int, components: int) -> np.ndarray:
    if components not in (1, 3) or count <= 0:
        raise ValueError(f"Invalid expected OpenFOAM field shape: {path}")
    text = path.read_text(encoding="utf-8")
    match = re.search(r"\binternalField\s+([^;]+);", text, re.DOTALL)
    if match is None:
        raise ValueError(f"Missing internalField: {path}")
    raw = match.group(1).strip()
    uniform = re.fullmatch(r"uniform\s+(.+)", raw, re.DOTALL)
    if uniform is not None:
        payload = uniform.group(1)
        rows = 1
    else:
        expected_kind = "scalar" if components == 1 else "vector"
        parsed = re.fullmatch(
            rf"nonuniform\s+List<{expected_kind}>\s+([0-9]+)\s*\((.*)\)",
            raw,
            re.DOTALL,
        )
        if parsed is None or int(parsed.group(1)) != count:
            raise ValueError(f"Invalid OpenFOAM field type or count: {path}")
        payload = parsed.group(2)
        rows = count

    tokens = re.findall(r"[()]|[^\s()]+", payload)
    stride = 1 if components == 1 else 5
    if len(tokens) != rows * stride:
        raise ValueError(f"Invalid OpenFOAM field shape: {path}")
    if components == 1:
        numbers = tokens
    else:
        if any(
            left != "(" or right != ")"
            for left, right in zip(tokens[::5], tokens[4::5], strict=True)
        ):
            raise ValueError(f"Invalid OpenFOAM vector grouping: {path}")
        numbers = [token for i, token in enumerate(tokens) if i % 5 in (1, 2, 3)]
    if not all(_FOAM_NUMBER.fullmatch(token) for token in numbers):
        raise ValueError(f"Invalid OpenFOAM field values: {path}")
    values = np.asarray(numbers, dtype=float).reshape(rows, components)
    if not np.isfinite(values).all():
        raise ValueError(f"Invalid OpenFOAM field values: {path}")
    return np.repeat(values, count, axis=0) if uniform is not None else values


def field_error(candidate: np.ndarray, reference: np.ndarray) -> dict:
    if candidate.shape != reference.shape or not np.isfinite(candidate).all():
        raise ValueError("Invalid aligned candidate field")
    difference = candidate - reference
    norm = float(np.linalg.norm(reference))
    return {
        "relative_l2": float(np.linalg.norm(difference) / norm) if norm > 0 else None,
        "max_absolute": float(np.max(np.abs(difference))),
    }


def paired_velocity_profiles(
    xy_m: np.ndarray,
    reference_u: np.ndarray,
    candidate_u: np.ndarray,
    *,
    step_height: float = 0.0127,
    u_ref: float = 44.2,
    stations: tuple[float, ...] = (1.0, 4.0, 6.0, 10.0),
    y_over_h: np.ndarray | None = None,
) -> dict:
    """Compare on common interior samples; do not extrapolate to the walls."""
    from scipy.interpolate import LinearNDInterpolator
    from scipy.spatial import Delaunay, QhullError

    if not (
        np.isfinite(step_height)
        and step_height > 0
        and np.isfinite(u_ref)
        and u_ref > 0
    ):
        raise ValueError("Invalid BFS reference units")
    xy = np.asarray(xy_m, dtype=float) / step_height
    reference = np.asarray(reference_u, dtype=float)
    candidate = np.asarray(candidate_u, dtype=float)
    if (
        xy.ndim != 2
        or xy.shape[1] != 2
        or reference.shape != (len(xy), 3)
        or candidate.shape != reference.shape
        or not np.isfinite(xy).all()
        or not np.isfinite(reference).all()
        or not np.isfinite(candidate).all()
    ):
        raise ValueError("Invalid paired velocity profile inputs")
    y = np.linspace(0.0, 9.0, 181) if y_over_h is None else np.asarray(y_over_h)
    if (
        y.ndim != 1
        or len(y) < 2
        or not np.isfinite(y).all()
        or np.any(np.diff(y) <= 0)
        or y[0] < 0
        or y[-1] > 9
    ):
        raise ValueError("Invalid wall-normal sampling coordinates")
    # Restrict to the downstream rectangular domain to avoid interpolation
    # across the step's non-convex geometry. Both fields share one triangulation.
    downstream = xy[:, 0] > 0
    points = xy[downstream]
    if len(points) < 3 or len(np.unique(points, axis=0)) != len(points):
        raise ValueError("Insufficient or duplicate downstream cell centres")
    try:
        triangulation = Delaunay(points)
        values = np.column_stack((reference[downstream], candidate[downstream]))
        interpolate = LinearNDInterpolator(triangulation, values / u_ref)
    except QhullError as exc:
        raise ValueError("Invalid downstream interpolation geometry") from exc
    profiles = {}
    for station in stations:
        if not np.isfinite(station) or not 0 < station < 50:
            raise ValueError("Invalid downstream profile station")
        query = np.column_stack((np.full(len(y), station), y))
        sampled = interpolate(query)
        valid = np.isfinite(sampled).all(axis=1)
        if np.count_nonzero(valid) < 2:
            raise ValueError(f"Insufficient common interior samples at x/H={station:g}")
        ref, cand = sampled[valid, :3], sampled[valid, 3:]
        profiles[f"x_over_h_{station:g}"] = {
            "requested_samples": len(y),
            "common_interior_samples": int(np.count_nonzero(valid)),
            "excluded_y_over_h": y[~valid].tolist(),
            "component_errors": {
                name: field_error(cand[:, i], ref[:, i])
                for i, name in enumerate(("ux", "uy", "uz"))
            },
            "samples": [
                {
                    "y_over_h": float(yi),
                    "openfoam_u_over_uref": ri.tolist(),
                    "cfdx_u_over_uref": ci.tolist(),
                }
                for yi, ri, ci in zip(y[valid], ref, cand, strict=True)
            ],
        }
    return {
        "method": "common downstream cell-centre linear triangulation",
        "extrapolation": False,
        "physical_qualification": False,
        "profiles": profiles,
    }


def compare(out: Path) -> dict:
    summary = json.loads((out / "comparison.json").read_text())
    physical = json.loads((out / "physical-evidence.json").read_text())
    log = (out / "openfoam.log").read_text(errors="replace")
    report = {
        "schema": "CFDX-TH03-NATIVE-PAIRED-FIELDS/1",
        "openfoam_converged": summary["openfoam_exit_code"] == 0
        and bool(re.search(r"SIMPLE\s+solution\s+converged", log, re.IGNORECASE)),
        "cfdx_converged": summary["cfdx_exit_code"] == 0
        and physical.get("v8_nonlinear_certificate_passed") is True,
        "physical_qualification": False,
        "matched_discretization": False,
        "speedup": None,
        "fields": None,
    }
    if not (report["openfoam_converged"] and report["cfdx_converged"]):
        report["reason"] = (
            "At least one solver lacks a nonlinear convergence certificate"
        )
        return report
    geometry = json.loads((out / "geometry.json").read_text())
    if (
        geometry.get("geometry_provenance")
        != "NATIVE_OPENFOAM_POLYMESH_REIMPORTED_AND_HASH_MATCHED"
    ):
        raise ValueError("Missing native mesh identity certificate")
    times = sorted(
        (
            p
            for p in (out / "openfoam").iterdir()
            if p.is_dir() and re.fullmatch(r"\d+(?:\.\d+)?", p.name)
        ),
        key=lambda p: float(p.name),
    )
    if not times or float(times[-1].name) <= 0.0:
        raise ValueError("No advanced OpenFOAM solution")
    latest = times[-1]
    count = 20540
    data = np.genfromtxt(
        out / "cfdx/benchmark_observables/cell_fields.csv", delimiter=",", names=True
    )
    data = np.sort(data, order="cell_id")
    if len(data) != count or not np.array_equal(data["cell_id"], np.arange(count)):
        raise ValueError("Incomplete or duplicated CFDX cell mapping")
    reference = {
        "U": read_foam_field(latest / "U", count, 3),
        "p": 1.2 * read_foam_field(latest / "p", count, 1).ravel(),
        "k": read_foam_field(latest / "k", count, 1).ravel(),
        "omega": read_foam_field(latest / "omega", count, 1).ravel(),
    }
    candidate = {
        "U": np.column_stack([data[key] for key in ("u_x_m_s", "u_y_m_s", "u_z_m_s")]),
        "p": data["p_static_Pa"],
        "k": data["k_m2_s2"],
        "omega": data["omega_1_s"],
    }
    # Gauge-free pressure, in Pa. Static/modified pressure conventions must
    # still be matched before the diagnostic can become a physical gate.
    reference["p"] -= reference["p"].mean()
    candidate["p"] = candidate["p"] - candidate["p"].mean()
    report["fields"] = {
        field: field_error(candidate[field], reference[field]) for field in reference
    }
    report["velocity_profiles"] = paired_velocity_profiles(
        np.column_stack((data["x_m"], data["y_m"])),
        reference["U"],
        candidate["U"],
    )
    report["openfoam_time"] = latest.name
    report["reason"] = (
        "Diagnostic only; SST wall operators and pressure convention not yet matched"
    )
    np.savetxt(
        out / "aligned_fields.csv",
        np.column_stack(
            (
                data["cell_id"],
                data["x_m"],
                data["y_m"],
                data["z_m"],
                reference["U"],
                candidate["U"],
                reference["p"],
                candidate["p"],
                reference["k"],
                candidate["k"],
                reference["omega"],
                candidate["omega"],
            )
        ),
        delimiter=",",
        header="cell_id,x,y,z,of_ux,of_uy,of_uz,cfdx_ux,cfdx_uy,cfdx_uz,of_p_meanfree_pa,cfdx_p_meanfree_pa,of_k,cfdx_k,of_omega,cfdx_omega",
        comments="",
    )
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    try:
        report = compare(args.out)
    except (ValueError, KeyError, OSError) as exc:
        report = {"physical_qualification": False, "fields": None, "reason": str(exc)}
    (args.out / "field-comparison.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0 if report.get("fields") else 2


if __name__ == "__main__":
    raise SystemExit(main())
