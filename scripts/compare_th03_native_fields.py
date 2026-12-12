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


def read_foam_field(path: Path, count: int, components: int) -> np.ndarray:
    text = path.read_text(encoding="utf-8")
    match = re.search(r"internalField\s+([^;]+);", text, re.DOTALL)
    if match is None:
        raise ValueError(f"Missing internalField: {path}")
    raw = match.group(1).strip()
    if raw.startswith("uniform "):
        values = np.fromstring(raw[8:].replace("(", "").replace(")", ""), sep=" ")
        if values.size != components or not np.isfinite(values).all():
            raise ValueError(f"Invalid uniform field: {path}")
        return np.tile(values, (count, 1))
    parsed = re.fullmatch(r"nonuniform\s+List<\w+>\s+(\d+)\s*\((.*)\)", raw, re.DOTALL)
    if parsed is None or int(parsed.group(1)) != count:
        raise ValueError(f"Invalid OpenFOAM field count: {path}")
    values = np.fromstring(parsed.group(2).replace("(", " ").replace(")", " "), sep=" ")
    if values.size != count * components or not np.isfinite(values).all():
        raise ValueError(f"Invalid OpenFOAM field values: {path}")
    return values.reshape(count, components)


def field_error(candidate: np.ndarray, reference: np.ndarray) -> dict:
    if candidate.shape != reference.shape or not np.isfinite(candidate).all():
        raise ValueError("Invalid aligned candidate field")
    difference = candidate - reference
    norm = float(np.linalg.norm(reference))
    return {
        "relative_l2": float(np.linalg.norm(difference) / norm) if norm > 0 else None,
        "max_absolute": float(np.max(np.abs(difference))),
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
