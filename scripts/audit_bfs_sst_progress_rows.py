"""Audit signed row budgets for the first native SST stage, even when censored.

No result here is a physical-acceptance or convergence certificate. The optional
mesh lookup reports the vertex mean, not the CFDX finite-volume centroid.
"""

import argparse
import hashlib
import json
from decimal import Decimal, InvalidOperation, localcontext
from pathlib import Path

TERMS = ("convection", "diffusion", "production", "destruction", "cross")
PREFIX = "SST_PROGRESS_ROW_V81 "
BEGIN = "phase=SST_TRANSPORT_BEGIN"
END = "phase=SST_TRANSPORT_END"


def record(line):
    """Recognize plain CFDX output and the monotonic-seconds wrapper."""
    line = line.strip()
    first, sep, rest = line.partition(" ")
    if sep and first.replace(".", "", 1).isdigit():
        return rest
    return line


def fields(line):
    result = {}
    for token in line.split()[1:]:
        key, sep, value = token.partition("=")
        if sep:
            if key in result:
                raise ValueError(f"duplicate log field: {key}")
            result[key] = value
    return result


def numeric(row, key):
    try:
        value = Decimal(row[key])
    except (KeyError, InvalidOperation) as exc:
        raise ValueError(f"missing or invalid numeric field: {key}") from exc
    if not value.is_finite():
        raise ValueError(f"non-finite numeric field: {key}")
    return value


def nonnegative_int(row, key):
    value = numeric(row, key)
    if value < 0 or value != value.to_integral_value():
        raise ValueError(f"invalid nonnegative integral field: {key}")
    return int(value)


def audit(lines, *, allow_censored=False):
    started = False
    completed = False
    rows = {}
    stage_target = None
    worst = Decimal(0)
    for raw in lines:
        line = record(raw)
        if line.startswith("BFS_PHASE_V10 ") and BEGIN in line:
            if started:
                raise ValueError("first SST stage has no end before another begin")
            started = True
            stage_target = numeric(fields(line), "target")
            if stage_target <= 0:
                raise ValueError("non-positive SST target")
        elif line.startswith("BFS_PHASE_V10 ") and END in line and started:
            completed = True
            break
        elif started and line.startswith(PREFIX):
            item = fields(line)
            field = item.get("field")
            if field not in {"k", "omega"}:
                raise ValueError("unknown SST row field")
            if item.get("committed") != "0" or item.get("qualified") != "0":
                raise ValueError("not a private SST row witness")
            key = (
                nonnegative_int(item, "iteration"),
                nonnegative_int(item, "cell"),
                field,
            )
            if key in rows:
                raise ValueError(f"repeated SST row identity: {key}")
            with localcontext() as ctx:
                ctx.prec = 50
                terms = [numeric(item, name) for name in TERMS]
                raw_residual = numeric(item, "residual")
                total_magnitude = sum(map(abs, terms))
                difference = abs(sum(terms) - raw_residual)
                if total_magnitude == 0:
                    if difference:
                        raise ValueError(f"nonzero residual from zero terms: {key}")
                    relative = Decimal(0)
                else:
                    relative = difference / total_magnitude
                # Allow printed decimal rounding but not a missing or wrong-sign term.
                if relative > Decimal("1e-12"):
                    raise ValueError(f"signed row closure failed: {key}")
                if field == "k" and terms[-1] != 0:
                    raise ValueError(f"unexpected cross diffusion in the k row: {key}")
            local_relative = numeric(item, "local_relative")
            if local_relative < 0:
                raise ValueError(f"negative local defect: {key}")
            rows[key] = {
                "iteration": key[0],
                "cell": key[1],
                "field": field,
                "owner_constraint": nonnegative_int(item, "owner_constraint"),
                "limited": nonnegative_int(item, "limited"),
                "local_relative": str(local_relative),
                "signed_residual": str(raw_residual),
                "max_term_scaled_closure": str(relative),
            }
            worst = max(worst, relative)
    if not started or not rows:
        raise ValueError("missing first SST stage or signed rows")
    if not completed and not allow_censored:
        raise ValueError("censored SST stage requires explicit --allow-censored")
    return {
        "stage_complete": completed,
        "physical_qualified": False,
        "target": str(stage_target),
        "rows_audited": len(rows),
        "last_sampled_iteration": max(k[0] for k in rows),
        "worst_term_scaled_closure": str(worst),
        "rows": [rows[k] for k in sorted(rows)],
    }


def attach_vertex_means(report, mesh, expected_sha):
    import h5py
    import numpy as np

    digest = hashlib.sha256(mesh.read_bytes()).hexdigest()
    if digest != expected_sha:
        raise ValueError("HDF5 input SHA does not match the logged case")
    with h5py.File(mesh) as handle:
        points = handle["points"][...]
        faces = handle["face_vertices"][...]
        face_offsets = handle["face_offsets"][...]
        owners = handle["cell_faces"][...]
        cell_offsets = handle["cell_offsets"][...]
        means = {}
        for row in report["rows"]:
            cell = row["cell"]
            if cell + 1 >= len(cell_offsets):
                raise ValueError(f"cell outside the supplied mesh: {cell}")
            if cell not in means:
                cell_faces = owners[
                    int(cell_offsets[cell]) : int(cell_offsets[cell + 1])
                ]
                vertex_ids = np.unique(
                    np.concatenate(
                        [
                            faces[int(face_offsets[j]) : int(face_offsets[j + 1])]
                            for j in cell_faces
                        ]
                    )
                )
                if not vertex_ids.size or vertex_ids.max() >= len(points):
                    raise ValueError(f"invalid vertex IDs for cell {cell}")
                mean = points[vertex_ids].mean(axis=0)
                if not np.isfinite(mean).all():
                    raise ValueError(f"non-finite vertex coordinates: {cell}")
                means[cell] = mean.tolist()
            row["vertex_mean_m"] = means[cell]
    report["mesh_sha256"] = digest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path)
    parser.add_argument("--allow-censored", action="store_true")
    parser.add_argument("--mesh", type=Path)
    parser.add_argument("--mesh-sha256")
    args = parser.parse_args()
    if (args.mesh is None) != (args.mesh_sha256 is None):
        parser.error("--mesh and --mesh-sha256 must be supplied together")
    with args.log.open() as stream:
        report = audit(stream, allow_censored=args.allow_censored)
    if args.mesh is not None:
        attach_vertex_means(report, args.mesh, args.mesh_sha256)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
