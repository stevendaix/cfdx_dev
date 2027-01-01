"""Fail-closed synthesis of BFS 712/20,540 six-Schur campaigns.

Three distinct evidence levels: attempted execution; algebraic/physical
convergence; independent Driver-Seegmiller agreement. No timeout or partial
solve is promoted to a physical pass. The supplied input is the *campaign
report*, not a saved marketing verdict. FNV64 is used only for within-run
operator identity and is not cryptographically collision resistant.

Producer contracts: campaign JSON from ``scripts/run_bfs_six_schur_v37.py``
(exact V37 format, six cases/results, typed flags, execution/exit-code
pairs) and the PCD row-fit CSV from ``steady_incompressible_solver.h``
(exact 11-column header, canonical numbers). Anything else -- coerced
truthy strings, a fingerprint captured on another grid, contradictory
top-level summaries, unvalidated CSV fields -- fails closed instead of
being reinterpreted or credited.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import statistics
import tempfile
from pathlib import Path

from bfs_schur_fingerprint_v40 import (
    compare_six_fingerprints,
    valid_fingerprint_capture,
)
from generate_th03_bfs_case import SCHUR_MODELS

SCHEMA = "CFDX-V40-BFS-2GRID-SCHUR-QUALIFICATION/FAIL-CLOSED"
_CAMPAIGN_FORMAT = "CFDX-BFS-SIX-SCHUR-COMMON-INPUT/V37"
_PRECONDITIONER = "coupled_block_schur"
_SOURCE_KINDS = frozenset(
    {"GENERATED_UNIFORM_INLET_DEBUG_NOT_NASA", "EXTERNAL_REFERENCE_UNQUALIFIED"}
)
_SHA256 = re.compile(r"[0-9a-f]{64}")
_CSV_INT = re.compile(r"0|[1-9][0-9]*")
_CSV_FLOAT = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
_CSV_HEADER = [
    "cell",
    "sp_l2",
    "fp_l2",
    "kp_l2",
    "fp_best_multiplier",
    "kp_best_multiplier",
    "fp_scaled_shape_defect",
    "kp_scaled_shape_defect",
    "sp_nonzeros",
    "fp_nonzeros",
    "gauge_like",
]
_MISSING = object()


def _csv_int(row: dict, name: str) -> int:
    raw = row[name]
    if not isinstance(raw, str) or _CSV_INT.fullmatch(raw) is None:
        raise ValueError(f"V40 PCD audit invalid {name}")
    return int(raw)


def _csv_float(row: dict, name: str) -> float:
    raw = row[name]
    if not isinstance(raw, str) or _CSV_FLOAT.fullmatch(raw) is None:
        raise ValueError(f"V40 PCD audit invalid {name}")
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"V40 PCD audit invalid {name}")
    return value


def read_pcd_csv(path: Path, n_cells: int) -> dict:
    if type(n_cells) is not int or n_cells <= 0:
        raise ValueError("V40 PCD diagnostic cell count invalid")
    try:
        with Path(path).open(newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            header = reader.fieldnames
            rows = list(reader)
    except csv.Error as exc:
        raise ValueError(f"V40 PCD diagnostic unreadable: {exc}") from exc
    if header != _CSV_HEADER or len(rows) != n_cells:
        raise ValueError("V40 PCD diagnostic incomplete or missing rows")
    values = []
    ids = set()
    worst = None
    for row in rows:
        if None in row or any(value is None for value in row.values()):
            raise ValueError("V40 PCD audit row shape invalid")
        i = _csv_int(row, "cell")
        v = _csv_float(row, "fp_scaled_shape_defect")
        kp_defect = _csv_float(row, "kp_scaled_shape_defect")
        norms = [_csv_float(row, name) for name in ("sp_l2", "fp_l2", "kp_l2")]
        _csv_float(row, "fp_best_multiplier")
        _csv_float(row, "kp_best_multiplier")
        sp_nonzeros = _csv_int(row, "sp_nonzeros")
        fp_nonzeros = _csv_int(row, "fp_nonzeros")
        gauge_like = _csv_int(row, "gauge_like")
        if (
            i < 0
            or i >= n_cells
            or i in ids
            or not 0 <= v <= 1
            or not 0 <= kp_defect <= 1
            or any(norm <= 0 for norm in norms)
            or not 1 <= sp_nonzeros <= n_cells
            or not 1 <= fp_nonzeros <= n_cells
            or gauge_like not in (0, 1)
            # Producer: gauge_like means a single-entry surrogate row.
            or (gauge_like == 1 and sp_nonzeros != 1)
        ):
            raise ValueError("V40 PCD audit invalid cell/shape defect")
        ids.add(i)
        values.append(v)
        if worst is None or v > worst[1]:
            worst = (i, v)
    values.sort()
    return {
        "cells": len(rows),
        "median_shape_defect": statistics.median(values),
        "p90_shape_defect": values[int(0.9 * (len(values) - 1))],
        "worst_cell": worst[0],
        "worst_shape_defect": worst[1],
        "meaning": "scale-invariant Sp_diag-vs-Fp stencil fit, NOT exact Schur/physical error",
    }


def _validate_execution(result: dict) -> None:
    execution = result.get("execution")
    exit_code = result.get("exit_code", _MISSING)
    if execution == "EXIT_ZERO":
        valid = type(exit_code) is int and exit_code == 0
    elif execution == "FAILED":
        valid = type(exit_code) is int and exit_code != 0
    elif execution in ("TIMEOUT_INCOMPLETE", "FAILED_TO_START", "NOT_STARTED"):
        valid = exit_code is None
    else:
        valid = False
    if not valid:
        raise ValueError("V40 execution/exit-code pair inconsistent with producer")


def _validate_capture_summary(data: dict, results: list) -> bool:
    """Return the credited full-capture equality, rejecting contradictions."""
    requested = data.get("operator_capture_requested")
    identical = data.get("all_six_identical_original_operator", _MISSING)
    captured = data.get("all_six_original_operators_captured", _MISSING)
    if (
        type(requested) is not bool
        or identical is _MISSING
        or not (identical is None or type(identical) is bool)
    ):
        raise ValueError("V40 operator capture summary malformed")
    if not requested:
        if captured is not _MISSING or identical is not None:
            raise ValueError("V40 operator capture summary inconsistent")
        return False
    if type(captured) is not bool:
        raise ValueError("V40 operator capture summary malformed")
    if not captured:
        if identical is not False:
            raise ValueError("V40 operator capture summary inconsistent")
        return False
    hashes = []
    for result in results:
        capture = result.get("operator_capture")
        if (
            result.get("full_operator_captured") is not True
            or not isinstance(capture, dict)
            or set(capture) != {"A", "b", "x0"}
        ):
            raise ValueError("V40 claimed full capture is incomplete")
        row = {}
        for key in ("A", "b", "x0"):
            entry = capture[key]
            if (
                not isinstance(entry, dict)
                or not isinstance(entry.get("path"), str)
                or not entry["path"]
                or not isinstance(entry.get("sha256"), str)
                or _SHA256.fullmatch(entry["sha256"]) is None
            ):
                raise ValueError("V40 claimed full capture is incomplete")
            row[key] = entry["sha256"]
        hashes.append(row)
    equal = all(len({row[key] for row in hashes}) == 1 for key in ("A", "b", "x0"))
    if identical is not equal:
        raise ValueError("V40 operator capture summary inconsistent")
    return equal


def summarize_one(data: dict, n_cells: int, pc_csv: Path | None = None) -> dict:
    if type(n_cells) is not int or n_cells <= 0:
        raise ValueError("V40 malformed or wrong-size BFS campaign")
    if (
        not isinstance(data, dict)
        or data.get("format") != _CAMPAIGN_FORMAT
        or data.get("identical_physical_inputs") is not True
        or data.get("source_kind") not in _SOURCE_KINDS
    ):
        raise ValueError("V40 malformed or wrong-size BFS campaign")
    cases = data.get("cases")
    if not isinstance(cases, dict) or set(cases) != set(SCHUR_MODELS):
        raise ValueError("V40 campaign cases do not match the six Schur variants")
    n_faces = set()
    physical_hashes = set()
    for name, case in cases.items():
        if (
            not isinstance(case, dict)
            or case.get("schur") != name
            or case.get("preconditioner") != _PRECONDITIONER
            or type(case.get("n_cells")) is not int
            or case["n_cells"] != n_cells
            or type(case.get("n_faces")) is not int
            or case["n_faces"] <= 0
            or not isinstance(case.get("physical_sha256"), str)
            or _SHA256.fullmatch(case["physical_sha256"]) is None
        ):
            raise ValueError("V40 malformed or wrong-size BFS campaign")
        n_faces.add(case["n_faces"])
        physical_hashes.add(case["physical_sha256"])
    if (
        len(n_faces) != 1
        or len(physical_hashes) != 1
        or data.get("common_physical_sha256") not in physical_hashes
    ):
        raise ValueError("V40 physical input mismatch")
    results = data.get("results")
    if (
        not isinstance(results, list)
        or len(results) != 6
        or any(
            not isinstance(x, dict) or not isinstance(x.get("schur"), str)
            for x in results
        )
        or {x["schur"] for x in results} != set(SCHUR_MODELS)
    ):
        raise ValueError("V40 missing or duplicate Schur variant")
    same = compare_six_fingerprints(results, SCHUR_MODELS)
    table = []
    for r in results:
        if (
            r.get("requested_pc") != _PRECONDITIONER
            or r.get("physical_validation") != "NOT_QUALIFIED"
        ):
            raise ValueError("V40 result does not match the campaign policy")
        _validate_execution(r)
        physical = r.get("nonlinear_convergence_proven")
        if type(physical) is not bool or (
            physical and r.get("execution") != "EXIT_ZERO"
        ):
            raise ValueError("V40 invalid converged claim on incomplete/failed run")
        wall = r.get("wall_seconds")
        if type(wall) not in (int, float) or not math.isfinite(wall) or wall < 0:
            raise ValueError("V40 invalid wall time")
        blocker = r.get("first_blocker")
        if (
            not isinstance(blocker, dict)
            or not isinstance(blocker.get("first_blocker"), str)
            or not blocker["first_blocker"]
        ):
            raise ValueError("V40 invalid first-blocker record")
        if "operator_fingerprint_v40" not in r:
            raise ValueError("V40 fingerprint capture record missing")
        capture = r["operator_fingerprint_v40"]
        if capture is not None and (
            not valid_fingerprint_capture(capture) or capture["rows"] != 4 * n_cells
        ):
            raise ValueError("V40 fingerprint capture invalid or from another grid")
        table.append(
            {
                "schur": r["schur"],
                "execution": r.get("execution"),
                "first_blocker": blocker["first_blocker"],
                "elapsed_seconds": wall,
                "system_fingerprint_present": capture is not None,
                "outer_physical_converged": physical,
                "physical_validation": "NOT_QUALIFIED",
            }
        )
    all_converged = all(x["outer_physical_converged"] for x in table)
    if data.get("all_six_nonlinear_converged") is not all_converged:
        raise ValueError("V40 nonlinear summary inconsistent with results")
    fingerprint_requested = data.get("operator_fingerprint_v40_requested")
    if (
        type(fingerprint_requested) is not bool
        or (
            fingerprint_requested
            and data.get("operator_fingerprint_v40_comparison") != same
        )
        or (not fingerprint_requested and "operator_fingerprint_v40_comparison" in data)
    ):
        raise ValueError("V40 fingerprint summary inconsistent with results")
    result = {
        "cells": n_cells,
        "n_faces": next(iter(n_faces)),
        "identical_physical_hdf5": True,
        "all_six_same_frozen_A_b_x0_FNV64": same["all_six_same_A_b_x0_fingerprint"],
        "operator_proof_level": "FNV64 numerical equality, NON CRYPTOGRAPHIC",
        "full_matrix_capture_equal": _validate_capture_summary(data, results),
        "schur_results": table,
        "all_six_outer_converged": all_converged,
        "driver_seegmiller_validated": False,
        "source_kind": data.get("source_kind"),
    }
    if pc_csv is not None:
        result["pcd_schur_row_fit"] = read_pcd_csv(pc_csv, n_cells)
    return result


def compile_report(first: dict, second: dict, pc_first=None, pc_second=None) -> dict:
    small = summarize_one(first, 712, pc_first)
    large = summarize_one(second, 20540, pc_second)
    report = {
        "schema": SCHEMA,
        "grid_712": small,
        "grid_20540": large,
        "same_physical_input_across_different_grids": False,
        "grid_convergence_index_qualified": False,
        "global_U_p_k_omega_jacobian_qualified": False,
        "nasa_validation_qualified": False,
        "all_twelve_outer_converged": small["all_six_outer_converged"]
        and large["all_six_outer_converged"],
        "limits": [
            "reconstructed graded six-block mesh, not native OpenFOAM polyMesh",
            "no independent NASA fields, reattachment or GCI",
            "incomplete runs cannot certify either linear or nonlinear convergence",
        ],
    }
    json.dumps(report, allow_nan=False)
    return report


def _load_campaign(path: Path) -> dict:
    def no_duplicates(pairs):
        obj = {}
        for key, value in pairs:
            if key in obj:
                raise ValueError(f"duplicate JSON key in campaign: {key}")
            obj[key] = value
        return obj

    def no_constants(name):
        raise ValueError(f"non-finite JSON constant in campaign: {name}")

    return json.loads(
        Path(path).read_text(encoding="utf-8"),
        object_pairs_hook=no_duplicates,
        parse_constant=no_constants,
    )


def _check_output(inputs: list, output: Path) -> None:
    if output.is_symlink():
        raise ValueError("output must not be a symlink")
    resolved = output.resolve()
    for source in inputs:
        if source is None:
            continue
        if Path(source).resolve() == resolved:
            raise ValueError("output must not overwrite the campaign evidence")
        if (
            output.exists()
            and Path(source).exists()
            and os.path.samefile(source, output)
        ):
            raise ValueError("output must not overwrite the campaign evidence")


def _write_atomic(output: Path, payload: str) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=output.parent, prefix=output.name + ".", suffix=".partial"
    )
    try:
        os.fchmod(fd, 0o644)
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            stream.write(payload)
        os.replace(tmp_name, output)
    except BaseException:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--campaign-712", type=Path, required=True)
    p.add_argument("--campaign-20540", type=Path, required=True)
    p.add_argument("--csv-712", type=Path)
    p.add_argument("--csv-20540", type=Path)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args(argv)
    try:
        _check_output(
            [a.campaign_712, a.campaign_20540, a.csv_712, a.csv_20540], a.output
        )
        d1 = _load_campaign(a.campaign_712)
        d2 = _load_campaign(a.campaign_20540)
        report = compile_report(d1, d2, a.csv_712, a.csv_20540)
        _write_atomic(
            a.output,
            json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n",
        )
        ok = (
            report["all_twelve_outer_converged"] and report["nasa_validation_qualified"]
        )
        print(
            "V40_BFS_SIX_SCHUR_2GRIDS attempted=12 frozen_same_712={} frozen_same_20540={} "
            "all_outer_converged={} nasa_validated={} qualification={}".format(
                report["grid_712"]["all_six_same_frozen_A_b_x0_FNV64"],
                report["grid_20540"]["all_six_same_frozen_A_b_x0_FNV64"],
                report["all_twelve_outer_converged"],
                report["nasa_validation_qualified"],
                "PASS" if ok else "FAIL_OPEN_GATES",
            )
        )
        return 0 if ok else 2
    except (ValueError, KeyError, TypeError, OSError, json.JSONDecodeError) as exc:
        p.exit(3, f"V40 BFS qualification cannot be evaluated: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
