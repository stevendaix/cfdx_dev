"""Strict BFS U-p-k-omega proof gate; no physical Driver-Seegmiller PASS by default.

Three levels remain separate:
  1. execution (process and consistent execution.json)
  2. nonlinear (last returned-state V8 evidence and the *resolved* solver plan)
  3. physical comparison (never inferred from this debug grid)

Do not use the case's requested Schur as evidence for its actual execution.

Evidence is accepted only in the exact shapes emitted by the producers
(``execution_summary.h``, ``convergence_history.h``, the HDF5 case writers):
unknown/missing fields, coerced types, inconsistent cross-references and
non-regular or unbounded files are defects, never silently repaired.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import stat
from numbers import Integral
from pathlib import Path

# Bounded reads: a hostile or accidental huge file must stay out of memory.
# Convergence history carries one ~2 KiB record per outer iteration, so its
# bound is far above the small execution summary.
_MAX_EXECUTION_BYTES = 1024 * 1024
_MAX_CONVERGENCE_BYTES = 128 * 1024 * 1024
_MAX_CASE_BYTES = 2 * 1024**3
_MAX_SETUP_BYTES = 16 * 1024 * 1024
_MAX_ITERATIONS = 10_000_000
_MAX_CELLS = 1_000_000_000

_ALGORITHMS = ("simple", "simplec", "coupled")
_SCHUR_MODELS = ("pcd", "block_local", "lsc", "bfbt", "simple", "simplec")
_PRECONDITIONERS = ("auto", "pcd", "coupled_block_schur", "mgr", "braess_sarazin")
_CONVECTION_KEYS = (
    "numerics.convection.second_order_upwind",
    "numerics.convection.tvd.vanleer",
    "numerics.convection.tvd.vanalbada",
    "numerics.convection.tvd.mc",
    "numerics.convection.tvd.superbee",
)
_HASH16 = re.compile(r"[0-9a-f]{16}\Z")
_SHA256 = re.compile(r"[0-9a-f]{64}\Z")
_COUNT_TEXT = re.compile(r"(?:0|[1-9][0-9]*)\Z")

_EXECUTION_KEYS = frozenset(
    {
        "format",
        "schema_version",
        "process_exit_code",
        "converged",
        "iterations",
        "convergence_status",
        "convergence_reason",
        "elapsed_wall_seconds",
        "artifacts",
    }
)
_CONVERGENCE_KEYS = frozenset(
    {
        "format",
        "schema_version",
        "converged",
        "iterations",
        "reference_momentum_residual",
        "convergence_status",
        "convergence_reason",
        "linear_plan",
        "history",
    }
)
_PLAN_KEYS = frozenset(
    {"schur_resolved", "requested_schur", "resolved_schur", "pressure", "coupled"}
)
_RESOLVED_PLAN_KEYS = frozenset(
    {
        "resolved",
        "krylov",
        "preconditioner",
        "null_space",
        "automatic_krylov",
        "automatic_preconditioner",
        "reason",
    }
)
_V8_KEYS = frozenset(
    {
        "evaluated",
        "algorithm",
        "schur",
        "momentum_global_relative",
        "momentum_max_active_component_relative",
        "momentum_component_relative",
        "continuity",
        "k",
        "omega",
        "eddy_viscosity_closure",
        "merit",
        "sst",
        "sst_transport_committed",
        "bounded",
        "all_finite",
        "converged",
    }
)
_V8_NUMBER_KEYS = (
    "momentum_global_relative",
    "momentum_max_active_component_relative",
    "continuity",
    "k",
    "omega",
    "eddy_viscosity_closure",
    "merit",
)
_ENTRY_NUMBER_FIELDS = (
    "high_order_fraction",
    "momentum_residual",
    "pressure_residual",
    "continuity_l1",
    "continuity_linf",
    "continuity_normalized",
    "momentum_equation_residual",
    "momentum_rhs_scale",
    "momentum_equation_residual_reference",
    "momentum_equation_residual_rhs_relative",
    "momentum_equation_residual_rhs_active_component_max",
    "momentum_equation_residual_relative",
    "velocity_change_inf",
    "pressure_change_inf",
    "effective_alpha_u",
    "effective_alpha_p",
    "nonlinear_convergence_metric",
    "linear_tolerance_used",
    "corrected_flux_continuity_linf",
    "reconstructed_velocity_continuity_linf",
    "flux_velocity_mismatch_linf",
    "flux_velocity_mismatch_boundary_linf",
    "flux_velocity_mismatch_normalized",
    "rhie_chow_identity_linf",
    "momentum_equation_residual_internal",
    "momentum_equation_residual_boundary",
    "pressure_gradient_linf",
    "pressure_gradient_l2",
    "momentum_residual_no_pressure",
    "momentum_pressure_contribution",
    "mass_boundary_flux",
    "mass_global_cell_balance",
    "mass_local_l1",
    "mass_local_linf",
    "mass_local_l2",
    "mass_normalized_imbalance",
)
_ENTRY_ARRAY3_FIELDS = (
    "momentum_rhs_scale_components",
    "momentum_equation_residual_rhs_relative_components",
    "simplec_signed_offdiag_sum_linf",
    "simplec_abs_offdiag_sum_linf",
    "simplec_denominator_signed_linf",
    "simplec_denominator_abs_linf",
    "simplec_denominator_gap_linf",
    "momentum_equation_residual_components",
    "momentum_conservation_residual",
    "momentum_conservation_normalized",
)
_ENTRY_INT_FIELDS = (
    "momentum_linear_iterations",
    "pressure_linear_iterations",
    "pressure_correctors_used",
    "momentum_residual_cell",
    "mass_worst_cell",
    "mass_nonfinite_faces",
    "boundedness_nonfinite_velocity",
)
_ENTRY_KEYS = frozenset(
    {
        "iteration",
        "global_nonlinear_v8",
        "full_order_eligible",
        "momentum_residual_patch",
        "simplec_denominator_worst_cell",
        "momentum_conservation_worst_cell",
        *_ENTRY_NUMBER_FIELDS,
        *_ENTRY_ARRAY3_FIELDS,
        *_ENTRY_INT_FIELDS,
    }
)


def _reject_constant(value: str):
    raise ValueError(f"non-finite JSON token: {value}")


def _strict_object(items):
    result = {}
    for key, value in items:
        if key in result:
            raise ValueError(f"duplicate JSON field {key!r}")
        result[key] = value
    return result


def _finite_float(token: str) -> float:
    value = float(token)
    if not math.isfinite(value):  # e.g. 1e999 overflows to inf
        raise ValueError(f"non-finite JSON number: {token}")
    return value


def _bounded_int(token: str) -> int:
    if len(token.lstrip("-")) > 15:
        raise ValueError("JSON integer out of audit bound")
    return int(token)


def _parse_json(payload: bytes) -> dict:
    try:
        text = payload.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("evidence is not strict UTF-8") from exc
    # Producer documents nest a handful of levels; reject pathological
    # nesting deterministically instead of relying on the parser stack.
    depth = 0
    in_string = False
    escaped = False
    for ch in text:
        if in_string:
            if escaped:
                escaped = False
            elif ch == "\\":
                escaped = True
            elif ch == '"':
                in_string = False
        elif ch == '"':
            in_string = True
        elif ch in "[{":
            depth += 1
            if depth > 64:
                raise ValueError("evidence JSON nesting too deep")
        elif ch in "]}":
            depth -= 1
    try:
        doc = json.loads(
            text,
            parse_constant=_reject_constant,
            parse_float=_finite_float,
            parse_int=_bounded_int,
            object_pairs_hook=_strict_object,
        )
    except RecursionError as exc:
        raise ValueError("evidence JSON nesting too deep") from exc
    if not isinstance(doc, dict):
        raise ValueError("expected JSON object")  # noqa: TRY004
    return doc


def _open_regular(path: Path, label: str, cap: int) -> int:
    """Open a bounded regular file exactly once; never symlink/FIFO/device."""
    try:
        before = path.lstat()
    except OSError as exc:
        raise OSError(f"cannot inspect {label}: {path}") from exc
    if stat.S_ISLNK(before.st_mode) or not stat.S_ISREG(before.st_mode):
        raise ValueError(f"{label} must be a regular file, not a symlink: {path}")
    if before.st_size > cap:
        raise ValueError(f"{label} exceeds the {cap}-byte audit bound: {path}")
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise OSError(f"cannot open {label}: {path}") from exc
    opened = os.fstat(fd)
    if (opened.st_dev, opened.st_ino) != (before.st_dev, before.st_ino) or not (
        stat.S_ISREG(opened.st_mode)
    ):
        os.close(fd)
        raise ValueError(f"{label} changed while opening it: {path}")
    return fd


def _read_regular(path: Path, label: str, cap: int) -> bytes:
    fd = _open_regular(path, label, cap)
    try:
        chunks = []
        remaining = cap + 1
        while remaining > 0:
            block = os.read(fd, min(1024 * 1024, remaining))
            if not block:
                break
            chunks.append(block)
            remaining -= len(block)
    finally:
        os.close(fd)
    payload = b"".join(chunks)
    if len(payload) > cap:
        raise ValueError(f"{label} exceeds the {cap}-byte audit bound: {path}")
    return payload


def strict_load(path: Path) -> dict:
    return _parse_json(_read_regular(Path(path), "evidence", _MAX_CONVERGENCE_BYTES))


def _is_int(value, low: int, high: int) -> bool:
    return type(value) is int and low <= value <= high


def _is_number(value) -> bool:
    return type(value) in (float, int) and math.isfinite(value)


def _is_nonnegative_number(value) -> bool:
    return _is_number(value) and value >= 0.0


def _is_clean_string(value, max_chars: int) -> bool:
    return (
        type(value) is str
        and len(value) <= max_chars
        and all(
            not (ord(ch) < 0x20 and ch not in "\t\n\r")
            and not 0xD800 <= ord(ch) <= 0xDFFF
            for ch in value
        )
    )


def _exact_keys(obj, keys: frozenset) -> bool:
    return isinstance(obj, dict) and set(obj) == keys


def _plan_shape(plan) -> bool:
    if not isinstance(plan, dict) or type(plan.get("resolved")) is not bool:
        return False
    if not plan["resolved"]:
        return set(plan) == {"resolved"}
    return (
        _exact_keys(plan, _RESOLVED_PLAN_KEYS)
        and _is_clean_string(plan["krylov"], 64)
        and _is_clean_string(plan["preconditioner"], 64)
        and _is_clean_string(plan["null_space"], 64)
        and type(plan["automatic_krylov"]) is bool
        and type(plan["automatic_preconditioner"]) is bool
        and _is_clean_string(plan["reason"], 4096)
    )


def _v8_shape(v8) -> bool:
    if not _exact_keys(v8, _V8_KEYS):
        return False
    components = v8["momentum_component_relative"]
    return (
        type(v8["evaluated"]) is bool
        and _is_clean_string(v8["algorithm"], 64)
        and (v8["schur"] is None or _is_clean_string(v8["schur"], 64))
        and all(
            v8[key] is None or _is_nonnegative_number(v8[key])
            for key in _V8_NUMBER_KEYS
        )
        and isinstance(components, list)
        and len(components) == 3
        and all(x is None or _is_nonnegative_number(x) for x in components)
        and all(
            type(v8[key]) is bool
            for key in (
                "sst",
                "sst_transport_committed",
                "bounded",
                "all_finite",
                "converged",
            )
        )
    )


def _entry_shape(entry) -> bool:
    if not _exact_keys(entry, _ENTRY_KEYS):
        return False
    return (
        _is_int(entry["iteration"], 1, _MAX_ITERATIONS)
        and _v8_shape(entry["global_nonlinear_v8"])
        and type(entry["full_order_eligible"]) is bool
        and _is_clean_string(entry["momentum_residual_patch"], 256)
        and all(_is_number(entry[name]) for name in _ENTRY_NUMBER_FIELDS)
        and 0.0 <= entry["high_order_fraction"] <= 1.0
        and all(
            isinstance(entry[name], list)
            and len(entry[name]) == 3
            and all(_is_number(x) for x in entry[name])
            for name in _ENTRY_ARRAY3_FIELDS
        )
        and all(_is_int(entry[name], 0, _MAX_CELLS) for name in _ENTRY_INT_FIELDS)
        and all(
            isinstance(entry[name], list)
            and len(entry[name]) == 3
            and all(_is_int(x, 0, _MAX_CELLS) for x in entry[name])
            for name in (
                "simplec_denominator_worst_cell",
                "momentum_conservation_worst_cell",
            )
        )
    )


def _attr_text(value, max_chars: int) -> str | None:
    if isinstance(value, bytes):
        try:
            value = value.decode("utf-8")
        except UnicodeDecodeError:
            return None
    if type(value) is not str or len(value) > max_chars:
        return None
    return value


def _attr_count(value) -> int | None:
    if isinstance(value, bool):
        return None
    if isinstance(value, Integral):
        count = int(value)
    else:
        text = _attr_text(value, 20)
        if text is None or not _COUNT_TEXT.fullmatch(text):
            return None
        count = int(text)
    return count if 1 <= count <= _MAX_CELLS else None


def _case_defects(
    case_path: Path,
    case_sha256: str,
    algorithm: str,
    schur: str | None,
    preconditioner: str | None,
    proof: dict,
) -> list:
    """Verify case provenance; return defects, fill mesh identity if sound."""
    defects = []
    try:
        import h5py
    except ImportError as exc:
        return [f"case_provenance_invalid:{exc}"]
    try:
        fd = _open_regular(case_path, "case", _MAX_CASE_BYTES)
        try:
            digest = hashlib.sha256()
            while block := os.read(fd, 1024 * 1024):
                digest.update(block)
            if digest.hexdigest() != case_sha256:
                defects.append("case_sha256_mismatch")
            os.lseek(fd, 0, os.SEEK_SET)
            with os.fdopen(os.dup(fd), "rb") as stream, h5py.File(stream, "r") as h5:
                setup_text = _attr_text(h5.attrs["case_setup_json"], _MAX_SETUP_BYTES)
                if setup_text is None:
                    raise ValueError("case_setup_json attribute invalid")
                setup = _parse_json(setup_text.encode("utf-8"))
                numerics = setup.get("numerics")
                if not isinstance(numerics, dict):
                    raise ValueError("case setup numerics missing")  # noqa: TRY004
                selection = numerics.get("selection")
                entries = (
                    selection.get("entries") if isinstance(selection, dict) else None
                )
                if (
                    not isinstance(entries, list)
                    or not 1 <= len(entries) <= 256
                    or not all(
                        _exact_keys(entry, frozenset({"family", "configuration_key"}))
                        and _is_clean_string(entry["family"], 256)
                        and _is_clean_string(entry["configuration_key"], 256)
                        for entry in entries
                    )
                ):
                    raise ValueError("case numerical selection entries invalid")
                families = {x["family"]: x["configuration_key"] for x in entries}
                if len(families) != len(entries):
                    defects.append("duplicate_case_numerical_family")
                if (
                    families.get("pressure_velocity")
                    != f"pressure_velocity.{algorithm}"
                ):
                    defects.append("case_algorithm_mismatch")
                if algorithm == "coupled":
                    if families.get("schur") != f"schur.{schur}":
                        defects.append("case_schur_mismatch")
                    expected_pc = (
                        None
                        if preconditioner == "auto"
                        else f"preconditioner.{preconditioner}"
                    )
                    if families.get("preconditioner") != expected_pc:
                        defects.append("case_preconditioner_mismatch")
                elif "schur" in families or "preconditioner" in families:
                    defects.append("case_segregated_has_coupled_selection")
                if families.get("convection") not in _CONVECTION_KEYS:
                    defects.append("case_second_order_convection_not_selected")
                raw = numerics.get("raw_settings")
                if (
                    not isinstance(raw, dict)
                    or len(raw) > 1024
                    or not all(
                        _is_clean_string(key, 256) and _is_clean_string(value, 4096)
                        for key, value in raw.items()
                    )
                ):
                    raise ValueError("case raw_settings invalid")
                if raw.get("v8_global_nonlinear_residual") != "true":
                    defects.append("case_v8_certificate_not_requested")
                if raw.get("v7_post_sst_momentum_gate") != "true":
                    defects.append("case_post_sst_momentum_gate_not_requested")
                topology = _attr_text(h5.attrs["topology_hash"], 64)
                geometry = _attr_text(h5.attrs["geometry_hash"], 64)
                n_cells = _attr_count(h5.attrs["n_cells"])
                n_faces = _attr_count(h5.attrs["n_faces"])
                if (
                    topology is None
                    or not _HASH16.fullmatch(topology)
                    or geometry is None
                    or not _HASH16.fullmatch(geometry)
                    or n_cells is None
                    or n_faces is None
                ):
                    defects.append("case_mesh_identity_invalid")
                else:
                    proof["case_mesh_identity"] = {
                        "topology_hash": topology,
                        "geometry_hash": geometry,
                        "n_cells": n_cells,
                        "n_faces": n_faces,
                    }
        finally:
            os.close(fd)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        defects.append(f"case_provenance_invalid:{exc}")
    return defects


def validate_bfs_evidence(
    output_dir: Path,
    exit_code: int | None,
    *,
    algorithm: str,
    schur: str | None,
    preconditioner: str | None,
    case_sha256: str | None = None,
    case_path: Path | None = None,
) -> dict:
    """Check persisted evidence from this process; never synthesize a PASS.

    A converged debug case can pass the nonlinear *software gate* but cannot
    pass experimental validation. Experimental x_r, Cf and velocity/Reynolds
    stresses require independent samples and an actual reference grid.
    """
    checks = []
    defects = []
    proof = {
        "format": "CFDX-BFS-SCHUR-EVIDENCE/v1",
        "requested_algorithm": algorithm,
        "requested_schur": schur,
        "requested_preconditioner": preconditioner,
        "case_sha256": case_sha256,
        # Hash the exact bytes parsed below; never re-open merely to hash a
        # possibly different file after accepting an execution certificate.
        "returned_state_sha256": None,
        "execution_proven": False,
        "nonlinear_v8_proven": False,
        "physical_validation": "NOT_EVALUATED_NO_EXPERIMENTAL_COMPARISON",
        "measured_reattachment_x_over_h": None,
        "cf_comparison": "NOT_EVALUATED",
        "mean_velocity_comparison": "NOT_EVALUATED",
        "reynolds_stress_comparison": "NOT_EVALUATED",
    }
    if (
        algorithm not in _ALGORITHMS
        or (algorithm == "coupled" and schur not in _SCHUR_MODELS)
        or (algorithm == "coupled" and preconditioner not in _PRECONDITIONERS)
    ):
        defects.append("requested_selection_invalid")
    if (case_path is None) != (case_sha256 is None):
        defects.append("case_provenance_incomplete")
    elif case_path is not None:
        if not isinstance(case_sha256, str) or not _SHA256.fullmatch(case_sha256):
            defects.append("case_sha256_mismatch")
        else:
            case_defects = _case_defects(
                Path(case_path), case_sha256, algorithm, schur, preconditioner, proof
            )
            defects.extend(case_defects)
            if not case_defects:
                checks.append("case_sha256_mesh_and_numerics_verified")
    if exit_code is None:
        return {
            **proof,
            "checks": checks,
            "defects": defects + ["process_not_completed"],
        }
    if type(exit_code) is not int:
        return {**proof, "checks": checks, "defects": defects + ["exit_code_invalid"]}

    output_dir = Path(output_dir)
    try:
        execution_bytes = _read_regular(
            output_dir / "execution.json", "execution", _MAX_EXECUTION_BYTES
        )
        convergence_bytes = _read_regular(
            output_dir / "convergence.json", "convergence", _MAX_CONVERGENCE_BYTES
        )
        proof["returned_state_sha256"] = {
            "execution.json": hashlib.sha256(execution_bytes).hexdigest(),
            "convergence.json": hashlib.sha256(convergence_bytes).hexdigest(),
        }
        summary = _parse_json(execution_bytes)
        history = _parse_json(convergence_bytes)
        del execution_bytes, convergence_bytes
    except (OSError, ValueError) as exc:
        return {
            **proof,
            "checks": checks,
            "defects": defects + [f"evidence_file_invalid:{exc}"],
        }

    artifacts = summary.get("artifacts")
    execution_shape = (
        _exact_keys(summary, _EXECUTION_KEYS)
        and summary["format"] == "CFDX-EXECUTION"
        and _is_int(summary["schema_version"], 1, 1)
        and _is_int(summary["process_exit_code"], 0, 2)
        and type(summary["converged"]) is bool
        and _is_int(summary["iterations"], 0, _MAX_ITERATIONS)
        and _is_int(summary["convergence_status"], 0, 4)
        and _is_clean_string(summary["convergence_reason"], 16384)
        and (
            summary["elapsed_wall_seconds"] is None
            or _is_nonnegative_number(summary["elapsed_wall_seconds"])
        )
        and _exact_keys(artifacts, frozenset({"restart_dat", "convergence_json"}))
        and type(artifacts["restart_dat"]) is bool
        and type(artifacts["convergence_json"]) is bool
    )
    if not execution_shape:
        defects.append("execution_evidence_shape_invalid")
    if (
        not execution_shape
        or summary["process_exit_code"] != exit_code
        or exit_code != 0
        or artifacts["convergence_json"] is not True
    ):
        defects.append("execution_process_not_successful_or_mismatched")
    else:
        checks.append("execution_process_consistent")
        proof["execution_proven"] = True
    if summary.get("converged") is not True:
        defects.append("execution_solver_not_converged")

    history_shape = (
        _exact_keys(history, _CONVERGENCE_KEYS)
        and history["format"] == "CFDX-CONVERGENCE"
        and _is_int(history["schema_version"], 1, 1)
        and type(history["converged"]) is bool
        and _is_int(history["iterations"], 1, _MAX_ITERATIONS)
        and _is_nonnegative_number(history["reference_momentum_residual"])
        and _is_int(history["convergence_status"], 0, 4)
        and _is_clean_string(history["convergence_reason"], 16384)
        and isinstance(history["history"], list)
        and bool(history["history"])
        and all(_entry_shape(entry) for entry in history["history"])
        and all(
            earlier["iteration"] < later["iteration"]
            for earlier, later in zip(
                history["history"], history["history"][1:], strict=False
            )
        )
    )
    if not history_shape:
        defects.append("convergence_evidence_shape_invalid")
    if history.get("converged") is not True or not history_shape:
        defects.append("convergence_history_not_converged")
    else:
        checks.append("convergence_history_converged")
    if (
        execution_shape
        and history_shape
        and summary["iterations"] != history["iterations"]
    ):
        defects.append("execution_convergence_iterations_mismatch")

    entries = history.get("history")
    if (
        not isinstance(entries, list)
        or not entries
        or not isinstance(entries[-1], dict)
    ):
        defects.append("last_returned_state_missing")
        return {**proof, "checks": checks, "defects": defects}
    last = entries[-1]
    proof["last_recorded_iteration"] = last.get("iteration")
    if last.get("iteration") != history.get("iterations"):
        defects.append("last_state_not_final_iteration")
    if (
        last.get("full_order_eligible") is not True
        or not _is_number(last.get("high_order_fraction"))
        or last["high_order_fraction"] != 1
    ):
        defects.append("full_second_order_solution_not_evidenced")

    plan = history.get("linear_plan")
    if not _exact_keys(plan, _PLAN_KEYS):
        defects.append("actual_linear_plan_missing_or_invalid")
        plan = {}
    else:
        if (
            type(plan["schur_resolved"]) is not bool
            or plan["requested_schur"] not in _SCHUR_MODELS
            or (plan["resolved_schur"] is not None and not plan["schur_resolved"])
            or (plan["resolved_schur"] is None and plan["schur_resolved"])
            or (
                plan["resolved_schur"] is not None
                and plan["resolved_schur"] not in _SCHUR_MODELS
            )
            or not _plan_shape(plan["pressure"])
            or not _plan_shape(plan["coupled"])
        ):
            defects.append("actual_linear_plan_invalid")
    if algorithm == "coupled":
        coupled = plan.get("coupled")
        if not isinstance(coupled, dict) or coupled.get("resolved") is not True:
            defects.append("coupled_linear_plan_not_resolved")
            coupled = {}
        else:
            checks.append("coupled_linear_plan_resolved")
        proof["actual_krylov"] = coupled.get("krylov")
        proof["actual_preconditioner"] = coupled.get("preconditioner")
        proof["actual_schur"] = plan.get("resolved_schur")
        if (
            plan.get("schur_resolved") is not True
            or plan.get("requested_schur") != schur
            or plan.get("resolved_schur") != schur
        ):
            defects.append("requested_resolved_schur_mismatch")
        if coupled.get("krylov") not in ("gmres", "fgmres"):
            defects.append("coupled_krylov_missing_or_invalid")
        valid_pcs = ("pcd", "coupled_block_schur", "mgr", "braess_sarazin")
        if coupled.get("preconditioner") not in valid_pcs:
            defects.append("coupled_preconditioner_missing_or_invalid")
        elif preconditioner != "auto" and coupled["preconditioner"] != preconditioner:
            defects.append("requested_resolved_preconditioner_mismatch")
    else:
        if schur is not None or preconditioner is not None:
            defects.append("segregated_run_has_coupled_request")
        if (
            isinstance(plan.get("coupled"), dict)
            and plan["coupled"].get("resolved") is True
        ):
            defects.append("unexpected_coupled_plan_in_segregated_run")
        if (
            plan.get("schur_resolved") is not False
            or plan.get("resolved_schur") is not None
        ):
            defects.append("unexpected_resolved_schur_in_segregated_run")
        proof["actual_preconditioner"] = None
        proof["actual_schur"] = None

    v8 = last.get("global_nonlinear_v8")
    if not isinstance(v8, dict):
        defects.append("independent_v8_certificate_missing")
        v8 = {}
    proof["v8"] = v8
    if v8.get("evaluated") is not True:
        defects.append("independent_v8_not_evaluated")
    if v8.get("algorithm") != algorithm:
        defects.append("v8_algorithm_mismatch")
    if algorithm == "coupled" and v8.get("schur") != schur:
        defects.append("v8_schur_mismatch")
    if algorithm != "coupled" and v8.get("schur") is not None:
        defects.append("v8_segregated_schur_not_null")
    for required in (
        "sst",
        "sst_transport_committed",
        "bounded",
        "all_finite",
        "converged",
    ):
        if v8.get(required) is not True:
            defects.append(f"v8_{required}_not_true")
    for key in _V8_NUMBER_KEYS:
        if not _is_nonnegative_number(v8.get(key)):
            defects.append(f"v8_{key}_invalid")
    components = v8.get("momentum_component_relative")
    if (
        not isinstance(components, list)
        or len(components) != 3
        or not all(_is_nonnegative_number(x) for x in components)
    ):
        defects.append("v8_momentum_components_invalid")
    elif all(_is_nonnegative_number(v8.get(key)) for key in _V8_NUMBER_KEYS):
        # Producer identities (global_nonlinear_residual_v8.h): merit is the
        # exact max of the certificate values, and the momentum global /
        # max-active values cannot exceed the largest component.
        expected_merit = max(
            v8["momentum_global_relative"],
            v8["momentum_max_active_component_relative"],
            v8["continuity"],
            v8["k"],
            v8["omega"],
            v8["eddy_viscosity_closure"],
        )
        max_active = v8["momentum_max_active_component_relative"]
        if (
            v8["merit"] != expected_merit
            or v8["momentum_global_relative"] > max(components)
            or max_active > max(components)
            or (max_active != 0 and max_active not in components)
        ):
            defects.append("v8_certificate_inconsistent")
    if not _is_nonnegative_number(last.get("mass_normalized_imbalance")):
        defects.append("mass_balance_missing_or_invalid")
    proof["checks"] = checks
    proof["defects"] = defects
    proof["nonlinear_v8_proven"] = not defects
    return proof
