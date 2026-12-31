"""CFDX V82: compare real first private BFS20540 SST transactions (NOT Cf/Cp).

Producer contract, fail-closed: for outer iteration 1,
``steady_incompressible_solver.h`` emits one
``PRESSURE_HILO_PHYSICAL_FLUX`` per pressure corrector (sequential
correctors, ``accepted_iteration=0``), one ``INCOMPRESSIBLE_ITER`` and one
``BFS_PHASE_V10`` ``SST_TRANSPORT_BEGIN`` (budget=10, target=1e-8) /
``SST_TRANSPORT_END`` pair; the transport must be the first private one,
rejected and nonconverged.  ``sst_solver.h`` emits
``SST_TRANSPORT_DIAGNOSTIC`` only at inner iteration 1 and at the budget
(10), and -- only when the V82 search is enabled -- ``SST_IMPLICIT_V82``
rows following ``sst_implicit_spatial_rescue_v82.h``: merit is
max(k, omega), an accepted row is a strict reassembled descent with a
known selection/reason, a rejected row keeps the before state at alpha=0,
and the legacy Picard fallback is a private continuation, never a
descent.  Anything else -- junk, duplicate or reordered fields, coerced
numbers, cited markers, off-cadence rows, a qualification claim,
symlinked/aliased evidence or outputs -- fails closed instead of being
reinterpreted.  Records after the first SST_TRANSPORT_END are not read
(the runner stops there), except that a qualification claim anywhere in
the log still fails closed.
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import io
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_LINE_CHARS = 65536
_MAX_LINES = 1_000_000
_MAX_ITERATION = 10_000_000
_MAX_COUNT = 10**12
_BUDGET = 10
_TARGET = 1e-8
_MAX_PRESSURE_RELATIVE = 1e-11

# Canonical C++ stream numbers: no plus sign, no underscores, no leading
# zeros, exponent always signed with at least two digits.  inf/nan and
# Python coercions (``1_0``, ``.5``, ``1.``, ``4e-1``) never match.
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:e[+-][0-9]{2,})?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_MARKER = re.compile(r"[A-Z][A-Z0-9_]*")
_KEY = re.compile(r"[a-z][a-z0-9_]*")
_PATCH = re.compile(r"[A-Za-z0-9_.\-]*")

_CLAIM = re.compile(
    r"(?i)(?:qualified|qualified_bfs|physical_qualified|"
    r"physical_qualification|solver_qualified|solver_qualified_last|"
    r"bfs_qualified|bfs_physically_converged)[\"']?\s*[:=]\s*[\"']?"
    r"(?:true|yes|0*1(?:\.0+)?)\b"
)

_MARKERS = (
    "PRESSURE_HILO_PHYSICAL_FLUX",
    "INCOMPRESSIBLE_ITER",
    "BFS_PHASE_V10",
    "SST_TRANSPORT_DIAGNOSTIC",
    "SST_IMPLICIT_V82",
)
_MARKER_TOKEN = {
    marker: re.compile(rf"(?<![A-Za-z0-9_]){marker}(?![A-Za-z0-9_])")
    for marker in _MARKERS
}

_PRESSURE_FIELDS = (
    "iteration",
    "corrector",
    "exact_relative",
    "stored_fp64_relative",
    "alpha_p",
    "physical_pressure_low_max",
    "accepted_iteration",
)
_MOMENTUM_FIELDS = (
    "iter",
    "momentum_residual_rhs_relative",
    "momentum_residual_reference_relative",
    "momentum_residual_raw",
    "momentum_rhs_scale",
    "momentum_residual_reference",
    "momentum_active_component_residual_max",
    "momentum_rhs_scale_components",
    "momentum_rhs_relative_components",
    "continuity_normalized",
    "velocity_change_inf",
    "pressure_change_inf",
    "alpha_u",
    "alpha_p",
    "pressure_linear_iterations",
    "pressure_relative_residual",
    "momentum_linear_iterations",
    "flux_velocity_mismatch_linf",
    "worst_momentum_cell",
    "worst_momentum_patch",
    "high_order_fraction",
    "full_order_eligible",
)
_BEGIN_FIELDS = ("iteration", "phase", "budget", "target")
_END_FIELDS = (
    "iteration",
    "phase",
    "committed",
    "converged",
    "iterations",
    "k_residual",
    "omega_residual",
    "k_floor_events",
    "omega_floor_events",
)
_DIAGNOSTIC_FIELDS = (
    "iteration",
    "picard_damping",
    "linear_relaxation",
    "dk_inf",
    "domega_inf",
    "dk_relative_global",
    "domega_relative_global",
    "k_reference_scale",
    "omega_reference_scale",
    "k_raw",
    "omega_raw",
    "relative_criterion",
    "k_returned_nonlinear_raw",
    "omega_returned_nonlinear_raw",
    "k_returned_row_scaled",
    "omega_returned_row_scaled",
    "k_local_relative",
    "omega_local_relative",
    "compensated_gate",
    "k_local_compensated",
    "omega_local_compensated",
    "k_local_roundoff_gap",
    "omega_local_roundoff_gap",
    "k_local_worst_cell",
    "omega_local_worst_cell",
    "k_inner_converged",
    "k_linear_status",
    "omega_linear_status",
    "k_linear_relative_before_relaxation",
    "k_linear_relative_after_relaxation",
    "omega_linear_relative_before_relaxation",
    "omega_linear_relative_after_relaxation",
    "finite_events",
    "floor_k",
    "floor_omega",
)
_UPDATE_FIELDS = (
    "iteration",
    "selected",
    "accepted",
    "alpha",
    "evaluations",
    "spatial_skipped_at_floor",
    "legacy_picard_fallback",
    "k_before",
    "k_after",
    "omega_before",
    "omega_after",
    "old_merit",
    "new_merit",
    "reason",
    "fixed_rhie_chow",
    "outer_U_p_flux_qualified",
    "physical_qualified",
)
_LINEAR_STATUSES = frozenset(
    {"converged", "max_iter_reached", "diverged", "not_applicable", "unknown"}
)
_SELECTED = frozenset({"none", "picard_full", "fv_spatial_2x2", "picard_log"})
_SAMPLE_KEYS = (
    "k_returned_row_scaled",
    "omega_returned_row_scaled",
    "k_local_relative",
    "omega_local_relative",
)


def _fail(message):
    raise ValueError(message)


def _number(token, field):
    if not isinstance(token, str) or len(token) > 64:
        _fail(f"invalid numeric evidence: {field}")
    if _NUMBER.fullmatch(token) is None:
        _fail(f"invalid numeric evidence: {field}")
    value = float(token)
    mantissa = token.lstrip("-").split("e", 1)[0]
    if not math.isfinite(value) or (
        value == 0.0 and any(char in "123456789" for char in mantissa)
    ):
        _fail(f"invalid numeric evidence: {field}")
    return value


def _count(token, field, maximum=_MAX_COUNT, minimum=0):
    if (
        not isinstance(token, str)
        or len(token) > 19
        or _INTEGER.fullmatch(token) is None
    ):
        _fail(f"invalid integer evidence: {field}")
    value = int(token)
    if value < minimum or value > maximum:
        _fail(f"integer evidence out of bounds: {field}")
    return value


def _flag(token, field):
    if token not in ("0", "1"):
        _fail(f"invalid flag evidence: {field}")
    return token == "1"


def tokens(line):
    """Parse one strict ``MARKER key=value ...`` producer record."""
    if not isinstance(line, str) or not line or line != line.strip():
        _fail("malformed evidence record")
    parts = line.split(" ")
    if _MARKER.fullmatch(parts[0]) is None or len(parts) < 2:
        _fail("malformed evidence record")
    values = {}
    for token in parts[1:]:
        key, separator, value = token.partition("=")
        if separator != "=" or _KEY.fullmatch(key) is None or not value or "=" in value:
            _fail("malformed evidence record")
        if key in values:
            _fail("duplicate log field " + key)
        values[key] = value
    return values


def finite(row, key):
    """Canonical finite number from a parsed record; no coercions."""
    if key not in row:
        _fail("missing native field " + key)
    return _number(row[key], key)


def _fields(line, marker, names, *, empty_ok=()):
    parts = line.split(" ")
    if parts[0] != marker or len(parts) != len(names) + 1:
        _fail(f"malformed {marker} evidence")
    row = {}
    for token, name in zip(parts[1:], names, strict=True):
        key, separator, value = token.partition("=")
        if (
            separator != "="
            or key != name
            or "=" in value
            or (not value and name not in empty_ok)
        ):
            _fail(f"malformed {marker} evidence")
        row[name] = value
    return row


def _read_bounded(path):
    """Read a regular, non-symlink file with size/line caps; no FIFO block."""
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise ValueError(f"cannot open evidence log {path}: {exc}") from exc
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            _fail(f"evidence log is not a regular file: {path}")
        if info.st_size > _MAX_LOG_BYTES:
            _fail(f"evidence log too large: {path}")
        chunks = []
        total = 0
        while True:
            chunk = os.read(fd, 1024 * 1024)
            if not chunk:
                break
            total += len(chunk)
            if total > _MAX_LOG_BYTES:
                _fail(f"evidence log too large: {path}")
            chunks.append(chunk)
    finally:
        os.close(fd)
    try:
        text = b"".join(chunks).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"evidence log is not UTF-8: {path}") from exc
    lines = text.splitlines()
    if len(lines) > _MAX_LINES:
        _fail(f"evidence log has too many lines: {path}")
    if any(len(line) > _MAX_LINE_CHARS for line in lines):
        _fail(f"evidence log line too long: {path}")
    return lines


def _close(left, right):
    return abs(left - right) <= max(1e-14, 1e-9 * max(abs(left), abs(right)))


def _validate_pressure(row, corrector):
    if _count(row["iteration"], "iteration", _MAX_ITERATION, minimum=1) != 1:
        _fail("pressure flux is not from the first outer iteration")
    if _count(row["corrector"], "corrector", _MAX_ITERATION) != corrector:
        _fail("pressure correctors are not sequential from the first")
    if row["accepted_iteration"] != "0":
        _fail("physical flux row cannot claim an accepted iteration")
    for field in ("exact_relative", "stored_fp64_relative"):
        value = _number(row[field], field)
        if not 0 <= value <= _MAX_PRESSURE_RELATIVE:
            _fail("uncertified pressure/continuity on the same first corrector")
    if not 0 < _number(row["alpha_p"], "alpha_p") <= 1:
        _fail("pressure alpha_p out of range")
    if _number(row["physical_pressure_low_max"], "physical_pressure_low_max") < 0:
        _fail("negative physical_pressure_low_max")
    return _number(row["stored_fp64_relative"], "stored_fp64_relative")


def _tuple3(token, field, *, positive):
    if not (token.startswith("(") and token.endswith(")")):
        _fail(f"malformed {field} evidence")
    parts = token[1:-1].split(",")
    if len(parts) != 3:
        _fail(f"malformed {field} evidence")
    for part in parts:
        value = _number(part, field)
        if value < 0 or (positive and value == 0):
            _fail(f"{field} component out of range")


def _validate_momentum(row):
    if _count(row["iter"], "iter", _MAX_ITERATION, minimum=1) != 1:
        _fail("momentum residual is not from the first outer iteration")
    for field in (
        "momentum_residual_rhs_relative",
        "momentum_residual_reference_relative",
        "momentum_residual_raw",
        "momentum_residual_reference",
        "momentum_active_component_residual_max",
        "continuity_normalized",
        "velocity_change_inf",
        "pressure_change_inf",
        "pressure_relative_residual",
        "flux_velocity_mismatch_linf",
    ):
        if _number(row[field], field) < 0:
            _fail(f"negative momentum field {field}")
    if _number(row["momentum_rhs_scale"], "momentum_rhs_scale") <= 0:
        _fail("momentum_rhs_scale is not positive")
    _tuple3(
        row["momentum_rhs_scale_components"],
        "momentum_rhs_scale_components",
        positive=True,
    )
    _tuple3(
        row["momentum_rhs_relative_components"],
        "momentum_rhs_relative_components",
        positive=False,
    )
    for field in ("alpha_u", "alpha_p"):
        if not 0 < _number(row[field], field) <= 1:
            _fail(f"momentum {field} out of range")
    if not 0 <= _number(row["high_order_fraction"], "high_order_fraction") <= 1:
        _fail("high_order_fraction out of range")
    for field in (
        "pressure_linear_iterations",
        "momentum_linear_iterations",
        "worst_momentum_cell",
    ):
        _count(row[field], field)
    if _PATCH.fullmatch(row["worst_momentum_patch"]) is None:
        _fail("malformed worst_momentum_patch evidence")
    _flag(row["full_order_eligible"], "full_order_eligible")
    return _number(
        row["momentum_residual_rhs_relative"], "momentum_residual_rhs_relative"
    )


def _validate_diagnostic(row):
    iteration = _count(row["iteration"], "iteration", _MAX_ITERATION, minimum=1)
    for field in ("picard_damping", "linear_relaxation"):
        if not 0 < _number(row[field], field) <= 1:
            _fail(f"SST {field} out of range")
    for field in (
        "dk_inf",
        "domega_inf",
        "dk_relative_global",
        "domega_relative_global",
        "k_raw",
        "omega_raw",
        "k_returned_nonlinear_raw",
        "omega_returned_nonlinear_raw",
        "k_returned_row_scaled",
        "omega_returned_row_scaled",
        "k_local_relative",
        "omega_local_relative",
        "k_local_compensated",
        "omega_local_compensated",
        "k_local_roundoff_gap",
        "omega_local_roundoff_gap",
        "k_linear_relative_before_relaxation",
        "k_linear_relative_after_relaxation",
        "omega_linear_relative_before_relaxation",
        "omega_linear_relative_after_relaxation",
    ):
        if _number(row[field], field) < 0:
            _fail(f"negative SST diagnostic field {field}")
    for field in ("k_reference_scale", "omega_reference_scale"):
        if _number(row[field], field) <= 0:
            _fail(f"SST {field} is not positive")
    for field in ("relative_criterion", "compensated_gate", "k_inner_converged"):
        _flag(row[field], field)
    for field in ("k_linear_status", "omega_linear_status"):
        if row[field] not in _LINEAR_STATUSES:
            _fail(f"unknown SST linear status in {field}")
    for field in ("k_local_worst_cell", "omega_local_worst_cell"):
        _count(row[field], field, 10**9)
    for field in ("finite_events", "floor_k", "floor_omega"):
        _count(row[field], field)
    # The producer prints the same inner residual twice at equal precision.
    if _number(row["k_raw"], "k_raw") != _number(
        row["k_returned_nonlinear_raw"], "k_returned_nonlinear_raw"
    ) or _number(row["omega_raw"], "omega_raw") != _number(
        row["omega_returned_nonlinear_raw"], "omega_returned_nonlinear_raw"
    ):
        _fail("SST raw and returned residuals disagree")
    return iteration


def _validate_update(row):
    if (
        row["fixed_rhie_chow"] != "1"
        or row["outer_U_p_flux_qualified"] != "0"
        or row["physical_qualified"] != "0"
    ):
        _fail("false certification from an inner candidate")
    iteration = _count(row["iteration"], "iteration", _MAX_ITERATION, minimum=1)
    selected = row["selected"]
    if selected not in _SELECTED:
        _fail("unknown V82 selected candidate")
    accepted = _flag(row["accepted"], "accepted")
    fallback = _flag(row["legacy_picard_fallback"], "legacy_picard_fallback")
    skipped = _flag(row["spatial_skipped_at_floor"], "spatial_skipped_at_floor")
    # At most raw Picard + 3 spatial + 3 Picard-log evaluations; the
    # Picard-log sweep only runs when nothing was accepted.
    evaluations = _count(row["evaluations"], "evaluations", 7)
    alpha = _number(row["alpha"], "alpha")
    values = {
        field: _number(row[field], field)
        for field in (
            "k_before",
            "k_after",
            "omega_before",
            "omega_after",
            "old_merit",
            "new_merit",
        )
    }
    if any(value < 0 for value in values.values()):
        _fail("negative V82 merit evidence")
    if not _close(
        values["old_merit"], max(values["k_before"], values["omega_before"])
    ) or not _close(values["new_merit"], max(values["k_after"], values["omega_after"])):
        _fail("V82 merit is not max(k, omega)")
    if skipped and selected == "fv_spatial_2x2":
        _fail("spatial candidate selected while skipped at a floor")
    if accepted:
        if (
            selected == "none"
            or fallback
            or evaluations < 1
            or not 0 < alpha <= 1
            or (selected == "picard_full" and alpha != 1)
            or row["reason"] != "reassembled_global_max_descent"
            or not values["new_merit"] < values["old_merit"]
        ):
            _fail("incoherent V82 inner acceptance")
    else:
        expected_reason = (
            "legacy_picard_private_not_descent"
            if fallback
            else "no_reassembled_merit_descent"
        )
        if (
            selected != "none"
            or alpha != 0
            or row["reason"] != expected_reason
            or not _close(values["k_after"], values["k_before"])
            or not _close(values["omega_after"], values["omega_before"])
            or not _close(values["new_merit"], values["old_merit"])
        ):
            _fail("incoherent V82 inner rejection")
    return {
        "iteration": iteration,
        "selected": selected,
        "accepted": int(accepted),
        "legacy_picard_fallback": int(fallback),
        "evaluations": evaluations,
        "k_before": values["k_before"],
        "k_after": values["k_after"],
        "omega_before": values["omega_before"],
        "omega_after": values["omega_after"],
        "merit_before": values["old_merit"],
        "merit_after": values["new_merit"],
    }


def parse_private_cycle(path, *, implicit=False):
    lines = _read_bounded(path)
    if any(_CLAIM.search(line) for line in lines):
        _fail("log carries a qualification claim")
    pressure = []
    momentum = None
    begin = None
    diagnostics = []
    updates = []
    end = None
    for line in lines:
        marker = next((m for m in _MARKERS if line.startswith(m + " ")), None)
        if marker is None:
            if any(_MARKER_TOKEN[m].search(line) for m in _MARKERS):
                _fail("evidence marker cited outside a producer record")
            continue
        if marker == "PRESSURE_HILO_PHYSICAL_FLUX":
            if momentum is not None or begin is not None:
                _fail("pressure flux outside the first corrector sequence")
            row = _fields(line, marker, _PRESSURE_FIELDS)
            pressure.append(_validate_pressure(row, len(pressure)))
        elif marker == "INCOMPRESSIBLE_ITER":
            if momentum is not None or begin is not None or not pressure:
                _fail("missing, repeated or misplaced momentum residual")
            row = _fields(
                line, marker, _MOMENTUM_FIELDS, empty_ok=("worst_momentum_patch",)
            )
            momentum = _validate_momentum(row)
        elif marker == "BFS_PHASE_V10":
            parts = line.split(" ")
            phase = None
            if len(parts) >= 3 and parts[2].startswith("phase="):
                phase = parts[2].removeprefix("phase=")
            if phase == "SST_TRANSPORT_BEGIN":
                if begin is not None or momentum is None or diagnostics or updates:
                    _fail("missing, repeated or misplaced SST transport begin")
                begin = _fields(line, marker, _BEGIN_FIELDS)
            elif phase == "SST_TRANSPORT_END":
                if begin is None:
                    _fail("SST transport end without begin")
                end = _fields(line, marker, _END_FIELDS)
                break
            elif "SST_TRANSPORT" in line:
                _fail("malformed BFS_PHASE_V10 SST evidence")
            # Other BFS phases are not this diagnostic's evidence.
        elif marker == "SST_TRANSPORT_DIAGNOSTIC":
            if begin is None:
                _fail("SST diagnostic before transport begin")
            diagnostics.append(_fields(line, marker, _DIAGNOSTIC_FIELDS))
        else:  # SST_IMPLICIT_V82
            if begin is None:
                _fail("V82 update before transport begin")
            updates.append(_validate_update(_fields(line, marker, _UPDATE_FIELDS)))
    if not pressure:
        _fail("uncertified pressure/continuity on the same first corrector")
    if momentum is None:
        _fail("missing native momentum residual")
    if begin is None or end is None:
        _fail("missing native first complete SST transaction")
    if _count(begin["iteration"], "iteration", _MAX_ITERATION, minimum=1) != 1 or (
        _count(end["iteration"], "iteration", _MAX_ITERATION, minimum=1) != 1
    ):
        _fail("SST transport is not the first outer iteration")
    if _count(begin["budget"], "budget", _MAX_ITERATION, minimum=1) != _BUDGET or (
        _number(begin["target"], "target") != _TARGET
    ):
        _fail("BFS V82 comparison requires identical unrelaxed SST settings")
    if end["committed"] != "0" or end["converged"] != "0":
        _fail(
            "expected a rejected private SST transaction; do not conceal accepted results"
        )
    iterations = _count(end["iterations"], "iterations", _MAX_ITERATION, minimum=1)
    if iterations > _BUDGET:
        _fail("invalid SST iteration count")
    k_final = _number(end["k_residual"], "k_residual")
    omega_final = _number(end["omega_residual"], "omega_residual")
    if k_final < 0 or omega_final < 0:
        _fail("negative SST final residual")
    diag_iterations = [_validate_diagnostic(row) for row in diagnostics]
    expected_diag = [1, _BUDGET] if iterations == _BUDGET else [1]
    if diag_iterations != expected_diag:
        _fail("SST diagnostics are not the producer cadence for this transport")
    for end_field, diag_field in (
        ("k_floor_events", "floor_k"),
        ("omega_floor_events", "floor_omega"),
    ):
        end_count = _count(end[end_field], end_field)
        diag_counts = [_count(row[diag_field], diag_field) for row in diagnostics]
        if diag_counts != sorted(diag_counts) or diag_counts[-1] > end_count:
            _fail("SST floor events disagree between diagnostic and end")
        if iterations == _BUDGET and diag_counts[-1] != end_count:
            _fail("SST floor events disagree between diagnostic and end")
    if iterations == _BUDGET:
        for end_value, diag_field in (
            (k_final, "k_raw"),
            (omega_final, "omega_raw"),
        ):
            diag_value = _number(diagnostics[-1][diag_field], diag_field)
            if abs(end_value - diag_value) > max(1e-15, 2e-5 * abs(diag_value)):
                _fail("SST end residual disagrees with the last diagnostic")
    if implicit and not updates:
        _fail("no V82 coupled source trace")
    if not implicit and updates:
        _fail("baseline accidentally enabled V82")
    update_iterations = [update["iteration"] for update in updates]
    if update_iterations != sorted(set(update_iterations)) or (
        update_iterations and update_iterations[-1] > iterations
    ):
        _fail("V82 updates are duplicated, out of order or out of range")
    samples = {
        _count(row["iteration"], "iteration", _MAX_ITERATION, minimum=1): {
            key: _number(row[key], key) for key in _SAMPLE_KEYS
        }
        for row in diagnostics
    }
    return {
        "case": str(path),
        "pressure_fp64": pressure[0],
        "momentum_relative": momentum,
        "sst_iterations": iterations,
        "sst_committed": 0,
        "sst_converged": 0,
        "samples": samples,
        "updates": updates,
        "k_final_raw": k_final,
        "omega_final_raw": omega_final,
    }


def _validate_payload(data, *, implicit):
    """Refuse forged in-memory payloads handed straight to build_plots."""
    if not isinstance(data, dict):
        _fail("invalid V82 evidence payload")
    if data.get("sst_committed") != 0 or data.get("sst_converged") != 0:
        _fail("expected a rejected private SST transaction")
    iterations = data.get("sst_iterations")
    if (
        isinstance(iterations, bool)
        or not isinstance(iterations, int)
        or not 1 <= iterations <= _BUDGET
    ):
        _fail("invalid SST iteration count")
    for field in (
        "pressure_fp64",
        "momentum_relative",
        "k_final_raw",
        "omega_final_raw",
    ):
        value = data.get(field)
        if (
            isinstance(value, bool)
            or not isinstance(value, (int, float))
            or not math.isfinite(value)
            or value < 0
        ):
            _fail(f"invalid V82 evidence field {field}")
    if data["pressure_fp64"] > _MAX_PRESSURE_RELATIVE:
        _fail("uncertified pressure/continuity on the same first corrector")
    samples = data.get("samples")
    if not isinstance(samples, dict) or sorted(samples) != (
        [1, _BUDGET] if iterations == _BUDGET else [1]
    ):
        _fail("SST samples are not the producer cadence for this transport")
    for point in samples.values():
        if not isinstance(point, dict) or set(point) != set(_SAMPLE_KEYS):
            _fail("invalid SST sample")
        for value in point.values():
            if (
                isinstance(value, bool)
                or not isinstance(value, (int, float))
                or not math.isfinite(value)
                or value < 0
            ):
                _fail("invalid SST sample value")
    updates = data.get("updates")
    if not isinstance(updates, list) or bool(updates) != implicit:
        _fail("V82 updates do not match the compared runs")
    seen = []
    for update in updates:
        if not isinstance(update, dict):
            _fail("invalid V82 update")
        iteration = update.get("iteration")
        if (
            isinstance(iteration, bool)
            or not isinstance(iteration, int)
            or not 1 <= iteration <= iterations
        ):
            _fail("V82 update iteration out of range")
        seen.append(iteration)
        for field in (
            "k_before",
            "k_after",
            "omega_before",
            "omega_after",
            "merit_before",
            "merit_after",
        ):
            value = update.get(field)
            if (
                isinstance(value, bool)
                or not isinstance(value, (int, float))
                or not math.isfinite(value)
                or value < 0
            ):
                _fail(f"invalid V82 update field {field}")
    if seen != sorted(set(seen)):
        _fail("V82 updates are duplicated or out of order")


def _render(fig):
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=155)
    return buffer.getvalue()


def _write_outputs(directory, outputs, inputs):
    """Publish all outputs, or none; never overwrite an input via alias."""
    if directory.is_symlink():
        _fail("output directory is a symlink")
    if directory.exists() and not directory.is_dir():
        _fail("output directory is not a directory")
    input_inodes = set()
    for path in inputs:
        try:
            info = os.stat(path, follow_symlinks=False)
        except OSError:
            continue
        input_inodes.add((info.st_dev, info.st_ino))
    for name in outputs:
        target = directory / name
        if target.is_symlink():
            _fail(f"refusing to write through symlink {target}")
        if target.exists():
            info = os.stat(target, follow_symlinks=False)
            if not stat.S_ISREG(info.st_mode):
                _fail(f"output {target} is not a regular file")
            if (info.st_dev, info.st_ino) in input_inodes:
                _fail(f"output {target} aliases an input log")
    directory.mkdir(parents=True, exist_ok=True)
    if directory.is_symlink() or not directory.is_dir():
        _fail("output directory is not a directory")
    staged = {}
    backups = {}
    published = []
    try:
        for name, payload in outputs.items():
            fd, tmp = tempfile.mkstemp(dir=directory, prefix=name + ".", suffix=".tmp")
            staged[name] = tmp
            with os.fdopen(fd, "wb") as handle:
                handle.write(payload)
        for name in outputs:
            target = directory / name
            if target.exists():
                fd, backup = tempfile.mkstemp(
                    dir=directory, prefix=name + ".", suffix=".bak"
                )
                os.close(fd)
                os.replace(target, backup)
                backups[name] = backup
            os.replace(staged[name], target)
            del staged[name]
            published.append(name)
    except BaseException:
        for name in published:
            with contextlib.suppress(OSError):
                os.unlink(directory / name)
        for name, backup in backups.items():
            with contextlib.suppress(OSError):
                os.replace(backup, directory / name)
        raise
    finally:
        for tmp in list(staged.values()) + list(backups.values()):
            with contextlib.suppress(OSError):
                os.unlink(tmp)


def build_plots(base, implicit, directory):
    _validate_payload(base, implicit=False)
    _validate_payload(implicit, implicit=True)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    directory = Path(directory)
    outputs = {}
    for key, label, filename in [
        ("k_returned_row_scaled", "Rk FV row-scaled [m2/s2]", "01_k_reassembled.png"),
        (
            "omega_returned_row_scaled",
            "Romega FV row-scaled [1/s]",
            "02_omega_reassembled.png",
        ),
        ("k_local_relative", "Rk local relative [-]", "03_k_local.png"),
        ("omega_local_relative", "Romega local relative [-]", "04_omega_local.png"),
    ]:
        fig, ax = plt.subplots(figsize=(8, 4.5))
        for data, style, name in [
            (base, "o-", "V80 Picard"),
            (implicit, "s-", "V82 implicit + Picard filter"),
        ]:
            xs = sorted(data["samples"])
            ys = [data["samples"][x][key] for x in xs]
            ax.plot(xs, ys, style, label=name)
        ax.set_yscale("symlog", linthresh=1e-10)
        ax.set_xlabel("Sous-cycle SST prive")
        ax.set_ylabel(label)
        ax.set_title("BFS20540 - premiere tentative uniquement (NON CONVERGEE)")
        ax.legend()
        ax.grid(True, alpha=0.25)
        fig.tight_layout()
        outputs[filename] = _render(fig)
        plt.close(fig)
    ups = implicit["updates"]
    if ups:
        fig, ax = plt.subplots(figsize=(8, 4.5))
        ax.plot(
            [u["iteration"] for u in ups],
            [u["merit_before"] for u in ups],
            "o--",
            label="avant",
        )
        ax.plot(
            [u["iteration"] for u in ups],
            [u["merit_after"] for u in ups],
            "o-",
            label="apres",
        )
        ax.set_yscale("log")
        ax.set_xlabel("Sous-cycle SST prive")
        ax.set_ylabel("Max(k, omega) local, reassemble")
        ax.set_title("V82 : recherche non lineaire sur l operateur FV reel")
        ax.legend()
        ax.grid(True, alpha=0.3)
        fig.tight_layout()
        outputs["05_v82_merit_private.png"] = _render(fig)
        plt.close(fig)
    payload = {
        "baseline": base,
        "v82": implicit,
        "verdict": "unconverged_inner_and_outer; no qualifying Cf Cp U uv",
        "note": "V82 sample arrays may be sparse; do not interpolate unreported subcycles.",
    }
    outputs["evidence_v82.json"] = json.dumps(payload, indent=2).encode("utf-8")
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer)
    writer.writerow(
        [
            "source",
            "iteration",
            "k_row_scaled",
            "omega_row_scaled",
            "k_local",
            "omega_local",
        ]
    )
    for name, data in [("picard", base), ("v82", implicit)]:
        for i, point in sorted(data["samples"].items()):
            writer.writerow(
                [
                    name,
                    i,
                    point["k_returned_row_scaled"],
                    point["omega_returned_row_scaled"],
                    point["k_local_relative"],
                    point["omega_local_relative"],
                ]
            )
    outputs["reassembled_samples_v82.csv"] = buffer.getvalue().encode("utf-8")
    inputs = [
        data["case"] for data in (base, implicit) if isinstance(data.get("case"), str)
    ]
    _write_outputs(directory, outputs, inputs)
    return payload


def main(argv=None):
    ap = argparse.ArgumentParser(allow_abbrev=False)
    ap.add_argument("--picard", type=Path, required=True)
    ap.add_argument("--v82", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    try:
        inodes = set()
        for path in (args.picard, args.v82):
            try:
                info = os.stat(path, follow_symlinks=False)
            except OSError as exc:
                raise ValueError(f"cannot stat evidence log {path}: {exc}") from exc
            identity = (info.st_dev, info.st_ino)
            if identity in inodes:
                _fail("the same log file cannot stand in for both runs")
            inodes.add(identity)
        # Validate everything before creating or touching the output dir.
        payload = build_plots(
            parse_private_cycle(args.picard),
            parse_private_cycle(args.v82, implicit=True),
            args.out,
        )
    except (ValueError, OSError) as exc:
        print(f"plot_bfs_sst_v82: {exc}", file=sys.stderr)
        return 1
    print(
        "BFS20540 comparison recorded, outer_accepted=0, samples",
        len(payload["baseline"]["samples"]),
        len(payload["v82"]["samples"]),
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
