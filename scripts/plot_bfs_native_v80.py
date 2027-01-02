"""V80 evidence from native pressure & full U,p,k,omega logs, strictly fail closed.

A pressure certificate never stands in for an accepted or converged CFD state.
Only GLOBAL_NONLINEAR_COMMITTED_V13 marks an accepted global transaction.

Producer contract (``steady_incompressible_solver.h``): every pressure
corrector emits, in order, one ``PRESSURE_NATIVE_CSR_V80``, optionally one
``PRESSURE_HILO_PRODUCTION``, one ``PRESSURE_NATIVE_FACE_V80`` and one
``PRESSURE_HILO_PHYSICAL_FLUX`` record with the same iteration/corrector;
an accepted iteration additionally emits ``BFS_PHASE_V10``
``SST_TRANSPORT_BEGIN``/``SST_TRANSPORT_END``, ``GLOBAL_NONLINEAR_V8`` and
``GLOBAL_NONLINEAR_COMMITTED_V13`` in that order, the last two carrying the
same physical components.  The plotted values are the first pressure
triplet; ``pressure_native_verified`` requires every triplet in the log to
close at its own requested tolerance (never weakened past 1e-11).
Anything else -- duplicate fields resolved last-wins, junk or unknown
tokens, a marker cited in other text, coerced numbers (``1_0``, ``01``,
``+1``, underflow ``1e-999``), mixed iteration/corrector triplets, a
qualification claim, symlinked or aliased evidence -- fails closed instead
of being reinterpreted.  No mesh size or convergence is claimed beyond
what the records state.
"""

from __future__ import annotations

import argparse
import contextlib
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
_MAX_ROWS = 1_000_000
_MAX_ITERATION = 10_000_000
_MAX_COUNT = 10**12
_MAX_TOLERANCE = 1e-11

# Canonical C++ stream numbers for the non-negative quantities in these
# records: no sign, no underscores, no leading zeros, exponent always
# signed with at least two digits.  inf/nan never match.
_NUMBER = re.compile(r"(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:e[+-][0-9]{2,})?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")

_SCHUR_MODELS = frozenset(
    {"block_local", "pcd", "lsc", "bfbt", "simple", "simplec", "unknown"}
)
_KRYLOV_MODELS = frozenset(
    {
        "auto",
        "cg",
        "bicgstab",
        "gmres",
        "fgmres",
        "lgmres",
        "pipecg",
        "pipefgmres",
    }
)
_PRECONDITIONER_MODELS = frozenset(
    {
        "auto",
        "none",
        "jacobi",
        "gauss_seidel",
        "ilu0",
        "ilut",
        "native_amg",
        "smoothed_aggregation_amg",
        "anisotropic_line_amg",
        "fsai",
        "ras",
        "native_fieldsplit",
        "coupled_block_schur",
        "pcd",
        "lsc",
        "mgr",
        "anisotropic_line",
        "anisotropic_boomer_amg",
        "anisotropic_smoothed_aggregation_amg",
        "directional_semi_coarsening_amg",
        "energy_minimizing_amg",
        "vanka_pressure_patch",
        "braess_sarazin",
    }
)

# A committed row is never a physical qualification, whatever assignment
# spelling a claim elsewhere in the log uses.
_CLAIM = re.compile(
    r"(?i)(?:qualified|qualified_bfs|physical_qualified|"
    r"physical_qualification|solver_qualified|solver_qualified_last|"
    r"bfs_qualified|bfs_physically_converged)[\"']?\s*[:=]\s*[\"']?"
    r"(?:true|yes|0*1(?:\.0+)?)\b"
)

_MARKERS = (
    "PRESSURE_NATIVE_CSR_V80",
    "PRESSURE_NATIVE_FACE_V80",
    "PRESSURE_HILO_PRODUCTION",
    "PRESSURE_HILO_PHYSICAL_FLUX",
    "BFS_PHASE_V10",
    "GLOBAL_NONLINEAR_V8",
    "GLOBAL_NONLINEAR_COMMITTED_V13",
)
_MARKER_TOKEN = {
    marker: re.compile(rf"(?<![A-Za-z0-9_]){marker}(?![A-Za-z0-9_])")
    for marker in _MARKERS
}

_CSR_FIELDS = (
    "iteration",
    "corrector",
    "initial_relative",
    "final_relative",
    "fp64_relative",
    "attempts",
    "accepted",
    "csr_converged",
    "production_commit_authorized",
)
_FACE_FIELDS = (
    "iteration",
    "corrector",
    "initial_relative",
    "final_relative",
    "csr_at_final_face_relative",
    "accepted",
    "true_face_converged",
    "requested_tolerance",
    "production_commit_authorized",
)
_HILO_FIELDS = (
    "iteration",
    "corrector",
    "original_csr_relative",
    "initial_face_relative",
    "final_face_relative",
    "refinements_attempted",
    "refinements_accepted",
    "true_face_converged",
    "requested_tolerance",
    "qualified_bfs",
)
_FLUX_FIELDS = (
    "iteration",
    "corrector",
    "exact_relative",
    "stored_fp64_relative",
    "alpha_p",
    "physical_pressure_low_max",
    "accepted_iteration",
)
_GLOBAL_FIELDS = (
    "iteration",
    "schur",
    "method",
    "U",
    "p_continuity",
    "k",
    "omega",
    "nut_closure",
    "merit",
    "accepted",
    "qualified",
)
_COMMITTED_FIELDS = (
    "iteration",
    "U",
    "p_continuity",
    "k",
    "omega",
    "nut_closure",
    "merit",
    "converged",
    "qualified",
)
_COMPONENTS = ("U", "p_continuity", "k", "omega", "nut_closure")

_JSON_NAME = "evidence_v80.json"
_PNG_NAME = "01_v80_native_csr_vs_face.png"


def _fail(message):
    raise ValueError(message)


def _number(token, field):
    if len(token) > 64 or _NUMBER.fullmatch(token) is None:
        _fail(f"invalid numeric evidence: {field}")
    value = float(token)
    mantissa = token.split("e", 1)[0]
    if not math.isfinite(value) or (
        value == 0.0 and any(char in "123456789" for char in mantissa)
    ):
        _fail(f"invalid numeric evidence: {field}")
    return value


def _count(token, field, maximum, minimum=0):
    if len(token) > 19 or _INTEGER.fullmatch(token) is None:
        _fail(f"invalid integer evidence: {field}")
    value = int(token)
    if value < minimum or value > maximum:
        _fail(f"integer evidence out of bounds: {field}")
    return value


def _flag(token, field):
    if token not in ("0", "1"):
        _fail(f"invalid flag evidence: {field}")
    return token == "1"


def _fields(line, marker, names):
    tokens = line.split(" ")
    if tokens[0] != marker or len(tokens) != len(names) + 1:
        _fail(f"malformed {marker} evidence")
    row = {}
    for token, name in zip(tokens[1:], names, strict=True):
        key, separator, value = token.partition("=")
        if separator != "=" or key != name or not value:
            _fail(f"malformed {marker} evidence")
        row[name] = value
    return row


def _iteration_corrector(row, marker):
    return (
        _count(row["iteration"], "iteration", _MAX_ITERATION, minimum=1),
        _count(row["corrector"], "corrector", _MAX_ITERATION),
    )


def _merit(row, marker):
    values = {name: _number(row[name], name) for name in _COMPONENTS}
    merit = _number(row["merit"], "merit")
    # The merit is a max of the printed components and an unprinted
    # global term; it cannot hide a component.
    if merit + 1e-12 < (1 - 1e-8) * max(values.values()):
        _fail(f"{marker} merit hides a physical component")
    return values, merit


def _phase(line):
    """Parse one exact BFS_PHASE_V10 producer record."""
    tokens = line.split(" ")
    if (
        len(tokens) < 3
        or tokens[0] != "BFS_PHASE_V10"
        or not tokens[1].startswith("iteration=")
    ):
        _fail("malformed BFS_PHASE_V10 evidence")
    iteration = _count(
        tokens[1].removeprefix("iteration="),
        "iteration",
        _MAX_ITERATION,
        minimum=1,
    )
    phase_index = 2
    if tokens[2].startswith("corrector="):
        _count(tokens[2].removeprefix("corrector="), "corrector", _MAX_ITERATION)
        phase_index = 3
    if len(tokens) <= phase_index or not tokens[phase_index].startswith("phase="):
        _fail("malformed BFS_PHASE_V10 evidence")
    phase = tokens[phase_index].removeprefix("phase=")
    rest = tokens[phase_index + 1 :]
    if phase in ("COUPLED_LINEAR_BEGIN", "PRESSURE_LINEAR_BEGIN"):
        names = ()
    elif phase == "COUPLED_LINEAR_END":
        names = (
            "status",
            "iterations",
            "true_relative",
            "actual_krylov",
            "actual_preconditioner",
            "resolved_schur",
        )
    elif phase == "PRESSURE_LINEAR_END":
        names = ("status", "iterations", "true_relative")
    elif phase == "SST_TRANSPORT_BEGIN":
        names = ("budget", "target")
    elif phase == "SST_TRANSPORT_END":
        names = (
            "committed",
            "converged",
            "iterations",
            "k_residual",
            "omega_residual",
            "k_floor_events",
            "omega_floor_events",
        )
    else:
        _fail("malformed BFS_PHASE_V10 evidence")
    if phase.startswith("PRESSURE") != (phase_index == 3):
        _fail("malformed BFS_PHASE_V10 evidence")
    if len(rest) != len(names):
        _fail("malformed BFS_PHASE_V10 evidence")
    row = {"iteration": iteration}
    for token, name in zip(rest, names, strict=True):
        key, separator, value = token.partition("=")
        if separator != "=" or key != name or not value:
            _fail("malformed BFS_PHASE_V10 evidence")
        row[name] = value
    if phase == "COUPLED_LINEAR_END":
        _count(row["status"], "status", 3)
        _count(row["iterations"], "iterations", _MAX_COUNT)
        _number(row["true_relative"], "true_relative")
        if row["actual_krylov"] not in _KRYLOV_MODELS:
            _fail("unknown actual_krylov model")
        if row["actual_preconditioner"] not in _PRECONDITIONER_MODELS:
            _fail("unknown actual_preconditioner model")
        if row["resolved_schur"] not in _SCHUR_MODELS:
            _fail("unknown resolved_schur model")
    elif phase == "PRESSURE_LINEAR_END":
        _count(row["status"], "status", 3)
        _count(row["iterations"], "iterations", _MAX_COUNT)
        _number(row["true_relative"], "true_relative")
    elif phase == "SST_TRANSPORT_BEGIN":
        _count(row["budget"], "budget", _MAX_COUNT, minimum=1)
        if _number(row["target"], "target") <= 0:
            _fail("SST target is not positive")
    elif phase == "SST_TRANSPORT_END":
        row["committed"] = _flag(row["committed"], "committed")
        row["converged"] = _flag(row["converged"], "converged")
        _count(row["iterations"], "iterations", _MAX_COUNT)
        _number(row["k_residual"], "k_residual")
        _number(row["omega_residual"], "omega_residual")
        row["k_floor_events"] = _count(
            row["k_floor_events"], "k_floor_events", _MAX_COUNT
        )
        row["omega_floor_events"] = _count(
            row["omega_floor_events"], "omega_floor_events", _MAX_COUNT
        )
    return phase, row


def parse(text):
    if not isinstance(text, str):
        raise TypeError("V80 evidence must be log text")
    if "\x00" in text or len(text) > _MAX_LOG_BYTES:
        _fail("malformed V80 evidence")
    if _CLAIM.search(text):
        _fail("V80 evidence cannot qualify BFS")

    triplets = []
    pending = None  # dict with csr/hilo/face awaiting its flux record
    sst_begin = {}
    sst_end = {}
    global_rows = {}
    committed = []
    seen = 0
    for position, raw_line in enumerate(text.split("\n")):
        line = raw_line.removesuffix("\r")
        if len(line) > _MAX_LINE_CHARS:
            _fail("malformed V80 evidence line")
        marker = next(
            (name for name in _MARKERS if _MARKER_TOKEN[name].search(line)),
            None,
        )
        if marker is None:
            continue
        seen += 1
        if seen > _MAX_ROWS:
            _fail("too many V80 evidence records")
        if not line.startswith(marker + " "):
            _fail(f"malformed or cited {marker} evidence")

        if marker == "PRESSURE_NATIVE_CSR_V80":
            if pending is not None:
                _fail("incomplete V80 pressure triplet")
            row = _fields(line, marker, _CSR_FIELDS)
            if row["production_commit_authorized"] != "0":
                _fail("a pressure-only row cannot authorize CFD commit")
            attempts = _count(row["attempts"], "attempts", 8)
            accepted = _count(row["accepted"], "accepted", 8)
            if accepted > attempts:
                _fail("CSR accepted passes exceed attempts")
            pending = {
                "key": _iteration_corrector(row, marker),
                "position": position,
                "csr_initial": _number(row["initial_relative"], "initial_relative"),
                "csr_final": _number(row["final_relative"], "final_relative"),
                "csr_converged": _flag(row["csr_converged"], "csr_converged"),
            }
            _number(row["fp64_relative"], "fp64_relative")
            if pending["csr_final"] > pending["csr_initial"]:
                _fail("CSR refinement worsened its residual")
        elif marker == "PRESSURE_HILO_PRODUCTION":
            row = _fields(line, marker, _HILO_FIELDS)
            if pending is None or "hilo" in pending or "face" in pending:
                _fail("PRESSURE_HILO_PRODUCTION outside its pressure triplet")
            if _iteration_corrector(row, marker) != pending["key"]:
                _fail("pressure triplet iteration/corrector mismatch")
            if row["qualified_bfs"] != "0":
                _fail("pressure production row cannot qualify BFS")
            attempted = _count(
                row["refinements_attempted"], "refinements_attempted", 12
            )
            accepted = _count(row["refinements_accepted"], "refinements_accepted", 12)
            if accepted > attempted:
                _fail("face refinements accepted exceed attempts")
            pending["hilo"] = {
                "initial": _number(
                    row["initial_face_relative"], "initial_face_relative"
                ),
                "final": _number(row["final_face_relative"], "final_face_relative"),
                "converged": _flag(row["true_face_converged"], "true_face_converged"),
                "tolerance": _number(row["requested_tolerance"], "requested_tolerance"),
                "accepted": accepted,
            }
            _number(row["original_csr_relative"], "original_csr_relative")
        elif marker == "PRESSURE_NATIVE_FACE_V80":
            row = _fields(line, marker, _FACE_FIELDS)
            if pending is None or "face" in pending:
                _fail("PRESSURE_NATIVE_FACE_V80 outside its pressure triplet")
            if _iteration_corrector(row, marker) != pending["key"]:
                _fail("pressure triplet iteration/corrector mismatch")
            if row["production_commit_authorized"] != "0":
                _fail("a pressure-only row cannot authorize CFD commit")
            tolerance = _number(row["requested_tolerance"], "requested_tolerance")
            if not 0 < tolerance <= _MAX_TOLERANCE:
                _fail("pressure tolerance weakened or missing")
            face = {
                "initial": _number(row["initial_relative"], "initial_relative"),
                "final": _number(row["final_relative"], "final_relative"),
                "converged": _flag(row["true_face_converged"], "true_face_converged"),
                "tolerance": tolerance,
                "accepted": _count(row["accepted"], "accepted", 12),
            }
            _number(row["csr_at_final_face_relative"], "csr_at_final_face_relative")
            if face["final"] > face["initial"]:
                _fail("face refinement worsened its residual")
            if face["converged"] != (face["final"] <= tolerance):
                _fail("true_face_converged contradicts the face residual")
            if pending["csr_converged"] != (pending["csr_final"] <= tolerance):
                _fail("csr_converged contradicts the CSR residual")
            hilo = pending.get("hilo")
            if hilo is not None and (
                hilo["initial"] != face["initial"]
                or hilo["final"] != face["final"]
                or hilo["converged"] != face["converged"]
                or hilo["tolerance"] != tolerance
                or hilo["accepted"] != face["accepted"]
            ):
                _fail("PRESSURE_HILO_PRODUCTION contradicts the face record")
            pending["face"] = face
        elif marker == "PRESSURE_HILO_PHYSICAL_FLUX":
            row = _fields(line, marker, _FLUX_FIELDS)
            if pending is None or "face" not in pending:
                _fail("PRESSURE_HILO_PHYSICAL_FLUX outside its pressure triplet")
            if _iteration_corrector(row, marker) != pending["key"]:
                _fail("pressure triplet iteration/corrector mismatch")
            if row["accepted_iteration"] != "0":
                _fail("physical flux row cannot claim an accepted iteration")
            pending["exact"] = _number(row["exact_relative"], "exact_relative")
            pending["stored"] = _number(
                row["stored_fp64_relative"], "stored_fp64_relative"
            )
            _number(row["alpha_p"], "alpha_p")
            _number(row["physical_pressure_low_max"], "physical_pressure_low_max")
            if triplets and pending["key"] <= triplets[-1]["key"]:
                _fail("pressure triplets are not in emission order")
            triplets.append(pending)
            pending = None
        elif marker == "BFS_PHASE_V10":
            phase, row = _phase(line)
            if phase == "SST_TRANSPORT_BEGIN":
                if row["iteration"] in sst_begin:
                    _fail("duplicate SST_TRANSPORT_BEGIN record")
                sst_begin[row["iteration"]] = position
            elif phase == "SST_TRANSPORT_END":
                if row["iteration"] in sst_end:
                    _fail("duplicate SST_TRANSPORT_END record")
                sst_end[row["iteration"]] = (position, row)
        elif marker == "GLOBAL_NONLINEAR_V8":
            row = _fields(line, marker, _GLOBAL_FIELDS)
            iteration = _count(row["iteration"], "iteration", _MAX_ITERATION, minimum=1)
            if iteration in global_rows:
                _fail("duplicate GLOBAL_NONLINEAR_V8 record")
            if row["schur"] not in _SCHUR_MODELS:
                _fail("unknown schur model")
            _count(row["method"], "method", 4)
            if row["qualified"] != "0":
                _fail("global row cannot qualify BFS")
            values, merit = _merit(row, marker)
            global_rows[iteration] = {
                "position": position,
                "values": values,
                "merit": merit,
                "accepted": _flag(row["accepted"], "accepted"),
            }
        else:  # GLOBAL_NONLINEAR_COMMITTED_V13
            row = _fields(line, marker, _COMMITTED_FIELDS)
            iteration = _count(row["iteration"], "iteration", _MAX_ITERATION, minimum=1)
            if row["qualified"] != "0":
                _fail("committed row cannot qualify BFS")
            values, merit = _merit(row, marker)
            committed.append(
                {
                    "iteration": iteration,
                    "position": position,
                    "values": values,
                    "merit": merit,
                    "converged": _flag(row["converged"], "converged"),
                }
            )

    if pending is not None or not triplets:
        _fail("incomplete V80 native pressure evidence")

    accepted_iterations = [row["iteration"] for row in committed]
    if accepted_iterations != sorted(set(accepted_iterations)):
        _fail("committed iterations are duplicated or out of order")
    for row in committed:
        iteration = row["iteration"]
        begin = sst_begin.get(iteration)
        end = sst_end.get(iteration)
        global_row = global_rows.get(iteration)
        if begin is None or end is None or global_row is None:
            _fail("no valid SST native transport certificate")
        end_position, end_row = end
        if not (begin < end_position < global_row["position"] < row["position"]):
            _fail("SST/global/commit records are out of emission order")
        if not end_row["committed"] or not end_row["converged"]:
            _fail("no valid SST native transport certificate")
        if not any(
            triplet["key"][0] == iteration and triplet["position"] < begin
            for triplet in triplets
        ):
            _fail("no pressure triplet for the accepted iteration")
        if (
            global_row["values"] != row["values"]
            or global_row["merit"] != row["merit"]
            or global_row["accepted"] != row["converged"]
        ):
            _fail("GLOBAL_NONLINEAR_V8 contradicts the committed record")
        # Global convergence requires converged, unfloored SST.
        if row["converged"] and (
            end_row["k_floor_events"] or end_row["omega_floor_events"]
        ):
            _fail("converged committed row contradicts its SST step")

    def closed(triplet):
        tolerance = triplet["face"]["tolerance"]
        return (
            triplet["csr_final"] <= tolerance
            and triplet["face"]["converged"]
            and triplet["face"]["final"] <= tolerance
            and triplet["exact"] <= tolerance
            and triplet["stored"] <= tolerance
        )

    first = triplets[0]
    converged = bool(committed and committed[-1]["converged"])
    return {
        "schema": "CFDX-V80-NATIVE-EVIDENCE/1",
        "pressure_native_verified": all(closed(t) for t in triplets),
        "pressure_iteration": first["key"][0],
        "pressure_corrector": first["key"][1],
        "requested_tolerance": first["face"]["tolerance"],
        "csr_initial_relative": first["csr_initial"],
        "csr_after_highlow_relative": first["csr_final"],
        "face_before_relative": first["face"]["initial"],
        "face_after_relative": first["face"]["final"],
        "full_face_after_relative": first["exact"],
        "stored_fp64_after_relative": first["stored"],
        "sst_stage_observed": bool(sst_begin),
        "sst_transport_complete": any(
            iteration in sst_begin
            and sst_begin[iteration] < position
            and row["committed"]
            for iteration, (position, row) in sst_end.items()
        ),
        "accepted_outer_iterations": accepted_iterations,
        "converged_cfd": converged,
        "physical_comparison_qualified": False,
        "final_status": (
            "accepted_converged_state"
            if converged
            else "accepted_nonconverged_state"
            if committed
            else "pressure_only_no_global_commit"
        ),
    }


_DATA_KEYS = frozenset(
    {
        "schema",
        "pressure_native_verified",
        "pressure_iteration",
        "pressure_corrector",
        "requested_tolerance",
        "csr_initial_relative",
        "csr_after_highlow_relative",
        "face_before_relative",
        "face_after_relative",
        "full_face_after_relative",
        "stored_fp64_after_relative",
        "sst_stage_observed",
        "sst_transport_complete",
        "accepted_outer_iterations",
        "converged_cfd",
        "physical_comparison_qualified",
        "final_status",
    }
)
_VALUE_KEYS = (
    "csr_initial_relative",
    "csr_after_highlow_relative",
    "face_before_relative",
    "face_after_relative",
    "full_face_after_relative",
    "stored_fp64_after_relative",
)


def _validate_data(data):
    if type(data) is not dict or set(data) != _DATA_KEYS:
        _fail("V80 evidence data has unexpected keys")
    if data["schema"] != "CFDX-V80-NATIVE-EVIDENCE/1":
        _fail("V80 evidence schema mismatch")
    for key in (
        "pressure_native_verified",
        "sst_stage_observed",
        "sst_transport_complete",
        "converged_cfd",
        "physical_comparison_qualified",
    ):
        if type(data[key]) is not bool:
            _fail(f"{key} must be a bool")
    if data["physical_comparison_qualified"]:
        _fail("V80 evidence cannot qualify a physical comparison")
    for key, minimum in (("pressure_iteration", 1), ("pressure_corrector", 0)):
        if type(data[key]) is not int or not minimum <= data[key] <= _MAX_ITERATION:
            _fail(f"{key} is out of bounds")
    tolerance = data["requested_tolerance"]
    if (
        type(tolerance) not in (int, float)
        or not math.isfinite(tolerance)
        or not 0 < tolerance <= _MAX_TOLERANCE
    ):
        _fail("requested_tolerance is out of bounds")
    for key in _VALUE_KEYS:
        value = data[key]
        if type(value) not in (int, float) or not math.isfinite(value) or value < 0:
            _fail(f"{key} must be a finite non-negative number")
    accepted = data["accepted_outer_iterations"]
    if (
        type(accepted) is not list
        or any(
            type(item) is not int or not 1 <= item <= _MAX_ITERATION
            for item in accepted
        )
        or accepted != sorted(set(accepted))
    ):
        _fail("accepted_outer_iterations must be increasing positive ints")
    expected_status = (
        "accepted_converged_state"
        if data["converged_cfd"]
        else "accepted_nonconverged_state"
        if accepted
        else "pressure_only_no_global_commit"
    )
    if data["final_status"] != expected_status:
        _fail("final_status contradicts the accepted iterations")
    if data["converged_cfd"] and not accepted:
        _fail("converged_cfd without an accepted iteration")
    return data


def _render_png(data):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    stages = [
        "CSR initial",
        "CSR high/low",
        "RC initial",
        "RC refined",
        "RC full state",
        "Flux FP64",
    ]
    vals = [data[key] for key in _VALUE_KEYS]
    fig, ax = plt.subplots(figsize=(10.6, 5.1))
    try:
        ax.bar(range(len(vals)), vals)
        ax.set_yscale("log")
        ax.axhline(
            data["requested_tolerance"],
            ls="--",
            lw=1.6,
            label=f"Original gate {data['requested_tolerance']:g}",
        )
        ax.set_xticks(range(len(vals)), stages, rotation=20, ha="right")
        ax.set_ylabel("Relative residual (true / compensated)")
        accepted = data["accepted_outer_iterations"]
        commit = (
            f"accepted outer iterations {accepted}" if accepted else "NO outer commit"
        )
        ax.set_title(
            "CFDX V80: native pressure evidence, first triplet "
            f"iteration {data['pressure_iteration']} "
            f"corrector {data['pressure_corrector']} — {commit}"
        )
        ax.legend()
        ax.grid(axis="y", which="both", alpha=0.22)
        fig.tight_layout()
        buffer = io.BytesIO()
        fig.savefig(buffer, dpi=180, format="png")
        return buffer.getvalue()
    finally:
        plt.close(fig)


def _check_output_dir(out):
    try:
        info = os.lstat(out)
    except OSError as exc:
        raise ValueError(f"output directory is not accessible: {exc}") from exc
    if not stat.S_ISDIR(info.st_mode):
        _fail("output directory must be an existing non-symlink directory")
    return out


def _prepare_output_dir(out_dir):
    if type(out_dir) is not type(Path()):
        _fail("output directory must be a Path")
    absolute = Path(os.path.abspath(out_dir))
    current = Path(absolute.anchor)
    for part in absolute.parts[1:]:
        current = current / part
        try:
            info = os.lstat(current)
        except FileNotFoundError:
            break
        if stat.S_ISLNK(info.st_mode):
            _fail("output directory path contains a symlink")
        if current != absolute and not stat.S_ISDIR(info.st_mode):
            _fail("output directory parent is not a directory")
    absolute.mkdir(parents=True, exist_ok=True)
    return _check_output_dir(absolute)


def _atomic_write(path, data, forbidden=()):
    parent = _check_output_dir(path.parent)
    try:
        info = os.lstat(path)
    except FileNotFoundError:
        info = None
    except OSError as exc:
        raise ValueError(f"output {path.name} is not accessible: {exc}") from exc
    if info is not None:
        if not stat.S_ISREG(info.st_mode):
            _fail(f"output {path.name} exists and is not a regular file")
        if (info.st_dev, info.st_ino) in forbidden:
            _fail(f"output {path.name} aliases an input file")
    fd, temporary = tempfile.mkstemp(dir=parent, prefix=f".{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    except BaseException:
        with contextlib.suppress(OSError):
            os.unlink(temporary)
        raise


def plot(data, out_dir):
    """Validate and render before creating/writing the output directory."""
    data = _validate_data(data)
    payload = _render_png(data)
    out = _prepare_output_dir(out_dir)
    _atomic_write(out / _PNG_NAME, payload)


def _read_log(path):
    """Read one regular, non-symlink log file, bounded, as UTF-8."""
    try:
        fd = os.open(
            path,
            os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0),
        )
    except OSError as exc:
        raise ValueError(f"missing or unreadable log: {path}") from exc
    info = os.fstat(fd)
    if not stat.S_ISREG(info.st_mode):
        os.close(fd)
        _fail(f"not a regular file log: {path}")
    if info.st_size > _MAX_LOG_BYTES:
        os.close(fd)
        _fail(f"log exceeds the size cap: {path}")
    with os.fdopen(fd, "rb") as stream:
        payload = stream.read(_MAX_LOG_BYTES + 1)
    if len(payload) > _MAX_LOG_BYTES:
        _fail(f"log exceeds the size cap: {path}")
    try:
        return payload.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("log is not UTF-8 text") from exc


class _CliError(Exception):
    pass


class _Parser(argparse.ArgumentParser):
    def error(self, message):
        raise _CliError(message)


_OPTIONS = ("--log", "--output-dir")


def main(argv=None):
    parser = _Parser(
        description="V80 native pressure evidence, no physical qualification",
        allow_abbrev=False,
    )
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    try:
        raw_argv = list(sys.argv[1:] if argv is None else argv)
        if any(type(arg) is not str for arg in raw_argv):
            _fail("command-line arguments must be strings")
        for option in _OPTIONS:
            occurrences = sum(
                1 for arg in raw_argv if arg == option or arg.startswith(option + "=")
            )
            if occurrences > 1:
                raise _CliError(f"duplicate option {option}")
        args = parser.parse_args(raw_argv)
        # Validate and render everything before creating the output
        # directory, so a failure leaves no partial output behind.
        data = _validate_data(parse(_read_log(args.log)))
        serialized = (json.dumps(data, indent=2, allow_nan=False) + "\n").encode()
        png = _render_png(data)
        forbidden = set()
        for protected in (args.log, Path(__file__)):
            try:
                info = os.lstat(protected)
            except OSError:
                continue
            forbidden.add((info.st_dev, info.st_ino))
        out = _prepare_output_dir(args.output_dir)
        for name in (_JSON_NAME, _PNG_NAME):
            target = out / name
            try:
                info = os.lstat(target)
            except FileNotFoundError:
                continue
            if not stat.S_ISREG(info.st_mode):
                _fail(f"output {name} exists and is not a regular file")
            if (info.st_dev, info.st_ino) in forbidden:
                _fail(f"output {name} aliases an input file")
        _atomic_write(out / _JSON_NAME, serialized, forbidden)
        _atomic_write(out / _PNG_NAME, png, forbidden)
    except _CliError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    print(json.dumps(data, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
