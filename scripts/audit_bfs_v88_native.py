"""Fail-closed audit of REAL V88 pre-SST local-step decisions and V85 commits.

Producer forms enforced exactly (no silent coercion, no duplicate keys):
- ``BFS_LOCAL_STEP_TRIAL_V88`` is always emitted on opt-in V88 (which
  requires V87+V86+V85, steady SIMPLE/SST), so every iteration from 1 is
  covered by at least one trial and same-iteration retries strictly
  increase;
- a rejected trial (ratio above the recorded limit, itself in (0, 2])
  must be resolved by its exact nonlinear rollback record before any
  SST/commit/next trial, unless the log ends there (retries exhausted);
- ``BFS_PHASE_V10 ... SST_TRANSPORT_BEGIN/END`` additionally needs
  ``CFDX_BFS_STAGE_TRACE`` and the V86/commit markers need the iteration
  trace, so an accepted trial may be resolved by any of those records,
  by a rollback, or by the next iteration's trial;
- ``GLOBAL_PROGRESS_COMMITTED_V85`` commits are provisional, contiguous
  from 1 with iteration == committed and qualified=0.

The input log is snapshotted once (bounded regular non-symlink file) and
the output is published atomically, refusing symlink outputs and any
alias of the input.  This audit never certifies convergence.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

_MAX_LOG_BYTES = 256 * 1024 * 1024
_MAX_LINE_CHARS = 1024 * 1024
# Printed ratios carry 13 significant digits; allow that rounding slack
# around the limit when checking the recorded verdict either way.
_RATIO_SLACK = 1e-11

_INT = r"(?:0|[1-9][0-9]{0,9})"
_DOUBLE = r"-?(?:(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?|inf|nan)"
_TRIAL_RE = re.compile(
    rf"^BFS_LOCAL_STEP_TRIAL_V88 iteration=({_INT}) retry=({_INT}) "
    rf"continue_sst=([01]) max_delta_u_over_inlet=({_DOUBLE}) "
    rf"delta_u_limit=({_DOUBLE}) worst_cell=({_INT}) "
    rf"delta_pressure_span_over_qin=({_DOUBLE}) alpha_u=({_DOUBLE}) "
    rf"alpha_p=({_DOUBLE}) reason=([a-z_]+) qualified=([01]) committed=([01])$"
)
_POST_RE = re.compile(
    rf"^BFS_FIELD_TRUST_TRIAL_V86 iteration=({_INT}) accepted=([01]) "
    rf"reason=([a-z_]+) max_speed_over_inlet=({_DOUBLE}) "
    rf"k_max_over_inlet_squared=({_DOUBLE}) qualified=([01])$"
)
_COMMIT_RE = re.compile(
    rf"^GLOBAL_PROGRESS_COMMITTED_V85 iteration=({_INT}) committed=({_INT}) "
    rf"k_debt={_INT} omega_debt={_INT} merit=({_DOUBLE}) U=({_DOUBLE}) "
    rf"U_global=({_DOUBLE}) k=({_DOUBLE}) omega=({_DOUBLE}) "
    rf"p_continuity=({_DOUBLE}) converged=([01]) qualified=([01])$"
)
_ROLLBACK_RE = re.compile(
    rf"^CFDX nonlinear iteration ({_INT}) rejected; retry=({_INT}) "
    rf"alpha_u=({_DOUBLE}) alpha_p=({_DOUBLE}) reason=(.+)$"
)
# The six exact BFS_PHASE_V10 producer records, in emission field order.
_PHASE_RES = (
    re.compile(rf"^BFS_PHASE_V10 iteration=({_INT}) phase=COUPLED_LINEAR_BEGIN$"),
    re.compile(
        rf"^BFS_PHASE_V10 iteration=({_INT}) phase=COUPLED_LINEAR_END "
        rf"status={_INT} iterations={_INT} true_relative=({_DOUBLE}) "
        r"actual_krylov=[a-z0-9_]+ actual_preconditioner=[a-z0-9_]+ "
        r"resolved_schur=[a-z0-9_]+$"
    ),
    re.compile(
        rf"^BFS_PHASE_V10 iteration=({_INT}) corrector={_INT} "
        r"phase=PRESSURE_LINEAR_BEGIN$"
    ),
    re.compile(
        rf"^BFS_PHASE_V10 iteration=({_INT}) corrector={_INT} "
        rf"phase=PRESSURE_LINEAR_END status={_INT} iterations={_INT} "
        rf"true_relative=({_DOUBLE})$"
    ),
    re.compile(
        rf"^BFS_PHASE_V10 iteration=({_INT}) phase=SST_TRANSPORT_BEGIN "
        rf"budget=({_INT}) target=({_DOUBLE})$"
    ),
    re.compile(
        rf"^BFS_PHASE_V10 iteration=({_INT}) phase=SST_TRANSPORT_END "
        rf"committed=[01] converged=[01] iterations={_INT} "
        rf"k_residual=({_DOUBLE}) omega_residual=({_DOUBLE}) "
        rf"k_floor_events={_INT} omega_floor_events={_INT}$"
    ),
)
_SST_BEGIN_INDEX = 4
_SST_END_INDEX = 5
_MARKERS = (
    "BFS_LOCAL_STEP_TRIAL_V88",
    "BFS_FIELD_TRUST_TRIAL_V86",
    "GLOBAL_PROGRESS_COMMITTED_V85",
    "BFS_PHASE_V10",
    "CFDX nonlinear iteration",
)
_REJECTED_REASON = "local_velocity_increment_envelope"
_ACCEPTED_REASON = "delta_velocity_preflight_only_not_certified"


def _fail(message):
    raise ValueError(message)


def _finite_nonnegative(token, label):
    value = float(token)
    if not math.isfinite(value) or value < 0:
        _fail(f"Invalid {label}")
    return value


def _positive(token, label):
    value = _finite_nonnegative(token, label)
    if value == 0:
        _fail(f"Invalid {label}")
    return value


def audit(log_text):
    if type(log_text) is not str:
        _fail("log text must be a string")
    if "\r" in log_text or "\x00" in log_text:
        _fail("log must use LF line endings without NUL bytes")
    trials, committed = [], []
    retries = 0
    pending = None  # trial record awaiting resolution, plus state flags
    last_iteration = 0
    last_retry = -1
    last_rollback_retry = 0
    converged_seen = False

    for lineno, line in enumerate(log_text.splitlines(), 1):
        if len(line) > _MAX_LINE_CHARS:
            _fail(f"line {lineno} exceeds the {_MAX_LINE_CHARS}-character bound")
        marker = next((m for m in _MARKERS if m in line), None)
        if marker is None:
            continue
        if converged_seen:
            _fail(f"record after the converged commit at line {lineno}")
        if marker == "BFS_LOCAL_STEP_TRIAL_V88":
            match = _TRIAL_RE.match(line)
            if match is None:
                _fail(f"malformed BFS_LOCAL_STEP_TRIAL_V88 line {lineno}")
            iteration, retry = int(match.group(1)), int(match.group(2))
            continue_sst = int(match.group(3))
            ratio = _finite_nonnegative(match.group(4), "velocity increment ratio")
            limit = _positive(match.group(5), "delta-U limit")
            if limit > 2.0:
                _fail("delta-U limit above the producer bound of 2")
            span = _finite_nonnegative(match.group(7), "pressure increment span")
            alpha_u = _positive(match.group(8), "alpha_u")
            alpha_p = _positive(match.group(9), "alpha_p")
            reason = match.group(10)
            if match.group(11) != "0" or match.group(12) != "0":
                _fail("Pre-SST trial falsely certified")
            slack = limit * _RATIO_SLACK
            if continue_sst == 1:
                if ratio > limit + slack or reason != _ACCEPTED_REASON:
                    _fail("V88 verdict inconsistent with recorded increment")
            elif ratio <= limit - slack or reason != _REJECTED_REASON:
                _fail("V88 verdict inconsistent with recorded increment")
            if iteration < 1:
                _fail("V88 trial iteration must be >= 1")
            if not trials:
                if iteration != 1:
                    _fail("first V88 trial must belong to iteration 1")
            elif iteration == last_iteration:
                if retry <= last_retry or retry < last_rollback_retry:
                    _fail("same-iteration V88 retries must strictly increase")
                if pending is not None:
                    _fail("previous V88 trial never resolved before retry")
            elif iteration == last_iteration + 1:
                if pending is not None and pending["continue_sst"] == 0:
                    _fail("rejected V88 trial never rolled back")
            else:
                _fail("V88 trial iterations must be contiguous from 1")
            if committed and iteration <= committed[-1]:
                _fail("V88 trial for an already committed iteration")
            record = {
                "line": lineno,
                "iteration": iteration,
                "retry": retry,
                "continue_sst": continue_sst,
                "max_delta_u_over_inlet": ratio,
                "delta_u_limit": limit,
                "worst_cell": int(match.group(6)),
                "delta_pressure_span_over_qin": span,
                "alpha_u": alpha_u,
                "alpha_p": alpha_p,
                "reason": reason,
            }
            trials.append(record)
            pending = {**record, "sst_seen": False, "v86_reason": None}
            if iteration != last_iteration:
                last_rollback_retry = 0
            last_iteration, last_retry = iteration, retry
        elif marker == "BFS_PHASE_V10":
            phase = next(
                (i for i, pattern in enumerate(_PHASE_RES) if pattern.match(line)),
                None,
            )
            if phase is None:
                _fail(f"malformed BFS_PHASE_V10 line {lineno}")
            match = _PHASE_RES[phase].match(line)
            for token in match.groups()[1:]:
                if token is not None and re.fullmatch(_DOUBLE, token):
                    _finite_nonnegative(token, "phase record value")
            if phase in (0, 1):
                _fail("coupled-linear phase in a V88 SIMPLE run")
            if phase not in (_SST_BEGIN_INDEX, _SST_END_INDEX):
                continue
            iteration = int(match.group(1))
            if pending is None or pending["iteration"] != iteration:
                _fail("SST phase without a V88 trial for its iteration")
            if pending["continue_sst"] == 0:
                _fail("V88 rejected trial nevertheless entered SST")
            if phase == _SST_BEGIN_INDEX:
                if (
                    int(match.group(2)) < 1
                    or _positive(match.group(3), "SST target") == 0
                ):
                    _fail("Invalid SST transport budget/target")
                if pending["sst_seen"]:
                    _fail("Duplicate SST transport begin for one V88 trial")
                pending["sst_seen"] = True
            elif not pending["sst_seen"]:
                _fail("SST transport end without its begin")
        elif marker == "BFS_FIELD_TRUST_TRIAL_V86":
            match = _POST_RE.match(line)
            if match is None:
                _fail(f"malformed BFS_FIELD_TRUST_TRIAL_V86 line {lineno}")
            iteration, accepted = int(match.group(1)), match.group(2)
            reason = match.group(3)
            ratio = _finite_nonnegative(match.group(4), "V86 velocity ratio")
            k_fraction = _finite_nonnegative(match.group(5), "V86 k fraction")
            if match.group(6) != "0":
                _fail("False V86 physical certificate")
            within = ratio <= 2.0 and k_fraction <= 0.03
            expected_reason = (
                "provisional_step_within_field_trust_region"
                if within
                else "velocity_envelope"
                if ratio > 2.0
                else "turbulent_energy_envelope"
            )
            if accepted != ("1" if within else "0") or reason != expected_reason:
                _fail("Incoherent V86 field trust trial")
            if (
                pending is None
                or pending["continue_sst"] == 0
                or pending["iteration"] != iteration
                or pending["v86_reason"] is not None
            ):
                _fail("Post-SST V86 check without an accepted V88 trial")
            if accepted == "0":
                pending["v86_reason"] = reason
        elif marker == "CFDX nonlinear iteration":
            match = _ROLLBACK_RE.match(line)
            if match is None:
                _fail(f"malformed nonlinear rollback line {lineno}")
            iteration, retry = int(match.group(1)), int(match.group(2))
            if iteration < 1 or retry < 1:
                _fail("Invalid nonlinear rollback iteration/retry")
            _positive(match.group(3), "rollback alpha_u")
            _positive(match.group(4), "rollback alpha_p")
            reason = match.group(5)
            if pending is not None:
                if pending["iteration"] != iteration:
                    _fail("Nonlinear rollback for another iteration than the trial")
                if retry != pending["retry"] + 1:
                    _fail("Nonlinear rollback retry does not follow the trial")
                if pending["continue_sst"] == 0 and reason != (
                    f"V88 local momentum increment: {_REJECTED_REASON}"
                ):
                    _fail("Missing exact rollback after V88 rejection")
                if pending["v86_reason"] is not None and reason != (
                    "V86 BFS physical field trust-region rejected: "
                    + pending["v86_reason"]
                ):
                    _fail("Missing exact rollback after V86 rejection")
                pending = None
            else:
                # A failure before the V88 screen (e.g. V87) rolls back
                # without a pending V88 trial, but never with its reason.
                expected_iteration = committed[-1] + 1 if committed else 1
                if iteration not in (last_iteration, expected_iteration) or (
                    iteration == last_iteration and retry <= last_retry
                ):
                    _fail("Nonlinear rollback without a matching trial")
                if reason.startswith("V88 local momentum increment:"):
                    _fail("V88 rollback without its rejected trial")
            if iteration == last_iteration:
                last_rollback_retry = retry
            retries += 1
        else:  # GLOBAL_PROGRESS_COMMITTED_V85
            match = _COMMIT_RE.match(line)
            if match is None:
                _fail(f"malformed GLOBAL_PROGRESS_COMMITTED_V85 line {lineno}")
            iteration, committed_count = int(match.group(1)), int(match.group(2))
            for token in match.groups()[2:8]:
                _finite_nonnegative(token, "committed-state residual")
            if match.group(10) != "0":
                _fail("False final certificate in provisional V85 progress")
            expected = len(committed) + 1
            if iteration != expected or committed_count != expected:
                _fail(
                    "Committed iterations must be contiguous from 1 with "
                    f"iteration == committed (got iteration={iteration} "
                    f"committed={committed_count}, expected {expected})"
                )
            if (
                pending is None
                or pending["continue_sst"] == 0
                or pending["iteration"] != iteration
                or pending["v86_reason"] is not None
            ):
                _fail("Commit without an accepted V88 trial for its iteration")
            pending = None
            committed.append(iteration)
            converged_seen = match.group(9) == "1"
    if not trials:
        _fail("no V88 local-step trial evidence found")
    return {
        "schema": "CFDX_V88_NATIVE_AUDIT_1",
        "trial_count": len(trials),
        "pre_sst_rejected": sum(1 - r["continue_sst"] for r in trials),
        "accepted_outer_count": len(committed),
        "accepted_outer_indices": committed,
        "trials": trials,
        "retries_in_log": retries,
        "finally_converged": False,
        "physical_qualification": "NOT_QUALIFIED",
    }


def _snapshot(path):
    """Read *path* once: bounded regular file, never a symlink/FIFO/device."""
    try:
        before = path.lstat()
    except OSError as exc:
        raise OSError(f"cannot inspect log: {path}") from exc
    if stat.S_ISLNK(before.st_mode) or not stat.S_ISREG(before.st_mode):
        _fail(f"log must be a regular file, not a symlink: {path}")
    if before.st_size > _MAX_LOG_BYTES:
        _fail(f"log exceeds the {_MAX_LOG_BYTES}-byte bound: {path}")
    fd = os.open(path, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
    try:
        opened = os.fstat(fd)
        if (opened.st_dev, opened.st_ino) != (before.st_dev, before.st_ino):
            _fail(f"log changed while opening it: {path}")
        chunks, total = [], 0
        while True:
            chunk = os.read(fd, 1024 * 1024)
            if not chunk:
                break
            total += len(chunk)
            if total > _MAX_LOG_BYTES:
                _fail(f"log exceeds the {_MAX_LOG_BYTES}-byte bound: {path}")
            chunks.append(chunk)
    finally:
        os.close(fd)
    return b"".join(chunks)


def _publish(path, payload, source):
    if path.is_symlink() or (path.exists() and not path.is_file()):
        _fail(f"output must not be a symlink or special file: {path}")
    if path.exists() and os.path.samefile(path, source):
        _fail("output must not alias the input log")
    parent = path.parent
    if parent.is_symlink():
        _fail(f"output directory must not be a symlink: {parent}")
    parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(dir=parent, prefix=".v88-audit-")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(payload)
        os.replace(temporary, path)
    except BaseException:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("log", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args_list = list(sys.argv[1:] if argv is None else argv)
    seen = set()
    for token in args_list:
        if token.startswith("--"):
            option = token.split("=", 1)[0]
            if option in seen:
                parser.error(f"duplicate option: {option}")
            seen.add(option)
    args = parser.parse_args(args_list)
    try:
        data = _snapshot(args.log)
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise ValueError("log is not valid UTF-8") from exc
        if text and not text.endswith("\n"):
            _fail("log must end with a newline")
        report = audit(text)
        _publish(args.output, json.dumps(report, indent=2), args.log)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps({k: v for k, v in report.items() if k != "trials"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
