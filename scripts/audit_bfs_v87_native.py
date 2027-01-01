"""Fail-closed V87 pre-SST and post-SST audit. Not a convergence certificate.

Producer forms enforced exactly (no silent coercion, no duplicate keys):
- ``BFS_EARLY_FIELD_TRIAL_V87`` is always emitted on opt-in V87, while the
  ``BFS_PHASE_V10 ... SST_TRANSPORT_BEGIN`` marker additionally needs
  ``CFDX_BFS_STAGE_TRACE`` and the V86/commit markers need the iteration
  trace, so a passed trial may be resolved by any of those records, by a
  nonlinear rollback, or by the next iteration's trial;
- a rejected trial must be followed by its exact nonlinear rollback record
  before anything else resolves it;
- ``GLOBAL_PROGRESS_COMMITTED_V85`` commits are provisional, contiguous
  from 1 with iteration == committed.

The input log is snapshotted once (bounded regular non-symlink file) and
the optional output is published atomically, refusing symlink outputs and
any alias of the input.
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
_SPEED_RATIO_LIMIT = 2.0
_K_FRACTION_LIMIT = 0.03

_INT = r"(?:0|[1-9][0-9]{0,9})"
_DOUBLE = r"-?(?:(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?|inf|nan)"
_TRIAL_RE = re.compile(
    rf"^BFS_EARLY_FIELD_TRIAL_V87 iteration=({_INT}) continue_sst=([01]) "
    rf"max_speed_over_inlet=({_DOUBLE}) max_speed_cell=({_INT}) "
    r"reason=([a-z_]+) qualified=([01])$"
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
_MARKERS = (
    "BFS_EARLY_FIELD_TRIAL_V87",
    "BFS_FIELD_TRUST_TRIAL_V86",
    "GLOBAL_PROGRESS_COMMITTED_V85",
    "BFS_PHASE_V10",
    "CFDX nonlinear iteration",
)


def _fail(message):
    raise ValueError(message)


def _finite_nonnegative(token, label):
    value = float(token)
    if not math.isfinite(value) or value < 0:
        _fail(f"Invalid {label}")
    return value


def audit(text):
    if type(text) is not str:
        _fail("log text must be a string")
    if "\r" in text or "\x00" in text:
        _fail("log must use LF line endings without NUL bytes")
    pending = None  # [result, iteration, sst_counted]
    passed = 0
    rejected = 0
    retries = 0
    committed = []
    v86_checks = 0
    events = []
    last_trial_iteration = 0

    def count_pass():
        nonlocal passed
        if pending is not None and not pending[2]:
            passed += 1
            pending[2] = True

    for lineno, line in enumerate(text.splitlines(), 1):
        if len(line) > _MAX_LINE_CHARS:
            _fail(f"line {lineno} exceeds the {_MAX_LINE_CHARS}-character bound")
        marker = next((m for m in _MARKERS if m in line), None)
        if marker is None:
            continue
        if marker == "BFS_EARLY_FIELD_TRIAL_V87":
            match = _TRIAL_RE.match(line)
            if match is None:
                _fail(f"malformed BFS_EARLY_FIELD_TRIAL_V87 line {lineno}")
            iteration = int(match.group(1))
            continue_sst = match.group(2)
            ratio = _finite_nonnegative(match.group(3), "velocity ratio")
            reason, qualified = match.group(5), match.group(6)
            if iteration < 1 or iteration < last_trial_iteration:
                _fail("V87 trial iterations must be >= 1 and nondecreasing")
            if qualified != "0":
                _fail("Invalid or falsely certified V87 trial")
            if continue_sst == "0":
                if ratio <= _SPEED_RATIO_LIMIT or reason != "velocity_envelope":
                    _fail("Incoherent rejected velocity trial")
                result = "rejected"
            else:
                if ratio > _SPEED_RATIO_LIMIT:
                    _fail("Unsafe pre-SST velocity accepted")
                if reason != "velocity_preflight_only_not_certified":
                    _fail("Incoherent accepted velocity trial")
                result = "passed"
            if pending is not None:
                # A passed trial of an earlier iteration is resolved by
                # reaching the next iteration (its rollback, if any, would
                # have been printed); a rejected trial never is.
                if pending[0] != "passed" or iteration <= pending[1]:
                    _fail(f"Previous early trial never completed before line {lineno}")
                count_pass()
            if committed and iteration <= committed[-1]:
                _fail("V87 trial for an already committed iteration")
            last_trial_iteration = iteration
            pending = [result, iteration, False]
            events.append(
                {
                    "line": lineno,
                    "iteration": iteration,
                    "result": result,
                    "speed_ratio": ratio,
                }
            )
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
            if phase != _SST_BEGIN_INDEX:
                continue
            iteration, budget = int(match.group(1)), int(match.group(2))
            if budget < 1 or _finite_nonnegative(match.group(3), "SST target") == 0:
                _fail("Invalid SST transport budget/target")
            if pending is None or pending[1] != iteration:
                _fail("SST began without a V87 preflight for its iteration")
            if pending[0] != "passed":
                _fail("SST ran after rejected V87 preflight")
            if pending[2]:
                _fail("Duplicate SST transport begin for one V87 trial")
            count_pass()
        elif marker == "CFDX nonlinear iteration":
            match = _ROLLBACK_RE.match(line)
            if match is None:
                _fail(f"malformed nonlinear rollback line {lineno}")
            iteration, retry = int(match.group(1)), int(match.group(2))
            if iteration < 1 or retry < 1:
                _fail("Invalid nonlinear rollback iteration/retry")
            for token in (match.group(3), match.group(4)):
                if _finite_nonnegative(token, "rollback relaxation") == 0:
                    _fail("Invalid nonlinear rollback relaxation")
            if pending is not None:
                if pending[1] != iteration:
                    _fail("Nonlinear rollback for another iteration than the trial")
                if pending[0] == "rejected":
                    if match.group(5) != "V87 pre-SST screen: velocity_envelope":
                        _fail(
                            "Missing immediate nonlinear rollback after "
                            "preflight rejection"
                        )
                    rejected += 1
                pending = None
            retries += 1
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
            within = ratio <= _SPEED_RATIO_LIMIT and k_fraction <= _K_FRACTION_LIMIT
            expected_reason = (
                "provisional_step_within_field_trust_region"
                if within
                else "velocity_envelope"
                if ratio > _SPEED_RATIO_LIMIT
                else "turbulent_energy_envelope"
            )
            if accepted != ("1" if within else "0") or reason != expected_reason:
                _fail("Incoherent V86 field trust trial")
            if pending is not None:
                if pending[0] != "passed" or pending[1] != iteration:
                    _fail("Post-SST V86 check without a passed V87 preflight")
                count_pass()
                pending = None
            v86_checks += 1
        else:  # GLOBAL_PROGRESS_COMMITTED_V85
            match = _COMMIT_RE.match(line)
            if match is None:
                _fail(f"malformed GLOBAL_PROGRESS_COMMITTED_V85 line {lineno}")
            iteration, committed_count = int(match.group(1)), int(match.group(2))
            for token in match.groups()[2:8]:
                _finite_nonnegative(token, "committed-state residual")
            if match.group(9) != "0" or match.group(10) != "0":
                _fail("False final certificate in provisional V85 progress")
            expected = len(committed) + 1
            if iteration != expected or committed_count != expected:
                _fail(
                    "Committed iterations must be contiguous from 1 with "
                    f"iteration == committed (got iteration={iteration} "
                    f"committed={committed_count}, expected {expected})"
                )
            if pending is not None:
                if pending[0] != "passed" or pending[1] != iteration:
                    _fail("Commit without a passed V87 preflight for its iteration")
                count_pass()
                pending = None
            committed.append(iteration)
    if not events:
        _fail("no V87 early trial evidence found")
    # Timed-out logs may end after preflight on an unfinished SST solve;
    # this may not be falsely labelled a pass. Record as incomplete.
    return {
        "schema": "CFDX-V87-PRESST-EVIDENCE/1",
        "early_trials": len(events),
        "early_rejections_with_rollback": rejected,
        "early_passes_to_sst": passed,
        "incomplete_last_preflight": pending is not None,
        "nonlinear_retries": retries,
        "post_sst_v86_checks": v86_checks,
        "committed_iterations": committed,
        "all_committed_provisional": True,
        "physical_convergence_certified": False,
        "events": events,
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
    if not parent.is_dir():
        _fail(f"output directory does not exist: {parent}")
    fd, temporary = tempfile.mkstemp(dir=parent, prefix=".v87-audit-")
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
    parser.add_argument("native_stderr", type=Path)
    parser.add_argument("--output", type=Path)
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
        data = _snapshot(args.native_stderr)
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise ValueError("log is not valid UTF-8") from exc
        if text and not text.endswith("\n"):
            _fail("log must end with a newline")
        payload = json.dumps(audit(text), indent=2)
        if args.output:
            _publish(args.output, payload, args.native_stderr)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(payload)
    return 0


if __name__ == "__main__":
    sys.exit(main())
