"""Fail-closed forensic verification of V50's *diagnostic* six-field vector.

All output is physical qualification = false, even for a closed native face
flux; a two-way equality of scalar and vector observables is NOT convergence.

Only exact producer records are counted, in producer order.  Per trial the
solver prints NATIVE_SIX_VECTOR_V50 then NATIVE_RC_ORACLE_V49 with the same
(iteration, retry) key: the V50 record is either closed=1 with the full
six-field set or closed=0 with a free-text ``reason=`` (the V49 record may
still be closed=1 when the V50 parity check threw, but a closed V50 vector
only exists inside the closed V49 branch).  Per iteration the optional
NATIVE_SIX_FINAL_GATE_V50 precedes NATIVE_SIX_COMMITTED_V50, which matches
the last closed trial of the iteration (the pending sample is never reset
by a later failed retry) and carries that trial's V49 carrier_flux_gap_l1
as flux_gap_l1, then GLOBAL_NONLINEAR_COMMITTED_V13 closes the iteration.
Merit is exactly max(U, continuity, k, omega); continuity is bounded by 2
(each face feeds at most two divergences).  The gate's eligible=1 also
requires the unprinted momentum_global_relative, so eligible=0 is never
contradicted by the printed merit/gap alone.  GLOBAL_NONLINEAR_COMMITTED_V13
merit also maxes the unprinted U_global component, so it may exceed every
printed component but must never hide one; its converged flag is the
production certificate's own claim and never qualifies this diagnostic.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import stat
import sys
from pathlib import Path
from typing import Any

MAX_LOG_BYTES = 64 * 1024 * 1024
MAX_LINE_CHARS = 1024 * 1024
MAX_RECORDS = 1_000_000
MAX_PATH_CHARS = 4096
MAX_ITERATION = 10_000_000
_FIXED_POINT_BUDGET = 96
_FIXED_POINT_TOLERANCE = 1e-10
_PRINT_SLACK = 2e-5
_TRIAL = "NATIVE_SIX_VECTOR_V50"
_ORACLE = "NATIVE_RC_ORACLE_V49"
_COMMITTED = "NATIVE_SIX_COMMITTED_V50"
_GATE = "NATIVE_SIX_FINAL_GATE_V50"
_PRODUCTION = "GLOBAL_NONLINEAR_COMMITTED_V13"
_MARKERS = (_TRIAL, _ORACLE, _COMMITTED, _GATE, _PRODUCTION)
_TRIAL_KEYS = (
    "iteration",
    "retry",
    "closed",
    "cells",
    "entries",
    "U",
    "continuity",
    "k",
    "omega",
    "merit",
    "worst_u",
    "worst_v",
    "worst_k",
    "worst_omega",
    "fingerprint",
    "parity",
    "same_native_flux",
    "experimental",
    "committed",
    "qualified",
)
_ORACLE_SUFFIX_KEYS = (
    "full_six_field_oracle_qualified",
    "physical_converged",
    "committed",
    "qualified",
)
_ORACLE_CLOSED_KEYS = (
    "iteration",
    "retry",
    "closed",
    "fixed_point_iterations",
    "fixed_point_defect",
    "repeated_same_state",
    "native_flux_scale_linf",
    "U",
    "continuity",
    "k",
    "omega",
    "carrier_flux_gap_l1",
    "carrier_flux_gap_linf",
    "worst_face",
    *_ORACLE_SUFFIX_KEYS,
)
_ORACLE_OPEN_KEYS = (
    "iteration",
    "retry",
    "closed",
    "fixed_point_iterations",
    "fixed_point_defect",
    "repeated_same_state",
    *_ORACLE_SUFFIX_KEYS,
)
_COMMITTED_KEYS = (
    "iteration",
    "cells",
    "entries",
    "fingerprint",
    "merit",
    "U",
    "continuity",
    "k",
    "omega",
    "flux_gap_l1",
    "committed",
    "physical_converged",
    "qualified",
)
_GATE_KEYS = (
    "iteration",
    "native_available",
    "eligible",
    "gap",
    "tolerance",
    "experimental",
    "qualified",
)
_PRODUCTION_COMPONENTS = ("U", "p_continuity", "k", "omega", "nut_closure")
_PRODUCTION_KEYS = (
    "iteration",
    *_PRODUCTION_COMPONENTS,
    "merit",
    "converged",
    "qualified",
)
_INT_RE = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_FLOAT_RE = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")
_TRIAL_FAILED_RE = re.compile(
    r"NATIVE_SIX_VECTOR_V50 iteration=(0|[1-9][0-9]*) retry=(0|[1-9][0-9]*) "
    r"closed=0 reason=(.+) experimental=1 committed=0 qualified=0\Z"
)
_ORACLE_FAILED_RE = re.compile(
    r"NATIVE_RC_ORACLE_V49 iteration=(0|[1-9][0-9]*) retry=(0|[1-9][0-9]*) "
    r"closed=0 reason=(.+) full_six_field_oracle_qualified=0 "
    r"physical_converged=0 committed=0 qualified=0\Z"
)


def _parse_record(line: str, marker: str, keys: tuple[str, ...]) -> dict[str, str]:
    parts = line.split(" ")
    if len(parts) != len(keys) + 1 or parts[0] != marker:
        raise ValueError("incomplete V50 evidence record")
    raw: dict[str, str] = {}
    for piece, key in zip(parts[1:], keys, strict=True):
        name, separator, value = piece.partition("=")
        if separator != "=" or name != key or "=" in value or not value:
            raise ValueError("incomplete V50 evidence record")
        raw[key] = value
    return raw


def _int_token(token: str, key: str, low: int, high: int) -> int:
    if len(token) > 20 or _INT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in V50 evidence")
    value = int(token)
    if not low <= value <= high:
        raise ValueError(f"invalid {key} in V50 evidence")
    return value


def _float_token(token: str, key: str) -> float:
    if len(token) > 40 or _FLOAT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in V50 evidence")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {key} in V50 evidence")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise ValueError(f"underflowing {key} in V50 evidence")
    if value < 0 or (value == 0.0 and token.startswith("-")):
        raise ValueError(f"invalid {key} in V50 evidence")
    return value + 0.0


def _check_reason(reason: str) -> None:
    if reason != reason.strip() or "  " in reason or "\t" in reason:
        raise ValueError("invalid V50 failure reason")


def _close(lhs: float, rhs: float) -> bool:
    return abs(lhs - rhs) <= 1e-9 * max(1.0, lhs, rhs)


def _parse_trial(line: str) -> dict[str, Any]:
    failed = _TRIAL_FAILED_RE.fullmatch(line)
    if failed is not None:
        _check_reason(failed.group(3))
        return {
            "iteration": _int_token(failed.group(1), "iteration", 1, MAX_ITERATION),
            "retry": _int_token(failed.group(2), "retry", 0, MAX_ITERATION),
            "closed": False,
        }
    raw = _parse_record(line, _TRIAL, _TRIAL_KEYS)
    if raw["closed"] != "1":
        raise ValueError("closed V50 shape without closed=1")
    if (
        raw["parity"] != "1"
        or raw["same_native_flux"] != "1"
        or raw["experimental"] != "1"
        or raw["committed"] != "0"
        or raw["qualified"] != "0"
    ):
        raise ValueError("false physical qualification or tentative commit")
    cells = _int_token(raw["cells"], "cells", 1, 10**12)
    entries = _int_token(raw["entries"], "entries", 1, 6 * 10**12)
    if entries != 6 * cells:
        raise ValueError("incomplete six-field vector")
    record: dict[str, Any] = {
        "iteration": _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION),
        "retry": _int_token(raw["retry"], "retry", 0, MAX_ITERATION),
        "closed": True,
        "cells": cells,
        "entries": entries,
        "fingerprint": _int_token(raw["fingerprint"], "fingerprint", 0, 2**64 - 1),
    }
    for key in ("worst_u", "worst_v", "worst_k", "worst_omega"):
        _int_token(raw[key], key, 0, cells - 1)
    for key in ("U", "continuity", "k", "omega", "merit"):
        record[key] = _float_token(raw[key], key)
    if record["continuity"] > 2.0 * (1 + 1e-9):
        raise ValueError("V50 continuity above its relative bound")
    if not _close(
        record["merit"],
        max(record[key] for key in ("U", "continuity", "k", "omega")),
    ):
        raise ValueError("invalid six-field merit")
    return record


def _parse_oracle(line: str) -> dict[str, Any]:
    failed = _ORACLE_FAILED_RE.fullmatch(line)
    if failed is not None:
        _check_reason(failed.group(3))
        return {
            "iteration": _int_token(failed.group(1), "iteration", 1, MAX_ITERATION),
            "retry": _int_token(failed.group(2), "retry", 0, MAX_ITERATION),
            "closed": False,
        }
    parts = line.split(" ")
    if len(parts) == len(_ORACLE_CLOSED_KEYS) + 1:
        raw = _parse_record(line, _ORACLE, _ORACLE_CLOSED_KEYS)
        if raw["closed"] != "1":
            raise ValueError("closed V49 shape without closed=1")
    elif len(parts) == len(_ORACLE_OPEN_KEYS) + 1:
        raw = _parse_record(line, _ORACLE, _ORACLE_OPEN_KEYS)
        if raw["closed"] != "0":
            raise ValueError("open V49 shape without closed=0")
    else:
        raise ValueError("incomplete V50 evidence record")
    if any(raw[key] != "0" for key in _ORACLE_SUFFIX_KEYS):
        raise ValueError("false physical qualification or tentative commit")
    record: dict[str, Any] = {
        "iteration": _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION),
        "retry": _int_token(raw["retry"], "retry", 0, MAX_ITERATION),
        "closed": raw["closed"] == "1",
    }
    if raw["repeated_same_state"] not in ("0", "1"):
        raise ValueError("missing or invalid same-state repeat flag")
    iterations = _int_token(
        raw["fixed_point_iterations"],
        "fixed_point_iterations",
        1,
        _FIXED_POINT_BUDGET,
    )
    defect = _float_token(raw["fixed_point_defect"], "fixed_point_defect")
    if defect > 2.0 * (1 + 1e-9):
        raise ValueError("V49 defect above its relative bound")
    if record["closed"]:
        if defect > _FIXED_POINT_TOLERANCE * (1 + 1e-9):
            raise ValueError("V49 false fixed-point convergence certificate")
        scale = _float_token(raw["native_flux_scale_linf"], "native_flux_scale_linf")
        for key in ("U", "continuity", "k", "omega"):
            record[key] = _float_token(raw[key], key)
        if record["continuity"] > 2.0 * (1 + 1e-9) or (
            scale == 0.0 and record["continuity"]
        ):
            raise ValueError("V49 continuity contradicts its flux scale")
        record["carrier_flux_gap_l1"] = _float_token(
            raw["carrier_flux_gap_l1"], "carrier_flux_gap_l1"
        )
        gap_linf = _float_token(raw["carrier_flux_gap_linf"], "carrier_flux_gap_linf")
        worst_face = _int_token(raw["worst_face"], "worst_face", 0, 10**15)
        if gap_linf == 0.0 and (record["carrier_flux_gap_l1"] != 0.0 or worst_face):
            raise ValueError("V49 carrier gap contradicts its worst face")
    elif iterations != _FIXED_POINT_BUDGET or (
        defect <= _FIXED_POINT_TOLERANCE * (1 - 1e-9)
    ):
        # The producer only prints this shape once the whole fixed-point
        # budget is spent without closing.
        raise ValueError("open V49 record contradicts the fixed point")
    return record


def verify(text: str, *, min_closed: int = 1, min_commits: int = 1) -> dict[str, Any]:
    for name, budget in (("min_closed", min_closed), ("min_commits", min_commits)):
        if type(budget) is not int or not 0 <= budget <= MAX_ITERATION:
            raise ValueError(f"invalid {name} argument")
    if type(text) is not str:
        raise ValueError("invalid V50 log argument")
    if len(text) > MAX_LOG_BYTES or "\x00" in text or "\r" in text:
        raise ValueError("V50 log is oversized or holds NUL/CR bytes")
    lines = text.split("\n")
    if len(lines) > 2 * MAX_RECORDS + 1 or any(
        len(line) > MAX_LINE_CHARS for line in lines
    ):
        raise ValueError("V50 log holds too many or overlong lines")

    trials = 0
    closed = 0
    cells_seen: int | None = None
    pending_trial: dict[str, Any] | None = None
    last_trial_key: tuple[int, int] | None = None
    open_iteration: int | None = None
    last_closed: dict[int, dict[str, Any]] = {}
    gates: dict[int, dict[str, Any]] = {}
    commits: dict[int, dict[str, Any]] = {}
    production: dict[int, dict[str, Any]] = {}
    gate_tolerance: float | None = None
    records = 0

    def check_cells(cells: int) -> None:
        nonlocal cells_seen
        if cells_seen is None:
            cells_seen = cells
        elif cells != cells_seen:
            raise ValueError("V50 cell count changed within one log")

    for line in lines:
        present = [marker for marker in _MARKERS if marker in line]
        if not present:
            continue
        records += 1
        if records > MAX_RECORDS:
            raise ValueError("too many V50 evidence records")
        if len(present) != 1 or line.count(present[0]) != 1:
            raise ValueError("unanchored V50 evidence")
        marker = present[0]
        if not line.startswith(marker + " "):
            raise ValueError("unanchored V50 evidence")

        if marker == _TRIAL:
            if pending_trial is not None:
                raise ValueError("V50 trial without its V49 oracle record")
            trial = _parse_trial(line)
            key = (trial["iteration"], trial["retry"])
            if last_trial_key is not None and key <= last_trial_key:
                raise ValueError("V50 trial out of producer order")
            if open_iteration is None:
                open_iteration = trial["iteration"]
            elif trial["iteration"] != open_iteration:
                raise ValueError("V50 trial before previous iteration committed")
            if trial["iteration"] in gates or trial["iteration"] in commits:
                raise ValueError("V50 trial after its final gate or commit")
            last_trial_key = key
            pending_trial = trial
            trials += 1
            continue

        if marker == _ORACLE:
            if pending_trial is None:
                raise ValueError("V49 oracle record without its V50 trial")
            oracle = _parse_oracle(line)
            if (oracle["iteration"], oracle["retry"]) != (
                pending_trial["iteration"],
                pending_trial["retry"],
            ):
                raise ValueError("V50 trial unmatched to V49 native fixed point")
            if pending_trial["closed"]:
                if not oracle["closed"]:
                    raise ValueError("closed V50 vector without closed V49 flux")
                for key in ("U", "continuity", "k", "omega"):
                    if not _close(pending_trial[key], oracle[key]):
                        raise ValueError(f"scalar/vector {key} mismatch")
                check_cells(pending_trial["cells"])
                closed += 1
                last_closed[pending_trial["iteration"]] = {
                    **pending_trial,
                    "carrier_flux_gap_l1": oracle["carrier_flux_gap_l1"],
                }
            pending_trial = None
            continue

        if pending_trial is not None:
            raise ValueError("V50 trial without its V49 oracle record")

        if marker == _GATE:
            raw = _parse_record(line, _GATE, _GATE_KEYS)
            iteration = _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION)
            if iteration != open_iteration or iteration in gates:
                raise ValueError("native final-stop gate out of producer order")
            if iteration in commits:
                raise ValueError("native final-stop gate after its commit")
            if (
                raw["native_available"] != "1"
                or raw["eligible"] not in ("0", "1")
                or raw["experimental"] != "1"
                or raw["qualified"] != "0"
            ):
                raise ValueError("invalid native final-stop gate")
            tolerance = _float_token(raw["tolerance"], "tolerance")
            if tolerance <= 0:
                raise ValueError("invalid native final-stop gate")
            if gate_tolerance is None:
                gate_tolerance = tolerance
            elif abs(tolerance - gate_tolerance) > _PRINT_SLACK * max(
                tolerance, gate_tolerance
            ):
                raise ValueError("native final-stop tolerance changed within log")
            gates[iteration] = {
                "eligible": raw["eligible"] == "1",
                "gap": _float_token(raw["gap"], "gap"),
                "tolerance": tolerance,
            }
            continue

        if marker == _COMMITTED:
            raw = _parse_record(line, _COMMITTED, _COMMITTED_KEYS)
            iteration = _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION)
            if iteration != open_iteration or iteration in commits:
                raise ValueError("V50 commit out of producer order")
            if (
                raw["committed"] != "1"
                or raw["physical_converged"] != "0"
                or raw["qualified"] != "0"
            ):
                raise ValueError("invalid V50 commit certificate")
            trial = last_closed.get(iteration)
            if trial is None:
                raise ValueError("committed state does not have a closed native vector")
            record: dict[str, Any] = {
                "cells": _int_token(raw["cells"], "cells", 1, 10**12),
                "entries": _int_token(raw["entries"], "entries", 1, 6 * 10**12),
                "fingerprint": _int_token(
                    raw["fingerprint"], "fingerprint", 0, 2**64 - 1
                ),
            }
            for key in ("merit", "U", "continuity", "k", "omega", "flux_gap_l1"):
                record[key] = _float_token(raw[key], key)
            check_cells(record["cells"])
            for key in ("cells", "entries", "fingerprint"):
                if record[key] != trial[key]:
                    raise ValueError(
                        "committed fingerprint or shape differs from trial"
                    )
            for key in ("merit", "U", "continuity", "k", "omega"):
                if not _close(record[key], trial[key]):
                    raise ValueError("committed value differs from tentative state")
            if not _close(record["flux_gap_l1"], trial["carrier_flux_gap_l1"]):
                raise ValueError("committed flux gap differs from V49 carrier gap")
            commits[iteration] = record
            continue

        # GLOBAL_NONLINEAR_COMMITTED_V13 closes the iteration.
        raw = _parse_record(line, _PRODUCTION, _PRODUCTION_KEYS)
        iteration = _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION)
        if iteration != open_iteration or iteration in production:
            raise ValueError("production commit out of producer order")
        if raw["converged"] not in ("0", "1") or raw["qualified"] != "0":
            raise ValueError("production log falsely claims physical qualification")
        components = [_float_token(raw[key], key) for key in _PRODUCTION_COMPONENTS]
        record = {
            "merit": _float_token(raw["merit"], "merit"),
            "k": _float_token(raw["k"], "k"),
            "omega": _float_token(raw["omega"], "omega"),
        }
        if record["merit"] + 1e-12 < (1 - _PRINT_SLACK) * max(components):
            raise ValueError("global merit hides a physical component")
        production[iteration] = record
        open_iteration = None

    if pending_trial is not None:
        raise ValueError("V50 trial without its V49 oracle record")
    if not trials or not commits or not production:
        raise ValueError("missing trial/native/committed evidence")
    if set(commits) != set(production):
        raise ValueError("V50 commits do not match the production transactions")
    if gates and set(gates) != set(commits):
        raise ValueError("incomplete native final-stop instrumentation")
    if closed < min_closed or len(commits) < min_commits:
        raise ValueError("insufficient closed six-field evidence")

    rows = []
    for iteration in sorted(commits):
        commit = commits[iteration]
        if iteration in gates:
            gate = gates[iteration]
            if (
                abs(gate["gap"] - commit["flux_gap_l1"])
                > _PRINT_SLACK * max(gate["gap"], commit["flux_gap_l1"]) + 1e-15
            ):
                raise ValueError("native final-stop flux gap mismatch")
            # The unprinted dormant-momentum global check may only turn an
            # apparently eligible scalar merit into a rejection.
            if gate["eligible"] and (
                commit["merit"] > gate["tolerance"] * (1 + _PRINT_SLACK)
                or gate["gap"] > gate["tolerance"] * (1 + _PRINT_SLACK)
            ):
                raise ValueError("false native final-stop acceptance")
        rows.append(
            {
                "iteration": iteration,
                "native_merit": commit["merit"],
                "native_k": commit["k"],
                "native_omega": commit["omega"],
                "production_merit": production[iteration]["merit"],
                "production_k": production[iteration]["k"],
                "production_omega": production[iteration]["omega"],
                "fingerprint": commit["fingerprint"],
            }
        )
    return {
        "status": "DIAGNOSTIC_ONLY_PHYSICAL_UNQUALIFIED",
        "qualified": False,
        "closed_trials": closed,
        "all_trials": trials,
        "committed_outer_states": len(commits),
        "cells": commits[min(commits)]["cells"],
        "states": rows,
    }


def _clean_path(value: object, label: str) -> Path:
    if type(value) is str:
        text = value
    elif isinstance(value, os.PathLike):
        text = os.fspath(value)
        if type(text) is not str:
            raise ValueError(f"{label}: invalid path")
    else:
        raise ValueError(f"{label}: invalid path")
    if not text or len(text) > MAX_PATH_CHARS:
        raise ValueError(f"{label}: invalid path")
    if any(ord(char) < 32 or ord(char) == 127 for char in text):
        raise ValueError(f"{label}: invalid path")
    return Path(text)


def _read_log(path: Path) -> str:
    try:
        info = path.lstat()
    except OSError as exc:
        raise ValueError("missing or empty CFDX production log") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode) or not info.st_size:
        raise ValueError("missing or empty CFDX production log")
    if info.st_size > MAX_LOG_BYTES:
        raise ValueError(f"production log exceeds the {MAX_LOG_BYTES}-byte bound")
    descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    chunks: list[bytes] = []
    total = 0
    try:
        opened = os.fstat(descriptor)
        if (
            not stat.S_ISREG(opened.st_mode)
            or opened.st_size > MAX_LOG_BYTES
            or (opened.st_dev, opened.st_ino) != (info.st_dev, info.st_ino)
        ):
            raise ValueError("production log must be a bounded regular file")
        while True:
            chunk = os.read(descriptor, min(1024 * 1024, MAX_LOG_BYTES + 1 - total))
            if not chunk:
                break
            total += len(chunk)
            if total > MAX_LOG_BYTES:
                raise ValueError("production log exceeds the size bound")
            chunks.append(chunk)
    finally:
        os.close(descriptor)
    if not total:
        raise ValueError("missing or empty CFDX production log")
    try:
        return b"".join(chunks).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("production log is not UTF-8 text") from exc


def _check_ancestors(path: Path, label: str) -> None:
    absolute = path if path.is_absolute() else Path.cwd() / path
    current = Path(absolute.anchor)
    for part in absolute.parts[1:-1]:
        current = current / part
        try:
            info = current.lstat()
        except FileNotFoundError:
            return
        except OSError as exc:
            raise ValueError(f"{label}: ancestor is not accessible") from exc
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
            raise ValueError(f"{label}: ancestor must be a real directory")


def _write_output(path: Path, inputs: list[Path], data: str) -> None:
    for input_path in inputs:
        if os.path.abspath(path) == os.path.abspath(input_path):
            raise ValueError("output must not overwrite an input log")
    if os.path.lexists(path):
        raise ValueError("output already exists; refusing to overwrite")
    _check_ancestors(path, "output")
    path.parent.mkdir(parents=True, exist_ok=True)
    _check_ancestors(path, "output")
    if os.path.lexists(path):
        raise ValueError("output already exists; refusing to overwrite")
    temporary = path.parent / f".{path.name}.tmp-{os.getpid()}"
    descriptor = os.open(
        temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644
    )
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
        os.link(temporary, path, follow_symlinks=False)
    finally:
        try:
            temporary.unlink()
        except OSError:
            pass


class _Parser(argparse.ArgumentParser):
    def error(self, message: str) -> None:
        raise ValueError(message)


def main(argv: list[str] | tuple[str, ...] | None = None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print("V50_NATIVE_SIX_ERROR: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--log", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--min-closed", default="1")
    parser.add_argument("--min-commits", default="1")
    try:
        seen: set[str] = set()
        for token in tokens:
            name = token.split("=", 1)[0]
            if name.startswith("--"):
                if name in seen:
                    raise ValueError(f"duplicate option {name}")
                seen.add(name)
        args = parser.parse_args(tokens)
        log_path = _clean_path(args.log, "log")
        output_path = _clean_path(args.output, "output")
        result = verify(
            _read_log(log_path),
            min_closed=_int_token(args.min_closed, "min-closed", 0, MAX_ITERATION),
            min_commits=_int_token(args.min_commits, "min-commits", 0, MAX_ITERATION),
        )
        payload = json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        _write_output(output_path, [log_path], payload)
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, OSError) as exc:
        print(f"V50_NATIVE_SIX_ERROR: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
