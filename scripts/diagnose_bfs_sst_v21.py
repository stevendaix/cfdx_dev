"""V21 BFS owner-cell synchronization audit, without physical certification.

Read-only parser for V19/V20/V21 logs. A vanishing owner-row gap proves only
that the 69 owner constraints in this captured SST iterate are satisfied;
it cannot certify interior k/omega transport nor global U/p convergence.

The producer (``sst_solver.h``) emits ``SST_OWNER_SYNC_V21`` records with
canonical numbers, a 0/1 ``line_accepted`` flag and a trailing
``qualified=0``; the final sync report is only populated for an accepted
step, so a rejected row reports ``owners=0`` with zero trial/final gaps,
and an accepted row with owners passed the producer's
``final_relative <= 64 * epsilon`` wall-target check (it throws
otherwise, so a larger reported value is forged evidence, not merely an
unstable projection). ``SST_WALL_OWNER_CONSTRAINT_V18`` records end in
``qualified=0`` and report a zero mismatch when no owner exists.
``SST_TRANSPORT_DIAGNOSTIC`` records carry the six non-negative
returned-state defects and worst cells among producer extras, with no
qualification sentinel. The inherited V20 records are validated before
delegation: ``SST_ASSEMBLY_V20`` signed budgets with a 0/1 ``constrained``
flag and ``qualified=0``, ``GLOBAL_NONLINEAR_COMMITTED_V13``
non-negative merits with a 0/1 ``converged`` flag and ``qualified=0``.
Corrupt or forged evidence is refused instead of reinterpreted:
duplicate keys must not let a later value hide an earlier claim, and
coerced numbers (underscores, ``01`` flags, underflow of
``final_relative`` to zero) are not evidence.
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

from diagnose_bfs_sst_v20 import analyze as analyze_v20
from diagnose_bfs_sst_v26 import kv

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_PATH_CHARS = 4096
_MAX_ROWS = 1_000_000
_MAX_ITERATION = 10_000_000
_MAX_CELL = 100_000_000

_OWNER_MARKER = "SST_OWNER_SYNC_V21"
_BOUNDARY_MARKER = "SST_WALL_OWNER_CONSTRAINT_V18"
_TRANSPORT_MARKER = "SST_TRANSPORT_DIAGNOSTIC"
_ASSEMBLY_MARKER = "SST_ASSEMBLY_V20"
_COMMITTED_MARKER = "GLOBAL_NONLINEAR_COMMITTED_V13"
_MARKERS = (
    _OWNER_MARKER,
    _BOUNDARY_MARKER,
    _TRANSPORT_MARKER,
    _ASSEMBLY_MARKER,
    _COMMITTED_MARKER,
)
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_OWNER_GAPS = ("initial_gap", "trial_gap", "final_gap", "final_relative")
_TRANSPORT_DEFECTS = (
    "k_returned_nonlinear_raw",
    "omega_returned_nonlinear_raw",
    "k_returned_row_scaled",
    "omega_returned_row_scaled",
    "k_local_relative",
    "omega_local_relative",
)
_ASSEMBLY_BUDGETS = (
    "convection",
    "diffusion",
    "production",
    "destruction",
    "cross",
    "balance",
    "closure_error",
    "source_identity",
)
_COMMITTED_MERITS = ("U", "p_continuity", "k", "omega", "nut_closure", "merit")


def _row(marker: str, line: str) -> dict[str, str]:
    # kv() strips the SST_JFNK_V22 marker; reuse its duplicate/junk checks
    # for these records under their own markers.
    return kv("SST_JFNK_V22" + line[len(marker) :])


def _number(row: dict[str, str], key: str) -> float:
    raw = row.get(key)
    if raw is None or not _NUMBER.fullmatch(raw):
        raise ValueError(f"missing, malformed or nonfinite V21 key: {key}")
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"V21 key overflows a double: {key}")
    if value == 0.0 and any(char in "123456789" for char in raw):
        raise ValueError(f"V21 key underflows to zero: {key}")
    return value + 0.0  # normalize -0.0


def _nonnegative(row: dict[str, str], key: str) -> float:
    value = _number(row, key)
    if value < 0:
        raise ValueError(f"negative V21 diagnostic: {key}")
    return value


def _flag(row: dict[str, str], key: str) -> int:
    raw = row.get(key)
    if raw not in ("0", "1"):
        raise ValueError(f"V21 flag must be exactly 0 or 1: {key}")
    return int(raw)


def _count(row: dict[str, str], key: str, maximum: int) -> int:
    raw = row.get(key)
    if raw is None or not _INTEGER.fullmatch(raw) or len(raw) > 16:
        raise ValueError(f"missing or malformed V21 count: {key}")
    value = int(raw)
    if value > maximum:
        raise ValueError(f"V21 count out of bounds: {key}")
    return value


def _iteration(row: dict[str, str]) -> int:
    iteration = _count(row, "iteration", _MAX_ITERATION)
    if iteration < 1:
        raise ValueError("record iteration out of bounds")
    return iteration


def _check_sentinels(row: dict[str, str], required: bool) -> None:
    for key in ("qualified", "qualified_bfs"):
        if row.get(key) not in (None, "0"):
            raise ValueError("diagnostic row must never assert qualification")
    if required and row.get("qualified") != "0":
        raise ValueError("diagnostic row must never assert BFS certification")


def _validate_owner(row: dict[str, str]) -> dict:
    _check_sentinels(row, required=True)
    record = {
        "iteration": _iteration(row),
        "owners": _count(row, "owners", _MAX_CELL),
    }
    for key in _OWNER_GAPS:
        record[key] = _nonnegative(row, key)
    record["worst_cell"] = _count(row, "worst_cell", _MAX_CELL)
    record["line_accepted"] = _flag(row, "line_accepted")
    if not record["line_accepted"]:
        # The final sync report is only populated for an accepted step;
        # a rejected row keeps the default owners/trial/final values.
        if (
            record["owners"]
            or record["trial_gap"]
            or record["final_gap"]
            or record["final_relative"]
        ):
            raise ValueError("rejected owner row carries a final sync report")
    elif not record["owners"]:
        # No owner constraints: raw and final sync reports are both zero.
        if any(record[key] for key in _OWNER_GAPS) or record["worst_cell"]:
            raise ValueError("ownerless row carries a non-zero owner gap")
    else:
        # The producer throws instead of emitting an accepted row whose
        # refreshed wall target moved beyond 64 * epsilon.
        if record["final_relative"] > 64 * sys.float_info.epsilon:
            raise ValueError("accepted owner row above the producer gate")
        if not record["final_gap"] and record["final_relative"]:
            raise ValueError("zero final gap with non-zero relative gap")
    return record


def _validate_boundary(row: dict[str, str]) -> dict:
    _check_sentinels(row, required=True)
    record = {
        "iteration": _iteration(row),
        "owners": _count(row, "owners", _MAX_CELL),
        "max_absolute_mismatch": _nonnegative(row, "max_absolute_mismatch"),
        "worst_cell": _count(row, "worst_cell", _MAX_CELL),
    }
    if not record["owners"] and (
        record["max_absolute_mismatch"] or record["worst_cell"]
    ):
        raise ValueError("ownerless audit row carries a non-zero mismatch")
    return record


def _validate_transport(row: dict[str, str]) -> dict:
    _check_sentinels(row, required=False)
    record = {"iteration": _iteration(row)}
    for key in _TRANSPORT_DEFECTS:
        record[key] = _nonnegative(row, key)
    record["k_local_worst_cell"] = _count(row, "k_local_worst_cell", _MAX_CELL)
    record["omega_local_worst_cell"] = _count(row, "omega_local_worst_cell", _MAX_CELL)
    return record


def _validate_assembly(row: dict[str, str]) -> None:
    _check_sentinels(row, required=True)
    _iteration(row)
    if row.get("field") not in ("k", "omega"):
        raise ValueError("invalid SST row identifier")
    _count(row, "cell", _MAX_CELL)
    for key in _ASSEMBLY_BUDGETS:
        _number(row, key)  # signed budgets, but canonical and finite
    _flag(row, "constrained")


def _validate_committed(row: dict[str, str]) -> None:
    _check_sentinels(row, required=True)
    _iteration(row)
    for key in _COMMITTED_MERITS:
        _nonnegative(row, key)
    _flag(row, "converged")


_VALIDATORS = {
    _ASSEMBLY_MARKER: _validate_assembly,
    _COMMITTED_MARKER: _validate_committed,
}


def analyze(text: str) -> dict:
    if type(text) is not str:
        raise ValueError("log must be text")
    owner = []
    boundary = []
    transport = []
    rows_seen = 0
    for line in text.splitlines():
        marker = next(
            (name for name in _MARKERS if line == name or line.startswith(name + " ")),
            None,
        )
        if marker is None:
            if any(name in line for name in _MARKERS):
                raise ValueError(f"unanchored diagnostic record {line[:64]!r}")
            continue
        rows_seen += 1
        if rows_seen > _MAX_ROWS:
            raise ValueError("too many diagnostic records")
        row = _row(marker, line)
        if marker == _OWNER_MARKER:
            owner.append(_validate_owner(row))
        elif marker == _BOUNDARY_MARKER:
            boundary.append(_validate_boundary(row))
        elif marker == _TRANSPORT_MARKER:
            transport.append(_validate_transport(row))
        else:
            _VALIDATORS[marker](row)
    parent = analyze_v20(text)
    stable = bool(owner) and all(
        item["owners"] > 0
        and item["line_accepted"] == 1
        and item["final_relative"] <= 64 * sys.float_info.epsilon
        for item in owner
    )
    # A successful wall projection MUST NOT turn a failed SST / BFS into a
    # passing physical qualification. Even an empty log remains unqualified.
    return {
        "schema": "CFDX-BFS-SST-V21",
        "owner_projection_stable": stable,
        "owner_sync": owner,
        "owner_residual": boundary,
        "transport": transport,
        "row_budgets": parent["row_budgets"],
        "committed_states": parent["committed_states"],
        "three_state_contraction_proved": False,
        "driver_seegmiller_qualified": False,
        "reason": "Wall constraint consistency is not global SST convergence or NASA qualification",
    }


def _checked_path(path: object) -> str:
    if isinstance(path, (str, os.PathLike)):
        text = os.fspath(path)
        if type(text) is not str:
            raise ValueError("log path must be a text path")
    else:
        raise TypeError("log path must be a path")
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError("log path must be a bounded non-empty path")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in text):
        raise ValueError("log path must not contain control characters")
    return text


def _read_bounded(path: str) -> bytes:
    try:
        fd = os.open(path, os.O_RDONLY | getattr(os, "O_NONBLOCK", 0))
    except OSError as exc:
        raise ValueError(f"cannot open {path}: {exc.strerror or exc}") from None
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{path} is not a regular file")
        if info.st_size > _MAX_LOG_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_LOG_BYTES}-byte cap")
        chunks: list[bytes] = []
        remaining = _MAX_LOG_BYTES + 1
        while remaining > 0:
            chunk = os.read(fd, min(1024 * 1024, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        data = b"".join(chunks)
        if len(data) > _MAX_LOG_BYTES:
            raise ValueError(f"{path} exceeds the {_MAX_LOG_BYTES}-byte cap")
        return data
    finally:
        os.close(fd)


def _read_log(path: str) -> str:
    try:
        return _read_bounded(path).decode("utf-8")
    except UnicodeDecodeError:
        raise ValueError("log is not valid UTF-8") from None


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:  # argparse already printed usage/help
        return exc.code if type(exc.code) is int else 2
    try:
        log_path = _checked_path(args.log)
        report = analyze(_read_log(log_path))
        rendered = json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False)
        rendered += "\n"
        output_path = _checked_path(args.output)
        for protected in (log_path, __file__):
            try:
                same = os.path.samefile(output_path, protected)
            except OSError:
                same = os.path.realpath(output_path) == os.path.realpath(protected)
            if same:
                raise ValueError("output would overwrite an input or the script")
        if os.path.islink(output_path) or (
            os.path.lexists(output_path) and not os.path.isfile(output_path)
        ):
            raise ValueError("output is not a regular file")
        Path(output_path).parent.mkdir(parents=True, exist_ok=True)
        Path(output_path).write_text(rendered, encoding="utf-8")
    except (TypeError, ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except BrokenPipeError:
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
