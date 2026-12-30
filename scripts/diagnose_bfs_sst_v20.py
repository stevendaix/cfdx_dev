"""BFS SST iteration forensic comparison, with fail-closed qualification.

The log may contain V19 convergence records or optional V20 row budgets.
This tool reports numerical evidence; it NEVER certifies NASA observables.

The producer (``sst_solver.h``) emits ``SST_ASSEMBLY_V20`` records with
canonical signed budgets, a 0/1 ``constrained`` flag and a trailing
``qualified=0``; ``steady_incompressible_solver.h`` emits
``GLOBAL_NONLINEAR_COMMITTED_V13`` records with non-negative merits
(including ``nut_closure``), a 0/1 ``converged`` flag and a trailing
``qualified=0`` -- the same contract the hardened V21 diagnostic
pre-validates before delegating here. Corrupt or forged evidence is
refused instead of reinterpreted: duplicate keys must not let a later
value hide an earlier claim, and coerced numbers (underscores, ``01``
flags, underflow of a budget or merit to zero) are not evidence.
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

from diagnose_bfs_sst_v26 import kv

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_PATH_CHARS = 4096
_MAX_ROWS = 1_000_000
_MAX_ITERATION = 10_000_000
_MAX_CELL = 100_000_000

_ASSEMBLY_MARKER = "SST_ASSEMBLY_V20"
_COMMITTED_MARKER = "GLOBAL_NONLINEAR_COMMITTED_V13"
_MARKERS = (_ASSEMBLY_MARKER, _COMMITTED_MARKER)
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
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
        raise ValueError(f"missing, malformed or nonfinite V20 key: {key}")
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"V20 key overflows a double: {key}")
    if value == 0.0 and any(char in "123456789" for char in raw):
        raise ValueError(f"V20 key underflows to zero: {key}")
    return value + 0.0  # normalize -0.0


def _nonnegative(row: dict[str, str], key: str) -> float:
    value = _number(row, key)
    if value < 0:
        raise ValueError(f"negative V20 diagnostic: {key}")
    return value


def _flag(row: dict[str, str], key: str) -> int:
    raw = row.get(key)
    if raw not in ("0", "1"):
        raise ValueError(f"V20 flag must be exactly 0 or 1: {key}")
    return int(raw)


def _count(row: dict[str, str], key: str, maximum: int) -> int:
    raw = row.get(key)
    if raw is None or not _INTEGER.fullmatch(raw) or len(raw) > 16:
        raise ValueError(f"missing or malformed V20 count: {key}")
    value = int(raw)
    if value > maximum:
        raise ValueError(f"V20 count out of bounds: {key}")
    return value


def _iteration(row: dict[str, str]) -> int:
    iteration = _count(row, "iteration", _MAX_ITERATION)
    if iteration < 1:
        raise ValueError("record iteration out of bounds")
    return iteration


def _check_sentinels(row: dict[str, str]) -> None:
    for key in ("qualified", "qualified_bfs"):
        if row.get(key) not in (None, "0"):
            raise ValueError("diagnostic row must never assert qualification")
    if row.get("qualified") != "0":
        raise ValueError("diagnostic row must never assert BFS certification")


def _assembly_record(row: dict[str, str]) -> dict:
    _check_sentinels(row)
    if row.get("field") not in ("k", "omega"):
        raise ValueError("invalid SST row identifier")
    record = {
        "iteration": _iteration(row),
        "field": row["field"],
        "cell": _count(row, "cell", _MAX_CELL),
    }
    for key in _ASSEMBLY_BUDGETS:
        record[key] = _number(row, key)  # signed budgets, canonical and finite
    _flag(row, "constrained")
    return record


def _committed_record(row: dict[str, str]) -> dict:
    _check_sentinels(row)
    record = {"iteration": _iteration(row)}
    for key in _COMMITTED_MERITS:
        value = _nonnegative(row, key)
        if key != "nut_closure":  # validated, not part of the nominal report
            record[key] = value
    record["converged"] = _flag(row, "converged")
    return record


def analyze(text: str) -> dict:
    if type(text) is not str:
        raise ValueError("log must be text")
    records: list[dict] = []
    committed: list[dict] = []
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
        if marker == _ASSEMBLY_MARKER:
            records.append(_assembly_record(row))
        else:
            state = _committed_record(row)
            if committed and state["iteration"] <= committed[-1]["iteration"]:
                raise ValueError("nonmonotone committed iterations")
            committed.append(state)
    return {
        "schema": "CFDX-BFS-SST-V20",
        "row_budgets": records,
        "committed_states": committed,
        "three_state_contraction_proved": False,
        "driver_seegmiller_qualified": False,
        "reason": "Independent global physical and NASA qualification required",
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
