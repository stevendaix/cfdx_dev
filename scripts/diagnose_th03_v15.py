#!/usr/bin/env python3
"""V15 SST non-convergence audit: matrix residual arithmetic, wall and step merit.

Observational only. Never infers TH-03 physical qualification from inner solver
acceptance, a y+ proxy, or a reduction in one nonlinear merit function.

Fail-closed like the rest of the TH-03 family: the log is read once, as a
bounded regular file, and the exact same bytes are handed to the V14
diagnostic (through a private snapshot) and parsed here, so the two sections
can never describe different states of a changing file. Producer records
(``SST_TRANSPORT_DIAGNOSTIC``, ``SST_WALL_DISCRETE_AUDIT``,
``SST_NONLINEAR_LINESEARCH``) must be canonical ``key=value`` evidence:
duplicate keys, coerced numbers (underscores, unicode digits, ``inf``),
negative residuals/gaps/merits, fractional iterations, non-boolean gates and
``qualified=1`` claims are refused or reported as contract failures instead of
being silently skipped or reinterpreted. The JSON report is strict and the
output file is created exclusively, never overwriting existing evidence.
"""

from __future__ import annotations

import argparse
import io
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

from scripts.diagnose_th03_v14 import analyse as analyse_v14

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_PATH_CHARS = 4096
_MAX_ROWS = 1_000_000
_MAX_LINE_CHARS = 16_384
_MAX_FIELDS = 128
_MAX_VALUE_CHARS = 256
_MAX_ITERATION = 10_000_000

_MARKERS = (
    "SST_TRANSPORT_DIAGNOSTIC",
    "SST_WALL_DISCRETE_AUDIT",
    "SST_NONLINEAR_LINESEARCH",
)
# Fields only the V15-era producer emits together; a transport row carrying
# none of them is a legacy V14 row and carries no precision evidence.
_PRECISION_FIELDS = (
    "k_local_compensated",
    "omega_local_compensated",
    "k_local_roundoff_gap",
    "omega_local_roundoff_gap",
    "compensated_gate",
)
_KEY = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
# Canonical producer numbers: plain or scientific decimal, no sign-plus, no
# leading zeros, no underscores/unicode digits (float() would coerce those).
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
_INTEGER = re.compile(r"-?(?:0|[1-9][0-9]*)")


def _checked_path(path: object, label: str = "path") -> str:
    if isinstance(path, (str, os.PathLike)):
        text = os.fspath(path)
        if type(text) is not str:
            raise ValueError(f"{label} must be a text path")
    else:
        raise TypeError(f"{label} must be a path")
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError(f"{label} must be a bounded non-empty path")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in text):
        raise ValueError(f"{label} must not contain control characters")
    return text


def _checked_positive(value: object, label: str) -> float:
    if type(value) not in (int, float):
        raise ValueError(f"{label} must be a finite positive number")
    try:
        result = float(value)
    except OverflowError:
        raise ValueError(f"{label} must be a finite positive number") from None
    if not math.isfinite(result) or result <= 0:
        raise ValueError(f"{label} must be a finite positive number")
    return result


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


def _write_exclusive(path: str, payload: bytes) -> None:
    try:
        fd = os.open(
            path,
            os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NONBLOCK", 0),
            0o666,
        )
    except OSError as exc:
        raise ValueError(
            f"cannot create output {path}: {exc.strerror or exc}"
        ) from None
    try:
        view = memoryview(payload)
        while view:
            written = os.write(fd, view)
            view = view[written:]
        os.fsync(fd)
    finally:
        os.close(fd)


def _parse_row(line: str, marker: str) -> dict[str, str]:
    if len(line) > _MAX_LINE_CHARS:
        raise ValueError(f"{marker} record exceeds the line-length cap")
    tokens = line[len(marker) :].split()
    if not tokens:
        raise ValueError(f"{marker} record carries no fields")
    if len(tokens) > _MAX_FIELDS:
        raise ValueError(f"{marker} record exceeds the field cap")
    row: dict[str, str] = {}
    for token in tokens:
        key, separator, value = token.partition("=")
        if (
            not separator
            or not _KEY.fullmatch(key)
            or not value
            or len(value) > _MAX_VALUE_CHARS
            or any(ord(char) < 0x20 or ord(char) == 0x7F for char in value)
        ):
            raise ValueError(f"malformed {marker} field {token[:64]!r}")
        if key in row:
            raise ValueError(f"duplicate {marker} field {key}")
        row[key] = value
    return row


def _canonical_number(raw: str | None) -> float | None:
    """Finite producer number, or None if the token is not canonical."""
    if raw is None or not _NUMBER.fullmatch(raw):
        return None
    value = float(raw)
    if not math.isfinite(value):
        return None
    if value == 0.0 and any(char in "123456789" for char in raw):
        return None  # nonzero mantissa underflowed to zero: value lost
    return value


def _canonical_iteration(raw: str | None) -> int | None:
    if raw is None or not _INTEGER.fullmatch(raw) or len(raw) > 8:
        return None
    value = int(raw)
    return value if 1 <= value <= _MAX_ITERATION else None


def _precision_sample(row: dict[str, str]) -> dict | None:
    if not any(field in row for field in _PRECISION_FIELDS):
        return None  # Legacy V14 row: no V15 precision data to audit.
    iteration = _canonical_iteration(row.get("iteration"))
    values = {
        key: _canonical_number(row.get(key))
        for key in (
            "k_local_relative",
            "omega_local_relative",
            "k_local_compensated",
            "omega_local_compensated",
            "k_local_roundoff_gap",
            "omega_local_roundoff_gap",
        )
    }
    gate = row.get("compensated_gate")
    if (
        iteration is None
        or gate not in ("0", "1")
        or any(value is None or value < 0 for value in values.values())
    ):
        raise ValueError(
            "malformed SST_TRANSPORT_DIAGNOSTIC precision record: "
            "residuals and roundoff gaps are finite and non-negative, "
            "compensated_gate is 0 or 1, iteration is a positive integer"
        )
    return {
        "iteration": float(iteration),
        **values,
        "compensated_gate": float(gate),
    }


def _analyse_v14_snapshot(
    data: bytes,
    log_text: str,
    pressure_prefix: str | None,
    pressure_target: float,
) -> dict:
    """Run V14 on exactly the bytes already read, never a second read."""
    try:
        fd, snapshot = tempfile.mkstemp(prefix="cfdx-th03-v15-", suffix=".log")
    except OSError as exc:
        raise ValueError(f"cannot create log snapshot: {exc}") from None
    try:
        try:
            with os.fdopen(fd, "wb") as handle:
                handle.write(data)
        except OSError as exc:
            raise ValueError(f"cannot write log snapshot: {exc}") from None
        result = analyse_v14(
            Path(snapshot),
            Path(pressure_prefix) if pressure_prefix is not None else None,
            pressure_target,
        )
    finally:
        try:
            os.unlink(snapshot)
        except OSError:
            pass
    if not isinstance(result, dict):
        raise TypeError("V14 diagnostic did not return a report object")
    result["log"] = log_text
    return result


def analyse(
    log_path: Path,
    pressure_prefix: Path | None = None,
    pressure_target: float = 1e-11,
    sst_tolerance: float = 1e-8,
) -> dict:
    log_text = _checked_path(log_path, "log path")
    prefix_text = (
        _checked_path(pressure_prefix, "pressure prefix")
        if pressure_prefix is not None
        else None
    )
    target = _checked_positive(pressure_target, "pressure target")
    tolerance = _checked_positive(sst_tolerance, "SST tolerance")
    data = _read_bounded(log_text)
    # Lossy decode like V14: stray bytes outside producer records are noise,
    # but inside a record they make its tokens non-canonical and refused.
    text = data.decode("utf-8", errors="replace")

    precision_samples = 0
    last_precision_sample: dict | None = None
    wall_samples = 0
    last_wall_audit: dict[str, str] | None = None
    line_samples = 0
    accepted = 0
    rejected = 0
    invalid_lines: list[str] = []
    counts = dict.fromkeys(_MARKERS, 0)

    for line in io.StringIO(text):
        line = line.rstrip("\r\n")
        marker = next(
            (
                name
                for name in _MARKERS
                if line.startswith(name)
                and (len(line) == len(name) or line[len(name)].isspace())
            ),
            None,
        )
        if marker is None:
            continue
        counts[marker] += 1
        if counts[marker] > _MAX_ROWS:
            raise ValueError(f"too many {marker} records")
        row = _parse_row(line, marker)
        if marker == "SST_TRANSPORT_DIAGNOSTIC":
            sample = _precision_sample(row)
            if sample is None:
                continue
            gap = sample["k_local_roundoff_gap"]
            native = (
                sample["k_local_relative"] if not sample["compensated_gate"] else None
            )
            robust = sample["k_local_compensated"]
            # For native-gate traces, the maximum per-row gap is an upper
            # bound on the difference between the two maximum residuals.
            sample["roundoff_alone_cannot_explain_k_gate"] = (
                native is not None
                and native > tolerance
                and gap < native - tolerance
                and robust > tolerance
            )
            precision_samples += 1
            last_precision_sample = sample
        elif marker == "SST_WALL_DISCRETE_AUDIT":
            if row.get("qualified", "0") != "0":
                raise ValueError(
                    "SST_WALL_DISCRETE_AUDIT claims qualified=1; "
                    "the producer never qualifies a wall audit"
                )
            wall_samples += 1
            last_wall_audit = row
        else:
            line_samples += 1
            alpha = _canonical_number(row.get("alpha"))
            old = _canonical_number(row.get("old_merit"))
            new = _canonical_number(row.get("new_merit"))
            flag = row.get("accepted")
            if alpha is None or old is None or new is None or flag not in ("0", "1"):
                invalid_lines.append("missing-or-nonfinite")
                continue
            if (
                _canonical_iteration(row.get("iteration")) is None
                or old < 0
                or new < 0
                or row.get("qualified", "0") != "0"
            ):
                invalid_lines.append("invalid-line-search-sample")
                continue
            if flag == "1":
                accepted += 1
                if alpha <= 0 or alpha > 1 or new >= old:
                    invalid_lines.append("accepted-without-strict-reduction")
            else:
                rejected += 1
                if alpha != 0 or new != old:
                    invalid_lines.append("rejected-but-state-changed")

    result = _analyse_v14_snapshot(data, log_text, prefix_text, target)
    result["v15"] = {
        "status": "DIAGNOSTIC_ONLY_NOT_QUALIFIED",
        "precision_samples": precision_samples,
        "last_precision_sample": last_precision_sample,
        "wall_audit_samples": wall_samples,
        "last_wall_audit": last_wall_audit,
        "line_search_samples": line_samples,
        "line_search_accepted_samples": accepted,
        "line_search_rejected_samples": rejected,
        "line_search_contract_failures": invalid_lines,
        "sst_tolerance_unchanged": tolerance,
        "physical_qualification": "NOT_QUALIFIED",
    }
    try:
        json.dumps(result, allow_nan=False)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"diagnostic report is not strict JSON: {exc}") from None
    return result


def _cli_number(raw: str) -> float:
    value = _canonical_number(raw)
    if value is None:
        raise ValueError(f"invalid canonical number: {raw!r}")
    return value


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--log", required=True)
    parser.add_argument("--output")
    parser.add_argument("--sst-tolerance", default="1e-8")
    args = parser.parse_args(argv)
    try:
        log_text = _checked_path(args.log, "log path")
        output = (
            _checked_path(args.output, "output path")
            if args.output is not None
            else None
        )
        if output is not None and os.path.realpath(output) == os.path.realpath(
            log_text
        ):
            raise ValueError("output must not overwrite the log")
        result = analyse(Path(log_text), sst_tolerance=_cli_number(args.sst_tolerance))
        payload = (json.dumps(result, indent=2, allow_nan=False) + "\n").encode("utf-8")
        if output is not None:
            # Never overwrite: an existing output (including a symlink
            # target) is evidence, not a scratch file; the parent
            # directory must already exist.
            _write_exclusive(output, payload)
    except (TypeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(payload.decode("utf-8"), end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
