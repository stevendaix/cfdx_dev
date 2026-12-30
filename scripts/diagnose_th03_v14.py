#!/usr/bin/env python3
"""Reproducible, fail-closed TH-03 pressure and nonlinear SST diagnostic.

Never upgrades physical qualification: a pressure direct solution only audits
one linear system, while a single SST iteration cannot certify a steady flow.

Fail-closed like the rest of the TH-03 family: the log is read once, as a
bounded regular file. Producer records (``INCOMPRESSIBLE_ITER``,
``SST_TRANSPORT_DIAGNOSTIC``, ``SST_PROVISIONAL_OUTER``,
``SST_CERTIFIED_INNER``) must be canonical ``key=value`` evidence: duplicate
keys, coerced numbers (underscores, unicode digits, overflow), negative
residual norms, fractional iterations/cells/counts, unknown linear statuses
and ``qualified=1`` / ``physical_qualification`` claims are refused instead
of being silently skipped or reinterpreted. Absent fields stay ``None``
(legacy rows predate some fields, and V15 feeds such rows here) and a
producer ``inf``/``nan`` residual stays ``None`` so a failed run remains
analysable. Rejected-step and pressure-failure evidence must match the
canonical producer messages, not a substring anywhere in the log. The JSON
report is strict and the output file is created exclusively, never
overwriting existing evidence.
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
from pathlib import Path

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_PATH_CHARS = 4096
_MAX_ROWS = 1_000_000
_MAX_LINE_CHARS = 16_384
_MAX_FIELDS = 128
_MAX_VALUE_CHARS = 256
_MAX_INNER_ITERATION = 10_000_000
_MAX_OUTER_ITERATION = 1_000_000_000
_MAX_COUNT = 10**15

_MARKERS = (
    "INCOMPRESSIBLE_ITER",
    "SST_TRANSPORT_DIAGNOSTIC",
    "SST_PROVISIONAL_OUTER",
    "SST_CERTIFIED_INNER",
)
_LINEAR_STATUSES = (
    "converged",
    "max_iter_reached",
    "diverged",
    "not_applicable",
    "unknown",
)
_KEY = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
# Canonical producer numbers: plain or scientific decimal, no sign-plus, no
# leading zeros, no underscores/unicode digits (float() would coerce those).
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
_INTEGER = re.compile(r"-?(?:0|[1-9][0-9]*)")
# Canonical producer messages (steady_incompressible_solver.h,
# production_solver/main.cpp); a bare substring is not evidence.
_RETRY = re.compile(
    r"CFDX nonlinear iteration (0|[1-9][0-9]*) rejected; retry=(0|[1-9][0-9]*) "
)
_PRESSURE_FAILURE = re.compile(
    r"solve_steady_incompressible: pressure-correction solve did not converge "
    r"\(status=-?(?:0|[1-9][0-9]*), iterations=(?:0|[1-9][0-9]*), "
    r"residual=-?(?:[0-9]+\.[0-9]+(?:[eE][+-]?[0-9]+)?|inf|nan), "
    r"relative=-?(?:[0-9]+\.[0-9]+(?:[eE][+-]?[0-9]+)?|inf|nan)\)"
)
_CONVERGED = re.compile(r"Converged (?:YES|NO) Iterations (?:0|[1-9][0-9]{0,9})")
_TERMINAL_ERROR = "CFDX production solver error: "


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
            or "�" in value
            or any(ord(char) < 0x20 or ord(char) == 0x7F for char in value)
        ):
            raise ValueError(f"malformed {marker} field {token[:64]!r}")
        if key in row:
            raise ValueError(f"duplicate {marker} field {key}")
        row[key] = value
    return row


def _field_number(row: dict[str, str], field: str, marker: str) -> float | None:
    """Non-negative producer residual/norm, None if absent or non-finite.

    Every numeric field consumed here is a norm, a relative residual or a
    candidate residual: the producer cannot emit a negative one, so a
    negative or coerced token is corrupt evidence, not a value. A producer
    ``inf``/``nan`` (overflowed or never-updated residual) stays ``None``.
    """
    raw = row.get(field)
    if raw is None or raw in ("inf", "-inf", "nan", "-nan"):
        return None
    if not _NUMBER.fullmatch(raw):
        raise ValueError(f"malformed {marker} field {field}={raw[:64]!r}")
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"{marker} field {field} overflows a double: {raw[:64]!r}")
    if value == 0.0 and any(char in "123456789" for char in raw):
        raise ValueError(f"{marker} field {field} underflows to zero: {raw[:64]!r}")
    if value < 0:
        raise ValueError(f"{marker} field {field} is negative: {raw[:64]!r}")
    return value


def _field_integer(
    row: dict[str, str],
    field: str,
    marker: str,
    minimum: int,
    maximum: int,
) -> float | None:
    """Bounded producer integer (iteration/cell/count), as float for JSON."""
    raw = row.get(field)
    if raw is None:
        return None
    if not _INTEGER.fullmatch(raw) or len(raw) > 16:
        raise ValueError(f"malformed {marker} field {field}={raw[:64]!r}")
    value = int(raw)
    if not minimum <= value <= maximum:
        raise ValueError(
            f"{marker} field {field}={raw[:64]!r} outside [{minimum}, {maximum}]"
        )
    return float(value)


def _field_status(row: dict[str, str], field: str, marker: str) -> str | None:
    raw = row.get(field)
    if raw is not None and raw not in _LINEAR_STATUSES:
        raise ValueError(f"unknown {marker} field {field}={raw[:64]!r}")
    return raw


def _validate_pressure_row(row: dict[str, str]) -> None:
    marker = "INCOMPRESSIBLE_ITER"
    _field_integer(row, "iter", marker, 1, _MAX_OUTER_ITERATION)
    _field_number(row, "pressure_relative_residual", marker)
    _field_number(row, "continuity_normalized", marker)


def _validate_transport_row(row: dict[str, str]) -> None:
    marker = "SST_TRANSPORT_DIAGNOSTIC"
    _field_integer(row, "iteration", marker, 1, _MAX_INNER_ITERATION)
    for field in (
        "k_returned_nonlinear_raw",
        "omega_returned_nonlinear_raw",
        "k_local_relative",
        "omega_local_relative",
        "k_linear_relative_before_relaxation",
        "k_linear_relative_after_relaxation",
        "omega_linear_relative_before_relaxation",
        "omega_linear_relative_after_relaxation",
    ):
        _field_number(row, field, marker)
    for field in (
        "k_local_worst_cell",
        "omega_local_worst_cell",
        "floor_k",
        "floor_omega",
        "finite_events",
    ):
        _field_integer(row, field, marker, 0, _MAX_COUNT)
    _field_status(row, "k_linear_status", marker)
    _field_status(row, "omega_linear_status", marker)


def _validate_provisional_row(row: dict[str, str]) -> None:
    marker = "SST_PROVISIONAL_OUTER"
    _field_integer(row, "iteration", marker, 1, _MAX_OUTER_ITERATION)
    _field_integer(row, "inner_iterations", marker, 0, _MAX_INNER_ITERATION)
    _field_number(row, "k_candidate_residual", marker)
    _field_number(row, "omega_candidate_residual", marker)
    qualified = row.get("qualified")
    if qualified is not None and qualified != "0":
        raise ValueError(
            "SST_PROVISIONAL_OUTER claims qualified!=0; "
            "the producer never qualifies a provisional step"
        )


def _validate_certified_row(row: dict[str, str]) -> None:
    marker = "SST_CERTIFIED_INNER"
    _field_integer(row, "iteration", marker, 1, _MAX_INNER_ITERATION)
    for field in (
        "k_nonlinear_raw",
        "omega_nonlinear_raw",
        "k_local_relative",
        "omega_local_relative",
    ):
        _field_number(row, field, marker)
    _field_status(row, "k_linear_status", marker)
    _field_status(row, "omega_linear_status", marker)
    qualification = row.get("physical_qualification")
    if qualification is not None and qualification != "NOT_QUALIFIED":
        raise ValueError(
            "SST_CERTIFIED_INNER claims physical qualification; "
            "the producer only ever emits NOT_QUALIFIED"
        )


_VALIDATORS = {
    "INCOMPRESSIBLE_ITER": _validate_pressure_row,
    "SST_TRANSPORT_DIAGNOSTIC": _validate_transport_row,
    "SST_PROVISIONAL_OUTER": _validate_provisional_row,
    "SST_CERTIFIED_INNER": _validate_certified_row,
}


def _checked_terminal_line(line: str) -> str:
    if (
        len(line) > _MAX_LINE_CHARS
        or "�" in line
        or any(ord(char) < 0x20 or ord(char) == 0x7F for char in line)
    ):
        raise ValueError("solver terminal message is malformed or oversized")
    if line.startswith("Converged ") and not _CONVERGED.fullmatch(line):
        raise ValueError(f"malformed solver terminal message {line[:64]!r}")
    return line


def analyse(
    log_path: Path, pressure_prefix: Path | None = None, pressure_target: float = 1e-11
) -> dict:
    log_text = _checked_path(log_path, "log path")
    prefix_text = (
        _checked_path(pressure_prefix, "pressure prefix")
        if pressure_prefix is not None
        else None
    )
    target = _checked_positive(pressure_target, "pressure target")
    data = _read_bounded(log_text)
    # Lossy decode like V15: stray bytes outside producer records are noise,
    # but inside a record they make its tokens non-canonical and refused.
    log = data.decode("utf-8", errors="replace")

    rows: dict[str, list[dict[str, str]]] = {marker: [] for marker in _MARKERS}
    retry_count = 0
    linear_failed = False
    status_line: str | None = None
    for raw_line in io.StringIO(log):
        line = raw_line.rstrip("\r\n")
        marker = next(
            (
                name
                for name in _MARKERS
                if line.startswith(name)
                and (len(line) == len(name) or line[len(name)].isspace())
            ),
            None,
        )
        if marker is not None:
            if len(rows[marker]) >= _MAX_ROWS:
                raise ValueError(f"too many {marker} records")
            row = _parse_row(line, marker)
            _VALIDATORS[marker](row)
            rows[marker].append(row)
            continue
        if line.startswith("CFDX nonlinear iteration "):
            match = _RETRY.match(line)
            if (
                match is None
                or len(line) > _MAX_LINE_CHARS
                or "�" in line
                or any(ord(char) < 0x20 or ord(char) == 0x7F for char in line)
                or not 1 <= int(match.group(1)) <= _MAX_OUTER_ITERATION
                or not 1 <= int(match.group(2)) <= _MAX_OUTER_ITERATION
            ):
                raise ValueError(f"malformed rejected-step record {line[:64]!r}")
            retry_count += 1
        if _PRESSURE_FAILURE.search(line):
            linear_failed = True
        if line.startswith(("Converged ", _TERMINAL_ERROR)):
            status_line = _checked_terminal_line(line)

    pressure_rows = rows["INCOMPRESSIBLE_ITER"]
    picard_rows = rows["SST_TRANSPORT_DIAGNOSTIC"]
    provisional = rows["SST_PROVISIONAL_OUTER"]
    certified_inner = rows["SST_CERTIFIED_INNER"]
    if not (
        pressure_rows
        or picard_rows
        or provisional
        or certified_inner
        or linear_failed
        or prefix_text
    ):
        raise ValueError("no CFDX TH-03 diagnostic evidence in log")
    result: dict = {
        "status": "DIAGNOSTIC_ONLY_NOT_QUALIFIED",
        "log": log_text,
        "solver_terminal_message": status_line,
        "pressure": {
            "iterations_reaching_carrier": len(pressure_rows),
            "direct_pressure_gate_failure": linear_failed,
            "last_pressure_relative_residual": _field_number(
                pressure_rows[-1],
                "pressure_relative_residual",
                "INCOMPRESSIBLE_ITER",
            )
            if pressure_rows
            else None,
            "last_continuity_normalized": _field_number(
                pressure_rows[-1], "continuity_normalized", "INCOMPRESSIBLE_ITER"
            )
            if pressure_rows
            else None,
        },
        "sst": {
            "certified_inner_steps": len(certified_inner),
            "last_certified_inner": certified_inner[-1] if certified_inner else None,
            "picard_samples": len(picard_rows),
            "provisional_outer_steps": len(provisional),
            "all_provisional_steps_unqualified": bool(provisional)
            and all(row.get("qualified") == "0" for row in provisional),
            "rejected_outer_attempts": retry_count,
            "last_nonlinear_sample": {},
            "last_linear_contract": {},
        },
    }
    if picard_rows:
        last = picard_rows[-1]
        marker = "SST_TRANSPORT_DIAGNOSTIC"
        result["sst"]["last_nonlinear_sample"] = {
            "iteration": _field_integer(
                last, "iteration", marker, 1, _MAX_INNER_ITERATION
            ),
            **{
                key: _field_number(last, key, marker)
                for key in (
                    "k_returned_nonlinear_raw",
                    "omega_returned_nonlinear_raw",
                    "k_local_relative",
                    "omega_local_relative",
                )
            },
            **{
                key: _field_integer(last, key, marker, 0, _MAX_COUNT)
                for key in (
                    "k_local_worst_cell",
                    "omega_local_worst_cell",
                    "floor_k",
                    "floor_omega",
                    "finite_events",
                )
            },
        }
        result["sst"]["last_linear_contract"] = {
            "k_linear_status": _field_status(last, "k_linear_status", marker),
            "omega_linear_status": _field_status(last, "omega_linear_status", marker),
            **{
                key: _field_number(last, key, marker)
                for key in (
                    "k_linear_relative_before_relaxation",
                    "k_linear_relative_after_relaxation",
                    "omega_linear_relative_before_relaxation",
                    "omega_linear_relative_after_relaxation",
                )
            },
        }
    if prefix_text is not None:
        # Existing independent SciPy/SuperLU oracle, never a replacement for
        # the CFDX physical flux and outer nonlinear convergence certificates.
        from scripts.analyse_th03_pressure_v5 import analyse as pressure_analyse

        result["pressure"]["independent_sparse_lu_certificate"] = pressure_analyse(
            Path(prefix_text), target
        )
    try:
        json.dumps(result, allow_nan=False)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"diagnostic report is not strict JSON: {exc}") from None
    return result


def _cli_number(raw: str) -> float:
    if not _NUMBER.fullmatch(raw):
        raise ValueError(f"invalid canonical number: {raw!r}")
    return _checked_positive(float(raw), "pressure tolerance")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--log", required=True)
    parser.add_argument("--pressure-dump-prefix")
    parser.add_argument("--pressure-tolerance", default="1e-11")
    parser.add_argument("--output")
    args = parser.parse_args(argv)
    try:
        log_text = _checked_path(args.log, "log path")
        prefix_text = (
            _checked_path(args.pressure_dump_prefix, "pressure prefix")
            if args.pressure_dump_prefix is not None
            else None
        )
        output = (
            _checked_path(args.output, "output path")
            if args.output is not None
            else None
        )
        if output is not None:
            protected = [log_text]
            if prefix_text is not None:
                protected += [prefix_text + ".mtx", prefix_text + ".rhs"]
            if os.path.realpath(output) in {
                os.path.realpath(path) for path in protected
            }:
                raise ValueError("output must not overwrite the log or pressure dump")
        result = analyse(
            Path(log_text),
            Path(prefix_text) if prefix_text is not None else None,
            _cli_number(args.pressure_tolerance),
        )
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
