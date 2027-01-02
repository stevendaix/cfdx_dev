"""Fail-closed CFDX V43 audit of a periodic *field* trajectory.

An oscillating norm is not evidence for an oscillating state vector. This
reader requires physically committed states with the matching V43 field trace,
checks its own n-4 and n-1 hypothesis, and records whether a putative period
four is supported for U, gauge-invariant p, conservative phi, k, omega, nut.
No trace is ever counted as a converged BFS solution.

Only the exact producer records (steady_incompressible_solver.h, with
outer_field_period_v43.h semantics) are counted:
  OUTER_FIELD_PERIOD_V43 iteration=<> Ux_four=<> Uy_four=<> Uz_four=<>
      p_gauge_four=<> phi_four=<> k_four=<> omega_four=<> nut_four=<>
      max_four=<> max_previous=<> worst_channel=<> worst_index=<>
      same_phase_count=<> period_four_candidate=<0|1> physical_qualified=0
  GLOBAL_NONLINEAR_COMMITTED_V13 iteration=<> U=<> p_continuity=<> k=<>
      omega=<> nut_closure=<> merit=<> converged=<0|1> qualified=0
The V43 line of an iteration is printed before its V13 line; iterations
start at 1 and are contiguous. Per-channel relatives are bounded by 2
(distance over the larger magnitude), the worst channel attains max_four
(0/0 when it is zero), and its index is cell- or face-sized. Anything else
is incomplete or forged evidence.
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

MAX_LOG_BYTES = 64 * 1024 * 1024
MAX_LINE_CHARS = 1024 * 1024
MAX_RECORDS = 1_000_000
MAX_PATH_CHARS = 4096
MAX_ITERATION = 10_000_000
MAX_CELLS = 500_000
MAX_FACES = 3_000_000
# Printed values carry at least six significant digits; a producer count
# decided just across a threshold can print on the other side of it.
_PRINT_SLACK = 2e-5

FIELDS = (
    "Ux_four",
    "Uy_four",
    "Uz_four",
    "p_gauge_four",
    "phi_four",
    "k_four",
    "omega_four",
    "nut_four",
)
_V43_KEYS = (
    "iteration",
    *FIELDS,
    "max_four",
    "max_previous",
    "worst_channel",
    "worst_index",
    "same_phase_count",
    "period_four_candidate",
    "physical_qualified",
)
_V13_KEYS = (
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
_V13_COMPONENTS = ("U", "p_continuity", "k", "omega", "nut_closure")
_INT_RE = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_FLOAT_RE = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")


def _int_token(token: str, key: str, low: int, high: int) -> int:
    if len(token) > 16 or _INT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in field-period evidence")
    value = int(token)
    if not low <= value <= high:
        raise ValueError(f"invalid {key} in field-period evidence")
    return value


def _float_token(token: str, key: str, high: float | None = None) -> float:
    if len(token) > 40 or _FLOAT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in field-period evidence")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {key} in field-period evidence")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise ValueError(f"underflowing {key} in field-period evidence")
    if value < 0 or (value == 0.0 and token.startswith("-")):
        raise ValueError(f"invalid {key} in field-period evidence")
    if high is not None and value > high:
        raise ValueError(f"invalid {key} in field-period evidence")
    return value + 0.0


def _parse_record(line: str, marker: str, keys: tuple[str, ...]) -> dict[str, str]:
    parts = line.split(" ")
    if len(parts) != len(keys) + 1 or parts[0] != marker:
        raise ValueError("incomplete field-period evidence")
    raw = {}
    for piece, key in zip(parts[1:], keys, strict=True):
        name, separator, value = piece.partition("=")
        if separator != "=" or name != key or not value or "=" in value:
            raise ValueError("incomplete field-period evidence")
        raw[key] = value
    return raw


def _parse_committed(line: str) -> dict:
    raw = _parse_record(line, "GLOBAL_NONLINEAR_COMMITTED_V13", _V13_KEYS)
    if raw["qualified"] != "0":
        raise ValueError("unsubstantiated physical qualification claim")
    fields = {key: _float_token(raw[key], key) for key in (*_V13_COMPONENTS, "merit")}
    physical_max = max(fields[key] for key in _V13_COMPONENTS)
    # The producer merit also maxes an unprinted component: it may exceed
    # every printed component but must never hide one (rounding slack only).
    if fields["merit"] + 1e-12 < (1 - 1e-5) * physical_max:
        raise ValueError("claimed global merit hides a physical component")
    return {
        "iteration": _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION),
        "merit": fields["merit"],
        "converged": bool(_int_token(raw["converged"], "converged", 0, 1)),
    }


def _parse_field(line: str) -> dict:
    raw = _parse_record(line, "OUTER_FIELD_PERIOD_V43", _V43_KEYS)
    if raw["physical_qualified"] != "0":
        raise ValueError("field cycle observation cannot certify physical convergence")
    measurements = [_float_token(raw[name], name, high=2.0) for name in FIELDS]
    four = _float_token(raw["max_four"], "max_four", high=2.0)
    previous = _float_token(raw["max_previous"], "max_previous", high=2.0)
    if abs(four - max(measurements)) > 1e-10 * max(1.0, four):
        raise ValueError("V43 field comparisons are internally inconsistent")
    worst_channel = _int_token(raw["worst_channel"], "worst_channel", 0, 7)
    index_bound = MAX_FACES if worst_channel == 4 else MAX_CELLS
    worst_index = _int_token(raw["worst_index"], "worst_index", 0, index_bound - 1)
    if four == 0.0:
        # The producer never updates the argmax on an all-zero comparison.
        if worst_channel != 0 or worst_index != 0:
            raise ValueError("V43 worst channel inconsistent with zero maximum")
    elif abs(measurements[worst_channel] - four) > 1e-10 * max(1.0, four):
        raise ValueError("V43 worst channel does not attain the maximum")
    return {
        "iteration": _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION),
        "relative_four_back": dict(zip(FIELDS, measurements, strict=True)),
        "maximum_four_back": four,
        "maximum_previous": previous,
        "same_phase_count": _int_token(
            raw["same_phase_count"], "same_phase_count", 0, MAX_RECORDS
        ),
        "period_four_candidate": bool(
            _int_token(raw["period_four_candidate"], "period_four_candidate", 0, 1)
        ),
        "worst_channel": worst_channel,
        "worst_index": worst_index,
    }


def audit(text: str, require_field_cycle: bool = False) -> dict:
    if type(text) is not str or type(require_field_cycle) is not bool:
        raise ValueError("invalid field-period audit arguments")
    if len(text) > MAX_LOG_BYTES or "\x00" in text or "\r" in text:
        raise ValueError("field-period log is oversized or holds NUL/CR bytes")
    lines = text.split("\n")
    if len(lines) > 2 * MAX_RECORDS + 1 or any(
        len(line) > MAX_LINE_CHARS for line in lines
    ):
        raise ValueError("field-period log holds too many or overlong lines")
    committed: list[dict] = []
    records: list[dict] = []
    events: list[tuple[str, int]] = []
    for line in lines:
        stripped = line.lstrip(" \t")
        for marker in ("OUTER_FIELD_PERIOD_V43", "GLOBAL_NONLINEAR_COMMITTED_V13"):
            if stripped == marker or stripped.startswith((marker + " ", marker + "\t")):
                if stripped != line:
                    raise ValueError("unanchored field-period evidence")
                if marker == "OUTER_FIELD_PERIOD_V43":
                    record = _parse_field(line)
                    records.append(record)
                    events.append(("field", record["iteration"]))
                else:
                    state = _parse_committed(line)
                    committed.append(state)
                    events.append(("committed", state["iteration"]))
                if len(committed) > MAX_RECORDS or len(records) > MAX_RECORDS:
                    raise ValueError("too many field-period records")
            elif marker in line:
                raise ValueError("unanchored field-period evidence")
    if len(committed) < 5 or not records:
        raise ValueError(
            "missing committed physical states or V43 field period evidence"
        )
    indices = [state["iteration"] for state in committed]
    if indices != list(range(1, len(committed) + 1)):
        raise ValueError(
            "committed physical iteration history is not contiguous from 1"
        )
    if [record["iteration"] for record in records] != indices[4:]:
        raise ValueError("field trace not paired to accepted iteration history")
    expected_events: list[tuple[str, int]] = []
    for iteration in indices:
        if iteration >= 5:
            expected_events.append(("field", iteration))
        expected_events.append(("committed", iteration))
    if events != expected_events:
        raise ValueError("field trace not in producer order")
    chain = 0
    for record in records:
        four = record["maximum_four_back"]
        previous = record["maximum_previous"]
        threshold = max(1e-4, 10.0 * four)
        near_definite = four <= 1e-3 * (1 - _PRINT_SLACK) and previous >= threshold * (
            1 + _PRINT_SLACK
        )
        near_possible = four <= 1e-3 * (1 + _PRINT_SLACK) and previous >= threshold * (
            1 - _PRINT_SLACK
        )
        if near_definite:
            allowed = {chain + 1}
        elif near_possible:
            allowed = {chain + 1, 0}
        else:
            allowed = {0}
        count = record["same_phase_count"]
        if count not in allowed or record["period_four_candidate"] != (count >= 8):
            raise ValueError("inconsistent V43 four-phase confirmation counter")
        chain = count
    physical_cycle = chain >= 8
    if require_field_cycle and not physical_cycle:
        raise ValueError("field-period-four proof not established")
    merits = {state["iteration"]: state["merit"] for state in committed}
    return {
        "contract": "FIELD_PERIOD_DIAGNOSTIC_ONLY",
        "physical_converged": False,
        "field_period_four_candidate": physical_cycle,
        "consecutive_four_step_returns": chain,
        "committed_states": len(committed),
        "first_iteration": indices[0],
        "last_iteration": indices[-1],
        "merit_first": merits[indices[0]],
        "merit_last": merits[indices[-1]],
        "last_report": records[-1],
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
        if not stat.S_ISREG(opened.st_mode) or opened.st_size > MAX_LOG_BYTES:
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


def _write_output(path: Path, log_path: Path, data: str) -> None:
    if os.path.abspath(path) == os.path.abspath(log_path):
        raise ValueError("output must not overwrite the log")
    _check_ancestors(path, "output")
    if os.path.lexists(path):
        info = path.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
            raise ValueError("output must be a regular file, not a link")
        try:
            log_info = log_path.lstat()
        except OSError:
            log_info = None
        if log_info is not None and (info.st_dev, info.st_ino) == (
            log_info.st_dev,
            log_info.st_ino,
        ):
            raise ValueError("output must not overwrite the log")
    path.parent.mkdir(parents=True, exist_ok=True)
    _check_ancestors(path, "output")
    temporary = path.parent / f".{path.name}.tmp-{os.getpid()}"
    descriptor = os.open(
        temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644
    )
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    except BaseException:
        try:
            temporary.unlink()
        except OSError:
            pass
        raise


class _Parser(argparse.ArgumentParser):
    def error(self, message: str) -> None:
        raise ValueError(message)


def main(argv: list[str] | tuple[str, ...] | None = None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print("FIELD_PERIOD_V43_ERROR: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--log", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--require-field-cycle", action="store_true")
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
        if os.path.abspath(output_path) == os.path.abspath(log_path):
            raise ValueError("output must not overwrite the log")
        data = audit(_read_log(log_path), args.require_field_cycle)
        payload = json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
        _write_output(output_path, log_path, payload)
    except (ValueError, OSError) as exc:
        print(f"FIELD_PERIOD_V43_ERROR: {exc}", file=sys.stderr)
        return 2
    print(
        f"FIELD_PERIOD_V43 {data['contract']} "
        f"period_four_candidate={int(data['field_period_four_candidate'])} "
        f"committed={data['committed_states']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
