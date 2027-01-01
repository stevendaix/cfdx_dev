"""Detect repeating *global residual merits* in committed BFS CFDX states.

This is an evidence-only observer. It does not prove periodicity of the full
fields and can never certify global CFD convergence. No solver flags change.
Only the exact producer record (steady_incompressible_solver.h) is counted:
  GLOBAL_NONLINEAR_COMMITTED_V13 iteration=<iter> U=<> p_continuity=<> k=<>
      omega=<> nut_closure=<> merit=<> converged=<0|1> qualified=0
The producer merit also maxes an unprinted global momentum component, so it
may exceed every printed component but must never hide one. Iterations start
at 1 and are contiguous; anything else is incomplete or forged evidence.
"""

from __future__ import annotations

import argparse
import hashlib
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
MAX_MIN_CYCLES = 100_000
MAX_PERIOD_LIMIT = 1024

_MARKER = "GLOBAL_NONLINEAR_COMMITTED_V13"
_KEYS = (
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
_INT_RE = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_FLOAT_RE = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")


def _int_token(token: str, key: str, low: int, high: int) -> int:
    if len(token) > 16 or _INT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in committed-state evidence")
    value = int(token)
    if not low <= value <= high:
        raise ValueError(f"invalid {key} in committed-state evidence")
    return value


def _float_token(token: str, key: str) -> float:
    if len(token) > 40 or _FLOAT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in committed-state evidence")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {key} in committed-state evidence")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise ValueError(f"underflowing {key} in committed-state evidence")
    if value < 0 or (value == 0.0 and token.startswith("-")):
        raise ValueError(f"invalid {key} in committed-state evidence")
    return value + 0.0


def _parse_commit(line: str) -> dict:
    parts = line.split(" ")
    if len(parts) != len(_KEYS) + 1 or parts[0] != _MARKER:
        raise ValueError("incomplete committed-state evidence")
    raw = {}
    for piece, key in zip(parts[1:], _KEYS, strict=True):
        name, separator, value = piece.partition("=")
        if separator != "=" or name != key or not value or "=" in value:
            raise ValueError("incomplete committed-state evidence")
        raw[key] = value
    if raw["qualified"] != "0":
        raise ValueError("unsupported qualified state in committed-state evidence")
    fields = {key: _float_token(raw[key], key) for key in (*_COMPONENTS, "merit")}
    physical_max = max(fields[key] for key in _COMPONENTS)
    # Printed with limited precision: allow rounding slack, never hiding.
    if fields["merit"] + 1e-12 < (1 - 1e-5) * physical_max:
        raise ValueError("claimed global merit hides a physical component")
    return {
        "iteration": _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION),
        **fields,
        "converged": bool(_int_token(raw["converged"], "converged", 0, 1)),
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


def _read_log(path: Path) -> bytes:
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
    return b"".join(chunks)


def audit(
    path: Path,
    *,
    min_cycles: int = 4,
    max_period: int = 8,
    stability: float = 0.01,
    min_amplitude: float = 0.1,
) -> dict:
    if type(min_cycles) is not int or not 3 <= min_cycles <= MAX_MIN_CYCLES:
        raise ValueError("invalid periodicity detection controls")
    if type(max_period) is not int or not 2 <= max_period <= MAX_PERIOD_LIMIT:
        raise ValueError("invalid periodicity detection controls")
    for control in (stability, min_amplitude):
        if (
            type(control) not in (int, float)
            or not math.isfinite(control)
            or not 0 < control < 1
        ):
            raise ValueError("invalid periodicity detection controls")
    # One bounded snapshot: the hashed bytes are exactly the parsed bytes.
    data = _read_log(_clean_path(path, "log"))
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("production log is not UTF-8 text") from exc
    if "\x00" in text or "\r" in text:
        raise ValueError("production log holds NUL or CR bytes")
    lines = text.split("\n")
    if len(lines) > MAX_RECORDS + 1 or any(
        len(line) > MAX_LINE_CHARS for line in lines
    ):
        raise ValueError("production log holds too many or overlong lines")
    records: list[dict] = []
    for line in lines:
        stripped = line.lstrip(" \t")
        if stripped == _MARKER or stripped.startswith((_MARKER + " ", _MARKER + "\t")):
            if stripped != line:
                raise ValueError("unanchored committed-state evidence")
            record = _parse_commit(line)
            expected = records[-1]["iteration"] + 1 if records else 1
            if record["iteration"] != expected:
                raise ValueError("non-contiguous committed global history")
            records.append(record)
            if len(records) > MAX_RECORDS:
                raise ValueError("too many committed states")
    if not records:
        raise ValueError("no committed global nonlinear states")
    # Verify that this evidence never falsely equates periodic residuals to
    # complete field-state cycles or Newton line-search accepted steps.
    result = {
        "schema": "CFDX_BFS_GLOBAL_MERIT_PERIOD_V42/1",
        "log_sha256": hashlib.sha256(data).hexdigest(),
        "committed_states": len(records),
        "last_iteration": records[-1]["iteration"],
        "last_global_merit": records[-1]["merit"],
        "full_field_cycle_proven": False,
        "global_physical_convergence_proven": False,
        "qualification": "MERIT_TRACE_ONLY",
        "period": None,
    }
    if records[-1]["converged"]:
        result["status"] = "LAST_STATE_QUALIFIED_NOT_A_STALL"
        return result
    for period in range(2, max_period + 1):
        window = min_cycles * period
        if len(records) < window:
            continue
        tail = records[-window:]
        merit = [r["merit"] for r in tail]
        scale = max(merit)
        if scale <= 0:
            continue
        # Ratios are scale-invariant; scaling avoids overflow on huge merits.
        scaled = [value / scale for value in merit]
        phases = [scaled[j::period] for j in range(period)]
        means = [math.fsum(v) / len(v) for v in phases]
        if not all(v > 0 for v in means):
            continue
        spread = max((max(v) - min(v)) / m for v, m in zip(phases, means, strict=True))
        amplitude = (max(means) - min(means)) / max(means)
        if spread <= stability and amplitude >= min_amplitude:
            result.update(
                {
                    "status": "REPEATING_UNCONVERGED_GLOBAL_MERIT",
                    "period": period,
                    "phase_means": [mean * scale for mean in means],
                    "relative_phase_spread_max": spread,
                    "relative_cycle_amplitude": amplitude,
                    "window_first_iteration": tail[0]["iteration"],
                    "window_last_iteration": tail[-1]["iteration"],
                }
            )
            return result
    result["status"] = "NO_PERIOD_DETECTED"
    return result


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


def _cli_period(token: str) -> int:
    try:
        return _int_token(token, "require-period", 2, 8)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def main(argv: list[str] | tuple[str, ...] | None = None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print(
            "BFS_GLOBAL_MERIT_PERIOD_V42_ERROR: invalid argument list", file=sys.stderr
        )
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--log", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--require-period", type=_cli_period)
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
        outcome = audit(log_path)
        if args.require_period is not None and outcome["period"] != args.require_period:
            raise ValueError(f"period {args.require_period} not supported by input")
        data = json.dumps(outcome, indent=2, sort_keys=True, allow_nan=False) + "\n"
        _write_output(output_path, log_path, data)
    except (ValueError, OSError) as exc:
        print(f"BFS_GLOBAL_MERIT_PERIOD_V42_ERROR: {exc}", file=sys.stderr)
        return 2
    print(
        "BFS_GLOBAL_MERIT_PERIOD_V42 status="
        + outcome["status"]
        + " physical_qualified=0"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
