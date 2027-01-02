"""Fail-closed, read-only BFS V41 diagnostics from *actual* production logs.

This does not solve the equations or grant physical qualification; a logged
inner SST convergence and a globally committed iteration are distinct gates.
Only the exact producer records are counted (sst_solver.h and
steady_incompressible_solver.h); every producer record hard-codes its
qualification flag to 0 / NOT_QUALIFIED, so any other value is forged
evidence and is rejected rather than credited.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import pathlib
import re
import stat
import sys
from typing import Any

MAX_LOG_BYTES = 64 * 1024 * 1024
MAX_LINE_CHARS = 1024 * 1024
MAX_RECORDS = 1_000_000
MAX_PATH_CHARS = 4096
MAX_ITERATION = 10_000_000
MAX_CELL = 1_000_000_000

_INT_RE = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_FLOAT_RE = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")
_SOLVER_STATUSES = ("converged", "max_iter_reached", "diverged", "not_applicable")
_SCHUR_MODELS = ("block_local", "pcd", "lsc", "bfbt", "simple", "simplec", "unknown")

# Exact producer records: (key, kind) in printed order. Kinds: int>=1,
# int>=0, cell, flag (0|1), float>=0, float>0, or a literal token.
_RECORDS: dict[str, tuple[tuple[str, str], ...]] = {
    "SST_TWO_CYCLE_RESCUE_V41": (
        ("iteration", "int>=1"),
        ("cell", "cell"),
        ("confirmations", "int>=1"),
        ("one_step_relative", "float>=0"),
        ("two_step_relative", "float>=0"),
        ("next_picard_damping", "damping"),
        ("tolerance_unchanged", "float>0"),
        ("physical_qualified", "literal:0"),
    ),
    "SST_CERTIFIED_INNER": (
        ("iteration", "int>=1"),
        ("k_nonlinear_raw", "float>=0"),
        ("omega_nonlinear_raw", "float>=0"),
        ("k_local_relative", "float>=0"),
        ("omega_local_relative", "float>=0"),
        ("k_linear_status", "solver_status"),
        ("omega_linear_status", "solver_status"),
        ("physical_qualification", "literal:NOT_QUALIFIED"),
    ),
    "SST_FP64_PRECISION_STALL_V14": (
        ("iteration", "int>=1"),
        ("identical_steps", "int>=1"),
        ("k_returned_row_scaled", "float>=0"),
        ("omega_returned_row_scaled", "float>=0"),
        ("k_local_relative", "float>=0"),
        ("omega_local_relative", "float>=0"),
        ("k_worst_cell", "cell"),
        ("omega_worst_cell", "cell"),
        ("k_compensated", "float>=0"),
        ("omega_compensated", "float>=0"),
        ("target", "float>0"),
        ("accepted", "literal:0"),
        ("qualified", "literal:0"),
    ),
    "GLOBAL_NONLINEAR_COMMITTED_V13": (
        ("iteration", "int>=1"),
        ("U", "float>=0"),
        ("p_continuity", "float>=0"),
        ("k", "float>=0"),
        ("omega", "float>=0"),
        ("nut_closure", "float>=0"),
        ("merit", "float>=0"),
        ("converged", "flag"),
        ("qualified", "literal:0"),
    ),
    "COUPLED_MONOLITHIC_ILUT_V16": (
        ("attempted", "literal:1"),
        ("adopted", "flag"),
        ("original_schur", "schur"),
        ("primary_status", "status_code"),
        ("primary_iterations", "int>=0"),
        ("recovery_status", "status_code"),
        ("recovery_iterations", "int>=0"),
        ("recovery_true_relative", "float>=0"),
        ("momentum_relative_block", "float>=0"),
        ("continuity_relative_block", "float>=0"),
        ("regularized_preconditioner_pivots", "int>=0"),
        ("target_unchanged", "float>0"),
        ("physical_qualified", "literal:0"),
    ),
    "BFS_PHASE_V10": (
        ("iteration", "int>=1"),
        ("phase", "literal:SST_TRANSPORT_END"),
        ("committed", "flag"),
        ("converged", "flag"),
        ("iterations", "int>=0"),
        ("k_residual", "float>=0"),
        ("omega_residual", "float>=0"),
        ("k_floor_events", "int>=0"),
        ("omega_floor_events", "int>=0"),
    ),
}
_ILUT_SETUP_FAILED = (
    ("attempted", "literal:1"),
    ("adopted", "literal:0"),
    ("reason", "literal:setup_failed"),
    ("original_schur", "schur"),
)
_COMMIT_COMPONENTS = ("U", "p_continuity", "k", "omega", "nut_closure")


def _int_token(token: str, key: str, low: int, high: int) -> int:
    if len(token) > 16 or _INT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in production log record")
    value = int(token)
    if not low <= value <= high:
        raise ValueError(f"invalid {key} in production log record")
    return value


def _float_token(token: str, key: str, *, positive: bool = False) -> float:
    if len(token) > 40 or _FLOAT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in production log record")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {key} in production log record")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise ValueError(f"underflowing {key} in production log record")
    if value < 0 or (value == 0.0 and token.startswith("-")):
        raise ValueError(f"invalid {key} in production log record")
    if positive and value <= 0:
        raise ValueError(f"invalid {key} in production log record")
    return value + 0.0


def _convert(token: str, key: str, kind: str) -> Any:
    if kind.startswith("literal:"):
        if token != kind.removeprefix("literal:"):
            raise ValueError(f"unsupported {key} in production log record")
        return int(token) if token.isdigit() else token
    if kind == "int>=1":
        return _int_token(token, key, 1, MAX_ITERATION)
    if kind == "int>=0":
        return _int_token(token, key, 0, MAX_ITERATION)
    if kind == "cell":
        return _int_token(token, key, 0, MAX_CELL)
    if kind == "flag":
        return _int_token(token, key, 0, 1)
    if kind == "status_code":
        return _int_token(token, key, 0, 3)
    if kind == "float>=0":
        return _float_token(token, key)
    if kind == "float>0":
        return _float_token(token, key, positive=True)
    if kind == "damping":
        value = _float_token(token, key, positive=True)
        if value != 0.5:
            raise ValueError("unsupported next_picard_damping in rescue record")
        return value
    if kind == "solver_status":
        if token not in _SOLVER_STATUSES:
            raise ValueError(f"invalid {key} in production log record")
        return token
    if kind == "schur":
        if token not in _SCHUR_MODELS:
            raise ValueError(f"invalid {key} in production log record")
        return token
    raise AssertionError(kind)


def _parse_record(tag: str, line: str, lineno: int) -> dict[str, Any]:
    parts = line.split(" ")
    schema = _RECORDS[tag]
    if (
        tag == "COUPLED_MONOLITHIC_ILUT_V16"
        and len(parts) == len(_ILUT_SETUP_FAILED) + 1
    ):
        schema = _ILUT_SETUP_FAILED
    if len(parts) != len(schema) + 1 or parts[0] != tag:
        raise ValueError(f"malformed {tag} record at line {lineno}")
    values: dict[str, Any] = {}
    for piece, (key, kind) in zip(parts[1:], schema, strict=True):
        name, separator, token = piece.partition("=")
        if separator != "=" or name != key or not token or "=" in token:
            raise ValueError(f"malformed {tag} record at line {lineno}")
        values[key] = _convert(token, key, kind)
    if tag == "GLOBAL_NONLINEAR_COMMITTED_V13":
        # The producer merit also maxes an unprinted component: it may
        # exceed every printed component but must never hide one.
        physical_max = max(values[key] for key in _COMMIT_COMPONENTS)
        if values["merit"] + 1e-12 < (1 - 1e-5) * physical_max:
            raise ValueError("claimed global merit hides a physical component")
    # Adoption requires a converged recovery inside the unchanged target.
    if (
        tag == "COUPLED_MONOLITHIC_ILUT_V16"
        and values.get("adopted") == 1
        and (
            values["recovery_status"] != 0
            or values["recovery_true_relative"]
            > values["target_unchanged"] * (1 + 1e-5) + 1e-12
        )
    ):
        raise ValueError("adopted ILUT recovery outside its certificate")
    values["source_line"] = lineno
    return values


def _read_log(source: pathlib.Path) -> bytes:
    try:
        info = source.lstat()
    except OSError as exc:
        raise ValueError(f"missing or empty actual solver log: {source}") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode) or not info.st_size:
        raise ValueError(f"missing or empty actual solver log: {source}")
    if info.st_size > MAX_LOG_BYTES:
        raise ValueError(f"solver log exceeds the {MAX_LOG_BYTES}-byte bound: {source}")
    descriptor = os.open(source, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    chunks: list[bytes] = []
    total = 0
    try:
        opened = os.fstat(descriptor)
        if not stat.S_ISREG(opened.st_mode) or opened.st_size > MAX_LOG_BYTES:
            raise ValueError(f"solver log must be a bounded regular file: {source}")
        while True:
            chunk = os.read(descriptor, min(1024 * 1024, MAX_LOG_BYTES + 1 - total))
            if not chunk:
                break
            total += len(chunk)
            if total > MAX_LOG_BYTES:
                raise ValueError("solver log exceeds the size bound")
            chunks.append(chunk)
    finally:
        os.close(descriptor)
    if not total:
        raise ValueError(f"missing or empty actual solver log: {source}")
    return b"".join(chunks)


def parse_production_log(source: pathlib.Path) -> dict[str, Any]:
    if not isinstance(source, pathlib.Path):
        raise ValueError("log source must be a path")  # noqa: TRY004
    data = _read_log(source)
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"non-UTF-8 solver trace: {source}") from exc
    if "\x00" in text:
        raise ValueError(f"NUL byte in solver trace: {source}")
    lines = text.splitlines()
    if len(lines) > MAX_RECORDS or any(len(line) > MAX_LINE_CHARS for line in lines):
        raise ValueError(f"solver trace holds too many or overlong lines: {source}")
    events: dict[str, list[dict[str, Any]]] = {tag: [] for tag in _RECORDS}
    for lineno, line in enumerate(lines, 1):
        stripped = line.lstrip(" \t")
        for tag in _RECORDS:
            if stripped == tag or stripped.startswith((tag + " ", tag + "\t")):
                if stripped != line:
                    raise ValueError(f"unanchored {tag} record at line {lineno}")
                if (
                    tag == "BFS_PHASE_V10"
                    and "phase=SST_TRANSPORT_END" not in line.split(" ")
                ):
                    break  # other phases are not evidence for this audit
                events[tag].append(_parse_record(tag, line, lineno))
                if len(events[tag]) > MAX_RECORDS:
                    raise ValueError(f"too many {tag} records")
                break
    committed = events["GLOBAL_NONLINEAR_COMMITTED_V13"]
    stalled = events["SST_FP64_PRECISION_STALL_V14"]
    return {
        "source": str(source),
        "sha256": hashlib.sha256(data).hexdigest(),
        "bytes": len(data),
        "first_sst_inner_certificate": next(iter(events["SST_CERTIFIED_INNER"]), None),
        "first_two_cycle_rescue": next(iter(events["SST_TWO_CYCLE_RESCUE_V41"]), None),
        "committed_outer_states": len(committed),
        "last_committed": committed[-1] if committed else None,
        "first_precision_stall": stalled[0] if stalled else None,
        "precision_stall_count": len(stalled),
        # The producer hard-codes qualified=0: a committed iterate is never
        # a physical qualification certificate.
        "global_physically_qualified": False,
        "ilut_recovery": events["COUPLED_MONOLITHIC_ILUT_V16"][:1],
        "phase_end": events["BFS_PHASE_V10"],
    }


def audit(actual: dict[str, pathlib.Path]) -> dict[str, Any]:
    if type(actual) is not dict or not actual:
        raise ValueError("at least one distinct physical log is required")
    seen: set[tuple[int, int]] = set()
    for name, path in actual.items():
        if type(name) is not str or not name or len(name) > MAX_PATH_CHARS:
            raise ValueError("invalid run label")
        if not isinstance(path, pathlib.Path):
            raise ValueError("log source must be a path")  # noqa: TRY004
        try:
            info = path.lstat()
        except OSError as exc:
            raise ValueError(f"missing or empty actual solver log: {path}") from exc
        identity = (info.st_dev, info.st_ino)
        if identity in seen:
            raise ValueError("at least one distinct physical log is required")
        seen.add(identity)
    runs = {name: parse_production_log(path) for name, path in actual.items()}
    return {
        "schema": "CFDX_BFS_V41_FORENSICS_1",
        "qualification": "diagnostics_only",
        "never_infer_physical_convergence_from_inner_sst": True,
        "runs": runs,
    }


def _clean_path(value: object, label: str) -> pathlib.Path:
    if type(value) is not str or not value or len(value) > MAX_PATH_CHARS:
        raise ValueError(f"{label}: invalid path")
    if any(ord(char) < 32 or ord(char) == 127 for char in value):
        raise ValueError(f"{label}: invalid path")
    return pathlib.Path(value)


def _check_ancestors(path: pathlib.Path, label: str) -> None:
    absolute = path if path.is_absolute() else pathlib.Path.cwd() / path
    current = pathlib.Path(absolute.anchor)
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


def _write_output(path: pathlib.Path, log_paths: list[pathlib.Path], data: str) -> None:
    for log_path in log_paths:
        if os.path.abspath(path) == os.path.abspath(log_path):
            raise ValueError("output must not overwrite a log")
    _check_ancestors(path, "output")
    if os.path.lexists(path):
        info = path.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
            raise ValueError("output must be a regular file, not a link")
        for log_path in log_paths:
            try:
                log_info = log_path.lstat()
            except OSError:
                continue
            if (info.st_dev, info.st_ino) == (log_info.st_dev, log_info.st_ino):
                raise ValueError("output must not overwrite a log")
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
        print("V41_FORENSICS_ERROR: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument(
        "--log", nargs=2, action="append", metavar=("LABEL", "PATH"), required=True
    )
    parser.add_argument("--output", required=True)
    try:
        seen: set[str] = set()
        for token in tokens:
            name = token.split("=", 1)[0]
            if name == "--output":
                if name in seen:
                    raise ValueError(f"duplicate option {name}")
                seen.add(name)
        args = parser.parse_args(tokens)
        if len({x[0] for x in args.log}) != len(args.log):
            raise ValueError("duplicate run label")
        logs = {name: _clean_path(path, "log") for name, path in args.log}
        output = _clean_path(args.output, "output")
        result = audit(logs)
        data = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
        _write_output(output, list(logs.values()), data)
    except (ValueError, OSError) as exc:
        print(f"V41_FORENSICS_ERROR: {exc}", file=sys.stderr)
        return 2
    print(
        f"V41_FORENSICS: {len(result['runs'])} logs, JSON={output}; does not certify BFS"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
