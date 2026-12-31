"""Verify a V42 PCD -> BlockLocal linear recovery from real production logs.

Fail closed on mismatched frozen inputs or an unqualified/fabricated result.
The certificate is ALWAYS linear-only; neither exit status nor SST activity
is interpreted as global physical convergence.

Producer contracts (``apps/production_solver/main.cpp`` and
``steady_incompressible_solver.h``): the V40 fingerprint is emitted at most
once per run, at the first coupled assembly, so only the first solve in a
log is attributable to the frozen system.  Each log must therefore carry
exactly one fingerprint followed by exactly one solve record (the failed
pure-PCD V16 residual in the baseline log, with no recovery record; the
adopted V42 recovery in the recovery log, optionally followed by the V16
residual of that same adopted candidate).  Records have a fixed field
order; duplicate, missing, extra or reordered fields, coerced numbers, a
loosened ``unchanged_tolerance`` (production coupled tolerance is 1e-12)
and producer-incoherent arithmetic are refused instead of reinterpreted.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import secrets
import stat
import sys
from pathlib import Path

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_PATH_CHARS = 4096
_MAX_LINE_CHARS = 4096
_MAX_TOKEN_CHARS = 64
# Production coupled_linear_tolerance; a log may only prove a tighter gate.
_PRODUCTION_TOLERANCE = 1e-12
# V16 values print with at least six significant digits, so producer
# arithmetic rechecked from the printed operands agrees to ~1.5e-5
# relative; 3e-5 leaves margin without hiding a forged ratio.
_ROUNDING_RTOL = 3e-5

_FINGERPRINT_MARKER = "COUPLED_MATRIX_FINGERPRINT_V40"
_RESIDUAL_MARKER = "COUPLED_BLOCK_TRUE_RESIDUAL_V16"
_RECOVERY_MARKER = "COUPLED_PCD_BLOCKLOCAL_RECOVERY_V42"
_FINGERPRINT_FIELDS = (
    "A",
    "b",
    "x0",
    "rows",
    "nnz",
    "fnv64_not_sha256",
    "physical_converged",
)
_RESIDUAL_FIELDS = (
    "momentum_l2",
    "momentum_rhs_l2",
    "momentum_relative_block",
    "momentum_worst_row",
    "momentum_linf",
    "continuity_l2",
    "continuity_rhs_l2",
    "continuity_relative_block",
    "continuity_worst_row",
    "continuity_linf",
    "momentum_squared_defect_fraction",
    "full_relative",
    "krylov_status",
    "iterations",
)
_RECOVERY_FIELDS = (
    "attempted",
    "adopted",
    "primary_model",
    "recovery_model",
    "primary_status",
    "primary_iterations",
    "primary_budget",
    "recovery_status",
    "recovery_iterations",
    "true_relative",
    "momentum_relative",
    "continuity_and_gauge_relative",
    "unchanged_tolerance",
    "original_A_unchanged",
    "physical_qualified",
)
_HASH_KEYS = ("A", "b", "x0", "rows", "nnz")
# Canonical C++ stream numbers for the non-negative quantities in these
# records: no sign, no underscores, no bare fraction, exponent always
# signed with at least two digits.  The recovery record is printed with
# std::scientific << std::setprecision(12), so its reals are pinned to
# that exact form; V16 stream state varies, so digit count is not pinned.
_NUMBER = re.compile(r"(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:e[+-][0-9]{2,})?")
_SCIENTIFIC12 = re.compile(r"[0-9]\.[0-9]{12}e[+-][0-9]{2,}")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_HASH = re.compile(r"[0-9a-f]{16}")


def _parse_record(line: str, marker: str, fields: tuple[str, ...]) -> dict[str, str]:
    tokens = line.split(" ")
    if len(tokens) != len(fields) + 1 or tokens[0] != marker:
        raise ValueError(f"incomplete {marker} evidence")
    parsed: dict[str, str] = {}
    for token, name in zip(tokens[1:], fields, strict=True):
        key, separator, value = token.partition("=")
        if separator != "=" or key != name or not value:
            raise ValueError(f"incomplete {marker} evidence")
        parsed[name] = value
    return parsed


def _number(token: str, field: str, *, scientific12: bool = False) -> float:
    pattern = _SCIENTIFIC12 if scientific12 else _NUMBER
    if len(token) > _MAX_TOKEN_CHARS or not pattern.fullmatch(token):
        raise ValueError(f"invalid numeric evidence: {field}")
    value = float(token)
    mantissa = token.split("e", 1)[0]
    if not math.isfinite(value) or (
        value == 0.0 and any(char in "123456789" for char in mantissa)
    ):
        raise ValueError(f"invalid numeric evidence: {field}")
    return value


def _integer(token: str, field: str) -> int:
    if len(token) > 19 or not _INTEGER.fullmatch(token):
        raise ValueError(f"invalid numeric evidence: {field}")
    return int(token)


def _close(actual: float, expected: float) -> bool:
    return math.isfinite(expected) and abs(actual - expected) <= _ROUNDING_RTOL * max(
        actual, expected
    )


def _validate_fingerprint(fields: dict[str, str]) -> tuple[dict[str, str], int]:
    if fields["fnv64_not_sha256"] != "1" or fields["physical_converged"] != "0":
        raise ValueError("malformed V40 FNV64 fingerprint")
    for key in ("A", "b", "x0"):
        if not _HASH.fullmatch(fields[key]):
            raise ValueError("malformed V40 FNV64 fingerprint")
    rows = _integer(fields["rows"], "rows")
    nnz = _integer(fields["nnz"], "nnz")
    # Coupled system is 4N (3 velocity blocks + pressure), square CSR.
    if rows < 4 or rows % 4 != 0 or not 1 <= nnz <= rows * rows:
        raise ValueError("invalid original matrix dimensions")
    return {key: fields[key] for key in _HASH_KEYS}, rows


def _validate_residual(fields: dict[str, str], rows: int) -> dict:
    numbers = {
        name: _number(fields[name], name)
        for name in _RESIDUAL_FIELDS
        if name not in ("momentum_worst_row", "continuity_worst_row")
        and name not in ("krylov_status", "iterations")
    }
    momentum_worst = _integer(fields["momentum_worst_row"], "momentum_worst_row")
    continuity_worst = _integer(fields["continuity_worst_row"], "continuity_worst_row")
    status = _integer(fields["krylov_status"], "krylov_status")
    iterations = _integer(fields["iterations"], "iterations")
    if status > 3:
        raise ValueError("V16 residual evidence is incoherent")
    velocity_rows = 3 * rows // 4
    pressure_rows = rows // 4
    for prefix, block_rows, worst in (
        ("momentum", velocity_rows, momentum_worst),
        ("continuity", pressure_rows, continuity_worst),
    ):
        l2 = numbers[f"{prefix}_l2"]
        linf = numbers[f"{prefix}_linf"]
        if (linf == 0.0) != (l2 == 0.0) or linf > l2 * (1.0 + _ROUNDING_RTOL):
            raise ValueError("V16 residual evidence is incoherent")
        if linf > 0.0 and l2 > math.sqrt(block_rows) * linf * (1.0 + _ROUNDING_RTOL):
            raise ValueError("V16 residual evidence is incoherent")
        # worst_row starts at 0 and only moves on a strict improvement,
        # so a zero block reports row 0 even for the continuity block.
        if linf == 0.0:
            if worst != 0:
                raise ValueError("V16 residual evidence is incoherent")
        elif prefix == "momentum":
            if worst >= velocity_rows:
                raise ValueError("V16 residual evidence is incoherent")
        elif not velocity_rows <= worst < rows:
            raise ValueError("V16 residual evidence is incoherent")
    momentum_rhs = numbers["momentum_rhs_l2"]
    continuity_rhs = numbers["continuity_rhs_l2"]
    global_l2 = math.hypot(numbers["momentum_l2"], numbers["continuity_l2"])
    global_rhs = math.hypot(momentum_rhs, continuity_rhs)
    fraction = numbers["momentum_squared_defect_fraction"]
    if (
        fraction > 1.0
        or not _close(
            numbers["momentum_relative_block"],
            numbers["momentum_l2"] / (momentum_rhs if momentum_rhs > 0 else 1.0),
        )
        or not _close(
            numbers["continuity_relative_block"],
            numbers["continuity_l2"] / (continuity_rhs if continuity_rhs > 0 else 1.0),
        )
        or not _close(
            fraction,
            (numbers["momentum_l2"] / global_l2) ** 2 if global_l2 > 0 else 0.0,
        )
        or not _close(
            numbers["full_relative"],
            global_l2 / (global_rhs if global_rhs > 0 else 1.0),
        )
    ):
        raise ValueError("V16 residual evidence is incoherent")
    return {
        "full_relative": numbers["full_relative"],
        "momentum_relative_block": numbers["momentum_relative_block"],
        "continuity_relative_block": numbers["continuity_relative_block"],
        "krylov_status": status,
        "iterations": iterations,
    }


def _validate_recovery(fields: dict[str, str]) -> dict:
    primary_status = _integer(fields["primary_status"], "primary_status")
    primary_iterations = _integer(fields["primary_iterations"], "primary_iterations")
    primary_budget = _integer(fields["primary_budget"], "primary_budget")
    recovery_status = _integer(fields["recovery_status"], "recovery_status")
    recovery_iterations = _integer(fields["recovery_iterations"], "recovery_iterations")
    true_relative = _number(fields["true_relative"], "true_relative", scientific12=True)
    momentum_relative = _number(
        fields["momentum_relative"], "momentum_relative", scientific12=True
    )
    continuity_relative = _number(
        fields["continuity_and_gauge_relative"],
        "continuity_and_gauge_relative",
        scientific12=True,
    )
    tolerance = _number(
        fields["unchanged_tolerance"], "unchanged_tolerance", scientific12=True
    )
    if (
        fields["attempted"] != "1"
        or fields["adopted"] != "1"
        or fields["primary_model"] != "PCD"
        or fields["recovery_model"] != "BlockLocal"
        or fields["physical_qualified"] != "0"
        or fields["original_A_unchanged"] != "1"
        or not 1 <= primary_status <= 3
        or recovery_status != 0
        or primary_budget < 1
        or primary_iterations > primary_budget
        or (primary_status == 1 and primary_iterations != primary_budget)
        or recovery_iterations < 1
    ):
        raise ValueError("V42 log does not prove an honest BlockLocal recovery")
    if not 0 < tolerance <= _PRODUCTION_TOLERANCE:
        raise ValueError("V42 unchanged tolerance loosens the production gate")
    if true_relative > tolerance:
        raise ValueError("V42 retry does not meet the unchanged true-residual gate")
    return {
        "true_relative": true_relative,
        "momentum_relative": momentum_relative,
        "continuity_relative": continuity_relative,
        "tolerance": tolerance,
        "primary_iterations": primary_iterations,
        "recovery_iterations": recovery_iterations,
    }


def _checked_path(path: object) -> str:
    if isinstance(path, (str, os.PathLike)):
        text = os.fspath(path)
        if type(text) is not str:
            raise ValueError("path must be a text path")
    else:
        raise TypeError("path must be a path")
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError("path must be a bounded non-empty path")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in text):
        raise ValueError("path must not contain control characters")
    return text


def _read_log(path: str) -> tuple[bytes, tuple[int, int], dict[str, list]]:
    """Read a log once, bounded; the digest covers the analysed bytes."""
    try:
        fd = os.open(path, os.O_RDONLY | getattr(os, "O_NONBLOCK", 0))
    except OSError as exc:
        raise ValueError(
            f"missing or empty production log: {path}: {exc.strerror or exc}"
        ) from None
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode) or info.st_size == 0:
            raise ValueError(f"missing or empty production log: {path}")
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
    finally:
        os.close(fd)
    if len(data) > _MAX_LOG_BYTES:
        raise ValueError(f"{path} exceeds the {_MAX_LOG_BYTES}-byte cap")
    if not data:
        raise ValueError(f"missing or empty production log: {path}")
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        raise ValueError(f"production log is not valid UTF-8: {path}") from None
    if "\x00" in text:
        raise ValueError(f"production log contains NUL bytes: {path}")
    records: dict[str, list] = {
        _FINGERPRINT_MARKER: [],
        _RESIDUAL_MARKER: [],
        _RECOVERY_MARKER: [],
    }
    field_map = {
        _FINGERPRINT_MARKER: _FINGERPRINT_FIELDS,
        _RESIDUAL_MARKER: _RESIDUAL_FIELDS,
        _RECOVERY_MARKER: _RECOVERY_FIELDS,
    }
    for index, line in enumerate(text.splitlines()):
        for marker, fields in field_map.items():
            if line == marker or line.startswith(marker + " "):
                if len(line) > _MAX_LINE_CHARS:
                    raise ValueError(f"incomplete {marker} evidence")
                records[marker].append((index, _parse_record(line, marker, fields)))
                break
    return data, (info.st_dev, info.st_ino), records


def _single(
    records: dict[str, list], marker: str, missing: str
) -> tuple[int, dict[str, str]]:
    entries = records[marker]
    if not entries:
        raise ValueError(missing)
    if len(entries) > 1:
        raise ValueError(
            f"multiple {marker} records: only the first solve is "
            "attributable to the frozen system"
        )
    return entries[0]


def audit(base_log: Path, recovery_log: Path) -> dict:
    base_path = _checked_path(base_log)
    recovery_path = _checked_path(recovery_log)
    base_data, base_identity, base_records = _read_log(base_path)
    recovery_data, recovery_identity, recovery_records = _read_log(recovery_path)
    if base_identity == recovery_identity:
        raise ValueError("baseline and recovery must be distinct solver logs")

    base_fp_index, base_fp = _single(
        base_records,
        _FINGERPRINT_MARKER,
        f"missing frozen A,b,x0 fingerprint in {base_path}",
    )
    recovery_fp_index, recovery_fp = _single(
        recovery_records,
        _FINGERPRINT_MARKER,
        f"missing frozen A,b,x0 fingerprint in {recovery_path}",
    )
    first, rows = _validate_fingerprint(base_fp)
    second, _ = _validate_fingerprint(recovery_fp)
    if first != second:
        raise ValueError("different frozen A,b,x0: cannot compare PCD and BlockLocal")

    if base_records[_RECOVERY_MARKER]:
        raise ValueError("baseline log is not a pure PCD solve")
    base_residual_index, base_residual_fields = _single(
        base_records,
        _RESIDUAL_MARKER,
        "missing true original-system residual of failed PCD",
    )
    if base_residual_index < base_fp_index:
        raise ValueError("baseline residual precedes the frozen fingerprint")
    failed = _validate_residual(base_residual_fields, rows)
    if failed["krylov_status"] == 0 or failed["full_relative"] <= 0:
        raise ValueError("baseline must prove a failed nonzero-residual PCD solve")

    recovery_index, recovery_fields = _single(
        recovery_records, _RECOVERY_MARKER, "V42 recovery never ran in production"
    )
    if recovery_index < recovery_fp_index:
        raise ValueError("V42 recovery precedes the frozen fingerprint")
    recovery = _validate_recovery(recovery_fields)
    if failed["full_relative"] <= recovery["tolerance"]:
        raise ValueError(
            "baseline must prove a failed PCD solve outside the unchanged gate"
        )

    residual_entries = recovery_records[_RESIDUAL_MARKER]
    if len(residual_entries) > 1:
        raise ValueError(
            f"multiple {_RESIDUAL_MARKER} records: only the first solve is "
            "attributable to the frozen system"
        )
    if residual_entries:
        residual_index, residual_fields = residual_entries[0]
        if residual_index < recovery_index:
            raise ValueError("recovery residual precedes the V42 recovery")
        residual = _validate_residual(residual_fields, rows)
        if (
            residual["krylov_status"] != 0
            or residual["iterations"]
            != recovery["primary_iterations"] + recovery["recovery_iterations"]
            or not _close(residual["full_relative"], recovery["true_relative"])
            or not _close(
                residual["momentum_relative_block"], recovery["momentum_relative"]
            )
            or not _close(
                residual["continuity_relative_block"],
                recovery["continuity_relative"],
            )
        ):
            raise ValueError("recovery residual contradicts the V42 recovery")

    return {
        "schema": "CFDX_BFS_PCD_BLOCKLOCAL_RECOVERY_V42/1",
        "original_system_fingerprint": first,
        "baseline_pcd_true_relative": failed["full_relative"],
        "recovery_count": 1,
        "first_recovery_true_relative": recovery["true_relative"],
        "frozen_linear_system_converged": True,
        "pure_pcd_convergence_proven": False,
        "global_physical_convergence_proven": False,
        "qualification": "LINEAR_RECOVERY_ONLY",
        "baseline_log": {
            "path": str(Path(base_path)),
            "sha256": hashlib.sha256(base_data).hexdigest(),
        },
        "recovery_log": {
            "path": str(Path(recovery_path)),
            "sha256": hashlib.sha256(recovery_data).hexdigest(),
        },
    }


def _check_output_target(input_paths: list[str], output_path: str) -> None:
    for input_path in input_paths:
        if os.path.abspath(input_path) == os.path.abspath(output_path):
            raise ValueError("output must not overwrite the log evidence")
    try:
        info = os.lstat(output_path)
    except FileNotFoundError:
        return
    if stat.S_ISLNK(info.st_mode):
        raise ValueError("output must not be a symlink")
    if not stat.S_ISREG(info.st_mode):
        raise ValueError("output must be a regular file")
    for protected in [*input_paths, __file__]:
        try:
            if os.path.samefile(protected, output_path):
                raise ValueError("output must not overwrite the log evidence")
        except FileNotFoundError:
            pass


def _write_atomic(output_path: str, payload: str) -> None:
    parent = os.path.dirname(os.path.abspath(output_path))
    Path(parent).mkdir(parents=True, exist_ok=True)
    mode = 0o644
    try:
        mode = stat.S_IMODE(os.lstat(output_path).st_mode)
    except FileNotFoundError:
        pass
    temporary = os.path.join(
        parent, f".{os.path.basename(output_path)}.{secrets.token_hex(8)}.tmp"
    )
    fd = os.open(
        temporary,
        os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0),
        mode,
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, output_path)
    except BaseException:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise
    try:
        dir_fd = os.open(parent, os.O_RDONLY)
        try:
            os.fsync(dir_fd)
        finally:
            os.close(dir_fd)
    except OSError:
        pass


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--pcd-log", type=Path, required=True)
    parser.add_argument("--recovery-log", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    arguments = list(sys.argv[1:] if argv is None else argv)
    if any(type(token) is not str for token in arguments):
        print("error: arguments must be text", file=sys.stderr)
        return 2
    seen: set[str] = set()
    for token in arguments:
        if token == "--":
            break
        name = token.split("=", 1)[0]
        if name in ("--pcd-log", "--recovery-log", "--output"):
            if name in seen:
                parser.print_usage(sys.stderr)
                print(f"error: duplicate option {name}", file=sys.stderr)
                return 2
            seen.add(name)
    try:
        namespace = parser.parse_args(arguments)
    except SystemExit as exc:  # argparse already printed usage/help
        return exc.code if type(exc.code) is int else 2
    try:
        base_path = _checked_path(namespace.pcd_log)
        recovery_path = _checked_path(namespace.recovery_log)
        output_path = _checked_path(namespace.output)
        _check_output_target([base_path, recovery_path], output_path)
        result = audit(base_path, recovery_path)
    except (TypeError, ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    try:
        _write_atomic(
            output_path,
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
        )
    except (OSError, ValueError) as exc:
        print(f"error: cannot write output: {exc}", file=sys.stderr)
        return 2
    print("PCD_BLOCKLOCAL_RECOVERY_V42_CERTIFIED linear_only=1 physical_qualified=0")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
