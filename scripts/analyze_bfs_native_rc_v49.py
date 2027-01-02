"""Fail-closed, read-only V49 BFS native-flux forensic certificate.

The oracle is a diagnostic only. A successful evidence check NEVER grants
physical CFD qualification; the production nonlinear gates and independent
reference comparisons remain authoritative.

Only exact producer records are counted.  Per trial the solver prints one
NATIVE_RC_ORACLE_V49 record in exactly one of three forms: closed=1 with
the full native-flux field set, closed=0 after the whole 96-iteration
fixed-point budget (defect still above the 1e-10 tolerance), or closed=0
with the caught exception's free-text ``reason=``.  The relative
fixed-point defect is bounded by 2 (delta over the larger flux scale) and
the native continuity by 2 (each face feeds at most two divergences).
GLOBAL_NONLINEAR_COMMITTED_V13 merit also maxes the unprinted U_global
component, so it may exceed every printed component but must never hide
one.  Oracle trials and commits appear in producer order: oracle
(iteration, retry) keys strictly increase, commit iterations strictly
increase, and no trial follows its own iteration's commit.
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
_SUFFIX_KEYS = (
    "full_six_field_oracle_qualified",
    "physical_converged",
    "committed",
    "qualified",
)
_CLOSED_KEYS = (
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
    *_SUFFIX_KEYS,
)
_OPEN_KEYS = (
    "iteration",
    "retry",
    "closed",
    "fixed_point_iterations",
    "fixed_point_defect",
    "repeated_same_state",
    *_SUFFIX_KEYS,
)
_COMMIT_COMPONENTS = ("U", "p_continuity", "k", "omega", "nut_closure")
_COMMIT_KEYS = ("iteration", *_COMMIT_COMPONENTS, "merit", "converged", "qualified")
_ORACLE = "NATIVE_RC_ORACLE_V49"
_COMMIT = "GLOBAL_NONLINEAR_COMMITTED_V13"
_INT_RE = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_FLOAT_RE = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")
_FAILED_RE = re.compile(
    r"NATIVE_RC_ORACLE_V49 iteration=(0|[1-9][0-9]*) retry=(0|[1-9][0-9]*) "
    r"closed=0 reason=(.+) full_six_field_oracle_qualified=0 "
    r"physical_converged=0 committed=0 qualified=0\Z"
)


def _parse_record(line: str, marker: str, keys: tuple[str, ...]) -> dict[str, str]:
    parts = line.split(" ")
    if len(parts) != len(keys) + 1 or parts[0] != marker:
        raise ValueError("incomplete V49 evidence record")
    raw: dict[str, str] = {}
    for piece, key in zip(parts[1:], keys, strict=True):
        name, separator, value = piece.partition("=")
        if separator != "=" or name != key or "=" in value or not value:
            raise ValueError("incomplete V49 evidence record")
        raw[key] = value
    return raw


def _int_token(token: str, key: str, low: int, high: int) -> int:
    if len(token) > 16 or _INT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in V49 evidence")
    value = int(token)
    if not low <= value <= high:
        raise ValueError(f"invalid {key} in V49 evidence")
    return value


def _float_token(token: str, key: str) -> float:
    if len(token) > 40 or _FLOAT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in V49 evidence")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {key} in V49 evidence")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise ValueError(f"underflowing {key} in V49 evidence")
    if value < 0 or (value == 0.0 and token.startswith("-")):
        raise ValueError(f"invalid {key} in V49 evidence")
    return value + 0.0


def _check_suffix(raw: dict[str, str]) -> None:
    if any(raw[key] != "0" for key in _SUFFIX_KEYS):
        raise ValueError("V49 diagnostic claimed a forbidden qualification flag")


def _scan(log: str) -> tuple[list[dict[str, Any]], list[str]]:
    """Return validated oracle records and raw commit lines, in order."""
    if type(log) is not str:
        raise ValueError("invalid V49 log argument")
    if len(log) > MAX_LOG_BYTES or "\x00" in log or "\r" in log:
        raise ValueError("V49 log is oversized or holds NUL/CR bytes")
    lines = log.split("\n")
    if len(lines) > 2 * MAX_RECORDS + 1 or any(
        len(line) > MAX_LINE_CHARS for line in lines
    ):
        raise ValueError("V49 log holds too many or overlong lines")

    records: list[dict[str, Any]] = []
    commits: list[str] = []
    last_oracle_key: tuple[int, int] | None = None
    last_commit_iteration = 0
    for line in lines:
        if _ORACLE not in line and _COMMIT not in line:
            continue
        if len(records) + len(commits) >= MAX_RECORDS:
            raise ValueError("too many V49 evidence records")
        if line.startswith(_COMMIT + " "):
            if line.count(_COMMIT) != 1 or _ORACLE in line:
                raise ValueError("unanchored V49 evidence")
            raw = _parse_record(line, _COMMIT, _COMMIT_KEYS)
            iteration = _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION)
            if iteration <= last_commit_iteration or (
                last_oracle_key is not None and iteration < last_oracle_key[0]
            ):
                raise ValueError("V13 commit out of producer order")
            if raw["converged"] not in ("0", "1") or raw["qualified"] != "0":
                raise ValueError("V13 commit claimed physical qualification")
            components = [_float_token(raw[key], key) for key in _COMMIT_COMPONENTS]
            merit = _float_token(raw["merit"], "merit")
            if merit + 1e-12 < (1 - _PRINT_SLACK) * max(components):
                raise ValueError("global merit hides a physical component")
            last_commit_iteration = iteration
            commits.append(line)
            continue
        if not line.startswith(_ORACLE + " ") or line.count(_ORACLE) != 1:
            raise ValueError("unanchored V49 evidence")
        if _COMMIT in line:
            raise ValueError("unanchored V49 evidence")
        failed = _FAILED_RE.fullmatch(line)
        if failed is not None:
            reason = failed.group(3)
            if reason != reason.strip() or "  " in reason or "\t" in reason:
                raise ValueError("invalid V49 failure reason")
            iteration = _int_token(failed.group(1), "iteration", 1, MAX_ITERATION)
            retry = _int_token(failed.group(2), "retry", 0, MAX_ITERATION)
            record: dict[str, Any] = {"closed": False}
        else:
            parts = line.split(" ")
            if len(parts) == len(_CLOSED_KEYS) + 1:
                raw = _parse_record(line, _ORACLE, _CLOSED_KEYS)
                if raw["closed"] != "1":
                    raise ValueError("closed V49 shape without closed=1")
            elif len(parts) == len(_OPEN_KEYS) + 1:
                raw = _parse_record(line, _ORACLE, _OPEN_KEYS)
                if raw["closed"] != "0":
                    raise ValueError("open V49 shape without closed=0")
            else:
                raise ValueError("incomplete V49 evidence record")
            _check_suffix(raw)
            iteration = _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION)
            retry = _int_token(raw["retry"], "retry", 0, MAX_ITERATION)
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
            record = {"closed": raw["closed"] == "1"}
            if record["closed"]:
                if defect > _FIXED_POINT_TOLERANCE * (1 + 1e-9):
                    raise ValueError("V49 false fixed-point convergence certificate")
                scale = _float_token(
                    raw["native_flux_scale_linf"], "native_flux_scale_linf"
                )
                _float_token(raw["U"], "U")
                continuity = _float_token(raw["continuity"], "continuity")
                if continuity > 2.0 * (1 + 1e-9) or (scale == 0.0 and continuity):
                    raise ValueError("V49 continuity contradicts its flux scale")
                record["k"] = _float_token(raw["k"], "k")
                record["omega"] = _float_token(raw["omega"], "omega")
                gap_l1 = _float_token(raw["carrier_flux_gap_l1"], "carrier_flux_gap_l1")
                gap_linf = _float_token(
                    raw["carrier_flux_gap_linf"], "carrier_flux_gap_linf"
                )
                worst_face = _int_token(raw["worst_face"], "worst_face", 0, 10**15)
                if gap_linf == 0.0 and (gap_l1 != 0.0 or worst_face != 0):
                    raise ValueError("V49 carrier gap contradicts its worst face")
            else:
                # The producer only prints this shape once the whole
                # fixed-point budget is spent without closing.
                if iterations != _FIXED_POINT_BUDGET or (
                    defect <= _FIXED_POINT_TOLERANCE * (1 - 1e-9)
                ):
                    raise ValueError("open V49 record contradicts the fixed point")
        key = (iteration, retry)
        if iteration <= last_commit_iteration or (
            last_oracle_key is not None and key <= last_oracle_key
        ):
            raise ValueError("V49 trial out of producer order")
        last_oracle_key = key
        records.append(record)
    return records, commits


def validate(
    log: str, reference: str | None = None, min_closed: int = 1, min_commits: int = 1
) -> dict:
    for name, budget in (("min_closed", min_closed), ("min_commits", min_commits)):
        if type(budget) is not int or not 0 <= budget <= MAX_ITERATION:
            raise ValueError(f"invalid {name} argument")
    records, commits = _scan(log)
    if not records:
        raise ValueError("missing V49 production oracle evidence")
    closed = [record for record in records if record["closed"]]
    if len(closed) < min_closed:
        raise ValueError("not enough closed native flux evaluations")
    if len(commits) < min_commits:
        raise ValueError("not enough physical trial commits")
    if reference is not None:
        _, reference_commits = _scan(reference)
        if (
            len(reference_commits) < len(commits)
            or reference_commits[: len(commits)] != commits
        ):
            raise ValueError("production commitments changed under V49 probe")
    return {
        "status": "DIAGNOSTIC_ONLY_PHYSICAL_UNQUALIFIED",
        "qualified": False,
        "physical_converged": False,
        "native_oracle_evaluations": len(records),
        "native_flux_fixed_point_closed": len(closed),
        "global_commits": len(commits),
        "production_commits_match_reference": reference is not None,
        "max_closed_native_k": max((rec["k"] for rec in closed), default=None),
        "max_closed_native_omega": max((rec["omega"] for rec in closed), default=None),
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
        print("V49_NATIVE_RC_ERROR: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--log", required=True)
    parser.add_argument("--reference")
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
        reference_path = (
            _clean_path(args.reference, "reference")
            if args.reference is not None
            else None
        )
        output_path = _clean_path(args.output, "output")
        min_closed = _int_token(args.min_closed, "min-closed", 0, MAX_ITERATION)
        min_commits = _int_token(args.min_commits, "min-commits", 0, MAX_ITERATION)
        result = validate(
            _read_log(log_path),
            _read_log(reference_path) if reference_path is not None else None,
            min_closed,
            min_commits,
        )
        payload = json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        inputs = [log_path] + ([reference_path] if reference_path is not None else [])
        _write_output(output_path, inputs, payload)
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, OSError) as exc:
        print(f"V49_NATIVE_RC_ERROR: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
