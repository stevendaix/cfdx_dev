"""Fail-closed evidence of multiple *committed* physical state contractions.

Not a BFS experimental qualification: true reattachment/Cf/profiles and ALL
physical convergence gates must be assessed separately. Ignore candidates.

Only the exact producer record is accepted (steady_incompressible_solver.h,
ledger in global_nonlinear_contraction_v14.h):
  GLOBAL_CONTRACTION_COMMITTED_V14 iteration=<iter> committed=<n>
      contractions=<n> merit=<> converged=<0|1> qualified=0
The first committed state is the baseline (committed=1, contractions=0);
each later state increments both counters by one under the same operator
(an operator change resets contractions in the producer and is rejected
here) and its merit must contract by ``max_ratio`` from a positive merit.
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

MAX_LOG_BYTES = 512 * 1024 * 1024
MAX_LINE_CHARS = 1024 * 1024
MAX_RECORDS = 1_000_000
MAX_PATH_CHARS = 4096
MAX_ITERATION = 10_000_000

_MARKER = "GLOBAL_CONTRACTION_COMMITTED_V14"
_KEYS = ("iteration", "committed", "contractions", "merit", "converged", "qualified")
_INT_RE = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_FLOAT_RE = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")


class QualificationError(ValueError):
    pass


def _log_lines(log: object) -> list[str]:
    if type(log) is not str:
        raise QualificationError("log must be text")
    if len(log) > MAX_LOG_BYTES or "\x00" in log:
        raise QualificationError("log exceeds the size bound or holds NUL bytes")
    lines = log.splitlines()
    if len(lines) > MAX_RECORDS:
        raise QualificationError("log holds too many lines")
    if any(len(line) > MAX_LINE_CHARS for line in lines):
        raise QualificationError("log holds an overlong line")
    return lines


def _exact_fields(line: str) -> dict:
    parts = line.split(" ")
    if len(parts) != len(_KEYS) + 1 or parts[0] != _MARKER:
        raise QualificationError("malformed committed contraction record")
    fields = {}
    for piece, key in zip(parts[1:], _KEYS, strict=True):
        name, separator, value = piece.partition("=")
        if separator != "=" or name != key or not value or "=" in value:
            raise QualificationError("malformed committed contraction record")
        fields[key] = value
    return fields


def _int_token(token: str, key: str, low: int, high: int) -> int:
    if len(token) > 16 or _INT_RE.fullmatch(token) is None:
        raise QualificationError(f"invalid {key} in contraction record")
    value = int(token)
    if not low <= value <= high:
        raise QualificationError(f"invalid {key} in contraction record")
    return value


def _merit_token(token: str) -> float:
    if len(token) > 40 or _FLOAT_RE.fullmatch(token) is None:
        raise QualificationError("invalid merit in contraction record")
    value = float(token)
    if not math.isfinite(value):
        raise QualificationError("nonfinite merit in contraction record")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise QualificationError("underflowing merit in contraction record")
    if value < 0 or (value == 0.0 and token.startswith("-")):
        raise QualificationError("invalid physical merit")
    return value + 0.0


def certify(log: str, *, minimum_commits: int = 3, max_ratio: float = 0.995) -> dict:
    if type(minimum_commits) is not int or not 3 <= minimum_commits <= MAX_RECORDS:
        raise QualificationError("invalid proof controls")
    if (
        type(max_ratio) not in (int, float)
        or not math.isfinite(max_ratio)
        or not 0 < max_ratio < 1
    ):
        raise QualificationError("invalid proof controls")
    records = []
    for line in _log_lines(log):
        stripped = line.lstrip(" \t")
        if not (
            stripped == _MARKER or stripped.startswith((_MARKER + " ", _MARKER + "\t"))
        ):
            continue
        if stripped != line:
            raise QualificationError("unanchored committed contraction record")
        fields = _exact_fields(line)
        r = {
            "iteration": _int_token(fields["iteration"], "iteration", 1, MAX_ITERATION),
            "committed": _int_token(fields["committed"], "committed", 1, MAX_RECORDS),
            "contractions": _int_token(
                fields["contractions"], "contractions", 0, MAX_RECORDS
            ),
            "merit": _merit_token(fields["merit"]),
            "converged": _int_token(fields["converged"], "converged", 0, 1),
            "qualified": _int_token(fields["qualified"], "qualified", 0, 0),
        }
        if records:
            old = records[-1]
            if (
                r["iteration"] <= old["iteration"]
                or r["committed"] != old["committed"] + 1
            ):
                raise QualificationError("duplicate/noncommitted/skip iteration")
            # A reset of the streak is allowed only on an explicitly observed
            # operator change; this proof requires one identical operator.
            if r["contractions"] != old["contractions"] + 1:
                raise QualificationError("operator changed or contraction ledger reset")
            if old["merit"] <= 0 or not (
                r["merit"] <= max_ratio * old["merit"] * (1 + 1e-12)
            ):
                raise QualificationError("merit did not contract")
        else:
            if r["committed"] != 1 or r["contractions"] != 0:
                raise QualificationError("missing first accepted baseline")
        records.append(r)
        if len(records) > MAX_RECORDS:
            raise QualificationError("too many committed contraction records")
    if len(records) < minimum_commits:
        raise QualificationError(
            f"only {len(records)} committed states; need {minimum_commits}"
        )
    return {
        "schema": "CFDX-BFS-GLOBAL-CONTRACTION-V14",
        "committed": len(records),
        "contractions": len(records) - 1,
        "initial_merit": records[0]["merit"],
        "final_merit": records[-1]["merit"],
        "strict_contraction_proved": True,
        "physical_converged": bool(records[-1]["converged"]),
        "bfs_driver_seegmiller_qualified": False,
        "states": records,
    }


def _clean_path(value: object, label: str) -> Path:
    if type(value) is not str or not value or len(value) > MAX_PATH_CHARS:
        raise ValueError(f"{label}: invalid path")
    if any(ord(char) < 32 or ord(char) == 127 for char in value):
        raise ValueError(f"{label}: invalid path")
    return Path(value)


def _read_log(path: Path) -> str:
    try:
        info = path.lstat()
    except OSError as exc:
        raise QualificationError(f"log is missing or not accessible: {path}") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise QualificationError(f"log must be a regular file, not a link: {path}")
    if info.st_size > MAX_LOG_BYTES:
        raise QualificationError(f"log exceeds the {MAX_LOG_BYTES}-byte bound: {path}")
    try:
        descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    except OSError as exc:
        raise QualificationError(f"log cannot be opened: {path}") from exc
    chunks = []
    total = 0
    try:
        opened = os.fstat(descriptor)
        if not stat.S_ISREG(opened.st_mode) or opened.st_size > MAX_LOG_BYTES:
            raise QualificationError(f"log must be a bounded regular file: {path}")
        while True:
            chunk = os.read(descriptor, min(1024 * 1024, MAX_LOG_BYTES + 1 - total))
            if not chunk:
                break
            total += len(chunk)
            if total > MAX_LOG_BYTES:
                raise QualificationError("log exceeds the size bound")
            chunks.append(chunk)
    finally:
        os.close(descriptor)
    try:
        return b"".join(chunks).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise QualificationError("log is not UTF-8 text") from exc


def _check_ancestors(path: Path, label: str) -> None:
    """Refuse a symlinked ancestor for the evidence output."""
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


def _write_output(path: Path, log_path: Path, payload: dict) -> None:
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
            stream.write(json.dumps(payload, indent=2, allow_nan=False) + "\n")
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
    def error(self, message):
        raise ValueError(message)


def main(argv=None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print(
            "BFS_GLOBAL_CONTRACTION_V14_ERROR: invalid argument list", file=sys.stderr
        )
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--log", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--min-commits", default="3")
    try:
        seen = set()
        for token in tokens:
            name = token.split("=", 1)[0]
            if name.startswith("--"):
                if name in seen:
                    raise ValueError(f"duplicate option {name}")
                seen.add(name)
        args = parser.parse_args(tokens)
        log_path = _clean_path(args.log, "log")
        output_path = _clean_path(args.output, "output")
        if _INT_RE.fullmatch(args.min_commits) is None or len(args.min_commits) > 16:
            raise ValueError("invalid --min-commits")
        minimum_commits = int(args.min_commits)
        if not 3 <= minimum_commits <= MAX_RECORDS:
            raise ValueError("invalid --min-commits")
        try:
            result = certify(_read_log(log_path), minimum_commits=minimum_commits)
        except QualificationError as exc:
            result = {
                "schema": "CFDX-BFS-GLOBAL-CONTRACTION-V14",
                "strict_contraction_proved": False,
                "bfs_driver_seegmiller_qualified": False,
                "reason": str(exc),
            }
            _write_output(output_path, log_path, result)
            return 3
        _write_output(output_path, log_path, result)
        return 0
    except (ValueError, OSError) as exc:
        print(f"BFS_GLOBAL_CONTRACTION_V14_ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
