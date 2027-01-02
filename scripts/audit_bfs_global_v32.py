"""Fail-closed external nonlinear convergence audit for CFDX BFS V32.

An SST internal accepted step never counts as an external U,p,k,omega commit.
The only evidence counted is the exact producer record
(steady_incompressible_solver.h):
  GLOBAL_NONLINEAR_COMMITTED_V13 iteration=<iter> U=<> p_continuity=<> k=<>
      omega=<> nut_closure=<> merit=<> converged=<0|1> qualified=0
The producer merit also maxes the unprinted global momentum component, so it
may exceed every printed component but must never hide one. Every committed
merit must strictly contract (except a repeated exact zero). This is NOT a
substitute for a NASA validation oracle.
"""

from __future__ import annotations

import argparse
import itertools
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
_REJECTION_RE = re.compile(
    r"CFDX nonlinear iteration (0|[1-9][0-9]*) rejected; "
    r"retry=([1-9][0-9]*) alpha_u=([^ ]+) alpha_p=([^ ]+) reason=(.+)\Z"
)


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
        raise ValueError("malformed committed-state evidence")
    raw = {}
    for piece, key in zip(parts[1:], _KEYS, strict=True):
        name, separator, value = piece.partition("=")
        if separator != "=" or name != key or not value or "=" in value:
            raise ValueError("malformed committed-state evidence")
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


def audit(log_text: str, min_commits: int = 3, tolerance: float = 1.0e-8):
    if type(min_commits) is not int or not 1 <= min_commits <= MAX_RECORDS:
        raise ValueError("invalid required number of commits")
    if (
        type(tolerance) not in (int, float)
        or not math.isfinite(tolerance)
        or tolerance <= 0
    ):
        raise ValueError("invalid physical threshold")
    if type(log_text) is not str:
        raise ValueError("log must be text")
    if len(log_text) > MAX_LOG_BYTES or "\x00" in log_text:
        raise ValueError("log exceeds the size bound or holds NUL bytes")
    lines = log_text.splitlines()
    if len(lines) > MAX_RECORDS or any(len(line) > MAX_LINE_CHARS for line in lines):
        raise ValueError("log holds too many or overlong lines")

    commits = []
    sst_internal_accepts = 0
    outer_rejections = 0
    for line in lines:
        stripped = line.lstrip(" \t")
        if stripped == _MARKER or stripped.startswith((_MARKER + " ", _MARKER + "\t")):
            if stripped != line:
                raise ValueError("unanchored committed-state evidence")
            commits.append(_parse_commit(line))
            if len(commits) > MAX_RECORDS:
                raise ValueError("too many committed states")
        elif stripped.startswith("SST_JFNK_V22 ") or stripped == "SST_JFNK_V22":
            if stripped != line:
                raise ValueError("unanchored SST_JFNK_V22 record")
            tokens = [
                token
                for token in line.split(" ")
                if token == "accepted=0" or token.startswith("accepted=")
            ]
            if len(tokens) != 1 or tokens[0] not in ("accepted=0", "accepted=1"):
                raise ValueError("malformed SST_JFNK_V22 accepted field")
            sst_internal_accepts += tokens[0] == "accepted=1"
        elif stripped.startswith("CFDX nonlinear iteration"):
            if stripped != line:
                raise ValueError("unanchored nonlinear rejection record")
            match = _REJECTION_RE.fullmatch(line)
            if match is None:
                raise ValueError("malformed nonlinear rejection record")
            _int_token(match.group(1), "iteration", 1, MAX_ITERATION)
            _int_token(match.group(2), "retry", 1, MAX_ITERATION)
            for token in (match.group(3), match.group(4)):
                if len(token) > 40 or _FLOAT_RE.fullmatch(token) is None:
                    raise ValueError("malformed nonlinear rejection record")
                if not math.isfinite(float(token)):
                    raise ValueError("malformed nonlinear rejection record")
            outer_rejections += 1

    for previous, current in itertools.pairwise(commits):
        if current["iteration"] <= previous["iteration"]:
            raise ValueError("non-increasing committed outer iteration")
        if not (
            current["merit"] < previous["merit"]
            or current["merit"] == previous["merit"] == 0.0
        ):
            raise ValueError("committed physical residual did not contract")
    for commit in commits:
        if commit["converged"] and (
            commit["merit"] > tolerance
            or any(commit[key] > tolerance for key in _COMPONENTS)
        ):
            raise ValueError("false physical convergence certificate")

    # A successful software run with accepted outer states is still not a
    # *physically converged* steady BFS until all independent gates certify.
    reached_target = (
        len(commits) >= min_commits
        and commits[-1]["converged"]
        and commits[-1]["merit"] <= tolerance
        and all(commits[-1][key] <= tolerance for key in _COMPONENTS)
    )
    return {
        "status": "PHYSICALLY_CONVERGED"
        if reached_target
        else "INCOMPLETE_UNCONVERGED",
        "qualified": reached_target,
        "committed_outer_states": len(commits),
        "required_commits": min_commits,
        "last_committed": commits[-1] if commits else None,
        "sst_internal_accepts": sst_internal_accepts,
        "outer_rejections": outer_rejections,
    }


def _clean_path(value: object, label: str) -> Path:
    if type(value) is not str or not value or len(value) > MAX_PATH_CHARS:
        raise ValueError(f"{label}: invalid path")
    if any(ord(char) < 32 or ord(char) == 127 for char in value):
        raise ValueError(f"{label}: invalid path")
    return Path(value)


def _read_log(path: Path) -> str:
    info = path.lstat()
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise ValueError(f"log must be a regular file, not a link: {path}")
    if info.st_size > MAX_LOG_BYTES:
        raise ValueError(f"log exceeds the {MAX_LOG_BYTES}-byte bound: {path}")
    descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    chunks = []
    total = 0
    try:
        opened = os.fstat(descriptor)
        if not stat.S_ISREG(opened.st_mode) or opened.st_size > MAX_LOG_BYTES:
            raise ValueError(f"log must be a bounded regular file: {path}")
        while True:
            chunk = os.read(descriptor, min(1024 * 1024, MAX_LOG_BYTES + 1 - total))
            if not chunk:
                break
            total += len(chunk)
            if total > MAX_LOG_BYTES:
                raise ValueError("log exceeds the size bound")
            chunks.append(chunk)
    finally:
        os.close(descriptor)
    try:
        return b"".join(chunks).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("log is not UTF-8 text") from exc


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
    def error(self, message):
        raise ValueError(message)


def _cli_int(token: str) -> int:
    try:
        return _int_token(token, "minimum-commits", 1, MAX_RECORDS)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def _cli_float(token: str) -> float:
    try:
        value = _float_token(token, "tolerance")
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc
    if value <= 0:
        raise argparse.ArgumentTypeError("tolerance must be positive")
    return value


def main(argv=None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print("AUDIT_BFS_GLOBAL_V32_ERROR: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("logfile")
    parser.add_argument("--output")
    parser.add_argument("--minimum-commits", type=_cli_int, default=3)
    parser.add_argument("--tolerance", type=_cli_float, default=1.0e-8)
    try:
        seen = set()
        for token in tokens:
            name = token.split("=", 1)[0]
            if name.startswith("--"):
                if name in seen:
                    raise ValueError(f"duplicate option {name}")
                seen.add(name)
        args = parser.parse_args(tokens)
        log_path = _clean_path(args.logfile, "log")
        output_path = (
            _clean_path(args.output, "output") if args.output is not None else None
        )
        if output_path is not None and os.path.abspath(output_path) == os.path.abspath(
            log_path
        ):
            raise ValueError("output must not overwrite the log")
        try:
            result = audit(_read_log(log_path), args.minimum_commits, args.tolerance)
        except (OSError, ValueError) as exc:
            result = {
                "status": "FAIL_INVALID_EVIDENCE",
                "qualified": False,
                "reason": str(exc),
            }
        data = json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        if output_path is not None:
            _write_output(output_path, log_path, data)
        print(data, end="")
        return 0 if result["qualified"] else 3
    except (ValueError, OSError) as exc:
        print(f"AUDIT_BFS_GLOBAL_V32_ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
