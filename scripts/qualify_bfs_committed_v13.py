"""Fail-closed V13 committed-state evidence. Trials and inner SST solves don't count.

The production solver emits GLOBAL_NONLINEAR_V8 on a *tentative* state and
GLOBAL_NONLINEAR_COMMITTED_V13 only after U,p,phi and SST transaction.commit().
A missing or truncated marker means the outer step is not proven accepted.

Only the exact producer records are accepted (steady_incompressible_solver.h):
  GLOBAL_NONLINEAR_V8 iteration=<iter> schur=<model> method=<0..5> U=<>
      p_continuity=<> k=<> omega=<> nut_closure=<> merit=<>
      accepted=<0|1> v83_progress_only=<0|1> qualified=0
  GLOBAL_NONLINEAR_COMMITTED_V13 iteration=<iter> U=<> p_continuity=<> k=<>
      omega=<> nut_closure=<> merit=<> converged=<0|1> qualified=0
  CFDX nonlinear iteration <iter> rejected; retry=<n>=1.. alpha_u=<>
      alpha_p=<> reason=<free text>
The V8 ``accepted`` flag and the committed ``converged`` flag are the same
producer value (global_nonlinear_v8.converged), so a matched pair must agree.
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

FIELDS = ("U", "p_continuity", "k", "omega", "nut_closure", "merit")

MAX_LOG_BYTES = 512 * 1024 * 1024
MAX_LINE_CHARS = 1024 * 1024
MAX_RECORDS = 1_000_000
MAX_PATH_CHARS = 4096
MAX_ITERATION = 10_000_000

_INT = r"(?:0|[1-9][0-9]*)"
_FLOAT = r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?"
_INT_RE = re.compile(_INT + r"\Z")
_FLOAT_RE = re.compile(_FLOAT + r"\Z")
# to_string(CoupledSchurModel), including its "unknown" fallback.
_SCHUR_MODELS = frozenset(
    {"block_local", "pcd", "lsc", "bfbt", "simple", "simplec", "unknown"}
)
_TRIAL_KEYS = (
    "iteration",
    "schur",
    "method",
    "U",
    "p_continuity",
    "k",
    "omega",
    "nut_closure",
    "merit",
    "accepted",
    "v83_progress_only",
    "qualified",
)
_COMMIT_KEYS = (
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
_REJECTION_RE = re.compile(
    rf"^CFDX nonlinear iteration ({_INT}) rejected; retry=({_INT}) "
    rf"alpha_u=({_FLOAT}) alpha_p=({_FLOAT}) reason=(\S(?:.*\S)?)\Z"
)
_MARKERS = (
    "GLOBAL_NONLINEAR_V8",
    "GLOBAL_NONLINEAR_COMMITTED_V13",
    "CFDX nonlinear iteration",
)


def _log_lines(log: object) -> list[str]:
    if type(log) is not str:
        raise ValueError("log must be text")
    if len(log) > MAX_LOG_BYTES or "\x00" in log:
        raise ValueError("log exceeds the size bound or holds NUL bytes")
    lines = log.splitlines()
    if len(lines) > MAX_RECORDS:
        raise ValueError("log holds too many lines")
    if any(len(line) > MAX_LINE_CHARS for line in lines):
        raise ValueError("log holds an overlong line")
    return lines


def _exact_fields(line: str, prefix: str, keys: tuple[str, ...]) -> dict:
    parts = line.split(" ")
    if len(parts) != len(keys) + 1 or parts[0] != prefix:
        raise ValueError(f"malformed {prefix} record")
    fields = {}
    for piece, key in zip(parts[1:], keys, strict=True):
        name, separator, value = piece.partition("=")
        if separator != "=" or name != key or not value or "=" in value:
            raise ValueError(f"malformed {prefix} record")
        fields[key] = value
    return fields


def _int_token(token: str, key: str, low: int, high: int) -> int:
    if len(token) > 16 or _INT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in global certificate")
    value = int(token)
    if not low <= value <= high:
        raise ValueError(f"invalid {key} in global certificate")
    return value


def _float_token(token: str, key: str, *, positive: bool = False) -> float:
    if token.lstrip("+-").lower() in ("nan", "inf", "infinity"):
        raise ValueError(f"nonfinite {key} in global certificate")
    if len(token) > 40 or _FLOAT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in global certificate")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {key} in global certificate")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise ValueError(f"underflowing {key} in global certificate")
    if positive and value <= 0:
        raise ValueError(f"invalid {key} in global certificate")
    if value < 0:
        raise ValueError(f"invalid {key} in global certificate")
    return value + 0.0


def _values(fields: dict) -> dict:
    values = {name: _float_token(fields[name], name) for name in FIELDS}
    if values["merit"] + 1e-12 < (1 - 1e-8) * max(
        values[k] for k in FIELDS if k != "merit"
    ):
        raise ValueError("global merit hides a physical component")
    return values


def parse(log: str) -> dict:
    pending: dict[int, list[dict]] = {}
    committed: list[dict] = []
    rejection_count = 0
    last_committed = 0
    last_event_iteration = 0
    last_rejection: tuple[int, int] | None = None
    for line in _log_lines(log):
        stripped = line.lstrip(" \t")
        marker = next(
            (
                name
                for name in _MARKERS
                if stripped == name or stripped.startswith((name + " ", name + "\t"))
            ),
            None,
        )
        if marker is None:
            continue
        if stripped != line:
            raise ValueError(f"unanchored {marker} record")
        if marker == "CFDX nonlinear iteration":
            match = _REJECTION_RE.fullmatch(line)
            if match is None:
                raise ValueError("malformed nonlinear rejection record")
            iteration = _int_token(match.group(1), "iteration", 1, MAX_ITERATION)
            retry = _int_token(match.group(2), "retry", 1, MAX_ITERATION)
            _float_token(match.group(3), "alpha_u", positive=True)
            _float_token(match.group(4), "alpha_p", positive=True)
            if iteration <= last_committed or iteration < last_event_iteration:
                raise ValueError("duplicate/reordered nonlinear rejection")
            if (
                last_rejection is not None
                and last_rejection[0] == iteration
                and retry <= last_rejection[1]
            ):
                raise ValueError("non-increasing nonlinear retry counter")
            last_rejection = (iteration, retry)
            last_event_iteration = iteration
            rejection_count += 1
            continue
        if marker == "GLOBAL_NONLINEAR_V8":
            fields = _exact_fields(line, marker, _TRIAL_KEYS)
            iteration = _int_token(fields["iteration"], "iteration", 1, MAX_ITERATION)
            if fields["schur"] not in _SCHUR_MODELS:
                raise ValueError("unknown Schur model in global certificate")
            # PressureVelocityAlgorithm: SIMPLE..COUPLED.
            _int_token(fields["method"], "method", 0, 5)
            values = _values(fields)
            accepted = _int_token(fields["accepted"], "accepted", 0, 1)
            _int_token(fields["v83_progress_only"], "v83_progress_only", 0, 1)
            if fields["qualified"] != "0":
                raise ValueError("tentative iteration cannot qualify BFS")
            if iteration <= last_committed or iteration < last_event_iteration:
                raise ValueError("duplicate/reordered tentative nonlinear iteration")
            last_event_iteration = iteration
            pending.setdefault(iteration, []).append(
                {"fields": values, "accepted": accepted}
            )
            continue
        fields = _exact_fields(line, marker, _COMMIT_KEYS)
        iteration = _int_token(fields["iteration"], "iteration", 1, MAX_ITERATION)
        values = _values(fields)
        converged = _int_token(fields["converged"], "converged", 0, 1)
        if fields["qualified"] != "0":
            raise ValueError("invalid committed/qualified flags")
        if iteration <= last_committed:
            raise ValueError("duplicate/reordered committed nonlinear iteration")
        if not pending.get(iteration):
            raise ValueError(
                "committed record without a preceding same-iteration trial"
            )
        matching = [
            i
            for i, trial in enumerate(pending[iteration])
            if trial["accepted"] == converged
            and all(
                math.isclose(trial["fields"][k], values[k], rel_tol=1e-8, abs_tol=1e-12)
                for k in FIELDS
            )
        ]
        if not matching:
            raise ValueError(
                "committed state differs from every tentative physical certificate"
            )
        del pending[iteration][matching[-1]]
        last_committed = iteration
        last_event_iteration = max(last_event_iteration, iteration)
        committed.append(
            {
                "iteration": iteration,
                "fields": values,
                "converged": converged == 1,
                "physical_qualified": False,
            }
        )
    return {
        "schema": "cfdx-bfs-committed-v13",
        "trial_count": sum(len(v) for v in pending.values()) + len(committed),
        "committed_count": len(committed),
        "rejected_retry_markers": rejection_count,
        "uncommitted_trial_count": sum(len(v) for v in pending.values()),
        "committed_states": committed,
        "all_committed_converged": bool(committed)
        and all(r["converged"] for r in committed),
        "physical_qualification": False,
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
        raise ValueError(f"log is missing or not accessible: {path}") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise ValueError(f"log must be a regular file, not a link: {path}")
    if info.st_size > MAX_LOG_BYTES:
        raise ValueError(f"log exceeds the {MAX_LOG_BYTES}-byte bound: {path}")
    try:
        descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    except OSError as exc:
        raise ValueError(f"log cannot be opened: {path}") from exc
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
    _check_ancestors(path, "output")
    if os.path.lexists(path):
        info = path.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
            raise ValueError("output must be a regular file, not a link")
        log_info = log_path.lstat()
        if (info.st_dev, info.st_ino) == (log_info.st_dev, log_info.st_ino):
            raise ValueError("output must not overwrite the log")
    elif os.path.abspath(path) == os.path.abspath(log_path):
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


def main(argv=None):
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print("BFS_COMMITTED_V13_ERROR: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--log", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--require-committed", action="store_true")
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
        result = parse(_read_log(log_path))
        _write_output(output_path, log_path, result)
        print(
            "BFS_COMMITTED_V13 committed=",
            result["committed_count"],
            "uncommitted=",
            result["uncommitted_trial_count"],
            "physical_qualified=0",
        )
        return 0 if (not args.require_committed or result["committed_count"]) else 3
    except (ValueError, OSError) as exc:
        print(f"BFS_COMMITTED_V13_ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
