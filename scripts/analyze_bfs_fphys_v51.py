"""Strict, read-only audit of experimental V51 candidate-state physical F(X).

Checks that V51 and uninstrumented production accept exactly the same states;
per-candidate replay is bitwise repeatable; the Rhie-Chow fixed point closes;
V50 scalar/vector parity is retained; and cross-couplings are observable.
No CFD physical validation is conferred by this parser.

Only exact producer records are counted, in producer order: per trial an
optional FPHYS_PARITY_V51 (only when the V50 vector is pending) precedes the
closed FPHYS_CANDIDATE_V51 carrying the same candidate fingerprint, then an
optional complete FPHYS_CROSS_V51 group (columns 0..5) may follow, and
GLOBAL_NONLINEAR_COMMITTED_V13 closes the iteration.  The baseline log must
carry the identical production commits and no V51 record at all.  A failed
(closed=0) candidate is producer-shaped but leaves the iteration without
closed evidence, so it rejects the log fail-closed.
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
_PRINT_SLACK = 2e-5
_CANDIDATE = "FPHYS_CANDIDATE_V51"
_PARITY = "FPHYS_PARITY_V51"
_CROSS = "FPHYS_CROSS_V51"
_PRODUCTION = "GLOBAL_NONLINEAR_COMMITTED_V13"
_MARKERS = (_CANDIDATE, _PARITY, _CROSS, _PRODUCTION)
_CANDIDATE_KEYS = (
    "iteration",
    "retry",
    "cells",
    "entries",
    "closed",
    "replay_identical",
    "flux_defect",
    "merit",
    "continuity",
    "k",
    "omega",
    "raw_u",
    "raw_k",
    "raw_omega",
    "fingerprint",
    "qualified",
    "committed",
)
_PARITY_KEYS = (
    "iteration",
    "max_normalized_gap",
    "worst_block",
    "worst_cell",
    "legacy_fingerprint",
    "candidate_fingerprint",
    "qualified",
)
_CROSS_KEYS = (
    "iteration",
    "column",
    "Ux",
    "Uy",
    "Uz",
    "continuity",
    "k",
    "omega",
    "qualified",
)
_PRODUCTION_COMPONENTS = ("U", "p_continuity", "k", "omega", "nut_closure")
_PRODUCTION_KEYS = (
    "iteration",
    *_PRODUCTION_COMPONENTS,
    "merit",
    "converged",
    "qualified",
)
_INT_RE = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_FLOAT_RE = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")
_FAILED_RE = re.compile(
    r"FPHYS_CANDIDATE_V51 iteration=(0|[1-9][0-9]*) retry=(0|[1-9][0-9]*) "
    r"closed=0 reason=(.+) qualified=0 committed=0\Z"
)


def _parse_record(line: str, marker: str, keys: tuple[str, ...]) -> dict[str, str]:
    parts = line.split(" ")
    if len(parts) != len(keys) + 1 or parts[0] != marker:
        raise ValueError("incomplete V51 evidence record")
    raw: dict[str, str] = {}
    for piece, key in zip(parts[1:], keys, strict=True):
        name, separator, value = piece.partition("=")
        if separator != "=" or name != key or "=" in value or not value:
            raise ValueError("incomplete V51 evidence record")
        raw[key] = value
    return raw


def _int_token(token: str, key: str, low: int, high: int) -> int:
    if len(token) > 20 or _INT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in V51 evidence")
    value = int(token)
    if not low <= value <= high:
        raise ValueError(f"invalid {key} in V51 evidence")
    return value


def _float_token(token: str, key: str) -> float:
    if len(token) > 40 or _FLOAT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in V51 evidence")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {key} in V51 evidence")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise ValueError(f"underflowing {key} in V51 evidence")
    if value < 0 or (value == 0.0 and token.startswith("-")):
        raise ValueError(f"invalid {key} in V51 evidence")
    return value + 0.0


def _check_text(text: object, label: str) -> list[str]:
    if type(text) is not str:
        raise ValueError(f"invalid {label} log argument")
    if len(text) > MAX_LOG_BYTES or "\x00" in text or "\r" in text:
        raise ValueError(f"{label} log is oversized or holds NUL/CR bytes")
    lines = text.split("\n")
    if len(lines) > 2 * MAX_RECORDS + 1 or any(
        len(line) > MAX_LINE_CHARS for line in lines
    ):
        raise ValueError(f"{label} log holds too many or overlong lines")
    return lines


def _marker_lines(lines: list[str]) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    for line in lines:
        present = [marker for marker in _MARKERS if marker in line]
        if not present:
            continue
        if len(present) != 1 or line.count(present[0]) != 1:
            raise ValueError("unanchored V51 evidence")
        if not line.startswith(present[0] + " "):
            raise ValueError("unanchored V51 evidence")
        out.append((present[0], line))
        if len(out) > MAX_RECORDS:
            raise ValueError("too many V51 evidence records")
    return out


def _parse_production(line: str) -> int:
    raw = _parse_record(line, _PRODUCTION, _PRODUCTION_KEYS)
    iteration = _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION)
    if raw["converged"] not in ("0", "1") or raw["qualified"] != "0":
        raise ValueError("production log falsely claims physical qualification")
    components = [_float_token(raw[key], key) for key in _PRODUCTION_COMPONENTS]
    merit = _float_token(raw["merit"], "merit")
    # Production merit also maxes an unprinted component: it may exceed every
    # printed component but must never hide one.
    if merit + 1e-12 < (1 - _PRINT_SLACK) * max(components):
        raise ValueError("global merit hides a physical component")
    return iteration


def _parse_candidate(line: str) -> dict[str, Any]:
    failed = _FAILED_RE.fullmatch(line)
    if failed is not None:
        reason = failed.group(3)
        if reason != reason.strip() or "  " in reason or "\t" in reason:
            raise ValueError("invalid V51 failure reason")
        raise ValueError("unclosed V51 candidate evaluation")
    raw = _parse_record(line, _CANDIDATE, _CANDIDATE_KEYS)
    if raw["closed"] != "1" or raw["replay_identical"] != "1":
        raise ValueError("unclosed or nondeterministic V51 candidate")
    if raw["qualified"] != "0" or raw["committed"] != "0":
        raise ValueError("V51 diagnostic falsely promotes an unaccepted state")
    cells = _int_token(raw["cells"], "cells", 1, 10**12)
    entries = _int_token(raw["entries"], "entries", 1, 6 * 10**12)
    if entries != 6 * cells:
        raise ValueError("wrong six-field residual length")
    record: dict[str, Any] = {
        "iteration": _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION),
        "retry": _int_token(raw["retry"], "retry", 0, MAX_ITERATION),
        "cells": cells,
        "fingerprint": _int_token(raw["fingerprint"], "fingerprint", 0, 2**64 - 1),
    }
    for key in (
        "flux_defect",
        "merit",
        "continuity",
        "k",
        "omega",
        "raw_u",
        "raw_k",
        "raw_omega",
    ):
        record[key] = _float_token(raw[key], key)
    if record["flux_defect"] > 1e-10 * (1 + 1e-12):
        raise ValueError("V51 Rhie-Chow flux not closed at strict tolerance")
    # Merit is the native max(U, continuity, k, omega); the printed
    # continuity is the L1 sum, so it is bounded by cells * merit.
    floor = max(record["k"], record["omega"], record["continuity"] / cells)
    if record["merit"] + 1e-12 < (1 - _PRINT_SLACK) * floor:
        raise ValueError("V51 merit hides a residual component")
    return record


def _parse_parity(line: str) -> dict[str, Any]:
    raw = _parse_record(line, _PARITY, _PARITY_KEYS)
    if raw["qualified"] != "0":
        raise ValueError("false V51 parity qualification")
    gap = _float_token(raw["max_normalized_gap"], "max_normalized_gap")
    if gap > 1e-9 * (1 + 1e-12):
        raise ValueError("V51 and V50 same-state operators disagree")
    return {
        "iteration": _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION),
        "gap": gap,
        "worst_block": _int_token(raw["worst_block"], "worst_block", 0, 5),
        "worst_cell": _int_token(raw["worst_cell"], "worst_cell", 0, 10**12),
        "legacy_fingerprint": _int_token(
            raw["legacy_fingerprint"], "legacy_fingerprint", 0, 2**64 - 1
        ),
        "candidate_fingerprint": _int_token(
            raw["candidate_fingerprint"], "candidate_fingerprint", 0, 2**64 - 1
        ),
    }


def _parse_cross(line: str) -> dict[str, Any]:
    raw = _parse_record(line, _CROSS, _CROSS_KEYS)
    if raw["qualified"] != "0":
        raise ValueError("false V51 directional qualification")
    record: dict[str, Any] = {
        "iteration": _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION),
        "column": _int_token(raw["column"], "column", 0, 5),
    }
    for key in ("Ux", "Uy", "Uz", "continuity", "k", "omega"):
        record[key] = _float_token(raw[key], key)
    return record


def audit(observed, baseline, min_commits=3, require_cross=False):
    if type(min_commits) is not int or not 0 <= min_commits <= MAX_ITERATION:
        raise ValueError("invalid min_commits argument")
    if type(require_cross) is not bool:
        raise ValueError("invalid require_cross argument")

    baseline_commits: list[str] = []
    last_baseline = 0
    for marker, line in _marker_lines(_check_text(baseline, "baseline")):
        if marker != _PRODUCTION:
            raise ValueError("baseline contains V51 observations")
        iteration = _parse_production(line)
        if iteration <= last_baseline:
            raise ValueError("baseline production commits out of order")
        last_baseline = iteration
        baseline_commits.append(line)
    if len(baseline_commits) < max(1, min_commits):
        raise ValueError("insufficient baseline production commits")

    observed_commits: list[str] = []
    samples: list[dict[str, Any]] = []
    parity_samples = 0
    cross_columns = 0
    cells_seen: int | None = None
    pending_parity: dict[str, Any] | None = None
    current: dict[str, Any] | None = None
    cross_group: list[dict[str, Any]] = []
    last_candidate_key: tuple[int, int] | None = None
    last_committed = 0
    candidates_this_iteration = 0
    open_iteration: int | None = None

    def finish_candidate() -> None:
        nonlocal cross_group
        if current is None:
            return
        if cross_group and len(cross_group) != 6:
            raise ValueError("incomplete V51 cross-field group")
        if require_cross and len(cross_group) != 6:
            raise ValueError("V51 missing cross-field perturbation")
        if require_cross:
            if cross_group[0]["k"] <= 0 or cross_group[0]["omega"] <= 0:
                raise ValueError("V51 velocity perturbation did not alter SST")
            if cross_group[4]["Ux"] <= 0 or cross_group[5]["Ux"] <= 0:
                raise ValueError("V51 turbulence perturbation did not alter momentum")
            if cross_group[3]["continuity"] <= 0:
                raise ValueError("V51 pressure perturbation did not alter continuity")
        cross_group = []

    for marker, line in _marker_lines(_check_text(observed, "observed")):
        if marker == _PARITY:
            finish_candidate()
            if pending_parity is not None:
                raise ValueError("V51 parity record without its candidate")
            pending_parity = _parse_parity(line)
            if pending_parity["iteration"] <= last_committed:
                raise ValueError("V51 parity record out of producer order")
            parity_samples += 1
            continue
        if marker == _CANDIDATE:
            finish_candidate()
            record = _parse_candidate(line)
            key = (record["iteration"], record["retry"])
            if last_candidate_key is not None and key <= last_candidate_key:
                raise ValueError("V51 candidate out of producer order")
            if record["iteration"] <= last_committed:
                raise ValueError("V51 candidate after its production commit")
            if open_iteration is None:
                open_iteration = record["iteration"]
            elif record["iteration"] != open_iteration:
                raise ValueError("V51 candidate before previous iteration committed")
            if cells_seen is None:
                cells_seen = record["cells"]
            elif record["cells"] != cells_seen:
                raise ValueError("V51 cell count changed within one log")
            if pending_parity is not None:
                parity = pending_parity
                pending_parity = None
                if parity["iteration"] != record["iteration"]:
                    raise ValueError("V51 parity record unmatched to candidate")
                if parity["candidate_fingerprint"] != record["fingerprint"]:
                    raise ValueError("V51 parity fingerprint differs from candidate")
                if parity["worst_cell"] >= record["cells"]:
                    raise ValueError("V51 parity worst cell out of range")
                if parity["gap"] == 0.0 and (
                    parity["legacy_fingerprint"] != parity["candidate_fingerprint"]
                ):
                    raise ValueError("V51 parity gap contradicts fingerprints")
            last_candidate_key = key
            current = record
            candidates_this_iteration += 1
            samples.append(record)
            continue
        if marker == _CROSS:
            if pending_parity is not None or current is None:
                raise ValueError("V51 cross record without its candidate")
            record = _parse_cross(line)
            if record["iteration"] != current["iteration"]:
                raise ValueError("V51 cross record unmatched to candidate")
            if record["column"] != len(cross_group):
                raise ValueError("V51 cross columns out of producer order")
            cross_group.append(record)
            cross_columns += 1
            continue
        # Production commit closes the iteration.
        finish_candidate()
        if pending_parity is not None:
            raise ValueError("V51 parity record without its candidate")
        iteration = _parse_production(line)
        if iteration <= last_committed:
            raise ValueError("observed production commits out of order")
        if (
            not candidates_this_iteration
            or current is None
            or current["iteration"] != iteration
        ):
            raise ValueError("missing V51 candidate evaluations")
        last_committed = iteration
        candidates_this_iteration = 0
        open_iteration = None
        current = None
        observed_commits.append(line)

    finish_candidate()
    if pending_parity is not None:
        raise ValueError("V51 parity record without its candidate")
    if candidates_this_iteration:
        raise ValueError("V51 candidate without its production commit")
    if observed_commits != baseline_commits:
        raise ValueError("V51 changed the accepted nonlinear trajectory")
    return {
        "status": "DIAGNOSTIC_ONLY_NOT_PHYSICALLY_QUALIFIED",
        "qualified": False,
        "committed": len(observed_commits),
        "attempted_candidates": len(samples),
        "parity_samples": parity_samples,
        "cross_columns": cross_columns,
        "max_rhie_chow_defect": max(s["flux_defect"] for s in samples),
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
        raise ValueError("missing or empty V51 log") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode) or not info.st_size:
        raise ValueError("missing or empty V51 log")
    if info.st_size > MAX_LOG_BYTES:
        raise ValueError(f"V51 log exceeds the {MAX_LOG_BYTES}-byte bound")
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
            raise ValueError("V51 log must be a bounded regular file")
        while True:
            chunk = os.read(descriptor, min(1024 * 1024, MAX_LOG_BYTES + 1 - total))
            if not chunk:
                break
            total += len(chunk)
            if total > MAX_LOG_BYTES:
                raise ValueError("V51 log exceeds the size bound")
            chunks.append(chunk)
    finally:
        os.close(descriptor)
    if not total:
        raise ValueError("missing or empty V51 log")
    try:
        return b"".join(chunks).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("V51 log is not UTF-8 text") from exc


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
        print("V51_FPHYS_ERROR: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--observed", required=True)
    parser.add_argument("--baseline", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--min-commits", default="3")
    parser.add_argument("--require-cross", action="store_true")
    try:
        seen: set[str] = set()
        for token in tokens:
            name = token.split("=", 1)[0]
            if name.startswith("--"):
                if name in seen:
                    raise ValueError(f"duplicate option {name}")
                seen.add(name)
        args = parser.parse_args(tokens)
        observed_path = _clean_path(args.observed, "observed")
        baseline_path = _clean_path(args.baseline, "baseline")
        output_path = _clean_path(args.output, "output")
        result = audit(
            _read_log(observed_path),
            _read_log(baseline_path),
            _int_token(args.min_commits, "min-commits", 0, MAX_ITERATION),
            args.require_cross,
        )
        payload = json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        _write_output(output_path, [observed_path, baseline_path], payload)
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, OSError) as exc:
        print(f"V51_FPHYS_ERROR: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
