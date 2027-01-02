"""Fail-closed V27 first-attempt diagnostic. Never certifies BFS/NASA physics.

The producer (``sst_solver.h``) emits ``SST_JFNK_V22`` records with
canonical scientific numbers, 0/1 flags, ``inf`` sentinels for the
unaccepted subspace proposal and a trailing ``qualified=0``. Corrupt or
forged evidence is refused instead of reinterpreted: an ``iteration=100``
record is not the iteration-10 trace, a second iteration-10 record or a
``qualified=1`` row anywhere on the first attempt is not ignored, a
malformed ``v27_accepted`` is not "not accepted", coerced numbers
(underscores, ``30.9`` evaluations) and negative merits are not a
descent, and only a canonical anchored rejection record ends the first
attempt. An unaccepted search keeps its producer sentinels
(``v27_linf``/``v27_l2`` at ``inf``, radius/ratio/slope at 0, choice
``none``); finite values there would report a proposal that was never
accepted as measured. Two bases is legitimate (spatial and Picard
directions may both be inadmissible, leaving the two active-coordinate
bases), and the later V28/V29/V30 branches the producer can select are
accepted as selections.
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

from diagnose_bfs_sst_v26 import kv

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_PATH_CHARS = 4096
_MAX_ROWS = 1_000_000
_MAX_ITERATION = 10_000_000
_MAX_COUNT = 1_000_000

_MARKER = "SST_JFNK_V22"
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_REJECTED = re.compile(
    r"CFDX nonlinear iteration (?:0|[1-9][0-9]*) rejected; "
    r"retry=(?:0|[1-9][0-9]*)(?: |$)"
)
_SELECTED = {
    "none",
    "picard",
    "jfnk",
    "jfnk_block",
    "jfnk_spatial",
    "jfnk_spatial_log_v25",
    "jfnk_smooth_v26",
    "sst_subspace_trust_v27",
    "sst_adaptive_trust_v28",
    "sst_pseudo_transient_v29",
    "sst_coupled_ptc_v30",
}
_CHOICES = {"projected_l2_cauchy", "active_linf_restoration"}


def _number(row: dict[str, str], key: str) -> float:
    raw = row.get(key)
    if raw is None or not _NUMBER.fullmatch(raw):
        raise ValueError(f"missing or malformed V27 key: {key}")
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"V27 key overflows a double: {key}")
    if value == 0.0 and any(char in "123456789" for char in raw):
        raise ValueError(f"V27 key underflows to zero: {key}")
    return value + 0.0  # normalize -0.0


def _count(row: dict[str, str], key: str) -> int:
    raw = row.get(key)
    if raw is None or not _INTEGER.fullmatch(raw) or len(raw) > 16:
        raise ValueError(f"missing or malformed V27 count: {key}")
    value = int(raw)
    if value > _MAX_COUNT:
        raise ValueError(f"V27 count out of bounds: {key}")
    return value


def _flag(row: dict[str, str], key: str) -> bool:
    raw = row.get(key)
    if raw not in ("0", "1"):
        raise ValueError(f"V27 flag must be exactly 0 or 1: {key}")
    return raw == "1"


def first_attempt(log: str) -> dict:
    # The first attempted outer state is the only comparable one. A retry
    # may use a modified damping configuration and is NOT the same experiment.
    if type(log) is not str:
        raise ValueError("log must be text")
    trace: dict[str, str] | None = None
    rows_seen = 0
    last_iteration = 0
    for line in log.splitlines():
        if line.startswith("CFDX nonlinear iteration "):
            if _REJECTED.match(line):
                break  # first attempt ends at its canonical rejection
            if "rejected" in line:
                raise ValueError(f"malformed rejected-step record {line[:64]!r}")
            continue
        if line != _MARKER and not line.startswith(_MARKER + " "):
            continue
        rows_seen += 1
        if rows_seen > _MAX_ROWS:
            raise ValueError("too many SST_JFNK_V22 records")
        row = kv(line)
        qualified = row.get("qualified")
        if qualified is not None and qualified != "0":
            raise ValueError("diagnostic row must never assert BFS certification")
        for flag in ("v26_active", "v27_active", "v27_accepted", "accepted"):
            if flag in row:
                _flag(row, flag)
        raw_iteration = row.get("iteration")
        if (
            raw_iteration is None
            or not _INTEGER.fullmatch(raw_iteration)
            or len(raw_iteration) > 16
        ):
            raise ValueError("malformed SST_JFNK_V22 iteration")
        iteration = int(raw_iteration)
        if not 1 <= iteration <= _MAX_ITERATION:
            raise ValueError("SST_JFNK_V22 iteration out of bounds")
        if iteration <= last_iteration:
            raise ValueError("duplicated or non-monotonic SST_JFNK_V22 record")
        last_iteration = iteration
        if iteration == 10:
            trace = row
    if trace is None:
        raise ValueError("no V27 first-attempt iteration-10 trace")
    if trace.get("v27_active") != "1" or trace.get("v26_active") != "1":
        raise ValueError("V27 opt-in not present in tested first attempt")
    if trace.get("qualified") != "0":
        raise ValueError("diagnostic cannot qualify a BFS solution")

    before = _number(trace, "old_merit")
    after = _number(trace, "new_merit")
    baseline_l2 = _number(trace, "v26_l2_before")
    if before <= 0 or after < 0 or baseline_l2 <= 0:
        raise ValueError("invalid nonlinear merit")
    active = _flag(trace, "v27_accepted")
    selected = trace.get("selected")
    if selected not in _SELECTED:
        raise ValueError("unknown selected branch")
    if "accepted" in trace and _flag(trace, "accepted") != (selected != "none"):
        raise ValueError("accepted flag contradicts selected branch")
    if selected == "sst_subspace_trust_v27" and not active:
        raise ValueError("unavailable V27 step selected")
    if selected == "none":
        if after != before:
            raise ValueError("no selection but physical Linf changed")
    elif not after < before:
        raise ValueError("selected step has no true physical Linf descent")
    attempts = _count(trace, "v27_evaluations")
    bases = _count(trace, "v27_bases")
    valid = _count(trace, "v27_valid")
    if bases not in (0, 2, 3, 4) or valid > attempts:
        raise ValueError("V27 basis/evaluation accounting invalid")
    if active:
        if bases < 2 or valid < 1:
            raise ValueError("V27 basis/evaluation accounting invalid")
        proposed = _number(trace, "v27_linf")
        l2 = _number(trace, "v27_l2")
        radius = _number(trace, "v27_radius")
        ratio = _number(trace, "v27_ratio")
        slope = _number(trace, "v27_slope")
        if proposed < 0 or l2 < 0:
            raise ValueError("invalid nonlinear merit")
        if not (
            0 < radius <= 1.5
            and ratio > 1e-3
            and slope < 0
            and l2 < baseline_l2 * (1 - 1e-9 * radius)
            and proposed < before * (1 - 1e-9 * radius)
        ):
            raise ValueError("V27 candidate fails one of its physical gates")
        if trace.get("v27_choice") not in _CHOICES:
            raise ValueError("unsupported V27 direction type")
    else:
        # The producer leaves the unaccepted proposal at its sentinels.
        if (
            trace.get("v27_linf") != "inf"
            or trace.get("v27_l2") != "inf"
            or _number(trace, "v27_radius") != 0
            or _number(trace, "v27_ratio") != 0
            or _number(trace, "v27_slope") != 0
            or trace.get("v27_choice") != "none"
        ):
            raise ValueError("unaccepted V27 proposal carries finite selection")
    return {
        "v27_accepted": active,
        "v27_selected": selected == "sst_subspace_trust_v27",
        "v27_evaluations": attempts,
        "v27_bases": bases,
        "physical_linf_before": before,
        "physical_linf_after": after,
        "sst_converged": False,
        "bfs_converged": False,
        "nasa_validated": False,
    }


def _checked_path(path: object) -> str:
    if isinstance(path, (str, os.PathLike)):
        text = os.fspath(path)
        if type(text) is not str:
            raise ValueError("log path must be a text path")
    else:
        raise TypeError("log path must be a path")
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError("log path must be a bounded non-empty path")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in text):
        raise ValueError("log path must not contain control characters")
    return text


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


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path)
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:  # argparse already printed usage/help
        return exc.code if type(exc.code) is int else 2
    try:
        data = _read_bounded(_checked_path(args.log))
        try:
            log = data.decode("utf-8")
        except UnicodeDecodeError:
            raise ValueError("log is not valid UTF-8") from None
        payload = json.dumps(first_attempt(log), indent=2, allow_nan=False)
    except (TypeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    try:
        print(payload)
    except BrokenPipeError:
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
