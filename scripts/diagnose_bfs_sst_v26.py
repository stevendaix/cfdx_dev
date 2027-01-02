"""Fail-closed first-attempt V26 log-Jv/L2 audit, never a BFS certification.

The producer (``sst_solver.h``) emits ``SST_JFNK_V22`` records with
canonical scientific numbers, 0/1 flags, ``inf`` sentinels for the
unaccepted smooth proposal and a trailing ``qualified=0``. Corrupt or
forged evidence is refused instead of reinterpreted: duplicate keys must
not let a later ``qualified=0`` hide an earlier claim, a missing or
non-zero ``qualified`` is not an unqualified record, coerced numbers
(underscores, unicode digits, ``7.0`` evaluations) and negative selected
merits are not a descent, and only a canonical anchored rejection record
ends the first attempt (a ``retry=1`` substring elsewhere is noise).
``kv`` is shared with the V27/V28 diagnostics, so it keeps accepting the
producer's free-text ``reason=`` tail while refusing duplicate keys and
bare junk elsewhere. A producer ``inf`` best-trial sentinel (no valid
trial) is reported as ``None`` so the JSON stays strict.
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

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_PATH_CHARS = 4096
_MAX_ROWS = 1_000_000
_MAX_LINE_CHARS = 16_384
_MAX_FIELDS = 512
_MAX_VALUE_CHARS = 4096
_MAX_ITERATION = 10_000_000

_MARKER = "SST_JFNK_V22"
_KEY = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
# Canonical producer numbers: plain or scientific decimal, no sign-plus, no
# leading zeros, no underscores/unicode digits (float() would coerce those).
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
# Canonical producer rejection record (steady_incompressible_solver.h); a
# bare substring such as "retry=1" inside other text is not a boundary.
_REJECTED = re.compile(
    r"CFDX nonlinear iteration (?:0|[1-9][0-9]*) rejected; "
    r"retry=(?:0|[1-9][0-9]*)(?: |$)"
)
_SELECTED = {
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
    "none",
}


def kv(line: str) -> dict[str, str]:
    """Parse one producer ``key=value`` record, refusing ambiguous fields.

    Duplicate keys and bare tokens are corrupt evidence. The only bare
    tokens the producer emits are the leading record marker and the
    free-text words after a ``reason=``/``*_reason=`` field (which may
    contain spaces), so those are the only ones tolerated.
    """
    if type(line) is not str:
        raise ValueError("record must be text")
    if len(line) > _MAX_LINE_CHARS:
        raise ValueError("record exceeds the line-length cap")
    tokens = line.split()
    if tokens and tokens[0] == _MARKER:
        tokens = tokens[1:]
    if not tokens:
        raise ValueError("record carries no fields")
    if len(tokens) > _MAX_FIELDS:
        raise ValueError("record exceeds the field cap")
    row: dict[str, str] = {}
    in_reason = False
    for token in tokens:
        key, separator, value = token.partition("=")
        if not separator:
            if in_reason:
                continue  # free-text continuation of a reason= field
            raise ValueError(f"malformed record field {token[:64]!r}")
        if (
            not _KEY.fullmatch(key)
            or not value
            or len(value) > _MAX_VALUE_CHARS
            or "�" in value
            or any(ord(char) < 0x20 or ord(char) == 0x7F for char in value)
        ):
            raise ValueError(f"malformed record field {token[:64]!r}")
        if key in row:
            raise ValueError(f"duplicate record field {key}")
        row[key] = value
        in_reason = key == "reason" or key.endswith("_reason")
    return row


def _number(row: dict[str, str], key: str) -> float:
    raw = row.get(key)
    if raw is None or not _NUMBER.fullmatch(raw):
        raise ValueError(f"missing or malformed V26 key: {key}")
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"V26 key overflows a double: {key}")
    if value == 0.0 and any(char in "123456789" for char in raw):
        raise ValueError(f"V26 key underflows to zero: {key}")
    return value + 0.0  # normalize -0.0


def _flag(row: dict[str, str], key: str) -> bool:
    raw = row.get(key)
    if raw not in ("0", "1"):
        raise ValueError(f"V26 flag must be exactly 0 or 1: {key}")
    return raw == "1"


def first_attempt(log: str) -> dict:
    if type(log) is not str:
        raise ValueError("log must be text")
    candidates: list[tuple[int, dict[str, str]]] = []
    rows_seen = 0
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
        for flag in ("v26_active", "v26_jvp_available"):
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
        if row.get("v26_active") == "1" and row.get("v26_jvp_available") == "1":
            if candidates and iteration <= candidates[-1][0]:
                raise ValueError("duplicated or non-monotonic V26 audit record")
            candidates.append((iteration, row))
    if not candidates:
        raise ValueError("no V26 multiscale audit on first physical attempt")
    row = candidates[-1][1]
    if row.get("qualified") != "0":
        raise ValueError("diagnostic row must never assert BFS certification")

    steps = [_number(row, f"v26_jvp_h{i}") for i in (1, 2, 3)]
    if not (0.01 >= steps[0] > steps[1] > steps[2] > 0):
        raise ValueError("non-decreasing difference scale")
    mismatch = _number(row, "v26_jvp_max_disagreement")
    if mismatch < 0 or row.get("v26_jvp_evaluations") != "7":
        raise ValueError("invalid log Jacobian audit")
    baseline_l2 = _number(row, "v26_l2_before")
    baseline_linf = _number(row, "old_merit")
    selected_linf = _number(row, "new_merit")
    if baseline_l2 <= 0 or baseline_linf <= 0 or selected_linf < 0:
        raise ValueError("invalid nonlinear merit")
    # best_trial is the minimum over every trial: inf when none was valid,
    # and it may exceed the baseline when every trial was worse.
    if row.get("v26_l2_best_trial") == "inf":
        best_trial = None
    else:
        best_trial = _number(row, "v26_l2_best_trial")
        if best_trial < 0:
            raise ValueError("invalid nonlinear merit")
    smooth = _flag(row, "v26_l2_accepted")
    selected = row.get("selected")
    if selected not in _SELECTED:
        raise ValueError("unknown selected solver branch")
    if "accepted" in row and _flag(row, "accepted") != (selected != "none"):
        raise ValueError("accepted flag contradicts selected branch")
    alpha = _number(row, "v26_alpha")
    if smooth:
        l2 = _number(row, "v26_l2_selected")
        physical = _number(row, "v26_linf_selected")
        if l2 < 0 or physical < 0:
            raise ValueError("invalid nonlinear merit")
        if best_trial is None or best_trial > l2:
            raise ValueError("best trial contradicts selected L2 candidate")
        if not (
            0 < alpha <= 1
            and l2 < baseline_l2 * (1 - 1e-9 * alpha)
            and physical < baseline_linf * (1 - 1e-9 * alpha)
        ):
            raise ValueError("V26 would promote L2-only or non-descent step")
    else:
        # The producer leaves the unaccepted proposal at its sentinels:
        # alpha=0 and inf selected merits. Finite values here would be a
        # proposal that was never accepted being reported as measured.
        if (
            alpha != 0
            or row.get("v26_l2_selected") != "inf"
            or row.get("v26_linf_selected") != "inf"
        ):
            raise ValueError("unaccepted V26 proposal carries finite selection")
        if selected == "jfnk_smooth_v26":
            raise ValueError("selected unavailable smooth candidate")
    if selected == "none":
        if selected_linf != baseline_linf:
            raise ValueError("no selection but physical Linf changed")
    elif not selected_linf < baseline_linf:
        raise ValueError("final selection did not reduce true physical Linf")
    return {
        "jvp_perturbations": steps,
        "maximum_directional_difference": mismatch,
        "l2_before": baseline_l2,
        "l2_best_trial": best_trial,
        "l2_proposal_physically_admissible": smooth,
        "selected_solver": selected,
        "physical_linf_before": baseline_linf,
        "physical_linf_after": selected_linf,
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
