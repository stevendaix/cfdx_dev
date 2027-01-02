"""Fail-closed SST V29 first-outer-attempt diagnostic.

Only scores the first fully recorded SST stagnation and matching iteration-10
proposal. Never certifies SST, outer-state convergence, or NASA validation.

The producer (``sst_solver.h``) emits ``SST_JFNK_V22`` records with
canonical numbers, 0/1 flags, ``inf`` sentinels for an unmeasured V29
candidate and a trailing ``qualified=0``; at iteration 10 an active V29
always probes, an inactive one reports ``v29_reason=disabled`` with zero
shifted rows, and the pseudo-time CFL only moves when the V29 candidate
actually wins the final selection (x2 for a fractional gain above 0.1,
x1.25 otherwise, capped at 16). Corrupt or forged evidence is refused
instead of reinterpreted: duplicate keys, a second iteration-10 record or
a ``qualified=1`` row anywhere before the stagnation, coerced numbers
(underscores, fractional row counts), negative candidate merits, a
stagnation with fewer than three identical steps, and a rejection record
before the stagnation (the stall then belongs to a retry) are not a
first attempt. The later V30 branch the producer can select is accepted
as a selection.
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
_MAX_COUNT = 10**12

_MARKER = "SST_JFNK_V22"
_STALL_MARKER = "SST_FP64_PRECISION_STALL_V14"
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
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
}
_ALPHAS = {1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.0078125}
_MIN_CFL = 1.0 / 128.0
_MAX_CFL = 16.0


def _number(row: dict[str, str], key: str) -> float:
    raw = row.get(key)
    if raw is None or not _NUMBER.fullmatch(raw):
        raise ValueError(f"missing or malformed V29 key: {key}")
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"V29 key overflows a double: {key}")
    if value == 0.0 and any(char in "123456789" for char in raw):
        raise ValueError(f"V29 key underflows to zero: {key}")
    return value + 0.0  # normalize -0.0


def _count(row: dict[str, str], key: str) -> int:
    raw = row.get(key)
    if raw is None or not _INTEGER.fullmatch(raw) or len(raw) > 16:
        raise ValueError(f"missing or malformed V29 count: {key}")
    value = int(raw)
    if value > _MAX_COUNT:
        raise ValueError(f"V29 count out of bounds: {key}")
    return value


def _flag(row: dict[str, str], key: str) -> bool:
    raw = row.get(key)
    if raw not in ("0", "1"):
        raise ValueError(f"V29 flag must be exactly 0 or 1: {key}")
    return raw == "1"


def _sentinel_or_number(row: dict[str, str], key: str) -> float | None:
    """Producer ``inf`` sentinel (unmeasured) as None, else a canonical number."""
    if row.get(key) == "inf":
        return None
    return _number(row, key)


def first_attempt(text: str, *, expected_active: bool) -> dict:
    if type(text) is not str:
        raise ValueError("log must be text")
    trace: dict[str, str] | None = None
    stall: dict[str, str] | None = None
    rows_seen = 0
    last_iteration = 0
    for line in text.splitlines():
        if line.startswith("CFDX nonlinear iteration "):
            if _REJECTED.match(line):
                break  # first attempt ends at its canonical rejection
            if "rejected" in line:
                raise ValueError(f"malformed rejected-step record {line[:64]!r}")
            continue
        if line == _STALL_MARKER or line.startswith(_STALL_MARKER + " "):
            stall = kv(_MARKER + line[len(_STALL_MARKER) :])
            break  # later records belong to another attempt
        if line != _MARKER and not line.startswith(_MARKER + " "):
            continue
        rows_seen += 1
        if rows_seen > _MAX_ROWS:
            raise ValueError("too many SST_JFNK_V22 records")
        row = kv(line)
        qualified = row.get("qualified")
        if qualified is not None and qualified != "0":
            raise ValueError("diagnostic row must never assert BFS certification")
        for flag in ("v29_active", "v29_probe", "v29_available", "accepted"):
            if flag in row:
                _flag(row, flag)
        iteration = _count(row, "iteration")
        if not 1 <= iteration <= _MAX_ITERATION:
            raise ValueError("SST_JFNK_V22 iteration out of bounds")
        if iteration <= last_iteration:
            raise ValueError("duplicated or non-monotonic SST_JFNK_V22 record")
        last_iteration = iteration
        if iteration == 10:
            trace = row
    if stall is None:
        raise ValueError("no completed SST first-attempt stagnation recorded")
    if trace is None:
        raise ValueError("first attempt iteration 10 missing")

    stall_iteration = _count(stall, "iteration")
    identical_steps = _count(stall, "identical_steps")
    terminal = _number(stall, "k_local_relative")
    target = _number(stall, "target")
    if "omega_local_relative" in stall and _number(stall, "omega_local_relative") < 0:
        raise ValueError("stagnation omega defect is negative")
    if not (
        10 <= stall_iteration <= _MAX_ITERATION
        and identical_steps >= 3
        and 0 < target <= 1e-8
        and terminal > target
        and stall.get("qualified") == "0"
        and stall.get("accepted") == "0"
    ):
        raise ValueError("stagnation/physical merit contract broken")

    active = _flag(trace, "v29_active")
    if active != expected_active:
        raise ValueError("V29 opt-in contradicts selected configuration")
    if trace.get("qualified") != "0" or trace.get("accepted") != "1":
        raise ValueError(
            "first-attempt iteration 10 requires accepted internal step only"
        )
    selected = trace.get("selected")
    if selected not in _SELECTED:
        raise ValueError("unknown selected SST method")
    probe = _flag(trace, "v29_probe")
    proposed = _flag(trace, "v29_available")
    reason = trace.get("v29_reason")
    if not reason:
        raise ValueError("missing V29 proposal status")
    # At iteration 10 the producer probes exactly when V29 is active.
    if probe != active:
        raise ValueError("V29 probe contradicts the iteration-10 cadence")

    before = _number(trace, "old_merit")
    after = _number(trace, "new_merit")
    alpha = _number(trace, "alpha")
    if alpha not in _ALPHAS:
        raise ValueError("alpha is not a producer line-search step")
    if before <= 0 or after < 0 or not after < before * (1.0 - 1e-9 * alpha):
        raise ValueError("selected step has no true physical Linf descent")

    shifted = _count(trace, "v29_shifted")
    wall_skip = _count(trace, "v29_wall_skip")
    linf = _sentinel_or_number(trace, "v29_linf")
    l2 = _sentinel_or_number(trace, "v29_l2")
    # v26_l2_before is the inf sentinel when the V26 search did not run;
    # the producer dual gate then cannot be rechecked from this record.
    base_l2 = _sentinel_or_number(trace, "v26_l2_before")
    if base_l2 is not None and base_l2 <= 0:
        raise ValueError("invalid V26 baseline L2")

    if not active:
        if (
            proposed
            or selected == "sst_pseudo_transient_v29"
            or reason != "disabled"
            or shifted != 0
            or wall_skip != 0
            or linf is not None
            or l2 is not None
        ):
            raise ValueError("inactive V29 evaluated/selected a proposal")
    elif proposed:
        if reason != "dual_descending" or shifted <= 0:
            raise ValueError("V29 proposal fails physical double descent")
        if linf is None or l2 is None or linf < 0 or l2 < 0:
            raise ValueError("available V29 proposal was never measured")
        if not linf < before * (1.0 - 1e-9):
            raise ValueError("V29 proposal fails physical double descent")
        if base_l2 is not None and not l2 < base_l2:
            raise ValueError("V29 proposal fails physical double descent")
        # The full-step candidate trial competes in the final selection,
        # so the accepted merit cannot be worse than the candidate merit.
        if after > linf * (1.0 + 1e-9):
            raise ValueError("accepted merit worse than the V29 candidate trial")
    else:
        if selected == "sst_pseudo_transient_v29":
            raise ValueError("unavailable V29 proposal chosen")
        if reason in ("disabled", "dual_descending"):
            raise ValueError("unavailable V29 proposal carries a success reason")
        if shifted == 0 and wall_skip != 0:
            raise ValueError("wall rows skipped without shifted rows")
        if (linf is None) != (l2 is None):
            raise ValueError("half-measured V29 proposal")
        if linf is not None and l2 is not None:
            if linf < 0 or l2 < 0:
                raise ValueError("negative V29 candidate merit")
            # A measured candidate that passed both gates would be available.
            if linf < before * (1.0 - 1e-9) and (base_l2 is not None and l2 < base_l2):
                raise ValueError("dual-descending V29 proposal marked unavailable")

    cfl_before = _number(trace, "v29_cfl_before")
    cfl_after = _number(trace, "v29_cfl_after")
    if not (_MIN_CFL <= cfl_before <= _MAX_CFL and _MIN_CFL <= cfl_after <= _MAX_CFL):
        raise ValueError("V29 CFL outside bounds")
    if selected == "sst_pseudo_transient_v29":
        # Producer policy (SSTV29PseudoTimeState::selected).
        gain = (before - after) / before
        factors = (
            {2.0, 1.25} if abs(gain - 0.1) <= 1e-6 else {2.0 if gain > 0.1 else 1.25}
        )
        if not any(
            abs(cfl_after - min(_MAX_CFL, factor * cfl_before))
            <= 1e-9 * max(1.0, cfl_after)
            for factor in factors
        ):
            raise ValueError("selected V29 CFL update contradicts the policy")
    elif abs(cfl_before - cfl_after) > 1e-12 * max(1.0, cfl_before):
        raise ValueError("uncommitted V29 proposal changed CFL at iteration 10")

    return {
        "v29_active": active,
        "v29_probed": probe,
        "v29_eligible": proposed,
        "v29_selected": selected == "sst_pseudo_transient_v29",
        "method_selected": selected,
        "iteration_10_linf_before": before,
        "iteration_10_linf_after": after,
        "candidate_linf": linf if proposed else None,
        "candidate_l2": l2 if proposed else None,
        "wall_owner_rows_skipped": wall_skip,
        "shifted_transport_rows": shifted,
        "first_stagnation_iteration": stall_iteration,
        "first_stagnation_linf": terminal,
        "physical_target": target,
        "sst_converged": False,
        "outer_state_accepted": False,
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
    parser.add_argument("--v29", choices=["on", "off"], required=True)
    parser.add_argument("--out", type=Path)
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
        result = first_attempt(log, expected_active=args.v29 == "on")
        output = json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        if args.out:
            Path(_checked_path(args.out)).write_text(output, encoding="utf-8")
        else:
            print(output, end="")
    except (TypeError, ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except BrokenPipeError:
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
