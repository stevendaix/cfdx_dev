"""Compare only the first attempted BFS outer state. Never a V&V certificate.

Fail-closed, like the V26-V29 diagnostics: the producer (``sst_solver.h``)
emits anchored ``SST_JFNK_V22`` records only at iteration 1, every tenth
iteration, a rejected (``selected=none``) step, a V28 rescue probe or a
committed trust step, with canonical numbers, exact 0/1 flags, a line-search
alpha from the producer set and a trailing ``qualified=0``; the first attempt
ends at the canonical anchored rejection record of outer iteration 1
(``steady_incompressible_solver.h``). Corrupt or forged evidence -- a marker
substring inside other text, coerced numbers, a ``qualified=1`` row, a commit
source that does not match the selected branch, a rescue probe without a
preceding stall -- is refused instead of reinterpreted. The V29/V30 branches
the producer can select are accepted as selections.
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

_MARKER = "SST_JFNK_V22"
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_REJECTED = re.compile(
    r"CFDX nonlinear iteration 1 rejected; retry=(?:0|[1-9][0-9]*)(?: |$)"
)
_ALLOWED = {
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
_ALPHAS = {0.0, 1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.0078125}
_COMMIT_SOURCE = {
    "sst_subspace_trust_v27": "v27",
    "sst_adaptive_trust_v28": "v28",
}


def _number(row: dict[str, str], key: str) -> float:
    raw = row.get(key)
    if raw is None or not _NUMBER.fullmatch(raw):
        raise ValueError(f"missing or malformed trace key: {key}")
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"trace key overflows a double: {key}")
    if value == 0.0 and any(char in "123456789" for char in raw):
        raise ValueError(f"trace key underflows to zero: {key}")
    return value + 0.0  # normalize -0.0


def _flag(row: dict[str, str], key: str) -> bool:
    raw = row.get(key)
    if raw not in ("0", "1"):
        raise ValueError(f"trace flag must be exactly 0 or 1: {key}")
    return raw == "1"


def trajectory(contents: str, expect_v28: bool) -> dict:
    if type(contents) is not str:
        raise ValueError("log must be text")
    if type(expect_v28) is not bool:
        raise ValueError("expect_v28 must be a boolean")
    trace: list[dict] = []
    rejected = False
    for line in contents.splitlines():
        if line.startswith("CFDX nonlinear iteration "):
            if _REJECTED.match(line):
                rejected = True
                break  # first attempt ends at its canonical rejection
            if "rejected" in line:
                raise ValueError(f"malformed rejected-step record {line[:64]!r}")
            continue
        if line != _MARKER and not line.startswith(_MARKER + " "):
            continue
        if len(trace) >= _MAX_ROWS:
            raise ValueError("too many SST_JFNK_V22 records")
        row = kv(line)
        if row.get("qualified") != "0":
            raise ValueError("diagnostic row must never assert BFS certification")
        raw_iteration = row.get("iteration")
        if (
            raw_iteration is None
            or not _INTEGER.fullmatch(raw_iteration)
            or len(raw_iteration) > 16
        ):
            raise ValueError("malformed SST_JFNK_V22 iteration")
        number = int(raw_iteration)
        if not 1 <= number <= _MAX_ITERATION:
            raise ValueError("SST_JFNK_V22 iteration out of bounds")
        if trace and number <= trace[-1]["iteration"]:
            raise ValueError("nonmonotonic or duplicated first-attempt trace")
        active = _flag(row, "v28_active")
        rescue = _flag(row, "v28_rescue_probe")
        committed = _flag(row, "v28_committed")
        selected = row.get("selected")
        if active != expect_v28 or selected not in _ALLOWED:
            raise ValueError("unexpected experiment branch or iteration")
        if _flag(row, "accepted") != (selected != "none"):
            raise ValueError("accepted flag contradicts selected branch")
        old = _number(row, "old_merit")
        new = _number(row, "new_merit")
        alpha = _number(row, "alpha")
        if old <= 0 or new < 0 or alpha not in _ALPHAS:
            raise ValueError("invalid final physical FV acceptance")
        if selected == "none":
            if alpha != 0 or new != old:
                raise ValueError("no selection but physical Linf changed")
        elif alpha == 0 or not new < old * (1.0 - 1e-9 * alpha):
            raise ValueError("selected step has no true physical Linf descent")
        if selected == "sst_adaptive_trust_v28" and not active:
            raise ValueError("V28 branch selected while V28 is inactive")
        source = row.get("v28_commit_source")
        if committed:
            # The shared radius only updates for a trust candidate actually
            # selected at alpha=1 while V28 is active, and the recorded
            # source names that same branch.
            if not active or alpha != 1.0 or _COMMIT_SOURCE.get(selected) != source:
                raise ValueError("radius updated without a committed trust candidate")
        elif source != "none":
            raise ValueError("commit source without a committed trust candidate")
        if rescue:
            # sst_v28_stagnation_probe: enabled, iteration > 1, off the
            # tenth-iteration cadence, after 1-2 consecutive stalls (each
            # stall is itself logged, so the preceding rows prove the count).
            stalls = 0
            for previous in reversed(trace):
                if (
                    previous["selected"] != "none"
                    or previous["iteration"] != number - 1 - stalls
                ):
                    break
                stalls += 1
            if not active or number == 1 or number % 10 == 0 or not 1 <= stalls <= 2:
                raise ValueError("rescue probe without a preceding stall")
        if not (
            number == 1 or number % 10 == 0 or selected == "none" or rescue or committed
        ):
            raise ValueError("trace row is not a producer emission")
        trace.append(
            {
                "iteration": number,
                "before": old,
                "after": new,
                "selected": selected,
                "v28_rescue_probe": rescue,
                "v28_committed": committed,
            }
        )
    if not rejected:
        raise ValueError("first attempted outer state has no explicit rejection marker")
    if not trace:
        raise ValueError("missing per-iteration JFNK physics trace")
    # The producer always logs iteration 1 and every tenth iteration, so a
    # trace missing one is a cherry-picked subset, not a first attempt.
    present = {entry["iteration"] for entry in trace}
    if trace[0]["iteration"] != 1 or any(
        multiple not in present
        for multiple in range(10, trace[-1]["iteration"] + 1, 10)
    ):
        raise ValueError("first-attempt trace misses a producer cadence row")
    return {
        "first_attempt_rejected": True,
        "outer_accepted": False,
        "sst_converged": False,
        "bfs_qualified": False,
        "v28_active": expect_v28,
        "last_logged_linf": trace[-1]["after"],
        "last_logged_iteration": trace[-1]["iteration"],
        "trace": trace,
    }


def compare(off: str, on: str) -> dict:
    a, b = trajectory(off, False), trajectory(on, True)
    a_by = {row["iteration"]: row for row in a["trace"]}
    b_by = {row["iteration"]: row for row in b["trace"]}
    for i in (1, 10, 20):
        if i not in a_by or i not in b_by:
            raise ValueError(f"missing baseline check iteration {i}")
        aa, bb = a_by[i], b_by[i]
        if (
            aa["selected"] != bb["selected"]
            or not math.isclose(
                aa["before"], bb["before"], rel_tol=1e-11, abs_tol=1e-12
            )
            or not math.isclose(aa["after"], bb["after"], rel_tol=1e-11, abs_tol=1e-12)
        ):
            raise ValueError(f"pre-rescue physical mismatch at iteration {i}")
    return {
        "baseline": a,
        "adaptive": b,
        "extra_linf_contraction_after_stall": a["last_logged_linf"]
        - b["last_logged_linf"],
        "converged": False,
        "qualified": False,
        "note": "SST inner iteration remained non-converged; outer solve rolled back",
    }


def _checked_path(path: object) -> str:
    text = os.fspath(path)  # type: ignore[arg-type]
    if isinstance(text, bytes):
        text = os.fsdecode(text)
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError(f"invalid path {text[:64]!r}")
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
        chunks = []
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


def _read_log(path: str) -> str:
    try:
        return _read_bounded(path).decode("utf-8")
    except UnicodeDecodeError:
        raise ValueError(f"{path} is not valid UTF-8") from None


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("off", type=Path)
    parser.add_argument("on", type=Path)
    parser.add_argument("-o", "--output", type=Path)
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:  # argparse already printed usage/help
        return exc.code if type(exc.code) is int else 2
    try:
        off_path = _checked_path(args.off)
        on_path = _checked_path(args.on)
        result = compare(_read_log(off_path), _read_log(on_path))
        dump = json.dumps(result, indent=2, allow_nan=False) + "\n"
        if args.output:
            output_path = _checked_path(args.output)
            for protected in (off_path, on_path, __file__):
                try:
                    same = os.path.samefile(output_path, protected)
                except OSError:
                    same = os.path.realpath(output_path) == os.path.realpath(protected)
                if same:
                    raise ValueError("output would overwrite an input or the script")
            if os.path.lexists(output_path) and not os.path.isfile(output_path):
                raise ValueError("output is not a regular file")
            Path(output_path).write_text(dump, encoding="utf-8")
        print(dump, end="")
    except (TypeError, ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except BrokenPipeError:
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
