"""Fail-closed V28 first-attempt diagnostic. Never certifies BFS/NASA physics.

The producer (``sst_solver.h``) emits ``SST_JFNK_V22`` records with
canonical scientific numbers, 0/1 flags, ``inf`` sentinels for the
unaccepted blend proposal and a trailing ``qualified=0``. Corrupt or
forged evidence is refused instead of reinterpreted: an ``iteration=100``
record is not the iteration-10 trace, a second iteration-10 record or a
``qualified=1`` row anywhere on the first attempt is not ignored, a
malformed ``v28_accepted`` is not "not accepted", coerced numbers
(underscores, ``10.9`` evaluations) and negative merits are not a
descent, and only a canonical anchored rejection record ends the first
attempt. An unaccepted blend keeps its producer sentinels
(``v28_linf``/``v28_l2`` at ``inf``, rho/weight/step/candidates at 0);
finite values there would report a proposal that was never accepted as
measured. The blend only runs on an accepted V27 candidate, mixes at
25/50/75 percent Jacobi weight, evaluates at most 10 trials with at
most 6 admissible, and the trust radius only moves by the producer
policy: contraction on a low-rho commit or on total rejection,
expansion only for a saturating high-rho commit, unchanged otherwise.
The later V29/V30 branches the producer can select are accepted as
selections.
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
_ALPHAS = {0.0, 1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.0078125}
_WEIGHTS = {0.25, 0.5, 0.75}
_MIN_RADIUS = 1.0 / 64.0
_MAX_RADIUS = 1.5


def _number(row: dict[str, str], key: str) -> float:
    raw = row.get(key)
    if raw is None or not _NUMBER.fullmatch(raw):
        raise ValueError(f"missing or malformed V28 key: {key}")
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"V28 key overflows a double: {key}")
    if value == 0.0 and any(char in "123456789" for char in raw):
        raise ValueError(f"V28 key underflows to zero: {key}")
    return value + 0.0  # normalize -0.0


def _count(row: dict[str, str], key: str, maximum: int) -> int:
    raw = row.get(key)
    if raw is None or not _INTEGER.fullmatch(raw) or len(raw) > 16:
        raise ValueError(f"missing or malformed V28 count: {key}")
    value = int(raw)
    if value > maximum:
        raise ValueError(f"V28 count out of bounds: {key}")
    return value


def _flag(row: dict[str, str], key: str) -> bool:
    raw = row.get(key)
    if raw not in ("0", "1"):
        raise ValueError(f"V28 flag must be exactly 0 or 1: {key}")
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
        for flag in (
            "v26_active",
            "v27_active",
            "v28_active",
            "v28_rescue_probe",
            "v27_accepted",
            "v28_accepted",
            "v28_committed",
            "accepted",
        ):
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
        raise ValueError("no V28 first-attempt iteration-10 trace")
    if trace.get("v28_active") != "1" or trace.get("v27_active") != "1":
        raise ValueError("V28 opt-in not present in tested first attempt")
    if "v26_active" in trace and trace["v26_active"] != "1":
        raise ValueError("V28 requires the V26/V27 chain")
    if trace.get("qualified") != "0":
        raise ValueError("diagnostic cannot qualify a BFS solution")

    before = _number(trace, "old_merit")
    after = _number(trace, "new_merit")
    if before <= 0 or after < 0:
        raise ValueError("invalid nonlinear merit")
    selected = trace.get("selected")
    if selected not in _SELECTED:
        raise ValueError("unknown selected SST branch")
    if "accepted" in trace and _flag(trace, "accepted") != (selected != "none"):
        raise ValueError("accepted flag contradicts selected branch")
    alpha = _number(trace, "alpha")
    if alpha not in _ALPHAS:
        raise ValueError("alpha is not a producer line-search step")
    if selected == "none":
        if alpha != 0 or after != before:
            raise ValueError("no selection but physical Linf changed")
    elif alpha == 0 or not after < before:
        raise ValueError("selected step has no true physical Linf descent")

    active = _flag(trace, "v28_accepted")
    committed = _flag(trace, "v28_committed")
    v27_accepted = _flag(trace, "v27_accepted")
    commit_source = trace.get("v28_commit_source")
    if commit_source not in ("none", "v27", "v28"):
        raise ValueError("unknown V28 trust commit source")
    if committed != (commit_source != "none"):
        raise ValueError("V28 commit flag contradicts its source")
    radius0 = _number(trace, "v28_radius_before")
    radius1 = _number(trace, "v28_radius_after")
    if not (_MIN_RADIUS <= radius0 <= _MAX_RADIUS):
        raise ValueError("V28 radius out of bounds")
    if not (_MIN_RADIUS <= radius1 <= _MAX_RADIUS):
        raise ValueError("V28 radius out of bounds")
    evaluations = _count(trace, "v28_evaluations", 10)
    candidates = _count(trace, "v28_candidates", 6)
    if candidates > evaluations:
        raise ValueError("bad V28 evaluation accounting")

    if active:
        if not v27_accepted:
            raise ValueError("V28 blend requires an accepted V27 candidate")
        if candidates < 1 or evaluations < 3:
            raise ValueError("bad V28 evaluation accounting")
        linf = _number(trace, "v28_linf")
        l2 = _number(trace, "v28_l2")
        l2base = _number(trace, "v26_l2_before")
        rho = _number(trace, "v28_rho")
        weight = _number(trace, "v28_jacobi_weight")
        step = _number(trace, "v28_step")
        if linf < 0 or l2 < 0 or l2base <= 0:
            raise ValueError("invalid nonlinear merit")
        if not (
            0 < step <= radius0 * (1 + 1e-9)
            and weight in _WEIGHTS
            and rho > 1e-3
            and linf < before * (1 - 1e-9 * step)
            and l2 < l2base * (1 - 1e-9 * step)
        ):
            raise ValueError("V28 proposal does not meet its physical gates")
    else:
        # The producer leaves the unaccepted blend at its sentinels.
        if (
            trace.get("v28_linf") != "inf"
            or trace.get("v28_l2") != "inf"
            or _number(trace, "v28_rho") != 0
            or _number(trace, "v28_jacobi_weight") != 0
            or _number(trace, "v28_step") != 0
            or candidates != 0
        ):
            raise ValueError("unaccepted V28 proposal carries finite selection")
        if selected == "sst_adaptive_trust_v28":
            raise ValueError("unavailable V28 proposal selected")

    commit_rho = _number(trace, "v28_commit_rho") if "v28_commit_rho" in trace else None
    commit_step = (
        _number(trace, "v28_commit_log_step")
        if "v28_commit_log_step" in trace
        else None
    )
    shrunk = max(_MIN_RADIUS, 0.5 * radius0)
    if committed:
        expected = {
            "v28": "sst_adaptive_trust_v28",
            "v27": "sst_subspace_trust_v27",
        }[commit_source]
        if selected != expected or alpha != 1.0:
            raise ValueError("hypothetical V27/V28 proposal was counted as committed")
        if commit_source == "v28":
            if not active:
                raise ValueError("hypothetical V28 proposal was counted as committed")
            ratio = _number(trace, "v28_rho")
            step = _number(trace, "v28_step")
            if commit_step is not None and commit_step != step:
                raise ValueError("V28 commit log step contradicts the blend step")
        else:
            if not v27_accepted:
                raise ValueError("hypothetical V27 proposal was counted as committed")
            ratio = _number(trace, "v27_ratio")
            if ratio <= 1e-3:
                raise ValueError("V27 commit ratio below the trust gate")
            step = commit_step
            if step is not None and not 0 < step <= radius0 * (1 + 1e-8):
                raise ValueError("V27 commit log step out of bounds")
        if commit_rho is not None and commit_rho != ratio:
            raise ValueError("V28 commit rho contradicts its source ratio")
        # Producer radius policy (SSTV28AdaptiveTrustState::commit).
        if ratio < 0.25:
            policy = {shrunk}
        elif ratio < 0.75:
            policy = {radius0}
        elif step is None:
            policy = {radius0, min(_MAX_RADIUS, 2.0 * radius0)}
        elif step >= 0.95 * radius0:
            policy = {min(_MAX_RADIUS, 2.0 * radius0)}
        else:
            policy = {radius0}
        if radius1 not in policy:
            raise ValueError("V28 radius update contradicts the trust policy")
    else:
        if commit_rho not in (None, 0.0) or commit_step not in (None, 0.0):
            raise ValueError("commit evidence without a committed step")
        # Only total rejection shrinks the radius; a losing blend and a
        # winning other branch both leave it unchanged.
        expected_radius = shrunk if selected == "none" else radius0
        if radius1 != expected_radius:
            raise ValueError("uncommitted V28 proposal changed trust radius")
    return {
        "v28_accepted": active,
        "v28_committed": committed,
        "selected": selected,
        "v28_evaluations": evaluations,
        "v28_candidates": candidates,
        "radius_before": radius0,
        "radius_after": radius1,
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
