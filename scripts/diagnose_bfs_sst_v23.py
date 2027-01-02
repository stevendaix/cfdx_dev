"""Fail-closed V22/V23 first-outer-attempt SST report; never certify physics.

The producer (``sst_solver.h``) emits one ``SST_JFNK_V22`` record at
iteration 10 with canonical numbers, 0/1 flags, ``inf`` linear-residual
sentinels for unprobed/unavailable candidates and a trailing
``qualified=0``, plus transport/gates records at iteration 10 (the
diagnostic max-iteration budget) with ``qualified_bfs=0``. Corrupt or
forged evidence is refused instead of reinterpreted: duplicate keys
must not let a later ``qualified=0`` hide an earlier claim, coerced
numbers (underscores, ``01`` flags, underflow) and negative residuals
are not evidence, a proposed candidate passed the producer's 0.25
true-linear-residual gate, and only a canonical anchored rejection
record ends the first attempt. An ``inf`` sentinel is reported as
``None`` so the JSON stays strict.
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
_TRANSPORT = "SST_TRANSPORT_DIAGNOSTIC"
_GATES = "SST_ACCEPTANCE_GATES"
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
    "none",
}


def _row(marker: str, line: str) -> dict[str, str]:
    # kv() strips the SST_JFNK_V22 marker; reuse its duplicate/junk checks
    # for the other records under their own markers.
    if marker == _MARKER:
        return kv(line)
    return kv(_MARKER + line[len(marker) :])


def _number(row: dict[str, str], key: str) -> float:
    raw = row.get(key)
    if raw is None or not _NUMBER.fullmatch(raw):
        raise ValueError(f"missing or malformed V23 key: {key}")
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"V23 key overflows a double: {key}")
    if value == 0.0 and any(char in "123456789" for char in raw):
        raise ValueError(f"V23 key underflows to zero: {key}")
    return value + 0.0  # normalize -0.0


def _flag(row: dict[str, str], key: str) -> bool:
    raw = row.get(key)
    if raw not in ("0", "1"):
        raise ValueError(f"V23 flag must be exactly 0 or 1: {key}")
    return raw == "1"


def _integer(row: dict[str, str], key: str) -> int:
    raw = row.get(key)
    if raw is None or not _INTEGER.fullmatch(raw) or len(raw) > 16:
        raise ValueError(f"missing or malformed V23 integer: {key}")
    return int(raw)


def _iteration(row: dict[str, str]) -> int:
    iteration = _integer(row, "iteration")
    if not 1 <= iteration <= _MAX_ITERATION:
        raise ValueError("record iteration out of bounds")
    return iteration


def _relative(row: dict[str, str], key: str, proposed: bool) -> float | None:
    """True linear residual; the producer ``inf`` sentinel becomes None."""
    if row.get(key) == "inf":
        if proposed:
            raise ValueError(f"proposed candidate has no finite residual: {key}")
        return None
    value = _number(row, key)
    if value < 0:
        raise ValueError(f"negative linear residual: {key}")
    if proposed and value > 0.25:  # producer GMRES true-residual gate
        raise ValueError(f"proposed candidate above the 0.25 gate: {key}")
    return value


def first_retry_samples(text: str) -> dict:
    if type(text) is not str:
        raise ValueError("log must be text")
    steps: list[dict[str, str]] = []
    diag: list[dict[str, str]] = []
    gates: list[dict[str, str]] = []
    rows_seen = 0
    for line in text.splitlines():
        if line.startswith("CFDX nonlinear iteration "):
            if _REJECTED.match(line):
                break  # first attempt ends at its canonical rejection
            if "rejected" in line:
                raise ValueError(f"malformed rejected-step record {line[:64]!r}")
            continue
        marker = next(
            (
                name
                for name in (_MARKER, _TRANSPORT, _GATES)
                if line == name or line.startswith(name + " ")
            ),
            None,
        )
        if marker is None:
            continue
        rows_seen += 1
        if rows_seen > _MAX_ROWS:
            raise ValueError("too many diagnostic records")
        row = _row(marker, line)
        iteration = _iteration(row)
        if iteration != 10:
            # Earlier rows still must not assert qualification.
            if row.get("qualified") not in (None, "0") or row.get(
                "qualified_bfs"
            ) not in (None, "0"):
                raise ValueError("diagnostic row must never assert qualification")
            continue
        {_MARKER: steps, _TRANSPORT: diag, _GATES: gates}[marker].append(row)
    if len(steps) != 1 or len(diag) != 1 or len(gates) != 1:
        raise ValueError("missing complete first-attempt physical iteration 10")
    s, d, g = steps[0], diag[0], gates[0]
    if s.get("qualified") != "0":
        raise ValueError("diagnostic row must never assert BFS certification")
    if g.get("qualified_bfs") != "0":
        raise ValueError("gates row must never assert BFS certification")
    selected = s.get("selected")
    if selected not in _SELECTED:
        raise ValueError("unknown selected solver branch")
    if "accepted" in s and _flag(s, "accepted") != (selected != "none"):
        raise ValueError("accepted flag contradicts selected branch")
    proposed = _flag(s, "proposed")
    block_probe = _flag(s, "block_probe")
    block_proposed = _flag(s, "block_proposed")
    if block_proposed and not block_probe:
        raise ValueError("block candidate proposed without a block probe")
    jacobi_relative = _relative(s, "linear_true_relative", proposed)
    block_relative = _relative(s, "block_linear_true_relative", block_proposed)
    if not block_probe and block_relative is not None:
        raise ValueError("unprobed block candidate carries a finite residual")
    for method, available in (("jfnk", proposed), ("jfnk_block", block_proposed)):
        if selected == method and not available:
            raise ValueError(f"uncertified {method} direction selected")
    fields = (
        "k_returned_nonlinear_raw",
        "omega_returned_nonlinear_raw",
        "k_local_relative",
        "omega_local_relative",
    )
    metrics = {k: _number(d, k) for k in fields}
    if any(v < 0 for v in metrics.values()):
        raise ValueError("invalid physical residual sample")
    metrics["merit"] = max(metrics["k_local_relative"], metrics["omega_local_relative"])
    tolerance = _number(g, "tolerance")
    if tolerance <= 0:
        raise ValueError("invalid physical SST tolerance")
    for flag in ("inner_converged", "line_accepted", "finite"):
        if flag in g:
            _flag(g, flag)
    if "line_accepted" in g and _flag(g, "line_accepted") != (selected != "none"):
        raise ValueError("gates line_accepted contradicts selected branch")
    return {
        "selected": selected,
        "block_probe": block_probe,
        "block_proposed": block_proposed,
        "block_linear_true_relative": block_relative if block_probe else None,
        "coupled_blocks": _integer(s, "coupled_blocks"),
        "jacobi_linear_true_relative": jacobi_relative,
        "tolerance": tolerance,
        "outer_update_ok": _flag(g, "outer_update_ok"),
        "returned_equations_ok": _flag(g, "returned_equations_ok"),
        **metrics,
    }


def compare(baseline: str, experimental: str) -> dict:
    a, b = first_retry_samples(baseline), first_retry_samples(experimental)
    if a["tolerance"] != b["tolerance"]:
        raise ValueError("non-comparable nonlinear SST tolerances")
    if not b["block_probe"] or b["coupled_blocks"] == 0:
        raise ValueError("V23 blocks not actually exercised")
    result = {
        "schema": "CFDX-BFS-SST-V23",
        "baseline": a,
        "v23": b,
        "v23_nonworse_merit_at_iteration_10": b["merit"] <= a["merit"] + 1e-12,
        "physical_convergence_certified": False,
        "nasa_certified": False,
        "warning": "Ten SST iterations of one outer attempt are diagnostics, not converged BFS",
    }
    return result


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


def _read_log(path: str) -> str:
    try:
        return _read_bounded(path).decode("utf-8")
    except UnicodeDecodeError:
        raise ValueError("log is not valid UTF-8") from None


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:  # argparse already printed usage/help
        return exc.code if type(exc.code) is int else 2
    try:
        baseline_path = _checked_path(args.baseline)
        candidate_path = _checked_path(args.candidate)
        report = compare(_read_log(baseline_path), _read_log(candidate_path))
        rendered = json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False)
        rendered += "\n"
        if args.output:
            output_path = _checked_path(args.output)
            for protected in (baseline_path, candidate_path, __file__):
                try:
                    same = os.path.samefile(output_path, protected)
                except OSError:
                    same = os.path.realpath(output_path) == os.path.realpath(protected)
                if same:
                    raise ValueError("output would overwrite an input or the script")
            if os.path.islink(output_path) or (
                os.path.lexists(output_path) and not os.path.isfile(output_path)
            ):
                raise ValueError("output is not a regular file")
            Path(output_path).write_text(rendered, encoding="utf-8")
        else:
            print(rendered, end="")
    except (TypeError, ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except BrokenPipeError:
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
