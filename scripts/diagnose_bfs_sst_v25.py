"""Fail-closed, first-attempt-only V24/V25 SST globalization diagnostic.

This parser does not certify a CFD solution. It separates a linear GMRES
candidate, dynamic-physical line search and the actual committed decision.

The producer (``sst_solver.h``) emits one ``SST_JFNK_V22`` record at
iteration 10 with canonical numbers, 0/1 flags, an ``inf`` best-trial
sentinel when no V25 trial was valid and a trailing ``qualified=0``,
plus transport/gates records at iteration 10 (the diagnostic
max-iteration budget) with ``qualified_bfs=0``. Corrupt or forged
evidence is refused instead of reinterpreted: duplicate keys must not
let a later ``qualified=0`` hide an earlier claim, coerced numbers
(underscores, ``01`` flags, underflow) and negative merits are not a
descent, a V25 step counts only under the producer's strict gate
``merit < old*(1-1e-9*alpha)`` with ``alpha`` in (0, 1] (an unaccepted
search keeps ``alpha=0``), the wall correction replaces at most 4
blocks, the final selection never increases merit (``none`` keeps it
unchanged), and only a canonical anchored rejection record ends the
first attempt. An ``inf`` best-trial sentinel is reported as ``None``
so the JSON stays strict.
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
    # for the transport and gates records under their own markers.
    if marker == _MARKER:
        return kv(line)
    return kv(_MARKER + line[len(marker) :])


def _number(row: dict[str, str], key: str) -> float:
    raw = row.get(key)
    if raw is None or not _NUMBER.fullmatch(raw):
        raise ValueError(f"missing or malformed V25 key: {key}")
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"V25 key overflows a double: {key}")
    if value == 0.0 and any(char in "123456789" for char in raw):
        raise ValueError(f"V25 key underflows to zero: {key}")
    return value + 0.0  # normalize -0.0


def _flag(row: dict[str, str], key: str) -> bool:
    raw = row.get(key)
    if raw not in ("0", "1"):
        raise ValueError(f"V25 flag must be exactly 0 or 1: {key}")
    return raw == "1"


def _iteration(row: dict[str, str]) -> int:
    raw = row.get("iteration")
    if raw is None or not _INTEGER.fullmatch(raw) or len(raw) > 16:
        raise ValueError("malformed record iteration")
    iteration = int(raw)
    if not 1 <= iteration <= _MAX_ITERATION:
        raise ValueError("record iteration out of bounds")
    return iteration


def first_attempt(text: str) -> dict:
    if type(text) is not str:
        raise ValueError("log must be text")
    jfnk: list[dict[str, str]] = []
    physical: list[dict[str, str]] = []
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
        if _iteration(row) != 10:
            # Earlier rows still must not assert qualification.
            if row.get("qualified") not in (None, "0") or row.get(
                "qualified_bfs"
            ) not in (None, "0"):
                raise ValueError("diagnostic row must never assert qualification")
            continue
        {_MARKER: jfnk, _TRANSPORT: physical, _GATES: gates}[marker].append(row)
    if len(jfnk) != 1 or len(physical) != 1 or len(gates) != 1:
        raise ValueError(
            "V25 diagnosis requires one complete first-attempt SST iteration 10"
        )
    j, p, g = jfnk[0], physical[0], gates[0]
    if j.get("qualified") != "0":
        raise ValueError("diagnostic row must never assert BFS certification")
    if not _flag(j, "v25_active") or not _flag(j, "spatial_probe"):
        raise ValueError("V25 was not actually enabled on the first attempt")
    direction = _flag(j, "v25_direction")
    accepted_step = _flag(j, "v25_accepted")
    spatial_relative = _number(j, "spatial_linear_true_relative")
    old_merit = _number(j, "old_merit")
    new_merit = _number(j, "new_merit")
    alpha = _number(j, "v25_alpha")
    if spatial_relative < 0 or old_merit <= 0 or new_merit < 0:
        raise ValueError("invalid nonlinear merit")
    if j.get("v25_best_trial_merit") == "inf":
        best_trial = None
    else:
        best_trial = _number(j, "v25_best_trial_merit")
        if best_trial < 0:
            raise ValueError("invalid nonlinear merit")
    wall_raw = j.get("v25_wall_corrected")
    if (
        wall_raw is None
        or not _INTEGER.fullmatch(wall_raw)
        or int(wall_raw) > 4  # producer corrects at most 4 wall blocks
    ):
        raise ValueError("invalid wall-block correction count")
    wall_corrected = int(wall_raw)
    if accepted_step:
        if (
            not direction
            or not 0 < alpha <= 1
            or best_trial is None
            or not best_trial < old_merit * (1 - 1e-9 * alpha)
        ):
            raise ValueError("V25 claimed a non-descending log step")
    elif alpha != 0:
        # The producer leaves an unaccepted search at alpha=0; a finite
        # alpha here is a step that was never accepted.
        raise ValueError("unaccepted V25 search carries a finite alpha")
    selected = j.get("selected")
    if selected not in _SELECTED:
        raise ValueError("unknown selected solver branch")
    if "accepted" in j and _flag(j, "accepted") != (selected != "none"):
        raise ValueError("accepted flag contradicts selected branch")
    if selected == "jfnk_spatial_log_v25" and not accepted_step:
        raise ValueError("unavailable V25 log step selected")
    if selected == "none":
        if accepted_step or new_merit != old_merit:
            raise ValueError("no selection but a descending step was available")
    elif not new_merit < old_merit:
        raise ValueError("final selection did not reduce physical merit")
    if g.get("qualified_bfs") != "0" or _number(g, "tolerance") != 1e-8:
        raise ValueError("unexpected tolerance or false physical qualification")
    for flag in (
        "inner_converged",
        "line_accepted",
        "finite",
        "outer_update_ok",
        "returned_equations_ok",
    ):
        if flag in g:
            _flag(g, flag)
    if "line_accepted" in g and _flag(g, "line_accepted") != (selected != "none"):
        raise ValueError("gates line_accepted contradicts selected branch")
    k_local = _number(p, "k_local_relative")
    omega_local = _number(p, "omega_local_relative")
    if k_local < 0 or omega_local < 0:
        raise ValueError("invalid physical residual")
    return {
        "iteration": 10,
        "spatial_krylov_relative": spatial_relative,
        "log_direction_available": direction,
        "v25_physical_log_step_found": accepted_step,
        "v25_alpha": alpha,
        "v25_log_merit": best_trial,
        "old_merit": old_merit,
        "selected_merit": new_merit,
        "selected_direction": selected,
        "wall_blocks_corrected": wall_corrected,
        "k_local_relative": k_local,
        "omega_local_relative": omega_local,
        "sst_full_convergence_certified": False,
        "bfs_global_convergence_certified": False,
        "openfoam_equivalence_certified": False,
        "nasa_physical_validation_certified": False,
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
    parser.add_argument("--output", type=Path)
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:  # argparse already printed usage/help
        return exc.code if type(exc.code) is int else 2
    try:
        log_path = _checked_path(args.log)
        data = _read_bounded(log_path)
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError:
            raise ValueError("log is not valid UTF-8") from None
        rendered = json.dumps(first_attempt(text), indent=2, allow_nan=False) + "\n"
        if args.output:
            output_path = _checked_path(args.output)
            for protected in (log_path, __file__):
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
        print(rendered, end="")
    except (TypeError, ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except BrokenPipeError:
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
