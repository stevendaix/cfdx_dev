"""Fail-closed SST V22 JFNK vs V21 Picard log comparison; never certify.

The producer (``sst_solver.h``) emits ``SST_JFNK_V22`` records with
canonical numbers, 0/1 ``proposed``/``accepted`` flags, ``selected`` in
the known solver-branch set (absent only in pre-``selected`` traces),
an ``inf`` ``linear_true_relative`` sentinel when no Newton direction
was produced (finite above the 0.25 GMRES gate when it was rejected)
and a trailing ``qualified=0``, plus ``SST_TRANSPORT_DIAGNOSTIC``
records carrying the six non-negative returned-state defects and
``SST_ACCEPTANCE_GATES`` records with 0/1 gates, a positive
``tolerance`` and ``qualified_bfs=0``. Corrupt or forged evidence is
refused instead of reinterpreted: duplicate keys must not let a later
value hide an earlier claim, coerced numbers (underscores, ``01``
flags, underflow) and negative defects are not evidence, a proposed
candidate passed the producer's 0.25 true-linear-residual gate,
``accepted`` agrees with ``selected`` (``none`` iff rejected), and
only a canonical anchored ``Converged YES/NO Iterations N`` record
reports outer convergence. Run splitting is unchanged: a transport
record at iteration 1 opens a run (a JFNK record at iteration 1 only
when no run is open yet), and an exact duplicate transport sample in
a run is deduplicated while a conflicting one is refused.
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
_MARKERS = (_MARKER, _TRANSPORT, _GATES)
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_CONVERGED = re.compile(r"Converged (YES|NO) Iterations (?:0|[1-9][0-9]*)")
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
_DEFECTS = (
    "k_returned_nonlinear_raw",
    "omega_returned_nonlinear_raw",
    "k_returned_row_scaled",
    "omega_returned_row_scaled",
    "k_local_relative",
    "omega_local_relative",
)


def _row(marker: str, line: str) -> dict[str, str]:
    # kv() strips the SST_JFNK_V22 marker; reuse its duplicate/junk checks
    # for the other records under their own markers.
    if marker == _MARKER:
        return kv(line)
    return kv(_MARKER + line[len(marker) :])


def _number(row: dict[str, str], key: str) -> float:
    raw = row.get(key)
    if raw is None or not _NUMBER.fullmatch(raw):
        raise ValueError(f"missing, malformed or nonfinite V22 key: {key}")
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"V22 key overflows a double: {key}")
    if value == 0.0 and any(char in "123456789" for char in raw):
        raise ValueError(f"V22 key underflows to zero: {key}")
    return value + 0.0  # normalize -0.0


def _flag(row: dict[str, str], key: str) -> bool:
    raw = row.get(key)
    if raw not in ("0", "1"):
        raise ValueError(f"V22 flag must be exactly 0 or 1: {key}")
    return raw == "1"


def _iteration(row: dict[str, str]) -> int:
    raw = row.get("iteration")
    if raw is None or not _INTEGER.fullmatch(raw) or len(raw) > 16:
        raise ValueError("missing or malformed V22 iteration")
    iteration = int(raw)
    if not 1 <= iteration <= _MAX_ITERATION:
        raise ValueError("record iteration out of bounds")
    return iteration


def _check_sentinels(row: dict[str, str]) -> None:
    for key in ("qualified", "qualified_bfs"):
        if row.get(key) not in (None, "0"):
            raise ValueError("diagnostic row must never assert qualification")


def _validate_transport(row: dict[str, str]) -> dict:
    _check_sentinels(row)
    sample = {"iteration": _iteration(row)}
    for name in _DEFECTS:
        number = _number(row, name)
        if number < 0:
            raise ValueError(f"negative SST defect: {name}")
        sample[name] = number
    return sample


def _validate_jfnk(row: dict[str, str]) -> dict:
    _check_sentinels(row)
    if row.get("qualified") != "0":
        raise ValueError("diagnostic row must never assert BFS certification")
    _iteration(row)
    proposed = _flag(row, "proposed")
    accepted = _flag(row, "accepted")
    selected = row.get("selected")
    if selected is not None:
        if selected not in _SELECTED:
            raise ValueError("unknown selected solver branch")
        if accepted != (selected != "none"):
            raise ValueError("accepted flag contradicts selected branch")
        if selected == "jfnk" and not proposed:
            raise ValueError("uncertified jfnk direction selected")
    # True linear residual; ``inf`` is the producer sentinel for a
    # direction that was never produced, never for a proposed one.
    if row.get("linear_true_relative") == "inf":
        if proposed:
            raise ValueError("proposed candidate has no finite residual")
    else:
        relative = _number(row, "linear_true_relative")
        if relative < 0:
            raise ValueError("negative linear residual")
        if proposed and relative > 0.25:  # producer GMRES true-residual gate
            raise ValueError("proposed candidate above the 0.25 gate")
    return {"accepted": accepted, "selected": selected}


def _validate_gates(row: dict[str, str]) -> dict:
    _check_sentinels(row)
    if row.get("qualified_bfs") != "0":
        raise ValueError("gates row must never assert BFS certification")
    _iteration(row)
    gates = {
        key: _flag(row, key)
        for key in ("finite", "outer_update_ok", "returned_equations_ok")
    }
    for key in ("inner_converged", "line_accepted"):
        if key in row:
            _flag(row, key)
    if _number(row, "tolerance") <= 0:
        raise ValueError("invalid physical SST tolerance")
    return gates


def parse_run(text: str) -> dict:
    if type(text) is not str:
        raise ValueError("log must be text")
    runs: list[dict] = []
    current: dict | None = None
    outer_converged = False
    rows_seen = 0
    for line in text.splitlines():
        converged = _CONVERGED.fullmatch(line)
        if converged:
            outer_converged = outer_converged or converged.group(1) == "YES"
            continue
        if "Converged YES" in line or "Converged NO" in line:
            raise ValueError(f"malformed convergence record {line[:64]!r}")
        marker = next(
            (name for name in _MARKERS if line == name or line.startswith(name + " ")),
            None,
        )
        if marker is None:
            if any(name in line for name in _MARKERS):
                raise ValueError(f"unanchored diagnostic record {line[:64]!r}")
            continue
        rows_seen += 1
        if rows_seen > _MAX_ROWS:
            raise ValueError("too many diagnostic records")
        row = _row(marker, line)
        iteration = _iteration(row)
        if marker == _TRANSPORT:
            record = _validate_transport(row)
            if iteration == 1:
                current = {"samples": {}, "jfnk_steps": [], "gates": []}
                runs.append(current)
            if current is not None:
                previous = current["samples"].get(iteration)
                if previous is not None and previous != record:
                    raise ValueError("conflicting duplicate transport sample")
                current["samples"][iteration] = record
        elif marker == _MARKER:
            record = _validate_jfnk(row)
            if current is None and iteration == 1:
                current = {"samples": {}, "jfnk_steps": [], "gates": []}
                runs.append(current)
            if current is not None:
                current["jfnk_steps"].append(record)
        else:
            record = _validate_gates(row)
            if current is not None:
                current["gates"].append(record)
    complete = []
    for run in runs:
        if not run["samples"]:
            continue
        steps = run["jfnk_steps"]
        complete.append(
            {
                "samples": list(run["samples"].values()),
                # "accepted" is a globalization step, not necessarily Newton!
                # JFNK-mode tries Picard as a certified fallback, so distinguish
                # which direction was selected when the new V22 trace provides it.
                "accepted_steps_in_jfnk_mode": sum(s["accepted"] for s in steps),
                "picard_steps_selected": sum(
                    s["accepted"] and s["selected"] == "picard" for s in steps
                ),
                "newton_steps_selected": sum(
                    s["accepted"] and s["selected"] == "jfnk" for s in steps
                ),
                "accepted_steps_unknown_family": sum(
                    s["accepted"] and s["selected"] not in {"picard", "jfnk"}
                    for s in steps
                ),
                "rejected_steps_in_jfnk_mode": sum(not s["accepted"] for s in steps),
                "all_reported_gates_closed": bool(run["gates"])
                and all(all(gate.values()) for gate in run["gates"]),
            }
        )
    if not complete:
        raise ValueError("no complete SST physical-residual samples; refusing report")
    qualified = False  # No local SST log can certify independent NASA/BFS V&V.
    return {
        "schema": "CFDX-BFS-SST-V22",
        "runs": complete,
        "outer_converged_as_reported": outer_converged,
        "qualified_physics": qualified,
        "reason": "Diagnostic only: full coupled U-p-k-omega and NASA gates not certified",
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


def _read_log(path: str) -> str:
    try:
        return _read_bounded(path).decode("utf-8")
    except UnicodeDecodeError:
        raise ValueError("log is not valid UTF-8") from None


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--log", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:  # argparse already printed usage/help
        return exc.code if type(exc.code) is int else 2
    try:
        log_path = _checked_path(args.log)
        report = parse_run(_read_log(log_path))
        rendered = json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False)
        rendered += "\n"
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
