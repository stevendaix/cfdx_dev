"""Fail-closed parser for the four-corner BFS V64 read-only physical diagnostic.

Requires all six signed RAW residual blocks and independently closed RC at all
four corners. A certificate from this script is DIAGNOSTIC ONLY, never a
nonlinear convergence gate or a claim that isolated frozen solvers converged.

Only exact producer records are counted, in producer order: one
BFS_CAUSAL_V64 summary (qualified/committed/four_corners_reassembled last)
followed by its six BFS_CAUSAL_BLOCK_V64 rows (block 0..5), as emitted by
steady_incompressible_solver.h with std::scientific setprecision(12).
Producer identities from bfs_causal_ablation_v64.h are rechecked: the
interaction relative anchor, triangle bounds on the corner effects, the
relative state-change bound, and the unchanged-flow/SST corner identities.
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

SUMMARY = "BFS_CAUSAL_V64"
BLOCK = "BFS_CAUSAL_BLOCK_V64"
SUMMARY_KEYS = (
    "iteration",
    "retry",
    "cells",
    "flow_changed",
    "sst_changed",
    "relative_flow_delta",
    "relative_sst_delta",
    "recomposition_error",
    "rc00",
    "rc10",
    "rc01",
    "rc11",
    "phi_flow",
    "phi_sst",
    "phi_interaction",
    "phi_interaction_face",
    "nut_flow",
    "nut_sst",
    "nut_interaction",
    "nut_interaction_cell",
    "qualified",
    "committed",
    "four_corners_reassembled",
)
BLOCK_KEYS = (
    "iteration",
    "block",
    "raw00",
    "raw10",
    "raw01",
    "raw11",
    "flow_only_delta",
    "sst_only_delta",
    "interaction",
    "interaction_relative",
    "worst_after_cell",
    "worst_interaction_cell",
    "qualified",
    "committed",
)
REQUIRED_SUMMARY = set(SUMMARY_KEYS)
REQUIRED_BLOCK = set(BLOCK_KEYS)

_MAX_LOG_BYTES = 64 * 1024 * 1024
_MAX_LINE_CHARS = 1024 * 1024
_MAX_RECORDS = 1_000_000
_MAX_PATH_CHARS = 4096
_MAX_ITERATION = 10_000_000
# Printed values carry 13 significant digits; identities between printed
# values hold up to that rounding, never up to a forged magnitude.
_PRINT_SLACK = 1e-9
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
# C++ std::scientific with setprecision(12): one digit, point, twelve
# decimals, signed exponent of at least two digits. Every double in these
# records is non-negative, so no sign, inf or nan token is producer-shaped.
_SCIENTIFIC = re.compile(r"[0-9]\.[0-9]{12}e[+-][0-9]{2,}")


def _integer(token: str, field: str, low: int, high: int) -> int:
    if len(token) > 19 or _INTEGER.fullmatch(token) is None:
        raise ValueError(f"invalid integer evidence: {field}")
    value = int(token)
    if not low <= value <= high:
        raise ValueError(f"invalid integer evidence: {field}")
    return value


def _scientific(token: str, field: str) -> float:
    if _SCIENTIFIC.fullmatch(token) is None:
        raise ValueError(f"invalid numeric evidence: {field}")
    mantissa, exponent = token.split("e", 1)
    if len(exponent) > 3 and exponent[1] == "0":
        raise ValueError(f"invalid numeric evidence: {field}")
    if mantissa == "0.000000000000":
        if exponent != "+00":
            raise ValueError(f"invalid numeric evidence: {field}")
        return 0.0
    if mantissa[0] == "0":
        raise ValueError(f"invalid numeric evidence: {field}")
    value = float(token)
    if not math.isfinite(value) or value == 0.0:
        raise ValueError(f"invalid numeric evidence: {field}")
    return value


def _parse_record(line: str, marker: str, keys: tuple[str, ...]) -> dict[str, str]:
    parts = line.split(" ")
    if len(parts) != len(keys) + 1 or parts[0] != marker:
        raise ValueError(f"incomplete {marker} evidence record")
    raw: dict[str, str] = {}
    for piece, key in zip(parts[1:], keys, strict=True):
        name, separator, value = piece.partition("=")
        if separator != "=" or name != key or not value or "=" in value:
            raise ValueError(f"malformed {marker} evidence record")
        raw[key] = value
    return raw


def _close(first: float, second: float) -> bool:
    return abs(first - second) <= 2e-12 * max(first, second)


def _bounded(value: float, low: float, high: float, scale: float, field: str) -> None:
    tolerance = _PRINT_SLACK * scale
    if value < low - tolerance or value > high + tolerance:
        raise ValueError(f"V64 {field} contradicts its four corners")


def _parse_summary(line: str) -> dict[str, Any]:
    raw = _parse_record(line, SUMMARY, SUMMARY_KEYS)
    if raw["retry"] != "0":
        raise ValueError("V64 iteration/mesh/prestate is outside bounded protocol")
    if (
        raw["qualified"] != "0"
        or raw["committed"] != "0"
        or raw["four_corners_reassembled"] != "1"
    ):
        raise ValueError("V64 records falsely claim committed or certified state")
    record: dict[str, Any] = {
        "iteration": _integer(raw["iteration"], "iteration", 1, _MAX_ITERATION),
        "cells": _integer(raw["cells"], "cells", 1, 152),
        "phi_interaction_face": _integer(
            raw["phi_interaction_face"], "phi_interaction_face", 0, 10**12
        ),
        "nut_interaction_cell": _integer(
            raw["nut_interaction_cell"], "nut_interaction_cell", 0, 10**12
        ),
    }
    if record["nut_interaction_cell"] >= record["cells"]:
        raise ValueError("V64 operator hotspot outside valid range")
    for key in ("flow_changed", "sst_changed"):
        if raw[key] not in ("0", "1"):
            raise ValueError("V64 change flag invalid")
        record[key] = raw[key] == "1"
    for key in (
        "relative_flow_delta",
        "relative_sst_delta",
        "recomposition_error",
        "rc00",
        "rc10",
        "rc01",
        "rc11",
        "phi_flow",
        "phi_sst",
        "phi_interaction",
        "nut_flow",
        "nut_sst",
        "nut_interaction",
    ):
        record[key] = _scientific(raw[key], key)
    for key in ("rc00", "rc10", "rc01", "rc11"):
        if record[key] > 1e-10 * (1.0 + 1e-12):
            raise ValueError("V64 RC fixed point not closed at one corner")
    # relative = max |new-old| / max(1, |new|, |old|) is at most 2, and is
    # positive exactly when the corresponding fields changed.
    for changed, delta in (
        ("flow_changed", "relative_flow_delta"),
        ("sst_changed", "relative_sst_delta"),
    ):
        if record[delta] > 2.0 * (1.0 + 1e-12):
            raise ValueError("V64 relative state change exceeds producer bound")
        if record[changed] != (record[delta] > 0.0):
            raise ValueError("V64 change flag contradicts its magnitude")
    # Hotspots start at index 0 and move only on a strict improvement, so a
    # zero interaction is always reported at face/cell 0.
    if record["phi_interaction"] == 0.0 and record["phi_interaction_face"] != 0:
        raise ValueError("V64 zero phi interaction hotspot is not face 0")
    if record["nut_interaction"] == 0.0 and record["nut_interaction_cell"] != 0:
        raise ValueError("V64 zero nut interaction hotspot is not cell 0")
    return record


def _parse_block(line: str, cells: int) -> dict[str, Any]:
    raw = _parse_record(line, BLOCK, BLOCK_KEYS)
    if raw["qualified"] != "0" or raw["committed"] != "0":
        raise ValueError("V64 block falsely claims acceptance")
    record: dict[str, Any] = {
        "iteration": _integer(raw["iteration"], "iteration", 1, _MAX_ITERATION),
        "block": _integer(raw["block"], "block", 0, 5),
        "worst_after_cell": _integer(
            raw["worst_after_cell"], "worst_after_cell", 0, cells - 1
        ),
        "worst_interaction_cell": _integer(
            raw["worst_interaction_cell"], "worst_interaction_cell", 0, cells - 1
        ),
    }
    for key in (
        "raw00",
        "raw10",
        "raw01",
        "raw11",
        "flow_only_delta",
        "sst_only_delta",
        "interaction",
        "interaction_relative",
    ):
        record[key] = _scientific(raw[key], key)
    corners = [record[key] for key in ("raw00", "raw10", "raw01", "raw11")]
    scale = sum(corners)
    _bounded(
        record["flow_only_delta"],
        abs(record["raw10"] - record["raw00"]),
        record["raw10"] + record["raw00"],
        scale,
        "flow_only_delta",
    )
    _bounded(
        record["sst_only_delta"],
        abs(record["raw01"] - record["raw00"]),
        record["raw01"] + record["raw00"],
        scale,
        "sst_only_delta",
    )
    _bounded(
        record["interaction"],
        max(0.0, 2.0 * max(corners) - scale),
        scale,
        scale,
        "interaction",
    )
    # interaction_relative = interaction / max(raw corners, 1e-300) exactly.
    expected = record["interaction"] / max(max(corners), 1e-300)
    relative = record["interaction_relative"]
    if abs(relative - expected) > _PRINT_SLACK * max(relative, expected):
        raise ValueError("V64 interaction_relative contradicts its anchor")
    if record["interaction"] == 0.0 and record["worst_interaction_cell"] != 0:
        raise ValueError("V64 zero interaction hotspot is not cell 0")
    if record["raw11"] == 0.0 and record["worst_after_cell"] != 0:
        raise ValueError("V64 zero after-residual hotspot is not cell 0")
    return record


def _check_unchanged(summary: dict[str, Any], rows: list[dict[str, Any]]) -> None:
    # An unchanged half makes two corner pairs the same candidate, so their
    # RC defects, operator effects and residual corners coincide and the
    # interaction vanishes.
    if not summary["flow_changed"]:
        pairs = (("rc10", "rc00"), ("rc11", "rc01"))
        zeros = ("phi_flow", "phi_interaction", "nut_flow", "nut_interaction")
        row_pairs = (("raw10", "raw00"), ("raw11", "raw01"))
        row_zeros = ("flow_only_delta", "interaction")
    elif not summary["sst_changed"]:
        pairs = (("rc01", "rc00"), ("rc11", "rc10"))
        zeros = ("phi_sst", "phi_interaction", "nut_sst", "nut_interaction")
        row_pairs = (("raw01", "raw00"), ("raw11", "raw10"))
        row_zeros = ("sst_only_delta", "interaction")
    else:
        return
    if any(not _close(summary[a], summary[b]) for a, b in pairs) or any(
        summary[key] != 0.0 for key in zeros
    ):
        raise ValueError("V64 unchanged half contradicts its summary corners")
    for row in rows:
        if any(not _close(row[a], row[b]) for a, b in row_pairs) or any(
            row[key] != 0.0 for key in row_zeros
        ):
            raise ValueError("V64 unchanged half contradicts its block corners")


def parse(log: str) -> dict:
    if type(log) is not str:
        raise ValueError("invalid V64 log argument")
    if len(log) > _MAX_LOG_BYTES or "\x00" in log or "\r" in log:
        raise ValueError("V64 log is oversized or holds NUL/CR bytes")
    lines = log.split("\n")
    if len(lines) > 2 * _MAX_RECORDS + 1 or any(
        len(line) > _MAX_LINE_CHARS for line in lines
    ):
        raise ValueError("V64 log holds too many or overlong lines")
    records: list[tuple[str, str]] = []
    for line in lines:
        present = [marker for marker in (SUMMARY, BLOCK) if marker in line]
        if not present:
            continue
        if len(present) != 1 or line.count(present[0]) != 1:
            raise ValueError("unanchored V64 evidence")
        if not line.startswith(present[0] + " "):
            raise ValueError("unanchored V64 evidence")
        records.append((present[0], line))
        if len(records) > _MAX_RECORDS:
            raise ValueError("too many V64 evidence records")
    if not records:
        raise ValueError("no V64 causal records: not executed")

    reports = []
    cells_seen: int | None = None
    last_iteration = 0
    index = 0
    while index < len(records):
        marker, line = records[index]
        if marker != SUMMARY:
            raise ValueError("V64 causal block without its summary")
        summary = _parse_summary(line)
        if summary["iteration"] <= last_iteration:
            raise ValueError("V64 causal summaries out of producer order")
        last_iteration = summary["iteration"]
        if cells_seen is None:
            cells_seen = summary["cells"]
        elif summary["cells"] != cells_seen:
            raise ValueError("V64 cell count changed within one log")
        group = records[index + 1 : index + 7]
        if len(group) != 6 or any(marker != BLOCK for marker, _ in group):
            raise ValueError("missing V64 physical block")
        rows = []
        for expected_block, (_, block_line) in enumerate(group):
            row = _parse_block(block_line, summary["cells"])
            if row["iteration"] != summary["iteration"]:
                raise ValueError("V64 causal block iteration mismatch")
            if row["block"] != expected_block:
                raise ValueError("V64 causal blocks out of producer order")
            rows.append(row)
        index += 7
        _check_unchanged(summary, rows)
        if not summary["flow_changed"] and not summary["sst_changed"]:
            # Both halves unchanged: also the SST identities must hold.
            _check_unchanged({**summary, "flow_changed": True}, rows)
        if summary["recomposition_error"] > 1e-7 * max(
            1.0,
            *(
                max(row[k] for k in ("raw00", "raw10", "raw01", "raw11"))
                for row in rows
            ),
        ):
            raise ValueError("V64 four-corner closure not reproducible")
        reports.append(
            {
                "iteration": summary["iteration"],
                "cells": summary["cells"],
                "flow_changed": summary["flow_changed"],
                "sst_changed": summary["sst_changed"],
                "blocks": [
                    {
                        "block": row["block"],
                        **{
                            key: row[key]
                            for key in (
                                "raw00",
                                "raw10",
                                "raw01",
                                "raw11",
                                "flow_only_delta",
                                "sst_only_delta",
                                "interaction",
                                "interaction_relative",
                            )
                        },
                        "hotspot_after": row["worst_after_cell"],
                        "hotspot_interaction": row["worst_interaction_cell"],
                    }
                    for row in rows
                ],
                "max_rc_defect": max(
                    summary[key] for key in ("rc00", "rc10", "rc01", "rc11")
                ),
                "rhie_chow_coupling": {
                    key: summary[key]
                    for key in ("phi_flow", "phi_sst", "phi_interaction")
                },
                "eddy_viscosity_coupling": {
                    key: summary[key]
                    for key in ("nut_flow", "nut_sst", "nut_interaction")
                },
            }
        )
    return {
        "schema": "CFDX-BFS-CAUSAL-COUNTERFACTUAL/V64",
        "status": "DIAGNOSTIC_ONLY_NOT_A_FROZEN_SOLVE",
        "newton_accepted": False,
        "physical_qualification": False,
        "iterations": reports,
    }


def _clean_path(text: object, label: str) -> Path:
    if not isinstance(text, str) or not text or len(text) > _MAX_PATH_CHARS:
        raise ValueError(f"{label}: invalid path")
    if any(ord(char) < 32 or ord(char) == 127 for char in text):
        raise ValueError(f"{label}: invalid path")
    return Path(text)


def _read_log(path: Path) -> str:
    try:
        info = path.lstat()
    except OSError as exc:
        raise ValueError("log: missing or unreadable file") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode) or not info.st_size:
        raise ValueError("log: must be a regular non-symlink file")
    if info.st_size > _MAX_LOG_BYTES:
        raise ValueError(f"log: exceeds the {_MAX_LOG_BYTES}-byte bound")
    descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    chunks: list[bytes] = []
    total = 0
    try:
        opened = os.fstat(descriptor)
        if (
            not stat.S_ISREG(opened.st_mode)
            or opened.st_size > _MAX_LOG_BYTES
            or (opened.st_dev, opened.st_ino) != (info.st_dev, info.st_ino)
        ):
            raise ValueError("log: must be a bounded regular file")
        while True:
            chunk = os.read(descriptor, min(1024 * 1024, _MAX_LOG_BYTES + 1 - total))
            if not chunk:
                break
            total += len(chunk)
            if total > _MAX_LOG_BYTES:
                raise ValueError("log: exceeds the size bound")
            chunks.append(chunk)
    finally:
        os.close(descriptor)
    if not total:
        raise ValueError("log: missing or empty file")
    try:
        return b"".join(chunks).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("log: not UTF-8 text") from exc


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
            raise ValueError("output must not overwrite an input file")
        if (
            os.path.lexists(path)
            and os.path.lexists(input_path)
            and os.path.samefile(path, input_path)
        ):
            raise ValueError("output must not overwrite an input file")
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
        print("V64_CAUSAL_ERROR: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--log", required=True)
    parser.add_argument("--output", required=True)
    try:
        seen: set[str] = set()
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
        payload = json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        _write_output(output_path, [log_path], payload)
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, OSError) as exc:
        print(f"V64_CAUSAL_ERROR: {exc}", file=sys.stderr)
        return 2
    print("V64_CAUSAL_EVIDENCE_COMPLETE_DIAGNOSTIC_ONLY")
    return 0


if __name__ == "__main__":
    sys.exit(main())
