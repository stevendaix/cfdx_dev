"""Fail-closed, read-only V46 BFS post-SST face audit, NOT physical validation.

Consumes POST_SST_FACE_CELL_V46 and POST_SST_FACE_V46 emitted by the production
solver. Never turns linear/SST certificates into a CFD qualification.

Producer contract (steady_incompressible_solver.h, opt-in
CFDX_POST_SST_FACE_V46=1): for every iteration of one bounded window
(at most 256 iterations), for component 0 then component 1, every selected
cell (at most 32, in selection order) is emitted as one CELL record
immediately followed by its FACE records. Doubles are printed scientific
with 17 digits after the decimal point, committed=0 qualified=0 always, and
any diagnostic failure is an explicit POST_SST_FACE_ERROR_V46 line. Only
records in that exact form and order are accepted.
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

CELL_MARKER = "POST_SST_FACE_CELL_V46"
FACE_MARKER = "POST_SST_FACE_V46"
ERROR_MARKER = "POST_SST_FACE_ERROR_V46"
MAX_LOG_BYTES = 64 * 1024 * 1024
MAX_LINE_CHARS = 1024 * 1024
MAX_PATH_CHARS = 4096
MAX_ITERATION = 10_000_000
MAX_WINDOW_SPAN = 255
MAX_SELECTED_CELLS = 32
MAX_CELL_ID = 100_000_000
MAX_FACE_ID = 1_000_000_000
MAX_FACES_PER_CELL = 4096
NUMERICS = (
    "u",
    "conv",
    "visc",
    "transpose",
    "pressure",
    "body",
    "mass_div",
    "bounded",
    "collocated_delta",
    "physical",
    "face_operator",
    "csr",
    "closure",
    "closure_scale",
    "nu_t",
    "k",
    "omega",
)
FACE_VALUES = ("mass", "conv", "visc", "transpose", "collocated_delta")
_CELL_KEYS = (
    "iteration",
    "component",
    "cell",
    "faces",
    "u",
    "bounded_mode",
    "conv",
    "visc",
    "transpose",
    "pressure",
    "body",
    "mass_div",
    "bounded",
    "collocated_delta",
    "physical",
    "face_operator",
    "csr",
    "closure",
    "closure_scale",
    "face_ok",
    "csr_ok",
    "all_csr_ok",
    "nu_t",
    "k",
    "omega",
    "committed",
    "qualified",
)
_FACE_KEYS = (
    "iteration",
    "component",
    "cell",
    "face",
    "owner",
    "neighbour",
    "sign",
    "patch",
    "mass",
    "conv",
    "visc",
    "transpose",
    "collocated_delta",
    "committed",
    "qualified",
)
_INT_RE = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_SCI_RE = re.compile(r"-?[0-9]\.[0-9]{17}e[+-][0-9]{2,}\Z")
_PATCH_RE = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.\-]{0,127}\Z")
_CELLS_RE = re.compile(r"(?:0|[1-9][0-9]*)(?:,(?:0|[1-9][0-9]*))*\Z")


def _parse_record(line: str, marker: str, keys: tuple[str, ...]) -> dict[str, str]:
    parts = line.split(" ")
    if len(parts) != len(keys) + 1 or parts[0] != marker:
        raise ValueError("incomplete V46 evidence record")
    raw: dict[str, str] = {}
    for piece, key in zip(parts[1:], keys, strict=True):
        name, separator, value = piece.partition("=")
        if separator != "=" or name != key or not value or "=" in value:
            raise ValueError("incomplete V46 evidence record")
        raw[key] = value
    return raw


def _int_token(token: str, key: str, low: int, high: int) -> int:
    if len(token) > 10 or _INT_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in V46 evidence")
    value = int(token)
    if not low <= value <= high:
        raise ValueError(f"invalid {key} in V46 evidence")
    return value


def _sci_token(token: str, key: str) -> float:
    """Exact producer double: scientific, 17 digits after the point."""
    if len(token) > 32 or _SCI_RE.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in V46 evidence")
    value = float(token)
    if not math.isfinite(value) or f"{value:.17e}" != token:
        raise ValueError(f"non-canonical {key} in V46 evidence")
    return value


def _close(a: float, b: float, scale: float) -> bool:
    return abs(a - b) <= 2e-10 * max(1e-15, scale)


def _exact(a: float, b: float, scale: float) -> bool:
    """Printed-arithmetic identity: only rounding of the printed doubles."""
    return abs(a - b) <= 1e-12 * max(scale, 1e-300)


def _validate_expected(expected_cells: Any) -> tuple[int, ...] | None:
    if expected_cells is None:
        return None
    if type(expected_cells) in (set, frozenset):
        ordered = None
        values = list(expected_cells)
    elif type(expected_cells) in (list, tuple):
        values = list(expected_cells)
        ordered = tuple(values)
    else:
        raise ValueError("invalid expected V46 cells")
    if not 1 <= len(values) <= MAX_SELECTED_CELLS:
        raise ValueError("invalid expected V46 cells")
    for value in values:
        if type(value) is not int or not 0 <= value <= MAX_CELL_ID:
            raise ValueError("invalid expected V46 cells")
    if len(set(values)) != len(values):
        raise ValueError("duplicate expected V46 cells")
    return ordered


def certify(log: str, expected_cells: Any = None) -> dict[str, Any]:
    if type(log) is not str or len(log) > MAX_LOG_BYTES:
        raise ValueError("invalid V46 log")
    if "\x00" in log or "\r" in log:
        raise ValueError("invalid V46 log")
    selection = _validate_expected(expected_cells)
    if expected_cells is not None and selection is None:
        selection = ()  # unordered expectation: infer order, check the set
    expected_set = (
        None if expected_cells is None else set(expected_cells)  # type: ignore[arg-type]
    )

    summaries: dict[tuple[int, int, int], dict[str, float]] = {}
    faces: dict[tuple[int, int, int], list[dict[str, Any]]] = {}
    topology: dict[int, tuple[int, int, str]] = {}
    cell_face_ids: dict[int, tuple[int, ...]] = {}
    bounded_mode: int | None = None
    iterations: list[int] = []
    # Producer-order state machine: iteration blocks ascending, component 0
    # block then component 1 block, selected cells in selection order, each
    # CELL record immediately followed by its FACE records.
    block_cells: list[int] = []
    block_component = -1
    pending: tuple[int, int, int, int] | None = None  # key + faces remaining
    seen_face_ids: set[int] = set()

    def close_block() -> None:
        nonlocal selection, block_cells
        if block_component < 0 or not block_cells:
            return
        if selection:
            if tuple(block_cells) != selection:
                raise ValueError("V46 cell block does not match the selection")
        elif block_cells:
            if expected_set is not None and set(block_cells) != expected_set:
                raise ValueError("V46 cell block does not match the selection")
            selection = tuple(block_cells)
        block_cells = []

    for line in log.split("\n"):
        if len(line) > MAX_LINE_CHARS:
            raise ValueError("V46 log line exceeds the bound")
        if "POST_SST_FACE" not in line:
            continue
        if line.startswith(CELL_MARKER + " "):
            if pending is not None:
                raise ValueError("V46 cell record inside face records")
            raw = _parse_record(line, CELL_MARKER, _CELL_KEYS)
            iteration = _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION)
            component = _int_token(raw["component"], "component", 0, 1)
            cell = _int_token(raw["cell"], "cell", 0, MAX_CELL_ID)
            n_faces = _int_token(raw["faces"], "faces", 1, MAX_FACES_PER_CELL)
            mode = _int_token(raw["bounded_mode"], "bounded_mode", 0, 1)
            if bounded_mode is None:
                bounded_mode = mode
            elif mode != bounded_mode:
                raise ValueError("V46 bounded mode changed inside one log")
            for flag in ("face_ok", "csr_ok", "all_csr_ok"):
                if raw[flag] != "1":
                    raise ValueError("face/CSR closure not certified")
            if raw["committed"] != "0" or raw["qualified"] != "0":
                raise ValueError("false V46 physical qualification claim")
            values = {name: _sci_token(raw[name], name) for name in NUMERICS}
            if values["nu_t"] < 0 or values["k"] < 0 or values["omega"] <= 0:
                raise ValueError("invalid V46 SST state")
            if not iterations or iteration != iterations[-1]:
                if iterations and iteration < iterations[-1]:
                    raise ValueError("V46 iterations out of producer order")
                if iterations and block_component != 1:
                    raise ValueError("V46 iteration block missing a component")
                close_block()
                iterations.append(iteration)
                if iterations[-1] - iterations[0] > MAX_WINDOW_SPAN:
                    raise ValueError("V46 iterations exceed one bounded window")
                block_component = -1
            if component != block_component:
                if component != block_component + 1:
                    raise ValueError("V46 components out of producer order")
                close_block()
                block_component = component
            if cell in block_cells:
                raise ValueError("duplicate V46 cell report")
            block_cells.append(cell)
            key = (iteration, component, cell)
            summaries[key] = values
            faces[key] = []
            pending = (iteration, component, cell, n_faces)
            seen_face_ids = set()
        elif line.startswith(FACE_MARKER + " "):
            if pending is None:
                raise ValueError("V46 face record without its cell record")
            raw = _parse_record(line, FACE_MARKER, _FACE_KEYS)
            iteration = _int_token(raw["iteration"], "iteration", 1, MAX_ITERATION)
            component = _int_token(raw["component"], "component", 0, 1)
            cell = _int_token(raw["cell"], "cell", 0, MAX_CELL_ID)
            if (iteration, component, cell) != pending[:3]:
                raise ValueError("V46 face record does not follow its cell record")
            face_id = _int_token(raw["face"], "face", 0, MAX_FACE_ID)
            owner = _int_token(raw["owner"], "owner", 0, MAX_CELL_ID)
            if raw["neighbour"] == "-1":
                neighbour = -1
            else:
                neighbour = _int_token(raw["neighbour"], "neighbour", 0, MAX_CELL_ID)
            if raw["sign"] not in ("-1", "1"):
                raise ValueError("invalid V46 orientation")
            sign = int(raw["sign"])
            patch = raw["patch"]
            if _PATCH_RE.fullmatch(patch) is None:
                raise ValueError("invalid V46 patch identity")
            if owner == neighbour:
                raise ValueError("invalid V46 orientation")
            if (sign == 1 and cell != owner) or (sign == -1 and cell != neighbour):
                raise ValueError("inconsistent V46 owner/neighbour sign")
            if neighbour == -1 and patch == "internal":
                raise ValueError("boundary patch identity missing")
            if neighbour >= 0 and patch != "internal":
                raise ValueError("internal face misidentified")
            if raw["committed"] != "0" or raw["qualified"] != "0":
                raise ValueError("false V46 face qualification")
            if face_id in seen_face_ids:
                raise ValueError("duplicate V46 face id")
            seen_face_ids.add(face_id)
            known = topology.setdefault(face_id, (owner, neighbour, patch))
            if known != (owner, neighbour, patch):
                raise ValueError("V46 face topology changed inside one log")
            row: dict[str, Any] = {
                "face": face_id,
                "owner": owner,
                "neighbour": neighbour,
                "sign": sign,
                "patch": patch,
            }
            for name in FACE_VALUES:
                row[name] = _sci_token(raw[name], name)
            faces[pending[:3]].append(row)
            remaining = pending[3] - 1
            pending = None if remaining == 0 else (*pending[:3], remaining)
            if pending is None:
                ids = tuple(r["face"] for r in faces[(iteration, component, cell)])
                known_ids = cell_face_ids.setdefault(cell, ids)
                if known_ids != ids:
                    raise ValueError("V46 cell face set changed inside one log")
        elif ERROR_MARKER in line:
            raise ValueError("production face diagnostic failed: " + line)
        else:
            raise ValueError("malformed V46 evidence line")
    if pending is not None or not summaries:
        raise ValueError("missing V46 face/cell evidence")
    if block_component != 1:
        raise ValueError("V46 iteration block missing a component")
    close_block()

    # A face shared by two selected cells is printed once from each side
    # with exactly negated oriented fluxes.
    for iteration in iterations:
        for component in (0, 1):
            by_face: dict[int, list[dict[str, Any]]] = {}
            for cell in selection or ():
                for row in faces[(iteration, component, cell)]:
                    by_face.setdefault(row["face"], []).append(row)
            for rows in by_face.values():
                if len(rows) > 2:
                    raise ValueError("V46 face reported for too many cells")
                if len(rows) == 2:
                    a, b = rows
                    if a["sign"] == b["sign"] or any(
                        a[name] != -b[name] for name in FACE_VALUES
                    ):
                        raise ValueError("shared V46 face fluxes are not negated")

    by_phase: dict[str, dict[str, float]] = {}
    count = 0
    max_gap = 0.0
    face_counts = []
    for key in sorted(summaries):
        iteration, component, cell = key
        s = summaries[key]
        face_rows = faces[key]
        face_counts.append(len(face_rows))
        totals = {name: 0.0 for name in FACE_VALUES}
        for row in face_rows:
            for name in FACE_VALUES:
                totals[name] += row[name]
        scale = max(
            abs(s[name])
            for name in ("conv", "visc", "transpose", "mass_div", "collocated_delta")
        )
        for name in ("conv", "visc", "transpose", "mass_div", "collocated_delta"):
            source = "mass" if name == "mass_div" else name
            if not _close(totals[source], s[name], scale):
                raise ValueError("face sum does not reproduce cell " + name)
        physical = s["conv"] + s["visc"] + s["transpose"] + s["pressure"] + s["body"]
        if not _exact(
            physical,
            s["physical"],
            max(abs(physical), abs(s["physical"])),
        ):
            raise ValueError("physical cell decomposition does not close")
        bounded = -(bounded_mode or 0) * s["u"] * s["mass_div"]
        if not _exact(bounded, s["bounded"], max(abs(bounded), abs(s["bounded"]))):
            raise ValueError("bounded divergence incorrect")
        face_operator = physical + s["bounded"]
        if not _exact(
            face_operator,
            s["face_operator"],
            max(abs(face_operator), abs(s["face_operator"])),
        ):
            raise ValueError("physical vs bounded operator mismatch")
        gap = s["csr"] - s["face_operator"]
        closure = s["closure"]
        arithmetic_scale = s["closure_scale"]
        # Producer scale maxes the CSR absolute-term sum with the printed
        # absolute-term sum, so it can exceed but never hide the latter.
        printed_scale = sum(
            abs(s[name])
            for name in ("conv", "visc", "transpose", "pressure", "body", "bounded")
        )
        if arithmetic_scale < printed_scale * (1.0 - 1e-12):
            raise ValueError("CSR/face evidence inconsistent")
        if not _exact(
            gap, closure, max(abs(s["csr"]), abs(s["face_operator"]), abs(closure))
        ) or not _close(closure, 0.0, arithmetic_scale):
            raise ValueError("CSR/face evidence inconsistent")
        max_gap = max(max_gap, abs(gap))
        by_phase[f"{iteration}:{component}:{cell}"] = {
            k: s[k]
            for k in (
                "physical",
                "face_operator",
                "csr",
                "pressure",
                "visc",
                "conv",
                "transpose",
                "nu_t",
            )
        }
        count += 1
    # Compare exactly consecutive physical iterates. A reset/restart is a
    # separate trajectory: never invent a comparison across a missing state.
    # The bounded term and pressure/source deltas must be included; face fluxes
    # alone are not the full nonlinear FV momentum residual.
    term_names = ("conv", "visc", "transpose", "pressure", "body", "bounded")
    changes = []
    for iteration, component, cell in sorted(summaries):
        key = (iteration, component, cell)
        previous = (iteration - 1, component, cell)
        if previous not in summaries:
            continue
        before, after = summaries[previous], summaries[key]
        deltas = {name: after[name] - before[name] for name in term_names}
        residual_change = after["csr"] - before["csr"]
        residual_scale = max(
            abs(after["csr"]),
            abs(before["csr"]),
            *(abs(x) for x in deltas.values()),
        )
        if not _close(sum(deltas.values()), residual_change, residual_scale):
            raise ValueError("nonlinear phase delta fails FV/CSR recomposition")
        prior_face = {row["face"]: row for row in faces[previous]}
        latest_face = {row["face"]: row for row in faces[key]}
        changed_faces = []
        for fid in sorted(prior_face):
            a, b = prior_face[fid], latest_face[fid]
            increments = {name: b[name] - a[name] for name in FACE_VALUES}
            changed_faces.append(
                {
                    "face": fid,
                    "patch": b["patch"],
                    "mass_direction_reversed": a["mass"] * b["mass"] < 0.0,
                    "delta_mass": increments["mass"],
                    "delta_convection": increments["conv"],
                    "delta_viscosity": increments["visc"],
                    "delta_transpose": increments["transpose"],
                    "delta_collocated": increments["collocated_delta"],
                    "delta_fv_face": increments["conv"]
                    + increments["visc"]
                    + increments["transpose"],
                }
            )
        changed_faces.sort(key=lambda row: (-abs(row["delta_fv_face"]), row["face"]))
        changes.append(
            {
                "from": iteration - 1,
                "to": iteration,
                "component": component,
                "cell": cell,
                "delta_csr": residual_change,
                "delta_terms": deltas,
                "delta_nu_t": after["nu_t"] - before["nu_t"],
                "dominant_terms": sorted(deltas, key=lambda n: -abs(deltas[n])),
                "mass_flux_direction_reversals": sum(
                    1 for row in changed_faces if row["mass_direction_reversed"]
                ),
                "most_changed_faces": changed_faces[:6],
            }
        )
    return {
        "status": "DIAGNOSTIC_ONLY_UNQUALIFIED",
        "physically_converged": False,
        "cells": count,
        "faces": sum(face_counts),
        "iterations": iterations,
        "components": [0, 1],
        "selected_cells": sorted(selection or ()),
        "max_matrix_face_gap": max_gap,
        "per_phase": by_phase,
        "consecutive_phase_deltas": changes,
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
        raise ValueError("missing or empty V46 production log") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode) or not info.st_size:
        raise ValueError("missing or empty V46 production log")
    if info.st_size > MAX_LOG_BYTES:
        raise ValueError(f"production log exceeds the {MAX_LOG_BYTES}-byte bound")
    descriptor = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    chunks: list[bytes] = []
    total = 0
    try:
        opened = os.fstat(descriptor)
        if not stat.S_ISREG(opened.st_mode) or opened.st_size > MAX_LOG_BYTES:
            raise ValueError("production log must be a bounded regular file")
        while True:
            chunk = os.read(descriptor, min(1024 * 1024, MAX_LOG_BYTES + 1 - total))
            if not chunk:
                break
            total += len(chunk)
            if total > MAX_LOG_BYTES:
                raise ValueError("production log exceeds the size bound")
            chunks.append(chunk)
    finally:
        os.close(descriptor)
    if not total:
        raise ValueError("missing or empty V46 production log")
    try:
        return b"".join(chunks).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("production log is not UTF-8 text") from exc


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


def _write_output(path: Path, log_path: Path, data: str) -> None:
    if os.path.abspath(path) == os.path.abspath(log_path):
        raise ValueError("output must not overwrite the input log")
    _check_ancestors(path, "output")
    if os.path.lexists(path):
        raise ValueError("output already exists; refusing to overwrite")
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
        # Hard-link publication is atomic and cannot clobber an existing
        # file or follow a symlink planted at the output path.
        os.link(temporary, path, follow_symlinks=False)
    finally:
        try:
            temporary.unlink()
        except OSError:
            pass


def _parse_cells(text: str) -> tuple[int, ...]:
    if _CELLS_RE.fullmatch(text) is None:
        raise ValueError("invalid --cells list")
    cells = tuple(int(item) for item in text.split(","))
    _validate_expected(cells)
    return cells


class _Parser(argparse.ArgumentParser):
    def error(self, message: str) -> None:
        raise ValueError(message)


def main(argv: list[str] | tuple[str, ...] | None = None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print("V46_FACE_ERROR: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--log", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--cells", default="1,2,12,30")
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
        cells = _parse_cells(args.cells)
        result = certify(_read_log(log_path), expected_cells=cells)
        payload = json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
        _write_output(output_path, log_path, payload)
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (ValueError, OSError) as exc:
        print(f"V46_FACE_ERROR: {exc}", file=sys.stderr)
        return 2
    print(
        f"V46 diagnostic-only: {result['cells']} rows, {result['faces']} faces, "
        "physical qualification=NO"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
