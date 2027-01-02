"""Fail-closed A/B proof for experimental SST branch preconditioning V34.

This tool never certifies BFS physics or a globally accepted outer iteration.
The reference HDF5 and V34 HDF5 must be byte-for-byte identical on geometry;
only one explicit numerics option may vary.

The producer (``sst_solver.h``) emits ``SST_JFNK_V22`` and
``SST_BRANCH_PRECOND_V34`` records with a trailing ``qualified=0``,
``SST_ACCEPTANCE_GATES`` records with a trailing ``qualified_bfs=0`` and
``SST_TRANSPORT_DIAGNOSTIC`` records with no sentinel; the V34 record
covers at most two sampled cells with five residual evaluations per
non-switch-skipped cell. The first outer attempt ends at the canonical
``CFDX nonlinear iteration 1 rejected; retry=N`` record
(``steady_incompressible_solver.h``). Corrupt or forged evidence is
refused instead of reinterpreted: duplicate keys must not let a later
value hide an earlier claim, a V34 record in the control log contaminates
the comparison, coerced numbers (underscores, ``01`` counts, underflow of
a merit to zero) are not evidence, and HDF5 datasets that merely share
bytes under a different shape, dtype or attributes are not identical
geometry.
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

FLAG = "sst_branch_preconditioner_v34_experimental"

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_PATH_CHARS = 4096
_MAX_ROWS = 1_000_000
_MAX_ITERATION = 10_000_000
_MAX_CELL = 4095  # producer gate: n <= 4096 cells, ids are 0-based
_MAX_CONFIG_CHARS = 16_777_216

_TRANSPORT = "SST_TRANSPORT_DIAGNOSTIC"
_JFNK = "SST_JFNK_V22"
_GATES = "SST_ACCEPTANCE_GATES"
_BRANCH = "SST_BRANCH_PRECOND_V34"
_MARKERS = (_TRANSPORT, _JFNK, _GATES, _BRANCH)
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_REJECTED = re.compile(
    r"CFDX nonlinear iteration (0|[1-9][0-9]*) rejected; "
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
_BRANCH_COUNTS = (
    "evaluated",
    "corrected",
    "skipped_switch",
    "skipped_nonsmooth",
    "skipped_singular",
)


def _number(row: dict[str, str], key: str) -> float:
    raw = row.get(key)
    if raw is None or not _NUMBER.fullmatch(raw):
        raise ValueError(f"missing or malformed V34 key: {key}")
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"V34 key overflows a double: {key}")
    if value == 0.0 and any(char in "123456789" for char in raw):
        raise ValueError(f"V34 key underflows to zero: {key}")
    return value + 0.0  # normalize -0.0


def _nonnegative(row: dict[str, str], key: str) -> float:
    value = _number(row, key)
    if value < 0:
        raise ValueError(f"negative V34 diagnostic: {key}")
    return value


def _count(row: dict[str, str], key: str) -> int:
    raw = row.get(key)
    if raw is None or not _INTEGER.fullmatch(raw) or len(raw) > 16:
        raise ValueError(f"missing or malformed V34 count: {key}")
    return int(raw)


def _flag(row: dict[str, str], key: str) -> bool:
    raw = row.get(key)
    if raw not in ("0", "1"):
        raise ValueError(f"V34 flag must be exactly 0 or 1: {key}")
    return raw == "1"


def _check_sentinels(marker: str, row: dict[str, str]) -> None:
    for key in ("qualified", "qualified_bfs"):
        if row.get(key) not in (None, "0"):
            raise ValueError("diagnostic row must never assert qualification")
    required = {_JFNK: "qualified", _BRANCH: "qualified", _GATES: "qualified_bfs"}
    key = required.get(marker)
    if key is not None and row.get(key) != "0":
        raise ValueError("diagnostic row must never assert BFS certification")


def _branch_cells(row: dict[str, str]) -> list[int]:
    raw = row.get("cells")
    if raw is None:
        raise ValueError("V34 failed to sample a physical hotspot")
    parts = raw.split(",")
    if not 1 <= len(parts) <= 2:
        raise ValueError("V34 sampled-cell count out of bounds")
    cells = []
    for part in parts:
        if not _INTEGER.fullmatch(part) or len(part) > 16:
            raise ValueError("malformed V34 sampled cell")
        cell = int(part)
        if cell > _MAX_CELL:
            raise ValueError("V34 sampled cell out of bounds")
        cells.append(cell)
    if len(set(cells)) != len(cells):
        raise ValueError("duplicated V34 sampled cell")
    return cells


def _validate_branch(row: dict[str, str]) -> None:
    cells = _branch_cells(row)
    counts = {key: _count(row, key) for key in _BRANCH_COUNTS}
    max_difference = _nonnegative(row, "max_difference")
    max_gap = _nonnegative(row, "max_unilateral_gap")
    sampled = len(cells)
    # Producer contract: five residual evaluations per cell that is not
    # skipped near a branch switch, and every sampled cell ends corrected
    # or in exactly one emitted skip bucket (small-change skips are not
    # emitted, hence the inequality).
    if counts["evaluated"] != 5 * (sampled - counts["skipped_switch"]):
        raise ValueError("V34 correction falsely qualified or unbounded")
    accounted = (
        counts["corrected"]
        + counts["skipped_switch"]
        + counts["skipped_nonsmooth"]
        + counts["skipped_singular"]
    )
    if accounted > sampled:
        raise ValueError("V34 sampled-cell accounting out of bounds")
    if counts["skipped_switch"] == sampled and (max_difference or max_gap):
        raise ValueError("V34 maxima reported without any evaluation")
    if counts["skipped_switch"] + counts["skipped_nonsmooth"] == sampled and (
        max_difference
    ):
        raise ValueError("V34 difference reported without any smooth cell")


def _validate_row(marker: str, row: dict[str, str]) -> int:
    _check_sentinels(marker, row)
    iteration = _count(row, "iteration")
    if not 1 <= iteration <= _MAX_ITERATION:
        raise ValueError("record iteration out of bounds")
    if marker == _TRANSPORT:
        _nonnegative(row, "k_local_relative")
        _nonnegative(row, "omega_local_relative")
    elif marker == _JFNK:
        selected = row.get("selected")
        if selected not in _SELECTED:
            raise ValueError("unknown selected solver branch")
        if "accepted" in row and _flag(row, "accepted") != (selected != "none"):
            raise ValueError("accepted flag contradicts selected branch")
    elif marker == _GATES:
        _flag(row, "outer_update_ok")
        if _number(row, "tolerance") != 1e-8:
            raise ValueError("physical SST tolerance changed")
    else:
        _validate_branch(row)
    return iteration


def _first_attempt(text: str, *, experimental: bool) -> dict[str, dict[str, str]]:
    """Iteration-10 records of the first outer attempt, fully validated."""
    if type(text) is not str:
        raise ValueError("log must be text")
    sampled: dict[str, dict[str, str]] = {}
    last_iteration: dict[str, int] = {}
    rows_seen = 0
    rejected = False
    for line in text.splitlines():
        if line.startswith("CFDX nonlinear iteration "):
            match = _REJECTED.match(line)
            if match:
                if match.group(1) != "1":
                    raise ValueError(
                        "first outer rejection not proven; cannot certify comparison"
                    )
                rejected = True
                break  # first attempt ends at its canonical rejection
            if "rejected" in line:
                raise ValueError(f"malformed rejected-step record {line[:64]!r}")
            continue
        marker = next(
            (name for name in _MARKERS if line == name or line.startswith(name + " ")),
            None,
        )
        if marker is None:
            if any(name in line for name in _MARKERS) or (
                "CFDX nonlinear iteration" in line and "rejected" in line
            ):
                raise ValueError(f"unanchored diagnostic record {line[:64]!r}")
            continue
        if any(name in line[len(marker) :] for name in _MARKERS):
            raise ValueError(f"unanchored diagnostic record {line[:64]!r}")
        rows_seen += 1
        if rows_seen > _MAX_ROWS:
            raise ValueError("too many diagnostic records")
        # kv() strips the SST_JFNK_V22 marker; reuse its duplicate/junk
        # checks for these records under their own markers.
        row = kv(_JFNK + line[len(marker) :])
        if marker != _JFNK and any(
            key == "reason" or key.endswith("_reason") for key in row
        ):
            raise ValueError("free-text reason outside the JFNK record")
        iteration = _validate_row(marker, row)
        if iteration <= last_iteration.get(marker, 0):
            raise ValueError(f"duplicated or non-monotonic {marker} record")
        last_iteration[marker] = iteration
        if marker == _BRANCH and not experimental:
            raise ValueError("V34 record in the control log")
        if iteration == 10:
            sampled[marker] = row
    if not rejected:
        raise ValueError("first outer rejection not proven; cannot certify comparison")
    required = (_TRANSPORT, _JFNK, _GATES) + ((_BRANCH,) if experimental else ())
    for marker in required:
        if marker not in sampled:
            raise ValueError(f"expected exactly one {marker} iteration=10")
    return sampled


def _checked_path(path: object) -> str:
    if isinstance(path, (str, os.PathLike)):
        text = os.fspath(path)
        if type(text) is not str:
            raise ValueError("path must be a text path")
    else:
        raise TypeError("path must be a path")
    if not text or len(text) > _MAX_PATH_CHARS or "\x00" in text:
        raise ValueError("path must be a bounded non-empty path")
    if any(ord(char) < 0x20 or ord(char) == 0x7F for char in text):
        raise ValueError("path must not contain control characters")
    return text


def _require_regular_file(path: str) -> None:
    try:
        info = os.stat(path)
    except OSError as exc:
        raise ValueError(f"cannot open {path}: {exc.strerror or exc}") from None
    if not stat.S_ISREG(info.st_mode):
        raise ValueError(f"{path} is not a regular file")


def _attr_key(value: object) -> tuple:
    if (
        hasattr(value, "dtype")
        and hasattr(value, "shape")
        and hasattr(value, "tobytes")
    ):
        return ("array", value.dtype.str, value.shape, value.tobytes())
    if isinstance(value, str):
        return ("str", value)
    if isinstance(value, (bytes, bytearray)):
        return ("bytes", bytes(value))
    return (type(value).__name__, repr(value))


def _attrs_key(attrs, *, skip_case_setup: bool = False) -> dict:
    return {
        key: _attr_key(value)
        for key, value in attrs.items()
        if not (skip_case_setup and key == "case_setup_json")
    }


def _dataset_bytes(dataset) -> bytes:
    # Compare in bounded slabs so a large geometry dataset is not loaded
    # whole; the caller checks shape/dtype before the bytes.
    if dataset.ndim == 0:
        return dataset[()].tobytes()
    if dataset.size == 0:
        return b""
    row_bytes = max(1, dataset[0:1].nbytes)
    step = max(1, (64 * 1024**2) // row_bytes)
    chunks = []
    for start in range(0, dataset.shape[0], step):
        chunks.append(dataset[start : start + step].tobytes())
    return b"".join(chunks)


def _parse_config(raw: object) -> dict:
    if isinstance(raw, (bytes, bytearray)):
        try:
            raw = bytes(raw).decode("utf-8")
        except UnicodeDecodeError:
            raise ValueError("case_setup_json is not valid UTF-8") from None
    if type(raw) is not str or len(raw) > _MAX_CONFIG_CHARS:
        raise ValueError("case_setup_json must be a bounded JSON string")

    def object_pairs(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate case_setup_json key: {key}")
            result[key] = value
        return result

    def parse_float(text):
        value = float(text)
        if not math.isfinite(value):
            raise ValueError("nonfinite case_setup_json number")
        return value

    def parse_int(text):
        if len(text.lstrip("-")) > 128:
            raise ValueError("case_setup_json integer out of bounds")
        return int(text)

    def parse_constant(text):
        raise ValueError(f"nonfinite case_setup_json constant: {text}")

    try:
        config = json.loads(
            raw,
            object_pairs_hook=object_pairs,
            parse_float=parse_float,
            parse_int=parse_int,
            parse_constant=parse_constant,
        )
    except (json.JSONDecodeError, RecursionError) as exc:
        raise ValueError("case_setup_json is not valid JSON") from exc
    if type(config) is not dict:
        raise ValueError("case_setup_json must be a JSON object")
    numerics = config.get("numerics")
    if type(numerics) is not dict or type(numerics.get("raw_settings")) is not dict:
        raise ValueError("case_setup_json carries no numerics.raw_settings object")
    return config


def verify_cases(reference, experimental):
    reference_path = _checked_path(reference)
    experimental_path = _checked_path(experimental)
    _require_regular_file(reference_path)
    _require_regular_file(experimental_path)
    try:
        import h5py
    except ImportError:
        raise ValueError("h5py is required to verify the HDF5 cases") from None
    try:
        with h5py.File(reference_path) as a, h5py.File(experimental_path) as b:
            if _attrs_key(a.attrs, skip_case_setup=True) != _attrs_key(
                b.attrs, skip_case_setup=True
            ):
                raise ValueError("HDF5 metadata differs")
            if "case_setup_json" not in a.attrs or "case_setup_json" not in b.attrs:
                raise ValueError("HDF5 case_setup_json metadata missing")
            config_a = _parse_config(a.attrs["case_setup_json"])
            config_b = _parse_config(b.attrs["case_setup_json"])

            def objects(handle):
                found = {}

                def visit(name, obj):
                    found[name] = obj

                handle.visititems(visit)
                return found

            objects_a, objects_b = objects(a), objects(b)
            if set(objects_a) != set(objects_b):
                raise ValueError("HDF5 dataset lists differ")
            for name in objects_a:
                obj_a, obj_b = objects_a[name], objects_b[name]
                kind_a = "dataset" if isinstance(obj_a, h5py.Dataset) else "group"
                kind_b = "dataset" if isinstance(obj_b, h5py.Dataset) else "group"
                if kind_a != kind_b or _attrs_key(obj_a.attrs) != _attrs_key(
                    obj_b.attrs
                ):
                    raise ValueError(f"HDF5 geometry or field differs: {name}")
                if kind_a == "dataset" and (
                    obj_a.shape != obj_b.shape
                    or obj_a.dtype.str != obj_b.dtype.str
                    or _dataset_bytes(obj_a) != _dataset_bytes(obj_b)
                ):
                    raise ValueError(f"HDF5 geometry or field differs: {name}")
    except (OSError, KeyError, TypeError) as exc:
        raise ValueError(f"cannot verify HDF5 cases: {exc}") from None
    settings_a = config_a["numerics"]["raw_settings"]
    settings_b = config_b["numerics"]["raw_settings"]
    if settings_a.pop(FLAG, "false") != "false" or settings_b.pop(FLAG, None) != "true":
        raise ValueError("V34 flag not set as control/experiment")
    if config_a != config_b:
        raise ValueError("cases vary beyond V34 activation flag")


def compare(reference, experimental):
    control = _first_attempt(reference, experimental=False)
    trial = _first_attempt(experimental, experimental=True)
    for gate in (control[_GATES], trial[_GATES]):
        if gate["outer_update_ok"] != "0":
            raise ValueError("unexpected qualified/accepted outer state")
    correction = trial[_BRANCH]
    old_merit = max(
        _nonnegative(control[_TRANSPORT], "k_local_relative"),
        _nonnegative(control[_TRANSPORT], "omega_local_relative"),
    )
    new_merit = max(
        _nonnegative(trial[_TRANSPORT], "k_local_relative"),
        _nonnegative(trial[_TRANSPORT], "omega_local_relative"),
    )
    return {
        "status": "NOT_CONVERGED_FIRST_OUTER_REJECTED",
        "iteration": 10,
        "same_physical_threshold": 1e-8,
        "baseline_merit": old_merit,
        "experimental_merit": new_merit,
        "merit_difference": new_merit - old_merit,
        "selected_baseline": control[_JFNK]["selected"],
        "selected_experimental": trial[_JFNK]["selected"],
        "cells": correction["cells"],
        "corrected_blocks": int(correction["corrected"]),
        "maximum_relative_difference": _nonnegative(correction, "max_difference"),
        "maximum_unilateral_gap": _nonnegative(correction, "max_unilateral_gap"),
        "source": "first_outer_attempt_only",
    }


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
    parser.add_argument("--control-log", required=True, type=Path)
    parser.add_argument("--experiment-log", required=True, type=Path)
    parser.add_argument("--control-hdf5", required=True, type=Path)
    parser.add_argument("--experiment-hdf5", required=True, type=Path)
    parser.add_argument("--output", type=Path)
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:  # argparse already printed usage/help
        return exc.code if type(exc.code) is int else 2
    try:
        control_log = _checked_path(args.control_log)
        experiment_log = _checked_path(args.experiment_log)
        control_hdf5 = _checked_path(args.control_hdf5)
        experiment_hdf5 = _checked_path(args.experiment_hdf5)
        verify_cases(control_hdf5, experiment_hdf5)
        result = compare(_read_log(control_log), _read_log(experiment_log))
        rendered = json.dumps(result, indent=2, sort_keys=True, allow_nan=False)
        if args.output:
            output_path = _checked_path(args.output)
            for protected in (
                control_log,
                experiment_log,
                control_hdf5,
                experiment_hdf5,
                __file__,
            ):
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
            Path(output_path).parent.mkdir(parents=True, exist_ok=True)
            Path(output_path).write_text(rendered + "\n", encoding="utf-8")
        print(rendered)
    except BrokenPipeError:
        return 2
    except (TypeError, ValueError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
