"""Execute real CFDX TH benchmark cases, never synthetic solver profiles.

The supplied campaign JSON must point at actual .cfdx.h5 cases. Unsupported
physics (LES/DNS, periodic channel, transient statistics) is *blocked
before execution*. Experimental SST + energy/Boussinesq may run only with
fully declared real HDF5 cases, independent energy audits, and strict proofs. This launcher does not grant physical validity;
users must separately provide independent, pinned reference profiles and run
qualify_thermohydraulic_benchmarks.py.

Fail-closed evidence contract (aligned with the TH qualifier): campaign and
solver-owned JSON are bounded regular-file snapshots parsed strictly
(duplicate keys and nonfinite constants rejected), numeric gates accept
exact JSON numbers only (never bool/str coercions), stale solver artifacts
from a previous run are cleared before execution so only fresh outputs can
promote a run, and the report/run directories must never overwrite the
campaign, the solver binary, or a case file.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import stat
import subprocess
import sys
import unicodedata
from numbers import Integral
from pathlib import Path
from typing import Any

import h5py

try:
    from scripts.qualify_thermohydraulic_benchmarks import (
        MAX_ENERGY_IMBALANCE,
        MAX_MASS_IMBALANCE,
        MAX_TRUE_RESIDUAL,
        SCENARIOS,
    )
except ImportError:
    from qualify_thermohydraulic_benchmarks import (
        MAX_ENERGY_IMBALANCE,
        MAX_MASS_IMBALANCE,
        MAX_TRUE_RESIDUAL,
        SCENARIOS,
    )

# Bounded evidence surface, aligned with qualify_thermohydraulic_benchmarks.
MAX_JSON_BYTES = 1 << 20
MAX_HASHED_FILE_BYTES = 1 << 30
MAX_RUNS_PER_SCENARIO = 32
MAX_HISTORY_ENTRIES = 100_000
MAX_TEXT_CHARS = 4096
MAX_TIMEOUT_SECONDS = 7 * 24 * 3600
MAX_ITERATIONS = 10_000_000
_NUMBER_RE = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
_MESH_ID_RE = re.compile(r"[a-zA-Z0-9_-]{1,128}")


class CampaignError(ValueError):
    pass


def require(condition: bool, message: str) -> None:
    if not condition:
        raise CampaignError(message)


def _is_clean_text(value: Any, max_chars: int = MAX_TEXT_CHARS) -> bool:
    return (
        type(value) is str
        and bool(value)
        and len(value) <= max_chars
        and value == value.strip()
        and not any(
            unicodedata.category(char) in ("Cc", "Cf", "Cs", "Zl", "Zp")
            for char in value
        )
    )


def _sanitize(message: str) -> str:
    cleaned = "".join(
        char
        for char in message
        if unicodedata.category(char) not in ("Cc", "Cf", "Cs", "Zl", "Zp")
    )[:1024]
    return cleaned or "malformed campaign or evidence"


def _number(value: Any, name: str, *, nonnegative: bool = False) -> float:
    """Exact JSON number only: bool/str coercions never pass a gate."""
    require(type(value) in (int, float), f"{name}: expected numeric value")
    try:
        result = float(value)
    except OverflowError as exc:
        raise CampaignError(f"{name}: numeric value out of range") from exc
    require(math.isfinite(result), f"{name}: nonfinite value")
    if nonnegative:
        require(result >= 0.0, f"{name}: negative value")
    return result


def positive_number(value: Any, name: str) -> float:
    result = _number(value, name)
    require(result > 0, f"{name}: must be positive and finite")
    return result


def _exact_int(value: Any, name: str, minimum: int, maximum: int) -> int:
    require(
        type(value) is int and minimum <= value <= maximum,
        f"{name}: expected integer in [{minimum}, {maximum}]",
    )
    return value


def _property_number(value: Any, name: str) -> float:
    """extra_properties values are strings in the typed case schema.

    Accept an exact JSON number or a strict decimal string (the form the
    schema and the TH-07 fixtures emit); reject bool and free-form text.
    """
    if type(value) is str:
        require(
            _NUMBER_RE.fullmatch(value) is not None,
            f"{name}: expected strict decimal value",
        )
        value = float(value)
    return _number(value, name)


def _open_regular(path: Path, label: str) -> int:
    try:
        descriptor = os.open(path, os.O_RDONLY | os.O_NONBLOCK)
    except OSError as exc:
        raise CampaignError(f"{label}: missing or unreadable file") from exc
    try:
        info = os.fstat(descriptor)
    except OSError as exc:
        os.close(descriptor)
        raise CampaignError(f"{label}: unreadable file") from exc
    if not stat.S_ISREG(info.st_mode):
        os.close(descriptor)
        raise CampaignError(f"{label}: not a regular file")
    return descriptor


def _signature(info: os.stat_result) -> tuple[int, int, int, int]:
    return (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns)


def _snapshot(path: Path, label: str, max_bytes: int) -> bytes:
    descriptor = _open_regular(path, label)
    try:
        before = os.fstat(descriptor)
        require(before.st_size <= max_bytes, f"{label}: file exceeds size bound")
        chunks: list[bytes] = []
        total = 0
        while True:
            chunk = os.read(descriptor, 1 << 20)
            if not chunk:
                break
            total += len(chunk)
            require(total <= max_bytes, f"{label}: file exceeds size bound")
            chunks.append(chunk)
        after = os.fstat(descriptor)
        require(
            _signature(before) == _signature(after) and total == before.st_size,
            f"{label}: file changed while being read",
        )
        return b"".join(chunks)
    finally:
        os.close(descriptor)


def sha256_file(path: Path) -> str:
    """Hash a bounded regular file; FIFOs/devices never block the launcher."""
    descriptor = _open_regular(path, str(path))
    try:
        before = os.fstat(descriptor)
        require(
            before.st_size <= MAX_HASHED_FILE_BYTES,
            f"{path}: file exceeds size bound",
        )
        digest = hashlib.sha256()
        total = 0
        while True:
            chunk = os.read(descriptor, 1 << 20)
            if not chunk:
                break
            total += len(chunk)
            require(total <= MAX_HASHED_FILE_BYTES, f"{path}: file exceeds size bound")
            digest.update(chunk)
        after = os.fstat(descriptor)
        require(
            _signature(before) == _signature(after) and total == before.st_size,
            f"{path}: file changed while being hashed",
        )
        return digest.hexdigest()
    finally:
        os.close(descriptor)


def _strict_json(payload: bytes, label: str) -> Any:
    def no_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        result: dict[str, Any] = {}
        for key, value in pairs:
            if key in result:
                raise CampaignError(f"{label}: duplicate JSON key")
            result[key] = value
        return result

    def no_constants(value: str) -> Any:
        raise CampaignError(f"{label}: nonfinite JSON constant {value}")

    try:
        text = payload.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise CampaignError(f"{label}: invalid UTF-8") from exc
    try:
        data = json.loads(
            text, object_pairs_hook=no_duplicates, parse_constant=no_constants
        )
    except CampaignError:
        raise
    except (json.JSONDecodeError, ValueError, RecursionError) as exc:
        raise CampaignError(f"{label}: malformed JSON") from exc
    stack: list[tuple[Any, int]] = [(data, 0)]
    nodes = 0
    while stack:
        node, depth = stack.pop()
        nodes += 1
        require(nodes <= 100_000 and depth <= 32, f"{label}: JSON structure too large")
        if isinstance(node, dict):
            stack.extend((value, depth + 1) for value in node.values())
        elif isinstance(node, list):
            stack.extend((value, depth + 1) for value in node)
    return data


def _read_json_object(path: Path, label: str) -> dict[str, Any]:
    data = _strict_json(_snapshot(path, label, MAX_JSON_BYTES), label)
    require(isinstance(data, dict), f"{label}: expected a JSON object")
    return data


def _canonical_relative(value: Any, name: str) -> str:
    require(
        _is_clean_text(value) and "\\" not in value,
        f"{name}: path missing or not clean bounded text",
    )
    parts = value.split("/")
    require(
        not value.startswith("/")
        and all(part not in ("", ".", "..") for part in parts),
        f"{name}: path escapes campaign directory or is not canonical relative",
    )
    return value


def resolve_relative(root: Path, value: str, name: str) -> Path:
    relative = _canonical_relative(value, name)
    root_resolved = root.resolve()
    file = (root_resolved / relative).resolve()
    require(
        file.is_relative_to(root_resolved) and file != root_resolved,
        f"{name}: escapes campaign directory",
    )
    return file


def _load_case_setup(path: Path) -> dict[str, Any]:
    """Read format/n_cells/case_setup_json from a regular HDF5 file only."""
    descriptor = _open_regular(path, str(path))
    try:
        with os.fdopen(descriptor, "rb") as stream:
            descriptor = -1
            with h5py.File(stream, "r") as h5:
                require(
                    h5.attrs.get("format") == "CFDX-HDF5-mesh-v1",
                    f"{path}: unsupported native HDF5 format",
                )
                n_cells = h5.attrs["n_cells"]
                # Native writers store counts as decimal text attributes
                # (case_write_attr_str / str(...)); accept that strict form
                # or an exact integer, never a float truncation.
                if type(n_cells) is str and re.fullmatch(
                    r"(?:0|[1-9][0-9]{0,18})", n_cells
                ):
                    n_cells = int(n_cells)
                require(
                    isinstance(n_cells, Integral) and not isinstance(n_cells, bool),
                    f"{path}: n_cells must be an exact integer",
                )
                raw = h5.attrs["case_setup_json"]
        if isinstance(raw, bytes):
            payload = raw
        elif type(raw) is str:
            payload = raw.encode("utf-8")
        else:
            raise CampaignError(f"{path}: case_setup_json must be text")
        require(
            len(payload) <= MAX_JSON_BYTES,
            f"{path}: case_setup_json exceeds size bound",
        )
        setup = _strict_json(payload, f"{path} case_setup_json")
        require(isinstance(setup, dict), f"{path}: case_setup_json must be an object")
        return {"n_cells": int(n_cells), "setup": setup}
    except CampaignError:
        raise
    except (OSError, KeyError, TypeError, ValueError) as exc:
        raise CampaignError(f"{path}: invalid production case HDF5: {exc}") from exc
    finally:
        if descriptor >= 0:
            os.close(descriptor)


def _gravity_is_nonzero(value: Any) -> bool:
    # The typed schema stores gravity_vector as "gx gy gz" text; a list of
    # exact numbers is also accepted. Zero/absent gravity cannot drive a
    # buoyant scenario.
    if type(value) is str:
        parts = value.split()
        if len(parts) != 3 or any(_NUMBER_RE.fullmatch(part) is None for part in parts):
            return False
        components = [float(part) for part in parts]
    elif isinstance(value, list) and len(value) == 3:
        try:
            components = [_number(item, "gravity_vector") for item in value]
        except CampaignError:
            return False
    else:
        return False
    return all(math.isfinite(item) for item in components) and any(
        item != 0.0 for item in components
    )


def validate_native_case_physics(
    path: Path, case_id: str, scenario: str, model: str, expected_cells: int
) -> None:
    """Reject a mislabeled or physically different case before expensive CFD.

    This is a *case-contract* gate, not a certification of the supplied
    geometry, y+, turbulent inlet profiles, Reynolds number, or Grashof
    number. Those require independent physical campaign evidence.
    """
    _exact_int(expected_cells, "expected_cells", 1, 1 << 62)
    loaded = _load_case_setup(path)
    require(
        loaded["n_cells"] == expected_cells,
        f"{path}: mesh cells disagree with declared campaign",
    )
    setup = loaded["setup"]
    labels = setup.get("source_metadata")
    require(
        isinstance(labels, dict)
        and labels.get("benchmark_case") == case_id
        and labels.get("benchmark_scenario") == scenario,
        f"{path}: explicit benchmark_case/scenario provenance is missing or different",
    )
    require(
        setup.get("radiation_model") in ("none", "", None),
        f"{path}: production SST radiation coupling is unsupported",
    )
    if model == "RANS_SST":
        require(
            setup.get("turbulence_model") in ("sst", "k_omega_sst"),
            f"{path}: RANS_SST requires an explicit SST input case",
        )
    if case_id == "TH-03":
        require(
            setup.get("energy_model") in ("isothermal", "none"),
            f"{path}: TH-03 must have isothermal energy model",
        )
    if case_id == "TH-07":
        required_model = "conjugate" if scenario == "Gr_0" else "buoyant"
        require(
            setup.get("energy_model") == required_model,
            f"{path}: {scenario} requires energy_model {required_model!r}",
        )
        materials = setup.get("materials")
        require(
            isinstance(materials, list)
            and len(materials) == 1
            and isinstance(materials[0], dict),
            f"{path}: SST thermal case requires one declared fluid material",
        )
        props = materials[0].get("extra_properties", {})
        require(
            isinstance(props, dict),
            f"{path}: extra_properties must be an object",
        )
        prt = _property_number(
            props.get("turbulent_prandtl"), f"{path}: turbulent_prandtl"
        )
        require(prt > 0, f"{path}: declare finite positive turbulent_prandtl")
        if required_model == "buoyant":
            beta = _property_number(
                props.get("thermal_expansion_coefficient"),
                f"{path}: thermal_expansion_coefficient",
            )
            require(
                beta != 0.0 and _gravity_is_nonzero(setup.get("gravity_vector")),
                f"{path}: buoyant scenario requires nonzero beta and gravity",
            )


_CAMPAIGN_KEYS = {"schema_version", "cases"}
_CASE_KEYS = {"id", "model", "scenarios"}
_SCENARIO_KEYS = {"id", "runs"}
_RUN_KEYS = {"mesh_id", "case_file", "cells", "characteristic_h", "max_iterations"}


def preflight(
    campaign: dict[str, Any], root: Path, case_filter: set[str] | None
) -> dict[str, Any]:
    require(isinstance(campaign, dict), "campaign must be a JSON object")
    require(set(campaign) == _CAMPAIGN_KEYS, "campaign keys must match the contract")
    _exact_int(campaign.get("schema_version"), "campaign schema_version", 1, 1)
    cases = campaign.get("cases")
    require(
        isinstance(cases, list) and 1 <= len(cases) <= len(SCENARIOS),
        "campaign cases must be nonempty and bounded",
    )
    ids: list[str] = []
    for item in cases:
        require(
            isinstance(item, dict) and _is_clean_text(item.get("id"), 16),
            "malformed benchmark case ID",
        )
        ids.append(item["id"])
    require(len(set(ids)) == len(ids), "duplicate benchmark case ID")
    require(set(ids).issubset(SCENARIOS), "unknown TH benchmark case ID")
    if case_filter is not None:
        require(
            isinstance(case_filter, (set, frozenset, list, tuple))
            and bool(case_filter)
            and all(_is_clean_text(item, 16) for item in case_filter)
            and set(case_filter).issubset(SCENARIOS),
            "case filter must name known TH benchmark cases",
        )
        case_filter = set(case_filter)
    selected = [
        item for item in cases if case_filter is None or item["id"] in case_filter
    ]
    require(selected, "no selected TH benchmark case in campaign")
    report: dict[str, Any] = {
        "schema_version": 1,
        "phase": "capability-and-input-preflight",
        "never_a_physical_validation": True,
        "cases": [],
    }
    seen_case_files: dict[Path, str] = {}
    seen_case_inodes: dict[tuple[int, int], str] = {}
    for case in selected:
        case_id = case["id"]
        require(set(case) == _CASE_KEYS, f"{case_id}: case keys must match contract")
        model = case.get("model")
        require(
            model in ("RANS_SST", "RSM", "LES", "DNS"),
            f"{case_id}: model must be declared explicitly",
        )
        scenarios = case.get("scenarios")
        require(
            isinstance(scenarios, list) and len(scenarios) == len(SCENARIOS[case_id]),
            f"{case_id}: missing or duplicate benchmark scenarios",
        )
        scenario_ids: list[str] = []
        for scenario in scenarios:
            require(
                isinstance(scenario, dict)
                and set(scenario) == _SCENARIO_KEYS
                and _is_clean_text(scenario.get("id"), 64),
                f"{case_id}: malformed benchmark scenario",
            )
            scenario_ids.append(scenario["id"])
        require(
            set(scenario_ids) == set(SCENARIOS[case_id]),
            f"{case_id}: missing or duplicate benchmark scenarios",
        )
        blockers: list[str] = []
        # These are verified against the production executable's current
        # supported paths. They cannot be bypassed by toggling a JSON flag.
        if case_id == "TH-01":
            blockers.append(
                "periodic 3D, mass-flux-controlled channel DNS/LES is absent"
            )
        if case_id == "TH-08":
            blockers.append("transient SST/LES energy and sampling/spectra are absent")
        if model in ("LES", "DNS", "RSM"):
            blockers.append(
                f"{model} transport is not available in the production driver"
            )
        warnings = []
        if model == "RANS_SST":
            warnings.append(
                "SST and SST-energy/Boussinesq are experimental, not physically qualified"
            )
        ready_inputs = True
        for scenario in scenarios:
            sid = scenario["id"]
            runs = scenario.get("runs")
            require(
                isinstance(runs, list) and len(runs) >= 3,
                f"{case_id}/{sid}: three mesh levels are mandatory",
            )
            require(
                len(runs) <= MAX_RUNS_PER_SCENARIO,
                f"{case_id}/{sid}: too many mesh levels",
            )
            ids_seen: set[str] = set()
            last_cells, last_h = 0, math.inf
            for i, run in enumerate(runs):
                label = f"{case_id}/{sid}/mesh[{i}]"
                require(
                    isinstance(run, dict) and set(run) == _RUN_KEYS,
                    f"{label}: run keys must match the contract",
                )
                mid = run.get("mesh_id")
                require(
                    type(mid) is str and _MESH_ID_RE.fullmatch(mid) is not None,
                    f"{label}: mesh_id must be filesystem-safe and bounded",
                )
                require(mid not in ids_seen, f"{label}: duplicate mesh_id")
                ids_seen.add(mid)
                cells = _exact_int(run.get("cells"), f"{label}.cells", 100, 1 << 62)
                h = positive_number(
                    run.get("characteristic_h"), f"{label}.characteristic_h"
                )
                require(
                    cells > last_cells and h < last_h,
                    f"{label}: mesh refinement ordering invalid",
                )
                last_cells, last_h = cells, h
                _exact_int(
                    run.get("max_iterations"),
                    f"{label}.max_iterations",
                    1,
                    MAX_ITERATIONS,
                )
                case_file = resolve_relative(
                    root, run.get("case_file"), f"{label}.case_file"
                )
                require(
                    case_file.name.endswith(".cfdx.h5"),
                    f"{label}: production benchmarks require a .cfdx.h5 case",
                )
                require(
                    case_file not in seen_case_files,
                    f"{label}: case_file already used by "
                    f"{seen_case_files.get(case_file)} (aliasing)",
                )
                seen_case_files[case_file] = label
                try:
                    info = case_file.stat()
                except OSError:
                    ready_inputs = False
                    blockers.append(f"missing real .cfdx.h5 input {case_file}")
                    continue
                if not stat.S_ISREG(info.st_mode):
                    ready_inputs = False
                    blockers.append(f"case input is not a regular file {case_file}")
                    continue
                inode = (info.st_dev, info.st_ino)
                require(
                    inode not in seen_case_inodes,
                    f"{label}: case_file is a hardlink alias of "
                    f"{seen_case_inodes.get(inode)}",
                )
                seen_case_inodes[inode] = label
                if model == "RANS_SST" and case_id in ("TH-03", "TH-07"):
                    try:
                        validate_native_case_physics(
                            case_file, case_id, sid, model, cells
                        )
                    except CampaignError as exc:
                        ready_inputs = False
                        blockers.append(str(exc))
        # TH-07 can now run experimental SST + energy + Boussinesq. TH-01
        # and TH-08 remain hard-blocked for the missing physical-time solver.
        runnable = (
            ready_inputs
            and not blockers
            and case_id in ("TH-03", "TH-07")
            and model == "RANS_SST"
        )
        report["cases"].append(
            {
                "id": case_id,
                "model": model,
                "inputs_present": ready_inputs,
                "executable_experimental": runnable,
                "physical_qualification": "NOT_QUALIFIED",
                "warnings": warnings,
                "blockers": list(dict.fromkeys(blockers)),
            }
        )
    report["status"] = (
        "EXPERIMENTAL_RUN_INPUTS_READY"
        if any(c["executable_experimental"] for c in report["cases"])
        else "BLOCKED"
    )
    return report


_EVIDENCE_FILES = (
    "execution.json",
    "convergence.json",
    "energy_convergence.json",
    "energy_summary.json",
    "wall_resolution.json",
    "run_evidence.json",
    "solver.log",
    "benchmark_observables/mass_conservation.json",
    "benchmark_observables/cell_fields.csv",
    "benchmark_observables/face_fluxes.csv",
)


def _ensure_run_dir(out: Path, case_id: str, sid: str, mid: str) -> Path:
    """Create out/<case>/<scenario>/<mesh> without following planted links."""
    require(
        not out.is_symlink(),
        "output directory must not be a symlink",
    )
    try:
        out.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise CampaignError(f"cannot create output directory: {exc}") from exc
    require(out.is_dir(), "output path is not a directory")
    current = out
    for part in (case_id, sid, mid):
        current = current / part
        if os.path.lexists(current):
            require(
                not current.is_symlink() and current.is_dir(),
                f"run directory component is not a plain directory: {current}",
            )
        else:
            try:
                current.mkdir()
            except OSError as exc:
                raise CampaignError(
                    f"cannot create run directory {current}: {exc}"
                ) from exc
    return current


def _clear_stale_evidence(run_dir: Path) -> None:
    """Remove previous solver-owned artifacts so stale proof cannot promote.

    Only the fixed evidence names inside this run directory are unlinked
    (a symlink itself is removed, never followed); a directory planted at
    an evidence path is refused instead of being emptied.
    """
    observables = run_dir / "benchmark_observables"
    if os.path.lexists(observables):
        require(
            not observables.is_symlink() and observables.is_dir(),
            "benchmark_observables is not a plain directory",
        )
    for name in _EVIDENCE_FILES:
        path = run_dir / name
        if not os.path.lexists(path):
            continue
        require(
            path.is_symlink() or not path.is_dir(),
            f"stale evidence path is a directory: {path}",
        )
        try:
            path.unlink()
        except OSError as exc:
            raise CampaignError(f"cannot clear stale evidence {path}: {exc}") from exc


def _write_new_text(path: Path, text: str) -> None:
    descriptor = os.open(
        path, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NONBLOCK, 0o644
    )
    with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
        stream.write(text)


def _failed_result(case_id: Any, sid: Any, mid: Any, error: str) -> dict[str, Any]:
    return {
        "case_id": case_id if type(case_id) is str else "",
        "scenario_id": sid if type(sid) is str else "",
        "mesh_id": mid if type(mid) is str else "",
        "case_file_sha256": "",
        "solver_binary_sha256": "",
        "solver_log_sha256": "",
        "exit_code": -1,
        "solver_executed": False,
        "physical_qualification": "NOT_QUALIFIED",
        "status": "INCOMPLETE_OR_FAIL",
        "error": _sanitize(error),
    }


def run_one(
    solver: Path,
    campaign_root: Path,
    out: Path,
    case_id: str,
    scenario: dict[str, Any],
    run: dict[str, Any],
    timeout: int,
) -> dict[str, Any]:
    sid = scenario.get("id") if isinstance(scenario, dict) else None
    mid = run.get("mesh_id") if isinstance(run, dict) else None
    try:
        require(case_id in SCENARIOS, "unknown TH benchmark case ID")
        require(
            isinstance(scenario, dict)
            and sid in SCENARIOS[case_id]
            and set(scenario) <= _SCENARIO_KEYS,
            "malformed benchmark scenario",
        )
        require(
            isinstance(run, dict)
            and {"mesh_id", "case_file", "cells", "max_iterations"}.issubset(run)
            and set(run) <= _RUN_KEYS,
            "run keys must match the contract",
        )
        require(
            type(mid) is str and _MESH_ID_RE.fullmatch(mid) is not None,
            "mesh_id must be filesystem-safe and bounded",
        )
        cells = _exact_int(run.get("cells"), "cells", 1, 1 << 62)
        max_iterations = _exact_int(
            run.get("max_iterations"), "max_iterations", 1, MAX_ITERATIONS
        )
        _exact_int(timeout, "timeout", 1, MAX_TIMEOUT_SECONDS)
        require(
            isinstance(solver, Path) and solver.is_file(),
            "--solver must point to an existing cfdx_production_solver binary",
        )
        solver_resolved = solver.resolve()
        case_file = resolve_relative(campaign_root, run.get("case_file"), "case_file")
        require(
            case_file.name.endswith(".cfdx.h5"),
            "production benchmarks require a .cfdx.h5 case",
        )
        require(case_file.is_file(), f"missing real .cfdx.h5 input {case_file}")
        run_dir = _ensure_run_dir(Path(out), case_id, sid, mid)
        run_resolved = run_dir.resolve()
        for protected, label in (
            (case_file, "case file"),
            (solver_resolved, "solver binary"),
        ):
            require(
                not protected.is_relative_to(run_resolved),
                f"run directory must not contain the {label}",
            )
        _clear_stale_evidence(run_dir)
        case_sha256 = sha256_file(case_file)
        solver_sha256 = sha256_file(solver_resolved)
    except CampaignError as exc:
        return _failed_result(case_id, sid, mid, str(exc))

    args = [
        str(solver_resolved),
        "--mesh",
        str(case_file),
        "--output-dir",
        str(run_dir),
        "--iterations",
        str(max_iterations),
        "--experimental-sst",
        "--benchmark-export",
    ]
    # Deliberately no arbitrary user-controlled argv or shell invocation.
    log = run_dir / "solver.log"
    solver_executed = False
    try:
        descriptor = os.open(
            log, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NONBLOCK, 0o644
        )
        with os.fdopen(descriptor, "wb") as stream:
            solver_executed = True
            proc = subprocess.run(
                args,
                stdout=stream,
                stderr=subprocess.STDOUT,
                timeout=timeout,
                check=False,
            )
        exit_code = proc.returncode
        error = "" if exit_code == 0 else f"CFDX process exited with code {exit_code}"
    except subprocess.TimeoutExpired:
        exit_code, error = -1, f"CFDX run exceeded the {timeout}s budget"
    except OSError as exc:
        exit_code, error = -1, f"cannot execute solver: {exc}"
        solver_executed = False

    execution_file = run_dir / "execution.json"
    convergence_file = run_dir / "convergence.json"
    flux_file = run_dir / "benchmark_observables" / "mass_conservation.json"
    actual: dict[str, Any] = {}
    if exit_code == 0:
        try:
            execution = _read_json_object(execution_file, "execution.json")
            convergence = _read_json_object(convergence_file, "convergence.json")
            conservation = _read_json_object(
                flux_file, "benchmark_observables/mass_conservation.json"
            )
            require(
                execution.get("format") == "CFDX-EXECUTION"
                and type(execution.get("process_exit_code")) is int
                and execution["process_exit_code"] == 0
                and execution.get("converged") is True,
                "execution.json contradicts process exit",
            )
            iterations = _exact_int(
                execution.get("iterations"), "execution.iterations", 1, MAX_ITERATIONS
            )
            history = convergence.get("history")
            require(
                convergence.get("format") == "CFDX-CONVERGENCE"
                and convergence.get("converged") is True
                and isinstance(history, list)
                and 1 <= len(history) <= MAX_HISTORY_ENTRIES
                and all(isinstance(entry, dict) for entry in history),
                "convergence.json is incomplete",
            )
            require(
                conservation.get("format") == "CFDX-THERMOHYDRAULIC-CONSERVATION"
                and conservation.get("physical_qualification") == "NOT_QUALIFIED",
                "mass_conservation.json missing",
            )
            last = history[-1]
            residual = max(
                _number(
                    last.get("momentum_equation_residual_rhs_relative"),
                    "momentum_equation_residual_rhs_relative",
                    nonnegative=True,
                ),
                _number(
                    last.get("continuity_normalized"),
                    "continuity_normalized",
                    nonnegative=True,
                ),
            )
            mass = _number(
                conservation.get("global_mass_imbalance_relative"),
                "global_mass_imbalance_relative",
                nonnegative=True,
            )
            local_mass = _number(
                conservation.get("maximum_cell_mass_imbalance_relative"),
                "maximum_cell_mass_imbalance_relative",
                nonnegative=True,
            )
            require(
                residual <= MAX_TRUE_RESIDUAL
                and mass <= MAX_MASS_IMBALANCE
                and local_mass <= MAX_MASS_IMBALANCE,
                "native residual, global or local mass balance exceeds fixed gate",
            )
            require(
                type(conservation.get("cells")) is int
                and conservation["cells"] == cells,
                "native CFDX cell count disagrees with declared input mesh",
            )
            energy_metrics: dict[str, Any] = {}
            energy_files: list[Path] = []
            if case_id == "TH-07":
                energy_convergence = run_dir / "energy_convergence.json"
                energy_summary = run_dir / "energy_summary.json"
                energy = _read_json_object(
                    energy_convergence, "energy_convergence.json"
                )
                summary = _read_json_object(energy_summary, "energy_summary.json")
                require(
                    energy.get("converged") is True
                    and energy.get("linear_solver_converged") is True
                    and energy.get("global_energy_balance_passed") is True
                    and energy.get("local_energy_balance_passed") is True
                    and energy.get("temperature_admissibility_passed") is True,
                    "native energy stage not converged at all independent gates",
                )
                global_energy = _number(
                    energy.get("global_balance_normalized"),
                    "global_balance_normalized",
                    nonnegative=True,
                )
                local_energy = _number(
                    energy.get("max_cell_residual_normalized"),
                    "max_cell_residual_normalized",
                    nonnegative=True,
                )
                require(
                    global_energy <= MAX_ENERGY_IMBALANCE
                    and local_energy <= MAX_ENERGY_IMBALANCE,
                    "energy audit exceeds fixed global/local gate",
                )
                tmin = _number(summary.get("min_temperature"), "min_temperature")
                tmax = _number(summary.get("max_temperature"), "max_temperature")
                require(
                    0 < tmin <= tmax,
                    "physically invalid energy temperature extrema",
                )
                energy_metrics = {
                    "energy_imbalance_relative": global_energy,
                    "max_cell_energy_imbalance_relative": local_energy,
                    "temperature_min_K": tmin,
                    "temperature_max_K": tmax,
                }
                energy_files = [energy_convergence, energy_summary]
            wall_files: list[Path] = []
            wall_metrics: dict[str, Any] = {}
            if case_id == "TH-03":
                try:
                    from scripts.audit_th03_wall_resolution import (
                        audit as audit_sst_wall,
                    )
                except ImportError:
                    from audit_th03_wall_resolution import audit as audit_sst_wall
                setup = _load_case_setup(case_file)["setup"]
                materials = setup.get("materials")
                require(
                    isinstance(materials, list)
                    and len(materials) == 1
                    and isinstance(materials[0], dict),
                    "TH-03: one fluid material with rho and mu is mandatory",
                )
                rho = positive_number(materials[0].get("density"), "TH-03 density")
                mu = positive_number(
                    materials[0].get("dynamic_viscosity"),
                    "TH-03 molecular dynamic viscosity",
                )
                boundary_conditions = setup.get("boundary_conditions")
                require(
                    isinstance(boundary_conditions, list)
                    and len(boundary_conditions) <= 4096
                    and all(isinstance(bc, dict) for bc in boundary_conditions),
                    "TH-03: boundary_conditions must be a bounded list of objects",
                )
                wall_patches = tuple(
                    bc.get("patch_name")
                    for bc in boundary_conditions
                    if bc.get("type") == "wall"
                    and bc.get("value_type") == "wall_no_slip"
                )
                require(
                    bool(wall_patches)
                    and all(_is_clean_text(name, 256) for name in wall_patches)
                    and len(set(wall_patches)) == len(wall_patches),
                    "TH-03: no explicitly declared distinct no-slip walls",
                )
                face_fluxes = run_dir / "benchmark_observables" / "face_fluxes.csv"
                cell_fields = run_dir / "benchmark_observables" / "cell_fields.csv"
                # Regular-file check first: the wall audit opens these paths
                # directly and must never block on a planted FIFO.
                for csv_path in (face_fluxes, cell_fields):
                    descriptor = _open_regular(csv_path, str(csv_path))
                    try:
                        require(
                            os.fstat(descriptor).st_size <= MAX_HASHED_FILE_BYTES,
                            f"{csv_path}: file exceeds size bound",
                        )
                    finally:
                        os.close(descriptor)
                wall_report = audit_sst_wall(
                    face_fluxes,
                    cell_fields,
                    wall_patches=wall_patches,
                    density=rho,
                    viscosity=mu / rho,
                )
                require(
                    isinstance(wall_report, dict)
                    and type(wall_report.get("status")) is str,
                    "TH-03: wall-resolution audit returned no status",
                )
                max_y_plus = _number(
                    wall_report.get("max_y_plus_estimate"),
                    "wall max_y_plus_estimate",
                    nonnegative=True,
                )
                wall_report.update(
                    {
                        "density_kg_m3": rho,
                        "molecular_kinematic_viscosity_m2_s": mu / rho,
                        "audited_wall_patches": list(wall_patches),
                    }
                )
                wall_file = run_dir / "wall_resolution.json"
                _write_new_text(
                    wall_file,
                    json.dumps(wall_report, indent=2, allow_nan=False) + "\n",
                )
                wall_files.append(wall_file)
                wall_metrics = {
                    "wall_resolution_status": wall_report["status"],
                    "max_wall_y_plus_estimate": max_y_plus,
                }
                require(
                    wall_report["status"] == "PREFLIGHT_PASS",
                    "TH-03: native resolved-wall SST y+ preflight failed: "
                    f"max y+={max_y_plus:.4g}",
                )
            require(
                sha256_file(case_file) == case_sha256
                and sha256_file(solver_resolved) == solver_sha256,
                "solver modified the case file or its own binary during the run",
            )
            actual = {
                "iterations": iterations,
                "true_residual_max": residual,
                "mass_imbalance_relative": mass,
                "maximum_cell_mass_imbalance_relative": local_mass,
                **energy_metrics,
                **wall_metrics,
                "files_sha256": {
                    str(path.relative_to(run_dir)): sha256_file(path)
                    for path in (
                        execution_file,
                        convergence_file,
                        flux_file,
                        run_dir / "benchmark_observables" / "cell_fields.csv",
                        run_dir / "benchmark_observables" / "face_fluxes.csv",
                        *energy_files,
                        *wall_files,
                    )
                },
            }
        except (
            OSError,
            KeyError,
            ValueError,
            TypeError,
            AttributeError,
            OverflowError,
            RecursionError,
        ) as exc:
            actual = {}
            error = f"invalid solver-owned evidence: {_sanitize(str(exc))}"
    try:
        log_sha256 = sha256_file(log)
    except CampaignError as exc:
        log_sha256 = ""
        if not error:
            actual = {}
            error = f"invalid solver log: {_sanitize(str(exc))}"
    result: dict[str, Any] = {
        "case_id": case_id,
        "scenario_id": sid,
        "mesh_id": mid,
        "case_file_sha256": case_sha256,
        "solver_binary_sha256": solver_sha256,
        "solver_log_sha256": log_sha256,
        "exit_code": exit_code,
        "solver_executed": solver_executed,
        "physical_qualification": "NOT_QUALIFIED",
        "status": "EXECUTED_UNQUALIFIED" if not error else "INCOMPLETE_OR_FAIL",
        "error": _sanitize(error) if error else "",
        **actual,
    }
    evidence_path = run_dir / "run_evidence.json"
    if os.path.lexists(evidence_path):
        # Cleared before execution: anything here was planted by the solver.
        result["status"] = "INCOMPLETE_OR_FAIL"
        result["error"] = _sanitize(
            (result["error"] + "; " if result["error"] else "")
            + "solver created run_evidence.json itself"
        )
        for key in list(result):
            if key in actual:
                del result[key]
        if not evidence_path.is_dir() or evidence_path.is_symlink():
            evidence_path.unlink()
    _write_new_text(evidence_path, json.dumps(result, indent=2, allow_nan=False) + "\n")
    return result


def _same_file(left: Path, right: Path) -> bool:
    if left.resolve() == right.resolve():
        return True
    try:
        return left.exists() and right.exists() and os.path.samefile(left, right)
    except OSError:
        return False


def _write_report(report_path: Path, report: dict[str, Any]) -> None:
    """Replace campaign-report.json without following a planted symlink."""
    text = json.dumps(report, indent=2, allow_nan=False) + "\n"
    temporary = report_path.with_name(f".campaign-report.json.tmp-{os.getpid()}")
    if os.path.lexists(temporary):
        require(
            temporary.is_symlink() or not temporary.is_dir(),
            "report temporary path is a directory",
        )
        temporary.unlink()
    _write_new_text(temporary, text)
    try:
        os.replace(temporary, report_path)
    except OSError:
        temporary.unlink(missing_ok=True)
        raise


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", required=True, type=Path)
    parser.add_argument("--case", action="append", choices=tuple(SCENARIOS))
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--solver", type=Path)
    parser.add_argument(
        "--output", type=Path, default=Path("build/thermohydraulic/native-runs")
    )
    parser.add_argument("--timeout", type=int, default=7200)
    args = parser.parse_args(argv)

    result_dir = args.output
    report_path = result_dir / "campaign-report.json"
    # The report must never destroy the campaign it judged, the solver, or
    # this script; validate before creating or writing anything.
    protected = [args.campaign, Path(__file__)]
    if args.solver is not None:
        protected.append(args.solver)
    output_error = ""
    if result_dir.is_symlink():
        output_error = "--output must not be a symlink"
    elif os.path.lexists(result_dir) and not result_dir.is_dir():
        output_error = "--output must be a directory"
    elif any(_same_file(report_path, path) for path in protected):
        output_error = "--output must not overwrite the campaign, solver, or script"
    elif os.path.lexists(report_path) and (
        report_path.is_symlink() or not report_path.is_file()
    ):
        output_error = "campaign-report.json must be a regular file"
    if output_error:
        report = {
            "status": "INCOMPLETE_OR_FAIL",
            "error": output_error,
            "physical_qualification": "NOT_QUALIFIED",
        }
        print(json.dumps(report, indent=2), file=sys.stderr)
        return 2
    try:
        result_dir.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        report = {
            "status": "INCOMPLETE_OR_FAIL",
            "error": _sanitize(f"cannot create --output directory: {exc}"),
            "physical_qualification": "NOT_QUALIFIED",
        }
        print(json.dumps(report, indent=2), file=sys.stderr)
        return 2
    report_path = result_dir.resolve() / "campaign-report.json"
    try:
        _exact_int(args.timeout, "timeout", 1, MAX_TIMEOUT_SECONDS)
        campaign = _read_json_object(args.campaign, "campaign")
        root = args.campaign.resolve().parent
        selected_ids = list(dict.fromkeys(args.case)) if args.case else None
        pre = preflight(campaign, root, set(selected_ids) if selected_ids else None)
        report: dict[str, Any] = {
            "preflight": pre,
            "runs": [],
            "never_a_physical_validation": True,
            "status": "BLOCKED",
        }
        if not args.check_only:
            require(
                args.solver is not None and args.solver.is_file(),
                "--solver must point to an existing cfdx_production_solver binary",
            )
            selected = [
                c
                for c in campaign["cases"]
                if not selected_ids or c["id"] in selected_ids
            ]
            expected_runs = 0
            for item in selected:
                eligibility = next(v for v in pre["cases"] if v["id"] == item["id"])
                if not eligibility["executable_experimental"]:
                    continue
                for scenario in item["scenarios"]:
                    for run in scenario["runs"]:
                        expected_runs += 1
                        report["runs"].append(
                            run_one(
                                args.solver,
                                root,
                                result_dir.resolve(),
                                item["id"],
                                scenario,
                                run,
                                args.timeout,
                            )
                        )
            # Every selected case must have run: a blocked selected case
            # makes the campaign incomplete even if another case executed.
            all_selected_runnable = all(
                c["executable_experimental"] for c in pre["cases"]
            )
            report["status"] = (
                "EXECUTED_UNQUALIFIED"
                if all_selected_runnable
                and report["runs"]
                and len(report["runs"]) == expected_runs
                and all(r["status"] == "EXECUTED_UNQUALIFIED" for r in report["runs"])
                else "INCOMPLETE_OR_FAIL"
            )
        else:
            report["status"] = pre["status"]
        _write_report(report_path, report)
        print(json.dumps(report, indent=2, allow_nan=False))
        # Check-only is allowed to exit zero after reporting blockers; the
        # physical execution path never exits zero for incomplete scenarios.
        return (
            0
            if args.check_only
            else (0 if report["status"] == "EXECUTED_UNQUALIFIED" else 2)
        )
    except (
        CampaignError,
        OSError,
        ValueError,
        TypeError,
        AttributeError,
        OverflowError,
        RecursionError,
    ) as exc:
        report = {
            "status": "INCOMPLETE_OR_FAIL",
            "error": _sanitize(str(exc)),
            "physical_qualification": "NOT_QUALIFIED",
        }
        try:
            _write_report(report_path, report)
        except (CampaignError, OSError):
            pass
        print(json.dumps(report, indent=2), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
