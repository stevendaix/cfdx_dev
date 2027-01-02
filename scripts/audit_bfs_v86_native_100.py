"""Audit independent of a real CFDX V85 100-outer campaign.

Evidence requirements: committed native U/p/SST transaction AND per-state field
marker, case-specific HDF5 provenance, and VTU consistency when a snapshot exists.
No convergence or NASA validation is inferred from a provisional state.

Inputs fail closed: log/case/VTU inputs must be bounded regular non-symlink
files read as a single snapshot (the reported hashes cover exactly the bytes
audited), evidence records must follow the producer trial -> commit -> field
chronology with canonical numbers and no duplicate/unknown keys, the HDF5
case setup is strict JSON with exact types (nothing coerced), and the output
directory must be fresh so no previous evidence is overwritten or followed
through a symlink.  Legacy field records without the ux_min_cell/speed_max
pair remain readable, but never mixed with producer records.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import operator
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

COMMIT = "GLOBAL_PROGRESS_COMMITTED_V85 "
FIELD = "BFS_FIELD_COMMITTED_V85 "
TRIAL = "GLOBAL_PROGRESS_TRIAL_V85 "
KEYS = ("U", "U_global", "p_continuity", "k", "omega", "merit")
FIELD_KEYS = (
    "reverse_ux_cells",
    "ux_min",
    "ux_max",
    "pressure_min_pa",
    "pressure_max_pa",
    "pressure_span_pa",
)
EXPECTED_CELLS = 20540
MAX_OUTER = 100
MAX_LOG_BYTES = 128 * 1024 * 1024
MAX_CASE_BYTES = 512 * 1024 * 1024
MAX_VTU_BYTES = 512 * 1024 * 1024
MAX_LINE_CHARS = 1024 * 1024
MAX_SETUP_JSON_CHARS = 1_000_000
MAX_MESH_ITEMS = 5_000_000
MAX_DATASET_ELEMENTS = 20_000_000

_INT_RE = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_NUM_RE = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-][0-9]+)?\Z")
_TOKEN_RE = re.compile(r"([A-Za-z_][A-Za-z_0-9]*)=([^\s=]+)\Z")
_REASON_RE = re.compile(r"[a-z0-9_]+\Z")
_HASH16_RE = re.compile(r"[0-9a-f]{16}\Z")
_HASH64_RE = re.compile(r"[0-9a-f]{64}\Z")
_ACCEPTED_REASONS = {
    "provisional_baseline",
    "v8_final_residual_verified",
    "bounded_progress",
    "bounded_provisional_sst_excursion",
}
_REJECTED_REASONS = {
    "initial_continuity_guard",
    "false_final_certificate",
    "continuity_guard",
    "momentum_guard",
    "nut_closure_guard",
    "merit_window_guard",
    "k_excursion_guard",
    "omega_excursion_guard",
    "sst_exhausted_recovery_window",
    "excursion_without_momentum_progress",
    "no_physical_progress",
    "no_net_window_merit_progress",
}
_QUALIFICATION_KEYS = {
    "certified",
    "convergence_claim",
    "physics_qualified",
    "physically_qualified",
    "qualified",
}
_TRIAL_KEYS = {
    "iteration",
    "accepted",
    "baseline",
    "nonmonotone",
    "reason",
    "k_debt",
    "omega_debt",
    "qualified",
    *KEYS,
}
_COMMIT_KEYS = {
    "iteration",
    "committed",
    "k_debt",
    "omega_debt",
    "converged",
    "qualified",
    *KEYS,
}
_FIELD_KEYS = {
    "iteration",
    "cells",
    "ux_min_cell",
    "speed_max",
    "speed_max_cell",
    "converged",
    *FIELD_KEYS,
}


def _as_path(value, label):
    if isinstance(value, (str, os.PathLike)):
        return Path(value)
    raise ValueError(f"{label} must be a filesystem path")


def _open_regular(path, label, max_bytes):
    """Open a bounded regular non-symlink file; return (fd, lstat result)."""
    path = _as_path(path, label)
    try:
        info = path.lstat()
    except OSError as exc:
        raise ValueError(f"{label} is not accessible: {path}") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise ValueError(f"{label} must be a regular file, not a link: {path}")
    if info.st_size > max_bytes:
        raise ValueError(f"{label} exceeds {max_bytes} bytes: {path}")
    try:
        fd = os.open(path, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
    except OSError as exc:
        raise ValueError(f"{label} is not accessible: {path}") from exc
    opened = os.fstat(fd)
    if not stat.S_ISREG(opened.st_mode) or (opened.st_dev, opened.st_ino) != (
        info.st_dev,
        info.st_ino,
    ):
        os.close(fd)
        raise ValueError(f"{label} changed while opening: {path}")
    return fd, info


def _snapshot(path, label, max_bytes):
    """Read one bounded snapshot; return (bytes, sha256 of those bytes)."""
    fd, info = _open_regular(path, label, max_bytes)
    try:
        chunks = []
        total = 0
        while True:
            block = os.read(fd, 1024 * 1024)
            if not block:
                break
            total += len(block)
            if total > max_bytes:
                raise ValueError(f"{label} exceeds {max_bytes} bytes: {path}")
            chunks.append(block)
        after = os.fstat(fd)
        if (after.st_dev, after.st_ino, after.st_size) != (
            info.st_dev,
            info.st_ino,
            info.st_size,
        ) or total != info.st_size:
            raise ValueError(f"{label} changed while reading: {path}")
    finally:
        os.close(fd)
    data = b"".join(chunks)
    return data, hashlib.sha256(data).hexdigest()


def digest(path: Path) -> str:
    """SHA-256 of a regular non-symlink file, streamed (never read whole)."""
    fd, info = _open_regular(path, "hashed file", MAX_CASE_BYTES)
    hasher = hashlib.sha256()
    total = 0
    try:
        while True:
            block = os.read(fd, 1024 * 1024)
            if not block:
                break
            total += len(block)
            hasher.update(block)
        after = os.fstat(fd)
        if (after.st_dev, after.st_ino, after.st_size) != (
            info.st_dev,
            info.st_ino,
            info.st_size,
        ) or total != info.st_size:
            raise ValueError(f"hashed file changed while reading: {path}")
    finally:
        os.close(fd)
    return hasher.hexdigest()


def kv(line: str) -> dict[str, str]:
    """Parse key=value tokens strictly: no duplicates, no garbage tokens."""
    result = {}
    for token in line.split():
        match = _TOKEN_RE.match(token)
        if match is None or match.group(1) in result:
            raise ValueError(f"malformed or duplicate token: {token!r}")
        result[match.group(1)] = match.group(2)
    return result


def _record(line, marker, allowed, required):
    body = line[len(marker) :]
    record = {}
    for token in body.split(" "):
        match = _TOKEN_RE.match(token)
        if match is None:
            raise ValueError(f"malformed evidence token: {token!r}")
        key, value = match.groups()
        if key not in allowed:
            raise ValueError(f"unknown evidence key: {key}")
        if key in record:
            raise ValueError(f"duplicate evidence key: {key}")
        record[key] = value
    missing = [key for key in required if key not in record]
    if missing:
        raise ValueError(f"evidence record missing keys: {', '.join(missing)}")
    return record


def _canonical_int(record, key, label):
    raw = record[key]
    if not _INT_RE.match(raw) or len(raw) > 10:
        raise ValueError(f"Bad {label} {key}: {raw!r}")
    return int(raw)


def _canonical_float(record, key, label):
    raw = record[key]
    if not _NUM_RE.match(raw):
        raise ValueError(f"Bad {label} {key}: {raw!r}")
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"Bad {label} {key}: {raw!r}")
    return value


def _residuals(record):
    values = {}
    for key in KEYS:
        if key in record:
            value = _canonical_float(record, key, "native physical residual")
            if value < 0:
                raise ValueError("Bad native physical residual " + key)
            values[key] = value
    return values


def _debts(record):
    debts = {}
    for key in ("k_debt", "omega_debt"):
        if key in record:
            value = _canonical_int(record, key, "debt")
            if value > MAX_OUTER:
                raise ValueError(f"Bad debt {key}: {record[key]!r}")
            debts[key] = value
    return debts


def read_evidence(text: str, max_outer: int = 100):
    if type(text) is not str or len(text) > MAX_LOG_BYTES:
        raise ValueError("evidence text must be a bounded string")
    if type(max_outer) is not int or not 1 <= max_outer <= MAX_OUTER:
        raise ValueError(f"max_outer must be an integer in [1,{MAX_OUTER}]")
    commit = {}
    fields = {}
    trial = []
    expected = 1
    pending_trial = None
    awaiting_field = None
    field_shape = None
    for line in text.splitlines():
        if len(line) > MAX_LINE_CHARS:
            raise ValueError("evidence line exceeds the size cap")
        if line.startswith(TRIAL):
            if awaiting_field is not None:
                raise ValueError("A committed state lacks its matching field evidence")
            r = _record(line, TRIAL, _TRIAL_KEYS, ("iteration", "accepted"))
            i = _canonical_int(r, "iteration", "trial iteration")
            if i != expected or i > max_outer:
                raise ValueError("Trial iteration out of sequence/range")
            if r["accepted"] not in ("0", "1"):
                raise ValueError("Bad trial accepted flag")
            if r.get("qualified", "0") != "0":
                raise ValueError(
                    "Provisional native state falsely claims final convergence"
                )
            for flag in ("baseline", "nonmonotone"):
                if flag in r and r[flag] not in ("0", "1"):
                    raise ValueError(f"Bad trial {flag} flag")
            reason = r.get("reason")
            if reason is not None:
                if not _REASON_RE.match(reason):
                    raise ValueError("Bad trial reason")
                if reason in _ACCEPTED_REASONS and r["accepted"] != "1":
                    raise ValueError("Trial reason/accepted mismatch")
                if reason in _REJECTED_REASONS and r["accepted"] != "0":
                    raise ValueError("Trial reason/accepted mismatch")
            _residuals(r)
            _debts(r)
            if pending_trial is not None and pending_trial["accepted"] == "1":
                raise ValueError("Accepted trial superseded before its commit")
            trial.append(r)
            pending_trial = r
        elif line.startswith(COMMIT):
            r = _record(
                line,
                COMMIT,
                _COMMIT_KEYS,
                (
                    "iteration",
                    "committed",
                    "k_debt",
                    "omega_debt",
                    "converged",
                    "qualified",
                    *KEYS,
                ),
            )
            i = _canonical_int(r, "iteration", "committed iteration")
            if i in commit:
                raise ValueError("Duplicate committed iteration")
            if awaiting_field is not None:
                raise ValueError("A committed state lacks its matching field evidence")
            if not 1 <= i <= max_outer:
                raise ValueError("Duplicate/out-of-range committed iteration")
            if r["qualified"] != "0" or r["converged"] != "0":
                raise ValueError(
                    "Provisional native state falsely claims final convergence"
                )
            committed = _canonical_int(r, "committed", "commit count")
            if committed != i or committed != len(commit) + 1 or i != expected:
                raise ValueError(
                    "Commit ledger count inconsistent with native chronology"
                )
            if (
                pending_trial is None
                or pending_trial["accepted"] != "1"
                or int(pending_trial["iteration"]) != i
            ):
                raise ValueError(
                    "Native committed state lacks an accepted evaluated trial"
                )
            residuals = _residuals(r)
            debts = _debts(r)
            for key, value in _residuals(pending_trial).items():
                if not math.isclose(residuals[key], value, rel_tol=1e-4, abs_tol=1e-15):
                    raise ValueError(f"Commit {key} differs from its accepted trial")
            for key, value in _debts(pending_trial).items():
                if debts[key] != value:
                    raise ValueError(f"Commit {key} differs from its accepted trial")
            commit[i] = r
            awaiting_field = i
            pending_trial = None
            expected += 1
        elif line.startswith(FIELD):
            r = _record(
                line,
                FIELD,
                _FIELD_KEYS,
                ("iteration", "cells", "converged", *FIELD_KEYS),
            )
            i = _canonical_int(r, "iteration", "field iteration")
            if i in fields:
                raise ValueError("Duplicate native field state")
            if not 1 <= i <= max_outer:
                raise ValueError("Duplicate/out-of-range native field state")
            if awaiting_field != i:
                raise ValueError("A committed state lacks its matching field evidence")
            if r["converged"] != "0_or_pending":
                raise ValueError(
                    "Provisional native state falsely claims final convergence"
                )
            if _canonical_int(r, "cells", "field cells") != EXPECTED_CELLS:
                raise ValueError("Field not from BFS20540")
            reverse = _canonical_int(
                r, "reverse_ux_cells", "reverse-velocity-cell count"
            )
            if reverse > EXPECTED_CELLS:
                raise ValueError("Invalid negative-velocity-cell count")
            values = {
                key: _canonical_float(r, key, "field diagnostic")
                for key in FIELD_KEYS
                if key != "reverse_ux_cells"
            }
            shape = "ux_min_cell" in r or "speed_max" in r
            if shape != ("ux_min_cell" in r and "speed_max" in r):
                raise ValueError("Field ux_min_cell/speed_max must appear together")
            if "speed_max_cell" in r and not shape:
                raise ValueError("Field speed_max_cell without speed_max")
            if field_shape is None:
                field_shape = shape
            elif shape != field_shape:
                raise ValueError("Mixed producer/legacy field records in one campaign")
            if shape:
                cell = _canonical_int(r, "ux_min_cell", "worst-velocity cell")
                if not 0 <= cell < EXPECTED_CELLS:
                    raise ValueError("Invalid worst-velocity cell index")
                speed = _canonical_float(r, "speed_max", "maximum speed")
                if speed < 0:
                    raise ValueError("Invalid maximum speed")
                if "speed_max_cell" in r:
                    speed_cell = _canonical_int(
                        r, "speed_max_cell", "maximum-speed cell"
                    )
                    if not 0 <= speed_cell < EXPECTED_CELLS:
                        raise ValueError("Invalid maximum-speed cell index")
                tol = 1e-4 * max(
                    1.0, abs(values["ux_min"]), abs(values["ux_max"]), speed
                )
                if speed + tol < max(abs(values["ux_min"]), abs(values["ux_max"])):
                    raise ValueError("Field speed_max below a velocity extremum")
            tol = 1e-4 * max(1.0, abs(values["ux_min"]), abs(values["ux_max"]))
            if values["ux_min"] > values["ux_max"] + tol:
                raise ValueError("Field velocity extrema are incoherent")
            if (reverse == 0 and values["ux_min"] < -tol) or (
                reverse > 0 and values["ux_min"] > tol
            ):
                raise ValueError("Field reverse-cell count contradicts ux extrema")
            if (reverse == EXPECTED_CELLS and values["ux_max"] > tol) or (
                reverse < EXPECTED_CELLS and values["ux_max"] < -tol
            ):
                raise ValueError("Field reverse-cell count contradicts ux extrema")
            span = values["pressure_span_pa"]
            if span < 0:
                raise ValueError("Negative pressure span")
            span_tol = 1e-4 * max(
                1.0,
                abs(span),
                abs(values["pressure_max_pa"] - values["pressure_min_pa"]),
            )
            if values["pressure_min_pa"] > values["pressure_max_pa"] + span_tol or (
                abs(span - (values["pressure_max_pa"] - values["pressure_min_pa"]))
                > span_tol
            ):
                raise ValueError("Pressure field statistics inconsistent")
            fields[i] = r
            awaiting_field = None
        elif any(marker.strip() in line for marker in (COMMIT, FIELD, TRIAL)):
            raise ValueError(f"malformed V85 evidence record: {line[:120]!r}")
    if awaiting_field is not None:
        raise ValueError("A committed state lacks its matching field evidence")
    if set(commit) != set(fields):
        raise ValueError("A committed state lacks its matching field evidence")
    return commit, fields, trial


def _h5py():
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required for CFDX HDF5 cases") from exc
    return h5py


def _strict_json(text):
    if type(text) is not str or len(text) > MAX_SETUP_JSON_CHARS:
        raise ValueError("case_setup_json must be a bounded JSON string")

    def no_duplicates(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate case_setup_json key: {key}")
            result[key] = value
        return result

    def finite_float(token):
        value = float(token)
        if not math.isfinite(value):
            raise ValueError("nonfinite case_setup_json number")
        return value

    def bounded_int(token):
        if len(token.lstrip("-")) > 30:
            raise ValueError("case_setup_json integer out of bounds")
        return int(token)

    def reject_constant(token):
        raise ValueError(f"nonfinite case_setup_json constant: {token}")

    try:
        return json.loads(
            text,
            object_pairs_hook=no_duplicates,
            parse_float=finite_float,
            parse_int=bounded_int,
            parse_constant=reject_constant,
        )
    except ValueError:
        raise
    except Exception as exc:
        raise ValueError("case_setup_json is not valid JSON") from exc


def _reject_qualification_claims(value, depth=0):
    if depth > 100:
        raise ValueError("case_setup_json is nested too deeply")
    if isinstance(value, dict):
        for key, item in value.items():
            if key in _QUALIFICATION_KEYS and item not in (False, 0, "false", None):
                raise ValueError(
                    f"case_setup_json carries a qualification claim: {key}"
                )
            _reject_qualification_claims(item, depth + 1)
    elif isinstance(value, list):
        for item in value:
            _reject_qualification_claims(item, depth + 1)


def _real(value, label):
    if type(value) not in (int, float):
        raise ValueError(f"{label} must be a JSON number")
    try:
        result = float(value)
    except OverflowError as exc:
        raise ValueError(f"{label} must be finite") from exc
    if not math.isfinite(result):
        raise ValueError(f"{label} must be finite")
    return result


def _attr_text(attrs, name, required=False, max_chars=4096):
    if name not in attrs:
        if required:
            raise ValueError(f"case is missing HDF5 attribute {name}")
        return ""
    if attrs.get_id(name).shape != ():
        raise ValueError(f"HDF5 attribute {name} must be a scalar string")
    value = attrs[name]
    if isinstance(value, bytes):
        # C++ producer writes fixed-size C_S1, h5py writes variable-length;
        # both are the same string attribute in different HDF5 encodings.
        try:
            value = value.decode("ascii")
        except UnicodeDecodeError as exc:
            raise ValueError(f"HDF5 attribute {name} must be an ASCII string") from exc
    if (
        type(value) is not str
        or len(value) > max_chars
        or any(ord(ch) < 32 or ord(ch) == 127 for ch in value)
    ):
        raise ValueError(f"HDF5 attribute {name} must be a bounded string")
    return value


def _parse_case(data: bytes):
    h5py = _h5py()
    try:
        handle = h5py.File(io.BytesIO(data), "r")
    except Exception as exc:
        raise ValueError("case is not a readable HDF5 file") from exc
    with handle as h:
        attrs = h.attrs
        if "n_cells" not in attrs:
            raise ValueError("Not BFS20540")
        n_cells = attrs["n_cells"]
        if isinstance(n_cells, bool) or getattr(n_cells, "shape", ()) not in ((), None):
            raise ValueError("n_cells must be a scalar integer")
        try:
            n_cells_value = operator.index(n_cells)
        except TypeError as exc:
            raise ValueError("n_cells must be an integer") from exc
        if n_cells_value != EXPECTED_CELLS:
            raise ValueError("Not BFS20540")
        setup = _strict_json(
            _attr_text(
                attrs, "case_setup_json", required=True, max_chars=MAX_SETUP_JSON_CHARS
            )
        )
        if type(setup) is not dict:
            raise ValueError("case_setup_json must be a JSON object")
        _reject_qualification_claims(setup)
        if setup.get("transient") is not False:
            raise ValueError("V85 supports steady cases only (transient false)")
        numerics = setup.get("numerics")
        if type(numerics) is not dict:
            raise ValueError("case_setup_json carries no numerics object")
        if type(numerics.get("max_iterations")) is not int or (
            numerics["max_iterations"] != MAX_OUTER
        ):
            raise ValueError("Case not configured for 100 outer iterations")
        raw = numerics.get("raw_settings")
        if (
            not isinstance(raw, dict)
            or len(raw) > 10_000
            or any(
                type(key) is not str
                or type(value) is not str
                or len(key) > 256
                or len(value) > 256
                for key, value in raw.items()
            )
        ):
            raise ValueError("numerics.raw_settings must map strings to strings")
        if (
            raw.get("v85_bounded_nonmonotone_outer_progress") != "enabled"
            or raw.get("sst_outer_provisional") != "enabled"
        ):
            raise ValueError("Not a V85 provisional outer case")
        provenance = _attr_text(attrs, "source_case_path")
        mesh_hash = _attr_text(attrs, "mesh_hash")
        if mesh_hash and not _HASH16_RE.match(mesh_hash):
            raise ValueError("mesh_hash must be a 16-digit lowercase hex string")
        patch_hash = _attr_text(attrs, "boundary_patch_hash")
        if patch_hash and not _HASH64_RE.match(patch_hash):
            raise ValueError("boundary_patch_hash must be a SHA-256 hex string")
        # An HDF5 source_format='openfoam' alone is NOT native geometry proof.
        native_claim = provenance.startswith("OpenFOAM polyMesh, ")
        if native_claim and not patch_hash:
            raise ValueError(
                "Native geometry claimed but boundary ownership hash missing"
            )
        materials = setup.get("materials")
        if (
            not isinstance(materials, list)
            or len(materials) != 1
            or not isinstance(materials[0], dict)
        ):
            raise ValueError("case_setup_json must contain exactly one material")
        rho = _real(materials[0].get("density"), "material density")
        conditions = setup.get("boundary_conditions")
        if (
            not isinstance(conditions, list)
            or not 1 <= len(conditions) <= 1000
            or any(not isinstance(item, dict) for item in conditions)
        ):
            raise ValueError(
                "case_setup_json boundary_conditions must be a list of objects"
            )
        inlet = [x for x in conditions if x.get("type") == "inlet"]
        if len(inlet) != 1:
            raise ValueError(
                "Unique inlet boundary condition required for normalisation"
            )
        vec = inlet[0].get("velocity_vector")
        if not isinstance(vec, list) or len(vec) != 3:
            raise ValueError("Invalid inlet velocity vector")
        components = [_real(x, "inlet velocity component") for x in vec]
        uref = math.sqrt(sum(x * x for x in components))
        ref_velocity = _real(setup.get("ref_velocity"), "ref_velocity")
        q_reference = 0.5 * rho * uref * uref
        if not (rho > 0 and uref > 0 and ref_velocity > 0):
            raise ValueError("Invalid dynamic-pressure reference")
        if not math.isfinite(q_reference) or q_reference <= 0:
            raise ValueError("Invalid dynamic-pressure reference")
        return {
            "mesh_provenance": "NATIVE_OPENFOAM_REQUIRES_SEPARATE_REIMPORT_GATE"
            if native_claim
            else "RECONSTRUCTED_SIX_BLOCK_GEOMETRY_ONLY",
            "source_case_path": provenance,
            "mesh_hash": mesh_hash,
            "rho_kg_m3": rho,
            "u_inlet_bc_m_s": uref,
            "case_setup_ref_velocity_m_s": ref_velocity,
            "q_reference_pa": q_reference,
            "physical_reference_qualified": False,
        }


def read_case(case: Path):
    data, _sha = _snapshot(case, "case", MAX_CASE_BYTES)
    return _parse_case(data)


def _verify_vtu_bytes(data, name, sha, field):
    try:
        import vtk
        from vtk.util.numpy_support import vtk_to_numpy
    except ImportError as exc:
        raise RuntimeError("VTK required for independent VTU proof") from exc
    if type(field) is not dict:
        raise ValueError("VTU field evidence must be a record")
    expected = {}
    for key in ("ux_min", "ux_max", "pressure_min_pa", "pressure_max_pa"):
        raw = field.get(key)
        if type(raw) is not str or not _NUM_RE.match(raw):
            raise ValueError(f"Bad field diagnostic {key}")
        expected[key] = float(raw)
    reverse_raw = field.get("reverse_ux_cells")
    if type(reverse_raw) is not str or not _INT_RE.match(reverse_raw):
        raise ValueError("Invalid negative-velocity-cell count")
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(suffix=".vtu", delete=False) as handle:
            handle.write(data)
            tmp = handle.name
        reader = vtk.vtkXMLUnstructuredGridReader()
        reader.SetFileName(tmp)
        reader.Update()
        grid = reader.GetOutput()
    except Exception as exc:
        raise ValueError(f"VTU snapshot is not readable: {name}") from exc
    finally:
        if tmp is not None:
            os.unlink(tmp)
    if grid is None or grid.GetNumberOfCells() != EXPECTED_CELLS:
        raise ValueError("VTU has wrong cell count")
    if grid.GetNumberOfPoints() > MAX_MESH_ITEMS:
        raise ValueError("VTU has too many points")
    for array_name, lo, hi in [
        ("u_x", "ux_min", "ux_max"),
        ("p", "pressure_min_pa", "pressure_max_pa"),
    ]:
        array = grid.GetCellData().GetArray(array_name)
        if array is None:
            raise ValueError("Missing physical cell array " + array_name)
        if (
            array.GetNumberOfTuples() != EXPECTED_CELLS
            or array.GetNumberOfComponents() != 1
        ):
            raise ValueError(f"VTU cell array {array_name} has wrong shape")
        vals = vtk_to_numpy(array)
        if vals.dtype.kind not in "fiu" or vals.shape != (EXPECTED_CELLS,):
            raise ValueError(f"VTU cell array {array_name} has wrong shape")
        import numpy as np

        if not np.isfinite(vals).all():
            raise ValueError("Nonfinite VTU cell field " + array_name)
        for key, value in ((lo, float(vals.min())), (hi, float(vals.max()))):
            if not math.isclose(value, expected[key], rel_tol=2e-7, abs_tol=1e-5):
                raise ValueError(
                    f"VTU/committed field mismatch {array_name}/{key}: "
                    f"{value} != {field[key]}"
                )
        if array_name == "u_x" and int(np.count_nonzero(vals < 0)) != int(reverse_raw):
            raise ValueError("VTU reverse cell count mismatches native field marker")
    return {"file": name, "sha256": sha, "verified_cells": EXPECTED_CELLS}


def verify_vtu(path: Path, field: dict):
    path = _as_path(path, "VTU snapshot")
    data, sha = _snapshot(path, "VTU snapshot", MAX_VTU_BYTES)
    return _verify_vtu_bytes(data, path.name, sha, field)


def _centres(case_data: bytes, rows):
    """ux_min cell centres from the same case snapshot, fully validated."""
    h5py = _h5py()
    try:
        import numpy as np
    except ImportError as exc:
        raise RuntimeError("numpy is required for cell centres") from exc
    try:
        handle = h5py.File(io.BytesIO(case_data), "r")
    except Exception as exc:
        raise ValueError("case is not a readable HDF5 file") from exc
    with handle as h:
        arrays = {}
        for name in (
            "points",
            "cell_offsets",
            "cell_faces",
            "face_offsets",
            "face_vertices",
        ):
            if name not in h or not isinstance(h[name], h5py.Dataset):
                raise ValueError(f"case is missing dataset {name}")
            dataset = h[name]
            if dataset.dtype.kind not in "fiu" or dataset.size > MAX_DATASET_ELEMENTS:
                raise ValueError(f"case dataset {name} has wrong type/size")
            arrays[name] = dataset[...]
    points = arrays["points"]
    if (
        points.ndim != 2
        or points.shape[1] != 3
        or not 1 <= points.shape[0] <= MAX_MESH_ITEMS
        or not np.isfinite(points).all()
    ):
        raise ValueError("case points dataset is invalid")
    offsets = {}
    for name, expected_len, target in (
        ("cell_offsets", EXPECTED_CELLS + 1, "cell_faces"),
        ("face_offsets", None, "face_vertices"),
    ):
        values = arrays[name]
        if values.ndim != 1 or values.dtype.kind not in "iu":
            raise ValueError(f"case dataset {name} is invalid")
        if expected_len is not None and len(values) != expected_len:
            raise ValueError(f"case dataset {name} has wrong length")
        if len(values) < 1 or int(values[0]) != 0:
            raise ValueError(f"case dataset {name} must start at 0")
        if len(values) > 1 and int(np.diff(values.astype(np.int64)).min()) < 0:
            raise ValueError(f"case dataset {name} is not monotonic")
        if int(values[-1]) != len(arrays[target]):
            raise ValueError(f"case dataset {name} disagrees with {target}")
        offsets[name] = values.astype(np.int64)
    for name, bound in (
        ("cell_faces", len(offsets["face_offsets"]) - 1),
        ("face_vertices", points.shape[0]),
    ):
        values = arrays[name]
        if values.ndim != 1 or values.dtype.kind not in "iu":
            raise ValueError(f"case dataset {name} is invalid")
        if len(values) and (int(values.min()) < 0 or int(values.max()) >= bound):
            raise ValueError(f"case dataset {name} index out of range")
        arrays[name] = values.astype(np.int64)
    for row in rows:
        ci = row["ux_min_cell"]
        faces = arrays["cell_faces"][
            offsets["cell_offsets"][ci] : offsets["cell_offsets"][ci + 1]
        ]
        if len(faces) == 0:
            raise ValueError("ux_min cell has no faces")
        vertex_ids = np.concatenate(
            [
                arrays["face_vertices"][
                    offsets["face_offsets"][j] : offsets["face_offsets"][j + 1]
                ]
                for j in faces
            ]
        )
        if len(vertex_ids) == 0:
            raise ValueError("ux_min cell has no vertices")
        centre = np.mean(points[np.unique(vertex_ids)], axis=0)
        row["ux_min_x_over_H"] = float(centre[0] / 0.0127)
        row["ux_min_y_over_H"] = float(centre[1] / 0.0127)
        if not (
            math.isfinite(row["ux_min_x_over_H"])
            and math.isfinite(row["ux_min_y_over_H"])
        ):
            raise ValueError("ux_min cell centre is not finite")


def _prepare_output_dir(out):
    out = _as_path(out, "output directory")
    if out.is_symlink():
        raise ValueError(f"output directory must not be a symlink: {out}")
    if out.exists():
        if not out.is_dir() or any(out.iterdir()):
            raise ValueError(f"output directory must be absent or empty: {out}")
    else:
        try:
            out.mkdir(parents=True)
        except OSError as exc:
            raise ValueError(f"cannot create output directory: {out}") from exc
    return out


def _plots(rows):
    """Render plots in memory so failures leave no partial outputs."""
    if not rows:
        return {}
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise RuntimeError("matplotlib is required for audit plots") from exc
    rendered = {}
    xx = [r["iteration"] for r in rows]
    for plotname, keys, title, yscale in [
        (
            "01_global_residues.png",
            ("U", "U_global", "k", "omega"),
            "CFDX natif / provisoire : residus U, k, omega",
            "log",
        ),
        (
            "02_qualite_physique.png",
            ("p_span_over_q", "reverse_ux_cells"),
            "Pression normalisee et cellules en contre-courant",
            "linear",
        ),
    ]:
        fig, ax = plt.subplots(figsize=(9, 5))
        try:
            for key in keys:
                ax.plot(xx, [r[key] for r in rows], marker="o", label=key)
            if yscale == "log":
                ax.set_yscale("log")
            ax.set_xlabel("Iteration exterieure reellement acceptee")
            ax.set_title(title + " — NON CONVERGE")
            ax.grid(alpha=0.3)
            ax.legend()
            fig.tight_layout()
            buffer = io.BytesIO()
            fig.savefig(buffer, format="png", dpi=155)
            rendered[plotname] = buffer.getvalue()
        finally:
            plt.close(fig)
    return rendered


def audit(log: Path, case: Path, out: Path, states: Path | None = None):
    log = _as_path(log, "native log")
    case = _as_path(case, "case")
    case_data, case_sha = _snapshot(case, "case", MAX_CASE_BYTES)
    case_info = _parse_case(case_data)
    log_data, log_sha = _snapshot(log, "native log", MAX_LOG_BYTES)
    commit, field, trials = read_evidence(log_data.decode("utf-8", errors="replace"))
    rows = []
    q = case_info["q_reference_pa"]
    for i, r in commit.items():
        f = field[i]
        row = {
            "iteration": i,
            **{k: float(r[k]) for k in KEYS},
            **{k: float(f[k]) for k in FIELD_KEYS},
            "k_debt": int(r["k_debt"]),
            "omega_debt": int(r["omega_debt"]),
            "p_span_over_q": float(f["pressure_span_pa"]) / q,
            "u_x_min_over_u_inlet": float(f["ux_min"]) / case_info["u_inlet_bc_m_s"],
            "has_reverse_flow": int(f["reverse_ux_cells"]) > 0,
            "provisional": True,
        }
        if "ux_min_cell" in f:
            row["ux_min_cell"] = int(f["ux_min_cell"])
            row["speed_max_over_u_inlet"] = (
                float(f["speed_max"]) / case_info["u_inlet_bc_m_s"]
            )
        for key, value in row.items():
            if isinstance(value, float) and not math.isfinite(value):
                raise ValueError(f"derived metric {key} is not finite")
        rows.append(row)
    if rows and all("ux_min_cell" in row for row in rows):
        _centres(case_data, rows)
    snapshots = []
    if states is not None:
        states = _as_path(states, "states directory")
        if states.is_symlink() or not states.is_dir():
            raise ValueError(
                f"states must be an existing non-symlink directory: {states}"
            )
        entries = sorted(
            (
                entry
                for entry in states.iterdir()
                if entry.name.startswith("result_") and entry.name.endswith(".vtu")
            ),
            key=lambda entry: entry.name,
        )
        if not entries:
            raise ValueError(f"states directory holds no VTU snapshot: {states}")
        seen = set()
        for path in entries:
            match = re.fullmatch(r"result_(0|[1-9][0-9]*)\.vtu", path.name)
            if match is None:
                raise ValueError(f"Unexpected VTU filename: {path.name}")
            i = int(match.group(1))
            if i in seen:
                raise ValueError(f"Duplicate VTU snapshot: {path.name}")
            seen.add(i)
            if i not in commit or not (i <= 10 or i % 10 == 0 or i == 100):
                raise ValueError("VTU cannot be linked to a permitted committed state")
            data, sha = _snapshot(path, "VTU snapshot", MAX_VTU_BYTES)
            snapshots.append(_verify_vtu_bytes(data, path.name, sha, field[i]))
    plots = _plots(rows)
    result = {
        "schema": "CFDX-V86-NATIVE-EVIDENCE/1",
        "case": str(case),
        "case_sha256": case_sha,
        "stderr": str(log),
        "stderr_sha256": log_sha,
        "max_outer_requested": 100,
        "committed_states": len(rows),
        "last_committed": rows[-1]["iteration"] if rows else 0,
        "target_100_reached": len(rows) >= 100,
        "physically_qualified": False,
        "trials": len(trials),
        "rejected_trials": sum(t.get("accepted") == "0" for t in trials),
        "snapshots_independently_verified": snapshots,
        "case_metadata": case_info,
        "last_physical_metrics": rows[-1] if rows else None,
        "physics_warnings": (
            (
                [
                    "Pressure span > 10 inlet dynamic pressures; check gauge, walls and momentum/pressure coupling"
                ]
                if rows and rows[-1]["p_span_over_q"] > 10
                else []
            )
            + (
                [
                    "Reverse speed larger than inlet speed: NOT certified physical recirculation"
                ]
                if rows and rows[-1]["u_x_min_over_u_inlet"] < -1
                else []
            )
        ),
        "uncertainty": "Pressure span/kinetic pressure is a diagnostic only. No final CFDX Cf/Cp/U/uv validation. Geometry has no native blockMesh identity unless separately verified.",
    }
    evidence_json = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False)
    csv_buffer = io.StringIO(newline="")
    cols = list(rows[0]) if rows else ["iteration"]
    writer = csv.DictWriter(csv_buffer, fieldnames=cols)
    writer.writeheader()
    writer.writerows(rows)
    out = _prepare_output_dir(out)
    with (out / "native_progress_v86.csv").open("x", newline="") as fd:
        fd.write(csv_buffer.getvalue())
    for plotname, payload in plots.items():
        with (out / plotname).open("xb") as fd:
            fd.write(payload)
    with (out / "evidence_v86.json").open("x", encoding="utf-8") as fd:
        fd.write(evidence_json)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--native-log", type=Path, required=True)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--states", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        result = audit(args.native_log, args.case, args.output, args.states)
    except (ValueError, OSError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False))
    return 0 if result["target_100_reached"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
