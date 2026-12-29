"""Fail-closed, independently referenced *evidence* qualification for CFDX.

Registry PASS is historical metadata, not a verified result on this source.
One evidence JSON per registry ID is required, plus hashed raw solver artifacts.
This validates numerical *certificates*, not the correctness of the solver itself:
independent PDE/MMS and control-volume oracles are still required.

Use --require-all in a release qualification gate. With no evidence directory it
emits 25 explicit NOT_QUALIFIED records, never promotes registry status to PASS.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import itertools
import json
import math
import os
import re
import stat
import tempfile
import unicodedata
from pathlib import Path
from typing import Any

SCHEMA = "cfdx-physical-evidence/v1"
MAX_RESIDUAL = 1.0e-6  # upper bound, NOT a replacement for the case tolerance
# Mandatory independent observables for every registered qualification. A case
# with just one conveniently accurate scalar can no longer hide errors in the
# other claimed physics. References must supply values, units and uncertainties
# for ALL these obligations, not invented targets taken from solver output.
REQUIRED_QOI = {
    "LAM-COUETTE": ("u_mean", "velocity_profile_l2", "wall_shear"),
    "LAM-POISEUILLE": ("volume_flow", "velocity_profile_l2", "pressure_gradient"),
    "INC-GHIA": ("u_centerline_rms", "v_centerline_rms", "vortex_position_error"),
    "VER-MMS": ("field_l2", "field_linf", "face_flux_error"),
    "FORCE-VMFL036": ("Cd", "Cd_pressure", "Cd_viscous"),
    "EXT-NACA0012": ("Cd", "Cl", "Cm", "Cp_profile_l2", "Cf_profile_l2"),
    "INT-CHANNEL": ("bulk_velocity", "friction_factor", "pressure_gradient"),
    "SEP-BFS": ("reattachment_length", "velocity_profile_l2"),
    "TUR-FLATPLATE": ("Cf_profile_l2", "Uplus_profile_l2"),
    "TUR-CHANNEL": ("velocity_profile_l2", "reynolds_stress_l2"),
    "SEP-BFS-DRIVER": ("reattachment_length", "wall_shear_l2"),
    "TH-MIXED-CONVECTION": ("Nu_mean", "temperature_l2", "pressure_drop"),
    "TH-TJUNCTION": ("mixing_temperature_l2", "pressure_drop", "energy_balance"),
    "TUR-NACA0012": ("Cd", "Cl", "Cm", "Cp_profile_l2", "Cf_profile_l2"),
    "TH-CONV": ("Nu_mean", "temperature_l2"),
    "CHT-INTERFACE": ("interface_heat_flux", "interface_temperature_jump"),
    "RAD-P1": ("heat_flux", "incident_radiation"),
    "RAD-DOM": ("heat_flux", "angular_error"),
    "RAD-S2S": ("heat_flux", "view_factor_reciprocity_error"),
    "N9-S8-NACA0012": ("Cd", "Cl", "Cm", "Cp_profile_l2", "Cf_profile_l2"),
    "T1-SOLID-COND": ("heat_flux", "temperature_l2"),
    "T2-FLUID-ENERGY": ("energy_flux", "temperature_l2"),
    "INC-TRANSPOSE-STRESS-MMS": ("momentum_error_l2", "shear_traction_error_l2"),
    "SCALAR-TRANSPORT-NONORTH-AFFINE": ("scalar_error_l2", "flux_error_l2"),
    "WALL-DISTANCE-GEOMETRY": ("distance_l2", "distance_linf", "near_wall_linf"),
}
# Explicit physics obligations: no substring heuristics silently skip a balance
# on a case whose registry domain happens to use a different French/English label.
FLOW_CASES = {
    "LAM-COUETTE",
    "LAM-POISEUILLE",
    "INC-GHIA",
    "FORCE-VMFL036",
    "EXT-NACA0012",
    "INT-CHANNEL",
    "SEP-BFS",
    "TUR-FLATPLATE",
    "TUR-CHANNEL",
    "SEP-BFS-DRIVER",
    "TH-MIXED-CONVECTION",
    "TH-TJUNCTION",
    "TUR-NACA0012",
    "TH-CONV",
    "N9-S8-NACA0012",
    "T2-FLUID-ENERGY",
    "INC-TRANSPOSE-STRESS-MMS",
}
ENERGY_CASES = {
    "TH-MIXED-CONVECTION",
    "TH-TJUNCTION",
    "TH-CONV",
    "CHT-INTERFACE",
    "T1-SOLID-COND",
    "T2-FLUID-ENERGY",
    "RAD-P1",
    "RAD-DOM",
    "RAD-S2S",
}
RADIATION_CASES = {"RAD-P1", "RAD-DOM", "RAD-S2S"}
ALL_CHECKS = (
    "reference_artifact",
    "provenance",
    "raw_evidence",
    "case_contract",
    "solver",
    "residuals",
    "qoi_stability",
    "conservation",
    "force_decomposition",
    "reference",
    "mesh_series",
    "spatial_order",
)
FORCE_RE = ("FORCE-", "EXT-NACA", "TUR-NACA", "N9-S8-NACA")
# Bounds for parsed evidence. Hashed-only artifacts (binary, mesh, archive,
# log) stay uncapped: hashing them is the function of this gate. Everything
# parsed into memory is capped well above the protocol structures.
MAX_JSON_BYTES = 4 * 1024 * 1024
MAX_ORACLE_BYTES = 1024 * 1024
MAX_HISTORY_BYTES = 64 * 1024 * 1024
MAX_HISTORY_ROWS = 2_000_000
MAX_MESHES = 64
MAX_COLLECTION = 1024
MAX_TEXT = 4096
_DECIMAL_RE = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?\Z")
_ITERATION_RE = re.compile(r"[0-9]{1,18}\Z")


def number(
    value: Any, name: str, *, positive: bool = False, nonnegative: bool = False
) -> float:
    if isinstance(value, bool) or not isinstance(value, (float, int)):
        raise TypeError(f"{name}: numeric value required")
    try:
        result = float(value)
    except OverflowError:
        raise ValueError(f"{name}: numeric value out of range") from None
    if not math.isfinite(result):
        raise ValueError(f"{name}: nonfinite value")
    if positive and result <= 0 or nonnegative and result < 0:
        raise ValueError(f"{name}: invalid sign")
    return result


def clean_text(
    value: Any, context: str, *, max_length: int = MAX_TEXT, prose: bool = False
) -> str:
    """Bounded display text: no control/format/bidi or invisible padding."""
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{context}: nonempty text required")
    if len(value) > max_length:
        raise ValueError(f"{context}: text longer than {max_length} characters")
    if not prose and value != value.strip():
        raise ValueError(f"{context}: padded text")
    if any(
        unicodedata.category(char) in ("Cc", "Cf", "Cs", "Zl", "Zp") for char in value
    ):
        raise ValueError(f"{context}: control or formatting character in text")
    return value


def _strict_json(data: bytes, context: str) -> Any:
    """Parse JSON rejecting duplicate keys and nonstandard constants."""

    def unique_object(pairs: list) -> dict:
        result = {}
        for key, item in pairs:
            if key in result:
                raise ValueError(f"{context}: duplicate JSON key {key!r}")
            result[key] = item
        return result

    def reject_constant(name: str) -> Any:
        raise ValueError(f"{context}: nonstandard JSON constant {name}")

    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as error:
        raise ValueError(f"{context}: not valid UTF-8") from error
    try:
        return json.loads(
            text, object_pairs_hook=unique_object, parse_constant=reject_constant
        )
    except RecursionError:
        raise ValueError(f"{context}: JSON nesting too deep") from None


def _validate_structure(value: Any, context: str) -> None:
    """Bound parsed-structure depth, node count, collection and string size."""
    stack = [(value, 0)]
    nodes = 0
    while stack:
        item, depth = stack.pop()
        nodes += 1
        if nodes > 100_000 or depth > 64:
            raise ValueError(f"{context}: structure too large or too deep")
        if isinstance(item, dict):
            if len(item) > 10_000:
                raise ValueError(f"{context}: object too large")
            for key, child in item.items():
                clean_text(key, f"{context} key")
                stack.append((child, depth + 1))
        elif isinstance(item, list):
            if len(item) > 10_000:
                raise ValueError(f"{context}: array too large")
            stack.extend((child, depth + 1) for child in item)
        elif isinstance(item, str) and len(item) > 65_536:
            raise ValueError(f"{context}: string too large")


def _exact_equal(left: Any, right: Any) -> bool:
    """Equality where bool never equals a number (True == 1 in Python)."""
    if isinstance(left, bool) or isinstance(right, bool):
        return type(left) is type(right) and left == right
    if isinstance(left, dict) and isinstance(right, dict):
        return left.keys() == right.keys() and all(
            _exact_equal(left[key], right[key]) for key in left
        )
    if isinstance(left, list) and isinstance(right, list):
        return len(left) == len(right) and all(
            _exact_equal(a, b) for a, b in zip(left, right, strict=True)
        )
    return left == right


def _read_bounded(path: Path, cap: int, context: str) -> bytes:
    with path.open("rb") as stream:
        info = os.fstat(stream.fileno())
        if not stat.S_ISREG(info.st_mode):
            raise ValueError(f"{context}: not a regular file")
        data = stream.read(cap + 1)
    if len(data) > cap:
        raise ValueError(f"{context}: file larger than {cap} bytes")
    return data


def _csv_number(text: Any, name: str, *, nonnegative: bool = False) -> float:
    if not isinstance(text, str) or not _DECIMAL_RE.fullmatch(text):
        raise ValueError(f"{name}: invalid decimal value {text!r}")
    return number(float(text), name, nonnegative=nonnegative)


def _history_rows(data: bytes, context: str) -> tuple[list[str], list[dict]]:
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as error:
        raise ValueError(f"{context}: history is not valid UTF-8") from error
    reader = csv.DictReader(io.StringIO(text, newline=""))
    try:
        fieldnames = reader.fieldnames
        if (
            not fieldnames
            or len(fieldnames) > MAX_COLLECTION
            or len(set(fieldnames)) != len(fieldnames)
        ):
            raise ValueError(f"{context}: invalid history columns")
        for column in fieldnames:
            clean_text(column, f"{context} history column")
        rows = []
        for row in reader:
            if len(rows) >= MAX_HISTORY_ROWS:
                raise ValueError(f"{context}: history has too many rows")
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{context}: truncated CSV row")
            rows.append(row)
    except csv.Error as error:
        raise ValueError(f"{context}: malformed history CSV: {error}") from error
    return fieldnames, rows


def _resolve_artifact(base: Path, artifact: Any, context: str) -> tuple[str, str, Path]:
    if not isinstance(artifact, dict) or set(artifact) != {"path", "sha256"}:
        raise ValueError(f"{context}: path+sha256 required")
    rel = clean_text(artifact["path"], f"{context} path", prose=True)
    checksum = artifact["sha256"]
    if Path(rel).is_absolute():
        raise ValueError(f"{context}: invalid relative artifact path")
    if (
        not isinstance(checksum, str)
        or len(checksum) != 64
        or any(c not in "0123456789abcdef" for c in checksum)
    ):
        raise ValueError(f"{context}: invalid sha256")
    root = base.resolve()
    candidate = (root / rel).resolve()
    if not candidate.is_relative_to(root) or not candidate.is_file():
        raise ValueError(f"{context}: missing/outside evidence directory")
    return rel, checksum, candidate


def _register_artifact(
    seen: set | None, candidate: Path, checksum: str, context: str
) -> None:
    """Each declared artifact is a distinct file with distinct bytes.

    The protocol requires distinct binary/configuration/log/oracle/reference
    and distinct mesh/history/oracle artifacts; one file (or one byte copy)
    cannot serve two obligations.
    """
    if seen is None:
        return
    for marker in (("path", str(candidate)), ("sha256", checksum)):
        if marker in seen:
            raise ValueError(f"{context}: artifact reused for another obligation")
        seen.add(marker)


def verify_artifact(
    base: Path, artifact: Any, context: str, seen: set | None = None
) -> dict:
    rel, checksum, candidate = _resolve_artifact(base, artifact, context)
    result = hashlib.sha256()
    size = 0
    with candidate.open("rb") as stream:
        info = os.fstat(stream.fileno())
        if not stat.S_ISREG(info.st_mode) or info.st_size == 0:
            raise ValueError(f"{context}: empty or non-regular artifact")
        signature = (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns)
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(chunk)
            size += len(chunk)
        after = os.fstat(stream.fileno())
    if (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns) != signature:
        raise ValueError(f"{context}: artifact changed while hashing")
    if size != info.st_size or result.hexdigest() != checksum:
        raise ValueError(f"{context}: empty or hash-mismatched artifact")
    _register_artifact(seen, candidate, checksum, context)
    return {"file": rel, "sha256": checksum, "bytes": size}


def read_verified_artifact(
    base: Path, artifact: Any, context: str, cap: int, seen: set | None = None
) -> tuple[dict, bytes]:
    """Read a parsed artifact once: the hashed bytes are the parsed bytes."""
    rel, checksum, candidate = _resolve_artifact(base, artifact, context)
    data = _read_bounded(candidate, cap, context)
    if not data or hashlib.sha256(data).hexdigest() != checksum:
        raise ValueError(f"{context}: empty or hash-mismatched artifact")
    _register_artifact(seen, candidate, checksum, context)
    return {"file": rel, "sha256": checksum, "bytes": len(data)}, data


def verify_provenance(evidence: dict, base: Path, seen: set | None = None) -> dict:
    provenance = evidence["provenance"]
    if not isinstance(provenance, dict):
        raise TypeError("provenance: invalid structure")
    kind = provenance.get("source_kind")
    revision = provenance.get("source_revision")
    if kind == "git":
        if (
            not isinstance(revision, str)
            or len(revision) != 40
            or any(c not in "0123456789abcdef" for c in revision)
            or provenance.get("dirty") is not False
        ):
            raise ValueError("provenance: clean 40-digit git commit required")
    elif kind == "archive":
        if (
            not isinstance(revision, str)
            or len(revision) != 64
            or any(c not in "0123456789abcdef" for c in revision)
        ):
            raise ValueError("provenance: source archive SHA-256 required")
    else:
        raise ValueError("provenance: unknown source kind")
    artifacts = provenance.get("artifacts")
    if not isinstance(artifacts, dict) or len(artifacts) > MAX_COLLECTION:
        raise TypeError("provenance: missing artifacts")
    required = {"binary", "configuration", "solver_log", "reference", "oracle_source"}
    if kind == "archive":
        required.add("source_archive")
    if not required.issubset(artifacts):
        raise ValueError(
            f"provenance: missing artifacts {sorted(required - set(artifacts))}"
        )
    # Extra declared artifacts are verified too, never silently ignored.
    records = {
        clean_text(name, "provenance artifact name"): verify_artifact(
            base, artifacts[name], name, seen
        )
        for name in sorted(artifacts, key=str)
    }
    if kind == "archive" and records["source_archive"]["sha256"] != revision:
        raise ValueError(
            "provenance: archive source_revision is not its actual SHA-256"
        )
    return records


def verify_raw_mesh_evidence(
    meshes: list[dict], base: Path, case_id: str, seen: set | None = None
) -> dict:
    """Reconcile the last accepted iterate with a separately stored CSV and oracle.

    A hash identifies the bytes but does NOT prove algorithm independence.
    Keep `oracle_source` SHA and numerical MMS in the release evidence.
    History and oracle are parsed from the exact bytes that were hashed.
    """
    if not isinstance(meshes, list) or len(meshes) > MAX_MESHES:
        raise ValueError("raw_evidence: malformed mesh list")
    results = []
    for mesh in meshes:
        if not isinstance(mesh, dict):
            raise TypeError("raw_evidence: malformed mesh record")
        name = clean_text(mesh.get("id"), "raw_evidence mesh id")
        artifacts = mesh.get("artifacts")
        required = {"mesh", "history", "independent_oracle"}
        if (
            not isinstance(artifacts, dict)
            or len(artifacts) > MAX_COLLECTION
            or not required.issubset(artifacts)
        ):
            raise ValueError(
                f"raw_evidence: {name} missing mesh/history/oracle artifacts"
            )
        records = {}
        history_data = oracle_data = None
        for key in sorted(artifacts, key=str):
            clean_text(key, f"raw_evidence {name} artifact name")
            if key == "history":
                records[key], history_data = read_verified_artifact(
                    base, artifacts[key], f"{name}.{key}", MAX_HISTORY_BYTES, seen
                )
            elif key == "independent_oracle":
                records[key], oracle_data = read_verified_artifact(
                    base, artifacts[key], f"{name}.{key}", MAX_ORACLE_BYTES, seen
                )
            else:
                records[key] = verify_artifact(
                    base, artifacts[key], f"{name}.{key}", seen
                )
        residuals = mesh.get("residuals")
        if not isinstance(residuals, dict) or len(residuals) > MAX_COLLECTION:
            raise ValueError(f"raw_evidence: {name} missing residuals")
        fieldnames, rows = _history_rows(history_data, f"raw_evidence: {name}")
        if not {"iteration", *residuals}.issubset(fieldnames):
            raise ValueError(f"raw_evidence: {name} invalid history columns")
        previous, last = 0, None
        for row in rows:
            if not _ITERATION_RE.fullmatch(row["iteration"]):
                raise ValueError(f"raw_evidence: {name} invalid history iteration")
            iteration = int(row["iteration"])
            if iteration <= previous:
                raise ValueError(f"raw_evidence: {name} history not increasing")
            previous = iteration
            for key in residuals:
                _csv_number(row[key], f"{name}.history.{key}", nonnegative=True)
            last = row
        if last is None or previous != mesh.get("iterations"):
            raise ValueError(f"raw_evidence: {name} missing final accepted iteration")
        for key, value in residuals.items():
            observed = _csv_number(last[key], f"{name}.history.{key}", nonnegative=True)
            expected = number(value, f"{name}.residuals.{key}", nonnegative=True)
            if not math.isclose(observed, expected, abs_tol=1e-13, rel_tol=1e-6):
                raise ValueError(f"raw_evidence: {name}.{key} stale final residual")
        oracle = _strict_json(oracle_data, f"raw_evidence: {name} oracle")
        if not isinstance(oracle, dict):
            raise ValueError(f"raw_evidence: {name} oracle must be an object")  # noqa: TRY004
        _validate_structure(oracle, f"raw_evidence: {name} oracle")
        if (
            oracle.get("schema") != "cfdx-independent-fv-oracle/v1"
            or oracle.get("case_id") != case_id
            or oracle.get("mesh_id") != name
        ):
            raise ValueError(f"raw_evidence: {name} oracle case/mesh mismatch")
        independent = mesh.get("independent_residuals")
        oracle_residuals = oracle.get("residuals")
        if not isinstance(independent, dict) or not isinstance(oracle_residuals, dict):
            raise ValueError(f"raw_evidence: {name} missing independent residuals")  # noqa: TRY004
        for key, expected in independent.items():
            observed = number(
                oracle_residuals.get(key), f"{name}.oracle.{key}", nonnegative=True
            )
            if not math.isclose(
                observed,
                number(expected, key, nonnegative=True),
                abs_tol=1e-13,
                rel_tol=1e-6,
            ):
                raise ValueError(
                    f"raw_evidence: {name} oracle residual mismatch: {key}"
                )
        if not _exact_equal(oracle.get("balances"), mesh.get("balances")):
            raise ValueError(
                f"raw_evidence: {name} independent integral balances mismatch"
            )
        quantities = mesh.get("quantities")
        if isinstance(quantities, dict) and "Cd_control_volume" in quantities:
            value = number(
                oracle.get("Cd_control_volume"), f"{name}.oracle.Cd_control_volume"
            )
            if not math.isclose(
                value,
                number(quantities["Cd_control_volume"], f"{name}.Cd_control_volume"),
                abs_tol=1e-10,
                rel_tol=1e-8,
            ):
                raise ValueError(f"raw_evidence: {name} independent force mismatch")
        results.append({"mesh_id": name, "verified_artifacts": records})
    return {"raw_meshes": results}


def verify_contract(evidence: dict, reference: dict, case: dict) -> dict:
    if evidence.get("schema") != SCHEMA or evidence.get("case_id") != case["id"]:
        raise ValueError("case_contract: wrong schema or case ID")
    if not isinstance(reference, dict):
        raise ValueError("case_contract: independent reference missing")  # noqa: TRY004
    setup = evidence.get("setup")
    if not isinstance(setup, dict) or not setup or len(setup) > MAX_COLLECTION:
        raise ValueError("case_contract: missing physical setup")
    for key in setup:
        clean_text(key, "case_contract setup key")
    if setup.get("model") not in (
        "laminar",
        "RANS",
        "LES",
        "thermal",
        "CHT",
        "radiation",
        "multiphase",
        "scalar",
        "verification",
    ):
        raise ValueError("case_contract: unspecified physical model")
    for key in ("reynolds", "mach", "alpha_degrees"):
        if key in setup:
            number(setup[key], f"setup.{key}", nonnegative=(key != "alpha_degrees"))
    if "NACA" in case["id"]:
        for key in (
            "reynolds",
            "mach",
            "alpha_degrees",
            "density",
            "dynamic_viscosity",
            "reference_area",
            "reference_chord",
        ):
            number(
                setup.get(key),
                f"NACA setup.{key}",
                positive=key
                in (
                    "reynolds",
                    "density",
                    "dynamic_viscosity",
                    "reference_area",
                    "reference_chord",
                ),
            )
    if reference.get("case_id") != case["id"] or not _exact_equal(
        reference.get("setup"), setup
    ):
        raise ValueError("case_contract: reference describes different physics")
    clean_text(
        reference.get("citation"),
        "case_contract reference citation",
        prose=True,
    )
    if reference.get("independent_of_solver") is not True:
        raise ValueError("case_contract: no independent physical reference")
    return {"model": setup["model"], "reference": reference["citation"]}


def verify_solver(meshes: Any) -> dict:
    if not isinstance(meshes, list) or not 3 <= len(meshes) <= MAX_MESHES:
        raise ValueError("solver: at least three meshes required")
    scheme = None
    seen = set()
    for mesh in meshes:
        if not isinstance(mesh, dict):
            raise TypeError("solver: malformed mesh record")
        name = clean_text(mesh.get("id"), "solver mesh id")
        if name in seen:
            raise ValueError("solver: missing/duplicate mesh ID")
        seen.add(name)
        if mesh.get("status") != "CONVERGED":
            raise ValueError(f"solver: {name} has no converged final state")
        if (
            not isinstance(mesh.get("iterations"), int)
            or isinstance(mesh["iterations"], bool)
            or not 1 <= mesh["iterations"] <= 2**63 - 1
        ):
            raise ValueError(f"solver: {name} invalid accepted iteration count")
        number(mesh.get("runtime_seconds"), f"solver: {name}.runtime", positive=True)
        clean_text(mesh.get("final_scheme"), f"solver: {name} final scheme")
        quantities = mesh.get("quantities")
        if quantities is not None:
            if not isinstance(quantities, dict) or len(quantities) > MAX_COLLECTION:
                raise ValueError(f"solver: {name} malformed quantities")
            for key, value in quantities.items():
                clean_text(key, f"solver: {name} quantity name")
                number(value, f"solver: {name}.quantities.{key}")
        if scheme is None:
            scheme = mesh["final_scheme"]
        if scheme != mesh["final_scheme"]:
            raise ValueError("solver: discretization changes between meshes")
        if "NACA" in name.upper() or "NACA" in str(mesh.get("case", "")).upper():
            # Name-based checks are insufficient for this; case-ID enforcement below.
            pass
    return {"meshes": len(meshes), "final_scheme": scheme}


def verify_residuals(meshes: list[dict], case: dict) -> dict:
    case_id = case["id"]
    is_naca = "NACA" in case_id
    required: tuple[str, ...] = ()
    if case_id in FLOW_CASES:
        required += ("momentum", "continuity", "mass_global", "mass_local")
    if case_id in ENERGY_CASES:
        required += ("energy",)
    if case_id in RADIATION_CASES:
        required += ("radiation",)
    if case_id in {"SCALAR-TRANSPORT-NONORTH-AFFINE"}:
        required += ("scalar",)
    if case_id == "VER-MMS":
        required += ("field",)
    maxima = {key: 0.0 for key in required}
    if not isinstance(meshes, list) or len(meshes) > MAX_MESHES:
        raise ValueError("residuals: malformed mesh list")
    for mesh in meshes:
        if not isinstance(mesh, dict):
            raise TypeError("residuals: malformed mesh record")
        name = clean_text(mesh.get("id"), "residuals mesh id")
        residuals = mesh.get("residuals")
        limits = mesh.get("residual_limits")
        independent = mesh.get("independent_residuals")
        if not all(
            isinstance(v, dict) and len(v) <= MAX_COLLECTION
            for v in (residuals, limits, independent)
        ):
            raise ValueError(f"residuals: {name} missing independent residual sets")
        # Every declared residual is validated, not only the required ones.
        cap_all = 1e-8 if is_naca else MAX_RESIDUAL
        for label, values, positive in (
            ("residuals", residuals, False),
            ("independent", independent, False),
            ("limit", limits, True),
        ):
            for key, value in values.items():
                clean_text(key, f"residuals: {name} {label} name")
                parsed = number(
                    value,
                    f"{name}.{label}.{key}",
                    positive=positive,
                    nonnegative=not positive,
                )
                if positive and parsed > cap_all:
                    raise ValueError(f"residuals: {name}.{key} limit too loose")
        for key in required:
            value = number(
                residuals.get(key), f"{name}.residuals.{key}", nonnegative=True
            )
            independent_value = number(
                independent.get(key), f"{name}.independent.{key}", nonnegative=True
            )
            limit = number(limits.get(key), f"{name}.limit.{key}", positive=True)
            cap = 1e-8 if is_naca else MAX_RESIDUAL
            if limit > cap or value > limit or independent_value > limit:
                raise ValueError(
                    f"residuals: {name}.{key} exceeds strict verified limit"
                )
            maxima[key] = max(maxima[key], value, independent_value)
        if is_naca and (
            mesh.get("final_scheme")
            not in ("TVD", "TVD_VANLEER", "TVD_VANALBADA", "MUSCL_CELL_LIMITED")
            or number(mesh.get("high_order_fraction"), "TVD fraction") != 1.0
        ):
            raise ValueError(f"residuals: {name} NACA must finish in full TVD")
    return {"max_independent_or_solver_residual": maxima}


def verify_qoi_stability(
    meshes: list[dict], reference: dict, case: dict, base: Path
) -> dict:
    """Recheck physical QoI drift from the actual hashed accepted-iterate CSV.

    Three recent accepted states are the minimum; use 10% of the independently
    declared reference error budget as the allowed instantaneous QoI drift.
    A low algebraic residual with a drifting Cd/Nu/profile never passes.
    The history is parsed from the exact bytes matching its declared hash.
    """
    if not isinstance(reference, dict) or not isinstance(
        reference.get("quantities"), dict
    ):
        raise ValueError("qoi_stability: independent reference missing")  # noqa: TRY004
    if not isinstance(meshes, list) or len(meshes) > MAX_MESHES:
        raise ValueError("qoi_stability: malformed mesh list")
    expected = reference["quantities"]
    required = REQUIRED_QOI[case["id"]]
    checked = {}
    for mesh in meshes:
        if not isinstance(mesh, dict):
            raise TypeError("qoi_stability: malformed mesh record")
        name = clean_text(mesh.get("id"), "qoi_stability mesh id")
        artifacts = mesh.get("artifacts")
        if not isinstance(artifacts, dict) or "history" not in artifacts:
            raise ValueError(f"qoi_stability: {name} history artifact missing")
        _record, history_data = read_verified_artifact(
            base, artifacts["history"], f"{name}.history", MAX_HISTORY_BYTES
        )
        fieldnames, rows = _history_rows(history_data, f"qoi_stability: {name}")
        if not set(required).issubset(fieldnames):
            raise ValueError(f"qoi_stability: {name} lacks raw QoI history columns")
        last_three = rows[-3:]
        if len(last_three) != 3:
            raise ValueError(f"qoi_stability: {name} requires >=3 accepted QoI samples")
        quantities = mesh.get("quantities")
        if not isinstance(quantities, dict):
            raise ValueError(f"qoi_stability: {name} quantities missing")  # noqa: TRY004
        for key in required:
            spec = expected.get(key)
            if not isinstance(spec, dict):
                raise TypeError(
                    f"qoi_stability: {name} missing independent tolerance for {key}"
                )
            allowed = (
                number(spec.get("absolute_tolerance"), f"{key}.abs", nonnegative=True)
                + number(spec.get("relative_tolerance"), f"{key}.rel", nonnegative=True)
                * abs(number(spec.get("value"), f"{key}.reference"))
                + number(
                    spec.get("uncertainty"), f"{key}.uncertainty", nonnegative=True
                )
            )
            if allowed <= 0:
                raise ValueError(
                    f"qoi_stability: {key} needs positive reference error budget"
                )
            readings = [
                _csv_number(row[key], f"{name}.history.{key}") for row in last_three
            ]
            final = number(quantities.get(key), f"{name}.{key}")
            if not math.isclose(readings[-1], final, abs_tol=1e-12, rel_tol=1e-8):
                raise ValueError(f"qoi_stability: {name}.{key} final QoI is stale")
            drift = max(abs(value - readings[-1]) for value in readings[:-1])
            if drift > 0.1 * allowed:
                raise ValueError(
                    f"qoi_stability: {name}.{key} drift {drift:.4g} > {0.1 * allowed:.4g}"
                )
            checked[f"{name}.{key}"] = drift
    return {"max_absolute_drift_by_mesh_and_qoi": checked}


def verify_conservation(meshes: list[dict], case: dict) -> dict:
    case_id = case["id"]
    essential = set()
    if case_id in FLOW_CASES:
        essential.add("mass")
    if "NACA" in case_id:
        essential.update(("momentum_x", "momentum_y"))
    if case_id == "CHT-INTERFACE":
        essential.add("interface_energy")
    if case_id == "SCALAR-TRANSPORT-NONORTH-AFFINE":
        essential.add("scalar")
    if case_id in ENERGY_CASES:
        essential.add("energy")
    if case_id in RADIATION_CASES:
        essential.add("radiation")
    worst: dict[str, float] = {}
    if not isinstance(meshes, list) or len(meshes) > MAX_MESHES:
        raise ValueError("conservation: malformed mesh list")
    for mesh in meshes:
        if not isinstance(mesh, dict):
            raise TypeError("conservation: malformed mesh record")
        mesh_id = clean_text(mesh.get("id"), "conservation mesh id")
        balances = mesh.get("balances")
        if (
            not isinstance(balances, dict)
            or len(balances) > MAX_COLLECTION
            or not essential.issubset(balances)
        ):
            raise ValueError(
                f"conservation: {mesh_id} missing {sorted(essential)} balance"
            )
        for name, terms in balances.items():
            clean_text(name, "conservation balance name")
            if not isinstance(terms, dict) or len(terms) > MAX_COLLECTION:
                raise TypeError(f"conservation: {name} bad balance")
            # Outward includes all boundary fluxes in the declared convention.
            values = {
                key: number(terms.get(key), f"{name}.{key}")
                for key in ("inward", "outward", "source", "storage")
            }
            limit = number(
                terms.get("relative_limit"), f"{name}.relative_limit", positive=True
            )
            if limit > MAX_RESIDUAL:
                raise ValueError(f"conservation: {name} tolerance too loose")
            scale = max(sum(abs(v) for v in values.values()), 1e-12)
            defect = (
                abs(
                    values["inward"]
                    + values["source"]
                    - values["outward"]
                    - values["storage"]
                )
                / scale
            )
            if defect > limit:
                raise ValueError(f"conservation: {mesh_id}.{name} defect {defect:.3g}")
            worst[name] = max(worst.get(name, 0.0), defect)
    return {"max_relative_integral_defect": worst}


def verify_force(meshes: list[dict], case: dict) -> dict:
    if not case["id"].startswith(FORCE_RE):
        return {"applicable": False}
    if not isinstance(meshes, list) or len(meshes) > MAX_MESHES:
        raise ValueError("force_decomposition: malformed mesh list")
    for mesh in meshes:
        if not isinstance(mesh, dict):
            raise TypeError("force_decomposition: malformed mesh record")
        mesh_id = clean_text(mesh.get("id"), "force_decomposition mesh id")
        observable = mesh.get("quantities", {})
        if not isinstance(observable, dict):
            raise TypeError("force_decomposition: missing quantities")
        for key in ("Cd", "Cd_pressure", "Cd_viscous"):
            number(observable.get(key), f"{mesh_id}.{key}")
        if not math.isclose(
            observable["Cd"],
            observable["Cd_pressure"] + observable["Cd_viscous"],
            abs_tol=1e-9,
            rel_tol=1e-7,
        ):
            raise ValueError(f"force_decomposition: {mesh_id} Cd mismatch")
        # Independent integration evidence must be a distinct observable,
        # never the same solver accumulator reused twice.
        number(
            observable.get("Cd_independent_surface"),
            f"{mesh_id}.Cd_independent_surface",
        )
        number(observable.get("Cd_control_volume"), f"{mesh_id}.Cd_control_volume")
        for key in ("Cd_independent_surface", "Cd_control_volume"):
            if abs(observable["Cd"] - observable[key]) > 1e-3 * max(
                1.0, abs(observable["Cd"])
            ):
                raise ValueError(f"force_decomposition: {mesh_id} {key} disagreement")
    return {"applicable": True, "force_checks": 3 * len(meshes)}


def verify_reference(meshes: list[dict], reference: dict, case: dict) -> dict:
    if not isinstance(reference, dict):
        raise ValueError("reference: independent quantitative reference missing")  # noqa: TRY004
    expected = reference.get("quantities")
    if not isinstance(expected, dict) or not expected or len(expected) > MAX_COLLECTION:
        raise ValueError("reference: independent quantitative reference missing")
    required = set(REQUIRED_QOI[case["id"]])
    if not required.issubset(expected):
        raise ValueError(
            f"reference: missing independent QoIs {sorted(required - set(expected))}"
        )
    if (
        not isinstance(meshes, list)
        or not meshes
        or len(meshes) > MAX_MESHES
        or not all(isinstance(row, dict) for row in meshes)
    ):
        raise ValueError("reference: malformed mesh list")
    fine = min(meshes, key=lambda row: number(row.get("h"), "mesh.h", positive=True))
    fine_id = clean_text(fine.get("id"), "reference fine mesh id")
    fine_quantities = fine.get("quantities")
    if not isinstance(fine_quantities, dict):
        raise ValueError("reference: fine mesh quantities missing")  # noqa: TRY004
    errors = {}
    for key, spec in expected.items():
        clean_text(key, "reference quantity name")
        if not isinstance(spec, dict):
            raise TypeError(f"reference: invalid {key} contract")
        clean_text(spec.get("unit"), f"reference: {key} unit", max_length=256)
        target = number(spec.get("value"), f"reference.{key}")
        uncertainty = number(
            spec.get("uncertainty"), f"reference.{key}.uncertainty", nonnegative=True
        )
        absolute = number(
            spec.get("absolute_tolerance"),
            f"reference.{key}.absolute_tolerance",
            nonnegative=True,
        )
        relative = number(
            spec.get("relative_tolerance"),
            f"reference.{key}.relative_tolerance",
            nonnegative=True,
        )
        if absolute == 0 and relative == 0 and uncertainty == 0:
            raise ValueError(f"reference: {key} zero tolerance/uncertainty")
        computed = number(fine_quantities.get(key), f"{fine_id}.{key}")
        error = abs(computed - target)
        allowed = absolute + relative * abs(target) + uncertainty
        if error > allowed:
            raise ValueError(
                f"reference: {key} physical error {error:.4g} > {allowed:.4g} {spec['unit']}"
            )
        errors[key] = {
            "computed": computed,
            "target": target,
            "error": error,
            "allowed": allowed,
            "unit": spec["unit"],
        }
    return {"fine_mesh": fine_id, "quantities": errors}


def verify_mesh_series(meshes: list[dict], case: dict) -> dict:
    if (
        not isinstance(meshes, list)
        or not meshes
        or len(meshes) > MAX_MESHES
        or not all(isinstance(row, dict) for row in meshes)
    ):
        raise ValueError("mesh_series: malformed mesh list")
    ordered = sorted(
        meshes,
        key=lambda item: number(item.get("h"), "mesh.h", positive=True),
        reverse=True,
    )
    hs = [
        number(
            row.get("h"),
            f"{clean_text(row.get('id'), 'mesh_series mesh id')}.h",
            positive=True,
        )
        for row in ordered
    ]
    if any(h0 <= h1 for h0, h1 in itertools.pairwise(hs)):
        raise ValueError("mesh_series: duplicate or nondecreasing spacing")
    refinement = [h0 / h1 for h0, h1 in itertools.pairwise(hs)]
    if any(not math.isfinite(r) or r < 1.25 for r in refinement):
        raise ValueError("mesh_series: insufficient refinement ratio")
    if max(refinement) / min(refinement) > 1.05:
        raise ValueError("mesh_series: incompatible uniform Richardson ratios")
    family = {row.get("mesh_family") for row in ordered}
    if len(family) != 1:
        raise ValueError("mesh_series: unverified or mixed mesh families")
    clean_text(next(iter(family)), "mesh_series mesh family")
    wall_layers = []
    max_nonorth = []
    for row in ordered:
        quality = row.get("mesh_quality")
        if not isinstance(quality, dict) or len(quality) > MAX_COLLECTION:
            raise TypeError("mesh_series: missing mesh quality")
        if (
            type(quality.get("inverted_cells")) is not int
            or quality.get("inverted_cells") != 0
            or number(
                quality.get("minimum_cell_volume"),
                "mesh_quality.minimum_cell_volume",
                positive=True,
            )
            <= 0
        ):
            raise ValueError("mesh_series: inverted or degenerate cells")
        max_angle = number(
            quality.get("max_nonorthogonality_degrees"),
            "mesh_quality.max_nonorthogonality",
            nonnegative=True,
        )
        if max_angle >= 80:
            raise ValueError("mesh_series: near-degenerate nonorthogonality")
        max_nonorth.append(max_angle)
        if "NACA" in case["id"]:
            for key in (
                "minimum_first_layer_spacing",
                "mean_first_layer_spacing",
                "maximum_first_layer_spacing",
                "p95_nonorthogonality_degrees",
                "maximum_cell_edge_aspect_ratio",
            ):
                number(
                    quality.get(key),
                    f"{clean_text(row.get('id'), 'mesh_series mesh id')}.{key}",
                    positive=key != "p95_nonorthogonality_degrees",
                    nonnegative=key == "p95_nonorthogonality_degrees",
                )
            wall_layers.append(quality)
    if "NACA" in case["id"]:
        for i, (r, a, b) in enumerate(zip(refinement, wall_layers, wall_layers[1:])):
            for key in (
                "minimum_first_layer_spacing",
                "mean_first_layer_spacing",
                "maximum_first_layer_spacing",
            ):
                actual_ratio = a[key] / b[key]
                if abs(actual_ratio / r - 1) > 0.2:
                    raise ValueError(
                        f"mesh_series: {key} does not follow the tangential refinement"
                    )
            if (
                abs(max_nonorth[i + 1] - max_nonorth[i]) > 10
                or abs(
                    a["p95_nonorthogonality_degrees"]
                    - b["p95_nonorthogonality_degrees"]
                )
                > 10
            ):
                raise ValueError(
                    "mesh_series: NACA nonorthogonality distribution drifts"
                )
    return {
        "order": [clean_text(row.get("id"), "mesh_series mesh id") for row in ordered],
        "h": hs,
        "ratios": refinement,
        "family": next(iter(family)),
        "max_nonorthogonality_degrees": max_nonorth,
    }


def verify_order(meshes: list[dict], reference: dict) -> dict:
    if not isinstance(reference, dict) or not isinstance(
        reference.get("quantities"), dict
    ):
        raise ValueError("spatial_order: independent reference missing")  # noqa: TRY004
    if (
        not isinstance(meshes, list)
        or len(meshes) != 3
        or not all(isinstance(row, dict) for row in meshes)
    ):
        raise ValueError("spatial_order: use exactly three meshes for verified order")
    ordered = sorted(
        meshes,
        key=lambda row: number(row.get("h"), "mesh.h", positive=True),
        reverse=True,
    )
    h = [number(row.get("h"), "mesh.h", positive=True) for row in ordered]
    ratio = h[1] / h[2]
    if not math.isfinite(ratio) or ratio <= 1:
        raise ValueError("spatial_order: invalid refinement ratio")
    detail = {}
    for key, spec in reference["quantities"].items():
        clean_text(key, "spatial_order quantity name")
        if not isinstance(spec, dict):
            raise TypeError(f"spatial_order: invalid {key} contract")
        f = []
        for row in ordered:
            quantities = row.get("quantities")
            if not isinstance(quantities, dict):
                raise ValueError("spatial_order: mesh quantities missing")  # noqa: TRY004
            f.append(number(quantities.get(key), f"{key}.grid"))
        d01, d12 = f[0] - f[1], f[1] - f[2]
        if d01 == 0 and d12 == 0:
            # Identical values on three meshes cannot establish observed order;
            # an exact analytic solution needs a SEPARATE MMS/round-off proof.
            raise ValueError(
                f"spatial_order: {key} identical-grid plateau has no observed GCI"
            )
        if d01 * d12 <= 0 or abs(d12) >= abs(d01):
            raise ValueError(f"spatial_order: {key} oscillating/stagnating mesh series")
        r21, r32 = h[0] / h[1], h[1] / h[2]
        log21, log32 = math.log(r21), math.log(r32)
        factor = abs(d01 / d12)

        def safe_expm1(value):
            return math.inf if value > 700 else math.expm1(value)

        def diff_ratio(p, log21=log21, log32=log32):
            return safe_expm1(p * log21) / (-math.expm1(-p * log32))

        if factor <= log21 / log32 or factor >= diff_ratio(8):
            raise ValueError(f"spatial_order: {key} invalid positive observed order")
        lo, hi = 1e-9, 8.0
        for _ in range(70):
            mid = (lo + hi) / 2
            if diff_ratio(mid) < factor:
                lo = mid
            else:
                hi = mid
        p = (lo + hi) / 2
        # Require an appreciable order; a 0.001 order 'GCI' is not credible.
        if p < 0.5:
            raise ValueError(f"spatial_order: {key} order {p:.3g} < 0.5")
        denominator = safe_expm1(p * math.log(ratio))
        extrapolated = f[2] - d12 / denominator
        target = number(spec.get("value"), f"reference.{key}")
        allowed = (
            number(
                spec.get("absolute_tolerance"), "absolute_tolerance", nonnegative=True
            )
            + number(
                spec.get("relative_tolerance"), "relative_tolerance", nonnegative=True
            )
            * abs(target)
            + number(spec.get("uncertainty"), "uncertainty", nonnegative=True)
        )
        gci_absolute = 1.25 * abs(d12) / denominator
        if gci_absolute > allowed:
            raise ValueError(
                f"spatial_order: {key} fine-grid GCI {gci_absolute:.4g} > physical tolerance {allowed:.4g}"
            )
        if abs(extrapolated - target) > allowed:
            raise ValueError(
                f"spatial_order: {key} extrapolated value is outside physical reference"
            )
        detail[key] = {
            "status": "RICHARDSON_CANDIDATE",
            "p": p,
            "extrapolated": extrapolated,
            "fine_grid_absolute_gci": gci_absolute,
        }
    return detail


def evaluate_case(case: dict, path: Path) -> dict:
    if not isinstance(case, dict) or not isinstance(case.get("id"), str):
        raise ValueError("invalid qualification case record")  # noqa: TRY004
    result = {
        "id": case["id"],
        "registry_status": case.get("status"),
        "verification_status": "NOT_QUALIFIED",
        "checks": [],
    }
    if not path.is_file():
        result["checks"].append(
            {
                "check": "evidence_file",
                "status": "MISSING",
                "reason": "No solver/references file on this HEAD",
            }
        )
        result["checks"].extend(
            {"check": name, "status": "MISSING"} for name in ALL_CHECKS
        )
        result["required_physical_observables"] = list(REQUIRED_QOI.get(case["id"], ()))
        return result
    try:
        evidence = _strict_json(
            _read_bounded(path, MAX_JSON_BYTES, "evidence_file"), "evidence_file"
        )
        if not isinstance(evidence, dict):
            raise ValueError("Evidence must be an object")  # noqa: TRY004
        _validate_structure(evidence, "evidence_file")
    except Exception as error:  # fail closed: unreadable evidence never passes  # noqa: BLE001
        result["checks"].append(
            {
                "check": "evidence_file",
                "status": "FAIL",
                "reason": f"Unreadable evidence: {error}",
            }
        )
        return result

    def gate(name, action):
        try:
            details = action()
            result["checks"].append(
                {"check": name, "status": "PASS", "details": details}
            )
        except Exception as error:  # a verifier must fail closed, never crash  # noqa: BLE001
            result["checks"].append(
                {"check": name, "status": "FAIL", "reason": str(error)}
            )

    base = path.parent
    meshes = evidence.get("meshes", [])
    # Independent artifact: exact bytes hash-matched, not a self-referential
    # reference JSON encoded in the same solver-generated summary. The parsed
    # reference is the hashed byte snapshot, read once.
    reference_path = base / "reference.json"

    def read_reference():
        if not reference_path.is_file():
            raise ValueError("missing independent reference.json")
        data = _read_bounded(reference_path, MAX_JSON_BYTES, "reference_artifact")
        provenance = evidence.get("provenance")
        artifacts = (
            provenance.get("artifacts") if isinstance(provenance, dict) else None
        )
        reference_artifact = (
            artifacts.get("reference") if isinstance(artifacts, dict) else None
        )
        expected_sha = (
            reference_artifact.get("sha256")
            if isinstance(reference_artifact, dict)
            else None
        )
        if hashlib.sha256(data).hexdigest() != expected_sha:
            raise ValueError("reference SHA mismatch")
        ref = _strict_json(data, "reference_artifact")
        if not isinstance(ref, dict):
            raise ValueError("reference must be an object")  # noqa: TRY004
        _validate_structure(ref, "reference_artifact")
        return ref

    try:
        reference = read_reference()
    except Exception as error:  # fail closed, dependent checks also fail below  # noqa: BLE001
        reference = None
        result["checks"].append(
            {"check": "reference_artifact", "status": "FAIL", "reason": str(error)}
        )
    else:
        result["checks"].append({"check": "reference_artifact", "status": "PASS"})
    # One registry of verified artifacts per case: no file or byte copy may
    # serve two obligations (provenance, mesh, history, oracle).
    seen_artifacts: set = set()
    gate("provenance", lambda: verify_provenance(evidence, base, seen_artifacts))
    gate(
        "raw_evidence",
        lambda: verify_raw_mesh_evidence(meshes, base, case["id"], seen_artifacts),
    )
    gate("case_contract", lambda: verify_contract(evidence, reference, case))
    gate("solver", lambda: verify_solver(meshes))
    gate("residuals", lambda: verify_residuals(meshes, case))
    gate("qoi_stability", lambda: verify_qoi_stability(meshes, reference, case, base))
    gate("conservation", lambda: verify_conservation(meshes, case))
    gate("force_decomposition", lambda: verify_force(meshes, case))
    gate("reference", lambda: verify_reference(meshes, reference, case))
    gate("mesh_series", lambda: verify_mesh_series(meshes, case))
    gate("spatial_order", lambda: verify_order(meshes, reference))
    if all(row["status"] == "PASS" for row in result["checks"]):
        result["verification_status"] = "EVIDENCE_GATES_PASS"
    return result


def evaluate_registry(
    registry: dict, evidence_dir: Path, selection: set[str] | None = None
) -> dict:
    if not isinstance(registry, dict):
        raise ValueError("qualification registry must be an object")  # noqa: TRY004
    _validate_structure(registry, "registry")
    cases = registry.get("cases", [])
    if not isinstance(cases, list) or not cases or len(cases) > MAX_COLLECTION:
        raise ValueError("empty qualification registry")
    if not all(isinstance(case, dict) for case in cases):
        raise ValueError("invalid qualification case record")
    ids = [case.get("id") for case in cases]
    if not all(isinstance(i, str) and i for i in ids) or len(set(ids)) != len(ids):
        raise ValueError("invalid or duplicate qualification IDs")
    if set(ids) != set(REQUIRED_QOI):
        raise ValueError(
            f"equation/physical obligation map does not cover registry IDs: "
            f"missing={sorted(set(ids) - set(REQUIRED_QOI))}, "
            f"retired={sorted(set(REQUIRED_QOI) - set(ids))}"
        )
    if selection is not None and (
        not isinstance(selection, (set, frozenset))
        or not all(isinstance(item, str) for item in selection)
        or not selection.issubset(ids)
    ):
        raise ValueError(f"unknown case IDs: {sorted(selection - set(ids))}")
    selected = [case for case in cases if selection is None or case["id"] in selection]
    # Do not use unchecked IDs as paths; case IDs come from a JSON file.
    for case in selected:
        if not all(c.isascii() and (c.isalnum() or c in "_-") for c in case["id"]):
            raise ValueError(f"unsafe case ID: {case['id']!r}")
    reports = [
        evaluate_case(case, evidence_dir / case["id"] / "evidence.json")
        for case in selected
    ]
    passed = sum(r["verification_status"] == "EVIDENCE_GATES_PASS" for r in reports)
    return {
        "schema": "cfdx-qualification-coverage/v1",
        "cases": reports,
        "coverage": {
            "selected": len(reports),
            "evidence_pass": passed,
            "not_qualified": len(reports) - passed,
        },
        "all_evidence_gates_pass": passed == len(reports),
        "warning": "Evidence gates are not proof of equation correctness: independent MMS and experiments remain necessary",
    }


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--registry",
        type=Path,
        default=root / "docs/validation/CFDX_QUALIFICATION_REGISTRY.json",
    )
    parser.add_argument("--evidence-dir", type=Path, required=True)
    parser.add_argument("--case", action="append", dest="cases")
    parser.add_argument(
        "--require-all", action="store_true", help="exit 2 if any case unqualified"
    )
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    # The report must never overwrite the registry or a case evidence
    # directory it certifies; refuse without touching the protected file.
    output_resolved = args.output.resolve()
    evidence_resolved = args.evidence_dir.resolve()
    if output_resolved == args.registry.resolve() or (
        output_resolved.parent.parent == evidence_resolved
        and output_resolved.parent.name in REQUIRED_QOI
    ):
        print(
            "QUALIFICATION_EVIDENCE_GATE: FAIL output would overwrite registry or evidence"
        )
        return 2
    try:
        registry = _strict_json(
            _read_bounded(args.registry, MAX_JSON_BYTES, "registry"), "registry"
        )
        report = evaluate_registry(
            registry, args.evidence_dir, set(args.cases) if args.cases else None
        )
        args.output.parent.mkdir(parents=True, exist_ok=True)
        payload = json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n"
        handle, temp_name = tempfile.mkstemp(
            dir=args.output.parent, prefix=args.output.name + ".", suffix=".tmp"
        )
        try:
            with os.fdopen(handle, "w", encoding="utf-8") as stream:
                stream.write(payload)
            os.replace(temp_name, args.output)
        except BaseException:
            Path(temp_name).unlink(missing_ok=True)
            raise
    except Exception as error:  # fail closed: no stale report may survive  # noqa: BLE001
        try:
            args.output.unlink(missing_ok=True)
        except OSError:
            pass
        print(f"QUALIFICATION_EVIDENCE_GATE: FAIL {error}")
        return 2
    print(
        f"QUALIFICATION_EVIDENCE_GATE: {report['coverage']['evidence_pass']}/"
        f"{report['coverage']['selected']} verifiable; report={args.output}"
    )
    return 2 if args.require_all and not report["all_evidence_gates_pass"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
