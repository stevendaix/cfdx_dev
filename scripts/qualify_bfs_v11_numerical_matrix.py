"""BFS V11 controlled numerical A/B (NOT an experimental NASA certification).

Every variant is cloned from the *same* explicit second-order CFDX HDF5 case.
Geometry, initial conditions, material, turbulence BCs and source are kept
byte-identical. Changes concern only selected solver, pressure precision and
SST nonlinear method. All targets and V8/U,p,k,omega gates remain unchanged.

The parent process kills an entire process group at a diagnostic deadline;
no dangling solve from a timed-out long SST/PCD case can pollute later runs.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import math
import os
import re
import signal
import stat
import subprocess
import sys
import time
from pathlib import Path

import h5py
import numpy as np
from diagnose_bfs_failure_v10 import _parse_phase, classify_log
from generate_th03_bfs_case import reconfigure_bfs_reference_case
from qualify_bfs_schur_evidence import validate_bfs_evidence

PROFILES = {
    "simple_baseline": ("simple", None, None, {}),
    "simple_full_face_hilo": (
        "simple",
        None,
        None,
        {
            "v18_sparse_flux_pressure_jacobian": "true",
            "v19_full_pressure_flux_step": "true",
            "pressure_high_low_production": "true",
        },
    ),
    "simple_full_face_hilo_sst_newton": (
        "simple",
        None,
        None,
        {
            "v18_sparse_flux_pressure_jacobian": "true",
            "v19_full_pressure_flux_step": "true",
            "pressure_high_low_production": "true",
            "sst_omega_newton_sink": "true",
            "sst_sequential_omega_first": "true",
        },
    ),
    "block_local_baseline": ("coupled", "block_local", "coupled_block_schur", {}),
    "block_local_sst_newton": (
        "coupled",
        "block_local",
        "coupled_block_schur",
        {"sst_omega_newton_sink": "true", "sst_sequential_omega_first": "true"},
    ),
    "pcd_inner_trace": ("coupled", "pcd", "auto", {}),
    "pcd_fp_row_equilibrated": (
        "coupled",
        "pcd",
        "auto",
        {"pcd_fp_row_equilibration_experimental": "true"},
    ),
    "pcd_fp_quality_guard": (
        "coupled",
        "pcd",
        "auto",
        {"pcd_fp_quality_guard_experimental": "true"},
    ),
    "pcd_fp_second_pass": (
        "coupled",
        "pcd",
        "auto",
        {"pcd_fp_second_pass_experimental": "true"},
    ),
    "pcd_fp_recirculation_anchor": (
        "coupled",
        "pcd",
        "auto",
        {"pcd_fp_recirculation_anchor_experimental": "true"},
    ),
    "pcd_fp_inflow_and_recirculation_anchor": (
        "coupled",
        "pcd",
        "auto",
        {
            "pcd_fp_recirculation_anchor_experimental": "true",
            "pcd_pressure_inflow_dirichlet_experimental": "1",
        },
    ),
    "pcd_lumped_mass_commutator": (
        "coupled",
        "pcd",
        "auto",
        {"pcd_lumped_mass_commutator_experimental": "true"},
    ),
}

MAX_CASE_BYTES = 2 * 1024**3
MAX_SETUP_BYTES = 16 * 1024 * 1024
MAX_LOG_BYTES = 512 * 1024 * 1024
MAX_LINE_CHARS = 1024 * 1024
MAX_RECORDS = 1_000_000
MAX_PATH_CHARS = 4096
MAX_ITERATIONS = 100_000
MIN_SST_BUDGET = 10  # production solver rejects sst_transport_max_iterations < 10
MAX_SST_BUDGET = 2000
MAX_WALL_SECONDS = 7 * 24 * 3600.0

_INT_TOKEN = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_FLOAT_TOKEN = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")
_SCHUR_MODELS = frozenset(
    {"block_local", "pcd", "lsc", "bfbt", "simple", "simplec", "unknown"}
)
_AUXILIARY_OPERATORS = frozenset({"deflated", "anchored", "equilibrated", "original"})


def _clean_path(value: object, label: str) -> Path:
    if type(value) is str:
        text = value
    elif isinstance(value, Path):
        text = str(value)
    else:
        raise ValueError(f"{label}: invalid path")
    if (
        not text
        or len(text) > MAX_PATH_CHARS
        or any(ord(char) < 32 or ord(char) == 127 for char in text)
    ):
        raise ValueError(f"{label}: invalid path")
    return Path(text)


def _check_ancestors(path: Path, label: str) -> None:
    """Refuse a symlinked ancestor for any path we create evidence under."""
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


def _regular_file(
    value: object,
    label: str,
    *,
    executable: bool = False,
    max_bytes: int = MAX_CASE_BYTES,
) -> Path:
    path = _clean_path(value, label)
    try:
        info = path.lstat()
    except OSError as exc:
        raise ValueError(f"{label} is missing or not accessible: {path}") from exc
    if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
        raise ValueError(f"{label} must be a regular file, not a link: {path}")
    if info.st_size > max_bytes:
        raise ValueError(f"{label} exceeds the {max_bytes}-byte bound: {path}")
    if executable and not os.access(path, os.X_OK):
        raise ValueError(f"{label} is not executable: {path}")
    return path


def _open_regular(path: Path, label: str, *, writable: bool = False) -> int:
    flags = (os.O_RDWR if writable else os.O_RDONLY) | os.O_NOFOLLOW | os.O_NONBLOCK
    try:
        descriptor = os.open(path, flags)
    except OSError as exc:
        raise ValueError(f"{label} cannot be opened: {path}") from exc
    try:
        info = os.fstat(descriptor)
        if not stat.S_ISREG(info.st_mode) or info.st_size > MAX_CASE_BYTES:
            raise ValueError(f"{label} must be a bounded regular file: {path}")
    except BaseException:
        os.close(descriptor)
        raise
    return descriptor


def sha(path: Path) -> str:
    """SHA-256 of a bounded regular file, read through a no-follow descriptor."""
    checked = _regular_file(path, "hashed file")
    descriptor = _open_regular(checked, "hashed file")
    digest = hashlib.sha256()
    total = 0
    try:
        while True:
            chunk = os.read(descriptor, 1024 * 1024)
            if not chunk:
                break
            total += len(chunk)
            if total > MAX_CASE_BYTES:
                raise ValueError("hashed file exceeds the size bound")
            digest.update(chunk)
    finally:
        os.close(descriptor)
    return digest.hexdigest()


def _strict_setup(payload: object) -> dict:
    if isinstance(payload, bytes):
        try:
            payload = payload.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise ValueError("case_setup_json is not UTF-8") from exc
    if type(payload) is not str or not payload:
        raise ValueError("case_setup_json is missing")
    if len(payload.encode("utf-8")) > MAX_SETUP_BYTES:
        raise ValueError("case_setup_json exceeds the size bound")

    def unique_object(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError("duplicate key in case_setup_json")
            result[key] = value
        return result

    def reject_constant(name):
        raise ValueError(f"non-finite constant in case_setup_json: {name}")

    try:
        setup = json.loads(
            payload,
            object_pairs_hook=unique_object,
            parse_constant=reject_constant,
        )
    except (ValueError, RecursionError) as exc:
        raise ValueError("case_setup_json is malformed") from exc
    if not isinstance(setup, dict):
        raise ValueError("case_setup_json must be a JSON object")  # noqa: TRY004
    nodes = 0
    stack = [(setup, 0)]
    while stack:
        node, depth = stack.pop()
        nodes += 1
        if nodes > 200_000 or depth > 100:
            raise ValueError("case_setup_json is too large")
        if isinstance(node, dict):
            stack.extend((value, depth + 1) for value in node.values())
        elif isinstance(node, list):
            stack.extend((value, depth + 1) for value in node)
        elif type(node) is float and not math.isfinite(node):
            raise ValueError("case_setup_json holds a non-finite number")
    return setup


def _digest_attr(digest, name: str, value: object) -> None:
    digest.update(b"attr\0")
    digest.update(name.encode())
    digest.update(b"\0")
    if type(value) is str:
        digest.update(b"str\0" + value.encode())
    elif type(value) is bytes:
        digest.update(b"bytes\0" + value)
    elif isinstance(value, np.ndarray):
        if value.size > 1_000_000:
            raise ValueError("HDF5 attribute is too large")
        digest.update(str(value.dtype).encode())
        digest.update(str(value.shape).encode())
        if value.dtype.kind == "O":
            for item in value.flat:
                _digest_attr(digest, "", item)
        else:
            digest.update(np.ascontiguousarray(value).tobytes())
    elif isinstance(value, (bool, int, float, np.generic)):
        digest.update(repr(value).encode())
    else:
        raise ValueError(f"unsupported HDF5 attribute type for {name!r}")


def _digest_dataset(digest, dataset) -> None:
    digest.update(str(dataset.dtype).encode())
    digest.update(str(dataset.shape).encode())
    if dataset.dtype.kind == "O":
        if dataset.size > 1_000_000:
            raise ValueError("variable-length HDF5 dataset is too large")
        for item in np.asarray(dataset[()]).flat:
            _digest_attr(digest, "", item)
        return
    if dataset.ndim == 0:
        digest.update(np.ascontiguousarray(dataset[()]).tobytes())
        return
    rows = dataset.shape[0]
    per_row = max(1, dataset.size // rows) if rows else 1
    block = max(1, (1024 * 1024) // per_row)
    for start in range(0, rows, block):
        chunk = dataset[start : start + block]
        digest.update(np.ascontiguousarray(chunk).tobytes())


def _open_case(path: Path, label: str, *, writable: bool = False):
    descriptor = _open_regular(path, label, writable=writable)
    try:
        stream = os.fdopen(os.dup(descriptor), "r+b" if writable else "rb")
    except OSError as exc:
        os.close(descriptor)
        raise ValueError(f"{label} cannot be opened: {path}") from exc
    os.close(descriptor)
    try:
        return h5py.File(stream, "r+" if writable else "r")
    except OSError as exc:
        stream.close()
        raise ValueError(f"{label} is not a readable HDF5 case: {path}") from exc


def case_physics_signature(path: Path) -> str:
    """Hash physical setup and every HDF5 object, excluding numerical controls.

    Nested groups/datasets and all attributes except ``case_setup_json``
    itself are covered; external/soft links are refused.  The ``numerics``
    subtree is excluded here and verified separately by :func:`prepare_case`,
    which proves only the declared numerical selection changed.
    """
    checked = _regular_file(path, "case")
    digest = hashlib.sha256()
    with _open_case(checked, "case") as handle:
        setup = _strict_setup(handle.attrs.get("case_setup_json"))
        setup.pop("numerics", None)
        digest.update(json.dumps(setup, sort_keys=True, allow_nan=False).encode())
        for key in ("topology_hash", "geometry_hash", "n_cells", "n_faces"):
            if key not in handle.attrs:
                raise ValueError(f"case is missing the {key} attribute")
        objects = 0
        stack = [("", handle, 0)]
        while stack:
            name, obj, depth = stack.pop()
            objects += 1
            if objects > 100_000 or depth > 32:
                raise ValueError("case holds too many HDF5 objects")
            digest.update(b"object\0" + name.encode() + b"\0")
            for attr in sorted(obj.attrs):
                if not name and attr == "case_setup_json":
                    continue
                _digest_attr(digest, attr, obj.attrs[attr])
            if isinstance(obj, h5py.Dataset):
                digest.update(b"dataset\0")
                _digest_dataset(digest, obj)
            elif isinstance(obj, h5py.Group):
                digest.update(b"group\0")
                children = []
                for child in sorted(obj):
                    link = obj.get(child, getlink=True)
                    if not isinstance(link, h5py.HardLink):
                        raise ValueError("case holds a soft or external HDF5 link")  # noqa: TRY004
                    children.append(
                        (f"{name}/{child}" if name else child, obj[child], depth + 1)
                    )
                stack.extend(reversed(children))
            else:
                raise ValueError("case holds an unsupported HDF5 object")  # noqa: TRY004
    return digest.hexdigest()


def _read_setup(path: Path) -> dict:
    with _open_case(path, "case") as handle:
        return _strict_setup(handle.attrs.get("case_setup_json"))


def _verify_numerics_only(
    reference_setup: dict,
    output_setup: dict,
    profile: str,
    iterations: int,
    sst_inner_budget: int,
) -> None:
    """Prove tolerances/physics stayed put: only the declared selection moved."""
    algorithm, schur, pc, overrides = PROFILES[profile]
    reference = copy.deepcopy(reference_setup)
    output = copy.deepcopy(output_setup)
    ref_numerics = reference.pop("numerics", None)
    out_numerics = output.pop("numerics", None)
    if reference != output:
        raise RuntimeError("the numerical profile changed the physical setup")
    if not isinstance(ref_numerics, dict) or not isinstance(out_numerics, dict):
        raise RuntimeError("case numerics are missing")  # noqa: TRY004
    expected = copy.deepcopy(ref_numerics)
    expected["max_iterations"] = iterations
    raw = expected.get("raw_settings", {})
    if not isinstance(raw, dict):
        raise RuntimeError("case raw_settings are incoherent")  # noqa: TRY004
    raw = dict(raw)
    raw["v8_global_nonlinear_residual"] = "true"
    raw["v7_post_sst_momentum_gate"] = "true"
    raw["sst_transport_max_iterations"] = str(sst_inner_budget)
    raw.update(overrides)
    expected["raw_settings"] = raw
    selection = expected.get("selection")
    if not isinstance(selection, dict) or not isinstance(
        selection.get("entries"), list
    ):
        raise RuntimeError("case numerical selection is incoherent")  # noqa: TRY004
    entries = [
        entry
        for entry in selection["entries"]
        if not (
            isinstance(entry, dict)
            and entry.get("family") in ("pressure_velocity", "schur", "preconditioner")
        )
    ]
    entries.append(
        {
            "family": "pressure_velocity",
            "configuration_key": f"pressure_velocity.{algorithm}",
        }
    )
    if algorithm == "coupled":
        entries.append({"family": "schur", "configuration_key": f"schur.{schur}"})
        if pc != "auto":
            entries.append(
                {
                    "family": "preconditioner",
                    "configuration_key": f"preconditioner.{pc}",
                }
            )
    selection = dict(selection)
    selection["entries"] = entries
    required = selection.get("required_families", [])
    if not isinstance(required, list):
        raise RuntimeError("case numerical selection is incoherent")  # noqa: TRY004
    required = [name for name in required if name not in ("schur", "preconditioner")]
    if algorithm == "coupled":
        required.append("schur")
    selection["required_families"] = required
    expected["selection"] = selection
    if out_numerics != expected:
        raise RuntimeError(
            "the numerical profile changed tolerances or undeclared settings"
        )


def _validate_prepare_parameters(profile, iterations, sst_inner_budget) -> None:
    if type(profile) is not str or profile not in PROFILES:
        raise ValueError(f"unknown profile {profile!r}")
    if type(iterations) is not int or not 1 <= iterations <= MAX_ITERATIONS:
        raise ValueError("invalid BFS iteration budget")
    if type(sst_inner_budget) is not int or not (
        MIN_SST_BUDGET <= sst_inner_budget <= MAX_SST_BUDGET
    ):
        raise ValueError(
            f"positive SST budget required in [{MIN_SST_BUDGET}, {MAX_SST_BUDGET}]"
        )


def prepare_case(
    reference: Path,
    case: Path,
    profile: str,
    iterations: int,
    *,
    sst_inner_budget: int,
) -> dict:
    _validate_prepare_parameters(profile, iterations, sst_inner_budget)
    reference_path = _regular_file(reference, "reference case")
    case_path = _clean_path(case, "output case")
    _check_ancestors(case_path, "output case")
    if os.path.lexists(case_path):
        raise ValueError("output case already exists; refusing to overwrite")
    if os.path.realpath(reference_path) == os.path.realpath(case_path):
        raise ValueError("reference input must differ from configured case")
    algorithm, schur, pc, overrides = PROFILES[profile]
    reference_sha = sha(reference_path)
    reference_signature = case_physics_signature(reference_path)
    reference_setup = _read_setup(reference_path)
    record = reconfigure_bfs_reference_case(
        reference_path,
        case_path,
        algorithm=algorithm,
        schur=schur,
        preconditioner=pc,
        iterations=iterations,
    )
    try:
        if record.get("source_case_sha256") != reference_sha:
            raise RuntimeError("reference case changed while being cloned")
        with _open_case(case_path, "output case", writable=True) as handle:
            setup = _strict_setup(handle.attrs.get("case_setup_json"))
            numerics = setup.get("numerics")
            if not isinstance(numerics, dict):
                raise RuntimeError("configured case has no numerics")  # noqa: TRY004
            raw = numerics.get("raw_settings", {})
            if not isinstance(raw, dict) or not all(
                type(key) is str and type(value) is str for key, value in raw.items()
            ):
                raise RuntimeError("configured case raw_settings are incoherent")
            raw = dict(raw)
            raw["sst_transport_max_iterations"] = str(sst_inner_budget)
            raw.update(overrides)
            numerics["raw_settings"] = raw
            handle.attrs["case_setup_json"] = json.dumps(setup, allow_nan=False)
        output_signature = case_physics_signature(case_path)
        if output_signature != reference_signature:
            raise RuntimeError(
                "the numerical profile changed geometry or physical setup"
            )
        _verify_numerics_only(
            reference_setup,
            _read_setup(case_path),
            profile,
            iterations,
            sst_inner_budget,
        )
        if sha(reference_path) != reference_sha:
            raise RuntimeError("reference case changed during preparation")
    except BaseException:
        # Never leave a half-prepared variant behind as evidence.
        try:
            info = case_path.lstat()
            if stat.S_ISREG(info.st_mode):
                case_path.unlink()
        except OSError:
            pass
        raise
    record.update(
        {
            "profile": profile,
            "case_sha256": sha(case_path),
            "physics_signature_sha256": output_signature,
            "sst_inner_budget": sst_inner_budget,
            "numerical_overrides": dict(overrides),
        }
    )
    return record


def _log_lines(log: object) -> list[str]:
    if type(log) is not str:
        raise ValueError("log must be text")
    if len(log) > MAX_LOG_BYTES or "\x00" in log:
        raise ValueError("log exceeds the size bound or holds NUL bytes")
    lines = log.splitlines()
    if len(lines) > MAX_RECORDS:
        raise ValueError("log holds too many lines")
    if any(len(line) > MAX_LINE_CHARS for line in lines):
        raise ValueError("log holds an overlong line")
    return lines


def _exact_fields(line: str, prefix: str, keys: tuple[str, ...]) -> dict:
    parts = line.split(" ")
    if len(parts) != len(keys) + 1 or parts[0] != prefix:
        raise ValueError(f"malformed {prefix} record")
    fields = {}
    for piece, key in zip(parts[1:], keys, strict=True):
        name, separator, value = piece.partition("=")
        if separator != "=" or name != key or not value or "=" in value:
            raise ValueError(f"malformed {prefix} record")
        fields[key] = value
    return fields


def _int_field(fields: dict, key: str, low: int, high: int) -> int:
    token = fields[key]
    if len(token) > 16 or _INT_TOKEN.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in trace record")
    value = int(token)
    if not low <= value <= high:
        raise ValueError(f"invalid {key} in trace record")
    return value


def _flag_field(fields: dict, key: str) -> int:
    return _int_field(fields, key, 0, 1)


def _float_field(
    fields: dict,
    key: str,
    *,
    positive: bool = False,
    nonnegative: bool = True,
    allow_nonfinite: bool = False,
) -> float:
    token = fields[key]
    if allow_nonfinite and token in ("nan", "inf", "-inf"):
        return float(token)
    if len(token) > 40 or _FLOAT_TOKEN.fullmatch(token) is None:
        raise ValueError(f"invalid {key} in trace record")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {key} in trace record")
    if value == 0.0 and any(char in "123456789" for char in token):
        raise ValueError(f"underflowing {key} in trace record")
    if positive and value <= 0:
        raise ValueError(f"invalid {key} in trace record")
    if nonnegative and value < 0:
        raise ValueError(f"invalid {key} in trace record")
    return value + 0.0


_FP_KEYS = (
    "status",
    "iterations",
    "reported_residual",
    "reported_relative",
    "original_initial_l2",
    "original_true_l2",
    "original_true_relative_rhs",
    "original_true_relative_initial",
    "original_true_linf",
    "bilateral_deflation",
    "full_rank_action",
    "left_incompatible_floor",
    "projected_original_true_relative",
    "auxiliary_operator",
    "auxiliary_anchored",
    "preconditioner_anchored",
    "auxiliary_true_relative_rhs",
    "auxiliary_anchors",
    "accepted",
)
_KP_KEYS = (
    "requested_tolerance",
    "effective_tolerance",
    "status",
    "iterations",
    "reported_residual",
    "reported_relative",
    "independent_true_l2",
    "independent_true_relative_rhs",
    "independent_true_linf",
    "accepted",
)


def nested_pcd_summary(log: str) -> dict:
    """Aggregate *original-operator* nested residuals, not Krylov reports."""
    values = {"COUPLED_NESTED_PCD_FP": [], "COUPLED_NESTED_PCD_KP": []}
    anchored = []
    for line in _log_lines(log):
        prefix = line.split(" ", 1)[0]
        if prefix not in values:
            stripped = line.lstrip(" \t")
            if any(
                stripped == name or stripped.startswith((name + " ", name + "\t"))
                for name in values
            ):
                raise ValueError("unanchored PCD trace record")
            continue
        if prefix == "COUPLED_NESTED_PCD_KP":
            fields = _exact_fields(line, prefix, _KP_KEYS)
            _float_field(fields, "requested_tolerance", positive=True)
            _float_field(fields, "effective_tolerance", positive=True)
            status = _int_field(fields, "status", 0, 3)
            _int_field(fields, "iterations", 0, 100_000_000)
            for key in (
                "reported_residual",
                "reported_relative",
                "independent_true_l2",
                "independent_true_linf",
            ):
                _float_field(fields, key)
            value = _float_field(fields, "independent_true_relative_rhs")
            accepted = _flag_field(fields, "accepted")
            if accepted and status not in (0, 1):
                raise ValueError("accepted KP action with an unusable status")
            values[prefix].append((value, accepted))
            continue
        fields = _exact_fields(line, prefix, _FP_KEYS)
        status = _int_field(fields, "status", 0, 3)
        _int_field(fields, "iterations", 0, 100_000_000)
        for key in (
            "reported_residual",
            "reported_relative",
            "original_initial_l2",
            "original_true_l2",
            "original_true_relative_initial",
            "original_true_linf",
            "left_incompatible_floor",
            "auxiliary_true_relative_rhs",
        ):
            _float_field(fields, key)
        value = _float_field(fields, "original_true_relative_rhs")
        auxiliary = _float_field(fields, "auxiliary_true_relative_rhs")
        projected = _float_field(
            fields, "projected_original_true_relative", nonnegative=False
        )
        bilateral = _flag_field(fields, "bilateral_deflation")
        _flag_field(fields, "full_rank_action")
        enabled = _flag_field(fields, "auxiliary_anchored")
        preconditioner_anchored = _flag_field(fields, "preconditioner_anchored")
        anchors = _int_field(fields, "auxiliary_anchors", 0, 10**12)
        accepted = _flag_field(fields, "accepted")
        operator = fields["auxiliary_operator"]
        if operator not in _AUXILIARY_OPERATORS:
            raise ValueError("unknown auxiliary operator in Fp trace")
        if accepted and status not in (0, 1):
            raise ValueError("accepted Fp action with an unusable status")
        if bilateral == 0 and (
            projected != -1.0 or _float_field(fields, "left_incompatible_floor") != 0.0
        ):
            raise ValueError("incoherent bilateral deflation trace")
        if bilateral == 1 and projected < 0:
            raise ValueError("incoherent bilateral deflation trace")
        if enabled != (1 if operator == "anchored" else 0):
            raise ValueError("incoherent auxiliary anchoring trace")
        if enabled and not preconditioner_anchored:
            raise ValueError("incoherent auxiliary anchoring trace")
        if not preconditioner_anchored and anchors != 0:
            raise ValueError("incoherent auxiliary anchoring trace")
        if enabled and (
            anchors == 0 or (accepted and (auxiliary > 1e-8 or value >= 0.999))
        ):
            raise ValueError(
                "accepted anchored Fp action violated its independent residual gates"
            )
        anchored.append((enabled, auxiliary, anchors))
        values[prefix].append((value, accepted))
    summary = {
        mode: {
            "count": len(rows),
            "max_true_relative_rhs": max((v for v, _ in rows), default=None),
            "rejected_actions": sum(1 for _, accepted in rows if not accepted),
            "above_one_e_minus_three": sum(v > 1e-3 for v, _ in rows),
        }
        for mode, rows in values.items()
    }
    summary["fp_auxiliary_anchored"] = {
        "observations": len(anchored),
        "anchored_actions": sum(int(enabled) for enabled, _, _ in anchored),
        "max_auxiliary_true_relative_rhs": max(
            (v for enabled, v, _ in anchored if enabled), default=None
        ),
        "max_anchors": max((k for _, _, k in anchored), default=0),
        "original_residual_is_not_an_auxiliary_convergence_certificate": True,
    }
    return summary


_GLOBAL_KEYS = (
    "iteration",
    "schur",
    "method",
    "U",
    "p_continuity",
    "k",
    "omega",
    "nut_closure",
    "merit",
    "accepted",
    "v83_progress_only",
    "qualified",
)
_HILO_KEYS = (
    "iteration",
    "corrector",
    "original_csr_relative",
    "initial_face_relative",
    "final_face_relative",
    "refinements_attempted",
    "refinements_accepted",
    "true_face_converged",
    "requested_tolerance",
    "qualified_bfs",
)
_SST_END_KEYS = (
    "iteration",
    "phase",
    "committed",
    "converged",
    "iterations",
    "k_residual",
    "omega_residual",
    "k_floor_events",
    "omega_floor_events",
)


def joint_returned_residual_summary(log: str) -> dict:
    """Summarize *returned* U,p,k,omega, never promote an inner SST/pressure pass.

    This is diagnostics, not a convergence or experimental certification.
    A truncated log retains incomplete status even when some local solves pass.
    """
    entries: list[dict] = []
    inner_sst_passes = 0
    inner_sst_failures = 0
    pressure_face_converged = 0
    for line in _log_lines(log):
        prefix = line.split(" ", 1)[0]
        if prefix not in (
            "BFS_PHASE_V10",
            "PRESSURE_HILO_PRODUCTION",
            "GLOBAL_NONLINEAR_V8",
        ):
            stripped = line.lstrip(" \t")
            if any(
                stripped == name or stripped.startswith((name + " ", name + "\t"))
                for name in (
                    "BFS_PHASE_V10",
                    "PRESSURE_HILO_PRODUCTION",
                    "GLOBAL_NONLINEAR_V8",
                )
            ):
                raise ValueError("unanchored trace record")
            continue
        if prefix == "BFS_PHASE_V10":
            if "phase=SST_TRANSPORT_END" in line.split(" "):
                fields = _exact_fields(line, prefix, _SST_END_KEYS)
                if fields["phase"] != "SST_TRANSPORT_END":
                    raise ValueError("malformed BFS_PHASE_V10 record")
                _int_field(fields, "iteration", 1, 10_000_000)
                committed = _flag_field(fields, "committed")
                converged = _flag_field(fields, "converged")
                _int_field(fields, "iterations", 0, 100_000_000)
                for key in ("k_residual", "omega_residual"):
                    _float_field(fields, key, allow_nonfinite=not committed)
                _int_field(fields, "k_floor_events", 0, 10**12)
                _int_field(fields, "omega_floor_events", 0, 10**12)
                if committed and converged:
                    inner_sst_passes += 1
                else:
                    inner_sst_failures += 1
            else:
                # The other five producer phase records are validated by
                # the shared exact-form parser; they never count here.
                _parse_phase(line)
        elif prefix == "PRESSURE_HILO_PRODUCTION":
            fields = _exact_fields(line, prefix, _HILO_KEYS)
            _int_field(fields, "iteration", 1, 10_000_000)
            _int_field(fields, "corrector", 0, 1_000_000)
            _float_field(fields, "original_csr_relative")
            initial = _float_field(fields, "initial_face_relative")
            final = _float_field(fields, "final_face_relative")
            attempted = _int_field(fields, "refinements_attempted", 0, 12)
            accepted_steps = _int_field(fields, "refinements_accepted", 0, 12)
            converged = _flag_field(fields, "true_face_converged")
            tolerance = _float_field(fields, "requested_tolerance", positive=True)
            if _flag_field(fields, "qualified_bfs") != 0:
                raise ValueError("pressure trace claims BFS qualification")
            if accepted_steps > attempted:
                raise ValueError("incoherent pressure refinement trace")
            if final > initial * (1 + 1e-12) and final - initial > 1e-300:
                raise ValueError("incoherent pressure refinement trace")
            if converged and final > tolerance * (1 + 1e-12):
                raise ValueError("invalid true-face pressure evidence")
            if not converged and final <= tolerance * (1 - 1e-12):
                raise ValueError("invalid true-face pressure evidence")
            pressure_face_converged += converged
        elif prefix == "GLOBAL_NONLINEAR_V8":
            fields = _exact_fields(line, prefix, _GLOBAL_KEYS)
            iteration = _int_field(fields, "iteration", 1, 10_000_000)
            if fields["schur"] not in _SCHUR_MODELS:
                raise ValueError("unknown Schur model in nonlinear trace")
            _int_field(fields, "method", 0, 5)
            values = {
                key: _float_field(fields, key)
                for key in ("U", "p_continuity", "k", "omega", "nut_closure", "merit")
            }
            accepted = _flag_field(fields, "accepted")
            _flag_field(fields, "v83_progress_only")
            if _flag_field(fields, "qualified") != 0:
                raise ValueError("nonlinear trace claims qualification")
            # Merit also covers the unprinted global momentum component;
            # it must never hide a larger printed field residual.
            if values["merit"] + 1e-12 < max(
                values[key]
                for key in ("U", "p_continuity", "k", "omega", "nut_closure")
            ) * (1 - 1e-8):
                raise ValueError(
                    "nonlinear merit hides a larger physical field residual"
                )
            worst = max(
                ("U", "p_continuity", "k", "omega", "nut_closure"),
                key=lambda key: values[key],
            )
            entries.append(
                {
                    "iteration": iteration,
                    "fields": values,
                    "accepted": bool(accepted),
                    "qualified": False,
                    "worst_field": worst,
                }
            )
    return {
        "independent_global_observations": len(entries),
        "first_returned_state": entries[0] if entries else None,
        "last_returned_state": entries[-1] if entries else None,
        "best_observed_merit": min(
            (entry["fields"]["merit"] for entry in entries), default=None
        ),
        "global_accepted_observations": sum(entry["accepted"] for entry in entries),
        "global_qualified_observations": 0,
        "sst_inner_completed_observations": inner_sst_passes,
        "sst_inner_failed_observations": inner_sst_failures,
        "true_face_pressure_converged_observations": pressure_face_converged,
        "no_full_nonlinear_certificate_from_partial_local_solves": True,
    }


def _kill_group(proc: subprocess.Popen) -> None:
    try:
        os.killpg(proc.pid, signal.SIGKILL)
    except (ProcessLookupError, PermissionError):
        pass
    try:
        proc.wait(timeout=10)
    except subprocess.TimeoutExpired:
        proc.kill()
        proc.wait(timeout=10)


def _anchored_count(body: str, prefix: str) -> int:
    return sum(
        1
        for line in body.splitlines()
        if line == prefix or line.startswith(prefix + " ")
    )


def run_one(
    executable: Path,
    mesh: Path,
    output: Path,
    iterations: int,
    timeout_seconds: float,
    *,
    inner_trace: bool,
) -> dict:
    if type(iterations) is not int or not 1 <= iterations <= MAX_ITERATIONS:
        raise ValueError("invalid BFS iteration budget")
    if (
        type(timeout_seconds) not in (int, float)
        or not math.isfinite(timeout_seconds)
        or not 0 < timeout_seconds <= MAX_WALL_SECONDS
    ):
        raise ValueError("invalid wall-time budget")
    if type(inner_trace) is not bool:
        raise ValueError("inner_trace must be a boolean")
    mesh_path = _regular_file(mesh, "case")
    output_path = _clean_path(output, "run output")
    _check_ancestors(output_path, "run output")
    if os.path.lexists(output_path):
        raise ValueError("run output already exists; refusing to overwrite")
    parent = output_path.parent
    if str(parent) and not parent.is_dir():
        raise ValueError("run output parent directory is missing")
    try:
        executable_path = _regular_file(
            executable, "production binary", executable=True
        )
    except ValueError:
        executable_path = None
    output_path.mkdir()
    logfile = output_path / "production.log"
    descriptor = os.open(
        logfile, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644
    )
    cmd = [
        str(
            executable_path
            if executable_path is not None
            else _clean_path(executable, "production binary")
        ),
        "--mesh",
        str(mesh_path),
        "--output-dir",
        str(output_path),
        "--iterations",
        str(iterations),
        "--experimental-sst",
        "--benchmark-export",
    ]
    env = os.environ.copy()
    # Campaigns must never inherit stale numerical experiments from an
    # unrelated NACA/BFS shell. The case HDF5 is the authoritative setup.
    for name in tuple(env):
        if name.startswith("CFDX_"):
            del env[name]
    env["CFDX_BFS_STAGE_TRACE"] = "1"
    if inner_trace:
        env["CFDX_BFS_PCD_INNER_TRACE"] = "1"
    env["CFDX_SST_DIAGNOSTICS"] = "1"
    start = time.monotonic()
    status = "FAILED_TO_START"
    code = None
    log_limit_exceeded = False
    with os.fdopen(descriptor, "wb") as stream:
        if executable_path is not None:
            try:
                proc = subprocess.Popen(
                    cmd,
                    env=env,
                    stdout=stream,
                    stderr=subprocess.STDOUT,
                    start_new_session=True,
                )
            except OSError:
                proc = None
            if proc is not None:
                deadline = start + float(timeout_seconds)
                while True:
                    code = proc.poll()
                    if code is not None:
                        status = "EXIT_ZERO" if code == 0 else "FAILED"
                        break
                    try:
                        size = os.fstat(stream.fileno()).st_size
                    except OSError:
                        size = 0
                    if size > MAX_LOG_BYTES:
                        _kill_group(proc)
                        status = "FAILED"
                        code = None
                        log_limit_exceeded = True
                        break
                    remaining = deadline - time.monotonic()
                    if remaining <= 0:
                        _kill_group(proc)
                        status = "TIMEOUT_INCOMPLETE"
                        code = None
                        break
                    time.sleep(min(0.005, remaining))
    wall = round(time.monotonic() - start, 3)
    log_size = logfile.lstat().st_size
    if log_size > MAX_LOG_BYTES:
        log_limit_exceeded = True
        os.truncate(logfile, MAX_LOG_BYTES)
        if status == "EXIT_ZERO":
            status = "FAILED"
            code = None
    log_descriptor = _open_regular(logfile, "production log")
    try:
        chunks = []
        total = 0
        while total <= MAX_LOG_BYTES:
            chunk = os.read(log_descriptor, min(1024 * 1024, MAX_LOG_BYTES + 1 - total))
            if not chunk:
                break
            chunks.append(chunk)
            total += len(chunk)
    finally:
        os.close(log_descriptor)
    body = b"".join(chunks).decode("utf-8", errors="replace")
    try:
        pcd_metrics = nested_pcd_summary(body)
        pcd_parse_error = None
    except ValueError as exc:
        # A deadline can stop the process mid-output. Preserve the failed
        # experiment and its raw log, rather than losing the entire matrix.
        pcd_metrics = None
        pcd_parse_error = str(exc)
    try:
        joint_summary = joint_returned_residual_summary(body)
        joint_parse_error = None
    except ValueError as exc:
        joint_summary = None
        joint_parse_error = str(exc)
    try:
        phase_observation = classify_log(body, execution=status, exit_code=code)
    except ValueError as exc:
        phase_observation = {
            "proof_status": "NOT_QUALIFIED",
            "parse_error": str(exc),
        }
    return {
        "execution": status,
        "exit_code": code,
        "wall_seconds": wall,
        "command": cmd,
        "log": str(logfile),
        "log_sha256": sha(logfile),
        "log_limit_exceeded": log_limit_exceeded,
        "phase_observation": phase_observation,
        "nested_pcd_true_residuals": pcd_metrics,
        "returned_equations": joint_summary,
        "returned_equations_parse_error": joint_parse_error,
        "nested_pcd_trace_error": pcd_parse_error,
        "pcd_fp_nested_records": _anchored_count(body, "COUPLED_NESTED_PCD_FP"),
        "pcd_kp_nested_records": _anchored_count(body, "COUPLED_NESTED_PCD_KP"),
        "pressure_true_face_records": _anchored_count(body, "PRESSURE_HILO_PRODUCTION"),
        "sst_acceptance_gate_records": _anchored_count(body, "SST_ACCEPTANCE_GATES"),
        "status_note": (
            "No physical qualification from a single step or timeout. "
            "Use independent V8 certificate for completed runs."
        ),
    }


class _Parser(argparse.ArgumentParser):
    def error(self, message):
        raise ValueError(message)


def _canonical_int(token: str) -> int:
    if _INT_TOKEN.fullmatch(token) is None or len(token) > 16:
        raise argparse.ArgumentTypeError(f"invalid integer: {token!r}")
    return int(token)


def _canonical_float(token: str) -> float:
    if _FLOAT_TOKEN.fullmatch(token) is None or len(token) > 40:
        raise argparse.ArgumentTypeError(f"invalid number: {token!r}")
    value = float(token)
    if not math.isfinite(value):
        raise argparse.ArgumentTypeError(f"invalid number: {token!r}")
    return value


def _write_matrix(out: Path, payload: dict) -> None:
    target = out / "matrix_v11.json"
    if os.path.lexists(target):
        info = target.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
            raise ValueError("matrix output is not a regular file")
    temporary = out / f".matrix_v11.json.tmp-{os.getpid()}"
    descriptor = os.open(
        temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644
    )
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(json.dumps(payload, indent=2, allow_nan=False) + "\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, target)
    except BaseException:
        try:
            temporary.unlink()
        except OSError:
            pass
        raise


def main(argv: list[str] | None = None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print("error: invalid argument list", file=sys.stderr)
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--reference-case", type=Path, required=True)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--profiles",
        nargs="+",
        choices=tuple(PROFILES),
        default=list(PROFILES),
    )
    parser.add_argument("--outer-iterations", type=_canonical_int, default=1)
    parser.add_argument("--sst-inner-budget", type=_canonical_int, default=800)
    parser.add_argument("--wall-timeout", type=_canonical_float, default=60.0)
    parser.add_argument("--prepare-only", action="store_true")
    try:
        seen = set()
        for token in tokens:
            name = token.split("=", 1)[0]
            if name.startswith("--"):
                if name in seen:
                    raise ValueError(f"duplicate option {name}")
                seen.add(name)
        args = parser.parse_args(tokens)
        if not 1 <= args.outer_iterations <= MAX_ITERATIONS:
            raise ValueError("invalid BFS iteration budget")
        if not MIN_SST_BUDGET <= args.sst_inner_budget <= MAX_SST_BUDGET:
            raise ValueError(
                f"positive SST budget required in [{MIN_SST_BUDGET}, {MAX_SST_BUDGET}]"
            )
        if not 0 < args.wall_timeout <= MAX_WALL_SECONDS:
            raise ValueError("invalid wall-time budget")
        if len(args.profiles) != len(set(args.profiles)):
            raise ValueError("duplicate profiles would overwrite their evidence")
        reference_path = _regular_file(args.reference_case, "reference case")
        if args.prepare_only:
            binary_path = None
            binary_sha = None
            if os.path.lexists(args.binary):
                binary_path = _regular_file(args.binary, "production binary")
                binary_sha = sha(binary_path)
        else:
            binary_path = _regular_file(
                args.binary, "production binary", executable=True
            )
            binary_sha = sha(binary_path)
        out = _clean_path(args.out, "output directory")
        _check_ancestors(out, "output directory")
        if os.path.lexists(out):
            info = out.lstat()
            if (
                stat.S_ISLNK(info.st_mode)
                or not stat.S_ISDIR(info.st_mode)
                or any(out.iterdir())
            ):
                raise ValueError("output directory must be fresh (absent or empty)")
        else:
            out.mkdir(parents=True)
        (out / "cases").mkdir()
        if not args.prepare_only:
            (out / "runs").mkdir()
        reference_sha = sha(reference_path)
        physical_reference = case_physics_signature(reference_path)
        results = []
        for profile in args.profiles:
            algo, schur, pc, _ = PROFILES[profile]
            mesh = out / "cases" / (profile + ".cfdx.h5")
            prepared = prepare_case(
                reference_path,
                mesh,
                profile,
                args.outer_iterations,
                sst_inner_budget=args.sst_inner_budget,
            )
            result = {
                "profile": profile,
                "prepared": prepared,
                "physical_reference_sha256": physical_reference,
                "physical_qualification": "NOT_QUALIFIED",
            }
            if args.prepare_only:
                result["execution"] = "PREPARED_NOT_RUN"
            else:
                output = out / "runs" / profile
                result.update(
                    run_one(
                        binary_path,
                        mesh,
                        output,
                        args.outer_iterations,
                        args.wall_timeout,
                        inner_trace=profile.startswith("pcd_"),
                    )
                )
                result["v8_nonlinear_gate"] = validate_bfs_evidence(
                    output,
                    result["exit_code"],
                    algorithm=algo,
                    schur=schur,
                    preconditioner=pc,
                    case_sha256=prepared["case_sha256"],
                    case_path=mesh,
                )
                result["physical_qualification"] = (
                    "NOT_QUALIFIED_EXPERIMENTAL_VALIDATION_PENDING"
                )
            if sha(reference_path) != reference_sha:
                raise RuntimeError("reference case changed during the matrix")
            if binary_path is not None and sha(binary_path) != binary_sha:
                raise RuntimeError("production binary changed during the matrix")
            results.append(result)
            _write_matrix(
                out,
                {
                    "schema": "CFDX-BFS-V11-NUMERICAL-AB/v1",
                    "reference_case_sha256": reference_sha,
                    "reference_physical_signature_sha256": physical_reference,
                    "binary_sha256": binary_sha,
                    "all_tolerances_unchanged": True,
                    "physical_qualification": "NOT_QUALIFIED",
                    "results": results,
                },
            )
            print(
                f"BFS_V11 {profile}: {result.get('execution', 'NOT_RUN')}",
                flush=True,
            )
    except (ValueError, OSError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    # Even a completed algebraic experiment is not a NASA comparison.
    if args.prepare_only:
        return 0
    return (
        0
        if all(
            result.get("v8_nonlinear_gate", {}).get("nonlinear_v8_proven") is True
            for result in results
        )
        else 2
    )


if __name__ == "__main__":
    sys.exit(main())
