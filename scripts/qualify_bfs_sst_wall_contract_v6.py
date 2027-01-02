"""Fail-closed BFS pressure/SST/wall-function comparability preflight.

Never treat a converged pressure *substep* as a converged RANS simulation.
OpenFOAM's reference wall functions are not interchangeable with CFDX's
experimental fixed-k/wall-omega-factor boundary treatment.  Native CFDX
wall CSV and the independent three-grid physical oracles are still required.

Inputs are accepted only in their exact producer forms, anything else
fails closed instead of being coerced, defaulted or silently dropped:

- the native case JSON embedded in HDF5 (``case_setup_json``) follows
  ``src/cfdx/python/cfdx/io/schema.py``: known boundary types, unique
  patch names, exactly one k and one omega SST condition per wall with
  a known type, ``raw_settings`` string pairs, and the raw values the
  production solver itself accepts (``sst_wall_omega_factor`` exactly
  "6" or "60", ``sst_molecular_wall_diffusion`` exactly "true"/"false");
- a ``PRESSURE_HILO_PHYSICAL_FLUX`` log record is the exact line
  ``steady_incompressible_solver.h`` emits (fixed field order, doubles
  in ``std::scientific << std::setprecision(16)`` form,
  ``accepted_iteration=0``); the marker cited anywhere else, a duplicate
  field, an underflowing/negative/noncanonical token or a malformed
  record is an error, never a skipped line;
- the convergence certificate has no producer in this repository, so
  its contract is exactly ``{"converged": <bool>}``.

Files are read bounded, regular and non-symlink (never blocking on a
FIFO); the report is written atomically and never overwrites an input
or follows a symlink.  The gate always exits 2: BLOCKED on success,
error otherwise; it is not a preflight which may exit green.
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

REFERENCE = {
    "source": "OpenFOAM 2606 backwardFacingStep2D / Driver-Seegmiller",
    "url": "https://doc.openfoam.com/2606/examples/verification-validation/turbulent/backward-facing-step/",
    "h_m": 0.0127,
    "u_inlet_m_s": 44.2,
    "re_h": 36000,
    "reattachment_x_over_h": 6.26,
    "reattachment_uncertainty_absolute": 0.10,
    "openfoam_wall_nut": "nutUSpaldingWallFunction",
    "openfoam_wall_k": "kqRWallFunction",
    "openfoam_wall_omega": "omegaWallFunction",
}

MAX_CASE_JSON_BYTES = 16 * 1024 * 1024
MAX_LOG_BYTES = 64 * 1024 * 1024
MAX_CONVERGENCE_BYTES = 1024 * 1024
MAX_PATH_CHARS = 4096
MAX_BOUNDARIES = 100_000
MAX_RAW_SETTINGS = 100_000
MAX_PRESSURE_RECORDS = 1_000_000
MAX_COUNT = 10_000_000

_BOUNDARY_TYPES = frozenset(
    {
        "wall",
        "inlet",
        "outlet",
        "pressure_outlet",
        "symmetry",
        "periodic",
        "interface",
        "empty",
        "internal",
        "unknown",
    }
)
# SSTScalarBoundaryType minus "unknown": an unmapped wall treatment is
# not evidence about the SST contract.
_SST_TYPES = frozenset(
    {"fixed_value", "zero_gradient", "wall_k_zero", "wall_kq_r", "wall_omega_sst"}
)
_MOMENTUM_SCHEMES = frozenset({"first_order", "second_order_upwind", "MUSCL"})
_PRESSURE_MARKER = "PRESSURE_HILO_PHYSICAL_FLUX"
_PRESSURE_FIELDS = (
    "iteration",
    "corrector",
    "exact_relative",
    "stored_fp64_relative",
    "alpha_p",
    "physical_pressure_low_max",
    "accepted_iteration",
)
_MARKER_TOKEN = re.compile(rf"(?<![A-Za-z0-9_]){_PRESSURE_MARKER}(?![A-Za-z0-9_])")
# std::scientific << std::setprecision(16): one digit, point, sixteen
# digits, signed exponent of at least two digits.  No plus sign, no
# underscores, no ".5", no short exponent ever reaches float().
_SCIENTIFIC = re.compile(r"-?[0-9]\.[0-9]{16}e[+-][0-9]{2,}\Z")
_COUNT = re.compile(r"(?:0|[1-9][0-9]*)\Z")


class BFSWallContractError(ValueError):
    pass


def _clean_path(value: object, label: str) -> Path:
    if isinstance(value, Path):
        value = str(value)
    if type(value) is not str or not value or len(value) > MAX_PATH_CHARS:
        raise BFSWallContractError(f"{label}: invalid path")
    if any(ord(char) < 32 or ord(char) == 127 for char in value):
        raise BFSWallContractError(f"{label}: invalid path")
    return Path(value)


def _open_regular(path: Path, label: str) -> int:
    """Open one regular non-symlink file; never block on a FIFO."""
    try:
        descriptor = os.open(
            path, os.O_RDONLY | os.O_NOFOLLOW | getattr(os, "O_NONBLOCK", 0)
        )
    except OSError as exc:
        raise BFSWallContractError(
            f"{label} is missing, unreadable or a symlink: {path}"
        ) from exc
    try:
        info = os.fstat(descriptor)
    except OSError as exc:
        os.close(descriptor)
        raise BFSWallContractError(f"{label} is not accessible: {path}") from exc
    if not stat.S_ISREG(info.st_mode):
        os.close(descriptor)
        raise BFSWallContractError(f"{label} must be a regular file: {path}")
    return descriptor


def _read_bytes(path: Path, label: str, cap: int) -> bytes:
    descriptor = _open_regular(path, label)
    chunks = []
    total = 0
    try:
        if os.fstat(descriptor).st_size > cap:
            raise BFSWallContractError(f"{label} exceeds the {cap}-byte size bound")
        while True:
            chunk = os.read(descriptor, min(1024 * 1024, cap + 1 - total))
            if not chunk:
                break
            total += len(chunk)
            if total > cap:
                raise BFSWallContractError(f"{label} exceeds the size bound")
            chunks.append(chunk)
    finally:
        os.close(descriptor)
    return b"".join(chunks)


def _decode(data: bytes, label: str) -> str:
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise BFSWallContractError(f"{label} is not UTF-8 text") from exc
    if text.startswith("\ufeff"):
        raise BFSWallContractError(f"{label} must not carry a byte-order mark")
    return text


def _strict_json(text: str, label: str) -> Any:
    def pairs(items: list) -> dict:
        result = {}
        for key, value in items:
            if key in result:
                raise BFSWallContractError(f"{label}: duplicate JSON key {key!r}")
            result[key] = value
        return result

    def constant(name: str) -> Any:
        raise BFSWallContractError(f"{label}: non-JSON constant {name}")

    try:
        return json.loads(text, object_pairs_hook=pairs, parse_constant=constant)
    except BFSWallContractError:
        raise
    except (ValueError, RecursionError) as exc:
        raise BFSWallContractError(f"{label}: invalid JSON: {exc}") from exc


def load_case(hdf5_path: Path) -> dict[str, Any]:
    path = _clean_path(hdf5_path, "case HDF5")
    try:
        import h5py  # type: ignore[import-not-found]
    except ImportError as exc:
        raise BFSWallContractError("h5py is required to load the native case") from exc
    descriptor = _open_regular(path, "case HDF5")
    try:
        with os.fdopen(descriptor, "rb") as stream, h5py.File(stream, mode="r") as hdf5:
            raw = hdf5.attrs.get("case_setup_json")
    except BFSWallContractError:
        raise
    except (OSError, ValueError, KeyError, TypeError, RuntimeError) as exc:
        raise BFSWallContractError(f"cannot load case metadata: {exc}") from exc
    if not isinstance(raw, (str, bytes)):
        raise BFSWallContractError("missing case_setup_json in native HDF5")
    if len(raw) > MAX_CASE_JSON_BYTES:
        raise BFSWallContractError("case_setup_json exceeds the size bound")
    text = _decode(raw, "case_setup_json") if isinstance(raw, bytes) else raw
    if text.startswith("\ufeff"):
        raise BFSWallContractError("case_setup_json must not carry a byte-order mark")
    case = _strict_json(text, "case_setup_json")
    if not isinstance(case, dict):
        raise BFSWallContractError("invalid case object")
    return case


def _validate_sst_conditions(boundary: dict, *, wall: bool) -> dict:
    conditions = boundary.get("sst_scalar_conditions", [] if not wall else None)
    if not isinstance(conditions, list):
        raise BFSWallContractError("invalid sst_scalar_conditions")
    methods = {}
    for entry in conditions:
        if not isinstance(entry, dict) or not set(entry) <= {"field", "type", "value"}:
            raise BFSWallContractError("invalid SST scalar boundary condition")
        field = entry.get("field")
        kind = entry.get("type")
        if field not in ("k", "omega") or kind not in _SST_TYPES:
            raise BFSWallContractError("unknown SST scalar boundary condition")
        if field in methods:
            raise BFSWallContractError("duplicate SST scalar boundary condition")
        if "value" in entry:
            value = entry["value"]
            if type(value) not in (int, float) or not math.isfinite(value) or value < 0:
                raise BFSWallContractError("invalid SST scalar boundary value")
        methods[field] = kind
    if wall and set(methods) != {"k", "omega"}:
        raise BFSWallContractError(
            "wall patch must carry exactly one k and one omega SST condition"
        )
    return methods


def _validate_case(case: dict) -> tuple[dict, dict, dict]:
    if not all(type(key) is str for key in case):
        raise BFSWallContractError("invalid case JSON")
    if case.get("turbulence_model") != "k_omega_sst":
        raise BFSWallContractError("case is not a k_omega_sst SST case")
    boundaries = case.get("boundary_conditions")
    numerics = case.get("numerics")
    if not isinstance(boundaries, list) or not isinstance(numerics, dict):
        raise BFSWallContractError("missing native boundary/numerical contracts")
    if len(boundaries) > MAX_BOUNDARIES:
        raise BFSWallContractError("invalid boundary_conditions")
    if numerics.get("momentum_scheme") not in _MOMENTUM_SCHEMES:
        raise BFSWallContractError("unknown momentum_scheme")
    raw = numerics.get("raw_settings", {})
    if not isinstance(raw, dict) or len(raw) > MAX_RAW_SETTINGS:
        raise BFSWallContractError("invalid raw numerical settings")
    for key, value in raw.items():
        if (
            type(key) is not str
            or type(value) is not str
            or len(key) > MAX_PATH_CHARS
            or len(value) > MAX_PATH_CHARS
        ):
            raise BFSWallContractError("raw_settings must be string pairs")
    if raw.get("sst_wall_omega_factor", "6") not in ("6", "60"):
        raise BFSWallContractError("sst_wall_omega_factor must be 6 or 60")
    if raw.get("sst_molecular_wall_diffusion", "false") not in ("true", "false"):
        raise BFSWallContractError("sst_molecular_wall_diffusion must be true or false")
    sst_methods = {}
    seen_names = set()
    for boundary in boundaries:
        if not isinstance(boundary, dict) or not all(
            type(key) is str for key in boundary
        ):
            raise BFSWallContractError("invalid boundary condition")
        kind = boundary.get("type")
        if kind not in _BOUNDARY_TYPES:
            raise BFSWallContractError("unknown boundary condition type")
        name = boundary.get("patch_name", "")
        if (
            type(name) is not str
            or len(name) > MAX_PATH_CHARS
            or any(ord(char) < 32 or ord(char) == 127 for char in name)
        ):
            raise BFSWallContractError("invalid patch_name")
        if name:
            if name in seen_names:
                raise BFSWallContractError("duplicate patch_name")
            seen_names.add(name)
        methods = _validate_sst_conditions(boundary, wall=kind == "wall")
        if kind == "wall":
            if not name:
                raise BFSWallContractError("wall patch without a patch_name")
            sst_methods[name] = methods
    if not sst_methods:
        raise BFSWallContractError("no explicit solid wall patches")
    return numerics, raw, sst_methods


def _count(token: str, field: str, minimum: int) -> int:
    if len(token) > 19 or _COUNT.fullmatch(token) is None:
        raise BFSWallContractError(f"malformed physical pressure record: {field}")
    value = int(token)
    if not minimum <= value <= MAX_COUNT:
        raise BFSWallContractError(f"physical pressure record out of range: {field}")
    return value


def _scientific(token: str, field: str) -> float:
    if len(token) > 64 or _SCIENTIFIC.fullmatch(token) is None:
        raise BFSWallContractError(f"malformed physical pressure record: {field}")
    value = float(token)
    mantissa = token.lstrip("-").split("e", 1)[0]
    if not math.isfinite(value) or (
        value == 0.0 and any(char in "123456789" for char in mantissa)
    ):
        raise BFSWallContractError(f"nonfinite physical pressure record: {field}")
    return value


def _pressure_records(log: str) -> list:
    if type(log) is not str or len(log) > MAX_LOG_BYTES:
        raise BFSWallContractError("invalid run log")
    if any(
        (ord(char) < 32 and char not in "\t\r\n") or ord(char) == 127 for char in log
    ) or "\r" in log.replace("\r\n", ""):
        raise BFSWallContractError("run log contains control characters")
    records = []
    for line in log.splitlines():
        if _MARKER_TOKEN.search(line) is None:
            continue
        parts = line.split(" ")
        if len(parts) != len(_PRESSURE_FIELDS) + 1 or parts[0] != _PRESSURE_MARKER:
            raise BFSWallContractError("malformed physical pressure record")
        fields = {}
        for token, name in zip(parts[1:], _PRESSURE_FIELDS, strict=True):
            key, separator, value = token.partition("=")
            if separator != "=" or key != name or not value or "=" in value:
                raise BFSWallContractError("malformed physical pressure record")
            fields[name] = value
        _count(fields["iteration"], "iteration", 1)
        _count(fields["corrector"], "corrector", 0)
        if fields["accepted_iteration"] != "0":
            raise BFSWallContractError(
                "physical pressure record cannot claim an accepted iteration"
            )
        values = {}
        for name in (
            "exact_relative",
            "stored_fp64_relative",
            "physical_pressure_low_max",
        ):
            if fields[name].startswith("-"):
                raise BFSWallContractError(f"negative physical pressure record: {name}")
            values[name] = _scientific(fields[name], name)
        alpha_p = _scientific(fields["alpha_p"], "alpha_p")
        if not 0 < alpha_p <= 1:
            raise BFSWallContractError("physical pressure record alpha_p out of range")
        if len(records) >= MAX_PRESSURE_RECORDS:
            raise BFSWallContractError("too many physical pressure records")
        records.append(
            {
                "exact_relative": values["exact_relative"],
                "stored_fp64_relative": values["stored_fp64_relative"],
                "substep_pass": values["exact_relative"] <= 1e-11
                and values["stored_fp64_relative"] <= 1e-11,
            }
        )
    return records


def inspect(case: dict[str, Any], log: str = "", convergence: Any = None) -> dict:
    if not isinstance(case, dict):
        raise BFSWallContractError("invalid case JSON")
    numerics, raw, sst_methods = _validate_case(case)
    config = {
        "wall_omega_factor": raw.get("sst_wall_omega_factor", "6"),
        "sst_molecular_wall_diffusion": raw.get(
            "sst_molecular_wall_diffusion", "false"
        ),
        "momentum_scheme": numerics["momentum_scheme"],
        "turbulence_model": case["turbulence_model"],
        "sst_boundary_methods": sst_methods,
    }
    # The names in a native CFDX case describe its own experimental BCs,
    # NOT an implemented OpenFOAM wall-function contract. No string alias
    # or nominal omega factor constitutes an equivalence proof.
    equivalent_wall_functions = False
    reasons = [
        (
            "CFDX does not provide verified equivalents of OpenFOAM "
            "nutUSpaldingWallFunction/kqRWallFunction/omegaWallFunction for this case"
        )
    ]
    if raw.get("sst_molecular_wall_diffusion", "false") != "true":
        reasons.append("molecular near-wall diffusion path is legacy/disabled")
    if numerics["momentum_scheme"] == "first_order":
        reasons.append("convection is first order rather than independently qualified")
    pressure_records = _pressure_records(log)
    if convergence is not None and (
        not isinstance(convergence, dict)
        or set(convergence) != {"converged"}
        or type(convergence["converged"]) is not bool
    ):
        raise BFSWallContractError("invalid convergence certificate")
    nonlinear_converged = convergence is not None and convergence["converged"] is True
    pressure_substeps_pass = bool(pressure_records) and all(
        r["substep_pass"] for r in pressure_records
    )
    # Independent quantitative evidence must exist; even if the solver
    # reports converged, this audit cannot silently certify wall comparability.
    return {
        "case_id": "TH-03-BFS",
        "qualification_status": "BLOCKED_MODEL_AND_PHYSICAL_EVIDENCE",
        "reference": dict(REFERENCE),
        "cfdx_wall_contract": config,
        "pressure_substep_records": pressure_records,
        "pressure_substeps_pass_original_1e_11": pressure_substeps_pass,
        "solver_nonlinear_converged": nonlinear_converged,
        "openfoam_wall_functions_equivalent": equivalent_wall_functions,
        "physical_qualification": False,
        "reattachment_qualified": False,
        "wall_yplus_qualified": False,
        "wall_cf_qualified": False,
        "velocity_profiles_qualified": False,
        "reasons": reasons
        + [
            "need accepted converged momentum, continuity, SST k/omega budgets",
            "need actual native wall-face y+/Cf and independent velocity profiles",
            "need wall-model equivalence or a separately validated resolved-wall comparison",
            "need mesh sensitivity and physical/experimental references",
        ],
        "available_next_oracles": [
            "scripts/audit_th03_wall_resolution.py",
            "scripts/extract_th03_wall_diagnostics.py",
            "scripts/qualify_thermohydraulic_benchmarks.py",
        ],
    }


def _check_output(path: Path, inputs: list[Path]) -> None:
    if os.path.abspath(path) in {os.path.abspath(item) for item in inputs}:
        raise BFSWallContractError("output must not overwrite an input file")
    ancestor = path.parent
    while True:
        try:
            info = ancestor.lstat()
        except FileNotFoundError:
            if ancestor.parent == ancestor:
                break
            ancestor = ancestor.parent
            continue
        except OSError as exc:
            raise BFSWallContractError("output ancestor is not accessible") from exc
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISDIR(info.st_mode):
            raise BFSWallContractError("output ancestors must be real directories")
        break
    if os.path.lexists(path):
        info = path.lstat()
        if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
            raise BFSWallContractError("output must be a regular file, not a link")
        for item in inputs:
            try:
                other = item.lstat()
            except OSError:
                continue
            if (info.st_dev, info.st_ino) == (other.st_dev, other.st_ino):
                raise BFSWallContractError("output must not overwrite an input file")


def _write_output(path: Path, inputs: list[Path], report: dict) -> None:
    _check_output(path, inputs)
    path.parent.mkdir(parents=True, exist_ok=True)
    _check_output(path, inputs)
    payload = json.dumps(report, indent=2, allow_nan=False) + "\n"
    temporary = path.parent / f".{path.name}.tmp-{os.getpid()}"
    descriptor = os.open(
        temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644
    )
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        _check_output(path, inputs)
        os.replace(temporary, path)
    except BaseException:
        try:
            temporary.unlink()
        except OSError:
            pass
        raise


def main(argv=None) -> int:
    if argv is not None and (
        type(argv) not in (list, tuple) or not all(type(item) is str for item in argv)
    ):
        print(
            "qualify_bfs_sst_wall_contract_v6: invalid argument list", file=sys.stderr
        )
        return 2
    tokens = list(sys.argv[1:] if argv is None else argv)
    seen = set()
    for token in tokens:
        name = token.split("=", 1)[0]
        if name.startswith("--"):
            if name in seen:
                print(
                    f"qualify_bfs_sst_wall_contract_v6: duplicate option {name}",
                    file=sys.stderr,
                )
                return 2
            seen.add(name)
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--case-hdf5", required=True)
    parser.add_argument("--run-log")
    parser.add_argument("--convergence-json")
    parser.add_argument("--output", required=True)
    args = parser.parse_args(tokens)
    try:
        case_path = _clean_path(args.case_hdf5, "case HDF5")
        output_path = _clean_path(args.output, "output")
        log_path = _clean_path(args.run_log, "run log") if args.run_log else None
        convergence_path = (
            _clean_path(args.convergence_json, "convergence JSON")
            if args.convergence_json
            else None
        )
        inputs = [case_path]
        if log_path is not None:
            inputs.append(log_path)
        if convergence_path is not None:
            inputs.append(convergence_path)
        _check_output(output_path, inputs)
        case = load_case(case_path)
        log = (
            _decode(_read_bytes(log_path, "run log", MAX_LOG_BYTES), "run log")
            if log_path is not None
            else ""
        )
        convergence = (
            _strict_json(
                _decode(
                    _read_bytes(
                        convergence_path, "convergence JSON", MAX_CONVERGENCE_BYTES
                    ),
                    "convergence JSON",
                ),
                "convergence JSON",
            )
            if convergence_path is not None
            else None
        )
        result = inspect(case, log, convergence)
        _write_output(output_path, inputs, result)
    except (BFSWallContractError, OSError, ValueError) as exc:
        print(f"BFS wall/SST gate ERROR: {exc}", file=sys.stderr)
        return 2
    print(
        "BFS wall/SST: model non-equivalence and missing physical qualification; BLOCKED"
    )
    # This is a certification gate, not a preflight which may exit green.
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
