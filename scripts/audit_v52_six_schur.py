"""Strict same-A,b,x0 review of six *production 4N* coupled Schur attempts.

The 4N Picard saddle operator is a preconditioning reference; it is NOT the
6N Jacobian of F_phys(U,p,k,omega). This tool can never certify a BFS run.
Build the input with scripts/run_bfs_six_schur_v37.py using both
--capture-original-operator and --fingerprint-operator-v40 on <=1500 cells.

Producer contracts: the exact V37 campaign JSON (format, source kind, six
cases/results, typed execution/exit-code pairs, capture and fingerprint
summaries coherent with the per-run records) and the production log records
(exact ``BFS_PHASE_V10 ... COUPLED_LINEAR_END`` and
``COUPLED_BLOCK_TRUE_RESIDUAL_V16`` field order, canonical C++ numbers,
actual Krylov/preconditioner/Schur as requested, residual arithmetic
coherent, fingerprint in the log identical to the campaign capture).
Anything else -- coerced truthy values, a ``None`` physical hash credited as
identical, a substituted preconditioner, contradictory summaries, aliased
evidence files -- fails closed instead of being reinterpreted or credited.
Output schema /2 distinguishes the campaign's reported nonlinear flag from
the independently revalidated persisted returned-state software certificate.
/1 reports must be regenerated from their original evidence. The software
claim requires the byte digests originally stored in the V37 returned-state
proof; older V37 records without them retain the reported flag but cannot be
promoted. Neither schema is a physical qualification.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import os
import re
import stat
import struct
import sys
import tempfile
from pathlib import Path

from bfs_schur_fingerprint_v40 import (
    compare_six_fingerprints,
    parse_fingerprint,
    valid_fingerprint_capture,
)
from generate_th03_bfs_case import SCHUR_MODELS
from qualify_bfs_schur_evidence import (
    _MAX_CONVERGENCE_BYTES,
    _MAX_EXECUTION_BYTES,
    validate_bfs_evidence,
)
from run_bfs_six_schur_v37 import physical_input_identity

_CAMPAIGN_FORMAT = "CFDX-BFS-SIX-SCHUR-COMMON-INPUT/V37"
_PRECONDITIONER = "coupled_block_schur"
_SOURCE_KINDS = frozenset(
    {"GENERATED_UNIFORM_INLET_DEBUG_NOT_NASA", "EXTERNAL_REFERENCE_UNQUALIFIED"}
)
_SHA256 = re.compile(r"[0-9a-f]{64}")
_MAX_CAMPAIGN_BYTES = 16 * 1024**2
_MAX_LOG_BYTES = 2 * 1024**3
_MAX_PATH_CHARS = 4096
# Forensic V16 capture is limited to 1500 cells by the producer.
_MAX_CAPTURE_CELLS = 1500
_MISSING = object()

# Canonical C++ stream numbers for the non-negative quantities in these
# records: no sign, no underscores, no leading zeros, exponent always signed
# with at least two digits. inf/nan never match.
_NUMBER = re.compile(r"(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:e[+-][0-9]{2,})?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
# V16 values print with at least six significant digits, so producer
# arithmetic rechecked from the printed operands agrees to ~1.5e-5
# relative; 3e-5 leaves margin without hiding a forged ratio.
_ROUNDING_RTOL = 3e-5

_RESIDUAL_MARKER = "COUPLED_BLOCK_TRUE_RESIDUAL_V16"
_RESIDUAL_FIELDS = (
    "momentum_l2",
    "momentum_rhs_l2",
    "momentum_relative_block",
    "momentum_worst_row",
    "momentum_linf",
    "continuity_l2",
    "continuity_rhs_l2",
    "continuity_relative_block",
    "continuity_worst_row",
    "continuity_linf",
    "momentum_squared_defect_fraction",
    "full_relative",
    "krylov_status",
    "iterations",
)
_LINEAR = re.compile(
    r"BFS_PHASE_V10 iteration=(?P<iteration>0|[1-9][0-9]*) "
    r"phase=COUPLED_LINEAR_END status=(?P<status>0|[1-9][0-9]*) "
    r"iterations=(?P<iterations>0|[1-9][0-9]*) "
    r"true_relative=(?P<true_relative>[^ ]+) "
    r"actual_krylov=(?P<actual_krylov>[a-z0-9_]+) "
    r"actual_preconditioner=(?P<actual_preconditioner>[a-z0-9_]+) "
    r"resolved_schur=(?P<resolved_schur>[a-z0-9_]+)"
)


def _number(token: str, field: str) -> float:
    if len(token) > 64 or _NUMBER.fullmatch(token) is None:
        raise ValueError(f"invalid numeric evidence: {field}")
    value = float(token)
    mantissa = token.split("e", 1)[0]
    if not math.isfinite(value) or (
        value == 0.0 and any(char in "123456789" for char in mantissa)
    ):
        raise ValueError(f"invalid numeric evidence: {field}")
    return value


def _integer(token: str, field: str) -> int:
    if len(token) > 19 or _INTEGER.fullmatch(token) is None:
        raise ValueError(f"invalid numeric evidence: {field}")
    return int(token)


def _close(actual: float, expected: float) -> bool:
    return math.isfinite(expected) and abs(actual - expected) <= _ROUNDING_RTOL * max(
        actual, expected
    )


def _open_regular(path: Path, label: str) -> tuple[int, os.stat_result]:
    """Open a regular file without following a final symlink."""
    try:
        fd = os.open(
            path,
            os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0),
        )
    except OSError as exc:
        raise ValueError(f"missing or unreadable {label}: {path}") from exc
    info = os.fstat(fd)
    if not stat.S_ISREG(info.st_mode):
        os.close(fd)
        raise ValueError(f"not a regular file {label}: {path}")
    return fd, info


def _path(value: object, label: str) -> Path:
    if (
        not isinstance(value, str)
        or not value
        or len(value) > _MAX_PATH_CHARS
        or "\x00" in value
    ):
        raise ValueError(f"invalid {label} path")
    return Path(value)


def _hash_file(path: Path, label: str, seen: set, max_bytes: int | None = None) -> str:
    fd, info = _open_regular(path, label)
    identity = (info.st_dev, info.st_ino)
    if identity in seen:
        os.close(fd)
        raise ValueError(f"aliased evidence file: {label}")
    seen.add(identity)
    digest = hashlib.sha256()
    size = 0
    with os.fdopen(fd, "rb") as stream:
        if max_bytes is not None and info.st_size > max_bytes:
            raise ValueError(f"{label} exceeds audit size bound")
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            size += len(chunk)
            if max_bytes is not None and size > max_bytes:
                raise ValueError(f"{label} exceeds audit size bound")
            digest.update(chunk)
    return digest.hexdigest()


def file_sha256(path: str | Path) -> str:
    return _hash_file(Path(path), "file", set())


def _read_log(path: Path, expected_sha256: str, method: str, seen: set) -> str:
    fd, info = _open_regular(path, f"log {method}")
    identity = (info.st_dev, info.st_ino)
    if identity in seen:
        os.close(fd)
        raise ValueError(f"aliased evidence file: log {method}")
    seen.add(identity)
    if info.st_size > _MAX_LOG_BYTES:
        os.close(fd)
        raise ValueError(f"log exceeds the size cap: {method}")
    with os.fdopen(fd, "rb") as stream:
        payload = stream.read(_MAX_LOG_BYTES + 1)
    if len(payload) > _MAX_LOG_BYTES:
        raise ValueError(f"log exceeds the size cap: {method}")
    # Hash and parse the same snapshot: no hash/read race.
    if hashlib.sha256(payload).hexdigest() != expected_sha256:
        raise ValueError(f"missing or mutated execution log: {method}")
    text = payload.decode("utf-8", errors="replace")
    if "\x00" in text:
        raise ValueError(f"log contains NUL bytes: {method}")
    return text


def _validate_residual(line: str, rows: int, method: str) -> dict:
    tokens = line.split(" ")
    if len(tokens) != len(_RESIDUAL_FIELDS) + 1 or tokens[0] != _RESIDUAL_MARKER:
        raise ValueError(f"incomplete {_RESIDUAL_MARKER} evidence: {method}")
    fields = {}
    for token, name in zip(tokens[1:], _RESIDUAL_FIELDS, strict=True):
        key, separator, value = token.partition("=")
        if separator != "=" or key != name or not value:
            raise ValueError(f"incomplete {_RESIDUAL_MARKER} evidence: {method}")
        fields[name] = value
    numbers = {
        name: _number(fields[name], name)
        for name in _RESIDUAL_FIELDS
        if name
        not in (
            "momentum_worst_row",
            "continuity_worst_row",
            "krylov_status",
            "iterations",
        )
    }
    worst = {
        "momentum": _integer(fields["momentum_worst_row"], "momentum_worst_row"),
        "continuity": _integer(fields["continuity_worst_row"], "continuity_worst_row"),
    }
    status = _integer(fields["krylov_status"], "krylov_status")
    iterations = _integer(fields["iterations"], "iterations")
    if status > 3:
        raise ValueError(f"V16 residual evidence is incoherent: {method}")
    velocity_rows = 3 * rows // 4
    for prefix, block_rows in (
        ("momentum", velocity_rows),
        ("continuity", rows // 4),
    ):
        l2 = numbers[f"{prefix}_l2"]
        linf = numbers[f"{prefix}_linf"]
        if (linf == 0.0) != (l2 == 0.0) or linf > l2 * (1.0 + _ROUNDING_RTOL):
            raise ValueError(f"V16 residual evidence is incoherent: {method}")
        if linf > 0.0 and l2 > math.sqrt(block_rows) * linf * (1.0 + _ROUNDING_RTOL):
            raise ValueError(f"V16 residual evidence is incoherent: {method}")
        # worst_row starts at 0 and only moves on a strict improvement, so a
        # zero block reports row 0 even for the continuity block.
        if linf == 0.0:
            coherent = worst[prefix] == 0
        elif prefix == "momentum":
            coherent = worst[prefix] < velocity_rows
        else:
            coherent = velocity_rows <= worst[prefix] < rows
        if not coherent:
            raise ValueError(f"V16 residual evidence is incoherent: {method}")
    global_l2 = math.hypot(numbers["momentum_l2"], numbers["continuity_l2"])
    global_rhs = math.hypot(numbers["momentum_rhs_l2"], numbers["continuity_rhs_l2"])
    fraction = numbers["momentum_squared_defect_fraction"]
    if (
        fraction > 1.0
        or not _close(
            numbers["momentum_relative_block"],
            numbers["momentum_l2"]
            / (numbers["momentum_rhs_l2"] if numbers["momentum_rhs_l2"] > 0 else 1.0),
        )
        or not _close(
            numbers["continuity_relative_block"],
            numbers["continuity_l2"]
            / (
                numbers["continuity_rhs_l2"]
                if numbers["continuity_rhs_l2"] > 0
                else 1.0
            ),
        )
        or not _close(
            fraction,
            (numbers["momentum_l2"] / global_l2) ** 2 if global_l2 > 0 else 0.0,
        )
        or not _close(
            numbers["full_relative"],
            global_l2 / (global_rhs if global_rhs > 0 else 1.0),
        )
    ):
        raise ValueError(f"V16 residual evidence is incoherent: {method}")
    return {
        "full_relative": numbers["full_relative"],
        "krylov_status": status,
        "iterations": iterations,
    }


def _parse_log(text: str, method: str, rows: int) -> tuple[dict | None, dict | None]:
    """Return the single frozen linear observation and its V16 residual."""
    linear = None
    residual = None
    for line in text.split("\n"):
        if "COUPLED_LINEAR_END" in line:
            match = _LINEAR.fullmatch(line)
            if match is None:
                raise ValueError(f"malformed frozen 4N Krylov record: {method}")
            if linear is not None:
                raise ValueError(f"multiple frozen 4N Krylov observations: {method}")
            groups = match.groupdict()
            status = _integer(groups["status"], "status")
            if (
                _integer(groups["iteration"], "iteration") < 1
                or status > 3
                or groups["actual_krylov"] != "fgmres"
                or groups["actual_preconditioner"] != _PRECONDITIONER
                or groups["resolved_schur"] != method
            ):
                raise ValueError(
                    f"silently substituted Schur method: {method} => "
                    f"{groups['resolved_schur']} "
                    f"({groups['actual_krylov']}/{groups['actual_preconditioner']})"
                )
            linear = {
                "status": status,
                "iterations": _integer(groups["iterations"], "iterations"),
                "true_relative": _number(groups["true_relative"], "true_relative"),
            }
        if _RESIDUAL_MARKER in line:
            if residual is not None:
                raise ValueError(f"multiple frozen 4N residual observations: {method}")
            residual = _validate_residual(line, rows, method)
    if linear is not None:
        # The V16 residual is printed whenever the Krylov attempt did not
        # converge (or the matrix summary is on); a failed attempt without
        # it, or one disagreeing with the linear record, is incoherent.
        if linear["status"] != 0 and residual is None:
            raise ValueError(f"failed 4N attempt without V16 residual: {method}")
        if residual is not None and (
            residual["iterations"] != linear["iterations"]
            or not _close(residual["full_relative"], linear["true_relative"])
            or (
                residual["krylov_status"] != linear["status"]
                and not (residual["krylov_status"] == 0 and linear["status"] == 2)
            )
        ):
            raise ValueError(f"V16 residual disagrees with linear record: {method}")
    return linear, residual


def _validate_execution(result: dict, method: str) -> None:
    execution = result.get("execution")
    exit_code = result.get("exit_code", _MISSING)
    if execution == "EXIT_ZERO":
        valid = type(exit_code) is int and exit_code == 0
    elif execution == "FAILED":
        valid = type(exit_code) is int and exit_code != 0
    elif execution in ("TIMEOUT_INCOMPLETE", "FAILED_TO_START", "NOT_STARTED"):
        valid = exit_code is None
    else:
        valid = False
    if not valid:
        raise ValueError(f"execution/exit-code pair inconsistent: {method}")


def _fnv_bytes(value: int, data: bytes) -> int:
    for byte in data:
        value = ((value ^ byte) * 1099511628211) & ((1 << 64) - 1)
    return value


def _word(value: int, word: int) -> int:
    return _fnv_bytes(value, struct.pack("<Q", word))


def _binary64(text: str) -> bytes:
    if (
        len(text) > 64
        or re.fullmatch(r"[+-]?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:e[+-][0-9]+)?", text)
        is None
    ):
        raise ValueError("invalid original 4N coefficient")
    number = float(text)
    if not math.isfinite(number) or (
        number == 0.0 and any(c in "123456789" for c in text.partition("e")[0])
    ):
        raise ValueError("nonfinite or underflowing original 4N coefficient")
    return struct.pack("<d", number)


def _records(stream, rows: int, nnz: int):
    if stream.readline().strip() != "%%MatrixMarket matrix coordinate real general":
        raise ValueError("invalid original 4N matrix format")
    if stream.readline().split() != [str(rows), str(rows), str(nnz)]:
        raise ValueError("original 4N matrix dimensions disagree with native log")
    previous = (0, 0)
    count = 0
    for line in stream:
        tokens = line.split()
        if len(tokens) != 3:
            raise ValueError("invalid original 4N matrix record")
        i, j = (_integer(t, "capture coordinate") for t in tokens[:2])
        if not (1 <= i <= rows and 1 <= j <= rows) or (i, j) <= previous:
            raise ValueError("noncanonical original 4N matrix")
        previous = i, j
        count += 1
        if count > nnz:
            raise ValueError("extra original 4N matrix records")
        yield i, j, _binary64(tokens[2])
    if count != nnz:
        raise ValueError("incomplete original 4N matrix")


def _capture_fingerprint(stream, name: str, rows: int, nnz: int) -> str:
    """Reconstruct native V40 digest from a frozen V16 byte snapshot."""
    digest = _word(14695981039346656037, rows)
    if name == "A":
        digest = _word(_word(digest, rows), nnz)
        offsets = [0] * (rows + 1)
        for i, _, _ in _records(stream, rows, nnz):
            offsets[i] += 1
        for i in range(1, rows + 1):
            offsets[i] += offsets[i - 1]
        for offset in offsets:
            digest = _word(digest, offset)
        stream.seek(0)
        for _, col, bits in _records(stream, rows, nnz):
            digest = _fnv_bytes(_word(digest, col - 1), bits)
    else:
        if stream.readline().strip() != "%%MatrixMarket matrix array real general":
            raise ValueError("invalid original 4N vector format")
        if stream.readline().split() != [str(rows), "1"]:
            raise ValueError("original 4N vector dimensions disagree with native log")
        count = 0
        for line in stream:
            tokens = line.split()
            count += 1
            if len(tokens) != 1 or count > rows:
                raise ValueError("invalid original 4N vector record")
            digest = _fnv_bytes(digest, _binary64(tokens[0]))
        if count != rows:
            raise ValueError("incomplete original 4N vector")
    return f"{digest:016x}"


def _verified_capture(path, label, seen, name, rows, nnz, sha, fingerprint):
    fd, info = _open_regular(path, label)
    identity = (info.st_dev, info.st_ino)
    if identity in seen:
        os.close(fd)
        raise ValueError(f"aliased evidence file: {label}")
    seen.add(identity)
    # Native capture is limited to 6000 unknowns; cap bytes generously for
    # round-trip binary64 entries. Spill snapshots to temp storage, no reread
    # of externally mutable path between SHA and two CSR passes.
    max_bytes = 2 * 1024**3
    with (
        os.fdopen(fd, "rb") as source,
        tempfile.SpooledTemporaryFile(max_size=8 * 1024**2) as snapshot,
    ):
        if info.st_size > max_bytes:
            raise ValueError(f"capture too large: {label}")
        digest = hashlib.sha256()
        size = 0
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            size += len(chunk)
            if size > max_bytes:
                raise ValueError(f"capture too large: {label}")
            digest.update(chunk)
            snapshot.write(chunk)
        actual = digest.hexdigest()
        if actual != sha:
            raise ValueError(f"mutated capture file: {label}")
        snapshot.seek(0)
        with io.TextIOWrapper(snapshot, encoding="ascii") as stream:
            if _capture_fingerprint(stream, name, rows, nnz) != fingerprint:
                raise ValueError(
                    f"original 4N capture disagrees with native fingerprint: {label}"
                )
        return actual


def _verified_nonlinear_state(
    item: dict, method: str, physical: dict, seen_files: set
) -> bool:
    """The producer's reported flag is not an independent returned-state proof.

    The known case is already bound to its original HDF5. Revalidate the
    persisted execution/convergence files using the current strict evaluator.
    No software proof is credited for missing, aliased or changing evidence.
    Compare with digests recorded from the exact parsed bytes at V37
    production. This detects replacement after observation, but is not a
    signature of the campaign or proof of a physical native solve.
    """
    if item["nonlinear_convergence_proven"] is not True:
        return False
    reported = item.get("v8_evidence")
    if (
        not isinstance(reported, dict)
        or reported.get("format") != "CFDX-BFS-SCHUR-EVIDENCE/v1"
        or reported.get("case_sha256") != physical.get("case_sha256")
        or reported.get("requested_algorithm") != "coupled"
        or reported.get("requested_schur") != method
        or reported.get("requested_preconditioner") != _PRECONDITIONER
        or reported.get("nonlinear_v8_proven") is not True
        or reported.get("execution_proven") is not True
    ):
        return False
    claimed = reported.get("returned_state_sha256")
    names = ("execution.json", "convergence.json")
    if (
        not isinstance(claimed, dict)
        or set(claimed) != set(names)
        or any(
            not isinstance(value, str) or _SHA256.fullmatch(value) is None
            for value in claimed.values()
        )
    ):
        return False
    try:
        run = _path(item.get("run_dir"), f"returned state {method}")
        if run.is_symlink() or not run.is_dir():
            return False
        paths = tuple(run / name for name in names)
        # Use hashes before and after the independent verifier, and the same
        # inode registry as captures/logs/cases. No permissive fallback.
        limits = (_MAX_EXECUTION_BYTES, _MAX_CONVERGENCE_BYTES)
        before = [
            _hash_file(p, f"returned state {method}", seen_files, cap)
            for p, cap in zip(paths, limits, strict=True)
        ]
        if before != [claimed[name] for name in names]:
            return False
        case_path = _path(physical.get("case"), f"case {method}")
        result = validate_bfs_evidence(
            run,
            item["exit_code"],
            algorithm="coupled",
            schur=method,
            preconditioner=_PRECONDITIONER,
            case_sha256=physical["case_sha256"],
            case_path=case_path,
        )
        return (
            result["nonlinear_v8_proven"] is True
            and result["execution_proven"] is True
            and result["returned_state_sha256"] == claimed
            and [
                _hash_file(p, f"returned state {method}", set(), cap)
                for p, cap in zip(paths, limits, strict=True)
            ]
            == before
            and file_sha256(case_path) == physical["case_sha256"]
        )
    except (OSError, ValueError, KeyError, TypeError):
        return False


def audit(campaign: dict, require_captures: bool = True) -> dict:
    if type(require_captures) is not bool:
        raise ValueError("require_captures must be a bool")
    names = tuple(SCHUR_MODELS)
    if (
        not isinstance(campaign, dict)
        or campaign.get("format") != _CAMPAIGN_FORMAT
        or campaign.get("source_kind") not in _SOURCE_KINDS
        or campaign.get("identical_physical_inputs") is not True
        or campaign.get("preconditioner_policy") != _PRECONDITIONER
    ):
        raise ValueError(
            "six exact Schur configurations and one physical case required"
        )
    capture_requested = campaign.get("operator_capture_requested")
    fingerprint_requested = campaign.get("operator_fingerprint_v40_requested")
    if type(capture_requested) is not bool or type(fingerprint_requested) is not bool:
        raise ValueError("capture/fingerprint request flags malformed")
    if require_captures and not capture_requested:
        raise ValueError("exact original 4N A,b,x0 capture was not requested")

    physical = campaign.get("cases")
    if not isinstance(physical, dict) or set(physical) != set(names):
        raise ValueError(
            "six exact Schur configurations and one physical case required"
        )
    n_cells = set()
    n_faces = set()
    physical_hashes = set()
    topology = set()
    geometry = set()
    case_paths = set()
    seen_files: set = set()
    for name in names:
        case = physical[name]
        if (
            not isinstance(case, dict)
            or case.get("schur") != name
            or case.get("preconditioner") != _PRECONDITIONER
            or type(case.get("n_cells")) is not int
            or case["n_cells"] <= 0
            or (capture_requested and case["n_cells"] > _MAX_CAPTURE_CELLS)
            or type(case.get("n_faces")) is not int
            or case["n_faces"] <= 0
            or not isinstance(case.get("physical_sha256"), str)
            or _SHA256.fullmatch(case["physical_sha256"]) is None
            or not isinstance(case.get("case_sha256"), str)
            or _SHA256.fullmatch(case["case_sha256"]) is None
            or not isinstance(case.get("topology_hash"), str)
            or not case["topology_hash"]
            or not isinstance(case.get("geometry_hash"), str)
            or not case["geometry_hash"]
        ):
            raise ValueError(f"malformed physical case: {name}")
        case_path = _path(case.get("case"), f"case {name}")
        if case["case"] in case_paths:
            raise ValueError("aliased physical case path")
        case_paths.add(case["case"])
        # The producer's physical signature is derived from the actual HDF5
        # arrays and settings. Six agreeing metadata strings are not evidence.
        original_sha = _hash_file(case_path, f"case {name}", seen_files)
        try:
            identity = physical_input_identity(case_path)
        except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
            raise ValueError(
                f"missing or malformed physical HDF5 input: {name}"
            ) from exc
        if (
            original_sha != case["case_sha256"]
            or any(case.get(key) != value for key, value in identity.items())
            or file_sha256(case_path) != original_sha
        ):
            raise ValueError(f"stale or rebound physical HDF5 identity: {name}")
        n_cells.add(case["n_cells"])
        n_faces.add(case["n_faces"])
        physical_hashes.add(case["physical_sha256"])
        topology.add(case["topology_hash"])
        geometry.add(case["geometry_hash"])
    if (
        len(n_cells) != 1
        or len(n_faces) != 1
        or len(physical_hashes) != 1
        or len(topology) != 1
        or len(geometry) != 1
        or campaign.get("common_physical_sha256") not in physical_hashes
    ):
        raise ValueError("different physical HDF5 inputs")
    cells = next(iter(n_cells))
    rows = 4 * cells

    entries = campaign.get("results")
    if (
        not isinstance(entries, list)
        or len(entries) != len(names)
        or any(
            not isinstance(item, dict) or not isinstance(item.get("schur"), str)
            for item in entries
        )
        or {item["schur"] for item in entries} != set(names)
    ):
        raise ValueError(
            "six exact Schur configurations and one physical case required"
        )
    same_fingerprint = compare_six_fingerprints(entries, names)
    if fingerprint_requested:
        if campaign.get("operator_fingerprint_v40_comparison") != same_fingerprint:
            raise ValueError("fingerprint summary inconsistent with results")
    elif "operator_fingerprint_v40_comparison" in campaign:
        raise ValueError("fingerprint summary inconsistent with results")

    hashes = []
    table = []
    for item in entries:
        method = item["schur"]
        if (
            item.get("requested_pc") != _PRECONDITIONER
            or item.get("physical_validation") != "NOT_QUALIFIED"
        ):
            raise ValueError(f"result does not match the campaign policy: {method}")
        _validate_execution(item, method)
        nonlinear = item.get("nonlinear_convergence_proven")
        if type(nonlinear) is not bool or (
            nonlinear and item.get("execution") != "EXIT_ZERO"
        ):
            raise ValueError(f"invalid converged claim: {method}")
        wall = item.get("wall_seconds")
        if type(wall) not in (int, float) or not math.isfinite(wall) or wall < 0:
            raise ValueError(f"invalid wall time: {method}")
        blocker = item.get("first_blocker")
        if (
            not isinstance(blocker, dict)
            or not isinstance(blocker.get("first_blocker"), str)
            or not blocker["first_blocker"]
        ):
            raise ValueError(f"invalid first-blocker record: {method}")
        if "operator_fingerprint_v40" not in item:
            raise ValueError(f"fingerprint capture record missing: {method}")
        fingerprint = item["operator_fingerprint_v40"]
        if fingerprint is not None and (
            not valid_fingerprint_capture(fingerprint) or fingerprint["rows"] != rows
        ):
            raise ValueError(
                f"fingerprint capture invalid or from another grid: {method}"
            )

        if not capture_requested:
            if "operator_capture" in item or "full_operator_captured" in item:
                raise ValueError(f"capture present but not requested: {method}")
        else:
            capture = item.get("operator_capture")
            full = item.get("full_operator_captured")
            if not isinstance(capture, dict) or type(full) is not bool:
                raise ValueError(f"incomplete 4N capture: {method}")
            if full is not (set(capture) == {"A", "b", "x0"}):
                raise ValueError(f"incomplete 4N capture: {method}")
            if not full:
                if require_captures:
                    raise ValueError(
                        f"missing exact original 4N A,b,x0 capture: {method}"
                    )
                if capture:
                    raise ValueError(f"incomplete 4N capture: {method}")
            else:
                if fingerprint is None:
                    raise ValueError(
                        f"full 4N capture without native fingerprint: {method}"
                    )
                row = {}
                for key in ("A", "b", "x0"):
                    entry = capture[key]
                    if (
                        not isinstance(entry, dict)
                        or set(entry) != {"path", "sha256"}
                        or not isinstance(entry.get("sha256"), str)
                        or _SHA256.fullmatch(entry["sha256"]) is None
                    ):
                        raise ValueError(f"incomplete 4N capture: {method}")
                    path = _path(entry.get("path"), f"capture {method} {key}")
                    row[key] = _verified_capture(
                        path,
                        f"capture {method} {key}",
                        seen_files,
                        key,
                        rows,
                        fingerprint["nnz"],
                        entry["sha256"],
                        fingerprint[key],
                    )
                hashes.append(row)

        log_sha = item.get("log_sha256")
        if not isinstance(log_sha, str) or _SHA256.fullmatch(log_sha) is None:
            raise ValueError(f"missing or mutated execution log: {method}")
        text = _read_log(
            _path(item.get("log"), f"log {method}"), log_sha, method, seen_files
        )
        # The campaign capture must be the fingerprint the log itself carries.
        if parse_fingerprint(text) != fingerprint:
            raise ValueError(f"fingerprint capture not in log: {method}")
        linear, residual = _parse_log(text, method, rows)
        if linear is not None:
            true_relative = linear["true_relative"]
            solver_iterations = linear["iterations"]
            solver_converged = linear["status"] == 0
        else:
            true_relative = residual["full_relative"] if residual else None
            solver_iterations = None
            solver_converged = False
        table.append(
            {
                "schur": method,
                "execution": item.get("execution"),
                "first_blocker": blocker["first_blocker"],
                "wall_seconds": wall,
                "last_4n_true_relative": true_relative,
                "4n_linear_iterations": solver_iterations,
                "4n_linear_solver_converged": solver_converged,
                "nonlinear_convergence_reported": nonlinear,
                "nonlinear_converged": _verified_nonlinear_state(
                    item, method, physical[method], seen_files
                ),
                "6n_jfnk_preconditioner_qualified": False,
            }
        )

    if campaign.get("all_six_nonlinear_converged") is not all(
        row["nonlinear_convergence_reported"] for row in table
    ):
        raise ValueError("nonlinear summary inconsistent with results")
    same_sha = len(hashes) == 6 and all(
        len({row[key] for row in hashes}) == 1 for key in ("A", "b", "x0")
    )
    if capture_requested:
        if (
            campaign.get("all_six_original_operators_captured")
            is not (len(hashes) == 6)
            or campaign.get("all_six_identical_original_operator") is not same_sha
        ):
            raise ValueError("operator capture summary inconsistent with results")
    elif campaign.get("all_six_identical_original_operator", _MISSING) is not None:
        raise ValueError("operator capture summary inconsistent with results")
    return {
        "schema": "CFDX-V52-SIX-SCHUR-COMMON-4N-AUDIT/2",
        "n_cells": cells,
        "same_physical_HDF5": True,
        "all_six_same_original_4N_A_b_x0_SHA256": same_sha,
        "all_six_same_original_4N_A_b_x0_FNV64": same_fingerprint[
            "all_six_same_A_b_x0_fingerprint"
        ],
        "matrices_are_6N_Jacobian": False,
        "globalized_6N_preconditioners_compared": False,
        "physically_qualified": False,
        "status": "COMPARABLE_4N_ONLY"
        if same_sha and same_fingerprint["all_six_same_A_b_x0_fingerprint"]
        else "INCOMPARABLE_OR_INCOMPLETE",
        "methods": sorted(table, key=lambda row: names.index(row["schur"])),
    }


def _load_campaign(path: Path) -> dict:
    fd, info = _open_regular(path, "campaign")
    if info.st_size > _MAX_CAMPAIGN_BYTES:
        os.close(fd)
        raise ValueError("campaign exceeds the size cap")
    with os.fdopen(fd, "rb") as stream:
        payload = stream.read(_MAX_CAMPAIGN_BYTES + 1)
    if len(payload) > _MAX_CAMPAIGN_BYTES:
        raise ValueError("campaign exceeds the size cap")

    def no_duplicates(pairs):
        obj = {}
        for key, value in pairs:
            if key in obj:
                raise ValueError(f"duplicate JSON key in campaign: {key}")
            obj[key] = value
        return obj

    def no_constants(name):
        raise ValueError(f"non-finite JSON constant in campaign: {name}")

    return json.loads(
        payload.decode("utf-8"),
        object_pairs_hook=no_duplicates,
        parse_constant=no_constants,
    )


def _evidence_paths(campaign: object) -> list[Path]:
    paths = []
    if isinstance(campaign, dict) and isinstance(campaign.get("cases"), dict):
        for case in campaign["cases"].values():
            if isinstance(case, dict) and isinstance(case.get("case"), str):
                paths.append(Path(case["case"]))
    if isinstance(campaign, dict) and isinstance(campaign.get("results"), list):
        for item in campaign["results"]:
            if not isinstance(item, dict):
                continue
            if isinstance(item.get("log"), str):
                paths.append(Path(item["log"]))
            if isinstance(item.get("run_dir"), str) and item["run_dir"]:
                run = Path(item["run_dir"])
                paths.extend((run / "execution.json", run / "convergence.json"))
            capture = item.get("operator_capture")
            if isinstance(capture, dict):
                for entry in capture.values():
                    if isinstance(entry, dict) and isinstance(entry.get("path"), str):
                        paths.append(Path(entry["path"]))
    return paths


def _check_output(inputs: list[Path], output: Path) -> None:
    if output.is_symlink():
        raise ValueError("output must not be a symlink")
    resolved = output.resolve()
    for source in inputs:
        if Path(source).resolve() == resolved:
            raise ValueError("output must not overwrite the campaign evidence")
        if (
            output.exists()
            and Path(source).exists()
            and os.path.samefile(source, output)
        ):
            raise ValueError("output must not overwrite the campaign evidence")


def _write_atomic(output: Path, payload: str) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=output.parent, prefix=output.name + ".", suffix=".partial"
    )
    try:
        os.fchmod(fd, 0o644)
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            stream.write(payload)
        os.replace(tmp_name, output)
    except BaseException:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        campaign = _load_campaign(args.campaign)
        _check_output([args.campaign, *_evidence_paths(campaign)], args.output)
        result = audit(campaign)
        _write_atomic(
            args.output,
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
        )
        print("V52 six Schur: " + result["status"] + "; 6N JFNK=NOT_QUALIFIED")
        return 0 if result["status"] == "COMPARABLE_4N_ONLY" else 2
    except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError) as error:
        print(f"V52 six Schur proof invalid: {error}", file=sys.stderr)
        return 3


if __name__ == "__main__":
    raise SystemExit(main())
