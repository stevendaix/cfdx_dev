"""Fail-closed CFDX V57: six native Schur methods on one 4N + 6N state.

This is a *negative qualification* reporter. Even algebraically clean Krylov
snapshots are NOT proof of physical convergence or OpenFOAM parity. Matrix
fingerprints reported by CFDX V40 are FNV, **not** independent SHA-256.

Producer contracts: the exact V40 fingerprint record
(``apps/production_solver/main.cpp``), the 16 ``FPHYS_KRYLOV_TRUTH_V57``
snapshots and the single ``FPHYS_JFNK_V52`` summary in scientific
setprecision(12) form with a producer reason coherent with the V57 gates
(``steady_incompressible_solver.h`` / ``global_physical_newton_v52.h``),
the exact V37 retry record and coupled-solve error line proving the PCD
4N failure, and the terminal ``Converged NO Iterations N`` line. Anything
else -- duplicate fields resolved last-wins, junk tokens, a marker cited in
other text, coerced numbers (``1_0``, ``+1.0``, underflow ``1e-999``),
summary maxima or flags contradicting the snapshots, symlinked or aliased
evidence -- fails closed instead of being reinterpreted or credited.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

from bfs_schur_fingerprint_v40 import parse_fingerprint

METHODS = ("bfbt", "block_local", "lsc", "simple", "simplec", "pcd")
LINEAR_LIMIT = 0.3  # unchanged V52 experimental target
KRYLOV_LIMIT = 1e-6  # additional V57 consistency check, never a physical gate
_CONVECTIVE_LIMIT = 1e-3  # producer v57_convective_fidelity_tolerance
_ROWS = 608
_NNZ = 7080
_DIRECTIONS = 16
_MAX_LOG_BYTES = 2 * 1024**3
_MAX_PATH_CHARS = 4096
_UINT64_MAX = 2**64 - 1

# Canonical C++ stream numbers for the non-negative quantities in these
# records: no sign, no underscores, no leading zeros, exponent always
# signed with at least two digits. inf/nan never match.
_NUMBER = re.compile(r"(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:e[+-][0-9]{2,})?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_KEY = re.compile(r"[a-z][a-z0-9_]*")
_CONVERGED = re.compile(r"Converged (YES|NO) Iterations (0|[1-9][0-9]{0,18})")
_ERROR = re.compile(
    r"CFDX production solver error: solve_steady_incompressible: coupled "
    r"momentum-continuity solve did not converge \(status=([0-9]), "
    r"iterations=(0|[1-9][0-9]{0,18}), "
    r"residual=(-?[0-9]\.[0-9]{6}e[+-][0-9]{2,}|-?inf|nan), "
    r"relative=(-?[0-9]\.[0-9]{6}e[+-][0-9]{2,}|-?inf|nan)\)"
)
_RETRY = re.compile(
    r"COUPLED_LINEAR_UNCHANGED_RETRY_V37 iteration=(0|[1-9][0-9]{0,18}) "
    r"schur=([a-z_]+) extra_linear_solves_skipped=(0|[1-9][0-9]{0,18}) "
    r"committed=([0-9]) qualified=([0-9])"
)
_TRUTH_MARKER = "FPHYS_KRYLOV_TRUTH_V57"
_TRUTH_FIELDS = (
    "iteration",
    "step",
    "direction",
    "arnoldi",
    "true",
    "nonadditivity",
    "gap",
    "consistency_limit",
    "qualified",
    "production_committed",
)
# With both V57 gates down, the producer stops at the hybrid gate (the
# V60/V61 remainder gates are checked just before it); the Krylov reason
# or any invented reason contradicts the recorded flags.
_HYBRID_REASON = (
    "V57 active-set convection differs from freshly reassembled FV derivative"
)
_KNOWN_REASONS = frozenset(
    {
        _HYBRID_REASON,
        "V60 freshly reassembled blocks/RC/convection fail Krylov additivity",
        "V61 three-scale freshly reassembled momentum/RC/SST additivity failed",
    }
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
    # A uint64 fingerprint prints with up to 20 digits; every other
    # count in these records stays well below that.
    limit = 20 if field == "common_state_fingerprint" else 19
    if len(token) > limit or _INTEGER.fullmatch(token) is None:
        raise ValueError(f"invalid integer evidence: {field}")
    return int(token)


def _summary_record(lines: list[str], method: str) -> dict[str, str]:
    """Return the single FPHYS_JFNK_V52 record as unique key=value fields."""
    records = []
    for line in lines:
        if "FPHYS_JFNK_V52" not in line:
            continue
        if not line.startswith("FPHYS_JFNK_V52 "):
            raise ValueError(f"{method}: malformed FPHYS_JFNK_V52 evidence")
        records.append(line)
    if len(records) != 1:
        raise ValueError(f"{method}: expected one FPHYS_JFNK_V52, got {len(records)}")
    tokens = records[0].split(" ")[1:]
    # The producer record opens with iteration/step and closes with a
    # free-text reason= tail; every field before it is one key=value
    # token, and no key may repeat (no last-wins reinterpretation).
    fields: dict[str, str] = {}
    for index, token in enumerate(tokens):
        key, separator, value = token.partition("=")
        if (
            separator != "="
            or _KEY.fullmatch(key) is None
            or (not value and key != "reason")
        ):
            raise ValueError(f"{method}: malformed FPHYS_JFNK_V52 evidence")
        if key == "reason":
            if any("=" in tail for tail in tokens[index + 1 :]):
                raise ValueError(f"{method}: malformed FPHYS_JFNK_V52 evidence")
            fields[key] = " ".join([value, *tokens[index + 1 :]])
            break
        if key in fields:
            raise ValueError(f"{method}: duplicate FPHYS_JFNK_V52 field {key}")
        fields[key] = value
    if list(fields)[:2] != ["iteration", "step"]:
        raise ValueError(f"{method}: malformed FPHYS_JFNK_V52 evidence")
    return fields


def _snapshots(lines: list[str], method: str) -> list[dict[str, str]]:
    """Return the FPHYS_KRYLOV_TRUTH_V57 records in exact producer form."""
    snapshots = []
    for line in lines:
        if _TRUTH_MARKER not in line:
            continue
        tokens = line.split(" ")
        if len(tokens) != len(_TRUTH_FIELDS) + 1 or tokens[0] != _TRUTH_MARKER:
            raise ValueError(f"{method}: malformed {_TRUTH_MARKER} evidence")
        fields = {}
        for token, name in zip(tokens[1:], _TRUTH_FIELDS, strict=True):
            key, separator, value = token.partition("=")
            if separator != "=" or key != name or not value:
                raise ValueError(f"{method}: malformed {_TRUTH_MARKER} evidence")
            fields[name] = value
        snapshots.append(fields)
    return snapshots


def _termination(lines: list[str], method: str) -> tuple[list[str], int, list]:
    """Validate Converged / solver-error / V37-retry records exactly."""
    converged = []
    errors = 0
    retries = []
    for line in lines:
        if "Converged" in line:
            match = _CONVERGED.fullmatch(line)
            if match is None:
                raise ValueError(f"{method}: malformed Converged record")
            converged.append(match.group(1))
        if (
            "coupled momentum-continuity solve did not converge" in line
            or "CFDX production solver error:" in line
        ):
            match = _ERROR.fullmatch(line)
            if match is None or not 1 <= int(match.group(1)) <= 3:
                raise ValueError(f"{method}: malformed coupled-solve error record")
            errors += 1
        if "COUPLED_LINEAR_UNCHANGED_RETRY_V37" in line:
            match = _RETRY.fullmatch(line)
            if match is None:
                raise ValueError(f"{method}: malformed V37 retry record")
            retries.append(match.groups())
    return converged, errors, retries


def _analyze(method: str, raw: bytes) -> dict:
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{method}: log is not UTF-8 text") from exc
    if "\x00" in text:
        raise ValueError(f"{method}: log contains NUL bytes")
    lines = text.split("\n")
    matrix = parse_fingerprint(text)
    if matrix is None:
        raise ValueError(f"{method}: missing authoritative 4N fingerprint")
    if matrix["rows"] != _ROWS or matrix["nnz"] != _NNZ:
        raise ValueError(f"{method}: incompatible 4N matrix")
    sig = (matrix["A"], matrix["b"], matrix["x0"], str(_ROWS), str(_NNZ))
    converged, errors, retries = _termination(lines, method)
    if method == "pcd":
        # The failure path throws out of the solver: no Converged line,
        # no 6N setup, exactly one V37 retry for pcd itself and one
        # exact coupled-solve error. Anything else is a hidden fallback.
        if (
            converged
            or errors != 1
            or len(retries) != 1
            or retries[0][1] != "pcd"
            or retries[0][3] != "0"
            or retries[0][4] != "0"
            or any("FPHYS_JFNK_V52" in line for line in lines)
            or any(_TRUTH_MARKER in line for line in lines)
        ):
            raise ValueError("PCD result must expose its 4N failure, not a fallback")
        return {
            "method": method,
            "status": "BLOCKED_PCD_4N",
            "matrix": sig,
            "log_sha256": hashlib.sha256(raw).hexdigest(),
            "krylov_directions": 0,
        }
    if converged != ["NO"] or errors or retries:
        raise ValueError(f"{method}: unqualified physical termination missing")
    result = _summary_record(lines, method)
    snapshots = _snapshots(lines, method)
    if len(snapshots) != _DIRECTIONS:
        raise ValueError(f"{method}: missing direction certificates")
    for key, value in (
        ("selected_schur", method),
        ("frozen_prestep", "1"),
        ("v53_global_block", "1"),
        ("central_jv", "1"),
        ("private_accepted", "0"),
        ("production_committed", "0"),
        ("qualified", "0"),
        ("v57_hybrid_consistent", "0"),
        ("v57_krylov_consistent", "0"),
    ):
        if result.get(key) != value:
            raise ValueError(
                f"{method}: solver/state/op/operator qualification contract mismatch"
            )
    if result.get("reason") not in _KNOWN_REASONS:
        raise ValueError(f"{method}: reason contradicts the V57 gates")
    integers = {}
    for key in (
        "iteration",
        "step",
        "v53_transport_nnz",
        "v57_true_krylov_checks",
        "v57_hybrid_jv_calls",
        "v57_hybrid_nonsmooth_faces",
        "common_state_fingerprint",
    ):
        if key not in result:
            raise ValueError(f"{method}: missing {key}")
        integers[key] = _integer(result[key], key)
    if integers["v53_transport_nnz"] != 1720:
        raise ValueError(f"{method}: SST spatial block not identical")
    if integers["v57_true_krylov_checks"] != _DIRECTIONS:
        raise ValueError(f"{method}: Krylov budgets are not common (16)")
    # A down hybrid gate means the hybrid action actually ran.
    if integers["v57_hybrid_jv_calls"] < 1:
        raise ValueError(f"{method}: hybrid Jv never applied")
    fingerprint = integers["common_state_fingerprint"]
    if not fingerprint or fingerprint > _UINT64_MAX:
        raise ValueError(f"{method}: common_state_fingerprint is not a uint64")
    numbers = {}
    for key in (
        "linear_true_relative",
        "arnoldi_relative",
        "merit_before",
        "v57_max_arnoldi_gap",
        "v57_max_nonadditivity",
        "v57_hybrid_convection_gap",
    ):
        if key not in result:
            raise ValueError(f"{method}: missing {key}")
        numbers[key] = _number(result[key], key)
    if numbers["merit_before"] <= 0:
        raise ValueError(f"{method}: missing prestep merit")
    checks = []
    for index, row in enumerate(snapshots, 1):
        if (
            _integer(row["iteration"], "iteration") != integers["iteration"]
            or _integer(row["step"], "step") != integers["step"]
            or _integer(row["direction"], "direction") != index
            or row["production_committed"] != "0"
        ):
            raise ValueError(f"{method}: out-of-order or committed Krylov direction")
        if _number(row["consistency_limit"], "consistency_limit") != KRYLOV_LIMIT:
            raise ValueError(f"{method}: mismatched Krylov guard")
        values = {
            key: _number(row[key], key)
            for key in ("arnoldi", "true", "gap", "nonadditivity")
        }
        # Producer gap is exactly |true - arnoldi|; an inflated gap must
        # not inflate the reported defect (printed rounding only).
        if abs(abs(values["true"] - values["arnoldi"]) - values["gap"]) > (
            2e-12 * max(1.0, values["true"], values["arnoldi"])
        ):
            raise ValueError(f"{method}: inconsistent Arnoldi gap")
        certified = (
            values["gap"] <= KRYLOV_LIMIT and values["nonadditivity"] <= KRYLOV_LIMIT
        )
        if row["qualified"] != str(int(certified)):
            raise ValueError(f"{method}: false intermediate direction certification")
        checks.append(values)
    # The summary flag and maxima are producer aggregates of these very
    # snapshots; they must reproduce them, not merely look plausible.
    if all(
        check["gap"] <= KRYLOV_LIMIT and check["nonadditivity"] <= KRYLOV_LIMIT
        for check in checks
    ):
        raise ValueError(f"{method}: Krylov flag contradicts the snapshots")
    if numbers["v57_max_arnoldi_gap"] != max(c["gap"] for c in checks) or (
        numbers["v57_max_nonadditivity"] != max(c["nonadditivity"] for c in checks)
    ):
        raise ValueError(f"{method}: summary maxima contradict the snapshots")
    if numbers["arnoldi_relative"] != checks[-1]["arnoldi"]:
        raise ValueError(f"{method}: Arnoldi residual final not reproduced")
    true_final = numbers["linear_true_relative"]
    if abs(true_final - checks[-1]["true"]) > 1e-10:
        raise ValueError(f"{method}: true residual final not reproduced")
    conv_gap = numbers["v57_hybrid_convection_gap"]
    nonsmooth = integers["v57_hybrid_nonsmooth_faces"]
    # Producer hybrid gate: consistent iff no nonsmooth face and the
    # convective discrepancy stayed within tolerance on every call.
    if nonsmooth == 0 and conv_gap <= _CONVECTIVE_LIMIT:
        raise ValueError(f"{method}: expected branch proof not present")
    if true_final <= LINEAR_LIMIT:
        raise ValueError(
            f"{method}: unexpected linear success requires fresh qualification"
        )
    return {
        "method": method,
        "status": "BLOCKED_NONSMOOTH_CONVECTION",
        "matrix": sig,
        "common_state": result["common_state_fingerprint"],
        "prestep_merit": numbers["merit_before"],
        "true_linear_relative": true_final,
        "max_arnoldi_gap": max(c["gap"] for c in checks),
        "max_nonadditivity": max(c["nonadditivity"] for c in checks),
        "max_convective_gap": conv_gap,
        "nonsmooth_component_face_events": nonsmooth,
        "krylov_directions": len(checks),
        "log_sha256": hashlib.sha256(raw).hexdigest(),
    }


def _read_log(path: Path, method: str, seen: set) -> bytes:
    """Read one regular, non-symlink, unaliased log file, bounded."""
    try:
        fd = os.open(path, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
    except OSError as exc:
        raise ValueError(f"missing or unreadable log: {path}") from exc
    info = os.fstat(fd)
    if not stat.S_ISREG(info.st_mode):
        os.close(fd)
        raise ValueError(f"not a regular file log: {path}")
    identity = (info.st_dev, info.st_ino)
    if identity in seen:
        os.close(fd)
        raise ValueError(f"aliased evidence file: {method}")
    seen.add(identity)
    if info.st_size > _MAX_LOG_BYTES:
        os.close(fd)
        raise ValueError(f"log exceeds the size cap: {path}")
    with os.fdopen(fd, "rb") as stream:
        payload = stream.read(_MAX_LOG_BYTES + 1)
    if len(payload) > _MAX_LOG_BYTES:
        raise ValueError(f"log exceeds the size cap: {path}")
    return payload


def analyze_log(method: str, path: Path):
    if method not in METHODS:
        raise ValueError("unknown native Schur method")
    if not isinstance(path, (str, Path)) or not str(path):
        raise ValueError("invalid log path")
    return _analyze(method, _read_log(Path(path), method, set()))


def _directory(value: object) -> Path:
    if isinstance(value, Path):
        path = value
    elif isinstance(value, str) and value and len(value) <= _MAX_PATH_CHARS:
        path = Path(value)
    else:
        raise ValueError("invalid logs directory")
    if "\x00" in str(path):
        raise ValueError("invalid logs directory")
    return path


def audit_six(folder: Path):
    folder = _directory(folder)
    seen: set = set()
    evidence = [
        _analyze(
            method,
            _read_log(folder / f"six_schur_{method}.log", method, seen),
        )
        for method in METHODS
    ]
    if len({tuple(row["matrix"]) for row in evidence}) != 1:
        raise ValueError("six Schur used different frozen 4N matrices")
    usable = evidence[:-1]
    if (
        any(not row["common_state"] for row in usable)
        or len({row["common_state"] for row in usable}) != 1
        or len({row["prestep_merit"] for row in usable}) != 1
    ):
        raise ValueError("six Schur do not share the same frozen 6N state")
    return {
        "version": "CFDX_V57",
        "qualified": False,
        "status": "BLOCKED_GLOBAL_JV_AND_PCD",
        "same_4n_FNV_matrix": True,
        "same_6n_initial_state": True,
        "note": "FNV64 matrix check; physical nonlinear convergence not certified",
        "common_state_fingerprint": usable[0]["common_state"],
        "methods": evidence,
    }


def _check_output(inputs: list[Path], output: Path) -> None:
    if output.is_symlink():
        raise ValueError("output must not be a symlink")
    resolved = output.resolve()
    for source in inputs:
        if source.resolve() == resolved:
            raise ValueError("output must not overwrite the V57 evidence")
        if output.exists() and source.exists() and os.path.samefile(source, output):
            raise ValueError("output must not overwrite the V57 evidence")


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
    parser.add_argument("--logs-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    inputs = [args.logs_dir / f"six_schur_{method}.log" for method in METHODS]
    try:
        _check_output(inputs, args.output)
        report = audit_six(args.logs_dir)
        _write_atomic(
            args.output,
            json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        )
    except (OSError, ValueError, TypeError) as error:
        print(f"V57 six-Schur proof invalid: {error}", file=sys.stderr)
        return 3
    print(f"V57_SIX_SCHUR {report['status']} physical_qualified=0")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
