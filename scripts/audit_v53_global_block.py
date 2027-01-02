"""Fail-closed V53 6N Schur/SST audit. Algebraic reproducibility != BFS qualification.

Requires five actual V53 production runs plus the PCD failed attempt on
exactly the same 4N capture and the same frozen 6N initial state.

Producer contracts: the exact V40 fingerprint record
(``apps/production_solver/main.cpp``), the exact terminal
``Converged YES|NO Iterations N`` line, the single ``FPHYS_JFNK_V52``
record with unique fields and canonical C++ numbers
(``steady_incompressible_solver.h``), the exact V16 block-residual
record and coupled-solve error line proving the PCD 4N failure, and
the V16 MatrixMarket captures (``coupled_matrix_capture_v16.h``).
Anything else -- duplicate fields resolved last-wins, coerced numbers,
a malformed marker line cited in other text, aliased or symlinked
evidence, empty captures credited as the same operator -- fails
closed instead of being reinterpreted or credited.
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

METHODS = ("block_local", "lsc", "bfbt", "simple", "simplec", "pcd")
_ROWS = 608
_NNZ = 7080
_MAX_LOG_BYTES = 2 * 1024**3
_MAX_CAPTURE_BYTES = 16 * 1024**2
_MAX_PATH_CHARS = 4096
_UINT64_MAX = 2**64 - 1

# Canonical C++ stream numbers for the non-negative quantities in these
# records: no sign, no underscores, no leading zeros, exponent always
# signed with at least two digits. inf/nan never match.
_NUMBER = re.compile(r"(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:e[+-][0-9]{2,})?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_CONVERGED = re.compile(r"Converged (YES|NO) Iterations (0|[1-9][0-9]{0,18})")
_ERROR = re.compile(
    r"CFDX production solver error: solve_steady_incompressible: coupled "
    r"momentum-continuity solve did not converge \(status=([0-9]), "
    r"iterations=(0|[1-9][0-9]{0,18}), "
    r"residual=(-?[0-9]\.[0-9]{6}e[+-][0-9]{2,}|-?inf|nan), "
    r"relative=(-?[0-9]\.[0-9]{6}e[+-][0-9]{2,}|-?inf|nan)\)"
)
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
# V16 values print with at least six significant digits, so producer
# arithmetic rechecked from the printed operands agrees to ~1.5e-5
# relative; 3e-5 leaves margin without hiding a forged ratio.
_ROUNDING_RTOL = 3e-5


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


def _validate_residual(line: str, method: str) -> dict:
    tokens = line.split(" ")
    if len(tokens) != len(_RESIDUAL_FIELDS) + 1 or tokens[0] != _RESIDUAL_MARKER:
        raise ValueError(f"{method}: incomplete {_RESIDUAL_MARKER} evidence")
    fields = {}
    for token, name in zip(tokens[1:], _RESIDUAL_FIELDS, strict=True):
        key, separator, value = token.partition("=")
        if separator != "=" or key != name or not value:
            raise ValueError(f"{method}: incomplete {_RESIDUAL_MARKER} evidence")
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
    _integer(fields["iterations"], "iterations")
    if status > 3:
        raise ValueError(f"{method}: V16 residual evidence is incoherent")
    velocity_rows = 3 * _ROWS // 4
    for prefix, block_rows in (
        ("momentum", velocity_rows),
        ("continuity", _ROWS // 4),
    ):
        l2 = numbers[f"{prefix}_l2"]
        linf = numbers[f"{prefix}_linf"]
        if (linf == 0.0) != (l2 == 0.0) or linf > l2 * (1.0 + _ROUNDING_RTOL):
            raise ValueError(f"{method}: V16 residual evidence is incoherent")
        if linf > 0.0 and l2 > math.sqrt(block_rows) * linf * (1.0 + _ROUNDING_RTOL):
            raise ValueError(f"{method}: V16 residual evidence is incoherent")
        if linf == 0.0:
            coherent = worst[prefix] == 0
        elif prefix == "momentum":
            coherent = worst[prefix] < velocity_rows
        else:
            coherent = velocity_rows <= worst[prefix] < _ROWS
        if not coherent:
            raise ValueError(f"{method}: V16 residual evidence is incoherent")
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
        raise ValueError(f"{method}: V16 residual evidence is incoherent")
    return {"krylov_status": status}


def _fphys_record(lines: list[str], method: str) -> dict:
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
        if separator != "=" or not key or (not value and key != "reason"):
            raise ValueError(f"{method}: malformed FPHYS_JFNK_V52 evidence")
        if key == "reason":
            if index != len(tokens) - 1 and not all(
                "=" not in tail for tail in tokens[index + 1 :]
            ):
                raise ValueError(f"{method}: malformed FPHYS_JFNK_V52 evidence")
            fields[key] = " ".join([value, *tokens[index + 1 :]])
            break
        if key in fields:
            raise ValueError(f"{method}: duplicate FPHYS_JFNK_V52 field {key}")
        fields[key] = value
    if list(fields)[:2] != ["iteration", "step"]:
        raise ValueError(f"{method}: malformed FPHYS_JFNK_V52 evidence")
    _integer(fields["iteration"], "iteration")
    _integer(fields["step"], "step")
    return fields


def parse(text: str, method: str) -> dict:
    if method not in METHODS:
        raise ValueError(f"unknown Schur method: {method!r}")
    if not isinstance(text, str):
        raise TypeError("V53 log must be text")
    if "\x00" in text:
        raise ValueError(f"{method}: log contains NUL bytes")
    lines = text.split("\n")
    matrix = parse_fingerprint(text)
    if matrix is None:
        raise ValueError(f"{method}: missing COUPLED_MATRIX_FINGERPRINT_V40")
    if matrix["rows"] != _ROWS or matrix["nnz"] != _NNZ:
        raise ValueError(f"{method}: wrong BFS152 captured 4N dimensions")
    # Every V16 line, in any log, must be the exact producer record.
    residuals = [
        _validate_residual(line, method) for line in lines if _RESIDUAL_MARKER in line
    ]
    converged = []
    errors = []
    for line in lines:
        if "Converged" in line:
            match = _CONVERGED.fullmatch(line)
            if match is None:
                raise ValueError(f"{method}: malformed Converged record")
            converged.append(match.group(1))
        if "coupled momentum-continuity solve did not converge" in line:
            match = _ERROR.fullmatch(line)
            if match is None or not 1 <= int(match.group(1)) <= 3:
                raise ValueError(f"{method}: malformed coupled-solve error record")
            errors.append(line)
    result = {
        "method": method,
        "A": matrix["A"],
        "b": matrix["b"],
        "x0": matrix["x0"],
        "rows": _ROWS,
    }
    if method == "pcd":
        # The failure path throws out of the solver: no Converged line,
        # no 6N setup, exactly one error record, and a V16 residual
        # whose Krylov attempt actually failed.
        if converged or len(errors) != 1:
            raise ValueError("PCD: 4N failure proof missing or contradicted")
        if not residuals or all(r["krylov_status"] == 0 for r in residuals):
            raise ValueError("PCD: 4N failure proof missing")
        if any("FPHYS_JFNK_V52" in line for line in lines):
            raise ValueError("PCD: cannot promote failed 4N to a 6N setup")
        result.update({"available_for_6n": False, "linear_6n_certified": False})
        return result
    if converged != ["NO"] or errors:
        raise ValueError(f"{method}: missing unconverged solver status")
    f = _fphys_record(lines, method)
    for key, value in (
        ("selected_schur", method),
        ("v53_global_block", "1"),
        ("native_schur_ready", "1"),
        ("frozen_prestep", "1"),
        ("production_committed", "0"),
        ("qualified", "0"),
        ("private_accepted", "0"),
    ):
        if f.get(key) != value:
            raise ValueError(f"{method}: {key} does not match {value}")
    numbers = {}
    for field in (
        "linear_true_relative",
        "arnoldi_relative",
        "jv_linearity",
        "merit_before",
        "v53_locality_error",
    ):
        if field not in f:
            raise ValueError(f"{method}: invalid {field}")
        numbers[field] = _number(f[field], field)
    integers = {}
    for key in ("v53_probes", "v53_transport_nnz", "common_state_fingerprint"):
        if key not in f:
            raise ValueError(f"{method}: missing {key}")
        integers[key] = _integer(f[key], key)
        if integers[key] == 0:
            raise ValueError(f"{method}: missing {key}")
    if integers["common_state_fingerprint"] > _UINT64_MAX:
        raise ValueError(f"{method}: common_state_fingerprint is not a uint64")
    if integers["v53_probes"] <= 6 or integers["v53_transport_nnz"] <= 304:
        raise ValueError(f"{method}: missing real sparse SST block")
    if numbers["v53_locality_error"] > 0.01:
        raise ValueError(f"{method}: colored local Jacobian contamination")
    if numbers["linear_true_relative"] <= 0.3:
        raise ValueError(
            f"{method}: unexpected success requires separate qualification"
        )
    result.update(
        {
            "available_for_6n": True,
            "linear_6n_certified": False,
            "common_state_fingerprint": f["common_state_fingerprint"],
            "linear_true_relative": numbers["linear_true_relative"],
            "arnoldi_relative": numbers["arnoldi_relative"],
            "jv_linearity_relative": numbers["jv_linearity"],
            "transport_nnz": integers["v53_transport_nnz"],
            "p_mat_probes": integers["v53_probes"],
        }
    )
    return result


def _directory(value: object, label: str) -> Path:
    if isinstance(value, Path):
        path = value
    elif isinstance(value, str) and value and len(value) <= _MAX_PATH_CHARS:
        path = Path(value)
    else:
        raise ValueError(f"invalid {label} directory")
    if "\x00" in str(path):
        raise ValueError(f"invalid {label} directory")
    return path


def _read_evidence(path: Path, label: str, cap: int, seen: set) -> bytes:
    """Read one regular, non-symlink, unaliased evidence file, bounded."""
    try:
        fd = os.open(path, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
    except OSError as exc:
        raise ValueError(f"missing or unreadable {label}: {path}") from exc
    info = os.fstat(fd)
    if not stat.S_ISREG(info.st_mode):
        os.close(fd)
        raise ValueError(f"not a regular file {label}: {path}")
    identity = (info.st_dev, info.st_ino)
    if identity in seen:
        os.close(fd)
        raise ValueError(f"aliased evidence file: {label}")
    seen.add(identity)
    if info.st_size > cap:
        os.close(fd)
        raise ValueError(f"{label} exceeds the size cap: {path}")
    with os.fdopen(fd, "rb") as stream:
        payload = stream.read(cap + 1)
    if len(payload) > cap:
        raise ValueError(f"{label} exceeds the size cap: {path}")
    return payload


def _validate_capture(payload: bytes, tag: str, method: str) -> None:
    """Check the V16 MatrixMarket structure for the 608-row operator."""
    try:
        text = payload.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{method}: capture {tag} is not text") from exc
    if "\x00" in text or not text.endswith("\n"):
        raise ValueError(f"{method}: malformed capture {tag}")
    lines = text[:-1].split("\n")
    if tag == "A":
        header = "%%MatrixMarket matrix coordinate real general"
        dims = f"{_ROWS} {_ROWS} {_NNZ}"
        entries = _NNZ
    else:
        header = "%%MatrixMarket matrix array real general"
        dims = f"{_ROWS} 1"
        entries = _ROWS
    if len(lines) != entries + 2 or lines[0] != header or lines[1] != dims:
        raise ValueError(f"{method}: malformed capture {tag}")
    previous_row = 1
    for line in lines[2:]:
        tokens = line.split(" ")
        if tag == "A":
            if len(tokens) != 3:
                raise ValueError(f"{method}: malformed capture {tag}")
            row = _integer(tokens[0], "capture row")
            column = _integer(tokens[1], "capture column")
            if not 1 <= row <= _ROWS or not 1 <= column <= _ROWS or row < previous_row:
                raise ValueError(f"{method}: malformed capture {tag}")
            previous_row = row
            value = tokens[2]
        else:
            if len(tokens) != 1:
                raise ValueError(f"{method}: malformed capture {tag}")
            value = tokens[0]
        # setprecision(17) default-format doubles: optional sign, then
        # the canonical unsigned form; inf/nan are not a captured
        # operator that can be credited as identical evidence.
        _number(value.removeprefix("-"), f"capture {tag} value")


def audit(folder: Path, captures: Path | None = None) -> dict:
    folder = _directory(folder, "log")
    if captures is not None:
        captures = _directory(captures, "capture")
    seen: set = set()
    records = []
    for method in METHODS:
        path = folder / f"v53_{method}.log"
        payload = _read_evidence(path, f"log {method}", _MAX_LOG_BYTES, seen)
        records.append(parse(payload.decode("utf-8", errors="replace"), method))
    for col in ("A", "b", "x0"):
        if len({r[col] for r in records}) != 1:
            raise ValueError(f"different {col} on six Schur")
    file_hashes = {}
    if captures is not None:
        for tag in ("A", "b", "x0"):
            values = {}
            for method in METHODS:
                file = captures / f"{method}_{tag}.mtx"
                payload = _read_evidence(
                    file, f"capture {method}_{tag}", _MAX_CAPTURE_BYTES, seen
                )
                _validate_capture(payload, tag, method)
                values[method] = hashlib.sha256(payload).hexdigest()
            if len(set(values.values())) != 1:
                raise ValueError(f"different original 4N {tag} bytes")
            file_hashes[tag] = next(iter(values.values()))
    common = [r["common_state_fingerprint"] for r in records if r["available_for_6n"]]
    if len(set(common)) != 1:
        raise ValueError("V53 Krylov baselines are different 6N states")
    return {
        "status": "INCOMPLETE_UNCONVERGED",
        "physically_qualified": False,
        "same_original_4n_A_b_x0": True,
        "same_initial_6n_candidate": True,
        "capture_sha256": file_hashes,
        "matrices_6n_explicitly_equal": False,
        "pcd_jfnk_result": "NOT_RUN_4N_FAILURE",
        "results": records,
    }


def _check_output(inputs: list[Path], output: Path) -> None:
    if output.is_symlink():
        raise ValueError("output must not be a symlink")
    resolved = output.resolve()
    for source in inputs:
        if source.resolve() == resolved:
            raise ValueError("output must not overwrite the V53 evidence")
        if output.exists() and source.exists() and os.path.samefile(source, output):
            raise ValueError("output must not overwrite the V53 evidence")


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
    parser.add_argument("--directory", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--captures", type=Path, required=True)
    args = parser.parse_args(argv)
    inputs = [args.directory / f"v53_{m}.log" for m in METHODS] + [
        args.captures / f"{m}_{tag}.mtx" for m in METHODS for tag in ("A", "b", "x0")
    ]
    try:
        _check_output(inputs, args.output)
        report = audit(args.directory, args.captures)
        _write_atomic(
            args.output,
            json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n",
        )
    except (OSError, ValueError, TypeError) as error:
        print(f"V53 global block proof invalid: {error}", file=sys.stderr)
        return 3
    print(
        json.dumps(
            {"status": report["status"], "methods": len(report["results"])},
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
