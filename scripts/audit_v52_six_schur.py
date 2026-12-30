"""Strict same-A,b,x0 review of six *production 4N* coupled Schur attempts.

The 4N Picard saddle operator is a preconditioning reference; it is NOT the
6N Jacobian of F_phys(U,p,k,omega). This tool can never certify a BFS run.
Build the input with scripts/run_bfs_six_schur_v37.py using both
--capture-original-operator and --fingerprint-operator-v40 on <=1500 cells.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import struct
import sys
from pathlib import Path

from bfs_schur_fingerprint_v40 import compare_six_fingerprints, parse_fingerprint
from generate_th03_bfs_case import SCHUR_MODELS
from qualify_bfs_schur_evidence import validate_bfs_evidence
from run_bfs_six_schur_v37 import PRECONDITIONER, physical_input_identity

RESIDUAL = re.compile(r"COUPLED_BLOCK_TRUE_RESIDUAL_V16[^\n]*?full_relative=([^\s]+)")
LINEAR = re.compile(
    r"^BFS_PHASE_V10 iteration=\d+ phase=COUPLED_LINEAR_END "
    r"status=(\d+) iterations=(\d+) true_relative=([^\s]+) "
    r"[^\n]*?resolved_schur=(\w+)",
    re.MULTILINE,
)


def file_sha256(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as inp:
        for chunk in iter(lambda: inp.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _fnv_bytes(value: int, data: bytes) -> int:
    for byte in data:
        value = ((value ^ byte) * 1099511628211) & ((1 << 64) - 1)
    return value


def _word(value: int, word: int) -> int:
    return _fnv_bytes(value, struct.pack("<Q", word))


def _binary64(text: str) -> bytes:
    number = float(text)
    if not math.isfinite(number):
        raise ValueError("nonfinite original 4N coefficient")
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
        i, j = map(int, tokens[:2])
        if not (1 <= i <= rows and 1 <= j <= rows) or (i, j) <= previous:
            raise ValueError("noncanonical original 4N matrix")
        previous = i, j
        count += 1
        if count > nnz:
            raise ValueError("extra original 4N matrix records")
        yield i, j, _binary64(tokens[2])
    if count != nnz:
        raise ValueError("incomplete original 4N matrix")


def capture_fingerprint(path: Path, name: str, rows: int, nnz: int) -> str:
    """Reconstruct the native V40 digest from a V16 exact textual capture.

    The native producer emits round-trip binary64 decimals in CSR order.
    Use little-endian 64-bit words, not the file bytes. Two streaming
    reads of A avoid storing the potentially large coefficient array.
    """
    digest = _word(14695981039346656037, rows)
    if name == "A":
        digest = _word(_word(digest, rows), nnz)
        offsets = [0] * (rows + 1)
        with path.open(encoding="ascii") as stream:
            for i, _, _ in _records(stream, rows, nnz):
                offsets[i] += 1
        for i in range(1, rows + 1):
            offsets[i] += offsets[i - 1]
        for offset in offsets:
            digest = _word(digest, offset)
        with path.open(encoding="ascii") as stream:
            for _, col, bits in _records(stream, rows, nnz):
                digest = _fnv_bytes(_word(digest, col - 1), bits)
    else:
        with path.open(encoding="ascii") as stream:
            if stream.readline().strip() != "%%MatrixMarket matrix array real general":
                raise ValueError("invalid original 4N vector format")
            if stream.readline().split() != [str(rows), "1"]:
                raise ValueError(
                    "original 4N vector dimensions disagree with native log"
                )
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


def audit(campaign: dict, require_captures: bool = True) -> dict:
    names = tuple(SCHUR_MODELS)
    entries = campaign.get("results", [])
    physical = campaign.get("cases", {})
    if (
        len(entries) != len(names)
        or len(physical) != len(names)
        or {r.get("schur") for r in entries} != set(names)
        or set(physical) != set(names)
        or campaign.get("identical_physical_inputs") is not True
    ):
        raise ValueError(
            "six exact Schur configurations and one physical case required"
        )
    # Do not accept six absent or stale metadata values as equality.
    # Re-open each actual case and independently recompute the V37 identity.
    identities = {}
    for method in names:
        entry = physical[method]
        path = Path(entry.get("case", ""))
        if not path.is_file():
            raise ValueError(f"missing physical HDF5 input: {method}")
        identity = physical_input_identity(path)
        if identity["schur"] != method or any(
            entry.get(key) != value for key, value in identity.items()
        ):
            raise ValueError(f"stale or rebound physical HDF5 identity: {method}")
        identities[method] = identity
    physical_sha = {identity["physical_sha256"] for identity in identities.values()}
    cells = {identity["n_cells"] for identity in identities.values()}
    if (
        len(physical_sha) != 1
        or campaign.get("common_physical_sha256") not in physical_sha
    ):
        raise ValueError("different physical HDF5 inputs")
    if len(cells) != 1 or not 1 <= next(iter(cells)) <= 1500:
        raise ValueError("invalid cell count for V16 original 4N capture")
    rows = 4 * next(iter(cells))
    same_fingerprint = compare_six_fingerprints(entries, names)
    hashes = []
    table = []
    evidence_paths = set()
    evidence_inodes = set()

    def unique_evidence(path: Path, method: str, kind: str) -> None:
        # The runner emits a distinct log and a distinct A/b/x0 file for
        # every method, even when their bytes are equal. A shared file
        # cannot establish that the six captures were independently made.
        resolved = path.resolve(strict=True)
        stat = resolved.stat()
        inode = (stat.st_dev, stat.st_ino)
        if resolved in evidence_paths or (stat.st_ino and inode in evidence_inodes):
            raise ValueError(f"reused native evidence file: {method}/{kind}")
        evidence_paths.add(resolved)
        if stat.st_ino:
            evidence_inodes.add(inode)

    for item in entries:
        method = item["schur"]
        log_path = Path(item["log"])
        if not log_path.is_file() or file_sha256(log_path) != item["log_sha256"]:
            raise ValueError(f"missing or mutated execution log: {method}")
        unique_evidence(log_path, method, "log")
        text = log_path.read_text(encoding="utf-8", errors="replace")
        fingerprint = parse_fingerprint(text)
        if (
            fingerprint is None
            or fingerprint != item.get("operator_fingerprint_v40")
            or fingerprint["rows"] != rows
            or not 1 <= fingerprint["nnz"] <= rows * rows
        ):
            raise ValueError(f"missing or inconsistent native 4N fingerprint: {method}")
        if not item.get("operator_capture"):
            if require_captures:
                raise ValueError(f"missing exact original 4N A,b,x0 capture: {method}")
            capture = None
        else:
            capture = item["operator_capture"]
            if set(capture) != {"A", "b", "x0"}:
                raise ValueError(f"incomplete 4N capture: {method}")
            row = {}
            for name in ("A", "b", "x0"):
                if not Path(capture[name]["path"]).is_file():
                    raise ValueError(f"missing {name} capture file: {method}")
                actual = file_sha256(capture[name]["path"])
                if actual != capture[name]["sha256"]:
                    raise ValueError(f"mutated {name} capture file: {method}")
                path = Path(capture[name]["path"])
                unique_evidence(path, method, name)
                if (
                    capture_fingerprint(path, name, rows, fingerprint["nnz"])
                    != fingerprint[name]
                ):
                    raise ValueError(
                        f"original 4N capture disagrees with native fingerprint: {method}/{name}"
                    )
                if file_sha256(path) != actual:
                    raise ValueError(f"changed {name} capture during audit: {method}")
                row[name] = actual
            hashes.append(row)
        values = []
        for raw in RESIDUAL.findall(text):
            try:
                value = float(raw)
            except ValueError as ex:
                raise ValueError(f"unparseable true residual: {method}") from ex
            if not math.isfinite(value) or value < 0.0:
                raise ValueError(f"invalid true residual: {method}")
            values.append(value)
        linear = LINEAR.findall(text)
        if len(linear) > 1:
            raise ValueError(f"multiple frozen 4N Krylov observations: {method}")
        if linear:
            status, iterations, relative, resolved = linear[0]
            if resolved != method:
                raise ValueError(
                    f"silently substituted Schur method: {method} => {resolved}"
                )
            try:
                relative_value = float(relative)
            except ValueError as ex:
                raise ValueError(f"malformed Krylov true residual: {method}") from ex
            if not math.isfinite(relative_value) or relative_value < 0.0:
                raise ValueError(f"nonfinite Krylov true residual: {method}")
            true_relative = relative_value
            solver_iterations = int(iterations)
            solver_converged = int(status) == 0
        else:
            true_relative = values[-1] if values else None
            solver_iterations = None
            solver_converged = False
        # A stored campaign summary is not a returned-state certificate.
        reported_nonlinear = item.get("nonlinear_convergence_proven") is True
        verified_nonlinear = False
        run_dir = item.get("run_dir")
        exit_code = item.get("exit_code")
        if (
            reported_nonlinear
            and isinstance(run_dir, str)
            and run_dir
            and type(exit_code) is int
        ):
            evidence = validate_bfs_evidence(
                Path(run_dir),
                exit_code,
                algorithm="coupled",
                schur=method,
                preconditioner=PRECONDITIONER,
                case_sha256=identities[method]["case_sha256"],
                case_path=Path(physical[method]["case"]),
            )
            verified_nonlinear = evidence["nonlinear_v8_proven"] is True
        table.append(
            {
                "schur": method,
                "execution": item.get("execution"),
                "first_blocker": item.get("first_blocker", {}).get("first_blocker"),
                "wall_seconds": item.get("wall_seconds"),
                "last_4n_true_relative": true_relative,
                "4n_linear_iterations": solver_iterations,
                "4n_linear_solver_converged": solver_converged,
                "nonlinear_convergence_reported": reported_nonlinear,
                "nonlinear_converged": verified_nonlinear,
                "6n_jfnk_preconditioner_qualified": False,
            }
        )
    same_sha = len(hashes) == 6 and all(
        len({row[name] for row in hashes}) == 1 for name in ("A", "b", "x0")
    )
    return {
        "schema": "CFDX-V52-SIX-SCHUR-COMMON-4N-AUDIT/1",
        "n_cells": next(iter(physical.values()))["n_cells"],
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


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        result = audit(json.loads(args.campaign.read_text(encoding="utf-8")))
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(
            json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8",
        )
        print("V52 six Schur: " + result["status"] + "; 6N JFNK=NOT_QUALIFIED")
        return 0 if result["status"] == "COMPARABLE_4N_ONLY" else 2
    except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError) as error:
        print(f"V52 six Schur proof invalid: {error}", file=sys.stderr)
        return 3


if __name__ == "__main__":
    raise SystemExit(main())
