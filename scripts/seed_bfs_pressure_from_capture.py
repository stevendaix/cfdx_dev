"""Create a *non-qualified initial guess* from a captured CFDX pressure solve.

Uses the same CSR/RHS as the real post-boundary, post-gauge SIMPLE operator.
This is an initialization diagnostic, not a replacement for the physical
pressure equation or its original true-residual/conservation gates.

The output carries pressure ``fields/scalar/p`` and, if absent, the explicit
initial U vector so that --initial-velocity-field --initial-pressure-field
can import both without changing the mesh, case BCs, or numerical options.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import stat
import struct
from pathlib import Path

import h5py
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import splu

# Exact producer contract of src/cfdx/core/linalg/linear_system_capture.h:
# canonical decimal metadata/dimensions, canonical lowercase hex (no leading
# zeroes, no 0x), sorted CSR columns, and a trailing FNV-1a fingerprint line.
_DECIMAL = re.compile(r"0|[1-9][0-9]*")
_HEX = re.compile(r"0|[1-9a-f][0-9a-f]*")
_MAX_ROWS = 2_000_000
_MAX_NNZ = 100_000_000
_MAX_BUDGET = 100_000_000
_MAX_LINE = 64


def _as_path(value, label: str) -> Path:
    if not isinstance(value, (str, os.PathLike)):
        raise TypeError(f"{label} must be a path")
    return Path(value)


def _open_regular(path: Path, label: str) -> int:
    """Open a bounded-identity regular file; never a symlink/FIFO/device."""
    try:
        before = path.lstat()
    except OSError as exc:
        raise OSError(f"cannot inspect {label}: {path}") from exc
    if stat.S_ISLNK(before.st_mode) or not stat.S_ISREG(before.st_mode):
        raise ValueError(f"{label} must be a regular file, not a symlink: {path}")
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise OSError(f"cannot open {label}: {path}") from exc
    opened = os.fstat(fd)
    if (opened.st_dev, opened.st_ino) != (before.st_dev, before.st_ino) or not (
        stat.S_ISREG(opened.st_mode)
    ):
        os.close(fd)
        raise ValueError(f"{label} changed while opening it: {path}")
    return fd


def sha256(path: Path) -> str:
    path = _as_path(path, "file to hash")
    digest = hashlib.sha256()
    with os.fdopen(_open_regular(path, "file to hash"), "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _double_from_bits(bits: int) -> float:
    return struct.unpack("<d", struct.pack("<Q", bits))[0]


class _CaptureReader:
    """Single-pass capture reader: parsed bytes are the hashed bytes."""

    def __init__(self, stream) -> None:
        self._stream = stream
        self.digest = hashlib.sha256()
        self._fingerprint = 14695981039346656037

    def line(self) -> str:
        raw = self._stream.readline(_MAX_LINE + 2)
        if not raw:
            raise ValueError("truncated pressure CSR capture")
        if len(raw) > _MAX_LINE + 1 or not raw.endswith(b"\n"):
            raise ValueError("pressure capture line is too long or unterminated")
        self.digest.update(raw)
        try:
            return raw[:-1].decode("ascii")
        except UnicodeDecodeError as exc:
            raise ValueError("pressure capture is not ASCII") from exc

    def finish(self) -> None:
        if self._stream.readline(_MAX_LINE + 2):
            raise ValueError("unexpected trailing data in pressure capture")

    def add_word(self, word: int) -> None:
        for byte in int(word).to_bytes(8, "little"):
            self._fingerprint = ((self._fingerprint ^ byte) * 1099511628211) & (
                (1 << 64) - 1
            )

    @property
    def fingerprint(self) -> int:
        return self._fingerprint


def _decimal(token: str) -> int:
    if len(token) > 10 or _DECIMAL.fullmatch(token) is None:
        raise ValueError("non-canonical decimal token in pressure capture")
    return int(token)


def _hex(token: str) -> int:
    if len(token) > 16 or _HEX.fullmatch(token) is None:
        raise ValueError("non-canonical hex token in pressure capture")
    return int(token, 16)


def _finite_double(bits: int, label: str) -> float:
    value = _double_from_bits(bits)
    if not math.isfinite(value):
        raise ValueError(f"non-finite {label} in pressure capture")
    return value


def read_capture(path: Path) -> tuple[csr_matrix, np.ndarray, dict]:
    path = _as_path(path, "capture")
    with os.fdopen(_open_regular(path, "capture"), "rb") as stream:
        reader = _CaptureReader(stream)
        if reader.line() != "CFDX_LINEAR_REPLAY_V1":
            raise ValueError("not a CFDX pressure CSR capture")
        metadata_tokens = reader.line().split(" ")
        if len(metadata_tokens) != 3:
            raise ValueError("invalid pressure capture metadata")
        metadata = [_decimal(token) for token in metadata_tokens]
        problem, null_space, scaling = metadata
        if not (0 <= problem <= 5 and 0 <= null_space <= 1 and 0 <= scaling <= 4):
            raise ValueError("invalid pressure capture metadata")
        dimension_tokens = reader.line().split(" ")
        if len(dimension_tokens) != 4:
            raise ValueError("invalid pressure capture dimensions")
        rows, columns, nnz, budget = (_decimal(token) for token in dimension_tokens)
        if (
            rows <= 0
            or rows > _MAX_ROWS
            or rows != columns
            or nnz < rows
            or nnz > min(64 * rows, _MAX_NNZ)
            or budget <= 0
            or budget > _MAX_BUDGET
        ):
            raise ValueError("invalid pressure capture dimensions")
        tolerance_bits = _hex(reader.line())
        tolerance = _finite_double(tolerance_bits, "target tolerance")
        if tolerance <= 0.0:
            raise ValueError("pressure capture tolerance must be positive")
        for word in (rows, columns, nnz, problem, null_space, scaling, budget):
            reader.add_word(word)
        reader.add_word(tolerance_bits)

        row_offsets = np.empty(rows + 1, dtype=np.int64)
        previous_offset = 0
        for index in range(rows + 1):
            offset = _hex(reader.line())
            if offset > nnz or offset < previous_offset:
                raise ValueError("invalid CSR row offsets in pressure capture")
            if index == 0 and offset != 0:
                raise ValueError("invalid CSR row offsets in pressure capture")
            row_offsets[index] = offset
            previous_offset = offset
            reader.add_word(offset)
        if row_offsets[-1] != nnz:
            raise ValueError("invalid CSR row offsets in pressure capture")

        column_ids = np.empty(nnz, dtype=np.int32)
        matrix_values = np.empty(nnz, dtype=np.float64)
        for row in range(rows):
            previous_column = -1
            for index in range(row_offsets[row], row_offsets[row + 1]):
                tokens = reader.line().split(" ")
                if len(tokens) != 2:
                    raise ValueError("invalid CSR entry in pressure capture")
                column = _hex(tokens[0])
                value_bits = _hex(tokens[1])
                if column >= rows or column <= previous_column:
                    raise ValueError(
                        "CSR columns must be sorted and in range in pressure capture"
                    )
                column_ids[index] = column
                matrix_values[index] = _finite_double(value_bits, "matrix value")
                previous_column = column
                reader.add_word(column)
                reader.add_word(value_bits)

        rhs = np.empty(rows, dtype=np.float64)
        initial = np.empty(rows, dtype=np.float64)
        for index in range(rows):
            tokens = reader.line().split(" ")
            if len(tokens) != 2:
                raise ValueError("invalid RHS entry in pressure capture")
            rhs_bits = _hex(tokens[0])
            initial_bits = _hex(tokens[1])
            rhs[index] = _finite_double(rhs_bits, "right-hand side")
            initial[index] = _finite_double(initial_bits, "initial guess")
            reader.add_word(rhs_bits)
            reader.add_word(initial_bits)

        checksum = reader.line()
        if _hex(checksum) != reader.fingerprint or checksum != (
            f"{reader.fingerprint:x}"
        ):
            raise ValueError("pressure capture checksum mismatch")
        reader.finish()
        matrix = csr_matrix(
            (matrix_values, column_ids, row_offsets), shape=(rows, rows)
        )
        # Metadata is retained for provenance; the hash covers exactly the
        # bytes parsed above, so a capture swapped afterwards cannot make
        # the report describe different data than it audited.
        return (
            matrix,
            rhs,
            {
                "metadata": metadata,
                "target_tolerance": tolerance,
                "max_iterations": budget,
                "checksum": checksum,
                "capture_sha256": reader.digest.hexdigest(),
            },
        )


def build_seed(case: Path, capture: Path, output: Path, *, blend: float = 1.0) -> dict:
    if not (np.isfinite(blend) and 0.0 < blend <= 1.0):
        raise ValueError("blend must be within (0,1]")
    case, capture, output = case.resolve(), capture.resolve(), output.resolve()
    if not case.is_file() or not capture.is_file() or output == case or output.exists():
        raise ValueError("input capture/case missing, or output would overwrite a file")
    A, b, meta = read_capture(capture)
    with h5py.File(case) as src:
        cells = int(src.attrs["n_cells"])
        if cells != A.shape[0]:
            raise ValueError("captured pressure matrix does not match mesh cell count")
        if "case_setup_json" not in src.attrs:
            raise ValueError("pressure initialization requires a complete CFDX case")
        setup = json.loads(src.attrs["case_setup_json"])
        raw_u = setup["initial_condition"].get("velocity_vector")
        if (
            not isinstance(raw_u, list)
            or len(raw_u) != 3
            or not all(np.isfinite(component) for component in raw_u)
        ):
            raise ValueError("invalid case-declared initial velocity")
        if (
            "fields" in src
            and "scalar" in src["fields"]
            and "p" in src["fields/scalar"]
        ):
            raise ValueError("input already has a pressure field; refuse overwrite")
    lu = splu(A.tocsc())
    pressure = lu.solve(b)
    pressure *= blend
    if not np.isfinite(pressure).all():
        raise ValueError("non-finite pressure seed")
    residual = A @ pressure - blend * b
    relative = float(np.linalg.norm(residual) / max(np.linalg.norm(blend * b), 1e-300))
    if not np.isfinite(relative) or relative > 1e-5:
        raise ArithmeticError("pressure seed is too inaccurate even for initialization")
    output.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(case, output)
    try:
        with h5py.File(output, "r+") as dst:
            fields = dst.require_group("fields")
            scalar = fields.require_group("scalar")
            scalar.create_dataset("p", data=pressure, compression="gzip")
            vectors = fields.require_group("vector")
            if "U" not in vectors:
                velocity = np.broadcast_to(np.array(raw_u)[None, :], (cells, 3))
                vectors.create_dataset("U", data=velocity, compression="gzip")
            dst.attrs["pressure_initialization_status"] = "DIAGNOSTIC_NOT_QUALIFIED"
            dst.attrs["pressure_initialization_capture_sha256"] = sha256(capture)
    except BaseException:
        output.unlink(missing_ok=True)
        raise
    return {
        "status": "DIAGNOSTIC_INITIAL_ONLY_NOT_QUALIFIED",
        "case_sha256": sha256(case),
        "capture_sha256": sha256(capture),
        "output_sha256": sha256(output),
        "pressure_rows": cells,
        "pressure_norm_l2": float(np.linalg.norm(pressure)),
        "pressure_min": float(pressure.min()),
        "pressure_max": float(pressure.max()),
        "seed_linear_true_relative": relative,
        "capture_target_tolerance": meta["target_tolerance"],
        "blend": blend,
        "no_changed_physical_bc_or_tolerance": True,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--capture", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--blend", type=float, default=1.0)
    args = parser.parse_args()
    report = build_seed(args.case, args.capture, args.output, blend=args.blend)
    args.output.with_suffix(".pressure-seed.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
