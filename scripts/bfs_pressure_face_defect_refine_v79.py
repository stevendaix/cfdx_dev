"""One read-only Newton defect correction of a captured CFDX face residual.

The original V18 CSR Jacobian is used as an INEXACT inverse. The candidate
pressure is not committed: rerun the native V79 probe to recompute the real
Rhie-Chow residual on the original face connectivity before deciding anything.

Inputs are parsed strictly and fail-closed, in the exact producer forms:
MatrixMarket ``coordinate real general`` (C++ pressure dump) or ``symmetric``
(SciPy fixture), one canonical RHS value per line, and the V79 split /
face-defect files with their magic, ``n nnz`` header and one entry per line.
Each input is read once as a bounded regular non-symlink file. Outputs are
validated before anything is written, then written atomically, never through
a symlink, onto a non-regular file, or over an input.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import splu

from scripts.bfs_pressure_precision_oracle_v79 import (
    _ascii_lines,
    _atomic_write,
    _check_output_target,
    _checked_path,
    _finite_report_value,
    _parse_float,
    _parse_int,
    _parse_matrix,
    _parse_rhs,
    _read_bounded,
    extended_residual,
)

_SPLIT_MAGIC = "CFDX_PRESSURE_SPLIT_V79"
_DEFECT_MAGIC = "CFDX_PRESSURE_FACE_DEFECT_V79"
_OUTPUT_NAMES = ("oracle_face_corrected_v79.split", "face_defect_refinement_v79.json")


def _checked_dimensions(n, nnz):
    if type(n) is not int or type(nnz) is not int or n < 1 or nnz < 1:
        raise ValueError("matrix dimensions must be positive integers")
    return n, nnz


def _parse_headed(data, label, magic, n, nnz, columns):
    lines = _ascii_lines(data, label)
    if len(lines) != n + 2 or lines[0] != magic:
        raise ValueError(f"invalid {label} form")
    header = lines[1].split(" ")
    if len(header) != 2:
        raise ValueError(f"{label} header must hold 'n nnz'")
    file_n = _parse_int(header[0], "row count")
    file_nnz = _parse_int(header[1], "nnz")
    if (file_n, file_nnz) != (n, nnz):
        raise ValueError(f"{label} is not for this pressure matrix")
    rows = []
    for line in lines[2:]:
        tokens = line.split(" ")
        if len(tokens) != columns:
            raise ValueError(f"{label} entries must hold {columns} value(s) per line")
        rows.append([_parse_float(token) for token in tokens])
    return np.asarray(rows, dtype=np.float64)


def read_split(path, n, nnz):
    n, nnz = _checked_dimensions(n, nnz)
    text = _checked_path(path)
    data, _ = _read_bounded(text)
    values = _parse_headed(data, text, _SPLIT_MAGIC, n, nnz, 2)
    return values[:, 0].copy(), values[:, 1].copy()


def read_defect(path, n, nnz):
    n, nnz = _checked_dimensions(n, nnz)
    text = _checked_path(path)
    data, _ = _read_bounded(text)
    return _parse_headed(data, text, _DEFECT_MAGIC, n, nnz, 1)[:, 0].copy()


def refine(matrix, rhs, split, defect_path, output_dir):
    if np.finfo(np.longdouble).nmant <= np.finfo(np.float64).nmant:
        raise ValueError("extended long double unavailable on this architecture")
    matrix_text = _checked_path(matrix)
    rhs_text = _checked_path(rhs)
    split_text = _checked_path(split)
    defect_text = _checked_path(defect_path)
    out = Path(_checked_path(output_dir))
    if out.is_symlink():
        raise ValueError("output directory must not be a symlink")
    if out.exists() and not out.is_dir():
        raise ValueError(f"output directory is not a directory: {out}")
    protected = set()
    for text in (matrix_text, rhs_text, split_text, defect_text):
        protected.add(str(Path(text).resolve()))
        try:
            info = os.stat(text)
        except OSError:
            continue
        protected.add((info.st_dev, info.st_ino))
    for name in _OUTPUT_NAMES:
        _check_output_target(out / name, protected)

    matrix_bytes, _ = _read_bounded(matrix_text)
    rhs_bytes, _ = _read_bounded(rhs_text)
    a, _diag = _parse_matrix(matrix_bytes, matrix_text)
    n = a.shape[0]
    b = _parse_rhs(rhs_bytes, rhs_text, n)
    high, low = read_split(split_text, n, a.nnz)
    defect = read_defect(defect_text, n, a.nnz)
    try:
        lu = splu(a.tocsc(), permc_spec="COLAMD")
        increment = lu.solve(defect)
    except RuntimeError as exc:
        raise ValueError(f"direct solve failed: {exc}") from None
    if increment.shape != defect.shape or not np.all(np.isfinite(increment)):
        raise ValueError("invalid Newton correction")
    ld = np.longdouble
    extended = high.astype(ld) + low.astype(ld) + increment.astype(ld)
    new_high = extended.astype(np.float64)
    new_low = (extended - new_high.astype(ld)).astype(np.float64)
    if not (np.all(np.isfinite(new_high)) and np.all(np.isfinite(new_low))):
        raise ValueError("corrected split is not representable in float64")
    _, csr_before = extended_residual(a, b, high, low)
    _, csr_after = extended_residual(a, b, new_high, new_low)
    # Scaled in extended precision: plain fp64 norms overflow for extreme
    # (but finite) captures and would report Infinity or NaN.
    defect_ld = defect.astype(ld)
    b_ld = b.astype(ld)
    face_before = _finite_report_value(
        np.sqrt(np.sum(defect_ld * defect_ld, dtype=ld))
        / np.sqrt(np.sum(b_ld * b_ld, dtype=ld)),
        "physical face defect ratio",
    )
    rep = {
        "schema": "CFDX-FACE-DEFECT-CORRECTION-V79/1",
        "csr_before": csr_before,
        "csr_after": csr_after,
        "physical_face_before": face_before,
        "physical_face_after": "REQUIRES_NATIVE_REEVALUATION",
        "inexact_jacobian": True,
        "original_gate": 1e-11,
        "native_linear_certificates": False,
        "production_commit_authorized": False,
    }
    split_lines = [
        _SPLIT_MAGIC,
        f"{n} {a.nnz}",
        *(f"{h:.17g} {l:.17g}" for h, l in zip(new_high, new_low)),
    ]
    split_payload = ("\n".join(split_lines) + "\n").encode("ascii")
    json_payload = (json.dumps(rep, indent=2, allow_nan=False) + "\n").encode()

    out.mkdir(parents=True, exist_ok=True)
    if out.is_symlink() or not out.is_dir():
        raise ValueError(f"output directory is not a directory: {out}")
    for name in _OUTPUT_NAMES:
        _check_output_target(out / name, protected)
    _atomic_write(out / _OUTPUT_NAMES[0], split_payload)
    _atomic_write(out / _OUTPUT_NAMES[1], json_payload)
    return rep


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    seen = [token.split("=", 1)[0] for token in argv if token.startswith("--")]
    if len(seen) != len(set(seen)):
        print("error: duplicate option", file=sys.stderr)
        return 2
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for name in ("matrix", "rhs", "split", "face-defect", "output-dir"):
        p.add_argument("--" + name, required=True, type=Path)
    try:
        args = p.parse_args(argv)
    except SystemExit as exc:
        return int(exc.code or 0)
    try:
        rep = refine(
            args.matrix, args.rhs, args.split, args.face_defect, args.output_dir
        )
    except (ValueError, OSError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(rep, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
