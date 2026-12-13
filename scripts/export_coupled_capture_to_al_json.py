#!/usr/bin/env python3
"""Convert a CFDX V16 monolithic capture into the dense AL prototype input.

The exporter assumes the documented CFDX ordering [u_x, u_y, u_z, p], with
three cell-centred velocity components followed by one pressure unknown per
cell. It preserves the assembled/gauged blocks exactly. The experimental
metric is W=I and the augmentation lift is H=G; these choices are explicit
research settings, not a production or physical-qualification claim.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import TextIO

import numpy as np


def _data_lines(stream: TextIO):
    for line in stream:
        stripped = line.strip()
        if stripped and not stripped.startswith("%"):
            yield stripped


def read_matrix_market(path: Path) -> np.ndarray:
    with path.open("r", encoding="ascii") as stream:
        banner = stream.readline().strip().lower().split()
        if len(banner) != 5 or banner[:3] != ["%%matrixmarket", "matrix", "coordinate"]:
            raise ValueError(f"{path}: expected Matrix-Market coordinate matrix")
        if banner[3] != "real" or banner[4] != "general":
            raise ValueError(f"{path}: only real/general matrices are supported")
        lines = iter(_data_lines(stream))
        rows, cols, count = map(int, next(lines).split())
        if count < 0:
            raise ValueError(f"{path}: matrix entry count must be non-negative")
        matrix = np.zeros((rows, cols), dtype=float)
        for _ in range(count):
            row_token, col_token, value = next(lines).split()
            row, col = int(row_token), int(col_token)
            if not (1 <= row <= rows and 1 <= col <= cols):
                raise ValueError(
                    f"{path}: coordinate ({row}, {col}) out of bounds "
                    f"for {rows}x{cols} matrix"
                )
            matrix[row - 1, col - 1] += float(value)
        if next(lines, None) is not None:
            raise ValueError(f"{path}: unexpected trailing matrix data")
    if not np.isfinite(matrix).all():
        raise ValueError(f"{path}: matrix contains non-finite values")
    return matrix


def read_matrix_market_vector(path: Path) -> np.ndarray:
    with path.open("r", encoding="ascii") as stream:
        banner = stream.readline().strip().lower().split()
        if len(banner) != 5 or banner[:3] != ["%%matrixmarket", "matrix", "array"]:
            raise ValueError(f"{path}: expected Matrix-Market array vector")
        if banner[3] != "real" or banner[4] != "general":
            raise ValueError(f"{path}: only real/general vectors are supported")
        lines = iter(_data_lines(stream))
        rows, cols = map(int, next(lines).split())
        if cols != 1:
            raise ValueError(f"{path}: expected one-column vector")
        values = np.asarray([float(next(lines)) for _ in range(rows)], dtype=float)
        if next(lines, None) is not None:
            raise ValueError(f"{path}: unexpected trailing vector data")
    if not np.isfinite(values).all():
        raise ValueError(f"{path}: vector contains non-finite values")
    return values


def convert(
    prefix: Path, nx: int, ny: int, reynolds: float, gammas: list[float]
) -> dict:
    matrix = read_matrix_market(Path(f"{prefix}_A.mtx"))
    rhs = read_matrix_market_vector(Path(f"{prefix}_b.mtx"))
    initial_guess = read_matrix_market_vector(Path(f"{prefix}_x0.mtx"))
    cells = nx * ny
    n_velocity, n_pressure = 3 * cells, cells
    if matrix.shape != (4 * cells, 4 * cells):
        raise ValueError(
            f"captured matrix shape {matrix.shape} does not match 4*nx*ny={4 * cells}; "
            "check mesh dimensions and CFDX unknown ordering"
        )
    if rhs.shape != (4 * cells,) or initial_guess.shape != (4 * cells,):
        raise ValueError("captured RHS/guess lengths do not match the requested grid")
    A = matrix[:n_velocity, :n_velocity]
    G = matrix[:n_velocity, n_velocity:]
    D = matrix[n_velocity:, :n_velocity]
    C = matrix[n_velocity:, n_velocity:]
    return {
        "A": A.tolist(),
        "G": G.tolist(),
        "D": D.tolist(),
        "C": C.tolist(),
        "H": G.tolist(),
        "W": np.eye(n_pressure).tolist(),
        "f": rhs[:n_velocity].tolist(),
        "g": rhs[n_velocity:].tolist(),
        "gamma": gammas,
        "metadata": {
            "source": "CFDX real finite-volume driven cavity capture",
            "capture_prefix": str(prefix),
            "reynolds": reynolds,
            "grid_cells": [nx, ny],
            "cells": cells,
            "unknown_order": "[u_x(0:nc), u_y(0:nc), u_z(0:nc), p(0:nc)]",
            "pressure_gauge": "preserved from captured solver matrix and RHS",
            "augmentation_lift": "H=G (captured discrete pressure-gradient block)",
            "pressure_metric": "W=I (experimental dimensionless metric)",
            "initial_guess_l2": float(np.linalg.norm(initial_guess)),
            "qualification": "exploratory only; no production integration or physical qualification",
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "prefix", type=Path, help="prefix passed to CFDX_CAPTURE_COUPLED_PREFIX"
    )
    parser.add_argument("--nx", type=int, required=True)
    parser.add_argument("--ny", type=int, required=True)
    parser.add_argument("--reynolds", type=float, default=100.0)
    parser.add_argument("--gamma", type=float, nargs="+", default=[0.1, 0.5, 1.0, 5.0])
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args()
    if (
        args.nx < 1
        or args.ny < 1
        or not np.isfinite(args.reynolds)
        or args.reynolds <= 0
    ):
        parser.error("nx, ny and Reynolds number must be positive")
    if any(not np.isfinite(value) or value <= 0 for value in args.gamma):
        parser.error("gamma values must be finite and positive")
    payload = convert(args.prefix, args.nx, args.ny, args.reynolds, args.gamma)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(
        f"CFDX_AL_INPUT: {args.output} velocity={3 * args.nx * args.ny} pressure={args.nx * args.ny}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
