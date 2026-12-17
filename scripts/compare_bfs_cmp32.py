"""Diagnostic LDV errors for Cartesian CMP32 Pitot snapshots, including unfinished runs."""

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

# AGARD CMP32 cmp32d01.dat, parallel wall, R.ST0, runs 53, 48, 45, 41.
REFERENCE = Path(__file__).resolve().parents[1] / "benchmarks/cmp32_ldv.csv"


def compare(snapshot):
    cells = {}
    metadata = set()
    with Path(snapshot).open(newline="") as stream:
        for row in csv.DictReader(stream):
            x, y, u, v = (float(row[k]) for k in ("x_h", "y_h", "u_uref", "v_uref"))
            if not all(map(math.isfinite, (x, y, u, v))):
                raise ValueError("Nonfinite CMP32 cell")
            # Remove roundoff in the geometric centroids of this Cartesian mesh.
            key = round(x, 8), round(y, 8)
            if key in cells:
                raise ValueError("Duplicate CMP32 cell")
            cells[key] = (u, v)
            metadata.add((int(row["iterations"]), int(row["converged"]), row["scheme"]))
    if len(metadata) != 1:
        raise ValueError("Expected one nonempty snapshot")
    steps, converged, scheme = metadata.pop()
    if (
        steps < 1
        or converged not in (0, 1)
        or scheme not in ("tvd", "vanleer", "vanalbada")
    ):
        raise ValueError("Invalid snapshot metadata")
    xs = sorted({x for x, _ in cells})
    ys = sorted({y for _, y in cells})
    if len(cells) != len(xs) * len(ys) or min(len(xs), len(ys)) < 2:
        raise ValueError("Incomplete Cartesian grid")
    field = np.array([[cells[x, y] for y in ys] for x in xs])
    reference = np.loadtxt(REFERENCE, delimiter=",", skiprows=1)
    if reference.shape != (112, 4) or not np.isfinite(reference).all():
        raise ValueError("Invalid CMP32 reference")
    errors = {}

    def metrics(values):
        rms = np.sqrt(np.mean(np.square(values), axis=0))
        return {"points": len(values), "u_rmse": float(rms[0]), "v_rmse": float(rms[1])}

    for station in (1, 4, 6, 10):
        data = reference[reference[:, 0] == station]
        if (
            len(data) != 28
            or not xs[0] <= station <= xs[-1]
            or data[:, 1].min() < ys[0]
            or data[:, 1].max() > ys[-1]
        ):
            raise ValueError("Unresolved LDV station")
        i = max(1, int(np.searchsorted(xs, station)))
        weight = (station - xs[i - 1]) / (xs[i] - xs[i - 1])
        column = (1 - weight) * field[i - 1] + weight * field[i]
        interpolated = np.column_stack(
            [np.interp(data[:, 1], ys, col) for col in column.T]
        )
        errors[station] = interpolated - data[:, 2:]
    return {
        "iterations": steps,
        "scheme": scheme,
        "converged": bool(converged),
        "qualified": False,
        "stations": {x: metrics(e) for x, e in errors.items()},
        "overall": metrics(np.concatenate(list(errors.values()))),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    print(json.dumps(compare(parser.parse_args().snapshot), indent=2, allow_nan=False))
