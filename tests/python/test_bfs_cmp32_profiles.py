"""Diagnostic sampling must not turn a partial calculation into validation."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from compare_bfs_cmp32 import REFERENCE, compare


def snapshot(path):
    rows = ["x_h,y_h,u_uref,v_uref,iterations,converged,scheme"]
    for x in (0.25, 5, 11):
        for y in (0.01, 3, 8.99):
            rows.append(f"{x},{y},{x * y},{x - y},60,0,vanleer")
    path.write_text("\n".join(rows))
    return rows


def test_cmp32_bilinear_interpolation(tmp_path):
    path = tmp_path / "profile.csv"
    snapshot(path)
    result = compare(path)
    x, y, u, v = np.loadtxt(REFERENCE, delimiter=",", skiprows=1).T
    assert result["overall"]["u_rmse"] == pytest.approx(
        np.sqrt(np.mean((x * y - u) ** 2))
    )
    assert result["overall"]["v_rmse"] == pytest.approx(
        np.sqrt(np.mean((x - y - v) ** 2))
    )
    assert result["overall"]["points"] == 112
    assert result["stations"][6]["points"] == 28
    assert not result["qualified"] and not result["converged"]


@pytest.mark.parametrize("defect", ["missing", "duplicate", "nan", "mixed", "short"])
def test_cmp32_reject_bad_snapshots(tmp_path, defect):
    path = tmp_path / "profile.csv"
    rows = snapshot(path)
    if defect == "missing":
        rows.pop()
    elif defect == "duplicate":
        rows.append(rows[1])
    elif defect == "nan":
        rows[1] = rows[1].replace("0.25,", "nan,")
    elif defect == "mixed":
        rows[2] = rows[2].replace(",60,", ",61,")
    else:
        rows = rows[:-3]
    path.write_text("\n".join(rows))
    with pytest.raises(ValueError):
        compare(path)


def test_ldv_parallel_wall_runs():
    # Table C.1, R.ST0, LR=2, x/h = 1, 4, 6, 10. U and V are divided by Ur.
    data = np.loadtxt(REFERENCE, delimiter=",", skiprows=1)
    assert data.shape == (112, 4)
    np.testing.assert_allclose(
        data[::28],
        [
            [1, 0.1, -0.008, -0.005],
            [4, 0.1, -0.171, -0.014],
            [6, 0.1, 0.147, -0.052],
            [10, 0.1, 0.418, -0.029],
        ],
    )
    for station in (1, 4, 6, 10):
        y = data[data[:, 0] == station, 1]
        assert len(y) == 28 and np.all(np.diff(y) > 0)
