"""Fail-closed validation for the TH03 pressure-matrix certificate."""

import json
import os
from pathlib import Path

import numpy as np
import pytest
from scipy.io import mmwrite
from scipy.sparse import csr_matrix

from scripts.analyse_th03_pressure_v5 import analyse, main


def _case(tmp_path: Path, matrix=None, rhs=(1.0, 0.0), raw_mtx=None, raw_rhs=None):
    prefix = tmp_path / "case"
    if raw_mtx is not None:
        Path(str(prefix) + ".mtx").write_text(raw_mtx, encoding="ascii")
    else:
        mmwrite(
            str(prefix) + ".mtx",
            csr_matrix(
                np.array(matrix if matrix is not None else [[2.0, -1.0], [-1.0, 2.0]])
            ),
        )
    if raw_rhs is not None:
        Path(str(prefix) + ".rhs").write_text(raw_rhs, encoding="ascii")
    else:
        np.savetxt(str(prefix) + ".rhs", list(rhs))
    return prefix


def test_nominal_unchanged(tmp_path):
    report = analyse(_case(tmp_path))
    assert report["status"] == "LINEAR_CERTIFIED"
    assert report["condition_1_estimate"] == pytest.approx(3.0)
    json.dumps(report, allow_nan=False)


@pytest.mark.parametrize("target", [True, "1e-3", float("nan"), float("inf"), 0, -1])
def test_target_exact(tmp_path, target):
    with pytest.raises(ValueError):
        analyse(_case(tmp_path), target)


@pytest.mark.parametrize(
    "raw_mtx",
    [
        "%%MatrixMarket matrix coordinate complex general\n2 2 2\n1 1 2 1\n2 2 2 0\n",
        "%%MatrixMarket matrix coordinate pattern general\n2 2 2\n1 1\n2 2\n",
        "%%MatrixMarket matrix array real general\n2 2\n2\n0\n0\n2\n",
        "%%MatrixMarket matrix coordinate real general\n1000000000 1000000000 1\n1 1 1\n",
        "%%MatrixMarket matrix coordinate real general\n2 3 1\n1 1 1\n",
        "%%MatrixMarket matrix coordinate real general\n0 0 0\n",
        "not a banner\n2 2 1\n1 1 1\n",
    ],
)
def test_matrix_header_rejected(tmp_path, raw_mtx):
    with pytest.raises(ValueError):
        analyse(_case(tmp_path, raw_mtx=raw_mtx))


@pytest.mark.parametrize(
    "raw_rhs",
    [
        "1 2\n3 4\n",
        "1\n",
        "1\n0\n5\n",
        "nan\n0\n",
        "1e999\n0\n",
        "1\n# comment\n",
        "\n1\n0\n",
    ],
)
def test_rhs_strict(tmp_path, raw_rhs):
    with pytest.raises(ValueError):
        analyse(_case(tmp_path, raw_rhs=raw_rhs))


def test_singular_clean_error(tmp_path):
    with pytest.raises(ValueError, match="singular|factor"):
        analyse(_case(tmp_path, matrix=[[1.0, 1.0], [1.0, 1.0]]))


def test_extreme_scales_stay_json_finite(tmp_path):
    report = analyse(
        _case(tmp_path, matrix=[[1e308, 0.0], [0.0, 1e-308]], rhs=(1.0, 1.0))
    )
    json.dumps(report, allow_nan=False)
    assert report["status"] == "LINEAR_CERTIFIED"
    assert report["condition_1_estimate"] is None or np.isfinite(
        report["condition_1_estimate"]
    )


def test_huge_rhs_scaled_residual(tmp_path):
    report = analyse(
        _case(tmp_path, matrix=[[2.0, 0.0], [0.0, 2.0]], rhs=(1e308, 1e308))
    )
    assert report["status"] == "LINEAR_CERTIFIED"
    json.dumps(report, allow_nan=False)


def test_fifo_rejected_without_hang(tmp_path):
    prefix = _case(tmp_path)
    os.remove(str(prefix) + ".rhs")
    os.mkfifo(str(prefix) + ".rhs")
    with pytest.raises(ValueError):
        analyse(prefix)


def test_main_output_exclusive_and_never_overwrites_input(tmp_path, capsys):
    prefix = _case(tmp_path)
    link = tmp_path / "link.json"
    link.symlink_to(str(prefix) + ".rhs")
    assert main([str(prefix), "--output", str(link)]) == 2
    assert "1.000000000000000000e+00" in Path(str(prefix) + ".rhs").read_text()
    out = tmp_path / "out.json"
    assert main([str(prefix), "--output", str(out)]) == 0
    assert main([str(prefix), "--output", str(out)]) == 2  # rerun refused
    assert main([str(prefix), "--output", str(tmp_path / "missing" / "o.json")]) == 2
    assert main([str(prefix), "--tolerance", "nan"]) == 2
    assert "Traceback" not in capsys.readouterr().err
