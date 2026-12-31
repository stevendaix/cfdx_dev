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


def test_overflowing_rhs_norm_nonzero_residual_not_certified(tmp_path):
    # All entries are finite; the true relative residual exceeds 1e-18.
    diagonal = [
        float.fromhex(x)
        for x in (
            "0x1.1776867c90878p+4",
            "0x1.0f01c0e28f93dp+4",
            "0x1.8a0218e9436ccp+3",
            "0x1.176b5d4f785fap+1",
        )
    ]
    rhs = [
        float.fromhex(x)
        for x in (
            "0x1.1b9ba0ecae88fp+1023",
            "0x1.20c8b90ec6b71p+1023",
            "0x1.0df0dd7c88dcfp+1023",
            "0x1.0c89356b11d8dp+1023",
        )
    ]
    report = analyse(_case(tmp_path, matrix=np.diag(diagonal), rhs=rhs), 1e-18)
    assert report["status"] == "LINEAR_NOT_CERTIFIED"
    assert report["direct_solver_true_relative_residual"] > 1e-18
    json.dumps(report, allow_nan=False)


def test_overflowing_rhs_norm_exact_zero_remains_certified(tmp_path):
    report = analyse(_case(tmp_path, matrix=2.0 * np.eye(4), rhs=[1e308] * 4))
    assert report["status"] == "LINEAR_CERTIFIED"
    assert report["direct_solver_true_relative_residual"] == 0.0


def test_norm_boundary_exact_comparison():
    from fractions import Fraction

    from scripts.analyse_th03_pressure_v5 import (
        _norm_within_target,
        _scaled_relative_norm,
    )

    # These are stored binary64 residual and RHS values, not an exact solve.
    rng = np.random.default_rng(202612311400)
    for _ in range(100):
        residual = rng.normal(size=7) * 1e-16
        rhs = rng.normal(size=7)
        q = _scaled_relative_norm(residual, rhs)
        rn = sum(Fraction(float(x)) ** 2 for x in residual)
        bn = sum(Fraction(float(x)) ** 2 for x in rhs)
        for t in (np.nextafter(q, 0), q, np.nextafter(q, np.inf)):
            assert _norm_within_target(residual, rhs, float(t)) == (
                rn <= Fraction(float(t)) ** 2 * bn
            )


def test_analysis_status_at_rounded_boundary(tmp_path):
    from fractions import Fraction

    from scipy.sparse.linalg import splu

    from scripts.analyse_th03_pressure_v5 import _scaled_relative_norm

    # Derive the target using the actual sparse solver used by the report.
    rng = np.random.default_rng(202612311400)
    for _ in range(12):
        raw = rng.normal(size=(4, 4))
        matrix = raw.T @ raw + np.eye(4)
        rhs = rng.normal(size=4)
        prefix = _case(tmp_path, matrix=matrix, rhs=rhs)
        from scripts.analyse_th03_pressure_v5 import _read_matrix, _read_rhs

        a = _read_matrix(Path(str(prefix) + ".mtx").read_bytes())
        b = _read_rhs(Path(str(prefix) + ".rhs").read_bytes(), 4)
        r = a @ splu(a).solve(b) - b
        if not np.any(r):
            continue
        target = _scaled_relative_norm(r, b)
        rn = sum(Fraction(float(x)) ** 2 for x in r)
        bn = sum(Fraction(float(x)) ** 2 for x in b)
        expected = rn <= Fraction(target) ** 2 * bn
        assert (analyse(prefix, target)["status"] == "LINEAR_CERTIFIED") == expected


def test_exact_norm_subnormal_and_extreme_boundary():
    from scripts.analyse_th03_pressure_v5 import _norm_within_target

    subnormal = float.fromhex("0x0.0000000000001p-1022")
    huge = float.fromhex("0x1.fffffffffffffp+1023")
    assert _norm_within_target(np.array([subnormal]), np.array([1.0]), subnormal)
    assert not _norm_within_target(
        np.array([subnormal, subnormal]), np.array([1.0, 0.0]), subnormal
    )
    assert _norm_within_target(np.array([huge, huge]), np.array([huge, huge]), 1.0)
    assert not _norm_within_target(np.array([huge, huge]), np.array([huge, 0.0]), 1.0)
    assert _norm_within_target(np.array([0.0]), np.array([huge]), subnormal)
