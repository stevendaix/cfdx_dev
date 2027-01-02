"""Fail-closed validation for the V11 true-linear-residual audit.

Producer form: C++ ``CFDX_PRESSURE_DUMP_PREFIX`` pair (MatrixMarket
``coordinate real general``, CSR entries at ``setprecision(17)``, one RHS
value per line); SciPy ``mmwrite`` symmetric fixtures stay accepted, as in
the neighbouring V15 audit. Anything else must be rejected, never
credited, and hostile files must not hang or be overwritten.
"""

import os
from pathlib import Path

import pytest

from scripts.audit_true_linear_residual_v11 import audit, main

MTX = (
    "%%MatrixMarket matrix coordinate real general\n"
    "2 2 4\n"
    "1 1 2\n"
    "1 2 -1\n"
    "2 1 -1\n"
    "2 2 2\n"
)
RHS = "1\n0\n"


def _pair(tmp_path: Path, mtx: str = MTX, rhs: str = RHS) -> Path:
    prefix = tmp_path / "dump"
    Path(str(prefix) + ".mtx").write_text(mtx)
    Path(str(prefix) + ".rhs").write_text(rhs)
    return prefix


def test_producer_pair_certifies(tmp_path):
    result = audit(_pair(tmp_path), target=1e-12)
    assert result["linear_status"] == "CERTIFIED"
    assert result["matrix_size"] == 2
    assert result["nonzero_entries"] == 4


@pytest.mark.parametrize(
    "target", [True, "1e-11", None, float("nan"), float("inf"), 0, -1e-11, 1, 10]
)
def test_target_must_be_a_bounded_number(tmp_path, target):
    with pytest.raises(ValueError):
        audit(_pair(tmp_path), target=target)


@pytest.mark.parametrize(
    "mtx",
    [
        MTX.replace("real general", "pattern general"),
        MTX.replace("real general", "real hermitian"),
        MTX.replace("2 2 4", "2 2 5"),  # declared nnz != body
        MTX.replace("1 2 -1\n", "1 1 -1\n"),  # duplicate entry (summed by mmread)
        MTX.replace("1 2 -1\n2 1 -1\n", "2 1 -1\n1 2 -1\n"),  # unsorted
        MTX.replace("1 1 2", "1 1 +2"),
        MTX.replace("1 1 2", "1 1 2_0"),
        MTX.replace("1 1 2", "01 1 2"),
        MTX.replace("1 1 2", "1 1 .5"),
        MTX.replace("1 1 2", "1 1 nan"),
        MTX.replace("1 1 2", "1 1 1e999"),
        MTX.replace("1 1 2", "1 1 1e-999"),  # underflows to credited zero
        MTX.replace("1 1 2", "1 1 2 9"),  # extra token
        MTX.replace("2 2 4", "2 2 0"),
        MTX.replace("\n", "\r\n"),
        MTX.rstrip("\n"),
        MTX + "\n",
        MTX.replace("2 2 4\n", "2 2 4\n% comment after size\n"),
    ],
)
def test_nonproducer_matrix_rejected(tmp_path, mtx):
    with pytest.raises(ValueError):
        audit(_pair(tmp_path, mtx=mtx))


@pytest.mark.parametrize(
    "rhs",
    [
        "1 0\n0\n",  # two values on one line
        "1\n",  # wrong length
        "1\n0\n0\n",
        "# comment\n1\n0\n",
        "+1\n0\n",
        "1_0\n0\n",
        ".5\n0\n",
        "nan\n0\n",
        "inf\n0\n",
        "1e999\n0\n",
        "1e-999\n0\n",
        "0\n0\n",  # zero RHS
        "1\n0",  # no final newline
        "1\r\n0\r\n",
        " 1\n0\n",
    ],
)
def test_nonproducer_rhs_rejected(tmp_path, rhs):
    with pytest.raises(ValueError):
        audit(_pair(tmp_path, rhs=rhs))


def test_singular_matrix_fails_closed(tmp_path):
    mtx = (
        "%%MatrixMarket matrix coordinate real general\n2 2 4\n"
        "1 1 1\n1 2 1\n2 1 1\n2 2 1\n"
    )
    with pytest.raises(ValueError):
        audit(_pair(tmp_path, mtx=mtx, rhs="1\n1\n"))


def test_huge_finite_rhs_does_not_fake_zero_ratio(tmp_path):
    # FP64 norm of [1e308, 1e308] overflows to inf; the old ratio became 0.
    diag = "%%MatrixMarket matrix coordinate real general\n2 2 2\n1 1 3\n2 2 3\n"
    result = audit(_pair(tmp_path, mtx=diag, rhs="1e308\n1e308\n"), target=1e-11)
    assert result["extended_accumulation_l2_relative_true_residual"] > 0
    assert result["linear_status"] == "CERTIFIED"


def test_subnormal_rhs_not_rejected_as_zero(tmp_path):
    # The FP64 solution underflows to zero, so the honest verdict is
    # NOT_CERTIFIED with a relative residual of 1, not a zero-RHS error.
    result = audit(_pair(tmp_path, rhs="5e-324\n0\n"), target=1e-11)
    assert result["linear_status"] == "NOT_CERTIFIED"
    assert result["extended_accumulation_l2_relative_true_residual"] == pytest.approx(
        1.0
    )


def test_symlink_input_rejected(tmp_path):
    prefix = _pair(tmp_path)
    real = tmp_path / "real.mtx"
    Path(str(prefix) + ".mtx").rename(real)
    Path(str(prefix) + ".mtx").symlink_to(real)
    with pytest.raises(ValueError):
        audit(prefix)


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO support")
def test_fifo_input_does_not_hang(tmp_path):
    prefix = _pair(tmp_path)
    Path(str(prefix) + ".rhs").unlink()
    os.mkfifo(str(prefix) + ".rhs")
    with pytest.raises(ValueError):
        audit(prefix)


def test_missing_input_is_value_error(tmp_path):
    with pytest.raises(ValueError):
        audit(tmp_path / "absent")


def test_cli_rejects_abbreviation_and_duplicates(tmp_path, capsys):
    prefix = _pair(tmp_path)
    assert main([str(prefix), "--tol", "1e-11"]) == 2
    assert main([str(prefix), "--tolerance", "1e-11", "--tolerance", "1e-12"]) == 2
    assert main([str(prefix), "--tolerance", "nan"]) == 2
    assert main([str(prefix), "--tolerance", "1_0"]) == 2
    capsys.readouterr()


def test_cli_json_must_not_overwrite_input_or_follow_symlink(tmp_path):
    prefix = _pair(tmp_path)
    mtx = Path(str(prefix) + ".mtx")
    before = mtx.read_text()
    assert main([str(prefix), "--json", str(mtx)]) == 2
    assert mtx.read_text() == before
    link = tmp_path / "link.json"
    target = tmp_path / "target.json"
    target.write_text("keep\n")
    link.symlink_to(target)
    assert main([str(prefix), "--json", str(link)]) == 2
    assert target.read_text() == "keep\n"


def test_cli_json_writes_atomically_and_reports(tmp_path, capsys):
    prefix = _pair(tmp_path)
    out = tmp_path / "out.json"
    assert main([str(prefix), "--json", str(out)]) == 0
    assert '"CERTIFIED"' in out.read_text()
    assert '"CERTIFIED"' in capsys.readouterr().out


def test_cli_invalid_input_is_clean_error(tmp_path, capsys):
    prefix = _pair(tmp_path, rhs="nan\n0\n")
    assert main([str(prefix)]) == 2
    captured = capsys.readouterr()
    assert "Traceback" not in captured.err
