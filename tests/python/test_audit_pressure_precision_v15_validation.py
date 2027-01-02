"""Fail-closed producer-exact validation for the V15 pressure precision audit.

Producer forms: the C++ ``CFDX_PRESSURE_DUMP_PREFIX`` pair (MatrixMarket
``coordinate real general`` plus one RHS value per line, both written with
``setprecision(17)``) and the SciPy fixture pair (``mmwrite`` symmetric
coordinate matrix plus ``savetxt`` RHS). Anything else must be rejected
instead of being coerced, summed, truncated or silently reinterpreted.
"""

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from scripts import audit_pressure_precision_v15 as audit
from scripts.audit_pressure_precision_v15 import inspect, main

GENERAL = (
    "%%MatrixMarket matrix coordinate real general\n2 2 4\n1 1 4\n1 2 1\n2 1 1\n2 2 3\n"
)
RHS = "1\n2\n"


def _pair(tmp_path: Path, matrix: str = GENERAL, rhs: str = RHS):
    matrix_path = tmp_path / "A.mtx"
    rhs_path = tmp_path / "b.rhs"
    matrix_path.write_text(matrix, encoding="ascii")
    rhs_path.write_text(rhs, encoding="ascii")
    return matrix_path, rhs_path


def test_cpp_producer_pair_and_schema_unchanged(tmp_path: Path):
    matrix, rhs = _pair(tmp_path)
    result = inspect(matrix, rhs, 1e-11, 2)
    assert set(result) == {
        "status",
        "n",
        "nonzeros",
        "tolerance",
        "initial_true_residual_fp64",
        "best_true_residual_fp64",
        "initial_gate_passed",
        "any_refinement_passed_original_gate",
        "observations",
        "physical_qualification",
    }
    assert result["status"] == "DIAGNOSTIC_ONLY_NOT_QUALIFIED"
    assert result["physical_qualification"] == "NOT_QUALIFIED"
    assert result["n"] == 2
    assert result["nonzeros"] == 4
    assert len(result["observations"]) == 3
    json.dumps(result, allow_nan=False)


def test_scipy_fixture_pair_still_accepted(tmp_path: Path):
    matrix = (
        "%%MatrixMarket matrix coordinate real symmetric\n"
        "%\n"
        "2 2 3\n"
        "1 1 4\n"
        "2 1 1\n"
        "2 2 3\n"
    )
    rhs = "1.000000000000000000e+00\n2.000000000000000000e+00\n"
    matrix_path, rhs_path = _pair(tmp_path, matrix, rhs)
    result = inspect(matrix_path, rhs_path)
    assert result["nonzeros"] == 4
    assert result["best_true_residual_fp64"] < 1e-11


@pytest.mark.parametrize(
    "tolerance", [True, "1e-11", None, float("nan"), float("inf"), 0.0, -1e-11, 1.0, 2]
)
def test_tolerance_must_be_a_real_gate_in_open_unit_interval(tmp_path, tolerance):
    matrix, rhs = _pair(tmp_path)
    with pytest.raises(ValueError):
        inspect(matrix, rhs, tolerance, 0)


@pytest.mark.parametrize("iterations", [True, 2.0, "2", None, -1, 13])
def test_iterations_must_be_a_bounded_int(tmp_path, iterations):
    matrix, rhs = _pair(tmp_path)
    with pytest.raises(ValueError):
        inspect(matrix, rhs, 1e-11, iterations)


def test_huge_iterations_rejected_without_looping(tmp_path):
    matrix, rhs = _pair(tmp_path)
    code = (
        "from pathlib import Path\n"
        "from scripts.audit_pressure_precision_v15 import inspect\n"
        "try:\n"
        f"    inspect(Path({str(matrix)!r}), Path({str(rhs)!r}), 1e-11, 10**9)\n"
        "except ValueError:\n"
        "    raise SystemExit(3)\n"
    )
    try:
        done = subprocess.run(
            [sys.executable, "-c", code],
            cwd=Path(__file__).resolve().parents[2],
            timeout=10,
            check=False,
            capture_output=True,
            text=True,
        )
    except subprocess.TimeoutExpired:
        pytest.fail("huge iterations looped instead of failing closed")
    assert done.returncode == 3


@pytest.mark.parametrize("bad_path", [None, 3, b"A.mtx", "", "a\x00b", "a\nb"])
def test_paths_must_be_bounded_text(tmp_path, bad_path):
    matrix, rhs = _pair(tmp_path)
    with pytest.raises(ValueError):
        inspect(bad_path, rhs)
    with pytest.raises(ValueError):
        inspect(matrix, bad_path)


@pytest.mark.parametrize(
    "matrix",
    [
        # Non-producer MatrixMarket kinds: values must never be invented,
        # truncated or have an imaginary part discarded.
        "%%MatrixMarket matrix coordinate complex general\n1 1 1\n1 1 2 1\n",
        "%%MatrixMarket matrix coordinate pattern general\n1 1 1\n1 1\n",
        "%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 2\n",
        "%%MatrixMarket matrix array real general\n1 1\n2\n",
        "%%MatrixMarket matrix coordinate real hermitian\n1 1 1\n1 1 2\n",
        "%%MatrixMarket matrix coordinate real skew-symmetric\n2 2 1\n2 1 1\n",
        "%%matrixmarket matrix coordinate real general\n1 1 1\n1 1 2\n",
        # Shape / count inconsistencies.
        "%%MatrixMarket matrix coordinate real general\n2 3 1\n1 1 2\n",
        "%%MatrixMarket matrix coordinate real general\n0 0 0\n",
        "%%MatrixMarket matrix coordinate real general\n2 2 0\n",
        "%%MatrixMarket matrix coordinate real general\n1 1 2\n1 1 2\n",
        "%%MatrixMarket matrix coordinate real general\n1 1 1\n1 1 2\n1 1 3\n",
        "%%MatrixMarket matrix coordinate real general\n1 1 1\n2 1 2\n",
        "%%MatrixMarket matrix coordinate real general\n1 1 1\n1 0 2\n",
        "%%MatrixMarket matrix coordinate real general\n01 01 01\n1 1 2\n",
        # Duplicates (summed by mmread) and non row-major order are not
        # producer output.
        "%%MatrixMarket matrix coordinate real general\n1 1 2\n1 1 1\n1 1 1\n",
        "%%MatrixMarket matrix coordinate real general\n2 2 2\n2 2 3\n1 1 4\n",
        "%%MatrixMarket matrix coordinate real general\n2 2 2\n1 2 1\n1 1 4\n",
        # Symmetric storage must be the lower triangle.
        "%%MatrixMarket matrix coordinate real symmetric\n2 2 2\n1 1 4\n1 2 1\n",
        # Non-producer numeric tokens.
        "%%MatrixMarket matrix coordinate real general\n1 1 1\n1 1 +2\n",
        "%%MatrixMarket matrix coordinate real general\n1 1 1\n1 1 2_0\n",
        "%%MatrixMarket matrix coordinate real general\n1 1 1\n1 1 .5\n",
        "%%MatrixMarket matrix coordinate real general\n1 1 1\n1 1 02\n",
        "%%MatrixMarket matrix coordinate real general\n1 1 1\n1 1 nan\n",
        "%%MatrixMarket matrix coordinate real general\n1 1 1\n1 1 inf\n",
        "%%MatrixMarket matrix coordinate real general\n1 1 1\n1 1 1e999\n",
        "%%MatrixMarket matrix coordinate real general\n1 1 1\n1 1 1e-999\n",
        # Framing: LF endings, final newline, no blank/padded lines,
        # no comments inside the body.
        GENERAL.replace("\n", "\r\n"),
        GENERAL.rstrip("\n"),
        GENERAL.replace("2 2 4\n", "2 2 4\n\n"),
        GENERAL.replace("1 1 4\n", " 1 1 4\n"),
        GENERAL.replace("1 1 4\n", "1  1 4\n"),
        GENERAL.replace("2 1 1\n", "% comment\n2 1 1\n"),
        "",
    ],
)
def test_non_producer_matrix_rejected(tmp_path, matrix):
    matrix_path, rhs_path = _pair(tmp_path, matrix)
    with pytest.raises(ValueError):
        inspect(matrix_path, rhs_path, 1e-11, 0)


@pytest.mark.parametrize(
    "rhs",
    [
        "1 100\n2 200\n",  # extra column must not be flattened away
        "1\n",  # wrong length
        "1\n2\n3\n",
        "0\n0\n",  # zero RHS: relative residual undefined
        "nan\n2\n",
        "inf\n2\n",
        "+1\n2\n",
        "1_0\n2\n",
        ".5\n2\n",
        "01\n2\n",
        "1e999\n2\n",
        "1e-999\n2\n",
        "# comment\n1\n2\n",
        "1\n\n2\n",
        "1 \n2\n",
        "1\r\n2\r\n",
        "1\n2",  # missing final newline
        "",
    ],
)
def test_non_producer_rhs_rejected(tmp_path, rhs):
    matrix_path, rhs_path = _pair(tmp_path, rhs=rhs)
    with pytest.raises(ValueError):
        inspect(matrix_path, rhs_path, 1e-11, 0)


def test_missing_and_directory_inputs_are_clean_value_errors(tmp_path):
    matrix, rhs = _pair(tmp_path)
    with pytest.raises(ValueError):
        inspect(tmp_path / "missing.mtx", rhs)
    with pytest.raises(ValueError):
        inspect(matrix, tmp_path / "missing.rhs")
    with pytest.raises(ValueError):
        inspect(tmp_path, rhs)


def test_symlink_inputs_rejected(tmp_path):
    matrix, rhs = _pair(tmp_path)
    link = tmp_path / "link.mtx"
    link.symlink_to(matrix)
    with pytest.raises(ValueError):
        inspect(link, rhs)
    rhs_link = tmp_path / "link.rhs"
    rhs_link.symlink_to(rhs)
    with pytest.raises(ValueError):
        inspect(matrix, rhs_link)


def test_same_file_for_matrix_and_rhs_rejected(tmp_path):
    matrix, _ = _pair(tmp_path)
    with pytest.raises(ValueError):
        inspect(matrix, matrix)


def test_input_size_cap_enforced(tmp_path, monkeypatch):
    matrix, rhs = _pair(tmp_path)
    monkeypatch.setattr(audit, "_MAX_FILE_BYTES", 8, raising=False)
    with pytest.raises(ValueError):
        inspect(matrix, rhs)


def test_fifo_input_does_not_block(tmp_path):
    _, rhs = _pair(tmp_path)
    fifo = tmp_path / "A.fifo"
    os.mkfifo(fifo)
    code = (
        "from pathlib import Path\n"
        "from scripts.audit_pressure_precision_v15 import inspect\n"
        "try:\n"
        f"    inspect(Path({str(fifo)!r}), Path({str(rhs)!r}))\n"
        "except ValueError:\n"
        "    raise SystemExit(3)\n"
    )
    try:
        done = subprocess.run(
            [sys.executable, "-c", code],
            cwd=Path(__file__).resolve().parents[2],
            timeout=10,
            check=False,
            capture_output=True,
            text=True,
        )
    except subprocess.TimeoutExpired:
        pytest.fail("FIFO input blocked instead of failing closed")
    assert done.returncode == 3


def test_singular_matrix_is_a_clean_value_error(tmp_path):
    matrix = (
        "%%MatrixMarket matrix coordinate real general\n"
        "2 2 4\n1 1 1\n1 2 1\n2 1 1\n2 2 1\n"
    )
    matrix_path, rhs_path = _pair(tmp_path, matrix)
    with pytest.raises(ValueError):
        inspect(matrix_path, rhs_path, 1e-11, 0)


def test_huge_rhs_norm_does_not_fake_a_zero_residual(tmp_path):
    # ||b||2 overflows FP64 here; the unscaled ratio used to report 0.0
    # and pass even a 1e-300 gate.
    matrix = (
        "%%MatrixMarket matrix coordinate real general\n"
        "2 2 4\n1 1 3\n1 2 1\n2 1 1\n2 2 3\n"
    )
    matrix_path, rhs_path = _pair(tmp_path, matrix, "1e308\n1e307\n")
    result = inspect(matrix_path, rhs_path, 1e-300, 0)
    assert result["initial_true_residual_fp64"] > 0.0
    assert result["initial_gate_passed"] is False
    assert result["observations"][0]["relative_true_residual_extended"] > 0.0


def test_subnormal_rhs_is_not_rejected_as_zero(tmp_path):
    matrix = "%%MatrixMarket matrix coordinate real general\n1 1 1\n1 1 1\n"
    matrix_path, rhs_path = _pair(tmp_path, matrix, "5e-324\n")
    result = inspect(matrix_path, rhs_path, 1e-11, 0)
    assert result["n"] == 1
    assert result["initial_true_residual_fp64"] == 0.0


def _cli(tmp_path, *extra):
    matrix, rhs = _pair(tmp_path)
    return matrix, rhs, ["--matrix", str(matrix), "--rhs", str(rhs), *extra]


def test_cli_valid_run_writes_output_and_prints(tmp_path, capsys):
    output = tmp_path / "report.json"
    _, _, argv = _cli(tmp_path, "--output", str(output))
    assert main(argv) == 0
    printed = capsys.readouterr().out
    assert json.loads(printed)["status"] == "DIAGNOSTIC_ONLY_NOT_QUALIFIED"
    assert json.loads(output.read_text(encoding="utf-8")) == json.loads(printed)


@pytest.mark.parametrize(
    "argv_tail",
    [
        ["--mat", "x"],  # abbreviated option
        ["--tolerance", "nan"],
        ["--tolerance", "inf"],
        ["--tolerance", "1_0"],
        ["--tolerance", "+1e-11"],
        ["--tolerance", "0"],
        ["--tolerance", "2"],
        ["--iterations", "+2"],
        ["--iterations", "007"],
        ["--iterations", "13"],
        ["--iterations", "-1"],
    ],
)
def test_cli_rejects_non_producer_controls(tmp_path, argv_tail):
    _, _, argv = _cli(tmp_path, *argv_tail)
    assert main(argv) == 2


def test_cli_rejects_duplicate_options(tmp_path):
    matrix, _, argv = _cli(tmp_path)
    assert main([*argv, "--matrix", str(matrix)]) == 2
    assert main([*argv, "--tolerance=1e-9", "--tolerance=1e-10"]) == 2


def test_cli_missing_input_is_clean_error_not_traceback(tmp_path, capsys):
    _, rhs = _pair(tmp_path)
    code = main(["--matrix", str(tmp_path / "missing.mtx"), "--rhs", str(rhs)])
    assert code == 2
    captured = capsys.readouterr()
    assert "Traceback" not in captured.err
    assert captured.err.strip()


def test_cli_output_must_not_overwrite_input_or_follow_symlink(tmp_path):
    matrix, rhs, argv = _cli(tmp_path)
    before = matrix.read_bytes()
    assert main([*argv, "--output", str(matrix)]) == 2
    assert matrix.read_bytes() == before
    assert main([*argv, "--output", str(rhs)]) == 2
    target = tmp_path / "target.json"
    target.write_text("keep\n", encoding="utf-8")
    link = tmp_path / "link.json"
    link.symlink_to(target)
    assert main([*argv, "--output", str(link)]) == 2
    assert target.read_text(encoding="utf-8") == "keep\n"


def test_cli_output_directory_and_missing_parent_rejected(tmp_path):
    _, _, argv = _cli(tmp_path)
    assert main([*argv, "--output", str(tmp_path)]) == 2
    assert main([*argv, "--output", str(tmp_path / "nope" / "r.json")]) == 2


def test_cli_output_fifo_does_not_block(tmp_path):
    matrix, rhs = _pair(tmp_path)
    fifo = tmp_path / "out.fifo"
    os.mkfifo(fifo)
    code = (
        "from scripts.audit_pressure_precision_v15 import main\n"
        f"raise SystemExit(main(['--matrix', {str(matrix)!r}, "
        f"'--rhs', {str(rhs)!r}, '--output', {str(fifo)!r}]))\n"
    )
    try:
        done = subprocess.run(
            [sys.executable, "-c", code],
            cwd=Path(__file__).resolve().parents[2],
            timeout=10,
            check=False,
            capture_output=True,
            text=True,
        )
    except subprocess.TimeoutExpired:
        pytest.fail("FIFO output blocked instead of failing closed")
    assert done.returncode == 2
