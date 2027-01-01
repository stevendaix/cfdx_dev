"""Fail-closed validation regressions for the BFS compensated-pressure audit.

The capture fixture uses the exact producer form of
``src/cfdx/core/linalg/linear_system_capture.h`` (CFDX_LINEAR_REPLAY_V1),
including the canonical unpadded FNV-1a fingerprint footer, which is
shorter than 16 hex digits whenever its leading nibble is zero.
"""

from __future__ import annotations

import hashlib
import json
import os
import struct
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse import csc_matrix, csr_matrix

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from audit_bfs_compensated_pressure import (
    algebraic_face_balance,
    compensated_residual,
    inspect,
    main,
    two_sum_update,
)

GOOD = csr_matrix([[4.0, -1.0], [-1.0, 4.0]])
RHS = np.array([1.0, 2.0])


def _bits(value: float) -> int:
    return struct.unpack("<Q", struct.pack("<d", value))[0]


def _fingerprint(words) -> int:
    state = 14695981039346656037
    for word in words:
        for shift in range(0, 64, 8):
            state = ((state ^ ((int(word) >> shift) & 0xFF)) * 1099511628211) & (
                (1 << 64) - 1
            )
    return state


def capture_text(budget: int = 100) -> tuple[str, str]:
    meta, offsets = (1, 0, 0), (0, 2, 4)
    entries = ((0, 4.0), (1, -1.0), (0, -1.0), (1, 4.0))
    rhs, guess = (1.0, 2.0), (0.0, 0.0)
    words = [2, 2, 4, *meta, budget, _bits(1e-11)]
    words.extend(offsets)
    for column, value in entries:
        words.extend([column, _bits(value)])
    for bvalue, xvalue in zip(rhs, guess):
        words.extend([_bits(bvalue), _bits(xvalue)])
    footer = f"{_fingerprint(words):x}"
    lines = [
        "CFDX_LINEAR_REPLAY_V1",
        " ".join(str(value) for value in meta),
        f"2 2 4 {budget}",
        f"{_bits(1e-11):x}",
    ]
    lines.extend(f"{value:x}" for value in offsets)
    lines.extend(f"{column:x} {_bits(value):x}" for column, value in entries)
    lines.extend(
        f"{_bits(bvalue):x} {_bits(xvalue):x}" for bvalue, xvalue in zip(rhs, guess)
    )
    lines.append(footer)
    return "\n".join(lines) + "\n", footer


def write_capture(tmp_path: Path, budget: int = 100) -> tuple[Path, str]:
    text, footer = capture_text(budget)
    capture = tmp_path / "capture.txt"
    capture.write_text(text, encoding="ascii")
    return capture, footer


# --- compensated_residual structure -------------------------------------


def test_negative_csr_index_is_rejected_not_wrapped_or_crashing():
    bad = csr_matrix(
        (
            np.array([2.0, -1.0, -1.0, 2.0]),
            np.array([0, -1, 0, 1]),
            np.array([0, 2, 4]),
        ),
        shape=(2, 2),
    )
    with pytest.raises(ValueError):
        compensated_residual(bad, RHS, RHS.copy(), np.zeros(2))


def test_out_of_range_csr_index_is_rejected():
    bad = csr_matrix(
        (np.array([2.0, -1.0]), np.array([0, 5]), np.array([0, 2, 2])), shape=(2, 2)
    )
    with pytest.raises(ValueError):
        compensated_residual(bad, RHS, RHS.copy(), np.zeros(2))


@pytest.mark.parametrize(
    "matrix",
    [
        csr_matrix((0, 0)),
        csc_matrix([[2.0]]),
        np.array([[2.0]]),
        None,
        csr_matrix([[2.0 + 1.0j]]),
        csr_matrix([[np.nan]]),
    ],
)
def test_residual_rejects_non_csr_or_nonfinite_matrix(matrix):
    n = 0 if getattr(matrix, "shape", (1,)) == (0, 0) else 1
    with pytest.raises(ValueError):
        compensated_residual(matrix, np.ones(n), np.ones(n), np.zeros(n))


@pytest.mark.parametrize(
    "b,hi,lo",
    [
        (np.array([[1.0], [2.0]]), RHS, np.zeros(2)),
        (RHS, np.array([1.0 + 1.0j, 2.0]), np.zeros(2)),
        (RHS, RHS, np.array([0.0, np.inf])),
        (np.array(["1", "2"]), RHS, np.zeros(2)),
        (RHS, np.array([True, False]), np.zeros(2)),
    ],
)
def test_residual_rejects_malformed_vectors(b, hi, lo):
    with pytest.raises(ValueError):
        compensated_residual(GOOD, b, hi, lo)


# --- two_sum_update -------------------------------------------------------


@pytest.mark.parametrize(
    "hi,lo,delta",
    [
        (np.array([1.0, 2.0, 3.0]), np.zeros(3), np.array([0.5])),
        (np.array([1, 2]), np.zeros(2, dtype=int), np.array([0.5, 0.5])),
        (np.array([1.0, 2.0]), np.zeros(2), np.array([0.5 + 1.0j, 0.5])),
        (np.array([np.inf, 2.0]), np.zeros(2), np.array([0.5, 0.5])),
        (np.array([1.0, 2.0]), np.array([np.nan, 0.0]), np.array([0.5, 0.5])),
    ],
)
def test_two_sum_rejects_broadcast_truncation_and_nonfinite(hi, lo, delta):
    with pytest.raises(ValueError):
        two_sum_update(hi, lo, delta)


def test_two_sum_rejects_aliased_high_low():
    shared = np.array([1.0, 2.0])
    with pytest.raises(ValueError):
        two_sum_update(shared, shared, np.array([0.5, 0.5]))
    assert shared.tolist() == [1.0, 2.0]


# --- algebraic_face_balance ----------------------------------------------


def test_face_balance_zero_rhs_is_rejected_not_inf():
    with pytest.raises(ValueError):
        algebraic_face_balance(
            csr_matrix([[2.0]]),
            np.array([0.0]),
            np.array([1.0]),
            np.array([0.0]),
            np.array([2.0]),
        )


@pytest.mark.parametrize(
    "b,hi,lo,row_sums",
    [
        (RHS, np.array([1.0]), np.zeros(2), np.array([3.0, 3.0])),
        (RHS, RHS, np.zeros(2), np.array([3.0])),
        (RHS, RHS, np.zeros(2), np.array([3.0, np.nan])),
        (np.array([1.0, np.inf]), RHS, np.zeros(2), np.array([3.0, 3.0])),
    ],
)
def test_face_balance_rejects_malformed_inputs(b, hi, lo, row_sums):
    with pytest.raises(ValueError):
        algebraic_face_balance(GOOD, b, hi, lo, row_sums)


# --- inspect controls and inputs -----------------------------------------


@pytest.mark.parametrize(
    "kwargs",
    [
        {"refinements": True},
        {"refinements": 2.5},
        {"refinements": "2"},
        {"refinements": -1},
        {"refinements": 9},
        {"tolerance": True},
        {"tolerance": "1e-11"},
        {"tolerance": float("inf")},
        {"tolerance": None},
    ],
)
def test_inspect_rejects_noncanonical_controls(kwargs):
    with pytest.raises(ValueError):
        inspect(GOOD, RHS, **kwargs)


@pytest.mark.parametrize(
    "matrix,rhs",
    [
        (csc_matrix([[2.0]]), np.array([1.0])),
        (np.array([[2.0]]), np.array([1.0])),
        (csr_matrix([[2.0]]), np.array([1.0 + 5.0j])),
        (csr_matrix([[2.0]]), np.array([[1.0]])),
        (csr_matrix([[2.0 + 1.0j]]), np.array([1.0])),
        (csr_matrix((0, 0)), np.array([])),
    ],
)
def test_inspect_rejects_malformed_matrix_or_rhs(matrix, rhs):
    with pytest.raises(ValueError):
        inspect(matrix, rhs)


def test_inspect_singular_matrix_is_clean_runtime_error():
    with pytest.raises(RuntimeError, match="singular or not factorizable"):
        inspect(csr_matrix([[0.0]]), np.array([1.0]))


def test_inspect_report_values_are_always_finite():
    # Finite entries whose float64 L2 norm overflows: the report must not
    # carry inf (json allow_nan=False would explode in main).
    tiny = csr_matrix(np.diag([6.6e-309, 6.6e-309]))
    with pytest.raises(ValueError):
        inspect(tiny, np.array([1.0, 1.0]))


def test_inspect_accepts_huge_but_finite_rhs():
    report = inspect(csr_matrix([[2.0]]), np.array([1.5e308]))
    assert report["observations"][-1]["compensated_algebraic_gate_passed"]


# --- split export ----------------------------------------------------------


@pytest.mark.parametrize(
    "checksum",
    ["abc\nINJECTED", "ABCDEF1234567890", "0abc", "", "xyz", 123, "a" * 17],
)
def test_split_checksum_must_be_canonical(tmp_path, checksum):
    split = tmp_path / "split.txt"
    with pytest.raises(ValueError):
        inspect(GOOD, RHS, split_output=split, capture_checksum=checksum)
    assert not split.exists()


def test_split_refuses_symlink_parent_and_existing(tmp_path):
    real = tmp_path / "real"
    real.mkdir()
    link = tmp_path / "link"
    link.symlink_to(real, target_is_directory=True)
    with pytest.raises((ValueError, FileExistsError)):
        inspect(
            GOOD,
            RHS,
            split_output=link / "split.txt",
            capture_checksum="abcdef1234567890",
        )
    assert not (real / "split.txt").exists()
    split = tmp_path / "split.txt"
    inspect(GOOD, RHS, split_output=split, capture_checksum="abcdef1234567890")
    with pytest.raises(FileExistsError):
        inspect(GOOD, RHS, split_output=split, capture_checksum="abcdef1234567890")


def test_split_short_canonical_checksum_is_accepted(tmp_path):
    split = tmp_path / "split.txt"
    inspect(GOOD, RHS, split_output=split, capture_checksum="abc123")
    assert split.read_text(encoding="ascii").splitlines()[1] == "2 abc123"


# --- CLI -------------------------------------------------------------------


def test_cli_nominal_and_short_fingerprint(tmp_path, capsys):
    # Find a producer budget whose fingerprint has a leading zero nibble:
    # the footer is then shorter than 16 hex digits and must be accepted.
    budget = next(b for b in range(1, 10000) if len(capture_text(b)[1]) < 16)
    capture, footer = write_capture(tmp_path, budget)
    assert len(footer) < 16
    output = tmp_path / "report.json"
    split = tmp_path / "split.txt"
    assert (
        main(
            [
                "--capture",
                str(capture),
                "--output",
                str(output),
                "--split-output",
                str(split),
            ]
        )
        == 0
    )
    report = json.loads(output.read_text(encoding="utf-8"))
    assert report["capture_sha256"] == hashlib.sha256(capture.read_bytes()).hexdigest()
    assert split.read_text(encoding="ascii").splitlines()[1] == f"2 {footer}"
    assert not report["physical_face_flux_certified"]


@pytest.mark.parametrize(
    "argv",
    [
        ["--capt", "x", "--output", "y"],
        ["--capture", "x", "--capture", "z", "--output", "y"],
        ["--capture", "x", "--output", "y", "--refinements", "+2"],
        ["--capture", "x", "--output", "y", "--refinements", "02"],
        ["--capture", "x", "--output", "y", "--refinements", "9"],
        ["--capture", "x", "--output", "y", "--refinements", "-1"],
    ],
)
def test_cli_rejects_abbreviation_duplicate_and_noncanonical(argv):
    with pytest.raises(SystemExit) as excinfo:
        main(argv)
    assert excinfo.value.code == 2


def test_cli_missing_capture_is_error_2_without_traceback(tmp_path, capsys):
    assert (
        main(
            [
                "--capture",
                str(tmp_path / "absent.txt"),
                "--output",
                str(tmp_path / "report.json"),
            ]
        )
        == 2
    )
    assert "Traceback" not in capsys.readouterr().err


def test_cli_output_must_not_alias_capture_or_split(tmp_path):
    capture, _ = write_capture(tmp_path)
    before = capture.read_bytes()
    assert main(["--capture", str(capture), "--output", str(capture)]) == 2
    assert capture.read_bytes() == before
    same = tmp_path / "same.txt"
    assert (
        main(
            [
                "--capture",
                str(capture),
                "--output",
                str(same),
                "--split-output",
                str(same),
            ]
        )
        == 2
    )
    assert not same.exists()


def test_cli_output_symlink_is_refused(tmp_path):
    capture, _ = write_capture(tmp_path)
    target = tmp_path / "target.json"
    target.write_text("keep\n", encoding="utf-8")
    link = tmp_path / "link.json"
    link.symlink_to(target)
    assert main(["--capture", str(capture), "--output", str(link)]) == 2
    assert target.read_text(encoding="utf-8") == "keep\n"


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="needs mkfifo")
def test_cli_output_fifo_does_not_block(tmp_path):
    capture, _ = write_capture(tmp_path)
    fifo = tmp_path / "report.json"
    os.mkfifo(fifo)
    script = ROOT / "scripts" / "audit_bfs_compensated_pressure.py"
    env = dict(
        os.environ,
        PYTHONPATH=str(ROOT / "scripts")
        + os.pathsep
        + os.environ.get("PYTHONPATH", ""),
    )
    result = subprocess.run(
        [sys.executable, str(script), "--capture", str(capture), "--output", str(fifo)],
        capture_output=True,
        text=True,
        timeout=20,
        env=env,
        check=False,
    )
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
