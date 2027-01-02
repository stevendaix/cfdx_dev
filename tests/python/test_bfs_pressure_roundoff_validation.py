"""Fail-closed validation regressions for the BFS pressure roundoff audit.

Fixtures use the exact producer form of
``src/cfdx/core/linalg/linear_system_capture.h`` (CFDX_LINEAR_REPLAY_V1):
canonical decimal metadata/dimensions, canonical lowercase hex without
leading zeroes, sorted CSR columns, and the trailing FNV-1a fingerprint
line the native writer always emits.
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
from scipy.sparse import csr_matrix

from scripts import audit_bfs_pressure_roundoff as roundoff
from scripts.audit_bfs_pressure_roundoff import audit, extended_residual, main
from scripts.seed_bfs_pressure_from_capture import read_capture, sha256

ROOT = Path(__file__).resolve().parents[2]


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


def capture_text(
    *,
    meta=(1, 0, 0),
    budget=100,
    tolerance=1e-11,
    offsets=(0, 2, 4),
    entries=((0, 2.0), (1, -1.0), (0, -1.0), (1, 2.0)),
    rhs=(1.0, 2.0),
    guess=(0.0, 0.0),
    rows=2,
    columns=2,
    nnz=None,
    footer=None,
    overrides=None,
    extra="",
    drop_last=False,
    final_newline=True,
) -> str:
    if nnz is None:
        nnz = len(entries)
    words = [rows, columns, nnz, *meta, budget, _bits(tolerance)]
    words.extend(offsets)
    for column, value in entries:
        words.extend([column, _bits(value)])
    for bvalue, xvalue in zip(rhs, guess):
        words.extend([_bits(bvalue), _bits(xvalue)])
    if footer is None:
        footer = f"{_fingerprint(words):x}"
    lines = [
        "CFDX_LINEAR_REPLAY_V1",
        " ".join(str(value) for value in meta),
        f"{rows} {columns} {nnz} {budget}",
        f"{_bits(tolerance):x}",
    ]
    lines.extend(f"{value:x}" for value in offsets)
    lines.extend(f"{column:x} {_bits(value):x}" for column, value in entries)
    lines.extend(
        f"{_bits(bvalue):x} {_bits(xvalue):x}" for bvalue, xvalue in zip(rhs, guess)
    )
    lines.append(footer)
    for index, replacement in (overrides or {}).items():
        lines[index] = replacement
    if drop_last:
        lines = lines[:-1]
    text = "\n".join(lines)
    if final_newline:
        text += "\n"
    return text + extra


def write_capture(tmp_path, text=None, name="capture.cfdxlin") -> Path:
    path = tmp_path / name
    path.write_text(capture_text() if text is None else text, encoding="ascii")
    return path


def test_nominal_producer_capture_accepted(tmp_path):
    path = write_capture(tmp_path)
    matrix, rhs, meta = read_capture(path)
    assert matrix.shape == (2, 2) and matrix.nnz == 4
    assert rhs.tolist() == [1.0, 2.0]
    assert meta["metadata"] == [1, 0, 0]
    assert meta["target_tolerance"] == 1e-11
    report = audit(path, passes=2)
    assert report["status"] == "DIAGNOSTIC_ONLY_NOT_PHYSICAL_CERTIFICATE"
    assert report["capture_sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
    assert report["physical_convergence_proven"] is False


@pytest.mark.parametrize(
    "text",
    [
        # Header / line-ending / trailing-data laxity.
        capture_text(overrides={0: "CFDX_LINEAR_REPLAY_V1 "}),
        capture_text(overrides={0: " CFDX_LINEAR_REPLAY_V1"}),
        capture_text().replace("\n", "\r\n"),
        capture_text(final_newline=False),
        capture_text(extra="\n"),
        capture_text(extra="junk\n"),
        capture_text(drop_last=True),
        capture_text(footer="0"),
        # Non-canonical decimal tokens the C++ writer never emits.
        capture_text(overrides={1: "+1 0 0"}),
        capture_text(overrides={1: "01 0 0"}),
        capture_text(overrides={1: "1_0 0 0"}),
        capture_text(overrides={1: "1  0 0"}),
        capture_text(overrides={1: "1\t0 0"}),
        capture_text(overrides={1: "1 0"}),
        capture_text(overrides={1: "1 0 0 0"}),
        capture_text(overrides={2: "2 2 4 +100"}),
        capture_text(overrides={2: "2 2 4 0100"}),
        capture_text(overrides={2: "2 2 4"}),
        capture_text(overrides={2: "2 2 4 100 5"}),
        # Metadata / budget outside the producer contract (checksum fixed).
        capture_text(meta=(6, 0, 0)),
        capture_text(meta=(-1, 0, 0)),
        capture_text(meta=(1, 2, 0)),
        capture_text(meta=(1, 0, 5)),
        capture_text(budget=0),
        capture_text(budget=100_000_001),
        # Tolerance must be positive and finite.
        capture_text(tolerance=0.0),
        capture_text(tolerance=-1e-11),
        capture_text(tolerance=float("nan")),
        capture_text(tolerance=float("inf")),
        # Dimensions: producer caps and the reader's pressure bounds.
        capture_text(rows=0, columns=0),
        capture_text(columns=3),
        capture_text(nnz=1),
        capture_text(nnz=129),
        capture_text(rows=2_000_001, columns=2_000_001, nnz=2_000_001),
        # Non-canonical hex tokens.
        capture_text(overrides={3: f"0{_bits(1e-11):x}"}),
        capture_text(overrides={3: f"{_bits(1e-11):X}"}),
        capture_text(overrides={3: f"0x{_bits(1e-11):x}"}),
        capture_text(overrides={4: "00"}),
        capture_text(overrides={4: "+0"}),
        capture_text(overrides={4: "0_0"}),
        capture_text(overrides={7: f"0 0{_bits(2.0):x}"}),
        capture_text(overrides={7: f"00 {_bits(2.0):x}"}),
        capture_text(overrides={7: f"0 {_bits(2.0):x} extra"}),
        capture_text(overrides={7: "0"}),
        capture_text(overrides={7: ""}),
        capture_text(overrides={11: f"{_bits(1.0):x}"}),
        # CSR structure the producer (sorted CSR) never emits.
        capture_text(offsets=(1, 2, 4)),
        capture_text(offsets=(0, 3, 4)),
        capture_text(offsets=(0, 2, 3)),
        capture_text(offsets=(0, 5, 4)),
        capture_text(entries=((0, 2.0), (0, -1.0), (0, -1.0), (1, 2.0))),
        capture_text(entries=((1, 2.0), (0, -1.0), (0, -1.0), (1, 2.0))),
        capture_text(entries=((0, 2.0), (2, -1.0), (0, -1.0), (1, 2.0))),
        # Non-finite values smuggled through hex bit patterns.
        capture_text(entries=((0, float("nan")), (1, -1.0), (0, -1.0), (1, 2.0))),
        capture_text(entries=((0, float("inf")), (1, -1.0), (0, -1.0), (1, 2.0))),
        capture_text(rhs=(float("nan"), 2.0)),
        capture_text(guess=(float("inf"), 0.0)),
    ],
)
def test_malformed_capture_rejected(tmp_path, text):
    path = write_capture(tmp_path, text)
    with pytest.raises(ValueError):
        read_capture(path)


def test_capture_symlink_and_directory_refused(tmp_path):
    path = write_capture(tmp_path)
    link = tmp_path / "link.cfdxlin"
    link.symlink_to(path)
    with pytest.raises((ValueError, OSError)):
        read_capture(link)
    with pytest.raises((ValueError, OSError)):
        sha256(link)
    with pytest.raises((ValueError, OSError)):
        read_capture(tmp_path)
    with pytest.raises((ValueError, OSError)):
        read_capture(tmp_path / "missing.cfdxlin")
    with pytest.raises(TypeError):
        read_capture(123)  # type: ignore[arg-type]


def test_capture_fifo_refused_without_blocking(tmp_path):
    fifo = tmp_path / "capture.fifo"
    os.mkfifo(fifo)
    code = (
        "import sys; sys.path.insert(0, 'scripts');"
        "from pathlib import Path;"
        "from seed_bfs_pressure_from_capture import read_capture;"
        f"read_capture(Path({str(fifo)!r}))"
    )
    result = subprocess.run(
        [sys.executable, "-c", code],
        cwd=ROOT,
        capture_output=True,
        text=True,
        timeout=10,
        check=False,
    )
    assert result.returncode != 0


@pytest.mark.parametrize("passes", [True, False, 2.0, "2", None, -1, 9])
def test_audit_passes_must_be_strict_int(tmp_path, passes):
    path = write_capture(tmp_path)
    with pytest.raises(ValueError):
        audit(path, passes=passes)


def test_audit_singular_matrix_is_clean_error(tmp_path):
    path = write_capture(
        tmp_path,
        capture_text(entries=((0, 0.0), (1, -1.0), (0, 0.0), (1, 2.0))),
    )
    with pytest.raises((ValueError, RuntimeError), match="singular"):
        audit(path)


def test_audit_hash_describes_parsed_bytes(tmp_path, monkeypatch):
    path = write_capture(tmp_path)
    original = hashlib.sha256(path.read_bytes()).hexdigest()

    def mutating_sha256(target):
        Path(target).write_text(capture_text(rhs=(3.0, 4.0)), encoding="ascii")
        return hashlib.sha256(Path(target).read_bytes()).hexdigest()

    monkeypatch.setattr(roundoff, "sha256", mutating_sha256, raising=False)
    report = audit(path, passes=1)
    assert report["capture_sha256"] == original


def test_extended_residual_rejects_wrapping_indices():
    matrix = csr_matrix(
        (np.array([2.0, 2.0]), np.array([0, -1]), np.array([0, 1, 2])),
        shape=(2, 2),
    )
    with pytest.raises(ValueError):
        extended_residual(matrix, np.array([1.0, 2.0]), np.array([1.0, 1.0]))
    bad_offsets = csr_matrix(
        (np.array([2.0, 2.0]), np.array([0, 1]), np.array([0, 2, 1])),
        shape=(2, 2),
    )
    with pytest.raises(ValueError):
        extended_residual(bad_offsets, np.array([1.0, 2.0]), np.array([1.0, 1.0]))
    with pytest.raises(ValueError):
        extended_residual(
            csr_matrix(np.eye(2)), np.array([[1.0, 2.0]]), np.array([1.0, 1.0])
        )


def test_cli_nominal_and_output_replacement(tmp_path, capsys):
    capture = write_capture(tmp_path)
    output = tmp_path / "nested" / "report.json"
    assert main(["--capture", str(capture), "--output", str(output)]) == 0
    report = json.loads(output.read_text(encoding="utf-8"))
    assert report["status"] == "DIAGNOSTIC_ONLY_NOT_PHYSICAL_CERTIFICATE"
    assert json.loads(capsys.readouterr().out)["rows"] == 2
    # Replacing an existing regular report stays allowed.
    assert (
        main(
            [
                "--capture",
                str(capture),
                "--passes=0",
                "--output",
                str(output),
            ]
        )
        == 0
    )


@pytest.mark.parametrize(
    "argv_tail",
    [
        ["--cap", "{capture}", "--output", "{output}"],
        ["--capture", "{capture}", "--capture", "{capture}", "--output", "{output}"],
        [
            "--capture",
            "{capture}",
            "--passes",
            "1",
            "--passes",
            "2",
            "--output",
            "{output}",
        ],
        ["--capture", "{capture}", "--passes", "+2", "--output", "{output}"],
        ["--capture", "{capture}", "--passes", "02", "--output", "{output}"],
        ["--capture", "{capture}", "--passes", "1_0", "--output", "{output}"],
        ["--capture", "{capture}", "--passes", "2.0", "--output", "{output}"],
        ["--capture", "{capture}", "--passes", "9", "--output", "{output}"],
        ["--capture", "{capture}", "--output", "{output}", "extra"],
    ],
)
def test_cli_rejects_abbreviations_duplicates_and_coercions(tmp_path, argv_tail):
    capture = write_capture(tmp_path)
    output = tmp_path / "report.json"
    argv = [token.format(capture=capture, output=output) for token in argv_tail]
    with pytest.raises(SystemExit) as excinfo:
        main(argv)
    assert excinfo.value.code != 0
    assert not output.exists()


def test_cli_errors_are_clean_without_traceback(tmp_path, capsys):
    output = tmp_path / "report.json"
    missing = tmp_path / "missing.cfdxlin"
    assert main(["--capture", str(missing), "--output", str(output)]) != 0
    captured = capsys.readouterr()
    assert "Traceback" not in captured.err
    assert not output.exists()


def test_cli_output_never_clobbers_via_alias_or_symlink(tmp_path):
    capture = write_capture(tmp_path)
    capture_bytes = capture.read_bytes()

    victim = tmp_path / "victim.json"
    victim.write_text("keep\n", encoding="utf-8")
    link = tmp_path / "link.json"
    link.symlink_to(victim)
    assert main(["--capture", str(capture), "--output", str(link)]) != 0
    assert victim.read_text(encoding="utf-8") == "keep\n"

    hardlink = tmp_path / "hardlink.json"
    os.link(capture, hardlink)
    assert main(["--capture", str(capture), "--output", str(hardlink)]) != 0
    assert capture.read_bytes() == capture_bytes

    assert main(["--capture", str(capture), "--output", str(capture)]) != 0
    assert capture.read_bytes() == capture_bytes

    real_dir = tmp_path / "real"
    real_dir.mkdir()
    dir_link = tmp_path / "dir-link"
    dir_link.symlink_to(real_dir, target_is_directory=True)
    assert (
        main(
            [
                "--capture",
                str(capture),
                "--output",
                str(dir_link / "sub" / "report.json"),
            ]
        )
        != 0
    )
    assert not (real_dir / "sub").exists()

    assert main(["--capture", str(capture), "--output", str(tmp_path)]) != 0
