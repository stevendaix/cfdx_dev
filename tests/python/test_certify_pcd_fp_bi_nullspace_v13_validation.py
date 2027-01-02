"""V13 fail-closed validation: bounded reads, strict gates, exclusive outputs.

The producer is the C++ CFP01 capture (``pcd_fp_capture.h``): little-endian
sorted-unique CSR, finite values (explicit zeros allowed), ``nnz >= n``.
These tests pin that malformed inputs, forged certification thresholds and
destructive output paths are refused instead of silently coerced.
"""

import hashlib
import os
import struct
import sys
import threading
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from certify_pcd_fp_bi_nullspace_v13 import (
    CertificateError,
    analyze,
    export_basis,
    main,
    read_capture,
)

SCRIPT = (
    Path(__file__).resolve().parents[2]
    / "scripts"
    / ("certify_pcd_fp_bi_nullspace_v13.py")
)


def write_capture(path, matrix, rhs):
    arr = np.asarray(matrix, dtype="<f8")
    rhs = np.asarray(rhs, dtype="<f8")
    rows, cols, values = [0], [], []
    for row in arr:
        for j, val in enumerate(row):
            if val:
                cols.append(j)
                values.append(val)
        rows.append(len(cols))
    return write_raw(path, rows, cols, values, rhs)


def write_raw(path, rows, cols, values, rhs):
    rhs = np.asarray(rhs, dtype="<f8")
    raw = b"CFDXFP01" + struct.pack("<QQ", len(rhs), len(cols))
    raw += np.asarray(rows, dtype="<u4").tobytes()
    raw += np.asarray(cols, dtype="<u4").tobytes()
    raw += np.asarray(values, dtype="<f8").tobytes()
    raw += rhs.tobytes()
    raw += np.zeros(len(rhs), dtype="<f8").tobytes()
    path.write_bytes(raw)
    return path


@pytest.fixture()
def singular(tmp_path):
    """Certified nominal case: nullity 1 on both sides, compatible RHS."""
    return write_capture(tmp_path / "case.cfp", [[1, -1], [2, -2]], [1, 2])


@pytest.fixture()
def small_gap(tmp_path):
    """Nullity 1 at rtol 1e-12 but spectral gap ~1.22, far below 1e3."""
    return write_capture(
        tmp_path / "gap.cfp", np.diag([1.0, 1.1e-12, 0.9e-12]), [1, 0, 0]
    )


def test_nominal_report_and_basis_unchanged(singular, tmp_path):
    report = analyze(singular)
    assert report["numerical_basis_certified"] is True
    assert report["original_rhs_compatible_at_1e-8"] is True
    assert report["matrix"]["frobenius_norm"] == pytest.approx(10**0.5)
    assert report["capture_sha256"] == hashlib.sha256(singular.read_bytes()).hexdigest()
    basis = tmp_path / "basis.cfpb"
    export_basis(singular, basis)
    payload = basis.read_bytes()
    assert len(payload) == 64
    # SVD column signs are LAPACK-implementation-defined, so pin the
    # structure instead of a byte hash: CFPB13 header (n=2, nullity=1),
    # then the left basis column, then the right one.
    magic, n, nullity, _fingerprint = struct.unpack_from("<8sQQQ", payload)
    assert (magic, n, nullity) == (b"CFDXNB13", 2, 1)
    left = np.frombuffer(payload, dtype="<f8", count=2, offset=32)
    right = np.frombuffer(payload, dtype="<f8", count=2, offset=48)
    assert np.abs(left) == pytest.approx([2 / 5**0.5, 1 / 5**0.5])
    assert np.abs(right) == pytest.approx([2**-0.5, 2**-0.5])


def test_fifo_capture_rejected_without_blocking(tmp_path):
    fifo = tmp_path / "capture.cfp"
    os.mkfifo(fifo)
    outcome = {}

    def run():
        try:
            analyze(fifo)
        except BaseException as exc:  # noqa: BLE001 - recorded for assertion
            outcome["error"] = exc

    worker = threading.Thread(target=run, daemon=True)
    worker.start()
    worker.join(timeout=10)
    assert not worker.is_alive(), "FIFO capture blocked the audit"
    assert isinstance(outcome.get("error"), CertificateError)


def test_oversized_and_nonregular_capture_rejected(singular, tmp_path):
    huge = tmp_path / "huge.cfp"
    with huge.open("wb") as stream:
        stream.truncate(64 * 1024 * 1024)
    with pytest.raises(CertificateError, match="cap|exceeds|regular"):
        analyze(huge)
    with pytest.raises(CertificateError):
        analyze(tmp_path)  # a directory is not a capture
    with pytest.raises(CertificateError):
        analyze(12345)
    with pytest.raises(CertificateError):
        analyze(b"bytes-path.cfp")
    # A plain text path stays accepted, as in the V38/V39 diagnostics.
    assert analyze(str(singular))["numerical_basis_certified"] is True


@pytest.mark.parametrize("bad_max_rows", [True, 2.0, "1024", None, 0, -1, 1025, 10**9])
def test_max_rows_strictly_bounded(singular, bad_max_rows):
    with pytest.raises(CertificateError):
        analyze(singular, max_rows=bad_max_rows)
    with pytest.raises(CertificateError):
        read_capture(singular, bad_max_rows)


@pytest.mark.parametrize("bad_rtol", ["1e-12", True, None, [1e-12], float("nan")])
def test_rank_rtol_not_coerced(singular, bad_rtol):
    with pytest.raises(CertificateError):
        analyze(singular, rank_rtol=bad_rtol)


@pytest.mark.parametrize(
    "bad_gap", [-1, 0, 0.5, True, "1e3", None, float("nan"), float("inf")]
)
def test_min_gap_cannot_forge_certification(small_gap, bad_gap):
    with pytest.raises(CertificateError):
        analyze(small_gap, min_gap=bad_gap)
    # The honest default refuses this basis: gap ~1.22 << 1e3.
    assert analyze(small_gap)["numerical_basis_certified"] is False


def test_overflowing_frobenius_norm_not_certified(tmp_path):
    path = write_raw(
        tmp_path / "overflow.cfp", [0, 1, 2], [0, 1], [1.5e308, 1.5e308], [1, 1]
    )
    with pytest.raises(CertificateError, match="finite|overflow"):
        analyze(path)


def test_export_basis_requires_certified_nullspace(tmp_path, small_gap):
    zero = write_raw(tmp_path / "zero.cfp", [0, 1, 2], [0, 1], [0.0, 0.0], [1, 1])
    with pytest.raises(CertificateError):
        export_basis(zero, tmp_path / "zero.cfpb")
    assert not (tmp_path / "zero.cfpb").exists()
    with pytest.raises(CertificateError):
        export_basis(small_gap, tmp_path / "gap.cfpb")
    assert not (tmp_path / "gap.cfpb").exists()


def test_export_basis_binds_to_certified_capture_sha(singular, tmp_path):
    sha = analyze(singular)["capture_sha256"]
    with pytest.raises(CertificateError, match="sha|changed"):
        export_basis(singular, tmp_path / "basis.cfpb", expected_sha256="0" * 64)
    assert not (tmp_path / "basis.cfpb").exists()
    export_basis(singular, tmp_path / "basis.cfpb", expected_sha256=sha)
    assert (tmp_path / "basis.cfpb").exists()
    for bad_sha in (12345, "XYZ", sha.upper()):
        with pytest.raises(CertificateError):
            export_basis(singular, tmp_path / "other.cfpb", expected_sha256=bad_sha)
        assert not (tmp_path / "other.cfpb").exists()


def test_export_basis_refuses_to_overwrite(singular, tmp_path):
    existing = tmp_path / "existing.cfpb"
    existing.write_bytes(b"keep me")
    with pytest.raises(CertificateError):
        export_basis(singular, existing)
    assert existing.read_bytes() == b"keep me"
    victim = tmp_path / "victim.bin"
    victim.write_bytes(b"victim")
    link = tmp_path / "link.cfpb"
    link.symlink_to(victim)
    with pytest.raises(CertificateError):
        export_basis(singular, link)
    assert victim.read_bytes() == b"victim"
    before = singular.read_bytes()
    with pytest.raises(CertificateError):
        export_basis(singular, singular)
    assert singular.read_bytes() == before


def test_main_output_never_overwrites(singular, tmp_path):
    before = singular.read_bytes()
    assert main(["--capture", str(singular), "--output", str(singular)]) == 2
    assert singular.read_bytes() == before
    existing = tmp_path / "report.json"
    existing.write_text("stale PASS", encoding="utf-8")
    assert main(["--capture", str(singular), "--output", str(existing)]) == 2
    assert existing.read_text(encoding="utf-8") == "stale PASS"
    victim = tmp_path / "victim.json"
    victim.write_text("victim", encoding="utf-8")
    link = tmp_path / "link.json"
    link.symlink_to(victim)
    assert main(["--capture", str(singular), "--output", str(link)]) == 2
    assert victim.read_text(encoding="utf-8") == "victim"
    assert main(["--capture", str(singular), "--output", str(SCRIPT)]) == 2


def test_main_basis_output_distinct_from_report_and_capture(singular, tmp_path):
    report = tmp_path / "report.json"
    assert (
        main(
            [
                "--capture",
                str(singular),
                "--output",
                str(report),
                "--basis-output",
                str(report),
            ]
        )
        == 2
    )
    assert not report.exists()
    before = singular.read_bytes()
    assert (
        main(
            [
                "--capture",
                str(singular),
                "--output",
                str(report),
                "--basis-output",
                str(singular),
            ]
        )
        == 2
    )
    assert singular.read_bytes() == before
    assert not report.exists()


def test_main_cli_strict_without_traceback(singular, tmp_path, capsys):
    out = tmp_path / "report.json"
    assert main([123]) == 2
    assert (
        main(
            [
                "--capture",
                str(singular),
                "--output",
                str(out),
                "--max-rows",
                "1_024",
            ]
        )
        == 2
    )
    assert not out.exists()
    assert (
        main(
            [
                "--capture",
                str(singular),
                "--output",
                str(out),
                "--output",
                str(tmp_path / "other.json"),
            ]
        )
        == 2
    )
    assert not out.exists()
    assert not (tmp_path / "other.json").exists()
    # Abbreviated options and a repeated flag are not producer CLI forms.
    assert main(["--capt", str(singular), "--output", str(out)]) == 2
    assert (
        main(
            [
                "--capture",
                str(singular),
                "--output",
                str(out),
                "--require-compatible",
                "--require-compatible",
            ]
        )
        == 2
    )
    assert not out.exists()
    # An existing basis output refuses before the report is written.
    existing_basis = tmp_path / "existing.cfpb"
    existing_basis.write_bytes(b"keep me")
    assert (
        main(
            [
                "--capture",
                str(singular),
                "--output",
                str(out),
                "--basis-output",
                str(existing_basis),
            ]
        )
        == 2
    )
    assert not out.exists()
    assert existing_basis.read_bytes() == b"keep me"
    assert "Traceback" not in capsys.readouterr().err
