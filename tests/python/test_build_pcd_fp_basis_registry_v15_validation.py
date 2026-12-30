from __future__ import annotations

import json
import os
import struct
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse import csr_matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from build_pcd_fp_basis_registry_v15 import (
    build_registry,
    certify_and_encode,
    fnv64_matrix,
    main,
)
from certify_pcd_fp_bi_nullspace_v13 import CertificateError

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"


def matrix(scale: float = 1.0) -> csr_matrix:
    return csr_matrix(
        np.array([[scale, -scale], [2 * scale, -2 * scale]], dtype=np.float64)
    )


def make_capture(path: Path, a: csr_matrix) -> None:
    a = a.tocsr()
    n = a.shape[0]
    raw = b"CFDXFP01" + struct.pack("<QQ", n, a.nnz)
    raw += a.indptr.astype("<u4").tobytes()
    raw += a.indices.astype("<u4").tobytes()
    raw += a.data.astype("<f8").tobytes()
    raw += np.array([1.0, 0.0], dtype="<f8").tobytes()
    raw += np.zeros(n, dtype="<f8").tobytes()
    path.write_bytes(raw)


def run_snippet(code: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        timeout=20,
        check=False,
    )


# --- certify_and_encode / fnv64_matrix input contract -------------------------


def test_min_gap_cannot_be_weakened():
    weak = csr_matrix(np.diag([1.0, 1.5e-12, 9e-13]))
    with pytest.raises(CertificateError):
        certify_and_encode(weak)
    for bad in (1.0, 0.0, -5.0, float("nan"), float("inf"), "1e3", True, None):
        with pytest.raises(CertificateError):
            certify_and_encode(matrix(), min_gap=bad)


def test_rank_rtol_strict():
    for bad in (
        "1e-12",
        True,
        None,
        float("nan"),
        float("inf"),
        0.0,
        -1e-12,
        0.5,
        1e-6,
    ):
        with pytest.raises(CertificateError):
            certify_and_encode(matrix(), rank_rtol=bad)


def test_non_square_and_oversized_rejected():
    for shape in ((2, 3), (3, 2), (0, 0)):
        a = np.zeros(shape)
        if a.size:
            a[0, 0] = 1.0
        with pytest.raises(CertificateError):
            certify_and_encode(csr_matrix(a))
        with pytest.raises(CertificateError):
            fnv64_matrix(csr_matrix(a))
    big = csr_matrix(np.diag(np.concatenate([np.ones(1024), [0.0]])))
    with pytest.raises(CertificateError):
        certify_and_encode(big)


def test_complex_bool_and_nonfinite_rejected_cleanly():
    complex_matrix = csr_matrix(np.array([[1 + 5j, -1 - 5j], [2 + 10j, -2 - 10j]]))
    with pytest.raises(CertificateError):
        certify_and_encode(complex_matrix)
    with pytest.raises(CertificateError):
        fnv64_matrix(complex_matrix)
    with pytest.raises(CertificateError):
        certify_and_encode(csr_matrix(np.array([[True, False], [True, False]])))
    for value in (np.nan, np.inf, -np.inf):
        with pytest.raises(CertificateError):
            certify_and_encode(csr_matrix(np.array([[value, 0.0], [0.0, 0.0]])))


def test_overflow_norm_rejected():
    scale = 1.2e308
    with pytest.raises(CertificateError):
        certify_and_encode(csr_matrix(np.array([[scale, -scale], [0.0, 0.0]])))


def test_non_csr_inputs_rejected_cleanly():
    for bad in (np.array([[1.0, -1.0], [2.0, -2.0]]), [[1.0]], None, "x", 3):
        with pytest.raises(CertificateError):
            certify_and_encode(bad)
        with pytest.raises(CertificateError):
            fnv64_matrix(bad)


def test_mutated_csr_rejected_without_crash():
    # Mutated CSR arrays used to segfault/abort inside toarray(); run isolated
    # so a regression cannot take the whole suite down with it.
    code = f"""
import sys
sys.path.insert(0, {str(SCRIPTS)!r})
import numpy as np
from scipy.sparse import csr_matrix
from build_pcd_fp_basis_registry_v15 import certify_and_encode, fnv64_matrix
from certify_pcd_fp_bi_nullspace_v13 import CertificateError

def base():
    return csr_matrix(np.array([[1.0, -1.0], [2.0, -2.0]]))

mutations = [
    lambda m: m.indices.__setitem__(0, -1),
    lambda m: m.indices.__setitem__(0, 5),
    lambda m: m.indices.__setitem__(1, 0),
    lambda m: m.indptr.__setitem__(1, 99),
    lambda m: m.indptr.__setitem__(0, 1),
    lambda m: m.data.__setitem__(0, np.nan),
    lambda m: setattr(m, "data", [1.0, -1.0, 2.0, -2.0]),
    lambda m: setattr(m, "indices", np.array([0.0, 1.0, 0.0, 1.0])),
]
for mutate in mutations:
    for func in (fnv64_matrix, certify_and_encode):
        m = base()
        mutate(m)
        try:
            func(m)
        except CertificateError:
            continue
        raise SystemExit(f"accepted mutated CSR via {{func.__name__}}")
print("OK")
"""
    result = run_snippet(code)
    assert result.returncode == 0, result.stderr
    assert "OK" in result.stdout


def test_infinite_gap_certificate_is_json_safe():
    payload, certificate = certify_and_encode(csr_matrix(np.diag([10.0, 0.0])))
    assert payload[:8] == b"CFDXNB13"
    assert certificate["spectral_gap"] is None
    json.dumps(certificate, allow_nan=False)


# --- build_registry contract ---------------------------------------------------


def test_registry_argument_types_and_no_side_effects(tmp_path):
    capture = tmp_path / "a.cfp"
    make_capture(capture, matrix())
    registry = tmp_path / "registry"
    for captures, directory, max_rows in (
        ("abc", registry, 1024),
        (None, registry, 1024),
        ([], registry, 1024),
        ([capture], 123, 1024),
        ([capture], b"registry", 1024),
        ([capture], registry, "16"),
        ([capture], registry, True),
        ([capture], registry, 0),
        ([capture], registry, 1025),
        ([capture] * 1025, registry, 1024),
    ):
        with pytest.raises(CertificateError):
            build_registry(captures, directory, max_rows=max_rows)
        assert not registry.exists()


def test_failed_certification_writes_nothing(tmp_path):
    good = tmp_path / "good.cfp"
    bad = tmp_path / "bad.cfp"
    make_capture(good, matrix())
    make_capture(bad, csr_matrix(np.eye(2)))
    registry = tmp_path / "registry"
    with pytest.raises(CertificateError):
        build_registry([good, bad], registry)
    assert not registry.exists()


def test_infinite_gap_registry_builds_manifest(tmp_path):
    capture = tmp_path / "diag.cfp"
    # nnz == n via an explicit zero, exactly-zero null singular value.
    a = csr_matrix(
        (np.array([10.0, 0.0]), np.array([0, 1]), np.array([0, 1, 2])),
        shape=(2, 2),
    )
    make_capture(capture, a)
    registry = tmp_path / "registry"
    report = build_registry([capture], registry)
    assert report["records"][0]["spectral_gap"] is None
    manifest = json.loads((registry / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["records"][0]["spectral_gap"] is None


def test_manifest_symlink_and_capture_named_manifest_refused(tmp_path):
    capture = tmp_path / "a.cfp"
    make_capture(capture, matrix())
    registry = tmp_path / "registry"
    registry.mkdir()
    victim = tmp_path / "victim.txt"
    victim.write_text("VICTIM", encoding="utf-8")
    (registry / "manifest.json").symlink_to(victim)
    with pytest.raises(CertificateError):
        build_registry([capture], registry)
    assert victim.read_text(encoding="utf-8") == "VICTIM"
    assert list(registry.glob("*.cfpb")) == []

    registry2 = tmp_path / "registry2"
    registry2.mkdir()
    named = registry2 / "manifest.json"
    make_capture(named, matrix())
    before = named.read_bytes()
    with pytest.raises(CertificateError):
        build_registry([named], registry2)
    assert named.read_bytes() == before
    assert list(registry2.glob("*.cfpb")) == []


def test_manifest_directory_refused_before_writing_basis(tmp_path):
    capture = tmp_path / "a.cfp"
    make_capture(capture, matrix())
    registry = tmp_path / "registry"
    (registry / "manifest.json").mkdir(parents=True)
    with pytest.raises(CertificateError):
        build_registry([capture], registry)
    assert list(registry.glob("*.cfpb")) == []


def test_existing_destination_conflict_writes_nothing(tmp_path):
    first = tmp_path / "a.cfp"
    second = tmp_path / "b.cfp"
    make_capture(first, matrix(1.0))
    make_capture(second, matrix(2.0))
    _, certificate = certify_and_encode(matrix(2.0))
    registry = tmp_path / "registry"
    registry.mkdir()
    destination = registry / (certificate["hash"] + ".cfpb")
    destination.write_bytes(b"different")
    with pytest.raises(CertificateError):
        build_registry([first, second], registry)
    assert destination.read_bytes() == b"different"
    assert list(registry.glob("*.cfpb")) == [destination]
    assert not (registry / "manifest.json").exists()


def test_destination_fifo_and_symlink_refused_without_blocking(tmp_path):
    capture = tmp_path / "a.cfp"
    make_capture(capture, matrix())
    _, certificate = certify_and_encode(matrix())
    for kind in ("fifo", "symlink"):
        registry = tmp_path / f"registry-{kind}"
        registry.mkdir()
        destination = registry / (certificate["hash"] + ".cfpb")
        if kind == "fifo":
            os.mkfifo(destination)
        else:
            destination.symlink_to("/dev/zero")
        code = f"""
import sys
sys.path.insert(0, {str(SCRIPTS)!r})
from pathlib import Path
from build_pcd_fp_basis_registry_v15 import build_registry
from certify_pcd_fp_bi_nullspace_v13 import CertificateError
try:
    build_registry([Path({str(capture)!r})], Path({str(registry)!r}))
except CertificateError:
    print("REFUSED")
else:
    raise SystemExit("accepted hostile destination")
"""
        result = run_snippet(code)
        assert result.returncode == 0, result.stderr
        assert "REFUSED" in result.stdout
        assert not (registry / "manifest.json").exists()


def test_destination_directory_refused(tmp_path):
    capture = tmp_path / "a.cfp"
    make_capture(capture, matrix())
    _, certificate = certify_and_encode(matrix())
    registry = tmp_path / "registry"
    (registry / (certificate["hash"] + ".cfpb")).mkdir(parents=True)
    with pytest.raises(CertificateError):
        build_registry([capture], registry)
    assert not (registry / "manifest.json").exists()


def test_idempotent_refresh_preserved(tmp_path):
    capture = tmp_path / "a.cfp"
    make_capture(capture, matrix())
    registry = tmp_path / "registry"
    first = build_registry([capture], registry, max_rows=16)
    basis = registry / (first["records"][0]["hash"] + ".cfpb")
    before = basis.read_bytes()
    second = build_registry((capture,), str(registry), max_rows=16)
    assert second == first
    assert basis.read_bytes() == before


def test_registry_path_is_file_refused(tmp_path):
    capture = tmp_path / "a.cfp"
    make_capture(capture, matrix())
    not_a_dir = tmp_path / "file"
    not_a_dir.write_text("x", encoding="utf-8")
    with pytest.raises(CertificateError):
        build_registry([capture], not_a_dir)


# --- CLI -----------------------------------------------------------------------


def test_cli_strict_and_nominal(tmp_path, capsys):
    capture = tmp_path / "a.cfp"
    make_capture(capture, matrix())
    registry = tmp_path / "registry"
    assert (
        main(
            [
                "--capture",
                str(capture),
                "--directory",
                str(registry),
                "--max-rows",
                "16",
            ]
        )
        == 0
    )
    out, _ = capsys.readouterr()
    assert "PCD_FP_REGISTRY_V15 bases=1" in out
    for argv in (
        ["--capt", str(capture), "--directory", str(tmp_path / "r2")],
        [
            "--capture",
            str(capture),
            "--directory",
            str(tmp_path / "r3"),
            "--directory",
            str(tmp_path / "r4"),
        ],
        [
            "--capture",
            str(capture),
            "--directory",
            str(tmp_path / "r5"),
            "--max-rows",
            "1_024",
        ],
        [
            "--capture",
            str(capture),
            "--directory",
            str(tmp_path / "r6"),
            "--max-rows",
            "16",
            "--max-rows",
            "16",
        ],
        ["--capture", 123, "--directory", str(tmp_path / "r7")],
        "not-a-list",
    ):
        assert main(argv) == 2
    for name in ("r2", "r3", "r4", "r5", "r6", "r7"):
        assert not (tmp_path / name).exists()
