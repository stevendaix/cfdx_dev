"""Fail-closed validation regressions for the implicit FV pressure-face audit.

Every malformed/hostile input must be rejected with ``ValueError`` (or a
clean CLI exit 2 without traceback), never silently coerced, truncated,
followed through a symlink/FIFO, or allowed to overwrite an input.
Probes that can hang or abort the interpreter on the unfixed code (FIFO,
negative CSR index, huge split count) run in a bounded subprocess.
"""

from __future__ import annotations

import json
import os
import struct
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest
from scipy.sparse import csr_matrix

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from audit_bfs_fv_pressure_faces import (
    main,
    read_mesh,
    read_split,
    refine_implicit_faces,
    sha256,
    verify_capture_checksum,
    verify_face_operator,
)

CHECKSUM = "abcdef1234567890"


def inputs():
    a = csr_matrix(np.array([[3, -2, 0], [-2, 4, -2], [0, -2, 3]], dtype=float))
    high = np.array([2.0, 3.0, 1.0])
    low = np.array([0.0, 1e-9, 0.0])
    rhs = np.asarray(a @ high + a @ low)
    owner = np.array([0, 1, 0, 2], dtype=np.int64)
    neighbour = np.array([1, 2, -1, -1], dtype=np.int64)
    outlet = np.array([2, 3], dtype=np.int64)
    return a, rhs, high, low, owner, neighbour, outlet


def split_text(rows=((1.0, 0.0), (2.0, 0.0)), checksum=CHECKSUM, count=None):
    lines = [
        "CFDX_PRESSURE_SPLIT_V1",
        f"{len(rows) if count is None else count} {checksum}",
    ]
    lines.extend(f"{float(h).hex()} {float(l).hex()}" for h, l in rows)
    return "\n".join(lines) + "\n"


def write_mesh(path, **overrides):
    data = {
        "owner": np.array([0, 1, 0, 2], dtype=np.uint64),
        "neighbour": np.array([1, 2, -1, -1], dtype=np.int64),
        "patch_face_ids": np.array([2, 3], dtype=np.uint64),
        "patch_face_offsets": np.array([0, 2], dtype=np.uint64),
    }
    attrs = {"n_cells": "3", "boundary_patches": "outlet:2:2:1"}
    for key, value in overrides.items():
        if key in attrs or value is None and key in ("n_cells", "boundary_patches"):
            attrs[key] = value
        else:
            data[key] = value
    with h5py.File(path, "w") as mesh:
        for key, value in attrs.items():
            if value is not None:
                mesh.attrs[key] = value
        for key, value in data.items():
            if value is None:
                continue
            if isinstance(value, str) and value == "GROUP":
                mesh.create_group(key)
            else:
                mesh.create_dataset(key, data=value)
    return path


def capture_text():
    """Producer-form capture of the 3x3 nominal operator; returns (text, footer)."""
    a, rhs, *_ = inputs()
    tolerance = 1e-11
    bits = lambda x: struct.unpack("<Q", struct.pack("<d", float(x)))[0]
    words = [3, 3, a.nnz, 1, 0, 0, 100, bits(tolerance)]
    words.extend(int(v) for v in a.indptr)
    for col, value in zip(a.indices, a.data):
        words.extend([int(col), bits(value)])
    for b in rhs:
        words.extend([bits(b), bits(0.0)])
    state = 14695981039346656037
    for word in words:
        for byte in int(word).to_bytes(8, "little"):
            state = ((state ^ byte) * 1099511628211) & ((1 << 64) - 1)
    footer = f"{state:x}"
    lines = [
        "CFDX_LINEAR_REPLAY_V1",
        "1 0 0",
        f"3 3 {a.nnz} 100",
        f"{bits(tolerance):x}",
    ]
    lines.extend(f"{int(v):x}" for v in a.indptr)
    lines.extend(f"{int(c):x} {bits(v):x}" for c, v in zip(a.indices, a.data))
    lines.extend(f"{bits(b):x} {bits(0.0):x}" for b in rhs)
    lines.append(footer)
    return "\n".join(lines) + "\n", footer


def write_case(tmp_path):
    """Nominal mesh/capture/split trio; returns paths and footer."""
    _, _, high, low, *_ = inputs()
    text, footer = capture_text()
    mesh = write_mesh(tmp_path / "mesh.h5")
    capture = tmp_path / "case.cfdxlin"
    capture.write_text(text, encoding="ascii")
    split = tmp_path / "case.split"
    split.write_text(
        split_text(tuple(zip(high, low)), checksum=footer), encoding="ascii"
    )
    return mesh, capture, split, footer


def run_cli(args, timeout=20):
    return subprocess.run(
        [sys.executable, str(SCRIPTS / "audit_bfs_fv_pressure_faces.py"), *args],
        capture_output=True,
        check=False,
        text=True,
        timeout=timeout,
    )


def cli_args(mesh, capture, split, out, *extra):
    return [
        "--mesh",
        str(mesh),
        "--capture",
        str(capture),
        "--split",
        str(split),
        "--out",
        str(out),
        *extra,
    ]


# ---------------------------------------------------------------- split file


@pytest.mark.parametrize(
    "text",
    [
        split_text().replace("0x1.0000000000000p+0", "0x1p+0"),  # non-canonical hex
        split_text().replace("0x1.0000000000000p+0", "1.5"),  # decimal read as hex
        split_text().replace("0x1.0000000000000p+0", "inf"),
        split_text().replace("0x1.0000000000000p+0", "nan"),
        split_text().replace("0x1.0000000000000p+0", "+0x1.0000000000000p+0"),
        split_text().replace("0x1.0000000000000p+0", "0X1.0000000000000P+0"),
        split_text().replace(" ", "  ", 2),  # doubled separator in header row
        split_text().replace("\n", "\r\n"),
        split_text()[:-1],  # missing final newline
        split_text() + "\n",  # trailing blank line
        " " + split_text(),
        split_text(checksum=CHECKSUM.upper()),
        split_text(checksum="0" + CHECKSUM),  # zero-padded checksum
        split_text(count="02"),
        split_text(count="+2"),
        split_text().replace("CFDX_PRESSURE_SPLIT_V1", "CFDX_PRESSURE_SPLIT_V1 "),
    ],
)
def test_split_rejects_noncanonical_forms(tmp_path, text):
    path = tmp_path / "p.split"
    path.write_text(text, encoding="ascii")
    with pytest.raises(ValueError):
        read_split(path, 2, CHECKSUM)


@pytest.mark.parametrize("count", [True, 2.0, "2", -1, 0])
def test_split_rejects_bad_count(tmp_path, count):
    path = tmp_path / "p.split"
    path.write_text(split_text(), encoding="ascii")
    with pytest.raises(ValueError):
        read_split(path, count, CHECKSUM)


@pytest.mark.parametrize(
    "checksum", [None, 123, "", "zz", "ABCDEF1234567890", "0abcdef123456789"]
)
def test_split_rejects_bad_expected_checksum(tmp_path, checksum):
    path = tmp_path / "p.split"
    path.write_text(split_text(), encoding="ascii")
    with pytest.raises(ValueError):
        read_split(path, 2, checksum)


def test_split_rejects_symlink_and_directory(tmp_path):
    target = tmp_path / "real.split"
    target.write_text(split_text(), encoding="ascii")
    link = tmp_path / "link.split"
    link.symlink_to(target)
    with pytest.raises(ValueError):
        read_split(link, 2, CHECKSUM)
    with pytest.raises((ValueError, OSError)):
        read_split(tmp_path, 2, CHECKSUM)


def test_split_fifo_does_not_block(tmp_path):
    fifo = tmp_path / "p.split"
    os.mkfifo(fifo)
    probe = (
        f"import sys; sys.path.insert(0, {str(SCRIPTS)!r})\n"
        "from pathlib import Path\n"
        "from audit_bfs_fv_pressure_faces import read_split\n"
        f"try:\n read_split(Path({str(fifo)!r}), 2, {CHECKSUM!r})\nexcept ValueError:\n print('rejected')\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", probe],
        check=False,
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert result.stdout.strip() == "rejected"


def test_split_huge_count_rejected_without_allocation(tmp_path):
    path = tmp_path / "p.split"
    path.write_text(split_text(), encoding="ascii")
    probe = (
        f"import sys; sys.path.insert(0, {str(SCRIPTS)!r})\n"
        "from pathlib import Path\n"
        "from audit_bfs_fv_pressure_faces import read_split\n"
        f"try:\n read_split(Path({str(path)!r}), 10**12, {CHECKSUM!r})\nexcept ValueError:\n print('rejected')\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", probe],
        check=False,
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert result.stdout.strip() == "rejected"


def test_split_oversized_extra_data_rejected(tmp_path):
    path = tmp_path / "p.split"
    path.write_text(split_text() + "x" * 1_000_000, encoding="ascii")
    with pytest.raises(ValueError):
        read_split(path, 2, CHECKSUM)


# --------------------------------------------------------------------- mesh


@pytest.mark.parametrize(
    "overrides",
    [
        {"owner": np.array([0.9, 1, 0, 2])},  # float truncated to int
        {"owner": np.array([True, True, False, True])},
        {"owner": np.array([[0, 1], [0, 2]], dtype=np.uint64)},  # 2-D
        {"owner": np.array([0, 1, 0, 2**64 - 1], dtype=np.uint64)},  # wraps to -1
        {"neighbour": np.array([1.0, 2, -1, -1])},
        {"neighbour": np.array([1, 2, 2**64 - 1, 2**64 - 1], dtype=np.uint64)},
        {"patch_face_ids": np.array([2.0, 3.0])},
        {"patch_face_offsets": np.array([0.0, 2.0])},
        {
            "patch_face_offsets": np.array([-2, 2], dtype=np.int64)
        },  # negative slice wrap
        {"patch_face_offsets": np.array([1, 2], dtype=np.uint64)},  # must start at 0
        {"patch_face_offsets": np.array([0, 3], dtype=np.uint64)},  # past face_ids
        {"patch_face_offsets": np.array([0, 2, 2], dtype=np.uint64)},  # count mismatch
        {"boundary_patches": "outlet:0:2:1"},  # descriptor first != face_ids[0]
        {"boundary_patches": "outlet:2:1:1"},  # descriptor count != CSR span
        {"boundary_patches": "outlet:2:2"},  # missing type field
        {"boundary_patches": "outlet:2:2:1:extra"},
        {"boundary_patches": "outlet:02:2:1"},
        {"boundary_patches": "outlet:2:2:-1"},
        {"boundary_patches": "outlet:2:2:4294967296"},  # type > uint32
        {"boundary_patches": ":2:2:1"},  # empty name
        {"boundary_patches": "outlet:2:2:1;outlet:2:0:1"},  # duplicate name
        {"boundary_patches": "wall:2:2:1"},  # pressure patch absent
        {"n_cells": "03"},
        {"n_cells": " 3"},
        {"n_cells": "+3"},
        {"n_cells": 3.0},
        {"n_cells": True},
        {"n_cells": None},
        {"boundary_patches": None},
        {"owner": None},
        {"owner": "GROUP"},
        # Boundary face 3 claimed by no patch: patches must partition them.
        {
            "patch_face_ids": np.array([2], dtype=np.uint64),
            "patch_face_offsets": np.array([0, 1], dtype=np.uint64),
            "boundary_patches": "outlet:2:1:1",
        },
        # Internal face claimed as outlet.
        {
            "patch_face_ids": np.array([1, 3], dtype=np.uint64),
            "boundary_patches": "outlet:1:2:1",
        },
    ],
)
def test_mesh_rejects_malformed_topology(tmp_path, overrides):
    path = write_mesh(tmp_path / "mesh.h5", **overrides)
    with pytest.raises(ValueError):
        read_mesh(path, "outlet")


@pytest.mark.parametrize("patch", ["", "out:let", "out;let", " outlet", None, 3])
def test_mesh_rejects_bad_pressure_patch_name(tmp_path, patch):
    path = write_mesh(tmp_path / "mesh.h5")
    with pytest.raises(ValueError):
        read_mesh(path, patch)


def test_mesh_rejects_symlink_and_non_hdf5(tmp_path):
    target = write_mesh(tmp_path / "real.h5")
    link = tmp_path / "link.h5"
    link.symlink_to(target)
    with pytest.raises(ValueError):
        read_mesh(link, "outlet")
    junk = tmp_path / "junk.h5"
    junk.write_bytes(b"not hdf5 at all")
    with pytest.raises(ValueError):
        read_mesh(junk, "outlet")


def test_mesh_fifo_does_not_block(tmp_path):
    fifo = tmp_path / "mesh.h5"
    os.mkfifo(fifo)
    probe = (
        f"import sys; sys.path.insert(0, {str(SCRIPTS)!r})\n"
        "from pathlib import Path\n"
        "from audit_bfs_fv_pressure_faces import read_mesh\n"
        f"try:\n read_mesh(Path({str(fifo)!r}), 'outlet')\nexcept ValueError:\n print('rejected')\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", probe],
        check=False,
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert result.stdout.strip() == "rejected"


def test_mesh_nominal_and_int_n_cells(tmp_path):
    n, owner, neighbour, outlet = read_mesh(write_mesh(tmp_path / "m.h5"), "outlet")
    assert (n, owner.tolist(), neighbour.tolist(), outlet.tolist()) == (
        3,
        [0, 1, 0, 2],
        [1, 2, -1, -1],
        [2, 3],
    )
    path = write_mesh(tmp_path / "m2.h5", n_cells=3)
    assert read_mesh(path, "outlet")[0] == 3


# ------------------------------------------------------- operator / refine


@pytest.mark.parametrize(
    "mutate",
    [
        lambda a, b, h, l, o, n, out: (a.tocsc(), b, h, l, o, n, out),
        lambda a, b, h, l, o, n, out: (a.toarray(), b, h, l, o, n, out),
        lambda a, b, h, l, o, n, out: (a.astype(complex), b, h, l, o, n, out),
        lambda a, b, h, l, o, n, out: (a, b.astype(complex), h, l, o, n, out),
        lambda a, b, h, l, o, n, out: (a, b, h.astype(complex), l, o, n, out),
        lambda a, b, h, l, o, n, out: (
            a,
            np.array([True, False, True]),
            h,
            l,
            o,
            n,
            out,
        ),
        lambda a, b, h, l, o, n, out: (a, b.reshape(3, 1), h, l, o, n, out),
        lambda a, b, h, l, o, n, out: (a, b, h, l, o.astype(float), n, out),
        lambda a, b, h, l, o, n, out: (a, b, h, l, o, n.astype(float), out),
        lambda a, b, h, l, o, n, out: (a, b, h, l, o, n, out.astype(float)),
        lambda a, b, h, l, o, n, out: (a, b, h, l, o, n, np.array([], dtype=np.int64)),
        lambda a, b, h, l, o, n, out: (a, b, h, l, o, n, np.array([2, 2])),
        lambda a, b, h, l, o, n, out: (a, b, h, l, o, n, np.array([2, 9])),
        lambda a, b, h, l, o, n, out: (
            a,
            b,
            h,
            l,
            np.array([0, 1, 0, 2**64 - 1], dtype=np.uint64),
            n,
            out,
        ),
        lambda a, b, h, l, o, n, out: (None, b, h, l, o, n, out),
        lambda a, b, h, l, o, n, out: (a, None, h, l, o, n, out),
    ],
)
def test_operator_rejects_malformed_inputs(mutate):
    args = mutate(*inputs())
    with pytest.raises(ValueError):
        verify_face_operator(*args, target_tolerance=1e-11)


@pytest.mark.parametrize(
    "tolerance", [True, "1e-11", None, 0.0, -1.0, float("inf"), float("nan")]
)
def test_operator_rejects_bad_tolerance(tolerance):
    with pytest.raises(ValueError):
        verify_face_operator(*inputs(), target_tolerance=tolerance)


def test_operator_rejects_duplicate_and_unsorted_csr():
    _, b, h, l, o, n, out = inputs()
    dup = csr_matrix(
        (
            np.array([3.0, -1.0, -1.0, -2.0, 4.0, -2.0, -2.0, 3.0]),
            np.array([0, 1, 1, 0, 1, 2, 1, 2]),
            np.array([0, 3, 6, 8]),
        ),
        shape=(3, 3),
    )
    with pytest.raises(ValueError):
        verify_face_operator(dup, b, h, l, o, n, out, target_tolerance=1e-11)


def test_operator_negative_csr_index_rejected_without_abort():
    probe = (
        f"import sys; sys.path.insert(0, {str(SCRIPTS)!r})\n"
        "import numpy as np\n"
        "from scipy.sparse import csr_matrix\n"
        "from audit_bfs_fv_pressure_faces import verify_face_operator\n"
        "a = csr_matrix((np.array([3.0,-2.0,-2.0,4.0,-2.0,-2.0,3.0]),"
        " np.array([0,-1,0,1,2,1,2]), np.array([0,2,5,7])), shape=(3,3))\n"
        "try:\n"
        " verify_face_operator(a, np.ones(3), np.ones(3), np.zeros(3),"
        " np.array([0,1,0,2]), np.array([1,2,-1,-1]), np.array([2,3]),"
        " target_tolerance=1e-11)\n"
        "except ValueError:\n print('rejected')\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", probe],
        check=False,
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert result.stdout.strip() == "rejected", result.stderr


@pytest.mark.parametrize("iterations", [True, 1.0, "1", None, -1, 4])
def test_refine_rejects_bad_iterations(iterations):
    with pytest.raises(ValueError):
        refine_implicit_faces(*inputs(), target_tolerance=1e-11, iterations=iterations)


def test_refine_nominal_iterations():
    r = refine_implicit_faces(*inputs(), target_tolerance=1e-11, iterations=1)
    assert r["final_implicit_face_gate_pass"]
    assert r["refinement_count"] == 1


# ------------------------------------------------------------- checksum/sha


def test_verify_checksum_binds_matrix_rhs_and_footer(tmp_path):
    _mesh, capture, _split, footer = write_case(tmp_path)
    from seed_bfs_pressure_from_capture import read_capture

    a, rhs, meta = read_capture(capture)
    assert meta["checksum"] == footer
    verify_capture_checksum(capture, a, rhs, footer)
    other = a.copy()
    other.data[0] += 1.0
    with pytest.raises(ValueError):
        verify_capture_checksum(capture, other, rhs, footer)
    with pytest.raises(ValueError):
        verify_capture_checksum(capture, a, rhs + 1.0, footer)
    with pytest.raises(ValueError):
        verify_capture_checksum(capture, a.tocsc(), rhs, footer)
    with pytest.raises(ValueError):
        verify_capture_checksum(capture, a, rhs, footer.upper())
    with pytest.raises(ValueError):
        verify_capture_checksum(capture, a, rhs, "0" + footer)
    link = tmp_path / "link.cfdxlin"
    link.symlink_to(capture)
    with pytest.raises((ValueError, OSError)):
        verify_capture_checksum(link, a, rhs, footer)


def test_sha256_rejects_symlink_and_fifo(tmp_path):
    target = tmp_path / "real.bin"
    target.write_bytes(b"data")
    link = tmp_path / "link.bin"
    link.symlink_to(target)
    with pytest.raises((ValueError, OSError)):
        sha256(link)
    fifo = tmp_path / "fifo.bin"
    os.mkfifo(fifo)
    probe = (
        f"import sys; sys.path.insert(0, {str(SCRIPTS)!r})\n"
        "from pathlib import Path\n"
        "from audit_bfs_fv_pressure_faces import sha256\n"
        f"try:\n sha256(Path({str(fifo)!r}))\nexcept (ValueError, OSError):\n print('rejected')\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", probe],
        check=False,
        capture_output=True,
        text=True,
        timeout=15,
    )
    assert result.stdout.strip() == "rejected"


# ---------------------------------------------------------------------- CLI


def test_cli_nominal(tmp_path):
    mesh, capture, split, footer = write_case(tmp_path)
    out = tmp_path / "report.json"
    result = run_cli(cli_args(mesh, capture, split, out))
    assert result.returncode == 0, result.stderr
    report = json.loads(out.read_text())
    assert report["final_implicit_face_gate_pass"]
    assert report["provenance"]["split_capture_checksum"] == footer
    assert len(report["provenance"]["mesh_sha256"]) == 64
    assert not report["physical_fv_flux_qualified"]


def test_cli_rejects_abbreviation_duplicate_and_bad_refinements(tmp_path):
    mesh, capture, split, _ = write_case(tmp_path)
    out = tmp_path / "report.json"
    abbrev = [
        "--mes",
        str(mesh),
        "--capture",
        str(capture),
        "--split",
        str(split),
        "--out",
        str(out),
    ]
    assert run_cli(abbrev).returncode == 2
    dup = cli_args(
        mesh, capture, split, out, "--refinements", "1", "--refinements", "2"
    )
    assert run_cli(dup).returncode == 2
    for bad in ("+1", "01", "4", "-1", "x"):
        result = run_cli(cli_args(mesh, capture, split, out, "--refinements", bad))
        assert result.returncode == 2, bad
        assert "Traceback" not in result.stderr


def test_cli_errors_are_clean_exit_2(tmp_path):
    _mesh, capture, split, _ = write_case(tmp_path)
    out = tmp_path / "report.json"
    result = run_cli(cli_args(tmp_path / "missing.h5", capture, split, out))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert not out.exists()


@pytest.mark.parametrize("which", ["mesh", "capture", "split"])
def test_cli_out_must_not_alias_inputs(tmp_path, which):
    mesh, capture, split, _ = write_case(tmp_path)
    paths = {"mesh": mesh, "capture": capture, "split": split}
    before = paths[which].read_bytes()
    result = run_cli(cli_args(mesh, capture, split, paths[which]))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert paths[which].read_bytes() == before


def test_cli_out_symlink_hardlink_fifo_and_parent_symlink(tmp_path):
    mesh, capture, split, _ = write_case(tmp_path)
    victim = tmp_path / "victim.json"
    victim.write_text("keep me")
    link = tmp_path / "link.json"
    link.symlink_to(victim)
    assert run_cli(cli_args(mesh, capture, split, link)).returncode == 2
    assert victim.read_text() == "keep me"
    hard = tmp_path / "hard.json"
    os.link(capture, hard)
    capture_before = capture.read_bytes()
    assert run_cli(cli_args(mesh, capture, split, hard)).returncode == 2
    assert capture.read_bytes() == capture_before
    fifo = tmp_path / "fifo.json"
    os.mkfifo(fifo)
    assert run_cli(cli_args(mesh, capture, split, fifo), timeout=15).returncode == 2
    real_dir = tmp_path / "real"
    real_dir.mkdir()
    dir_link = tmp_path / "dirlink"
    dir_link.symlink_to(real_dir, target_is_directory=True)
    result = run_cli(cli_args(mesh, capture, split, dir_link / "report.json"))
    assert result.returncode == 2
    assert not (real_dir / "report.json").exists()


def test_cli_input_symlink_rejected(tmp_path):
    mesh, capture, split, _ = write_case(tmp_path)
    link = tmp_path / "mesh-link.h5"
    link.symlink_to(mesh)
    out = tmp_path / "report.json"
    result = run_cli(cli_args(link, capture, split, out))
    assert result.returncode == 2
    assert not out.exists()


def test_main_rejects_nonstring_argv():
    with pytest.raises((ValueError, SystemExit)):
        main([123])
