"""Fail-closed validation regressions for the NACA farfield flux audit.

Producer shapes: CFDX HDF5 mesh (``name:first:count:type`` patch metadata,
16-hex hashes, uint64 owner / int64 neighbour, patch CSR partitioning the
boundary faces) and the C++ face-flux CSV (exact header, sequential faces,
finite geometry/flux on *every* face).  Malformed or hostile inputs must
raise ``ValueError`` (or a clean CLI exit 2), never be silently coerced,
followed through a symlink/FIFO, or allowed to overwrite an input.
Probes that can hang on the unfixed code run in a bounded subprocess.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import audit_naca_farfield_flux as audit

HEADER = "face,owner,neighbour,cx,cy,cz,sx,sy,sz,mass_flux"
ROWS = [
    "0,0,1,0,0,0,0.5,0,0,0.5",
    "1,0,-1,0,1,0,-1,0,0,0",
    "2,1,-1,20,1,0,1,0,0,0.9",
    "3,1,-1,20,-1,0,-0.5,0,0,-0.4",
]


def write_case(tmp_path, *, attrs=None, datasets=None, csv_text=None, links=None):
    mesh = tmp_path / "mesh.h5"
    all_attrs = {
        "boundary_patches": "airfoil:1:1:0;farfield:2:2:7",
        "n_cells": "2",
        "n_faces": "4",
        "mesh_hash": "0123456789abcdef",
        "topology_hash": "fedcba9876543210",
    }
    all_attrs.update(attrs or {})
    all_data = {
        "owner": np.array([0, 0, 1, 1], dtype=np.uint64),
        "neighbour": np.array([1, -1, -1, -1], dtype=np.int64),
        "patch_face_offsets": np.array([0, 1, 3], dtype=np.uint64),
        "patch_face_ids": np.array([1, 2, 3], dtype=np.uint64),
    }
    all_data.update(datasets or {})
    with h5py.File(mesh, "w") as handle:
        for key, value in all_attrs.items():
            if value is not None:
                handle.attrs[key] = value
        for key, value in all_data.items():
            if value is not None:
                handle.create_dataset(key, data=value)
        for key, target in (links or {}).items():
            handle[key] = h5py.SoftLink(target)
    flux = tmp_path / "flux.csv"
    flux.write_text(
        csv_text if csv_text is not None else HEADER + "\n" + "\n".join(ROWS) + "\n",
        encoding="utf-8",
    )
    return mesh, flux


def mutated_csv(index, row):
    rows = list(ROWS)
    rows[index] = row
    return HEADER + "\n" + "\n".join(rows) + "\n"


def test_nominal_producer_shape_and_provenance(tmp_path):
    mesh, flux = write_case(tmp_path)
    result, rows = audit.analyze(mesh, flux)
    assert result["selected_face_count"] == 2
    assert result["mismatch_l1"] == pytest.approx(0.2)
    assert result["mesh"]["mesh_hash"] == "0123456789abcdef"
    assert len(result["provenance"]["mesh_sha256"]) == 64
    assert len(result["provenance"]["flux_sha256"]) == 64
    assert [row["face"] for row in rows] == [2, 3]
    # Fixed-length ASCII attributes (bytes from h5py) are producer-shaped.
    mesh2, flux2 = write_case(
        tmp_path / "b" if False else tmp_path,
        attrs={"boundary_patches": b"airfoil:1:1:0;farfield:2:2:7"},
    )
    assert audit.analyze(mesh2, flux2)[0]["selected_face_count"] == 2
    # CRLF line endings are tolerated by the C++ CSV consumer.
    mesh3, flux3 = write_case(
        tmp_path, csv_text=(HEADER + "\r\n" + "\r\n".join(ROWS) + "\r\n")
    )
    assert audit.analyze(mesh3, flux3)[0]["selected_face_count"] == 2


@pytest.mark.parametrize(
    "attrs",
    [
        {"mesh_hash": None},
        {"topology_hash": None},
        {"mesh_hash": "fixture-geometry"},
        {"mesh_hash": "0123456789ABCDEF"},
        {"mesh_hash": "0123456789abcde"},
        {"n_cells": 2.9},
        {"n_cells": True},
        {"n_cells": " 2"},
        {"n_cells": "+2"},
        {"n_cells": "02"},
        {"n_cells": "0"},
        {"n_faces": "5"},
        {"n_faces": 4.0},
        {"boundary_patches": None},
        {"boundary_patches": "airfoil:1:1:0;farfield:2:9:7"},
        {"boundary_patches": "airfoil:1:1:0;farfield:3:2:7"},
        {"boundary_patches": "airfoil:1:1:0;farfield:2:2:8"},
        {"boundary_patches": "airfoil:1:1:0;farfield:2:2:-1"},
        {"boundary_patches": "airfoil:1:1;farfield:2:2:7"},
        {"boundary_patches": "airfoil:1:1:0;farfield:2:2:7;"},
        {"boundary_patches": "air foil:1:1:0;farfield:2:2:7"},
        {"boundary_patches": "airfoil:1:1:0;airfoil:2:2:7"},
        {"boundary_patches": ""},
        {"boundary_patches": 42},
    ],
)
def test_forged_mesh_attributes_rejected(tmp_path, attrs):
    mesh, flux = write_case(tmp_path, attrs=attrs)
    with pytest.raises(ValueError):
        audit.analyze(mesh, flux)


@pytest.mark.parametrize(
    "datasets",
    [
        {"owner": np.array([0.0, 0, 1, 1])},
        {"owner": np.array([[0, 0, 1, 1]], dtype=np.uint64)},
        {"owner": np.array([True, False, True, True])},
        {"owner": np.array([0, 0, 1, 99], dtype=np.uint64)},
        {"owner": np.array([0, 0, 1, -1], dtype=np.int64)},
        {"neighbour": np.array([1, -2, -1, -1], dtype=np.int64)},
        {"neighbour": np.array([1, 99, -1, -1], dtype=np.int64)},
        {"neighbour": np.array([0, -1, -1, -1], dtype=np.int64)},
        {"neighbour": np.array([1, -1, -1], dtype=np.int64)},
        {"neighbour": np.array([1.0, -1, -1, -1])},
        {"patch_face_ids": np.array([1.0, 2, 3])},
        {"patch_face_ids": np.array([1, 2, 2], dtype=np.uint64)},
        {"patch_face_ids": np.array([1, 2, 0], dtype=np.uint64)},
        {"patch_face_ids": np.array([1, 2], dtype=np.uint64)},
        {"patch_face_offsets": np.array([0, 1, 99], dtype=np.uint64)},
        {"patch_face_offsets": np.array([1, 1, 3], dtype=np.uint64)},
        {"patch_face_offsets": np.array([0, 3, 1], dtype=np.uint64)},
        {"patch_face_offsets": np.array([0, -1, 3], dtype=np.int64)},
        {"owner": None},
        {"patch_face_ids": None},
    ],
)
def test_forged_mesh_datasets_rejected(tmp_path, datasets):
    # Keep the CSV consistent with a forged owner so only the mesh check
    # can reject it.
    csv_text = None
    if "owner" in datasets and datasets["owner"] is not None:
        owner = datasets["owner"]
        if getattr(owner, "ndim", 1) == 1 and len(owner) == 4:
            rows = []
            for index, row in enumerate(ROWS):
                fields = row.split(",")
                fields[1] = str(int(owner[index])) if int(owner[index]) >= 0 else "0"
                rows.append(",".join(fields))
            csv_text = HEADER + "\n" + "\n".join(rows) + "\n"
    mesh, flux = write_case(tmp_path, datasets=datasets, csv_text=csv_text)
    with pytest.raises(ValueError):
        audit.analyze(mesh, flux)


def test_soft_link_dataset_rejected(tmp_path):
    mesh, flux = write_case(
        tmp_path, datasets={"owner": None}, links={"owner": "/neighbour"}
    )
    with pytest.raises(ValueError):
        audit.analyze(mesh, flux)


@pytest.mark.parametrize(
    "csv_text",
    [
        # Extra / reordered / quoted / missing-final-newline / blank line.
        HEADER + ",extra\n" + "\n".join(row + ",x" for row in ROWS) + "\n",
        "owner,face,neighbour,cx,cy,cz,sx,sy,sz,mass_flux\n"
        + "\n".join(
            ",".join([r.split(",")[1], r.split(",")[0], *r.split(",")[2:]])
            for r in ROWS
        )
        + "\n",
        HEADER + "\n" + "\n".join(ROWS),
        HEADER + "\n\n" + "\n".join(ROWS) + "\n",
        HEADER + "\n" + "\n".join(ROWS) + "\n\n",
        "\ufeff" + HEADER + "\n" + "\n".join(ROWS) + "\n",
        # Non-selected faces were never parsed by the original code.
        mutated_csv(0, "0,0,1,garbage,0,0,0.5,0,0,0.5"),
        mutated_csv(0, "0,0,1,0,0,0,nan,0,0,0.5"),
        mutated_csv(0, "0,0,1,0,0,0,0,0,0,inf"),
        mutated_csv(0, "0,0,1,0,0,0,0,0,0,0.5"),
        mutated_csv(1, "1,0,-1,0,1,0,-1,0,0,1_0"),
        # Lax numeric spellings float()/int() would coerce.
        mutated_csv(2, "02,1,-1,20,1,0,1,0,0,0.9"),
        mutated_csv(2, "2,01,-1,20,1,0,1,0,0,0.9"),
        mutated_csv(2, "2,1,-01,20,1,0,1,0,0,0.9"),
        mutated_csv(2, "2,1,-0,20,1,0,1,0,0,0.9"),
        mutated_csv(2, "2,1,-1, 20,1,0,1,0,0,0.9"),
        mutated_csv(2, "2,1,-1,+20,1,0,1,0,0,0.9"),
        mutated_csv(2, "2,1,-1,.5,1,0,1,0,0,0.9"),
        mutated_csv(2, "2,1,-1,20.,1,0,1,0,0,0.9"),
        mutated_csv(2, "2,1,-1,2_0,1,0,1,0,0,0.9"),
        mutated_csv(2, "2,1,-1,20,1,0,1,0,0,0x1"),
        mutated_csv(2, '"2",1,-1,20,1,0,1,0,0,0.9'),
        mutated_csv(2, "٢,1,-1,20,1,0,1,0,0,0.9"),
        mutated_csv(2, "2,1,-1,20,1,0,1,0,0,1e999"),
        mutated_csv(2, "2,1,-1,20,1,0,1,0,0,"),
        mutated_csv(2, "2,1,-1,20,1,0,1,0,0"),
        mutated_csv(2, "2,1,-1,20,1,0,1,0,0,0.9,extra"),
    ],
)
def test_forged_flux_csv_rejected(tmp_path, csv_text):
    mesh, flux = write_case(tmp_path, csv_text=csv_text)
    with pytest.raises(ValueError):
        audit.analyze(mesh, flux)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"density": True},
        {"density": "1.0"},
        {"density": 0},
        {"density": float("nan")},
        {"velocity": (1.0, 0.0)},
        {"velocity": (1.0, 0.0, 0.0, 0.0)},
        {"velocity": "abc"},
        {"velocity": (True, 0.0, 0.0)},
        {"velocity": (float("inf"), 0.0, 0.0)},
        {"patch": 42},
        {"patch": "far field"},
        {"patch": "farfield;airfoil"},
        {"patch": ""},
    ],
)
def test_forged_parameters_rejected(tmp_path, kwargs):
    mesh, flux = write_case(tmp_path)
    with pytest.raises((ValueError, TypeError)):
        audit.analyze(mesh, flux, **kwargs)


def test_extreme_geometry_stays_finite_or_rejects(tmp_path):
    # Subnormal area: sqrt(sx*sx) underflows to zero in the original.
    mesh, flux = write_case(
        tmp_path, csv_text=mutated_csv(2, "2,1,-1,20,1,0,5e-324,0,0,5e-324")
    )
    result, _ = audit.analyze(mesh, flux)
    assert result["compatible_to_absolute_1e-10"] is False  # face 3 mismatches
    # Huge area: sqrt(sx*sx) overflows to inf in the original.
    mesh, flux = write_case(
        tmp_path, csv_text=mutated_csv(2, "2,1,-1,20,1,0,1e308,0,0,1e308")
    )
    result, rows = audit.analyze(mesh, flux)
    assert next(r for r in rows if r["face"] == 2)["area"] == pytest.approx(1e308)
    assert result["mismatch_linf"] == pytest.approx(0.1)
    # Aggregates that overflow float64 must reject, not report inf/nan.
    rows_text = list(ROWS)
    rows_text[2] = "2,1,-1,20,1,0,1.5e308,0,0,0"
    rows_text[3] = "3,1,-1,20,-1,0,1.5e308,0,0,0"
    mesh, flux = write_case(
        tmp_path, csv_text=HEADER + "\n" + "\n".join(rows_text) + "\n"
    )
    with pytest.raises(ValueError):
        audit.analyze(mesh, flux)
    # Prescribed flux overflow likewise.
    mesh, flux = write_case(tmp_path)
    with pytest.raises(ValueError):
        audit.analyze(mesh, flux, density=1e308, velocity=(1e308, 0.0, 0.0))


def test_symlink_inputs_rejected(tmp_path):
    mesh, flux = write_case(tmp_path)
    mesh_link = tmp_path / "mesh-link.h5"
    mesh_link.symlink_to(mesh)
    flux_link = tmp_path / "flux-link.csv"
    flux_link.symlink_to(flux)
    with pytest.raises(ValueError):
        audit.analyze(mesh_link, flux)
    with pytest.raises(ValueError):
        audit.analyze(mesh, flux_link)
    with pytest.raises(ValueError):
        audit.analyze(tmp_path / "missing.h5", flux)


def test_size_caps_enforced(tmp_path, monkeypatch):
    mesh, flux = write_case(tmp_path)
    monkeypatch.setattr(audit, "_MAX_MESH_BYTES", 16)
    with pytest.raises(ValueError):
        audit.analyze(mesh, flux)
    monkeypatch.setattr(audit, "_MAX_MESH_BYTES", 2 * 1024**3)
    monkeypatch.setattr(audit, "_MAX_CSV_BYTES_PER_FACE", 4)
    with pytest.raises(ValueError):
        audit.analyze(mesh, flux)


def run_cli(args, timeout=20):
    return subprocess.run(
        [sys.executable, str(SCRIPTS / "audit_naca_farfield_flux.py"), *args],
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


def test_cli_nominal_and_outputs(tmp_path):
    mesh, flux = write_case(tmp_path)
    output = tmp_path / "report.json"
    worst = tmp_path / "worst.csv"
    proc = run_cli(
        [
            "--mesh",
            str(mesh),
            "--flux",
            str(flux),
            "--output",
            str(output),
            "--worst-output",
            str(worst),
        ]
    )
    assert proc.returncode == 0, proc.stderr
    assert json.loads(output.read_text())["selected_face_count"] == 2
    assert worst.read_text().splitlines()[0].startswith("face,owner,cx")
    assert "\r" not in worst.read_text()


@pytest.mark.parametrize(
    "extra",
    [
        ["--mes", "x"],
        ["--density", "1", "--density", "2"],
        ["--density", "nan"],
        ["--density", "1_0"],
        ["--density", "abc"],
        ["--ux", "inf"],
        ["--patch", "unknown"],
        ["--unknown-option"],
    ],
)
def test_cli_lax_arguments_rejected_cleanly(tmp_path, extra):
    mesh, flux = write_case(tmp_path)
    args = ["--mesh", str(mesh), "--flux", str(flux), *extra]
    if extra[0] == "--mes":
        args = ["--flux", str(flux), "--mes", str(mesh)]
    proc = run_cli(args)
    assert proc.returncode == 2
    assert "Traceback" not in proc.stderr


def test_cli_missing_input_clean_error(tmp_path):
    proc = run_cli(
        ["--mesh", str(tmp_path / "no.h5"), "--flux", str(tmp_path / "no.csv")]
    )
    assert proc.returncode == 2
    assert "Traceback" not in proc.stderr


def test_cli_outputs_never_overwrite_inputs_or_each_other(tmp_path):
    mesh, flux = write_case(tmp_path)
    before_mesh, before_flux = mesh.read_bytes(), flux.read_bytes()
    for output_args in (
        ["--output", str(mesh)],
        ["--output", str(flux)],
        ["--worst-output", str(mesh)],
        ["--worst-output", str(flux)],
        ["--output", str(tmp_path / "same"), "--worst-output", str(tmp_path / "same")],
    ):
        proc = run_cli(["--mesh", str(mesh), "--flux", str(flux), *output_args])
        assert proc.returncode == 2, output_args
        assert "Traceback" not in proc.stderr
    assert mesh.read_bytes() == before_mesh
    assert flux.read_bytes() == before_flux
    # Symlink output must not follow to its target.
    target = tmp_path / "target.json"
    target.write_text("keep")
    link = tmp_path / "link.json"
    link.symlink_to(target)
    proc = run_cli(["--mesh", str(mesh), "--flux", str(flux), "--output", str(link)])
    assert proc.returncode == 2
    assert target.read_text() == "keep"


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO support")
@pytest.mark.parametrize("which", ["mesh", "flux", "output"])
def test_fifo_probes_do_not_hang(tmp_path, which):
    mesh, flux = write_case(tmp_path)
    fifo = tmp_path / "fifo"
    os.mkfifo(fifo)
    if which == "mesh":
        args = ["--mesh", str(fifo), "--flux", str(flux)]
    elif which == "flux":
        args = ["--mesh", str(mesh), "--flux", str(fifo)]
    else:
        args = ["--mesh", str(mesh), "--flux", str(flux), "--output", str(fifo)]
    proc = run_cli(args, timeout=10)
    assert proc.returncode == 2
    assert "Traceback" not in proc.stderr
