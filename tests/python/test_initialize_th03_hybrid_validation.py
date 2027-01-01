"""Fail-closed validation for the TH-03 hybrid initialisation.

The source case and the hybrid report are solver evidence: nothing is
coerced, the destination and its ``.hybrid.json`` sidecar are created
exclusively (never truncating an existing file, a symlink/hardlink target
or the source case), malformed CSR/patch topology is rejected instead of
being silently wrapped/truncated, and a non-finite flux can never pass
the projection gate into a written case or a non-strict JSON report.
"""

import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

from scripts import solve_th03_precursor_1d
from scripts.generate_th03_openfoam_blockmesh import make_structured_mesh, write_case
from scripts.initialize_th03_hybrid import (
    _geometry,
    _profile,
    divergence,
    initialise_case,
    project_mass_flux,
)

REPO = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="module")
def raw_case(tmp_path_factory):
    root = tmp_path_factory.mktemp("hybrid-validation")
    raw = root / "smoke_raw.cfdx.h5"
    write_case(
        raw,
        make_structured_mesh("smoke"),
        mesh_source="hybrid-validation-test",
        max_iterations=2,
    )
    return raw


def _sidecar(destination: Path) -> Path:
    return destination.with_suffix(".hybrid.json")


def _mutated(raw_case, tmp_path, name, mutate):
    source = tmp_path / f"{name}.h5"
    shutil.copy2(raw_case, source)
    with h5py.File(source, "r+") as handle:
        mutate(handle)
    return source


def _replace(handle, key, data):
    del handle[key]
    handle.create_dataset(key, data=data)


def test_nominal_report_is_strict_json_and_source_untouched(raw_case, tmp_path):
    before = hashlib.sha256(raw_case.read_bytes()).hexdigest()
    destination = tmp_path / "hybrid.cfdx.h5"
    report = initialise_case(raw_case, destination)
    payload = _sidecar(destination).read_text(encoding="utf-8")
    assert json.loads(payload) == report
    assert "NaN" not in payload and "Infinity" not in payload
    assert report["output_case"] == str(destination)
    assert report["source_sha256"] == before
    assert hashlib.sha256(raw_case.read_bytes()).hexdigest() == before
    with h5py.File(raw_case) as handle:
        assert "fields" not in handle


def test_existing_sidecar_is_never_overwritten(raw_case, tmp_path):
    destination = tmp_path / "hybrid.cfdx.h5"
    _sidecar(destination).write_text("EVIDENCE\n", encoding="utf-8")
    with pytest.raises(ValueError, match="already exists"):
        initialise_case(raw_case, destination)
    assert _sidecar(destination).read_text(encoding="utf-8") == "EVIDENCE\n"
    assert not destination.exists()


def test_sidecar_symlink_and_hardlink_targets_are_never_overwritten(raw_case, tmp_path):
    victim = tmp_path / "victim.txt"
    victim.write_text("VICTIM\n", encoding="utf-8")
    linked = tmp_path / "linked.cfdx.h5"
    os.symlink(victim, _sidecar(linked))
    with pytest.raises(ValueError):
        initialise_case(raw_case, linked)
    assert victim.read_text(encoding="utf-8") == "VICTIM\n"
    assert not linked.exists()

    hard = tmp_path / "hard.cfdx.h5"
    os.link(victim, _sidecar(hard))
    with pytest.raises(ValueError):
        initialise_case(raw_case, hard)
    assert victim.read_text(encoding="utf-8") == "VICTIM\n"
    assert not hard.exists()


def test_sidecar_directory_leaves_no_orphan_destination(raw_case, tmp_path):
    destination = tmp_path / "hybrid.cfdx.h5"
    _sidecar(destination).mkdir()
    with pytest.raises(ValueError):
        initialise_case(raw_case, destination)
    assert not destination.exists()


def test_destination_dangling_symlink_target_is_not_created(raw_case, tmp_path):
    target = tmp_path / "elsewhere.h5"
    destination = tmp_path / "link.h5"
    os.symlink(target, destination)
    with pytest.raises(ValueError, match="new, absent"):
        initialise_case(raw_case, destination)
    assert not target.exists()
    assert destination.is_symlink()


def test_destination_fifo_and_source_alias_are_rejected(raw_case, tmp_path):
    fifo = tmp_path / "dest.h5"
    os.mkfifo(fifo)
    with pytest.raises(ValueError, match="new, absent"):
        initialise_case(raw_case, fifo)
    with pytest.raises(ValueError, match="new, absent"):
        initialise_case(raw_case, raw_case)
    alias = tmp_path / "alias.h5"
    os.link(raw_case, alias)
    with pytest.raises(ValueError, match="new, absent"):
        initialise_case(raw_case, alias)


@pytest.mark.parametrize(
    "delta_h", [True, "1.5", None, float("nan"), float("inf"), 0, -1, 9.5, 1e308]
)
def test_delta_h_must_be_exact_bounded_finite(raw_case, tmp_path, delta_h):
    destination = tmp_path / "bad.h5"
    with pytest.raises(ValueError, match="invalid BL"):
        initialise_case(raw_case, destination, delta_h=delta_h)
    assert not destination.exists()
    assert not _sidecar(destination).exists()


def test_delta_h_int_is_accepted(raw_case, tmp_path):
    report = initialise_case(raw_case, tmp_path / "int.h5", delta_h=2)
    assert report["sst_style"] == "wall_aware"


class _Style(str):
    pass


@pytest.mark.parametrize("style", [_Style("uniform"), b"uniform", ["uniform"], "x"])
def test_sst_style_must_be_exact_known_string(raw_case, tmp_path, style):
    destination = tmp_path / "bad.h5"
    with pytest.raises(ValueError, match="unsupported SST"):
        initialise_case(raw_case, destination, sst_style=style)
    assert not destination.exists()


@pytest.mark.parametrize("bad", [None, 42, b"case.h5", ["case.h5"]])
def test_paths_must_be_exact_path_or_text(raw_case, tmp_path, bad):
    with pytest.raises(ValueError):
        initialise_case(bad, tmp_path / "out.h5")
    with pytest.raises(ValueError):
        initialise_case(raw_case, bad)
    assert not (tmp_path / "out.h5").exists()


def test_string_paths_are_accepted(raw_case, tmp_path):
    destination = tmp_path / "text.h5"
    report = initialise_case(str(raw_case), str(destination))
    assert destination.exists()
    assert report["output_case"] == str(destination)


@pytest.mark.parametrize("kind", ["missing", "directory", "not-hdf5"])
def test_unreadable_source_is_clean_value_error(raw_case, tmp_path, kind):
    if kind == "missing":
        source = tmp_path / "absent.h5"
    elif kind == "directory":
        source = tmp_path
    else:
        source = tmp_path / "junk.h5"
        source.write_bytes(b"not an HDF5 case")
    destination = tmp_path / "out.h5"
    with pytest.raises(ValueError):
        initialise_case(source, destination)
    assert not destination.exists()


def test_source_fifo_does_not_block(raw_case, tmp_path):
    fifo = tmp_path / "source.h5"
    os.mkfifo(fifo)
    result = subprocess.run(
        [
            sys.executable,
            "-m",
            "scripts.initialize_th03_hybrid",
            "--case",
            str(fifo),
            "--output",
            str(tmp_path / "out.h5"),
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert not (tmp_path / "out.h5").exists()


def _owner_float(handle):
    _replace(handle, "owner", handle["owner"][:].astype(float) + 0.9)


def _owner_out_of_range(handle):
    owner = handle["owner"][:].copy()
    owner[0] = 999999
    _replace(handle, "owner", owner)


def _face_vertex_negative(handle):
    vertices = handle["face_vertices"][:].astype(np.int64)
    vertices[0] = -1
    _replace(handle, "face_vertices", vertices)


def _face_vertex_duplicated(handle):
    vertices = handle["face_vertices"][:].copy()
    vertices[1] = vertices[0]
    _replace(handle, "face_vertices", vertices)


def _neighbour_minus_two(handle):
    neighbour = handle["neighbour"][:].copy()
    neighbour[neighbour == -1] = -2
    _replace(handle, "neighbour", neighbour)


def _points_text(handle):
    _replace(
        handle,
        "points",
        np.array(
            [[str(value).encode() for value in row] for row in handle["points"][:]],
            dtype="S32",
        ),
    )


def _points_complex(handle):
    _replace(handle, "points", handle["points"][:].astype(complex) + 100j)


def _points_float32(handle):
    _replace(handle, "points", handle["points"][:].astype(np.float32))


def _points_non_finite(handle):
    points = handle["points"][:].copy()
    points[0, 0] = np.inf
    _replace(handle, "points", points)


def _points_huge(handle):
    points = handle["points"][:].copy()
    points[:, 2] *= 1e9
    _replace(handle, "points", points)


def _cell_faces_swapped(handle):
    faces = handle["cell_faces"][:].copy()
    faces[0], faces[-1] = faces[-1], faces[0]
    _replace(handle, "cell_faces", faces)


def _face_offsets_out_of_range(handle):
    offsets = handle["face_offsets"][:].copy()
    offsets[-1] += 1000
    _replace(handle, "face_offsets", offsets)


def _cell_offsets_non_monotone(handle):
    offsets = handle["cell_offsets"][:].copy()
    offsets[10] = offsets[9] - 1
    _replace(handle, "cell_offsets", offsets)


def _patch_face_duplicated(handle):
    ids = handle["patch_face_ids"][:].copy()
    offsets = handle["patch_face_offsets"][:]
    ids[offsets[3] + 1] = ids[offsets[3]]
    _replace(handle, "patch_face_ids", ids)


def _patch_face_out_of_range(handle):
    ids = handle["patch_face_ids"][:].copy()
    ids[0] = 999999
    _replace(handle, "patch_face_ids", ids)


def _patch_start_lie(handle):
    handle.attrs["boundary_patches"] = handle.attrs["boundary_patches"].replace(
        "inlet:4:16:1", "inlet:9999:16:1"
    )


def _patch_type_lie(handle):
    handle.attrs["boundary_patches"] = handle.attrs["boundary_patches"].replace(
        "inlet:4:16:1", "inlet:4:16:0"
    )


def _patch_renamed(handle):
    handle.attrs["boundary_patches"] = handle.attrs["boundary_patches"].replace(
        "lowerWall:", "lowerWallX:"
    )


def _n_cells_float(handle):
    handle.attrs["n_cells"] = 712.9


def _n_cells_padded(handle):
    handle.attrs["n_cells"] = " 712 "


def _n_faces_lie(handle):
    handle.attrs["n_faces"] = "1"


def _points_external_link(handle):
    target = handle.filename
    del handle["points"]
    handle["points"] = h5py.ExternalLink(target, "points")


@pytest.mark.parametrize(
    "mutate",
    [
        _owner_float,
        _owner_out_of_range,
        _face_vertex_negative,
        _face_vertex_duplicated,
        _neighbour_minus_two,
        _points_text,
        _points_complex,
        _points_float32,
        _points_non_finite,
        _points_huge,
        _cell_faces_swapped,
        _face_offsets_out_of_range,
        _cell_offsets_non_monotone,
        _patch_face_duplicated,
        _patch_face_out_of_range,
        _patch_start_lie,
        _patch_type_lie,
        _patch_renamed,
        _n_cells_float,
        _n_cells_padded,
        _n_faces_lie,
        _points_external_link,
    ],
)
def test_malformed_geometry_is_rejected_without_output(raw_case, tmp_path, mutate):
    source = _mutated(raw_case, tmp_path, mutate.__name__, mutate)
    destination = tmp_path / "out.h5"
    with pytest.raises(ValueError):
        initialise_case(source, destination)
    assert not destination.exists()
    assert not _sidecar(destination).exists()


def test_source_with_fields_is_rejected(raw_case, tmp_path):
    destination = tmp_path / "hybrid.h5"
    initialise_case(raw_case, destination)
    with pytest.raises(ValueError, match="already has fields"):
        initialise_case(destination, tmp_path / "again.h5")
    assert not (tmp_path / "again.h5").exists()


@pytest.fixture(scope="module")
def geometry(raw_case):
    with h5py.File(raw_case) as handle:
        return _geometry(handle)


@pytest.mark.parametrize("value", [np.nan, np.inf, -np.inf])
def test_projection_gate_fails_closed_on_non_finite_flux(geometry, value):
    raw = np.full(len(geometry["owner"]), value)
    raw[geometry["patches"]["inlet"]] = -1.0
    with pytest.raises((ValueError, ArithmeticError)):
        project_mass_flux(geometry, raw, len(geometry["centres"]))


@pytest.mark.parametrize("patch", ["inlet", "outlet"])
def test_projection_requires_non_empty_inlet_and_outlet(geometry, patch):
    broken = dict(geometry)
    broken["patches"] = dict(geometry["patches"])
    broken["patches"][patch] = np.array([], dtype=np.int64)
    with pytest.raises((ValueError, ArithmeticError)):
        project_mass_flux(
            broken,
            np.zeros(len(geometry["owner"])),
            len(geometry["centres"]),
        )


@pytest.mark.parametrize(
    "raw",
    [
        np.zeros(3),
        np.zeros(len([1]), dtype=bool),
        np.array(["1.0"] * 2907),
    ],
)
def test_projection_raw_flux_must_be_exact_finite_float64(geometry, raw):
    with pytest.raises((ValueError, ArithmeticError)):
        project_mass_flux(geometry, raw, len(geometry["centres"]))


def test_divergence_rejects_coercions_and_out_of_range():
    with pytest.raises(ValueError):
        divergence(np.array([True]), np.array([False]), np.array([1.0]), 2)
    with pytest.raises(ValueError):
        divergence(np.array([0]), np.array([-1]), np.array([np.nan]), 1)
    with pytest.raises(ValueError):
        divergence(np.array([5]), np.array([-1]), np.array([1.0]), 2)
    with pytest.raises(ValueError):
        divergence(np.array([0]), np.array([-1]), np.array([1.0]), True)
    assert divergence(np.array([0]), np.array([-1]), np.array([1.5]), 1).tolist() == [
        1.5
    ]


@pytest.mark.parametrize("delta_h", [True, float("nan"), float("inf"), "1.5"])
def test_profile_rejects_coerced_delta(delta_h):
    with pytest.raises(ValueError, match="invalid BL"):
        _profile(
            np.array([[0.0, 0.005]]),
            np.array([[0.0, 0.0]]),
            delta_h=delta_h,
        )


def test_profile_rejects_non_finite_or_empty_inputs():
    with pytest.raises(ValueError):
        _profile(np.array([[0.0, np.nan]]), np.array([[0.0, 0.0]]))
    with pytest.raises(ValueError):
        _profile(np.array([[0.0, 0.005]]), np.empty((0, 2)))


def _fake_precursor(diagnostics):
    y = np.linspace(0.0, 8 * 0.0127, 8)
    return {
        "y": y,
        "U": np.full(8, 40.0),
        "k": np.full(8, 1.0e-3),
        "omega": np.full(8, 7000.0),
        "diagnostics": diagnostics,
    }


@pytest.mark.parametrize(
    "diagnostics",
    [
        {"converged": "false"},
        {"converged": 1},
        {"converged": True, "residual": float("nan")},
        {"converged": True, "blob": "x" * (17 << 20)},
    ],
)
def test_precursor_evidence_must_be_exact_and_strict_json(
    raw_case, tmp_path, monkeypatch, diagnostics
):
    monkeypatch.setattr(
        solve_th03_precursor_1d,
        "solve_precursor",
        lambda controls: _fake_precursor(diagnostics),
    )
    destination = tmp_path / "precursor.h5"
    with pytest.raises((ValueError, ArithmeticError)):
        initialise_case(raw_case, destination, sst_style="precursor_1d")
    assert not destination.exists()
    assert not _sidecar(destination).exists()


def test_cli_rejects_nan_delta_and_rerun_without_traceback(raw_case, tmp_path):
    destination = tmp_path / "cli.h5"
    bad = subprocess.run(
        [
            sys.executable,
            "-m",
            "scripts.initialize_th03_hybrid",
            "--case",
            str(raw_case),
            "--output",
            str(destination),
            "--delta-h",
            "nan",
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert bad.returncode == 2
    assert "Traceback" not in bad.stderr
    assert not destination.exists()

    command = [
        sys.executable,
        "-m",
        "scripts.initialize_th03_hybrid",
        "--case",
        str(raw_case),
        "--output",
        str(destination),
    ]
    good = subprocess.run(
        command, cwd=REPO, capture_output=True, text=True, timeout=60, check=False
    )
    assert good.returncode == 0, good.stderr
    assert json.loads(good.stdout)["sst_style"] == "wall_aware"
    rerun = subprocess.run(
        command, cwd=REPO, capture_output=True, text=True, timeout=60, check=False
    )
    assert rerun.returncode == 2
    assert "Traceback" not in rerun.stderr
