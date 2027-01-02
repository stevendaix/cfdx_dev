"""Fail-closed validation for the independent TH-03 OpenFOAM mesh audit.

The audit is a geometry gate over solver evidence: coerced types, incoherent
CSR incidence, lying patch metadata, or an output path that truncates an
existing file must never silently produce a PASS.
"""

from __future__ import annotations

import copy
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from scripts import audit_th03_openfoam_mesh as a
from scripts import generate_th03_openfoam_blockmesh as b


class _EvilInt(int):
    pass


class _EvilDict(dict):
    pass


class _EvilArray(np.ndarray):
    pass


@pytest.fixture(scope="module")
def smoke_mesh() -> dict:
    return b.make_structured_mesh("smoke")


def _wrapped_neighbour(mesh: dict) -> np.ndarray:
    wrapped = mesh["neighbour"].astype(np.uint64)
    wrapped[mesh["neighbour"] < 0] = np.uint64(2**64 - 1)
    return wrapped


def _mesh(smoke_mesh: dict) -> dict:
    return copy.deepcopy(smoke_mesh)


@pytest.fixture(scope="module")
def smoke_case(tmp_path_factory: pytest.TempPathFactory, smoke_mesh: dict) -> Path:
    path = tmp_path_factory.mktemp("th03-audit") / "case.h5"
    b.write_case(path, copy.deepcopy(smoke_mesh), mesh_source="validation fixture")
    return path


def _variant(smoke_case: Path, tmp_path: Path, mutate) -> Path:
    path = tmp_path / "variant.h5"
    shutil.copy(smoke_case, path)
    with h5py.File(path, "r+") as handle:
        mutate(handle)
    return path


def _replace_dataset(handle: h5py.File, name: str, data) -> None:
    del handle[name]
    handle.create_dataset(name, data=data)


# --------------------------------------------------------------------- audit


def test_audit_accepts_real_producer_mesh(smoke_mesh: dict) -> None:
    result = a.audit(_mesh(smoke_mesh))
    assert result["status"] == "PASS_GEOMETRY_ONLY"
    json.dumps(result, allow_nan=False)


@pytest.mark.parametrize(
    "key,value",
    [
        ("n_cells", 712.9),
        ("n_cells", "712"),
        ("n_cells", True),
        ("n_cells", _EvilInt(712)),
        ("n_faces", np.float64(2907)),
        ("n_points", 1544.0),
        ("n_points", 999),
        ("n_points", "1544"),
    ],
)
def test_audit_rejects_coerced_counts(smoke_mesh: dict, key: str, value) -> None:
    mesh = _mesh(smoke_mesh)
    mesh[key] = value
    with pytest.raises(ValueError):
        a.audit(mesh)


@pytest.mark.parametrize(
    "key,make",
    [
        ("owner", lambda m: m["owner"].astype(float) + 0.9),
        ("owner", lambda m: np.array([str(x) for x in m["owner"]])),
        ("owner", lambda m: m["owner"].tolist()),
        ("owner", lambda m: np.zeros(m["n_faces"], dtype=bool)),
        ("owner", lambda m: m["owner"].view(_EvilArray)),
        ("neighbour", lambda m: m["neighbour"].astype(float)),
        ("neighbour", lambda m: _wrapped_neighbour(m)),
        ("face_vertices", lambda m: m["face_vertices"].astype(float)),
        ("cell_faces", lambda m: m["cell_faces"].tolist()),
        ("points", lambda m: m["points"].tolist()),
        ("points", lambda m: m["points"].astype(np.float32)),
        ("points", lambda m: m["points"].astype(complex)),
        ("points", lambda m: m["points"] * 1e308),
        ("points", lambda m: m["points"] + 2e6),
    ],
)
def test_audit_rejects_coerced_arrays(smoke_mesh: dict, key: str, make) -> None:
    mesh = _mesh(smoke_mesh)
    mesh[key] = make(mesh)
    with pytest.raises(ValueError):
        a.audit(mesh)


@pytest.mark.parametrize("bad", [None, [], "mesh", 42, _EvilDict()])
def test_audit_rejects_non_dict_mesh(bad) -> None:
    with pytest.raises(ValueError):
        a.audit(bad)


@pytest.mark.parametrize(
    "key",
    [
        "points",
        "face_vertices",
        "face_offsets",
        "owner",
        "neighbour",
        "cell_faces",
        "cell_offsets",
        "n_cells",
        "n_faces",
        "boundary_patch_assignment",
    ],
)
def test_audit_rejects_missing_key(smoke_mesh: dict, key: str) -> None:
    mesh = _mesh(smoke_mesh)
    del mesh[key]
    with pytest.raises(ValueError):
        a.audit(mesh)


def test_audit_rejects_cell_faces_duplicate(smoke_mesh: dict) -> None:
    mesh = _mesh(smoke_mesh)
    mesh["cell_faces"][0] = mesh["cell_faces"][1]
    with pytest.raises(ValueError, match="cell_faces"):
        a.audit(mesh)


def test_audit_rejects_boundary_face_in_wrong_cell(smoke_mesh: dict) -> None:
    mesh = _mesh(smoke_mesh)
    cell_zero = set(mesh["cell_faces"][: mesh["cell_offsets"][1]].tolist())
    boundary = next(
        int(f) for f in np.flatnonzero(mesh["neighbour"] < 0) if int(f) not in cell_zero
    )
    mesh["cell_faces"][0] = boundary
    with pytest.raises(ValueError, match="cell_faces"):
        a.audit(mesh)


def test_audit_rejects_swapped_internal_owners(smoke_mesh: dict) -> None:
    mesh = _mesh(smoke_mesh)
    internal = np.flatnonzero(mesh["neighbour"] >= 0)
    first = int(internal[0])
    second = next(int(f) for f in internal if mesh["owner"][f] != mesh["owner"][first])
    mesh["owner"][first], mesh["owner"][second] = (
        mesh["owner"][second],
        mesh["owner"][first],
    )
    with pytest.raises(ValueError, match="cell_faces"):
        a.audit(mesh)


def test_audit_rejects_no_internal_faces(smoke_mesh: dict) -> None:
    mesh = _mesh(smoke_mesh)
    mesh["neighbour"] = np.full(mesh["n_faces"], -1, dtype=np.int64)
    with pytest.raises(ValueError, match="internal"):
        a.audit(mesh)


def test_audit_duplicate_patch_name_fails(smoke_mesh: dict) -> None:
    mesh = _mesh(smoke_mesh)
    mesh["boundary_patch_assignment"].append(dict(mesh["boundary_patch_assignment"][0]))
    result = a.audit(mesh)
    assert result["status"] == "FAIL_GEOMETRY"
    assert any("duplicate" in issue for issue in result["issues"])


def test_audit_wrong_patch_type_fails(smoke_mesh: dict) -> None:
    mesh = _mesh(smoke_mesh)
    for patch in mesh["boundary_patch_assignment"]:
        if patch["name"] == "front":
            patch["type"] = "wall"
    result = a.audit(mesh)
    assert result["status"] == "FAIL_GEOMETRY"
    assert any("type" in issue for issue in result["issues"])


def test_audit_empty_patch_fails(smoke_mesh: dict) -> None:
    mesh = _mesh(smoke_mesh)
    for patch in mesh["boundary_patch_assignment"]:
        if patch["name"] == "inlet":
            moved = patch["face_ids"]
            patch["face_ids"] = []
        if patch["name"] == "outlet":
            patch["face_ids"] = patch["face_ids"] + moved
    result = a.audit(mesh)
    assert result["status"] == "FAIL_GEOMETRY"
    assert any("empty" in issue for issue in result["issues"])


@pytest.mark.parametrize(
    "mutate",
    [
        lambda m: m["boundary_patch_assignment"][0].update(
            face_ids=[float(x) for x in m["boundary_patch_assignment"][0]["face_ids"]]
        ),
        lambda m: m["boundary_patch_assignment"][0].pop("type"),
        lambda m: m["boundary_patch_assignment"][0].update(extra=1),
        lambda m: m.update(
            boundary_patch_assignment=tuple(m["boundary_patch_assignment"])
        ),
    ],
)
def test_audit_rejects_malformed_patch_assignment(smoke_mesh: dict, mutate) -> None:
    mesh = _mesh(smoke_mesh)
    mutate(mesh)
    with pytest.raises(ValueError):
        a.audit(mesh)


def test_audit_tiny_mesh_stats_stay_strict_json(smoke_mesh: dict) -> None:
    mesh = _mesh(smoke_mesh)
    mesh["points"] = mesh["points"] * 1e-200
    result = a.audit(mesh)
    assert result["status"] == "FAIL_GEOMETRY"
    json.dumps(result, allow_nan=False)


# ------------------------------------------------------------------ read_hdf5


def test_read_hdf5_roundtrip_types_and_counts(smoke_case: Path) -> None:
    mesh = a.read_hdf5(smoke_case)
    assert mesh["n_cells"] == 712
    assert mesh["n_faces"] == 2907
    assert mesh["n_points"] == len(mesh["points"])
    types = {p["name"]: p["type"] for p in mesh["boundary_patch_assignment"]}
    assert types == {
        "inlet": "inlet",
        "outlet": "outlet",
        "lowerWallStartup": "symmetryPlane",
        "upperWallStartup": "symmetryPlane",
        "upperWall": "wall",
        "lowerWall": "wall",
        "front": "empty",
        "back": "empty",
    }
    assert a.audit(mesh)["status"] == "PASS_GEOMETRY_ONLY"
    assert a.audit(a.read_hdf5(str(smoke_case)))["status"] == "PASS_GEOMETRY_ONLY"


def test_read_hdf5_accepts_integer_count_attr(smoke_case: Path, tmp_path: Path) -> None:
    path = _variant(
        smoke_case, tmp_path, lambda h: h.attrs.__setitem__("n_cells", np.int64(712))
    )
    assert a.read_hdf5(path)["n_cells"] == 712


def test_read_hdf5_accepts_ascii_fixed_length_attrs(
    smoke_case: Path, tmp_path: Path
) -> None:
    def mutate(handle: h5py.File) -> None:
        metadata = handle.attrs["boundary_patches"]
        del handle.attrs["boundary_patches"]
        handle.attrs.create(
            "boundary_patches",
            metadata,
            dtype=h5py.string_dtype(encoding="ascii", length=len(metadata) + 1),
        )

    path = _variant(smoke_case, tmp_path, mutate)
    assert a.audit(a.read_hdf5(path))["status"] == "PASS_GEOMETRY_ONLY"


@pytest.mark.parametrize(
    "attr,value",
    [
        ("n_cells", "712.0"),
        ("n_cells", " 712 "),
        ("n_cells", "+712"),
        ("n_cells", "00712"),
        ("n_cells", "99999999999999999999"),
        ("n_cells", True),
        ("n_cells", 712.0),
        ("n_faces", "-2907"),
    ],
)
def test_read_hdf5_rejects_coerced_count_attrs(
    smoke_case: Path, tmp_path: Path, attr: str, value
) -> None:
    path = _variant(smoke_case, tmp_path, lambda h: h.attrs.__setitem__(attr, value))
    with pytest.raises(ValueError):
        a.read_hdf5(path)


@pytest.mark.parametrize(
    "transform",
    [
        lambda s: s.replace(":712:", ":999:", 1),  # lying count
        lambda s: s.replace("front:0:", "front:5:", 1),  # lying start
        lambda s: s.replace("front:0:712:6", "front:0:712:8"),  # unknown code
        lambda s: s.replace("front:0:712:6", "front:x:y:z"),
        lambda s: s.replace("front:0:712:6", "front:0:712"),
        lambda s: s.replace("front:0:712:6", "front:0:712:6:extra"),
        lambda s: s + ";front:0:712:6",  # duplicate patch
        lambda s: s + ";",
        lambda s: "",
        lambda s: s.replace("front", " front", 1),
    ],
)
def test_read_hdf5_rejects_lying_patch_metadata(
    smoke_case: Path, tmp_path: Path, transform
) -> None:
    path = _variant(
        smoke_case,
        tmp_path,
        lambda h: h.attrs.__setitem__(
            "boundary_patches", transform(h.attrs["boundary_patches"])
        ),
    )
    with pytest.raises(ValueError):
        a.read_hdf5(path)


def test_read_hdf5_wrong_patch_type_code_fails_audit(
    smoke_case: Path, tmp_path: Path
) -> None:
    path = _variant(
        smoke_case,
        tmp_path,
        lambda h: h.attrs.__setitem__(
            "boundary_patches",
            h.attrs["boundary_patches"].replace("front:0:712:6", "front:0:712:0"),
        ),
    )
    result = a.audit(a.read_hdf5(path))
    assert result["status"] == "FAIL_GEOMETRY"


@pytest.mark.parametrize(
    "name,make",
    [
        ("patch_face_offsets", lambda h: h["patch_face_offsets"][:8]),
        (
            "patch_face_offsets",
            lambda h: np.append(
                h["patch_face_offsets"][:], h["patch_face_offsets"][-1]
            ),
        ),
        (
            "patch_face_offsets",
            lambda h: np.array(
                [0, 712, 700, 1426, 1442, 1444, 1485, 1514, 1542], dtype=np.uint64
            ),
        ),
        ("patch_face_offsets", lambda h: h["patch_face_offsets"][:] + 1),
        ("patch_face_ids", lambda h: h["patch_face_ids"][:].astype(float) + 0.9),
        ("points", lambda h: h["points"][:].astype(np.float32)),
        ("points", lambda h: h["points"][:, :2]),
        ("owner", lambda h: h["owner"][:].reshape(-1, 1)),
        ("owner", lambda h: h["owner"][:].astype(float)),
    ],
)
def test_read_hdf5_rejects_incoherent_datasets(
    smoke_case: Path, tmp_path: Path, name: str, make
) -> None:
    def mutate(handle: h5py.File) -> None:
        _replace_dataset(handle, name, make(handle))

    path = _variant(smoke_case, tmp_path, mutate)
    with pytest.raises(ValueError):
        a.read_hdf5(path)


@pytest.mark.parametrize(
    "mutate",
    [
        lambda h: h.__delitem__("points"),
        lambda h: h.__delitem__("patch_face_ids"),
        lambda h: h.attrs.__delitem__("n_cells"),
        lambda h: h.attrs.__delitem__("boundary_patches"),
        lambda h: (h.__delitem__("points"), h.create_group("points")),
    ],
)
def test_read_hdf5_rejects_missing_objects(
    smoke_case: Path, tmp_path: Path, mutate
) -> None:
    path = _variant(smoke_case, tmp_path, mutate)
    with pytest.raises(ValueError):
        a.read_hdf5(path)


def test_read_hdf5_allows_extra_dataset(smoke_case: Path, tmp_path: Path) -> None:
    path = _variant(smoke_case, tmp_path, lambda h: h.create_dataset("extra", data=[1]))
    assert a.audit(a.read_hdf5(path))["status"] == "PASS_GEOMETRY_ONLY"


@pytest.mark.parametrize("bad", [123, None, "", "a\nb.h5", "x" * 5000])
def test_read_hdf5_rejects_bad_path(bad) -> None:
    with pytest.raises(ValueError):
        a.read_hdf5(bad)


def test_read_hdf5_rejects_missing_dir_and_text(tmp_path: Path) -> None:
    with pytest.raises(ValueError):
        a.read_hdf5(tmp_path / "absent.h5")
    with pytest.raises(ValueError):
        a.read_hdf5(tmp_path)
    text = tmp_path / "bad.h5"
    text.write_text("not hdf5", encoding="utf-8")
    with pytest.raises(ValueError):
        a.read_hdf5(text)


def test_read_hdf5_follows_input_symlink(smoke_case: Path, tmp_path: Path) -> None:
    link = tmp_path / "link.h5"
    link.symlink_to(smoke_case)
    assert a.audit(a.read_hdf5(link))["status"] == "PASS_GEOMETRY_ONLY"


# ------------------------------------------------------------------------ CLI


def _run_cli(*args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(ROOT / "scripts/audit_th03_openfoam_mesh.py"), *args],
        cwd=ROOT,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )


def test_cli_pass_writes_new_output(smoke_case: Path, tmp_path: Path) -> None:
    output = tmp_path / "nested" / "audit.json"
    result = _run_cli(str(smoke_case), "--output", str(output))
    assert result.returncode == 0, result.stderr
    payload = json.loads(
        result.stdout,
        parse_constant=lambda name: (_ for _ in ()).throw(ValueError(name)),
    )
    assert payload["status"] == "PASS_GEOMETRY_ONLY"
    assert json.loads(output.read_text(encoding="utf-8")) == payload


def test_cli_refuses_existing_output(smoke_case: Path, tmp_path: Path) -> None:
    output = tmp_path / "audit.json"
    output.write_text("evidence", encoding="utf-8")
    result = _run_cli(str(smoke_case), "--output", str(output))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert output.read_text(encoding="utf-8") == "evidence"


def test_cli_refuses_output_symlink(smoke_case: Path, tmp_path: Path) -> None:
    victim = tmp_path / "victim.txt"
    victim.write_text("evidence", encoding="utf-8")
    link = tmp_path / "link.json"
    link.symlink_to(victim)
    result = _run_cli(str(smoke_case), "--output", str(link))
    assert result.returncode == 2
    assert victim.read_text(encoding="utf-8") == "evidence"


def test_cli_refuses_output_equal_to_case(smoke_case: Path, tmp_path: Path) -> None:
    case = tmp_path / "case.h5"
    shutil.copy(smoke_case, case)
    before = case.read_bytes()
    result = _run_cli(str(case), "--output", str(case))
    assert result.returncode == 2
    assert case.read_bytes() == before


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO support")
def test_cli_fifo_output_and_input_do_not_hang(
    smoke_case: Path, tmp_path: Path
) -> None:
    fifo = tmp_path / "fifo.json"
    os.mkfifo(fifo)
    result = _run_cli(str(smoke_case), "--output", str(fifo))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    result = _run_cli(str(fifo))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr


@pytest.mark.parametrize("case_name", ["absent.h5", "bad.h5"])
def test_cli_invalid_case_exits_cleanly(tmp_path: Path, case_name: str) -> None:
    case = tmp_path / case_name
    if case_name == "bad.h5":
        case.write_text("not hdf5", encoding="utf-8")
    output = tmp_path / "audit.json"
    result = _run_cli(str(case), "--output", str(output))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert not output.exists()


def test_cli_geometry_failure_writes_report_and_exits_2(
    smoke_case: Path, tmp_path: Path
) -> None:
    def invert(handle: h5py.File) -> None:
        neighbour = handle["neighbour"][:]
        face = int(np.flatnonzero(neighbour >= 0)[10])
        offsets = handle["face_offsets"][:]
        vertices = handle["face_vertices"][:]
        begin, end = int(offsets[face]), int(offsets[face + 1])
        vertices[begin:end] = vertices[begin:end][::-1]
        _replace_dataset(handle, "face_vertices", vertices)

    case = _variant(smoke_case, tmp_path, invert)
    output = tmp_path / "audit.json"
    result = _run_cli(str(case), "--output", str(output))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert json.loads(output.read_text(encoding="utf-8"))["status"] == "FAIL_GEOMETRY"
