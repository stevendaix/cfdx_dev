"""Fail-closed validation for the TH-03 OpenFOAM blockMesh case generator.

The generated HDF5 case is solver evidence: hostile types, incoherent CSR
topology, or an already-existing output must never be silently coerced,
written, or truncated.
"""

from __future__ import annotations

import copy
import json
import os
import subprocess
import sys
import warnings
from pathlib import Path

import h5py
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from scripts import generate_th03_openfoam_blockmesh as b


class _EvilStr(str):
    pass


class _EvilInt(int):
    pass


class _EvilDict(dict):
    pass


class _EvilArray(np.ndarray):
    pass


@pytest.fixture(scope="module")
def smoke_mesh() -> dict:
    return b.make_structured_mesh("smoke")


def _mesh(smoke_mesh: dict) -> dict:
    return copy.deepcopy(smoke_mesh)


# --------------------------------------------------------------------- graded


@pytest.mark.parametrize(
    ("n", "grading"),
    [
        (True, 1.0),
        (2.0, 1.0),
        ("3", 1.0),
        (_EvilInt(3), 1.0),
        (0, 1.0),
        (-1, 1.0),
        (100_001, 1.0),
        (3, True),
        (3, "2"),
        (3, [(1.0, 1.0, 1.0)]),
        (3, (1.0, 2.0)),
        (3, ((1.0, 1.0),)),
        (3, (("1", "1", "2"),)),
        (3, ((1.0, 1.0, float("nan")),)),
        (3, ((1.0, 1.0, float("inf")),)),
        (3, ((0.0, 1.0, 1.0),)),
        (2, ((1.0, 1.0, 1.0), (1.0, 1.0, 1.0), (1.0, 1.0, 1.0))),
        (3, ()),
        (3, None),
    ],
)
def test_graded_rejects_hostile_inputs(n, grading) -> None:
    with pytest.raises(ValueError) as excinfo:
        b.graded(n, grading)
    assert type(excinfo.value) is ValueError


def test_graded_extreme_ratio_is_stable_without_overflow() -> None:
    # The direct expm1 form overflowed to inf/inf here; the stable form
    # yields the (representable) monotone grading instead.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        edges = b.graded(10, 1e308)
    assert np.all(np.isfinite(edges))
    assert np.all(np.diff(edges) > 0)
    assert edges[-1] == 1.0


def test_graded_large_ratio_is_stable_and_monotone() -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        edges = b.graded(100, 1e100)
    assert len(edges) == 101
    assert edges[0] == 0.0
    assert edges[-1] == 1.0
    assert np.all(np.diff(edges) > 0)


@pytest.mark.parametrize("scale", [1e308, 5e-324])
def test_graded_segment_scales_are_normalised(scale: float) -> None:
    edges = b.graded(4, ((scale, scale, 1.0), (scale, scale, 1.0)))
    np.testing.assert_allclose(edges, [0.0, 0.25, 0.5, 0.75, 1.0])


@pytest.mark.parametrize(
    "resolution", [_EvilStr("smoke"), b"smoke", ["smoke"], None, ""]
)
def test_block_specs_rejects_hostile_resolution(resolution) -> None:
    with pytest.raises(ValueError) as excinfo:
        b.block_specs(resolution)
    assert type(excinfo.value) is ValueError


# --------------------------------------------------------------- make_case_setup


@pytest.mark.parametrize(
    "kwargs",
    [
        {"max_iterations": True},
        {"max_iterations": 2.0},
        {"max_iterations": 0},
        {"max_iterations": 100_001},
        {"max_iterations": 10**30},
        {"alpha_u": True},
        {"alpha_u": "0.5"},
        {"alpha_p": float("nan")},
        {"alpha_p": 0.0},
        {"pressure_restart": True},
        {"pressure_restart": 160.0},
        {"pressure_restart": 2049},
        {"pressure_scaling": _EvilStr("none")},
        {"pressure_scaling": "bad"},
        {"pressure_krylov": "evil\nx"},
        {"pressure_krylov": ""},
        {"pressure_krylov": "x" * 100},
        {"pressure_preconditioner": "unknown"},
        {"pressure_preconditioner": None},
        {"pressure_tolerance": True},
        {"pressure_tolerance": "1e-11"},
        {"pressure_tolerance": 0.0},
        {"pressure_tolerance": 2.0},
        {"pressure_tolerance": 1e308},
        {"inlet_omega": True},
        {"inlet_omega": 0.0},
        {"inlet_omega": 5e-324},
        {"initial_omega": float("inf")},
        {"sst_newton_sink": 1},
        {"sst_omega_first": "yes"},
        {"sst_provisional": 1},
        {"sst_relative_gate": 0},
        {"openfoam_kqr_wall_v16": "true"},
        {"v17_flux_audit": 1},
        {"v21_adaptive_relaxation": 1},
        {"sst_wall_factor": 6.0},
        {"sst_wall_factor": True},
        {"sst_inner_iterations": True},
        {"sst_inner_iterations": 0},
        {"sst_inner_iterations": 100_001},
        {"sst_inner_iterations": 10**30},
        {"sst_picard_damping": True},
        {"sst_linear_relaxation": "0.7"},
        {"v17_initial_cfl": "0.3"},
        {"v17_min_cfl": True},
        {"v17_max_cfl": float("inf")},
        {"convection_scheme": _EvilStr("upwind")},
        {"convection_scheme": ["upwind"]},
        {"pressure_refinement_steps": True},
        {"pressure_refinement_steps": 2.0},
        {"pressure_refinement_steps": 9},
    ],
)
def test_make_case_setup_rejects_hostile_controls(kwargs) -> None:
    base = {"max_iterations": 2, "alpha_u": 0.25, "alpha_p": 0.1}
    base.update(kwargs)
    with pytest.raises(ValueError) as excinfo:
        b.make_case_setup(**base)
    assert type(excinfo.value) is ValueError


def test_make_case_setup_accepts_exact_int_controls() -> None:
    setup = b.make_case_setup(
        2, 1, 1, pressure_tolerance=1, inlet_omega=181728, initial_omega=181728
    )
    assert setup.numerics.under_relaxation_momentum == 1.0
    assert setup.numerics.raw_settings["pressure_linear_tolerance"] == "1.0"


# ------------------------------------------------- count_invalid_extrusion_faces


def _count_mutations(mesh: dict) -> list[tuple[str, dict]]:
    mutations: list[tuple[str, dict]] = []

    def add(label: str, mutate) -> None:
        candidate = _mesh(mesh)
        mutate(candidate)
        mutations.append((label, candidate))

    add("missing points", lambda m: m.pop("points"))
    add(
        "points nan",
        lambda m: m.update(points=np.full_like(m["points"], np.nan)),
    )
    add("points 1d", lambda m: m.update(points=m["points"].ravel()))
    add(
        "points str dtype",
        lambda m: m.update(points=np.array([["a", "b", "c"]])),
    )
    add("n_faces bool", lambda m: m.update(n_faces=True))
    add("n_faces str", lambda m: m.update(n_faces="12"))
    add("n_faces lying", lambda m: m.update(n_faces=m["n_faces"] + 1))
    add("patch assignment str", lambda m: m.update(boundary_patch_assignment="x"))
    add("patch entry str", lambda m: m.update(boundary_patch_assignment=["front"]))
    add(
        "face_ids str",
        lambda m: m.update(
            boundary_patch_assignment=[
                {"name": "front", "type": "empty", "face_ids": "abc"}
            ]
        ),
    )
    add(
        "face_id bool",
        lambda m: m["boundary_patch_assignment"][6].update(face_ids=[True]),
    )
    add(
        "face_id float",
        lambda m: m["boundary_patch_assignment"][6].update(face_ids=[1.5]),
    )
    add(
        "offsets decreasing",
        lambda m: m["face_offsets"].__setitem__(2, m["face_offsets"][1] - 1),
    )
    add(
        "offsets huge",
        lambda m: m.update(
            face_offsets=np.array(
                [0, 10**18] + [10**18] * (len(m["face_offsets"]) - 2),
                dtype=np.uint64,
            )
        ),
    )
    return mutations


def test_count_invalid_rejects_malformed_mesh(smoke_mesh: dict) -> None:
    for label, candidate in _count_mutations(smoke_mesh):
        with pytest.raises(ValueError) as excinfo:
            b.count_invalid_extrusion_patch_faces(candidate)
        assert type(excinfo.value) is ValueError, label
    with pytest.raises(ValueError):
        b.count_invalid_extrusion_patch_faces("not-a-mesh")  # type: ignore[arg-type]


def test_count_invalid_unknown_patch_faces_are_invalid(smoke_mesh: dict) -> None:
    candidate = _mesh(smoke_mesh)
    candidate["boundary_patch_assignment"] = [
        {"name": "mystery", "type": "wall", "face_ids": [0, 1, 2]}
    ]
    assert b.count_invalid_extrusion_patch_faces(candidate) == 3


def test_count_invalid_valid_mesh_is_zero(smoke_mesh: dict) -> None:
    assert b.count_invalid_extrusion_patch_faces(_mesh(smoke_mesh)) == 0


# ------------------------------------------------------------------- write_case


def test_write_case_never_overwrites_existing_output(
    tmp_path: Path, smoke_mesh: dict
) -> None:
    path = tmp_path / "case.h5"
    path.write_text("evidence", encoding="utf-8")
    with pytest.raises((ValueError, FileExistsError)):
        b.write_case(path, _mesh(smoke_mesh), mesh_source="fixture")
    assert path.read_text(encoding="utf-8") == "evidence"


def test_write_case_never_truncates_symlink_or_hardlink_target(
    tmp_path: Path, smoke_mesh: dict
) -> None:
    target = tmp_path / "target.txt"
    target.write_text("evidence", encoding="utf-8")
    link = tmp_path / "link.h5"
    link.symlink_to(target)
    with pytest.raises((ValueError, FileExistsError)):
        b.write_case(link, _mesh(smoke_mesh), mesh_source="fixture")
    assert target.read_text(encoding="utf-8") == "evidence"

    hard = tmp_path / "hard.h5"
    os.link(target, hard)
    with pytest.raises((ValueError, FileExistsError)):
        b.write_case(hard, _mesh(smoke_mesh), mesh_source="fixture")
    assert target.read_text(encoding="utf-8") == "evidence"


def test_write_case_rejects_directory_and_fifo(
    tmp_path: Path, smoke_mesh: dict
) -> None:
    with pytest.raises((ValueError, FileExistsError)):
        b.write_case(tmp_path, _mesh(smoke_mesh), mesh_source="fixture")
    fifo = tmp_path / "fifo.h5"
    os.mkfifo(fifo)
    with pytest.raises((ValueError, FileExistsError)):
        b.write_case(fifo, _mesh(smoke_mesh), mesh_source="fixture")


def test_write_case_accepts_str_path_and_creates_parents(
    tmp_path: Path, smoke_mesh: dict
) -> None:
    path = tmp_path / "nested" / "case.h5"
    summary = b.write_case(str(path), _mesh(smoke_mesh), mesh_source="fixture")
    assert summary["case"] == str(path)
    assert summary["cells"] == smoke_mesh["n_cells"]
    with h5py.File(path) as handle:
        assert int(handle.attrs["n_cells"]) == smoke_mesh["n_cells"]
        json.loads(handle.attrs["case_setup_json"])


@pytest.mark.parametrize(
    "source", ["", " padded ", "a\nb", "x" * 4097, 123, None, "a\ud800b", _EvilStr("x")]
)
def test_write_case_rejects_hostile_mesh_source(
    tmp_path: Path, smoke_mesh: dict, source
) -> None:
    path = tmp_path / "case.h5"
    with pytest.raises(ValueError) as excinfo:
        b.write_case(path, _mesh(smoke_mesh), mesh_source=source)
    assert type(excinfo.value) is ValueError
    assert not path.exists()


@pytest.mark.parametrize(
    "bad_path", [123, None, "", " padded.h5 ", "a\ud800.h5", "x" * 4097]
)
def test_write_case_rejects_hostile_output_path(
    tmp_path: Path, smoke_mesh: dict, bad_path
) -> None:
    with pytest.raises(ValueError) as excinfo:
        b.write_case(bad_path, _mesh(smoke_mesh), mesh_source="fixture")
    assert type(excinfo.value) is ValueError


def test_write_case_invalid_controls_create_no_parent(
    tmp_path: Path, smoke_mesh: dict
) -> None:
    path = tmp_path / "new" / "case.h5"
    with pytest.raises(ValueError):
        b.write_case(path, _mesh(smoke_mesh), mesh_source="fixture", alpha_u=2.0)
    assert not path.parent.exists()


def _write_mutations(mesh: dict) -> list[tuple[str, object]]:
    mutations: list[tuple[str, object]] = [("not a dict", "mesh")]

    def add(label: str, mutate) -> None:
        candidate = _mesh(mesh)
        mutate(candidate)
        mutations.append((label, candidate))

    mutations.append(("dict subclass", _EvilDict(_mesh(mesh))))
    add("extra key", lambda m: m.update(extra="x"))
    add("missing owner", lambda m: m.pop("owner"))
    add("n_cells lying", lambda m: m.update(n_cells=999_999))
    add("n_points lying", lambda m: m.update(n_points=1))
    add("n_faces bool", lambda m: m.update(n_faces=True))
    add("minimum area nan", lambda m: m.update(minimum_cell_area_m2=float("nan")))
    add(
        "points float32",
        lambda m: m.update(points=m["points"].astype(np.float32)),
    )
    add(
        "points array subclass",
        lambda m: m.update(points=m["points"].view(_EvilArray)),
    )

    def points_scaled_x(m: dict) -> None:
        m["points"][:, 0] *= 2

    add("points scaled x", points_scaled_x)
    add("owner int64 dtype", lambda m: m.update(owner=m["owner"].astype(np.int64)))
    add(
        "owner out of range",
        lambda m: m.update(owner=np.full_like(m["owner"], 999_999)),
    )
    add(
        "neighbour -2",
        lambda m: m.update(neighbour=np.full_like(m["neighbour"], -2)),
    )

    def owner_equals_neighbour(m: dict) -> None:
        internal = int(np.flatnonzero(m["neighbour"] >= 0)[0])
        m["neighbour"][internal] = m["owner"][internal]

    add("owner equals neighbour", owner_equals_neighbour)
    add("no patches", lambda m: m.update(boundary_patch_assignment=[]))

    def patch_type_wrong(m: dict) -> None:
        m["boundary_patch_assignment"][6]["type"] = "wall"

    add("patch type wrong", patch_type_wrong)

    def patch_duplicate(m: dict) -> None:
        m["boundary_patch_assignment"].append(
            copy.deepcopy(m["boundary_patch_assignment"][6])
        )

    add("patch duplicate", patch_duplicate)

    def patch_missing_face(m: dict) -> None:
        m["boundary_patch_assignment"][6]["face_ids"] = m["boundary_patch_assignment"][
            6
        ]["face_ids"][1:]

    add("patch missing boundary face", patch_missing_face)

    def patch_internal_face(m: dict) -> None:
        internal = int(np.flatnonzero(m["neighbour"] >= 0)[0])
        m["boundary_patch_assignment"][6]["face_ids"].append(internal)

    add("patch claims internal face", patch_internal_face)

    def patch_face_ids_tuple(m: dict) -> None:
        patch = m["boundary_patch_assignment"][6]
        patch["face_ids"] = tuple(patch["face_ids"])

    add("patch face_ids tuple", patch_face_ids_tuple)
    add(
        "cell_faces empty",
        lambda m: m.update(cell_faces=np.array([], dtype=np.uint64)),
    )

    def cell_faces_incoherent(m: dict) -> None:
        first = int(m["cell_offsets"][0])
        second = int(m["cell_offsets"][1])
        m["cell_faces"][first], m["cell_faces"][second] = (
            m["cell_faces"][second],
            m["cell_faces"][first],
        )

    add("cell_faces incoherent", cell_faces_incoherent)

    def face_repeated_vertex(m: dict) -> None:
        m["face_vertices"][1] = m["face_vertices"][0]

    add("face repeated vertex", face_repeated_vertex)

    def cell_offsets_end_lying(m: dict) -> None:
        m["cell_offsets"][-1] -= 1

    add("cell_offsets end lying", cell_offsets_end_lying)
    return mutations


def test_write_case_rejects_incoherent_mesh(tmp_path: Path, smoke_mesh: dict) -> None:
    for index, (label, candidate) in enumerate(_write_mutations(smoke_mesh)):
        path = tmp_path / f"case{index}.h5"
        with pytest.raises(ValueError) as excinfo:
            b.write_case(path, candidate, mesh_source="fixture")  # type: ignore[arg-type]
        assert type(excinfo.value) is ValueError, label
        assert not path.exists(), label


def test_write_case_accepts_read_only_arrays(tmp_path: Path, smoke_mesh: dict) -> None:
    candidate = _mesh(smoke_mesh)
    for value in candidate.values():
        if isinstance(value, np.ndarray):
            value.setflags(write=False)
    summary = b.write_case(tmp_path / "case.h5", candidate, mesh_source="fixture")
    assert summary["qualification"] == "NOT_QUALIFIED"


# ------------------------------------------------------------ load_openfoam_case


@pytest.mark.parametrize("case", [123, None, "", " padded ", "x" * 4097])
def test_load_openfoam_polymesh_rejects_hostile_path(case) -> None:
    with pytest.raises(ValueError) as excinfo:
        b.load_openfoam_polymesh(case)
    assert type(excinfo.value) is ValueError


def test_load_openfoam_polymesh_missing_case(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="polyMesh not found"):
        b.load_openfoam_polymesh(tmp_path / "absent")
    with pytest.raises(ValueError, match="polyMesh not found"):
        b.load_openfoam_polymesh(str(tmp_path / "absent"))


# -------------------------------------------------------------------------- CLI


def _run_cli(*args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/generate_th03_openfoam_blockmesh.py"),
            *args,
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )


def test_cli_refuses_to_overwrite_existing_output(tmp_path: Path) -> None:
    output = tmp_path / "case.h5"
    output.write_text("evidence", encoding="utf-8")
    result = _run_cli("--output", str(output), "--resolution", "smoke")
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert output.read_text(encoding="utf-8") == "evidence"


@pytest.mark.parametrize(
    "args",
    [
        ("--output", ""),
        ("--output", "case.h5", "--max-iterations", "100001"),
        ("--output", "case.h5", "--inlet-omega", "5e-324"),
        ("--output", "case.h5", "--pressure-linear-tolerance", "2"),
        ("--output", "case.h5", "--alpha-u", "nan"),
    ],
)
def test_cli_invalid_controls_exit_cleanly(
    tmp_path: Path, args: tuple[str, ...]
) -> None:
    output = tmp_path / "case.h5"
    result = _run_cli(*(str(output) if arg == "case.h5" else arg for arg in args))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert not output.exists()


def test_cli_smoke_writes_strict_json_summary(tmp_path: Path) -> None:
    output = tmp_path / "case.h5"
    result = _run_cli("--output", str(output), "--resolution", "smoke")
    assert result.returncode == 0, result.stderr
    summary = json.loads(
        result.stdout,
        parse_constant=lambda name: (_ for _ in ()).throw(ValueError(name)),
    )
    assert summary["cells"] > 0
    assert output.is_file()
