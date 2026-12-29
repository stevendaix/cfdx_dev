"""Fail-closed contract for the TH-03 BFS debug-case generator.

The generated case is evidence for SST/wall-shear debugging: invalid inputs
must be rejected before any file is created, an existing output must never
be overwritten, and a reconfigured reference case must carry only a strict,
schema-coherent numerical selection copied from one stable source snapshot.
"""

from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path

import h5py
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts import generate_th03_bfs_case as bfs


class _StrSubclass(str):
    pass


def _source(tmp_path: Path, name: str = "source.cfdx.h5") -> Path:
    path = tmp_path / name
    bfs.write_case(path, n_up=4, n_down=12, ny=10, step_cells=2)
    return path


def _mutate_setup(path: Path, mutate) -> None:
    with h5py.File(path, "r+") as h5:
        setup = json.loads(h5.attrs["case_setup_json"])
        mutate(setup)
        h5.attrs["case_setup_json"] = json.dumps(setup)


def _reconfigure(source: Path, output: Path, **overrides):
    kwargs = {
        "algorithm": "simple",
        "schur": None,
        "preconditioner": None,
        "iterations": 10,
    }
    kwargs.update(overrides)
    return bfs.reconfigure_bfs_reference_case(source, output, **kwargs)


# ---------------------------------------------------------------- make_mesh


@pytest.mark.parametrize(
    "kwargs",
    [
        {"n_up": True},
        {"n_up": 4.0},
        {"n_up": "4"},
        {"n_down": 16.0},
        {"ny": "10"},
        {"step_cells": True},
        {"step_cells": 2.0},
        {"height": True},
        {"height": "0.0127"},
        {"height": float("inf")},
        {"height": float("nan")},
        {"height": 1e308},
        {"height": 0.0},
        {"height": -0.0127},
        {"wall_stretch": True},
        {"wall_stretch": "3.6"},
        {"wall_stretch": float("inf")},
    ],
)
def test_make_mesh_rejects_coerced_or_unrepresentable_inputs(kwargs) -> None:
    call = {"n_up": 4, "n_down": 16, "ny": 10, "step_cells": 2}
    call.update(kwargs)
    with pytest.raises(ValueError, match="invalid step resolution"):
        bfs.make_mesh(**call)


def test_make_mesh_legitimate_forms_still_work() -> None:
    mesh = bfs.make_mesh(4, 16, 40, 16, 0.0127, wall_stretch=3.6)
    assert mesh["n_cells"] == 736
    assert len(mesh["topology_hash"]) == 16
    assert bfs.make_mesh(4, 16, 10, 2, height=1)["n_cells"] == 192


# ------------------------------------------------------- solver selection


def test_solver_selection_requires_exact_strings() -> None:
    with pytest.raises(ValueError, match="algorithm must be"):
        bfs.validate_solver_selection(_StrSubclass("simple"), None, None)
    with pytest.raises(ValueError, match="Schur"):
        bfs.validate_solver_selection("coupled", _StrSubclass("pcd"), "auto")
    with pytest.raises(ValueError, match="preconditioner"):
        bfs.validate_solver_selection("coupled", "pcd", _StrSubclass("auto"))
    bfs.validate_solver_selection("coupled", "pcd", "auto")


# --------------------------------------------------------------- make_setup


@pytest.mark.parametrize(
    "kwargs",
    [
        {"height": 0.0},
        {"height": -0.0127},
        {"height": float("inf")},
        {"height": True},
        {"height": "0.0127"},
        {"reynolds": 0.0},
        {"reynolds": -36000.0},
        {"reynolds": float("inf")},
        {"reynolds": True},
        {"reynolds": "36000"},
        {"velocity": 0.0},
        {"velocity": -44.2},
        {"velocity": float("nan")},
        {"velocity": True},
        {"velocity": "44.2"},
        {"velocity": 1e200},  # k overflows float64
        {"velocity": 1e-200},  # k underflows to zero
        {"reynolds": 1e-320},  # viscosity overflows float64
    ],
)
def test_make_setup_rejects_invalid_physical_parameters(kwargs) -> None:
    call = {"height": 0.0127, "reynolds": 36000.0, "velocity": 44.2}
    call.update(kwargs)
    with pytest.raises(ValueError):
        bfs.make_setup(**call)


@pytest.mark.parametrize("iterations", [0, -1, 100001, 2.5, True, "250"])
def test_make_setup_rejects_invalid_iteration_budget(iterations) -> None:
    with pytest.raises(ValueError, match="iteration budget"):
        bfs.make_setup(0.0127, 36000.0, 44.2, iterations=iterations)


def test_make_setup_emits_strict_json() -> None:
    payload = bfs.make_setup(0.0127, 36000, 44, iterations=250)
    setup = json.loads(
        payload, parse_constant=lambda name: (_ for _ in ()).throw(ValueError(name))
    )
    assert setup["numerics"]["max_iterations"] == 250


# --------------------------------------------------------------- write_case


def test_write_case_never_overwrites_existing_output(tmp_path: Path) -> None:
    path = tmp_path / "case.cfdx.h5"
    path.write_bytes(b"PRECIOUS")
    with pytest.raises((ValueError, FileExistsError)):
        bfs.write_case(path)
    assert path.read_bytes() == b"PRECIOUS"


def test_write_case_never_truncates_symlink_target(tmp_path: Path) -> None:
    target = tmp_path / "target.bin"
    target.write_bytes(b"PRECIOUS")
    link = tmp_path / "case.cfdx.h5"
    link.symlink_to(target)
    with pytest.raises((ValueError, FileExistsError)):
        bfs.write_case(link)
    assert target.read_bytes() == b"PRECIOUS"


@pytest.mark.parametrize(
    "kwargs",
    [
        {"iterations": 0},
        {"iterations": 2.5},
        {"velocity": 1e200},
        {"velocity": True},
        {"reynolds": "36000"},
        {"n_up": 4.0},
        {"height": float("inf")},
        {"algorithm": _StrSubclass("simple")},
    ],
)
def test_write_case_invalid_input_creates_no_file(tmp_path: Path, kwargs) -> None:
    path = tmp_path / "case.cfdx.h5"
    with pytest.raises(ValueError):
        bfs.write_case(path, **kwargs)
    assert not path.exists()


def test_write_case_accepts_str_path_and_creates_parents(tmp_path: Path) -> None:
    path = tmp_path / "nested" / "case.cfdx.h5"
    result = bfs.write_case(str(path))
    assert path.is_file()
    assert result["physical_qualification"] == "NOT_QUALIFIED"
    assert result["path"] == str(path)


def test_write_case_output_parent_is_a_file(tmp_path: Path) -> None:
    blocker = tmp_path / "blocker"
    blocker.write_bytes(b"x")
    with pytest.raises((ValueError, OSError)):
        bfs.write_case(blocker / "case.cfdx.h5")
    assert blocker.read_bytes() == b"x"


# ------------------------------------------------------------- reconfigure


def test_reconfigure_legitimate_reference_case(tmp_path: Path) -> None:
    source = _source(tmp_path)
    output = tmp_path / "variant.cfdx.h5"
    result = _reconfigure(
        source,
        output,
        algorithm="coupled",
        schur="lsc",
        preconditioner="coupled_block_schur",
        iterations=23,
    )
    assert result["physical_qualification"] == "NOT_QUALIFIED"
    assert (
        result["source_case_sha256"] == hashlib.sha256(source.read_bytes()).hexdigest()
    )
    with h5py.File(source) as before, h5py.File(output) as after:
        for key in before:
            assert (before[key][()] == after[key][()]).all()
        setup = json.loads(after.attrs["case_setup_json"])
    entries = setup["numerics"]["selection"]["entries"]
    assert {"family": "schur", "configuration_key": "schur.lsc"} in entries
    assert setup["numerics"]["selection"]["required_families"][-1] == "schur"
    assert setup["numerics"]["max_iterations"] == 23
    assert setup["numerics"]["raw_settings"]["v8_global_nonlinear_residual"] == "true"


def test_reconfigure_never_overwrites_existing_output(tmp_path: Path) -> None:
    source = _source(tmp_path)
    output = tmp_path / "variant.cfdx.h5"
    output.write_bytes(b"PRECIOUS")
    with pytest.raises((ValueError, FileExistsError)):
        _reconfigure(source, output)
    assert output.read_bytes() == b"PRECIOUS"


def test_reconfigure_never_truncates_symlink_target(tmp_path: Path) -> None:
    source = _source(tmp_path)
    target = tmp_path / "target.bin"
    target.write_bytes(b"PRECIOUS")
    link = tmp_path / "variant.cfdx.h5"
    link.symlink_to(target)
    with pytest.raises((ValueError, FileExistsError)):
        _reconfigure(source, link)
    assert target.read_bytes() == b"PRECIOUS"


def test_reconfigure_rejects_hardlinked_output(tmp_path: Path) -> None:
    source = _source(tmp_path)
    hard = tmp_path / "hard.cfdx.h5"
    os.link(source, hard)
    before = source.read_bytes()
    with pytest.raises((ValueError, FileExistsError)):
        _reconfigure(source, hard)
    assert source.read_bytes() == before


@pytest.mark.parametrize("iterations", [0, 100001, 2.5, True, "10"])
def test_reconfigure_rejects_invalid_iterations(tmp_path: Path, iterations) -> None:
    source = _source(tmp_path)
    output = tmp_path / "variant.cfdx.h5"
    with pytest.raises(ValueError, match="iteration"):
        _reconfigure(source, output, iterations=iterations)
    assert not output.exists()


def test_reconfigure_missing_or_fifo_source_is_clean(tmp_path: Path) -> None:
    output = tmp_path / "variant.cfdx.h5"
    with pytest.raises(ValueError, match="reference input"):
        _reconfigure(tmp_path / "missing.cfdx.h5", output)
    fifo = tmp_path / "fifo.cfdx.h5"
    os.mkfifo(fifo)
    with pytest.raises(ValueError, match="reference input"):
        _reconfigure(fifo, output)
    assert not output.exists()


def _bad_setup_cases():
    def entries_not_dict(setup):
        setup["numerics"]["selection"]["entries"] = ["convection"]

    def duplicate_family(setup):
        entries = setup["numerics"]["selection"]["entries"]
        entries.append(dict(entries[0]))

    def entry_missing_key(setup):
        setup["numerics"]["selection"]["entries"][0] = {"family": "gradient"}

    def entry_padded_family(setup):
        setup["numerics"]["selection"]["entries"][0]["family"] = " gradient "

    def required_not_list(setup):
        setup["numerics"]["selection"]["required_families"] = "gradient"

    def required_unhashable(setup):
        setup["numerics"]["selection"]["required_families"] = [{"x": 1}]

    def required_duplicate(setup):
        setup["numerics"]["selection"]["required_families"] = [
            "gradient",
            "gradient",
            "convection",
            "pressure_velocity",
        ]

    def required_without_selection(setup):
        setup["numerics"]["selection"]["required_families"] = [
            "gradient",
            "convection",
            "pressure_velocity",
            "nonexistent_family",
        ]

    def raw_settings_not_dict(setup):
        setup["numerics"]["raw_settings"] = ["v8_global_nonlinear_residual"]

    def raw_settings_non_string(setup):
        setup["numerics"]["raw_settings"] = {"flag": True}

    def numerics_not_dict(setup):
        setup["numerics"] = []

    return [
        entries_not_dict,
        duplicate_family,
        entry_missing_key,
        entry_padded_family,
        required_not_list,
        required_unhashable,
        required_duplicate,
        required_without_selection,
        raw_settings_not_dict,
        raw_settings_non_string,
        numerics_not_dict,
    ]


@pytest.mark.parametrize("mutate", _bad_setup_cases())
def test_reconfigure_rejects_incoherent_setup(tmp_path: Path, mutate) -> None:
    source = _source(tmp_path)
    _mutate_setup(source, mutate)
    output = tmp_path / "variant.cfdx.h5"
    with pytest.raises(ValueError):
        _reconfigure(source, output)
    assert not output.exists()


@pytest.mark.parametrize(
    "payload",
    [
        "[1, 2, 3]",
        '{"numerics": {"max_iterations": 1, "max_iterations": 999}}',
        '{"numerics": {}, "x": NaN}',
        '{"numerics": {}, "x": Infinity}',
        '{"numerics": ' + "[" * 500 + "]" * 500 + "}",
        "not json",
    ],
)
def test_reconfigure_rejects_non_strict_setup_json(tmp_path: Path, payload) -> None:
    source = _source(tmp_path)
    with h5py.File(source, "r+") as h5:
        h5.attrs["case_setup_json"] = payload
    output = tmp_path / "variant.cfdx.h5"
    with pytest.raises(ValueError):
        _reconfigure(source, output)
    assert not output.exists()


@pytest.mark.parametrize(
    "attr,value",
    [
        ("format", "CFDX-HDF5-mesh-v2"),
        ("topology_hash", "not-a-hash"),
        ("topology_hash", "ABCDEF0123456789"),
        ("geometry_hash", ""),
        ("n_cells", "12.9"),
        ("n_cells", "-5"),
        ("n_cells", "999999"),
        ("n_faces", "0"),
    ],
)
def test_reconfigure_rejects_bad_fingerprint_attrs(tmp_path: Path, attr, value) -> None:
    source = _source(tmp_path)
    with h5py.File(source, "r+") as h5:
        h5.attrs[attr] = value
    output = tmp_path / "variant.cfdx.h5"
    with pytest.raises(ValueError):
        _reconfigure(source, output)
    assert not output.exists()


def test_reconfigure_missing_count_attr_is_clean(tmp_path: Path) -> None:
    source = _source(tmp_path)
    with h5py.File(source, "r+") as h5:
        del h5.attrs["n_cells"]
    output = tmp_path / "variant.cfdx.h5"
    with pytest.raises(ValueError):
        _reconfigure(source, output)
    assert not output.exists()


def test_reconfigure_accepts_str_paths(tmp_path: Path) -> None:
    source = _source(tmp_path)
    output = tmp_path / "variant.cfdx.h5"
    result = _reconfigure(str(source), str(output))
    assert result["path"] == str(output)
    assert output.is_file()


# --------------------------------------------------------------------- CLI


def test_cli_success_returns_zero(tmp_path: Path, monkeypatch, capsys) -> None:
    output = tmp_path / "case.cfdx.h5"
    monkeypatch.setattr(
        sys, "argv", ["generate_th03_bfs_case.py", "--output", str(output)]
    )
    assert bfs.main() == 0
    assert json.loads(capsys.readouterr().out)["cells"] > 0
    assert output.is_file()


def test_cli_invalid_input_is_clean_and_preserves_output(
    tmp_path: Path, monkeypatch, capsys
) -> None:
    output = tmp_path / "case.cfdx.h5"
    output.write_bytes(b"PRECIOUS")
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "generate_th03_bfs_case.py",
            "--output",
            str(output),
            "--iterations",
            "0",
        ],
    )
    assert bfs.main() == 2
    captured = capsys.readouterr()
    assert "Traceback" not in captured.err
    assert output.read_bytes() == b"PRECIOUS"


def test_cli_rerun_refuses_to_overwrite(tmp_path: Path, monkeypatch, capsys) -> None:
    output = tmp_path / "case.cfdx.h5"
    argv = ["generate_th03_bfs_case.py", "--output", str(output)]
    monkeypatch.setattr(sys, "argv", argv)
    assert bfs.main() == 0
    capsys.readouterr()
    before = output.read_bytes()
    assert bfs.main() == 2
    assert output.read_bytes() == before
