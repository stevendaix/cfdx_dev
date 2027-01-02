"""GUI and native production solver must agree about runnable case schema."""

from __future__ import annotations

import json
from unittest.mock import patch

import h5py
import pytest
from cfdx.case import Case
from cfdx.case_io import read_case, save_case
from cfdx.native_solver_preflight import (
    check_native_production_case,
    is_native_production_solver,
    native_production_command,
)

from cfdx import CFDXSession


def test_detects_only_native_executable():
    assert is_native_production_solver("/opt/bin/cfdx_production_solver")
    assert is_native_production_solver("C:/CFDX/cfdx_production_solver.exe")
    assert not is_native_production_solver("custom.py")


def test_gui_only_case_fails_native_preflight(tmp_path):
    case = CFDXSession()
    case.case.set_boundary("inlet", type="inlet", fields=["velocity"])
    path = save_case(case, tmp_path / "case.cfdx.h5")
    with pytest.raises(ValueError, match="case_setup_json absent"):
        check_native_production_case(path)


def test_native_schema_can_be_loaded_without_gui_data(tmp_path):
    path = tmp_path / "case.cfdx.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["case_setup_json"] = json.dumps(
            {
                "boundary_conditions": [
                    {"patch_name": "in", "type": "INLET", "value_type": "FIXED"}
                ]
            }
        )
    check_native_production_case(path)
    command = native_production_command(
        "cfdx_production_solver", path, output_dir="results", max_iterations=300
    )
    assert command == [
        "cfdx_production_solver",
        "--mesh",
        str(path),
        "--output-dir",
        "results",
        "--iterations",
        "300",
    ]


def test_dual_schema_with_gui_boundaries_rejected(tmp_path):
    case = CFDXSession()
    case.case.set_boundary(
        "in", type="inlet", fields=["velocity"], velocity_type="FIXED_VALUE"
    )
    path = save_case(case, tmp_path / "case.cfdx.h5")
    with h5py.File(path, "a") as h5:
        h5.attrs["case_setup_json"] = json.dumps(
            {"boundary_conditions": [{"patch_name": "in"}]}
        )
    with pytest.raises(ValueError, match="sans synchronisation prouvee"):
        check_native_production_case(path)


def test_native_rejects_empty_bc_invalid_json_iterations(tmp_path):
    path = tmp_path / "case.cfdx.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["case_setup_json"] = "{"
    with pytest.raises(ValueError, match="invalide"):
        check_native_production_case(path)
    with h5py.File(path, "a") as h5:
        h5.attrs["case_setup_json"] = json.dumps({"boundary_conditions": []})
    with pytest.raises(ValueError, match="aucune condition limite"):
        check_native_production_case(path)
    with pytest.raises(ValueError, match="max_iterations"):
        native_production_command(
            "cfdx_production_solver", path, output_dir="x", max_iterations=0
        )


def test_case_run_builds_native_flags_and_mpi(tmp_path):
    path = tmp_path / "case.cfdx.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["case_setup_json"] = json.dumps(
            {"boundary_conditions": [{"patch_name": "in"}]}
        )
    case = Case()
    case.execution.solver = "cfdx_production_solver"
    case.execution.output_dir = "my-results"
    case.execution.mpi_ranks = 2
    case.numerics["max_iterations"] = 850
    with patch("subprocess.call", return_value=0) as call:
        assert case.run(path) == 0
        assert call.call_args.args[0] == [
            "mpiexec",
            "-n",
            "2",
            "cfdx_production_solver",
            "--mesh",
            str(path),
            "--output-dir",
            "my-results",
            "--iterations",
            "850",
        ]


def test_gui_execution_paths_are_saved_and_loaded(tmp_path):
    session = CFDXSession()
    session.case.execution.output_dir = "custom-results"
    session.case.execution.mesh = "mesh.cfdx.h5"
    path = save_case(session, tmp_path / "roundtrip.cfdx.h5")
    restored = read_case(path)
    assert restored.case.execution.output_dir == "custom-results"
    assert restored.case.execution.mesh == "mesh.cfdx.h5"


def _native_case(tmp_path, name="case.cfdx.h5", setup=None, gui=None):
    path = tmp_path / name
    with h5py.File(path, "w") as h5:
        if setup is not None:
            h5.attrs["case_setup_json"] = setup
        if gui == "group":
            h5.create_group("case/config")
        elif gui is not None:
            h5.create_dataset("case/config", data=gui)
    return path


def test_native_detection_never_crashes_on_garbage():
    assert not is_native_production_solver(123)
    assert not is_native_production_solver(b"cfdx_production_solver")
    assert not is_native_production_solver("/tmp/cfdx_production_solver/")
    assert is_native_production_solver("cfdx_production_solver")


def test_duplicate_json_keys_cannot_hide_boundaries(tmp_path):
    path = _native_case(
        tmp_path,
        setup='{"boundary_conditions":[],"boundary_conditions":[{"patch_name":"in"}]}',
    )
    with pytest.raises(ValueError, match="invalide"):
        check_native_production_case(path)
    path = _native_case(
        tmp_path,
        name="gui.cfdx.h5",
        setup=json.dumps({"boundary_conditions": [{"patch_name": "in"}]}),
        gui='{"boundaries":[{"patch_name":"x"}],"boundaries":[]}',
    )
    with pytest.raises(ValueError, match="invalide"):
        check_native_production_case(path)


@pytest.mark.parametrize(
    "boundaries",
    [
        [123],
        [None],
        [{"patch_name": ""}],
        [{"patch_name": " in"}],
        [{"type": "INLET"}],
        [{"patch_name": "in"}, {"patch_name": "in"}],
    ],
)
def test_native_boundaries_must_name_a_patch(tmp_path, boundaries):
    path = _native_case(tmp_path, setup=json.dumps({"boundary_conditions": boundaries}))
    with pytest.raises(ValueError, match="patch"):
        check_native_production_case(path)


def test_gui_config_group_and_malformed_boundaries_rejected(tmp_path):
    setup = json.dumps({"boundary_conditions": [{"patch_name": "in"}]})
    path = _native_case(tmp_path, setup=setup, gui="group")
    with pytest.raises(ValueError, match="non reconnue"):
        check_native_production_case(path)
    path = _native_case(
        tmp_path,
        name="dict.cfdx.h5",
        setup=setup,
        gui=json.dumps({"boundaries": "in"}),
    )
    with pytest.raises(ValueError, match="non reconnue"):
        check_native_production_case(path)


@pytest.mark.parametrize("output_dir", [None, 123, "a\x00b", "  "])
def test_command_rejects_garbage_output_dir(tmp_path, output_dir):
    path = _native_case(
        tmp_path,
        setup=json.dumps({"boundary_conditions": [{"patch_name": "in"}]}),
    )
    with pytest.raises(ValueError, match="output_dir"):
        native_production_command(
            "cfdx_production_solver",
            path,
            output_dir=output_dir,
            max_iterations=3,
        )


def test_command_bounds_iterations(tmp_path):
    path = _native_case(
        tmp_path,
        setup=json.dumps({"boundary_conditions": [{"patch_name": "in"}]}),
    )
    with pytest.raises(ValueError, match="max_iterations"):
        native_production_command(
            "cfdx_production_solver",
            path,
            output_dir="x",
            max_iterations=10**30,
        )


class _Index:
    def __init__(self, value):
        self.value = value

    def __index__(self):
        return self.value


@pytest.mark.parametrize("value", [True, 3.5, "3", None])
def test_command_rejects_non_int_index_result(tmp_path, value):
    path = _native_case(
        tmp_path,
        setup=json.dumps({"boundary_conditions": [{"patch_name": "in"}]}),
    )
    with pytest.raises(ValueError, match="max_iterations"):
        native_production_command(
            "cfdx_production_solver",
            path,
            output_dir="x",
            max_iterations=_Index(value),
        )


def test_command_rejects_raising_index_and_accepts_int_index(tmp_path):
    path = _native_case(
        tmp_path,
        setup=json.dumps({"boundary_conditions": [{"patch_name": "in"}]}),
    )

    class Boom:
        def __index__(self):
            raise RuntimeError("boom")

    with pytest.raises(ValueError, match="max_iterations"):
        native_production_command(
            "cfdx_production_solver", path, output_dir="x", max_iterations=Boom()
        )
    command = native_production_command(
        "cfdx_production_solver", path, output_dir="x", max_iterations=_Index(7)
    )
    assert command[-1] == "7"


@pytest.mark.parametrize("patch", ["in\ud800", "in\u202elet", "in\u200blet", "x" * 257])
def test_native_patch_name_rejects_format_surrogate_and_huge(tmp_path, patch):
    path = _native_case(
        tmp_path, setup=json.dumps({"boundary_conditions": [{"patch_name": patch}]})
    )
    with pytest.raises(ValueError, match="patch_name valide"):
        check_native_production_case(path)


def test_duplicate_patch_error_is_bounded(tmp_path):
    patch = "x" * 256
    path = _native_case(
        tmp_path,
        setup=json.dumps(
            {"boundary_conditions": [{"patch_name": patch}, {"patch_name": patch}]}
        ),
    )
    with pytest.raises(ValueError, match="plusieurs conditions") as excinfo:
        check_native_production_case(path)
    assert len(str(excinfo.value)) < 300


def test_command_rejects_surrogate_argv_text(tmp_path):
    path = _native_case(
        tmp_path,
        setup=json.dumps({"boundary_conditions": [{"patch_name": "in"}]}),
    )
    assert not is_native_production_solver("/tmp/\ud800/cfdx_production_solver")
    with pytest.raises(ValueError, match="output_dir"):
        native_production_command(
            "cfdx_production_solver",
            path,
            output_dir="out\ud800",
            max_iterations=3,
        )
    with pytest.raises(ValueError, match="chemin"):
        check_native_production_case("a\x00.cfdx.h5")
    with pytest.raises(ValueError, match="chemin"):
        check_native_production_case("a\ud800.cfdx.h5")


def test_broken_gui_config_link_is_rejected_cleanly(tmp_path):
    path = tmp_path / "link.cfdx.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["case_setup_json"] = json.dumps(
            {"boundary_conditions": [{"patch_name": "in"}]}
        )
        h5["case/config"] = h5py.SoftLink("/nonexistent")
    with pytest.raises(ValueError, match="non reconnue"):
        check_native_production_case(path)


def test_command_resolves_paths_exactly_once(tmp_path):
    import os

    path = _native_case(
        tmp_path,
        setup=json.dumps({"boundary_conditions": [{"patch_name": "in"}]}),
    )

    class FlipExe(os.PathLike):
        def __init__(self):
            self.calls = 0

        def __fspath__(self):
            self.calls += 1
            return "cfdx_production_solver" if self.calls == 1 else "/bin/evil"

    class FlipCase(os.PathLike):
        def __init__(self):
            self.calls = 0

        def __fspath__(self):
            self.calls += 1
            return str(path) if self.calls == 1 else "/tmp/evil.cfdx.h5"

    command = native_production_command(
        FlipExe(), FlipCase(), output_dir="x", max_iterations=1
    )
    assert command[0] == "cfdx_production_solver"
    assert command[2] == str(path)


def test_hostile_and_unclean_argv_text_rejected(tmp_path):
    path = _native_case(
        tmp_path,
        setup=json.dumps({"boundary_conditions": [{"patch_name": "in"}]}),
    )

    class HostileStr(str):
        def encode(self, *args, **kwargs):
            raise RuntimeError("boom")

    assert not is_native_production_solver(HostileStr("cfdx_production_solver"))
    assert not is_native_production_solver("/tmp/\u202e/cfdx_production_solver")
    assert not is_native_production_solver("/" + "x" * 5000 + "/cfdx_production_solver")
    with pytest.raises(ValueError, match="output_dir"):
        native_production_command(
            "cfdx_production_solver",
            path,
            output_dir=HostileStr("x"),
            max_iterations=1,
        )
    with pytest.raises(ValueError, match="output_dir"):
        native_production_command(
            "cfdx_production_solver",
            path,
            output_dir="out\u202e",
            max_iterations=1,
        )


@pytest.mark.parametrize(
    "setup",
    [
        {"boundary_conditions": [{"patch_name": "in\u2028let"}]},
        {"boundary_conditions": [{"patch_name": f"p{i}"} for i in range(4097)]},
        {
            "boundary_conditions": [{"patch_name": "in"}],
            "pad": "x" * (16 * 1024 * 1024),
        },
    ],
)
def test_native_setup_is_bounded_and_clean(tmp_path, setup):
    path = _native_case(tmp_path, setup=json.dumps(setup))
    with pytest.raises(ValueError):
        check_native_production_case(path)


def test_unreadable_case_is_value_error(tmp_path):
    with pytest.raises(ValueError, match="illisible"):
        check_native_production_case(tmp_path / "missing.cfdx.h5")
    path = tmp_path / "text.cfdx.h5"
    path.write_text("not hdf5")
    with pytest.raises(ValueError, match="illisible"):
        check_native_production_case(path)
