"""Strict validation for cfdx.validation.validate_case and cfdx.case.Case.

Regression coverage for lax paths that previously validated clean and
only failed (or silently misbehaved) at Run/save time: unvalidated
probes, max_iterations, execution field types, unknown material /
initialization keys, control characters in names, duplicate mesh
patches, and raw crashes / argv corruption in Case.run.
"""

import math
import subprocess
from dataclasses import dataclass
from pathlib import Path
from unittest import mock

import pytest
from cfdx.case import Case
from cfdx.probe import Probe
from cfdx.validation import validate_case


def _configured_case() -> Case:
    case = Case(name="pipe")
    case.execution.solver = "cfdx_solver"
    case.numerics["cfl"] = 1.0
    case.physics["incompressible"] = {"enabled": True}
    case.materials["water"] = {
        "density": 1000.0,
        "dynamic_viscosity": 0.001,
        "cp": 4180.0,
        "conductivity": 0.6,
    }
    return case


def _codes(case: Case, mesh=None) -> set[str]:
    return {d.code for d in validate_case(case, mesh).errors}


@dataclass(frozen=True)
class _FakeMesh:
    n_cells: int
    patches: tuple


def test_valid_case_still_validates_clean() -> None:
    case = _configured_case()
    case.numerics["max_iterations"] = 500
    case.probes.append(Probe("p1", 0.0, 0.0, 0.0))
    case.set_boundary("inlet", type="wall")
    report = validate_case(case, _FakeMesh(10, ("inlet",)))
    assert report.ok
    assert not report.errors
    assert not report.warnings


@pytest.mark.parametrize(
    "probes",
    [
        [Probe("p", 0, 0, 0), Probe("p", 1, 0, 0)],
        [{"name": "p"}],
        "p1",
        None,
    ],
)
def test_invalid_probes_are_reported(probes) -> None:
    case = _configured_case()
    case.probes = probes
    assert "PROBE_SCHEMA" in _codes(case)


def test_mutated_probe_coordinate_is_reported() -> None:
    case = _configured_case()
    probe = Probe("p", 0.0, 0.0, 0.0)
    object.__setattr__(probe, "x", math.nan)
    case.probes.append(probe)
    assert "PROBE_SCHEMA" in _codes(case)


@pytest.mark.parametrize(
    "value", [True, "500", 500.5, 0, -3, math.nan, math.inf, None, 10**30]
)
def test_invalid_max_iterations_is_reported(value) -> None:
    case = _configured_case()
    case.numerics["max_iterations"] = value
    assert "MAX_ITERATIONS" in _codes(case)


def test_present_but_none_cfl_is_reported() -> None:
    case = _configured_case()
    case.numerics["cfl"] = None
    assert "CFL" in _codes(case)


def test_unknown_material_property_is_reported() -> None:
    case = _configured_case()
    case.materials["water"]["viscosity"] = 5.0
    assert "MATERIAL_SCHEMA" in _codes(case)


@pytest.mark.parametrize(
    "initialization",
    [
        {"mode": "uniform", "field": "U", "value": 1.0, "bogus": 1},
        {"mode": "field", "field": "U", "value": math.nan},
        {"field": "U", "value": 1.0},
    ],
)
def test_invalid_initialization_is_reported(initialization) -> None:
    case = _configured_case()
    case.physics["initialization"] = initialization
    codes = _codes(case)
    assert codes & {"INITIALIZATION", "INITIALIZATION_SCHEMA"}


@pytest.mark.parametrize(
    ("attribute", "value", "code"),
    [
        ("policy", 123, "EXECUTION_POLICY"),
        ("policy", "  ", "EXECUTION_POLICY"),
        ("deterministic", "false", "EXECUTION_DETERMINISTIC"),
        ("mesh", 123, "EXECUTION_MESH"),
        ("output_dir", 123, "EXECUTION_OUTPUT_DIR"),
        ("restart_option", 123, "EXECUTION_RESTART_OPTION"),
        ("solver", "solver\x00x", "SOLVER_INVALID"),
    ],
)
def test_invalid_execution_fields_are_reported(attribute, value, code) -> None:
    case = _configured_case()
    setattr(case.execution, attribute, value)
    assert code in _codes(case)


@pytest.mark.parametrize("name", ["pi\x01pe", "pi\ud800pe", "   "])
def test_invalid_case_name_is_reported(name) -> None:
    case = _configured_case()
    case.name = name
    assert "CASE_NAME" in _codes(case)


def test_boundary_name_with_control_character_is_reported() -> None:
    case = _configured_case()
    case.boundaries["inlet\x01"] = {"type": "wall"}
    assert "BOUNDARY_NAME" in _codes(case)


@pytest.mark.parametrize(
    "patches", [("inlet", "inlet"), ("inlet", ""), ("inlet", "bad\x01")]
)
def test_invalid_mesh_patches_are_reported(patches) -> None:
    case = _configured_case()
    case.set_boundary("inlet", type="wall")
    assert "MESH_SCHEMA" in _codes(case, _FakeMesh(10, patches))


def test_enable_preserves_configured_parameters() -> None:
    case = _configured_case()
    case.physics["incompressible"] = {"enabled": False, "density": 5}
    case.enable("incompressible")
    assert case.physics["incompressible"] == {"enabled": True, "density": 5}


@pytest.mark.parametrize("model", ["", "  ", 123, None])
def test_enable_rejects_invalid_model_name(model) -> None:
    with pytest.raises(ValueError, match="model name"):
        _configured_case().enable(model)


def test_enable_rejects_non_mapping_existing_definition() -> None:
    case = _configured_case()
    case.physics["energy"] = "yes"
    with pytest.raises(ValueError, match="must be a mapping"):
        case.enable("energy")


def test_as_dict_does_not_alias_case_sections() -> None:
    case = _configured_case()
    data = case.as_dict()
    data["physics"]["injected"] = {}
    data["numerics"]["cfl"] = 99
    data["materials"]["water"]["density"] = 1.0
    assert "injected" not in case.physics
    assert case.numerics["cfl"] == 1.0
    assert case.materials["water"]["density"] == 1000.0


def _run(case: Case, case_file=Path("case.cfdx.h5"), extra_args=None):
    with mock.patch.object(subprocess, "call", return_value=0) as call:
        rc = case.run(case_file, extra_args=extra_args)
    return rc, call.call_args[0][0]


def test_run_builds_expected_command() -> None:
    case = _configured_case()
    case.execution.mpi_ranks = 2
    rc, command = _run(case, extra_args=["--fast"])
    assert rc == 0
    assert command == [
        "mpiexec",
        "-n",
        "2",
        "cfdx_solver",
        "case.cfdx.h5",
        "--fast",
    ]


@pytest.mark.parametrize(
    "mutate",
    [
        lambda c: setattr(c.execution, "solver", 123),
        lambda c: setattr(c.execution, "solver", "   "),
        lambda c: setattr(c.execution, "solver", "s\x00x"),
        lambda c: setattr(c.execution, "mpi_ranks", "2"),
        lambda c: setattr(c.execution, "mpi_ranks", 2.5),
        lambda c: setattr(c.execution, "mpi_ranks", True),
        lambda c: setattr(c.execution, "mpi_ranks", 0),
        lambda c: setattr(c.execution, "mpi_ranks", -2),
        lambda c: setattr(c, "execution", None),
    ],
)
def test_run_rejects_invalid_execution_config(mutate) -> None:
    case = _configured_case()
    mutate(case)
    with (
        mock.patch.object(subprocess, "call") as call,
        pytest.raises(ValueError),
    ):
        case.run(Path("case.cfdx.h5"))
    call.assert_not_called()


@pytest.mark.parametrize("extra_args", ["--fast", [123], ["ok", None], 123])
def test_run_rejects_invalid_extra_args(extra_args) -> None:
    case = _configured_case()
    with (
        mock.patch.object(subprocess, "call") as call,
        pytest.raises(ValueError, match="extra_args"),
    ):
        case.run(Path("case.cfdx.h5"), extra_args=extra_args)
    call.assert_not_called()


@pytest.mark.parametrize("case_file", [None, 123, "", b"case.cfdx.h5"])
def test_run_rejects_invalid_case_file(case_file) -> None:
    case = _configured_case()
    with (
        mock.patch.object(subprocess, "call") as call,
        pytest.raises(ValueError, match="case_file"),
    ):
        case.run(case_file)
    call.assert_not_called()


class _IndexLike:
    """Integer-like value whose __index__ result is caller-controlled."""

    def __init__(self, result=None, error=None):
        self._result = result
        self._error = error

    def __index__(self):
        if self._error is not None:
            raise self._error
        return self._result


@pytest.mark.parametrize(
    "ranks",
    [
        _IndexLike(True),
        _IndexLike(3.5),
        _IndexLike("3"),
        _IndexLike(None),
        _IndexLike(error=RuntimeError("boom")),
    ],
)
def test_run_rejects_hostile_mpi_ranks_index(ranks) -> None:
    # A hostile __index__ must not reach the mpiexec argv ("-n 3.5")
    # or leak a raw TypeError/RuntimeError out of run().
    case = _configured_case()
    case.execution.mpi_ranks = ranks
    with (
        mock.patch.object(subprocess, "call") as call,
        pytest.raises(ValueError, match="mpi_ranks"),
    ):
        case.run(Path("case.cfdx.h5"))
    call.assert_not_called()


def test_run_accepts_integer_like_mpi_ranks() -> None:
    case = _configured_case()
    case.execution.mpi_ranks = _IndexLike(4)
    rc, command = _run(case)
    assert rc == 0
    assert command[:3] == ["mpiexec", "-n", "4"]


@pytest.mark.parametrize(
    "value",
    [
        _IndexLike(True),
        _IndexLike(3.5),
        _IndexLike("3"),
        _IndexLike(None),
        _IndexLike(error=RuntimeError("boom")),
    ],
)
def test_hostile_max_iterations_index_is_reported(value) -> None:
    case = _configured_case()
    case.numerics["max_iterations"] = value
    assert "MAX_ITERATIONS" in _codes(case)


def test_integer_like_max_iterations_validates() -> None:
    case = _configured_case()
    case.numerics["max_iterations"] = _IndexLike(500)
    assert "MAX_ITERATIONS" not in _codes(case)
