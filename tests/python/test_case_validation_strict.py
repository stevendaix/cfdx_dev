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


class _BadStr(str):
    def strip(self, *args):
        raise RuntimeError("strip")

    def __iter__(self):
        raise RuntimeError("iter")

    def encode(self, *args, **kwargs):
        raise RuntimeError("encode")

    def __contains__(self, item):
        raise RuntimeError("contains")


class _BadFloat(float):
    def __float__(self):
        raise RuntimeError("float")


class _BadInt(int):
    def __lt__(self, other):
        raise RuntimeError("lt")

    def __float__(self):
        raise RuntimeError("float")


class _BadDict(dict):
    def items(self):
        raise RuntimeError("items")

    def get(self, *args):
        raise RuntimeError("get")

    def __contains__(self, key):
        raise RuntimeError("contains")


class _BadList(list):
    def __iter__(self):
        raise RuntimeError("iter")


def test_hostile_subclasses_do_not_leak_out_of_validate_case() -> None:
    # Stored contents are what validation judges: hostile subclass hooks
    # must neither leak a raw RuntimeError nor change the verdict.
    case = _configured_case()
    case.name = _BadStr("pipe")
    case.execution.policy = _BadStr("policy")
    case.execution.mesh = _BadStr("mesh.h5")
    case.execution.solver = _BadStr("cfdx_solver")
    case.execution.mpi_ranks = _BadInt(2)
    case.numerics = _BadDict({"cfl": _BadFloat(1.0)})
    case.physics = _BadDict({"incompressible": _BadDict({"enabled": True})})
    case.materials = _BadDict(
        {
            _BadStr("water"): _BadDict(
                {
                    "density": _BadFloat(1000.0),
                    "dynamic_viscosity": 0.001,
                    "cp": 4180.0,
                    "conductivity": 0.6,
                }
            )
        }
    )
    case.boundaries = _BadDict({_BadStr("inlet"): _BadDict({"type": "wall"})})
    report = validate_case(case, _FakeMesh(_BadInt(10), _BadList([_BadStr("inlet")])))
    assert report.ok, report.diagnostics


@pytest.mark.parametrize("name", ["pi\u202epe", "pi\u2028pe", "pi\u200bpe"])
def test_format_characters_in_case_name_are_reported(name) -> None:
    case = _configured_case()
    case.name = name
    assert "CASE_NAME" in _codes(case)


def test_validation_report_rejects_non_diagnostic_entries() -> None:
    from cfdx.validation import ValidationReport

    with pytest.raises(TypeError, match="diagnostics"):
        ValidationReport("not diagnostics")
    with pytest.raises(TypeError, match="diagnostics"):
        ValidationReport((object(),))


class _BadHashStr(_BadStr):
    def __eq__(self, other):
        raise RuntimeError("eq")

    def __hash__(self):
        raise RuntimeError("hash")


def test_case_methods_do_not_leak_hostile_subclasses() -> None:
    # Stored contents are what the mutators judge: hostile subclass
    # hooks must neither leak a raw RuntimeError nor change the result.
    case = _configured_case()
    case.physics = _BadDict({"energy": _BadDict({"enabled": False, "density": 5})})
    case.enable(_BadHashStr("energy"))
    assert case.physics == {"energy": {"enabled": True, "density": 5}}

    case.numerics = _BadDict({"cfl": 1.0})
    case.set_numerics(scheme="upwind")
    assert case.numerics == {"cfl": 1.0, "scheme": "upwind"}

    case.boundaries = _BadDict()
    case.set_boundary(_BadHashStr("inlet"), _BadDict({"type": "wall"}))
    assert case.boundaries == {"inlet": {"type": "wall"}}

    case.probes = _BadList([Probe("p1", 0.0, 0.0, 0.0)])
    case.name = _BadStr("pipe")
    data = case.as_dict()
    assert data["name"] == "pipe" and type(data["name"]) is str
    assert data["probes"][0]["name"] == "p1"


@pytest.mark.parametrize("model", ["ener\u202egy", "ener\u2028gy", "ener\u200bgy"])
def test_enable_rejects_format_characters(model) -> None:
    with pytest.raises(ValueError, match="model name"):
        _configured_case().enable(model)


@pytest.mark.parametrize("name", ["", "  ", "in\u202elet", 123, None])
def test_set_boundary_rejects_invalid_name(name) -> None:
    with pytest.raises(ValueError, match="boundary name"):
        _configured_case().set_boundary(name, type="wall")


def test_case_mutators_reject_non_mapping_sections() -> None:
    case = _configured_case()
    case.numerics = "not a mapping"
    with pytest.raises(ValueError, match="numerics must be a mapping"):
        case.set_numerics(cfl=1.0)
    case.boundaries = None
    with pytest.raises(ValueError, match="boundaries must be a mapping"):
        case.set_boundary("inlet", type="wall")


def test_run_does_not_leak_hostile_subclasses() -> None:
    case = _configured_case()
    case.execution.solver = _BadStr("cfdx_solver")
    rc, command = _run(
        case,
        case_file=_BadStr("case.cfdx.h5"),
        extra_args=_BadList([_BadStr("--fast")]),
    )
    assert rc == 0
    assert command == ["cfdx_solver", "case.cfdx.h5", "--fast"]
    assert all(type(token) is str for token in command)


@pytest.mark.parametrize("solver", ["sol\nver", "sol\u202ever", "sol\u200bver"])
def test_run_rejects_format_characters_in_solver(solver) -> None:
    case = _configured_case()
    case.execution.solver = solver
    with (
        mock.patch.object(subprocess, "call") as call,
        pytest.raises(ValueError, match="solver"),
    ):
        case.run(Path("case.cfdx.h5"))
    call.assert_not_called()


def test_as_dict_does_not_leak_nested_hostile_containers() -> None:
    class _BadDeepcopyDict(_BadDict):
        def __deepcopy__(self, memo):
            raise RuntimeError("deepcopy")

    case = _configured_case()
    case.physics = {"energy": _BadDeepcopyDict({"enabled": True})}
    case.numerics = {"tags": _BadList(["a", "b"])}
    data = case.as_dict()
    assert data["physics"] == {"energy": {"enabled": True}}
    assert data["numerics"] == {"tags": ["a", "b"]}
    data["physics"]["energy"]["enabled"] = False
    assert dict.__getitem__(case.physics["energy"], "enabled") is True


class _HostileKey:
    """Non-text mapping key whose equality hook must never run.

    Inserted under a unique hash, then rehashed onto a real key:
    a colliding insertion would run __eq__ in the test itself, while
    a mutated hash is exactly how such a key reaches validate_case.
    """

    def __init__(self) -> None:
        self._hash = 0x5EED

    def __hash__(self) -> int:
        return self._hash

    def __eq__(self, other: object) -> bool:
        raise RuntimeError("hostile key equality")

    def arm(self, target: str) -> "_HostileKey":
        self._hash = hash(target)
        return self


def _insert_hostile(mapping: dict, target: str, value: object) -> None:
    key = _HostileKey()
    mapping[key] = value
    key.arm(target)


@pytest.mark.parametrize(
    "mutate",
    [
        lambda case: _insert_hostile(case.physics, "incompressible", {"enabled": True}),
        lambda case: _insert_hostile(case.materials["water"], "density", 1.0),
        lambda case: _insert_hostile(case.physics["incompressible"], "enabled", 1),
        lambda case: (
            case.physics.__setitem__(
                "initialization", {"mode": "uniform", "value": 1.0}
            )
            or _insert_hostile(case.physics["initialization"], "mode", 2)
        ),
        lambda case: _insert_hostile(case.numerics, "cfl", 1.0),
        lambda case: _insert_hostile(case.boundaries, "inlet", {"type": "wall"}),
    ],
)
def test_hostile_non_text_keys_fail_closed(mutate) -> None:
    case = _configured_case()
    mutate(case)
    report = validate_case(case, _FakeMesh(10, ("inlet",)))
    assert not report.ok


def test_huge_echoed_values_do_not_crash_validation() -> None:
    case = _configured_case()
    probe = Probe("p", 0.0, 0.0, 0.0)
    object.__setattr__(probe, "name", "x" * 100_000)
    case.probes.append(probe)
    case.boundaries["inlet"] = {"type": "inlet", "fields": ["f" * 100_000]}
    report = validate_case(case)
    assert {"PROBE_SCHEMA", "BOUNDARY_SCHEMA"} <= {d.code for d in report.errors}
    assert all(len(d.message) <= 4096 for d in report.diagnostics)


def test_hostile_attribute_access_fails_closed() -> None:
    case = _configured_case()

    class _HostileExecution:
        @property
        def mpi_ranks(self) -> int:
            raise RuntimeError("hostile mpi_ranks")

    case.execution = _HostileExecution()  # type: ignore[assignment]
    assert "MPI_RANKS" in _codes(case)

    class _HostilePatch:
        @property
        def name(self) -> str:
            raise RuntimeError("hostile patch name")

    assert "MESH_SCHEMA" in _codes(
        _configured_case(), _FakeMesh(10, (_HostilePatch(),))
    )

    class _HostileMesh:
        @property
        def n_cells(self) -> int:
            raise RuntimeError("hostile n_cells")

        patches = ()

    assert "EMPTY_MESH" in _codes(_configured_case(), _HostileMesh())


def test_diagnostics_are_bounded() -> None:
    case = _configured_case()
    for index in range(5000):
        case.physics[f"model{index}"] = {"enabled": True}
    report = validate_case(case)
    assert len(report.diagnostics) <= 4096
    assert report.diagnostics[-1].code == "DIAGNOSTICS_TRUNCATED"
    assert not report.ok


@pytest.mark.parametrize(
    ("mutate", "code"),
    [
        (lambda case: setattr(case, "name", "n" * 100_000), "CASE_NAME"),
        (
            lambda case: case.boundaries.__setitem__("b" * 100_000, {"type": "wall"}),
            "BOUNDARY_NAME",
        ),
        (
            lambda case: setattr(case.execution, "solver", "s" * 100_000),
            "SOLVER_INVALID",
        ),
    ],
)
def test_oversized_text_is_reported(mutate, code) -> None:
    case = _configured_case()
    mutate(case)
    assert code in _codes(case)
