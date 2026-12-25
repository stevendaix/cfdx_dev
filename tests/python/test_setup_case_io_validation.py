"""Regression tests for setup contracts and case persistence validation."""

from __future__ import annotations

import json
from pathlib import Path

import h5py
import numpy as np
import pytest
from cfdx.case import Case
from cfdx.case_io import (
    read_case,
    save_case,
    save_case_with_dat,
    validate_case_bundle,
)
from cfdx.physics_setup import default_parameters, physics_spec
from cfdx.session import CFDXSession
from cfdx.setup_model import (
    MeshSelection,
    Parameter,
    ParameterType,
    SetupDiagnostic,
    typed_parameter,
)
from cfdx.setup_schema import (
    SetupDomain,
    SetupField,
    SetupSchema,
    build_setup_schema,
)


def test_physics_field_defaults_are_not_the_last_field_default() -> None:
    case = Case()
    case.enable("incompressible")
    schema = build_setup_schema(case)
    case.physics["incompressible"] = {"enabled": True}
    values = {field.key: field.value(case) for field in schema.domain("physics").fields}
    assert values["physics.incompressible.density"] == 1.0
    assert values["physics.incompressible.kinematic_viscosity"] == 0.001
    assert values["physics.incompressible.algorithm"] == "SIMPLE"


def test_present_physics_model_without_enabled_flag_is_enabled() -> None:
    case = Case()
    case.physics["incompressible"] = {}
    assert build_setup_schema(case).domain("physics").fields
    case.physics["incompressible"] = {"enabled": "false"}
    with pytest.raises(ValueError, match="enabled must be bool"):
        build_setup_schema(case)


def test_parameter_contract_metadata_is_strict() -> None:
    with pytest.raises(ValueError, match="kind"):
        Parameter("x", 1, "integer")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="choices must be a tuple"):
        Parameter("x", "ab", ParameterType.STRING, choices="abc")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="does not match"):
        Parameter("x", 1, ParameterType.INTEGER, choices=(True,))
    with pytest.raises(ValueError, match="expected finite real"):
        Parameter("x", 10**400, ParameterType.REAL).validate()
    with pytest.raises(ValueError, match="validator returned"):
        Parameter(
            "x",
            1,
            ParameterType.INTEGER,
            validator=lambda value: 42,  # type: ignore[return-value]
        ).validate()
    with pytest.raises(ValueError):
        typed_parameter("x", "a", choices=["a"])  # type: ignore[arg-type]


def test_mesh_selection_and_diagnostic_are_strict() -> None:
    for index in (True, 1.5, "3", -1):
        with pytest.raises(ValueError, match="index"):
            MeshSelection("face", index)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="kind"):
        MeshSelection(["face"], 0)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="stable_id"):
        MeshSelection("face", 0, stable_id="a\x00b")
    with pytest.raises(ValueError, match="severity"):
        SetupDiagnostic(["error"], "X", "msg")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="code"):
        SetupDiagnostic("error", 3, "msg")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="path"):
        SetupDiagnostic("error", "X", "msg", path=3)  # type: ignore[arg-type]


def test_setup_schema_structure_is_strict() -> None:
    with pytest.raises(ValueError):
        SetupField("", "Label", ParameterType.REAL, lambda case: 1.0)
    with pytest.raises(ValueError, match="reader"):
        SetupField("k", "Label", ParameterType.REAL, None)  # type: ignore[arg-type]
    field = SetupField("k", "Label", ParameterType.REAL, lambda case: 1.0)
    with pytest.raises(ValueError, match="duplicate"):
        SetupSchema((SetupDomain("a", "A", (field,)), SetupDomain("a", "B", ())))
    with pytest.raises(ValueError, match="requires a Case"):
        build_setup_schema(None)  # type: ignore[arg-type]
    case = Case()
    case.boundaries = {1: {"type": "inlet"}}  # type: ignore[dict-item]
    with pytest.raises(ValueError, match="boundary name"):
        build_setup_schema(case)
    case = Case()
    case.numerics = {"cfl": "fast"}
    with pytest.raises(ValueError, match="expected finite real"):
        build_setup_schema(case).field("numerics.cfl").value(case)


def test_turbulence_default_parameters_all_validate() -> None:
    for parameter in default_parameters(physics_spec("turbulence")):
        parameter.validate()
    model = default_parameters(physics_spec("turbulence"))[0]
    assert model.choices == ("LAMINAR",)


def test_failed_save_preserves_previous_case(tmp_path: Path) -> None:
    path = tmp_path / "case.cfdx.h5"
    save_case(CFDXSession(case=Case(name="orig")), path)
    broken = CFDXSession(case=Case(name="orig"))
    broken.case.physics = {"x": {1, 2}}
    with pytest.raises(ValueError, match="unsupported value"):
        save_case(broken, path)
    assert read_case(path).case.name == "orig"

    invalid_revision = CFDXSession(case=Case())
    invalid_revision.case_revision = True  # type: ignore[assignment]
    other = tmp_path / "other.cfdx.h5"
    with pytest.raises(ValueError, match="case_revision"):
        save_case(invalid_revision, other)
    assert not other.exists()


def test_save_preserves_native_attribute_types(tmp_path: Path) -> None:
    path = tmp_path / "native.cfdx.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs["dimension"] = "3"
        h5.attrs["endian"] = "native"
        h5.create_dataset("points", data=[1.0])
    save_case(CFDXSession(case=Case()), path)
    with h5py.File(path) as h5:
        assert h5.attrs["dimension"] == "3"
        assert h5.attrs["endian"] == "native"
        assert "points" in h5


def test_read_rejects_duplicate_keys_and_nan(tmp_path: Path) -> None:
    path = tmp_path / "case.cfdx.h5"
    save_case(CFDXSession(case=Case(name="first")), path)
    with h5py.File(path, "a") as h5:
        raw = h5["case/config"][()]
        text = raw.decode() if isinstance(raw, bytes) else raw
        data = json.loads(text)
        data["numerics"] = {"cfl": float("nan")}
        crafted = json.dumps(data)[:-1] + ',"name":"second"}'
        del h5["case/config"]
        h5["case"].create_dataset("config", data=crafted)
    with pytest.raises(ValueError, match="invalid CFDX"):
        read_case(path)


def test_validate_bundle_rejects_empty_group_mesh(tmp_path: Path) -> None:
    path = tmp_path / "bundle.cfdx.h5"
    save_case(CFDXSession(case=Case()), path)
    with h5py.File(path, "a") as h5:
        for name in (
            "points",
            "face_vertices",
            "face_offsets",
            "owner",
            "neighbour",
            "cell_faces",
            "cell_offsets",
        ):
            h5.create_group(name)
        h5.create_group("fields").create_group("values")
    with pytest.raises(ValueError, match="mesh data is missing"):
        validate_case_bundle(path)


def test_save_with_bad_dat_leaves_no_case(tmp_path: Path) -> None:
    dat = tmp_path / "bad.dat.h5"
    dat.write_bytes(b"not hdf5")
    path = tmp_path / "case.cfdx.h5"
    with pytest.raises(ValueError):
        save_case_with_dat(CFDXSession(case=Case()), path, dat)
    assert not path.exists()
    with pytest.raises(ValueError, match="must not be the case"):
        save_case_with_dat(CFDXSession(case=Case()), path, path)


def test_cell_ids_must_be_integer_dataset(tmp_path: Path) -> None:
    from cfdx.case_io import _read_case_cell_ids

    path = tmp_path / "ids.cfdx.h5"
    with h5py.File(path, "w") as h5:
        h5.create_dataset("cell_ids", data=np.array([1.9, 2.1]))
    with pytest.raises(ValueError, match="integer dataset"):
        _read_case_cell_ids(path)
    with h5py.File(path, "w") as h5:
        h5.create_dataset("cell_ids", data=["0"])
    with pytest.raises(ValueError, match="integer dataset"):
        _read_case_cell_ids(path)
    with h5py.File(path, "w") as h5:
        h5.create_dataset("cell_ids", data=np.array([5, 3], dtype="u8"))
    assert _read_case_cell_ids(path) == (5, 3)
