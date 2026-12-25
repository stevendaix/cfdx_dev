"""Confirmed-error regressions for the HDF5 writer and OpenFOAM reader.

The writer used to truncate the output file before validating anything,
write a native ``cfdx_csr`` dict verbatim (lying counts, backwards
offsets, out-of-range owners), coerce bool/string/complex/masked data,
drop a cell from non-manifold faces, and silently lose boundary patch
assignments. The reader crashed on any non-``latest`` time in
``read_openfoam_time_fields``, let field names escape the time directory,
picked between duplicate time directories by iteration order, kept the
last of duplicate dictionary keys, and crashed ``inspect_openfoam_case``
on huge integers / deep nesting instead of skipping the malformed field.
"""

from __future__ import annotations

import h5py
import numpy as np
import pytest
from cfdx.io.hdf5_writer import (
    _boundary_patch_metadata,
    _meshio_to_cfdx,
    write_case_cfdx_h5,
)
from cfdx.io.interfaces import ConversionResult
from cfdx.io.openfoam_case_reader import (
    inspect_openfoam_case,
    read_openfoam_dictionaries,
    read_openfoam_field,
    read_openfoam_time_fields,
)
from cfdx.io.schema import SourceInfo

_POINTS = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])


def _result(**kwargs) -> ConversionResult:
    result = ConversionResult(source=SourceInfo(solver="Test"))
    for key, value in kwargs.items():
        setattr(result, key, value)
    return result


def _csr(**overrides) -> dict:
    csr = {
        "points": _POINTS,
        "face_vertices": np.array(
            [0, 1, 2, 0, 3, 2, 0, 1, 3, 1, 2, 3], dtype=np.uint64
        ),
        "face_offsets": np.array([0, 3, 6, 9, 12], dtype=np.uint64),
        "owner": np.zeros(4, dtype=np.uint64),
        "neighbour": np.full(4, -1, dtype=np.int64),
        "cell_faces": np.array([0, 1, 2, 3], dtype=np.uint64),
        "cell_offsets": np.array([0, 4], dtype=np.uint64),
        "n_points": 4,
        "n_faces": 4,
        "n_cells": 1,
    }
    csr.update(overrides)
    return csr


# --------------------------------------------------------------------------
# HDF5 writer: mesh conversion
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    "mesh",
    [
        {"points": _POINTS, "cells": {"tetra": [[True, 1, 2, 3]]}},
        {"points": _POINTS, "cells": {"tetra": [["0", "1", "2", "3"]]}},
        {"points": _POINTS + 5j, "cells": {"tetra": [[0, 1, 2, 3]]}},
        {
            "points": np.ma.masked_array(_POINTS, mask=[[1, 0, 0]] * 4),
            "cells": {"tetra": [[0, 1, 2, 3]]},
        },
        {"points": _POINTS, "cells": [["tetra", [[0, 1, 2, 3]]]]},
        {"points": _POINTS, "cells": {"tetra": [[0, 1, 2, 3], [3, 2, 1, 0]]}},
    ],
)
def test_meshio_rejects_coerced_or_duplicate_data(mesh):
    with pytest.raises(ValueError):
        _meshio_to_cfdx(mesh)


def test_non_manifold_face_rejected_instead_of_dropping_a_cell():
    points = np.vstack([_POINTS, [[0.2, 0.2, -1.0], [0.3, 0.3, 2.0]]])
    mesh = {
        "points": points,
        "cells": {"tetra": [[0, 1, 2, 3], [0, 2, 1, 4], [0, 1, 2, 5]]},
    }
    with pytest.raises(ValueError, match="non-manifold"):
        _meshio_to_cfdx(mesh)


@pytest.mark.parametrize(
    "assignment",
    [
        "inlet",
        ["inlet"],
        [{"name": "inlet", "faces": [[True, 1, 2]]}],
        [{"name": "inlet", "faces": [[0, 1, 99]]}],
        [{"name": "inlet", "faces": []}],
        [{"name": "in\ud800let", "faces": [[0, 1, 2]]}],
        [{"name": "inlet", "faces": [[0, 1, 2, 3]]}],  # not a tetra face
        [
            {"name": "inlet", "type": "inlet", "faces": [[0, 1, 2]]},
            {"name": "outlet", "type": "outlet", "faces": [[0, 1, 2]]},
        ],
    ],
)
def test_meshio_boundary_assignment_validated(assignment):
    mesh = {
        "points": _POINTS,
        "cells": {"tetra": [[0, 1, 2, 3]]},
        "boundary_patch_assignment": assignment,
    }
    with pytest.raises(ValueError):
        _meshio_to_cfdx(mesh)


@pytest.mark.parametrize(
    "assignment",
    [
        [{"name": "a", "face_ids": [2]}],  # internal face
        [{"name": "a", "face_ids": [99]}],
        [{"name": "a", "face_ids": [-1]}],
        [{"name": "a", "face_ids": [True]}],
        [{"name": "a", "face_ids": []}],
        [{"name": "a", "type": None, "face_ids": [0]}],
        [{"name": "a", "face_ids": [0]}, {"name": "b", "face_ids": [0]}],
        [
            {"name": "a", "type": "inlet", "face_ids": [0]},
            {"name": "a", "type": "outlet", "face_ids": [1]},
        ],
    ],
)
def test_patch_face_ids_validated(assignment):
    mesh = {
        "neighbour": np.array([-1, -1, 0]),
        "boundary_patch_assignment": assignment,
    }
    with pytest.raises(ValueError):
        _boundary_patch_metadata(mesh)


def test_unknown_patch_type_is_not_silently_a_wall():
    mesh = {
        "neighbour": np.array([-1]),
        "boundary_patch_assignment": [
            {"name": "a", "type": "mappedPatch", "face_ids": [0]}
        ],
    }
    metadata, _, _ = _boundary_patch_metadata(mesh)
    # Type code 7 is "unknown"; 0 would be wall.
    assert metadata == "a:0:1:7"


# --------------------------------------------------------------------------
# HDF5 writer: whole-file validation before opening the output
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    "overrides",
    [
        {"owner": np.array([0, 0, 0, 99], dtype=np.uint64)},
        {"neighbour": np.array([-5, -1, -1, -1], dtype=np.int64)},
        {"neighbour": np.array([0, -1, -1, -1], dtype=np.int64)},
        {"face_offsets": np.array([0, 6, 3, 9, 12], dtype=np.uint64)},
        {"cell_offsets": np.array([0, 3], dtype=np.uint64)},
        {"n_faces": 999},
        {"points": np.array([[np.nan, 0.0, 0.0]])},
        {"face_vertices": np.array([0, 1, 99] + [0] * 9, dtype=np.uint64)},
        {"owner": np.array([0.0, 0.0, 0.0, 0.5])},
        {"cell_faces": np.array([0, 1, 2, 2], dtype=np.uint64)},
    ],
)
def test_native_csr_validated_before_writing(tmp_path, overrides):
    out = tmp_path / "case.cfdx.h5"
    out.write_bytes(b"PREVIOUS-GOOD")
    result = _result(mesh={"points": _POINTS, "cfdx_csr": _csr(**overrides)})
    with pytest.raises(ValueError):
        write_case_cfdx_h5(result, out)
    assert out.read_bytes() == b"PREVIOUS-GOOD"


def test_native_csr_without_counts_or_top_level_points_written(tmp_path):
    csr = _csr()
    for key in ("n_points", "n_faces", "n_cells"):
        del csr[key]
    out = tmp_path / "case.cfdx.h5"
    write_case_cfdx_h5(_result(mesh={"cfdx_csr": csr}), out)
    with h5py.File(out) as f:
        assert f.attrs["n_faces"] == "4"
        assert f["owner"][:].tolist() == [0, 0, 0, 0]


@pytest.mark.parametrize(
    "result",
    [
        _result(scalar_fields=[("a/b", np.array([1.0]))]),
        _result(scalar_fields=[("p", np.array([1.0])), ("p", np.array([2.0]))]),
        _result(scalar_fields=[("p", np.array([np.nan]))]),
        _result(scalar_fields=[("p", np.array([True, False]))]),
        _result(scalar_fields=[("p", np.ones((2, 3)))]),
        _result(vec_fields=[("U", np.ones((2, 3, 4)))]),
        _result(vec_fields=[("U", np.ones(6))]),
        _result(mesh={"cells": {"tetra": [[0, 1, 2, 3]]}}),
    ],
)
def test_malformed_result_does_not_truncate_existing_file(tmp_path, result):
    out = tmp_path / "case.cfdx.h5"
    out.write_bytes(b"PREVIOUS-GOOD")
    with pytest.raises(ValueError):
        write_case_cfdx_h5(result, out)
    assert out.read_bytes() == b"PREVIOUS-GOOD"


def test_malformed_field_entries_rejected_at_assignment():
    # interfaces validation now rejects these before the writer sees them.
    with pytest.raises((TypeError, ValueError)):
        _result(scalar_fields=["p"])
    with pytest.raises((TypeError, ValueError)):
        _result(gap_report=object())
    with pytest.raises((TypeError, ValueError)):
        _result(available_fields={1: ["p"]})
    with pytest.raises((TypeError, ValueError)):
        _result(available_fields={"scalar": ["p\ud800"]})


def test_surrogate_source_rejected_before_writing(tmp_path):
    out = tmp_path / "case.cfdx.h5"
    out.write_bytes(b"PREVIOUS-GOOD")
    result = _result()
    # Schema assignment validation rejects the surrogate before writing.
    with pytest.raises(ValueError):
        result.source.solver = "X\ud800"
    assert out.read_bytes() == b"PREVIOUS-GOOD"


def test_valid_fields_still_written(tmp_path):
    out = tmp_path / "case.cfdx.h5"
    result = _result(
        mesh={"points": _POINTS, "cells": {"tetra": [[0, 1, 2, 3]]}},
        scalar_fields=[("p", np.array([101325.0]))],
        vec_fields=[("U", np.array([[1.0, 0.0, 0.0]]))],
    )
    write_case_cfdx_h5(result, out)
    with h5py.File(out) as f:
        assert f["fields/scalar/p"][:].tolist() == [101325.0]
        assert f["fields/vector/U"][:].tolist() == [[1.0, 0.0, 0.0]]
        assert f.attrs["n_cells"] == "1"


# --------------------------------------------------------------------------
# OpenFOAM reader
# --------------------------------------------------------------------------

_FIELD = """FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0];
internalField uniform 1.5;
boundaryField { inlet { type fixedValue; value uniform 2; } }
"""


def _case(tmp_path, times=("0", "1")):
    (tmp_path / "system").mkdir(exist_ok=True)
    (tmp_path / "system" / "controlDict").write_text("application simpleFoam;\n")
    for time in times:
        directory = tmp_path / time
        directory.mkdir(exist_ok=True)
        (directory / "p").write_text(_FIELD)
    return tmp_path


def test_read_time_fields_accepts_explicit_time(tmp_path):
    # Regression: any non-"latest" time crashed with a bare TypeError.
    fields = read_openfoam_time_fields(_case(tmp_path), "0", cell_count=2)
    assert fields["p"]["time"] == 0.0
    assert fields["p"]["internal"].tolist() == [1.5, 1.5]


@pytest.mark.parametrize("field_name", ["../1/p", "/etc/passwd", "", "..", 123])
def test_field_name_cannot_escape_time_directory(tmp_path, field_name):
    with pytest.raises(ValueError):
        read_openfoam_field(_case(tmp_path), "0", field_name)


@pytest.mark.parametrize("time", [True, "nan", "inf", "1_0", " 1", 1j, float("nan")])
def test_time_argument_validated(tmp_path, time):
    with pytest.raises((TypeError, ValueError)):
        read_openfoam_field(_case(tmp_path), time, "p")


def test_duplicate_time_directories_are_ambiguous(tmp_path):
    case = _case(tmp_path, times=("1", "1.0"))
    with pytest.raises(ValueError, match="Ambiguous"):
        read_openfoam_field(case, 1, "p")
    with pytest.raises(ValueError, match="Ambiguous"):
        read_openfoam_time_fields(case, "latest")


def test_non_decimal_time_directories_ignored(tmp_path):
    case = _case(tmp_path, times=("0", "nan", "1_0", "١"))
    assert [t.name for t in inspect_openfoam_case(case).times] == ["0"]


@pytest.mark.parametrize("cell_count", [True, -1, 1.5, "2"])
def test_cell_count_validated(tmp_path, cell_count):
    with pytest.raises((TypeError, ValueError)):
        read_openfoam_time_fields(_case(tmp_path), "latest", cell_count=cell_count)


@pytest.mark.parametrize(
    "text",
    [
        _FIELD.replace("[0 2 -2 0 0 0 0]", "[0 2]"),
        _FIELD.replace("uniform 1.5", "uniform " + "1" + "0" * 400),
        _FIELD.replace("internalField", "dimensions [1 0 0 0 0 0 0];\ninternalField"),
        _FIELD.replace(
            "inlet { type fixedValue; value uniform 2; }",
            "inlet { type fixedValue; } inlet { type zeroGradient; }",
        ),
        _FIELD.replace(
            "boundaryField { inlet { type fixedValue; value uniform 2; } }",
            "boundaryField fixedValue;",
        ),
        _FIELD.replace("class volScalarField", "class 123"),
        _FIELD.replace("format ascii", 'format "binary"'),
        _FIELD.replace("uniform 1.5", "uniform " + "(" * 200 + "1" + ")" * 200),
        "FoamFile version 2.0;\n" + _FIELD.split("\n", 1)[1],
    ],
)
def test_malformed_field_files_rejected_cleanly(tmp_path, text):
    case = _case(tmp_path, times=("0",))
    (case / "0" / "p").write_text(text)
    with pytest.raises(ValueError):
        read_openfoam_field(case, "0", "p")


def test_inspect_skips_malformed_field_instead_of_crashing(tmp_path):
    case = _case(tmp_path, times=("0",))
    (case / "0" / "q").write_text(
        _FIELD.replace("uniform 1.5", "uniform " + "1" + "0" * 400)
    )
    summary = inspect_openfoam_case(case)
    assert [f.name for f in summary.times[0].fields] == ["p"]


@pytest.mark.parametrize(
    "control",
    [
        "application 123;\n",
        "application (a b);\n",
        "application simpleFoam; application pisoFoam;\n",
        'application "unterminated;\n',
        "FoamFile version 2.0;\napplication simpleFoam;\n",
    ],
)
def test_malformed_control_dict_rejected_cleanly(tmp_path, control):
    case = _case(tmp_path, times=("0",))
    (case / "system" / "controlDict").write_text(control)
    with pytest.raises(ValueError):
        inspect_openfoam_case(case)


def test_quoted_escapes_are_unescaped(tmp_path):
    case = _case(tmp_path, times=("0",))
    (case / "system" / "controlDict").write_text('application "simple\\"Foam";\n')
    dictionaries = read_openfoam_dictionaries(case)
    assert dictionaries["system/controlDict"]["application"] == 'simple"Foam'


def test_case_path_type_validated(tmp_path):
    with pytest.raises(TypeError):
        inspect_openfoam_case(123)
