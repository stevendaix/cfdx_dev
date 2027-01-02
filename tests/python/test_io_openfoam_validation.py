"""OpenFOAM adapter hardening: exact types, bounded clean paths and
reads, fail-closed scans, no stale/aliased results, clean errors.

Mirrors the neighbouring io adapter passes (starccm/saturne): a hostile
or corrupted case must surface as a clean TypeError/ValueError at the
call site or as a gap-report finding, never as a raw ValidationError,
AttributeError, OverflowError, a blocked FIFO open, or silently coerced
data (bytes paths, bool/string field values, uniform vectors read as
scalars).
"""

from __future__ import annotations

import os
import signal

import cfdx.io.adapters.openfoam as openfoam_module
import cfdx.io.openfoam_case_reader as reader
import numpy as np
import pytest
from cfdx.io.adapters.openfoam import OpenFOAMAdapter
from cfdx.io.interfaces import ConversionResult
from cfdx.io.mapping_rules import MappingRules
from cfdx.io.schema import SourceInfo

_BOUNDARY = "1\n(walls { type wall; nFaces 4; startFace 0; })\n"
_FIELD = "FoamFile { class volScalarField; }\ninternalField uniform 3;\n"


def _case(tmp_path, name="case", boundary=_BOUNDARY, zero=None):
    case = tmp_path / name
    poly = case / "constant" / "polyMesh"
    poly.mkdir(parents=True)
    (poly / "points").write_text(
        "8\n((0 0 0)(1 0 0)(1 1 0)(0 1 0)(0 0 1)(1 0 1)(1 1 1)(0 1 1))\n",
        encoding="utf-8",
    )
    (poly / "faces").write_text(
        "4\n(4(0 3 2 1) 4(4 5 6 7) 4(0 1 5 4) 4(2 3 7 6))\n", encoding="utf-8"
    )
    (poly / "owner").write_text("4\n(0 0 0 0)\n", encoding="utf-8")
    (poly / "neighbour").write_text("0\n()\n", encoding="utf-8")
    if boundary is not None:
        (poly / "boundary").write_text(boundary, encoding="utf-8")
    if zero:
        zero_dir = case / "0"
        zero_dir.mkdir()
        for filename, content in zero.items():
            (zero_dir / filename).write_text(content, encoding="utf-8")
    return case


def _result():
    return ConversionResult(source=SourceInfo())


class _EvilStr(str):
    pass


class _HostilePath(os.PathLike):
    def __fspath__(self):
        raise RuntimeError("hostile __fspath__")


# ------------------------------------------------------------------ rules


def test_rules_exact_type_only():
    for bad in (0, "", object(), []):
        with pytest.raises(TypeError):
            OpenFOAMAdapter(rules=bad)
    subclass = type("RulesSubclass", (MappingRules,), {})
    with pytest.raises(TypeError):
        OpenFOAMAdapter(rules=subclass())
    assert OpenFOAMAdapter(rules=MappingRules.load_default()).rules is not None


def test_rules_replaced_after_construction_rechecked(tmp_path):
    adapter = OpenFOAMAdapter()
    adapter.rules = object()
    with pytest.raises(TypeError):
        adapter.convert(str(_case(tmp_path)), _result())


# ------------------------------------------------------------- path / args

_BAD_PATHS = [
    123,
    True,
    None,
    b"/tmp/case",
    _EvilStr("/tmp/case"),
    _HostilePath(),
    object(),
]
_UNCLEAN_PATHS = ["", "   ", "x" * 5000, "/tmp/bad\x01case", "/tmp/bad\ud800case"]


@pytest.mark.parametrize("bad", _BAD_PATHS)
def test_detect_convert_import_reject_wrong_path_types(tmp_path, bad):
    case = _case(tmp_path)
    adapter = OpenFOAMAdapter()
    with pytest.raises(TypeError):
        adapter.detect_source(bad, SourceInfo())
    with pytest.raises(TypeError):
        adapter.convert(bad, _result())
    with pytest.raises(TypeError):
        adapter.import_results(bad, _result())
    assert adapter.detect_source(str(case), SourceInfo())


@pytest.mark.parametrize("bad", _UNCLEAN_PATHS)
def test_detect_convert_import_reject_unclean_paths(bad):
    adapter = OpenFOAMAdapter()
    with pytest.raises(ValueError):
        adapter.detect_source(bad, SourceInfo())
    with pytest.raises(ValueError):
        adapter.convert(bad, _result())
    with pytest.raises(ValueError):
        adapter.import_results(bad, _result())


def test_info_and_result_exact_type_only(tmp_path):
    case = _case(tmp_path)
    adapter = OpenFOAMAdapter()
    info_subclass = type("InfoSubclass", (SourceInfo,), {})
    result_subclass = type("ResultSubclass", (ConversionResult,), {})
    for bad_info in (object(), None, info_subclass()):
        with pytest.raises(TypeError):
            adapter.detect_source(str(case), bad_info)
    for bad_result in (object(), None, result_subclass(source=SourceInfo())):
        with pytest.raises(TypeError):
            adapter.convert(str(case), bad_result)
        with pytest.raises(TypeError):
            adapter.import_results(str(case), bad_result)


def test_control_character_case_directory_is_clean_error(tmp_path):
    case = _case(tmp_path, "bad\x01case")
    adapter = OpenFOAMAdapter()
    with pytest.raises(ValueError):
        adapter.detect_source(str(case), SourceInfo())
    with pytest.raises(ValueError):
        adapter.convert(str(case), _result())


def test_map_patch_bc_exact_text():
    adapter = OpenFOAMAdapter()
    for bad in (None, 123, b"wall", _EvilStr("wall")):
        with pytest.raises(TypeError):
            adapter._map_patch_bc(bad)
    with pytest.raises(ValueError):
        adapter._map_patch_bc("x" * 5000)


# --------------------------------------------------------- stale / aliasing


def test_convert_never_keeps_stale_result_state(tmp_path):
    case = _case(tmp_path)
    result = _result()
    result.scalar_fields = [("old", np.array([9.0]))]
    result.vec_fields = [("oldv", np.zeros((1, 3)))]
    result.available_fields = {"9": ["old"]}
    result.field_data_source = "old"
    assert OpenFOAMAdapter().convert(str(case), result)
    assert result.scalar_fields == []
    assert result.vec_fields == []
    assert result.available_fields == {}
    assert result.field_data_source == ""

    failed = _result()
    failed.scalar_fields = [("old", np.array([9.0]))]
    failed.mesh = {"points": np.zeros((1, 3))}
    assert not OpenFOAMAdapter().convert(str(tmp_path / "missing"), failed)
    assert failed.scalar_fields == []
    assert failed.mesh is None
    assert failed.setup is None


def test_convert_does_not_mutate_caller_source_or_alias_points(tmp_path):
    case = _case(tmp_path)
    source = SourceInfo()
    result = ConversionResult(source=source)
    adapter = OpenFOAMAdapter()
    assert adapter.convert(str(case), result)
    assert result.source is not source
    assert source.solver == ""
    points = result.mesh["points"]
    csr_points = result.mesh["cfdx_csr"]["points"]
    assert points is not csr_points
    points[0, 0] = 999.0
    assert csr_points[0, 0] == 0.0
    assert adapter._mesh_points[0, 0] == 0.0


def test_full_gap_report_never_crashes_adapter(tmp_path):
    result = _result()
    result.gap_report.supported("a", "b", "c")
    result.gap_report._findings = [result.gap_report._findings[0]] * 100_000
    assert not OpenFOAMAdapter().convert(str(tmp_path / "missing"), result)
    assert not OpenFOAMAdapter().import_results(str(tmp_path / "missing"), result)


# ------------------------------------------------------------ bounded reads


def test_fifo_mesh_file_does_not_block(tmp_path):
    case = _case(tmp_path)
    points = case / "constant" / "polyMesh" / "points"
    points.unlink()
    os.mkfifo(points)

    def _timeout(signum, frame):
        raise AssertionError("convert blocked opening a FIFO")

    previous = signal.signal(signal.SIGALRM, _timeout)
    signal.setitimer(signal.ITIMER_REAL, 10)
    try:
        result = _result()
        assert not OpenFOAMAdapter().convert(str(case), result)
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)
    assert "points" in result.gap_report.findings[0].detail


def test_oversized_mesh_file_rejected(tmp_path, monkeypatch):
    monkeypatch.setattr(openfoam_module, "_MAX_MESH_FILE_BYTES", 16)
    result = _result()
    assert not OpenFOAMAdapter().convert(str(_case(tmp_path)), result)
    assert "exceeds" in result.gap_report.findings[0].detail


def test_long_patch_name_is_gap_not_validation_error(tmp_path):
    case = _case(
        tmp_path,
        boundary="1\n(" + "a" * 5000 + " { type wall; nFaces 4; startFace 0; })\n",
    )
    result = _result()
    assert not OpenFOAMAdapter().convert(str(case), result)
    assert result.gap_report.findings


def test_patch_count_capped(tmp_path, monkeypatch):
    monkeypatch.setattr(openfoam_module, "_MAX_ITEMS", 1)
    boundary = (
        "2\n(a { type wall; nFaces 2; startFace 0; } "
        "b { type wall; nFaces 2; startFace 2; })\n"
    )
    result = _result()
    assert not OpenFOAMAdapter().convert(
        str(_case(tmp_path, boundary=boundary)), result
    )


def test_point_elements_capped(tmp_path, monkeypatch):
    monkeypatch.setattr(openfoam_module, "_MAX_POINT_ELEMENTS", 10)
    result = _result()
    assert not OpenFOAMAdapter().convert(str(_case(tmp_path)), result)


def test_trailing_junk_after_mesh_list_rejected(tmp_path):
    case = _case(tmp_path)
    owner = case / "constant" / "polyMesh" / "owner"
    owner.write_text("4\n(0 0 0 0) (9 9 9)\n", encoding="utf-8")
    assert not OpenFOAMAdapter().convert(str(case), _result())


def test_underscore_numbers_rejected(tmp_path):
    case = _case(tmp_path, zero={"p": _FIELD.replace("uniform 3", "uniform 1_0")})
    result = _result()
    assert OpenFOAMAdapter().convert(str(case), result)
    assert result.scalar_fields == []

    case = _case(tmp_path, "points_underscore")
    points = case / "constant" / "polyMesh" / "points"
    points.write_text(
        "8\n((0 0 0)(1_0 0 0)(1 1 0)(0 1 0)(0 0 1)(1 0 1)(1 1 1)(0 1 1))\n",
        encoding="utf-8",
    )
    assert not OpenFOAMAdapter().convert(str(case), _result())


def test_huge_declared_count_is_bounded_error(tmp_path):
    case = _case(tmp_path)
    owner = case / "constant" / "polyMesh" / "owner"
    owner.write_text("9" * 5000 + "\n(0 0 0 0)\n", encoding="utf-8")
    result = _result()
    assert not OpenFOAMAdapter().convert(str(case), result)
    detail = result.gap_report.findings[0].detail
    assert len(detail) <= 4096
    assert "9" * 100 not in detail


# ------------------------------------------------------------------- fields


def test_uniform_vector_is_not_a_scalar_field(tmp_path):
    case = _case(
        tmp_path,
        zero={
            "p": "FoamFile { class volScalarField; }\ninternalField uniform (1 2 3);\n"
        },
    )
    owner = case / "constant" / "polyMesh" / "owner"
    owner.write_text("4\n(0 1 2 0)\n", encoding="utf-8")
    result = _result()
    assert OpenFOAMAdapter().convert(str(case), result)
    assert result.scalar_fields == []


def test_zero_dir_control_filename_and_entry_cap(tmp_path, monkeypatch):
    case = _case(tmp_path, zero={"bad\x01name": _FIELD, "p": _FIELD})
    result = _result()
    assert OpenFOAMAdapter().convert(str(case), result)
    assert [name for name, _ in result.scalar_fields] == ["p"]

    monkeypatch.setattr(openfoam_module, "_MAX_DIR_ENTRIES", 1)
    case = _case(tmp_path, "many", zero={"a": _FIELD, "b": _FIELD, "p": _FIELD})
    result = _result()
    assert OpenFOAMAdapter().convert(str(case), result)
    details = " ".join(f.detail for f in result.gap_report.findings)
    assert "truncated" in details


def test_zero_field_oversized_and_fifo_skipped(tmp_path, monkeypatch):
    monkeypatch.setattr(openfoam_module, "_MAX_FIELD_FILE_BYTES", 16)
    case = _case(tmp_path, zero={"p": _FIELD})
    result = _result()
    assert OpenFOAMAdapter().convert(str(case), result)
    assert result.scalar_fields == []

    monkeypatch.setattr(openfoam_module, "_MAX_FIELD_FILE_BYTES", 512 * 1024 * 1024)
    case = _case(tmp_path, "fifo_zero", zero={"p": _FIELD})
    field = case / "0" / "p"
    field.unlink()
    os.mkfifo(field)
    result = _result()
    assert OpenFOAMAdapter().convert(str(case), result)
    assert result.scalar_fields == []


def test_private_parsers_exact_text():
    adapter = OpenFOAMAdapter()
    with pytest.raises(TypeError):
        adapter._parse_field_value(None)
    with pytest.raises(TypeError):
        openfoam_module._extract_foam_block(None)
    # A huge numeric token is a clean parse failure, not a float()
    # conversion of an unbounded token.
    assert adapter._parse_field_value("uniform " + "1" * 100_000) is None


# --------------------------------------------------------------- dictionaries


@pytest.mark.parametrize(
    "dictionaries",
    [
        [],
        {"system/controlDict": {"deltaT": 10**400, "endTime": 1}},
        {"system/controlDict": {"application": "x" * 5000}},
        {"system/controlDict": {"application": "x\x01y"}},
        {
            "constant/turbulenceProperties": {
                "simulationType": "RAS",
                "RAS": {"model": "x" * 5000},
            }
        },
        {"constant/radiationProperties": {"radiationModel": object()}},
        {"system/controlDict": {"deltaT": "1_0"}},
    ],
)
def test_dictionaries_hostile_values_never_crash(tmp_path, monkeypatch, dictionaries):
    monkeypatch.setattr(reader, "read_openfoam_dictionaries", lambda _: dictionaries)
    result = _result()
    assert OpenFOAMAdapter().convert(str(_case(tmp_path)), result)
    assert result.setup is not None


def test_dictionary_reader_unexpected_error_preserves_raw(tmp_path, monkeypatch):
    def _boom(_):
        raise RuntimeError("boom")

    monkeypatch.setattr(reader, "read_openfoam_dictionaries", _boom)
    result = _result()
    assert OpenFOAMAdapter().convert(str(_case(tmp_path)), result)


def test_dictionary_metadata_json_capped(tmp_path, monkeypatch):
    monkeypatch.setattr(openfoam_module, "_MAX_METADATA_CHARS", 32)
    monkeypatch.setattr(
        reader,
        "read_openfoam_dictionaries",
        lambda _: {"system/fvSchemes": {"k": "x" * 500}},
    )
    result = _result()
    assert OpenFOAMAdapter().convert(str(_case(tmp_path)), result)
    stored = result.setup.source_metadata.get("openfoam_dictionaries_json", "")
    assert len(stored) <= 32
    assert "openfoam.system/fvSchemes" not in result.setup.numerics.raw_settings


# -------------------------------------------------------------- import results


@pytest.mark.parametrize(
    "fields",
    [
        [],
        {"p": "x"},
        {"p": {}},
        {"p": {"time": 1.0, "class": None, "internal": [1.0]}},
        {"p": {"time": True, "class": "volScalarField", "internal": [1.0]}},
        {"p": {"time": 10**400, "class": "volScalarField", "internal": [1.0]}},
        {"p": {"time": 1.0, "class": "volScalarField", "internal": [True]}},
        {"p": {"time": 1.0, "class": "volScalarField", "internal": ["1.5"]}},
        {"p": {"time": 1.0, "class": "volScalarField", "internal": np.array([True])}},
        {"p": {"time": 1.0, "class": "volScalarField", "internal": np.array(["1.5"])}},
        {"p": {"time": 1.0, "class": "volScalarField", "internal": np.array([1 + 2j])}},
        {"x" * 5000: {"time": 1.0, "class": "volScalarField", "internal": [1.0]}},
        {"x\x01y": {"time": 1.0, "class": "volScalarField", "internal": [1.0]}},
        {
            "p": {"time": 1.0, "class": "volScalarField", "internal": [1.0]},
            "q": {"time": 2.0, "class": "volScalarField", "internal": [1.0]},
        },
    ],
)
def test_import_results_hostile_fields_rejected(tmp_path, monkeypatch, fields):
    monkeypatch.setattr(reader, "read_openfoam_time_fields", lambda *a, **k: fields)
    result = _result()
    result.scalar_fields = [("old", np.array([9.0]))]
    assert not OpenFOAMAdapter().import_results(str(_case(tmp_path)), result)
    assert [name for name, _ in result.scalar_fields] == ["old"]


def test_import_results_reader_os_error_is_gap(tmp_path, monkeypatch):
    def _denied(*args, **kwargs):
        raise PermissionError("denied")

    monkeypatch.setattr(reader, "read_openfoam_time_fields", _denied)
    result = _result()
    assert not OpenFOAMAdapter().import_results(str(_case(tmp_path)), result)
    assert result.gap_report.findings


def test_import_results_empty_owner_means_zero_cells(tmp_path, monkeypatch):
    case = _case(tmp_path)
    owner = case / "constant" / "polyMesh" / "owner"
    owner.write_text("0\n()\n", encoding="utf-8")
    monkeypatch.setattr(
        reader,
        "read_openfoam_time_fields",
        lambda *a, **k: {
            "p": {"time": 1.0, "class": "volScalarField", "internal": [1.0, 2.0, 3.0]}
        },
    )
    result = _result()
    assert not OpenFOAMAdapter().import_results(str(case), result)
    assert result.scalar_fields == []


def test_import_results_valid_fields_copied(tmp_path, monkeypatch):
    values = np.array([1.5])
    monkeypatch.setattr(
        reader,
        "read_openfoam_time_fields",
        lambda *a, **k: {
            "p": {"time": 1, "class": "volScalarField", "internal": values}
        },
    )
    result = _result()
    assert OpenFOAMAdapter().import_results(str(_case(tmp_path)), result)
    assert result.scalar_fields[0][1].tolist() == [1.5]
    values[0] = 999.0
    assert result.scalar_fields[0][1].tolist() == [1.5]
