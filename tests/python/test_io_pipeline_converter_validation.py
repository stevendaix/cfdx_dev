"""Strict validation for io.pipeline / io.converter entry points.

Malformed arguments, adapter output and stored CFDX containers must
fail cleanly (or become gap findings) instead of crashing deep inside
output writing or silently dropping data.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pytest
from cfdx.io.converter import (
    AdapterConverter,
    ConversionResult,
    SolverConverter,
    convert,
    detect_solver,
    get_converter,
    register_converter,
    write_result,
)
from cfdx.io.pipeline import convert as pipeline_convert
from cfdx.io.pipeline import detect_adapter
from cfdx.io.schema import CaseSetup

from cfdx.io import converter as converter_module
from cfdx.io import pipeline as pipeline_module


@pytest.mark.parametrize("bad", [None, 123, b"case.cas", ["case.cas"]])
def test_detect_rejects_non_path(bad) -> None:
    with pytest.raises(TypeError):
        detect_adapter(bad)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        detect_solver(bad)  # type: ignore[arg-type]


@pytest.mark.parametrize("bad", ["", "   ", "x\x00.cas"])
def test_detect_rejects_empty_or_nul_path(bad: str) -> None:
    # "" used to become "." and auto-detect as an OpenFOAM case.
    with pytest.raises(ValueError):
        detect_adapter(bad)
    with pytest.raises(ValueError):
        detect_solver(bad)


@pytest.mark.parametrize(
    ("content", "expected"),
    [
        ("% just a comment\nhello\n", None),
        ("NDIME= 9\n", None),
        ("the NDIME= keyword\n", None),
        ("<casestudy>hi</casestudy>\n", None),
        ("xcase.set(1)\n", None),
        ("(fluent)\n", None),
        ("NDIME= 2\n", "su2"),
        ("% cfg\nSOLVER= EULER\n", "su2"),
        ('(1 "COMPILED")\n', "fluent"),
        ("<Case name='x'>\n", "saturne"),
    ],
)
def test_detect_solver_content_sniffing(
    tmp_path: Path, content: str, expected: str | None
) -> None:
    case = tmp_path / "casefile"
    case.write_text(content, encoding="utf-8")
    assert detect_solver(case) == expected


def test_detect_solver_directory_uppercase_extension(tmp_path: Path) -> None:
    (tmp_path / "MESH.SU2").write_text("NDIME= 2\n", encoding="utf-8")
    assert detect_solver(tmp_path) == "su2"


def test_get_converter_rejects_non_string() -> None:
    for bad in (None, 123, b"fluent"):
        with pytest.raises(TypeError):
            get_converter(bad)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        get_converter(object)  # type: ignore[arg-type]


def test_register_converter_validates_and_alias_wins() -> None:
    with pytest.raises(TypeError):
        register_converter(123, SolverConverter)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        register_converter("  ", SolverConverter)
    with pytest.raises(TypeError):
        register_converter("dummy1358", "notaclass")  # type: ignore[arg-type]

    class Dummy(SolverConverter):
        solver_name = "Dummy"

        def _read(self, path):  # type: ignore[no-untyped-def]
            return ConversionResult()

    # Registering an alias name must not be shadowed by the alias table.
    register_converter("ansys", Dummy)
    try:
        assert isinstance(get_converter("ansys"), Dummy)
    finally:
        converter_module._CONVERTER_REGISTRY.pop("ansys", None)
        converter_module._CONVERTER_ALIASES["ansys"] = "fluent"


@pytest.mark.parametrize(
    "kwargs",
    [
        {"source": None},
        {"case": "x"},
        {"mesh": "y"},
        {"fields": "z"},
        {"fields": [("p", np.array([1j]))]},
        {"fields": [("p", np.ma.masked_array([1.0], mask=[1]))]},
        {"fields": [("p", np.array([1.0])), ("p", np.array([2.0]))]},
        {"fields": [("", np.array([1.0]))]},
        {"fields": [("a//b", np.array([1.0]))]},
        {"boundaries": [1]},
        {"materials": [2]},
        {"solver_settings": []},
        {"gap_analysis": None},
        {"output_path": 123},
    ],
)
def test_conversion_result_rejects_malformed(kwargs: dict) -> None:
    with pytest.raises((TypeError, ValueError)):
        ConversionResult(**kwargs)


def test_conversion_result_assignment_validated() -> None:
    result = ConversionResult()
    with pytest.raises((TypeError, ValueError)):
        result.fields = [("p", np.array(["a"]))]  # type: ignore[assignment]
    with pytest.raises(TypeError):
        result.output_path = 123  # type: ignore[assignment]
    result.fields = [("p", np.array([1.0]))]
    assert result.field_names == ["p"]
    with pytest.raises(TypeError):
        result.find_field(123)  # type: ignore[arg-type]


def test_summary_survives_malformed_mesh() -> None:
    for mesh in (
        {"points": "abc"},
        {"points": [[0, 0, 0]], "cells": "nope"},
        {"points": [[0, 0, 0]], "cells": {"a": 5}},
        {"points": [[0, 0, 0]], "cells": {}, "n_cells": "x"},
        {"points": [[0, 0, 0]], "cells": {}, "n_cells": -3},
    ):
        summary = ConversionResult(mesh=mesh).summary()
        assert summary["mesh"]["cells"] >= 0


def _csr_result(fields: list) -> ConversionResult:
    return ConversionResult(
        mesh={
            "points": np.zeros((1, 3)),
            "cfdx_csr": {"points": np.zeros((1, 3))},
        },
        fields=fields,
    )


def test_write_result_validates_before_opening(tmp_path: Path) -> None:
    result = _csr_result([("p", np.array([1.0]))])
    result.fields.append(("p", np.array([2.0])))  # bypass assignment check
    out = tmp_path / "dup.h5"
    with pytest.raises(ValueError, match="duplicate"):
        write_result(result, out)
    assert not out.exists()

    with pytest.raises(TypeError):
        write_result(None, tmp_path / "x.h5")  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        write_result(ConversionResult(), 123)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="directory"):
        write_result(ConversionResult(), tmp_path)
    with pytest.raises(TypeError, match="write_reports"):
        write_result(ConversionResult(), tmp_path / "y.h5", write_reports="false")  # type: ignore[arg-type]


def test_write_result_field_roundtrip(tmp_path: Path) -> None:
    # Slash names, empty fields and scalar fields survive the round-trip;
    # the slash name used to produce a file the reader crashed on and
    # the empty field used to be silently dropped.
    result = _csr_result(
        [
            ("wall/shear", np.array([1.0, 2.0])),
            ("empty", np.array([])),
            ("scalar", np.array(5.0)),
        ]
    )
    out = tmp_path / "case.cfdx.h5"
    write_result(result, out, write_reports=False)
    reread = convert(out)
    assert sorted(reread.field_names) == ["empty", "scalar", "wall/shear"]
    assert reread.success is True


def test_malformed_stored_container_is_reported_not_crash(tmp_path: Path) -> None:
    h5py = pytest.importorskip("h5py")
    cases = {
        "attrs_array": lambda f: f.attrs.__setitem__(
            "source_solver", np.array([b"a", b"b"])
        ),
        "points_str": lambda f: f.create_dataset("points", data=[b"a", b"b", b"c"]),
        "points_nan": lambda f: f.create_dataset("points", data=[[float("nan"), 0, 0]]),
        "points_empty": lambda f: f.create_dataset("points", data=np.empty((0, 3))),
        "fields_group": lambda f: f.create_dataset("fields/scalar/sub/x", data=[1.0]),
        "fields_str": lambda f: f.create_dataset("fields/scalar/p", data=[b"a"]),
        "offsets_bad": lambda f: (
            f.create_dataset("points", data=[[0.0, 0, 0]]),
            f.create_dataset("cell_offsets", data=[0, 5, 2]),
        ),
        "gap_nested": lambda f: f.attrs.__setitem__(
            "gap_report_json", "[" * 10000 + "]" * 10000
        ),
        "gap_surrogate": lambda f: f.attrs.__setitem__(
            "gap_report_json",
            '{"findings":[{"severity":"supported",'
            '"category":"\\ud800","feature":"f"}]}',
        ),
        "gap_nontext": lambda f: f.attrs.__setitem__(
            "gap_report_json",
            '{"findings":[{"severity":123,"category":null}]}',
        ),
    }
    for name, setup in cases.items():
        path = tmp_path / f"{name}.cfdx.h5"
        with h5py.File(path, "w") as f:
            setup(f)
        result = convert(path)
        assert result.gap_analysis.findings, name
    # Nested field group is read back under its slash name.
    nested = convert(tmp_path / "fields_group.cfdx.h5")
    assert nested.field_names == ["sub/x"]


def test_adapter_malformed_output_becomes_findings(tmp_path: Path) -> None:
    class BadAdapter:
        def detect_source(self, path, info):  # type: ignore[no-untyped-def]
            info.solver = 123

        def convert(self, path, result):  # type: ignore[no-untyped-def]
            result.setup = "x"
            result.mesh = "y"
            result.scalar_fields = "z"
            result.vec_fields = [
                ("p", np.array([1.0])),
                ("p", np.array([2.0])),
                (123, np.array([3.0])),
                ("c", np.array([1j])),
            ]
            result.available_fields = "nope"
            result.field_data_source = 123
            result.gap_report = None

    class BadConverter(AdapterConverter):
        solver_name = "Bad"

        def _make_adapter(self):  # type: ignore[no-untyped-def]
            return BadAdapter()

    source = tmp_path / "case.su2"
    source.write_text("NDIME= 2\n", encoding="utf-8")
    result = BadConverter().read(source)
    assert result.success is False
    # Malformed field assignments are now rejected at assignment time
    # (interfaces validation), so nothing is salvaged from the bad adapter.
    assert result.field_names == []
    assert result.source.solver == "Bad"


def test_adapter_creation_failure_recorded(tmp_path: Path) -> None:
    class NoAdapterClass(AdapterConverter):
        solver_name = "Nope"

    source = tmp_path / "case.su2"
    source.write_text("NDIME= 2\n", encoding="utf-8")
    result = NoAdapterClass().read(source)
    assert result.success is False


def test_non_regular_source_is_blocking(tmp_path: Path) -> None:
    if not hasattr(os, "mkfifo"):
        pytest.skip("no mkfifo")
    fifo = tmp_path / "case.su2"
    os.mkfifo(fifo)
    result = get_converter("su2").read(fifo)
    assert result.success is False
    assert any(f.category == "source" for f in result.gap_analysis.findings)


def test_convert_argument_validation(tmp_path: Path) -> None:
    with pytest.raises(TypeError):
        convert(123)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        convert(tmp_path / "x.cas", solver=123)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        convert(tmp_path / "x.su2", output=123)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        pipeline_convert(123)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        pipeline_convert(tmp_path / "x.cas", output_path=123)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        pipeline_convert(
            tmp_path / "x.cas",
            write_reports="false",  # type: ignore[arg-type]
        )
    existing = tmp_path / "file.txt"
    existing.write_text("x", encoding="utf-8")
    with pytest.raises(ValueError, match="existing file"):
        pipeline_convert(tmp_path / "x.cas", output_path=existing)


def test_pipeline_malformed_mesh_output_is_reported(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    class FakeAdapter:
        def detect_source(self, path, info):  # type: ignore[no-untyped-def]
            info.solver = "Fake"

        def convert(self, path, result):  # type: ignore[no-untyped-def]
            result.mesh = {"points": np.zeros((1, 3)), "cells": "nope"}
            result.setup = CaseSetup()
            result.setup.source.solver = "\ud800"
            result.gap_report.unsupported_nonblocking("x", "y", "\ud800")

    monkeypatch.setattr(pipeline_module, "create_adapter", lambda solver: FakeAdapter())
    source = tmp_path / "case.su2"
    source.write_text("NDIME= 2\n", encoding="utf-8")
    out = tmp_path / "out"
    result = pipeline_convert(source, output_path=out, solver="su2")
    # Reports are written (UTF-8 safe); malformed artifacts are skipped
    # with findings instead of crashing halfway through the output.
    assert (out / "gap_analysis.md").exists()
    assert (out / "gap_analysis.json").exists()
    assert not (out / "mesh.vtk").exists()
    # The surrogate solver name is now rejected at assignment time, so the
    # setup stays valid and its JSON artifact is written normally.
    assert (out / "case_setup.json").exists()
    features = {f.feature for f in result.gap_report.findings}
    assert "mesh_vtk" in features


def test_pipeline_adapter_exception_recorded(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    class ExplodingAdapter:
        def detect_source(self, path, info):  # type: ignore[no-untyped-def]
            raise RuntimeError("\ud800detect")

        def convert(self, path, result):  # type: ignore[no-untyped-def]
            raise RuntimeError("\ud800boom")

    monkeypatch.setattr(
        pipeline_module, "create_adapter", lambda solver: ExplodingAdapter()
    )
    source = tmp_path / "case.su2"
    source.write_text("NDIME= 2\n", encoding="utf-8")
    result = pipeline_convert(source, solver="su2")
    assert result.success is False
    assert any("boom" in f.detail for f in result.gap_report.findings)
