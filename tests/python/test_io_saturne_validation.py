"""Bounded, fail-closed validation regressions for the Code_Saturne adapter.

Every case here was confirmed by execution against the previous code:
hostile subclasses and wrong-typed paths leaking raw errors (or being
silently stringified), unbounded/unclean paths crashing on the schema
or the gap report, ``result.source`` aliasing the adapter, unbounded
XML/Python/directory scans (including a ``RecursionError`` on deeply
nested XML), gap-report overflow on many neutral exports or a full
report, and ``import_results`` crashing on unrepresentable field
names instead of rejecting the field.
"""

import os
import sys
import types

import numpy as np
import pytest
from cfdx.io.adapters import saturne as saturne_module
from cfdx.io.adapters.saturne import SaturneAdapter
from cfdx.io.interfaces import ConversionResult, SourceInfo
from cfdx.io.mapping_rules import MappingRules


class _HostileStr(str):
    def __str__(self):
        raise RuntimeError("hostile str")


class _HostileInfo(SourceInfo):
    def __setattr__(self, name, value):
        raise RuntimeError("hostile info")


class _HostileRules(MappingRules):
    def map_turbulence(self, vendor):
        raise RuntimeError("hostile rules")


class _ResultSubclass(ConversionResult):
    pass


def _xml(tmp_path, body="<Case/>", name="case.xml"):
    path = tmp_path / name
    path.write_text(body, encoding="utf-8")
    return path


def _result():
    return ConversionResult(source=SourceInfo())


# ------------------------------------------------------------- entry types


def test_saturne_rules_must_be_exact(tmp_path):
    with pytest.raises(TypeError):
        SaturneAdapter(rules=0)
    with pytest.raises(TypeError):
        SaturneAdapter(rules="rules")
    with pytest.raises(TypeError):
        SaturneAdapter(rules=_HostileRules())
    adapter = SaturneAdapter(rules=MappingRules())
    assert adapter.parse_xml_setup(str(_xml(tmp_path)))
    # Rules replaced after construction are re-checked, not trusted.
    adapter.rules = _HostileRules()
    with pytest.raises(TypeError):
        adapter.parse_xml_setup(str(_xml(tmp_path)))


def test_saturne_path_and_result_types_are_exact(tmp_path):
    xml = _xml(tmp_path)
    adapter = SaturneAdapter()
    for bad_path in (123, str(xml).encode(), _HostileStr(str(xml)), "", "  "):
        with pytest.raises((TypeError, ValueError)):
            adapter.detect_source(bad_path, SourceInfo())
        with pytest.raises((TypeError, ValueError)):
            adapter.convert(bad_path, _result())
        with pytest.raises((TypeError, ValueError)):
            adapter.parse_xml_setup(bad_path)
        with pytest.raises((TypeError, ValueError)):
            adapter.parse_python_setup(bad_path)
        with pytest.raises((TypeError, ValueError)):
            adapter.import_results(bad_path, _result())
    with pytest.raises(TypeError):
        adapter.detect_source(str(xml), None)
    with pytest.raises(TypeError):
        adapter.detect_source(str(xml), _HostileInfo())
    with pytest.raises(TypeError):
        adapter.convert(str(xml), None)
    with pytest.raises(TypeError):
        adapter.convert(str(xml), _ResultSubclass(source=SourceInfo()))
    with pytest.raises(TypeError):
        adapter.import_results(str(tmp_path / "x.dat"), None)
    with pytest.raises(TypeError):
        adapter.import_results(
            str(tmp_path / "x.dat"), _ResultSubclass(source=SourceInfo())
        )
    # A Path is accepted wherever a string path is.
    assert adapter.detect_source(xml, SourceInfo())
    assert adapter.parse_xml_setup(xml)


def test_saturne_paths_are_bounded_and_clean(tmp_path):
    adapter = SaturneAdapter()
    long_path = "/" + "a" * 5000 + ".xml"
    for call in (
        lambda: adapter.detect_source(long_path, SourceInfo()),
        lambda: adapter.convert(long_path, _result()),
        lambda: adapter.parse_xml_setup(long_path),
        lambda: adapter.import_results(long_path, _result()),
    ):
        with pytest.raises(ValueError):
            call()
    surrogate = "/tmp/\ud800.xml"
    with pytest.raises(ValueError):
        adapter.convert(surrogate, _result())
    with pytest.raises(ValueError):
        adapter.import_results("/tmp/\ud800.vtk", _result())
    # A control character in an existing file name is a clean error at
    # the call site, not a raw schema ValidationError mid-parse.
    ctrl = _xml(tmp_path, name="ca\x01se.xml")
    with pytest.raises(ValueError):
        adapter.parse_xml_setup(str(ctrl))
    with pytest.raises(ValueError):
        adapter.detect_source(str(ctrl), SourceInfo())


def test_saturne_convert_does_not_alias_or_keep_stale_state(tmp_path):
    xml = _xml(
        tmp_path,
        '<Case><boundary name="inlet" type="inlet"/></Case>',
    )
    (tmp_path / "mesh.vtk").write_text("x", encoding="utf-8")
    adapter = SaturneAdapter()
    result = _result()
    result.scalar_fields = [("old", np.array([1.0]))]
    result.mesh = {"points": np.zeros((1, 3))}
    result.field_data_source = "old.vtk"
    assert adapter.convert(str(tmp_path), result)
    assert result.source is not adapter.setup.source
    assert result.setup is not adapter.setup
    adapter.setup.source.case_name = "mutated"
    assert result.source.case_name != "mutated"
    # A conversion never inherits fields/mesh from a previous use.
    assert result.scalar_fields == []
    assert result.mesh is None
    assert result.field_data_source == ""
    assert xml.name == "case.xml"


# ------------------------------------------------------------ bounded scans


def test_saturne_convert_many_neutral_exports_is_bounded(tmp_path):
    _xml(tmp_path)
    for i in range(300):
        (tmp_path / f"export_{i:04d}_{'x' * 60}.vtk").write_text("x", encoding="utf-8")
    result = _result()
    assert SaturneAdapter().convert(str(tmp_path), result)
    details = [f.detail for f in result.gap_report.findings]
    assert all(len(d) <= 16384 for d in details)
    assert any("300 neutral" in d for d in details)


def test_saturne_full_gap_report_never_crashes(tmp_path):
    xml = _xml(tmp_path)
    result = _result()
    for _ in range(100_000):
        result.gap_report.supported("c", "f", "d")
    # Blocking (no neutral mesh) must still be reported by the return
    # value even when the finding itself cannot be recorded.
    assert not SaturneAdapter().convert(str(xml), result)
    assert not SaturneAdapter().import_results(str(tmp_path / "x.dat"), result)


def test_saturne_directory_scan_is_capped(tmp_path, monkeypatch):
    _xml(tmp_path)
    for i in range(20):
        (tmp_path / f"filler_{i:02d}.txt").write_text("x", encoding="utf-8")
    monkeypatch.setattr(saturne_module, "_MAX_DIR_ENTRIES", 5)
    result = _result()
    assert not SaturneAdapter().convert(str(tmp_path), result)
    assert any("truncated" in f.detail for f in result.gap_report.findings)


def test_saturne_unrepresentable_candidate_is_blocking_not_crash(tmp_path):
    _xml(tmp_path, name="a\x01.xml")
    _xml(tmp_path, name="b.xml")
    result = _result()
    assert not SaturneAdapter().convert(str(tmp_path), result)
    assert result.gap_report.has_blocking()
    # Detection skips the unrepresentable candidate, finds the clean one.
    info = SourceInfo()
    assert SaturneAdapter().detect_source(str(tmp_path), info)
    assert info.case_name == "b"


def test_saturne_fifo_is_not_parsed(tmp_path):
    if not hasattr(os, "mkfifo"):
        pytest.skip("no mkfifo")
    fifo = tmp_path / "case.xml"
    os.mkfifo(fifo)
    adapter = SaturneAdapter()
    assert not adapter.parse_xml_setup(str(fifo))
    result = _result()
    assert not adapter.convert(str(fifo), result)
    assert result.gap_report.has_blocking()


# ------------------------------------------------------------------- XML


def test_saturne_xml_deep_nesting_and_caps(tmp_path, monkeypatch):
    deep = _xml(tmp_path, "<Case>" + "<a>" * 3000 + "</a>" * 3000 + "</Case>")
    assert SaturneAdapter().parse_xml_setup(str(deep))
    many = _xml(
        tmp_path,
        "<Case>" + "<transient>yes</transient>" * 50 + "</Case>",
        "many.xml",
    )
    monkeypatch.setattr(saturne_module, "_MAX_ITEMS", 10)
    assert not SaturneAdapter().parse_xml_setup(str(many))


def test_saturne_xml_oversized_and_unbounded_text(tmp_path, monkeypatch):
    big = _xml(tmp_path, "<Case><!--" + "x" * 5000 + "--></Case>", "big.xml")
    monkeypatch.setattr(saturne_module, "_MAX_FILE_BYTES", 1024)
    adapter = SaturneAdapter()
    assert not adapter.parse_xml_setup(str(big))
    assert "xml_parse_error" in adapter.setup.source_metadata
    monkeypatch.undo()
    # A huge invalid material value must not echo into the gap detail.
    bad = _xml(
        tmp_path,
        '<Case><material name="air" density="' + "9" * 20000 + 'x"/></Case>',
        "bad.xml",
    )
    result = _result()
    assert not SaturneAdapter().convert(str(bad), result)
    assert all(len(f.detail) <= 16384 for f in result.gap_report.findings)
    # Unclean / oversized names are rejected, not stored.
    for body in (
        '<Case><boundary name="a\u200bb" type="wall"/></Case>',
        '<Case><boundary name="' + "n" * 5000 + '" type="wall"/></Case>',
        '<Case><material name="a\u200bb" density="1"/></Case>',
        "<Case><turbulence_model>" + "k" * 5000 + "</turbulence_model></Case>",
    ):
        path = _xml(tmp_path, body, "reject.xml")
        assert not SaturneAdapter().parse_xml_setup(str(path)), body[:60]


def test_saturne_xml_bc_material_caps(tmp_path, monkeypatch):
    monkeypatch.setattr(saturne_module, "_MAX_ITEMS", 3)
    bcs = _xml(
        tmp_path,
        "<Case>"
        + "".join(f'<boundary name="b{i}" type="wall"/>' for i in range(4))
        + "</Case>",
        "bcs.xml",
    )
    assert not SaturneAdapter().parse_xml_setup(str(bcs))
    mats = _xml(
        tmp_path,
        "<Case>"
        + "".join(f'<material name="m{i}" density="1"/>' for i in range(4))
        + "</Case>",
        "mats.xml",
    )
    assert not SaturneAdapter().parse_xml_setup(str(mats))


# ----------------------------------------------------------------- Python


def test_saturne_python_bounded_extraction(tmp_path, monkeypatch):
    script = tmp_path / "case.py"
    script.write_text(
        'case.set("turbulence_model", "' + "k" * 5000 + '")\n'
        'case.set("transient", "yes")\n',
        encoding="utf-8",
    )
    adapter = SaturneAdapter()
    assert adapter.parse_python_setup(str(script))
    # The oversized value is skipped as unresolved, never assigned.
    assert adapter.setup.turbulence_model == "laminar"
    assert adapter.setup.transient
    assert adapter._python_extraction["status"] == "partial"

    many = tmp_path / "many.py"
    many.write_text(
        "".join(f'case.set("k{i}", "v")\n' for i in range(50)),
        encoding="utf-8",
    )
    monkeypatch.setattr(saturne_module, "_MAX_ITEMS", 10)
    adapter = SaturneAdapter()
    assert adapter.parse_python_setup(str(many))
    assert len(adapter._entries) == 10
    assert adapter._python_extraction["status"] == "partial"
    monkeypatch.undo()

    big = tmp_path / "big.py"
    big.write_text("#" + "x" * 5000 + "\n", encoding="utf-8")
    monkeypatch.setattr(saturne_module, "_MAX_FILE_BYTES", 1024)
    adapter = SaturneAdapter()
    assert not adapter.parse_python_setup(str(big))
    assert adapter._python_extraction["status"] == "partial"


# ------------------------------------------------------------ import_results


class _Cell:
    def __init__(self, type_, data):
        self.type = type_
        self.data = data


class _Mesh:
    def __init__(self, points, cells, point_data):
        self.points = points
        self.cells = cells
        self.point_data = point_data


def _fake_meshio(monkeypatch, mesh):
    fake = types.ModuleType("meshio")
    fake.read = lambda path: mesh
    monkeypatch.setitem(sys.modules, "meshio", fake)


def _points():
    return np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])


def _cells():
    return [_Cell("triangle", np.array([[0, 1, 2]]))]


def test_saturne_import_rejects_unrepresentable_fields(tmp_path, monkeypatch):
    vtk = tmp_path / "res.vtk"
    vtk.write_text("x", encoding="utf-8")
    _fake_meshio(
        monkeypatch,
        _Mesh(
            _points(),
            _cells(),
            {
                "n" * 5000: np.ones(3),
                "bad\x01name": np.ones(3),
                "pressure": np.ones(3),
            },
        ),
    )
    result = _result()
    assert SaturneAdapter().import_results(str(vtk), result)
    assert [name for name, _ in result.scalar_fields] == ["pressure"]


def test_saturne_import_many_rejected_names_bounded(tmp_path, monkeypatch):
    vtk = tmp_path / "res.vtk"
    vtk.write_text("x", encoding="utf-8")
    _fake_meshio(
        monkeypatch,
        _Mesh(
            _points(),
            _cells(),
            {f"rej{i}_{'x' * 100}": np.ones(2) for i in range(300)},
        ),
    )
    result = _result()
    assert not SaturneAdapter().import_results(str(vtk), result)
    assert all(len(f.detail) <= 16384 for f in result.gap_report.findings)


def test_saturne_import_validates_mesh_shape(tmp_path, monkeypatch):
    vtk = tmp_path / "res.vtk"
    vtk.write_text("x", encoding="utf-8")
    cases = [
        # Empty point cloud is not a successful field import.
        _Mesh(np.zeros((0, 3)), [], {"p": np.ones(0)}),
        # 1-D connectivity cannot be written back as a mesh.
        _Mesh(_points(), [_Cell("line", np.array([0, 1]))], {"p": np.ones(3)}),
        # Unrepresentable cell type.
        _Mesh(
            _points(),
            [_Cell("t" * 5000, np.array([[0, 1, 2]]))],
            {"p": np.ones(3)},
        ),
        # Boolean field data is not numeric field data.
        _Mesh(_points(), _cells(), {"p": np.array([True, False, True])}),
    ]
    for mesh in cases:
        _fake_meshio(monkeypatch, mesh)
        result = _result()
        assert not SaturneAdapter().import_results(str(vtk), result)
        assert result.scalar_fields == []


def test_saturne_import_field_count_cap(tmp_path, monkeypatch):
    vtk = tmp_path / "res.vtk"
    vtk.write_text("x", encoding="utf-8")
    monkeypatch.setattr(saturne_module, "_MAX_ITEMS", 2)
    _fake_meshio(
        monkeypatch,
        _Mesh(_points(), _cells(), {f"f{i}": np.ones(3) for i in range(5)}),
    )
    result = _result()
    assert SaturneAdapter().import_results(str(vtk), result)
    assert len(result.scalar_fields) == 2


def test_saturne_import_corrupted_available_fields_is_atomic(tmp_path, monkeypatch):
    vtk = tmp_path / "res.vtk"
    vtk.write_text("x", encoding="utf-8")
    _fake_meshio(monkeypatch, _Mesh(_points(), _cells(), {"p": np.ones(3)}))
    result = _result()
    result.scalar_fields = [("old", np.array([1.0]))]
    object.__setattr__(result, "available_fields", 123)
    assert not SaturneAdapter().import_results(str(vtk), result)
    assert [name for name, _ in result.scalar_fields] == ["old"]
