"""Fluent adapter hardening regressions (audit 2026-12-29).

Exact types, bounded clean paths, bounded regular-file reads (FIFO
never opened), bounded tokens/counts, schema-capped text, atomic
parses, no stale state or aliasing, gap recording that cannot crash
the conversion.
"""

import os
import re

import pytest
from cfdx.io.adapters.fluent import (
    FluentAdapter,
    _parse_model_settings,
    _parse_rp_materials,
    _parse_s_expressions,
)
from cfdx.io.interfaces import ConversionResult
from cfdx.io.mapping_rules import MappingRules
from cfdx.io.schema import CaseSetup, SourceInfo

CAS = """(1 "COMPILED")
(2 4 6
 0.0 0.0 0.0
 1.0 0.0 0.0
 0.0 1.0 0.0
 0.0 0.0 1.0
)
(3 1 9
 3 1 2 3
)
(4 1 9
 1 1
)
(5 1 1
 4 1 2 3 4
)
(31 1 9
 10 "wall" face wall 1 4 "wall" 0 9
)
(39 1 2
 "air" "constant" 1.225 1.789e-05 0.024 1006.43 28.97
)
(45 1 7
 1 "fluid" cell fluid 1 0 28
)
(48 1 2
  transient-formulation first-order
  time-step 0.001
  ke-realizable-viscous
  SIMPLE
)
"""


def _write(tmp_path, name="case.cas", text=CAS):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return str(path)


def _result():
    return ConversionResult(source=SourceInfo())


def _fill_gap(result):
    result.gap_report.supported("a", "b", "c")
    finding = result.gap_report.findings[0]
    result.gap_report._findings.extend([finding] * 99_999)
    assert len(result.gap_report.findings) == 100_000


# --- exact types -----------------------------------------------------


def test_rules_exact_type():
    with pytest.raises(TypeError):
        FluentAdapter(rules=0)
    with pytest.raises(TypeError):
        FluentAdapter(rules="rules")

    class Sub(MappingRules):
        pass

    with pytest.raises(TypeError):
        FluentAdapter(rules=Sub.load_default())


@pytest.mark.parametrize("bad", [123, b"c.cas", None, 1.5])
def test_detect_rejects_wrong_path_type(bad):
    with pytest.raises(TypeError):
        FluentAdapter().detect_source(bad, SourceInfo())


def test_detect_rejects_str_subclass_and_bad_info(tmp_path):
    cas = _write(tmp_path)

    class BadStr(str):
        pass

    with pytest.raises(TypeError):
        FluentAdapter().detect_source(BadStr(cas), SourceInfo())
    with pytest.raises(TypeError):
        FluentAdapter().detect_source(cas, object())


@pytest.mark.parametrize("bad", ["", "   ", "x" * 5000 + ".cas", "a\x01b.cas"])
def test_detect_rejects_unclean_or_long_path(bad):
    with pytest.raises(ValueError):
        FluentAdapter().detect_source(bad, SourceInfo())


def test_convert_rejects_bad_result_and_path(tmp_path):
    cas = _write(tmp_path)
    with pytest.raises(TypeError):
        FluentAdapter().convert(cas, object())
    with pytest.raises(TypeError):
        FluentAdapter().convert(123, _result())
    with pytest.raises(ValueError):
        FluentAdapter().convert("x" * 5000, _result())


def test_parse_entry_points_reject_wrong_types(tmp_path):
    adapter = FluentAdapter()
    for bad in (123, b"x", None):
        with pytest.raises(TypeError):
            adapter.parse_cas(bad)
        with pytest.raises(TypeError):
            adapter.parse_cas_h5(bad)
        with pytest.raises(TypeError):
            adapter.import_results(bad, _result())
    with pytest.raises(TypeError):
        adapter.import_results(str(tmp_path / "x.dat"), object())
    with pytest.raises(ValueError):
        adapter.parse_cas("x" * 5000 + ".cas")


def test_path_objects_and_tilde_accepted(tmp_path, monkeypatch):
    cas = tmp_path / "case.cas"
    cas.write_text(CAS, encoding="utf-8")
    adapter = FluentAdapter()
    assert adapter.parse_cas(cas)
    assert adapter.setup.source.case_path == str(cas)
    assert adapter.detect_source(cas, SourceInfo())
    assert adapter.convert(cas, _result())
    monkeypatch.setenv("HOME", str(tmp_path))
    info = SourceInfo()
    assert adapter.detect_source("~/case.cas", info)
    assert info.case_path == str(tmp_path)


# --- bounded reads / FIFO --------------------------------------------


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO support")
def test_fifo_never_opened(tmp_path):
    fifo = tmp_path / "case.cas"
    os.mkfifo(fifo)
    adapter = FluentAdapter()
    assert not adapter.detect_source(str(fifo), SourceInfo())
    result = _result()
    assert not adapter.convert(str(fifo), result)
    assert result.gap_report.has_blocking()
    with pytest.raises(ValueError):
        adapter.parse_cas(str(fifo))
    assert not adapter.parse_cas_h5(str(fifo))
    assert not adapter.import_results(str(tmp_path / "x.dat.h5"), _result())


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO support")
def test_fifo_candidates_skipped_in_directory(tmp_path):
    os.mkfifo(tmp_path / "a.cas")
    _write(tmp_path, "z.cas")
    os.mkfifo(tmp_path / "z.dat")
    adapter = FluentAdapter()
    assert adapter.detect_source(str(tmp_path), SourceInfo())
    result = _result()
    assert adapter.convert(str(tmp_path), result)
    assert result.mesh["points"].shape == (4, 3)


def test_invalid_utf8_rejected_and_bom_accepted(tmp_path):
    bad = tmp_path / "bad.cas"
    bad.write_bytes(CAS.encode("utf-8") + b"\xff")
    with pytest.raises(ValueError) as excinfo:
        FluentAdapter().parse_cas(str(bad))
    assert type(excinfo.value) is ValueError
    bom = tmp_path / "bom.cas"
    bom.write_bytes(b"\xef\xbb\xbf" + CAS.encode("utf-8"))
    assert FluentAdapter().parse_cas(str(bom))
    assert FluentAdapter().detect_source(str(bom), SourceInfo())


# --- parsing bounds / clean errors -----------------------------------


@pytest.mark.parametrize(
    "text",
    [
        CAS.replace('"wall"', '"' + "w" * 5000 + '"', 1),
        CAS.replace('"wall"', '"wa\x01ll"', 1),
        CAS.replace('"air"', '"' + "a" * 5000 + '"'),
        CAS.replace('"COMPILED"', '"' + "h" * 5000 + '"'),
        CAS.replace("(2 4 6", "(2 " + "9" * 5000 + " 6"),
        CAS.replace("0.0 0.0 0.0", "0." + "0" * 500 + " 0 0", 1),
        CAS.replace("(2 4 6", "(2 100000001 6"),
        CAS.replace("(3 1 9", "(3 100000001 9"),
        CAS.replace("face wall", "face " + "e" * 5000, 1),
        CAS.replace("face wall", "n" * 5000 + " wall", 1),
        CAS.replace('"constant"', '"' + "t" * 5000 + '"'),
        CAS.replace("first-order", "x" * 5000),
        CAS.replace("first-order", "a\x01b"),
        CAS.replace("(31 1 9", "(31 100001 9"),
        CAS.replace("(39 1 2", "(39 100001 2"),
        CAS.replace("(1 ", "(" + "9" * 5000 + " "),
    ],
)
def test_parse_rejects_unbounded_or_unclean(tmp_path, text):
    cas = _write(tmp_path, text=text)
    with pytest.raises(ValueError) as excinfo:
        FluentAdapter().parse_cas(cas)
    # Clean ValueError, not a raw pydantic ValidationError echoing input.
    assert type(excinfo.value) is ValueError
    assert len(str(excinfo.value)) <= 1024


def test_failed_parse_preserves_previous(tmp_path):
    adapter = FluentAdapter()
    assert adapter.parse_cas(_write(tmp_path))
    bad = _write(tmp_path, "bad.cas", CAS.replace("1.225", "-1"))
    with pytest.raises(ValueError):
        adapter.parse_cas(bad)
    assert len(adapter._points) == 4
    assert [m["name"] for m in adapter._materials] == ["air"]
    assert len(adapter.setup.materials) == 1
    assert len(adapter.setup.boundary_conditions) == 1
    assert adapter.setup.transient


def test_reparse_resets_stale_physics_and_metadata(tmp_path):
    adapter = FluentAdapter()
    assert adapter.parse_cas(_write(tmp_path))
    assert adapter.setup.transient
    plain = re.sub(r"\(48.*?\)\n", "", CAS, flags=re.DOTALL).replace(
        '(1 "COMPILED")\n', ""
    )
    assert adapter.parse_cas(_write(tmp_path, "plain.cas", plain))
    assert not adapter.setup.transient
    assert adapter.setup.solver_mode == "steady"
    assert adapter.setup.time_step == 0.0
    assert adapter.setup.source_metadata == {}


def test_s_expression_and_helper_types():
    with pytest.raises(TypeError):
        _parse_s_expressions(123)
    with pytest.raises(TypeError):
        _parse_model_settings([123], CaseSetup(), MappingRules.load_default())
    with pytest.raises(TypeError):
        _parse_model_settings("x", CaseSetup(), MappingRules.load_default())
    with pytest.raises(TypeError):
        _parse_rp_materials([], CaseSetup())


def test_rp_materials_strict(tmp_path):
    setup = CaseSetup()
    with pytest.raises((TypeError, ValueError)):
        _parse_rp_materials(
            {"materials": [[123, "fluid", ["density", ("constant", 1.0)]]]}, setup
        )
    assert setup.materials == []
    with pytest.raises(ValueError) as excinfo:
        _parse_rp_materials({"materials": [["x" * 5000, "fluid"]]}, CaseSetup())
    assert type(excinfo.value) is ValueError
    with pytest.raises((TypeError, ValueError)):
        _parse_rp_materials({"materials": "air"}, CaseSetup())
    with pytest.raises((TypeError, ValueError)):
        _parse_rp_materials({"materials": [["air"]]}, CaseSetup())


# --- convert / import state, aliasing, gap ---------------------------


def test_convert_clears_stale_result_and_adapter_state(tmp_path):
    cas = _write(tmp_path)
    adapter = FluentAdapter()
    result = _result()
    result.scalar_fields = [("old", [1.0])]
    result.vec_fields = [("old", [1.0])]
    result.available_fields = {"scalar": ["old"]}
    result.field_data_source = "old.dat.h5"
    assert adapter.convert(cas, result)
    assert result.scalar_fields == []
    assert result.vec_fields == []
    assert result.available_fields == {}
    assert result.field_data_source == ""
    # A later failed conversion leaves no stale mesh/setup behind.
    assert not adapter.convert(str(tmp_path / "missing.cas"), result)
    assert result.mesh is None
    assert result.setup is None
    assert result.gap_report.has_blocking()


def test_convert_result_is_not_aliased(tmp_path):
    cas = _write(tmp_path)
    adapter = FluentAdapter()
    result = _result()
    assert adapter.convert(cas, result)
    result.setup.materials.clear()
    result.source.case_name = "mutated"
    assert len(adapter.setup.materials) == 1
    assert adapter.setup.source.case_name == "case"


def test_gap_full_cannot_crash_convert_or_import(tmp_path):
    cas = _write(tmp_path)
    result = _result()
    _fill_gap(result)
    # Recording success findings must not lose the conversion.
    assert FluentAdapter().convert(cas, result)
    assert result.mesh is not None

    result = _result()
    _fill_gap(result)
    assert not FluentAdapter().convert(str(tmp_path / "missing.cas"), result)

    result = _result()
    _fill_gap(result)
    assert not FluentAdapter().import_results(str(tmp_path / "x.dat"), result)


def test_import_results_validates_before_mutation(tmp_path):
    result = _result()
    result.scalar_fields = [("old", [1.0])]
    with pytest.raises(TypeError):
        FluentAdapter().import_results(123, result)
    assert result.scalar_fields == [("old", [1.0])]
    assert result.gap_report.findings == []
    # Legacy .dat: recorded as unsupported, existing fields untouched.
    assert not FluentAdapter().import_results(str(tmp_path / "x.dat"), result)
    assert result.scalar_fields == [("old", [1.0])]


def test_many_zones_gap_budget(tmp_path):
    # 20 zones is plenty to exercise per-zone findings; the budget
    # itself is covered by the gap-full test above.
    zones = "\n".join(
        f'  {10 + i} "wall{i}" face wall 1 4 "wall{i}" 0 9' for i in range(20)
    )
    text = CAS.replace("(31 1 9", "(31 20 9").replace(
        ' 10 "wall" face wall 1 4 "wall" 0 9', zones
    )
    cas = _write(tmp_path, text=text)
    result = _result()
    assert FluentAdapter().convert(cas, result)
    assert len(result.setup.boundary_conditions) == 20
