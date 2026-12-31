"""SU2 adapter hardening regressions (audit 2026-12-29).

Exact types, bounded clean paths, bounded regular-file reads (FIFO
never opened), bounded tokens/counts, schema-capped text, atomic
parses, no stale state or aliasing, gap recording that cannot crash
the conversion.
"""

import os

import numpy as np
import pytest
from cfdx.io.adapters.su2 import Su2Adapter
from cfdx.io.interfaces import ConversionResult
from cfdx.io.mapping_rules import MappingRules
from cfdx.io.schema import SourceInfo

MESH = (
    "NDIME= 2\nNELEM= 1\n5 0 1 2 0\nNPOIN= 3\n0 0 0\n1 0 1\n0 1 2\n"
    "NMARK= 1\nMARKER_TAG= wall\nMARKER_ELEMS= 1\n3 0 1 0\n"
)


def _write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return str(path)


def _result():
    return ConversionResult(source=SourceInfo())


# --- exact types -----------------------------------------------------


def test_rules_exact_type():
    with pytest.raises(TypeError):
        Su2Adapter(rules=0)
    with pytest.raises(TypeError):
        Su2Adapter(rules="rules")

    class Sub(MappingRules):
        pass

    with pytest.raises(TypeError):
        Su2Adapter(rules=Sub.load_default())


@pytest.mark.parametrize("bad", [123, b"m.su2", None, 1.5])
def test_detect_rejects_wrong_path_type(tmp_path, bad):
    with pytest.raises(TypeError):
        Su2Adapter().detect_source(bad, SourceInfo())


def test_detect_rejects_str_subclass_and_bad_info(tmp_path):
    mesh = _write(tmp_path, "m.su2", MESH)

    class BadStr(str):
        pass

    with pytest.raises(TypeError):
        Su2Adapter().detect_source(BadStr(mesh), SourceInfo())
    with pytest.raises(TypeError):
        Su2Adapter().detect_source(mesh, object())


@pytest.mark.parametrize("bad", ["", "   ", "x" * 5000 + ".su2", "a\x01b.su2"])
def test_detect_rejects_unclean_or_long_path(bad):
    with pytest.raises(ValueError):
        Su2Adapter().detect_source(bad, SourceInfo())


def test_convert_rejects_bad_result_and_path(tmp_path):
    mesh = _write(tmp_path, "m.su2", MESH)
    with pytest.raises(TypeError):
        Su2Adapter().convert(mesh, object())
    with pytest.raises(TypeError):
        Su2Adapter().convert(123, _result())
    with pytest.raises(ValueError):
        Su2Adapter().convert("x" * 5000, _result())


def test_parse_entry_points_reject_wrong_types(tmp_path):
    adapter = Su2Adapter()
    for bad in (123, b"x", None):
        with pytest.raises(TypeError):
            adapter.parse_mesh(bad)
        with pytest.raises(TypeError):
            adapter.parse_config(bad)
        with pytest.raises(TypeError):
            adapter.parse_solution_csv(bad)
        with pytest.raises(TypeError):
            adapter.import_results(bad, _result())
    with pytest.raises(TypeError):
        adapter.import_results(str(tmp_path), object())


def test_path_objects_accepted(tmp_path):
    mesh = tmp_path / "m.su2"
    mesh.write_text(MESH, encoding="utf-8")
    adapter = Su2Adapter()
    assert adapter.parse_mesh(mesh)
    assert adapter.detect_source(mesh, SourceInfo())
    assert adapter.convert(mesh, _result())


# --- bounded reads / FIFO --------------------------------------------


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO support")
def test_fifo_never_opened(tmp_path):
    fifo = tmp_path / "m.su2"
    os.mkfifo(fifo)
    adapter = Su2Adapter()
    assert not adapter.detect_source(str(tmp_path), SourceInfo())
    result = _result()
    assert not adapter.convert(str(fifo), result)
    assert result.gap_report.has_blocking()
    with pytest.raises(ValueError):
        adapter.parse_mesh(str(fifo))
    assert adapter.parse_solution_csv(str(fifo)) == ({}, {})
    assert not adapter.import_results(str(fifo), _result())


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO support")
def test_fifo_cfg_and_solution_do_not_block_convert(tmp_path):
    _write(tmp_path, "m.su2", MESH)
    os.mkfifo(tmp_path / "m.cfg")
    os.mkfifo(tmp_path / "solution.csv")
    result = _result()
    assert Su2Adapter().convert(str(tmp_path / "m.su2"), result)


def test_invalid_utf8_mesh_and_cfg_rejected(tmp_path):
    mesh = tmp_path / "m.su2"
    mesh.write_bytes(b"NDIME= 2\n\xff\xfe\n")
    with pytest.raises(ValueError):
        Su2Adapter().parse_mesh(str(mesh))
    cfg = tmp_path / "c.cfg"
    cfg.write_bytes(b"SOLVER= \xff\n")
    adapter = Su2Adapter()
    assert adapter.parse_config(_write(tmp_path, "g.cfg", "MACH_NUMBER= 0.5\n"))
    with pytest.raises(ValueError):
        adapter.parse_config(str(cfg))
    # Previous parse untouched.
    assert adapter._cfg_params == {"MACH_NUMBER": "0.5"}


# --- mesh parsing bounds / atomicity ---------------------------------


@pytest.mark.parametrize(
    "text",
    [
        MESH.replace("wall", "w" * 5000),
        MESH.replace("wall", "wa\x01ll"),
        MESH.replace("NELEM= 1", "NELEM= " + "9" * 5000),
        MESH.replace("NELEM= 1", "NELEM= 100000001"),
        MESH.replace("0 0 0", "0." + "0" * 500 + " 0 0"),
        MESH.replace("5 0 1 2 0", "5 0 1 2 " + "9" * 5000),
    ],
)
def test_mesh_rejects_unbounded_or_unclean(tmp_path, text):
    mesh = _write(tmp_path, "m.su2", text)
    with pytest.raises(ValueError) as excinfo:
        Su2Adapter().parse_mesh(mesh)
    # Clean ValueError, not a raw pydantic ValidationError echoing input.
    assert type(excinfo.value) is ValueError
    assert len(str(excinfo.value)) <= 1024


def test_failed_mesh_parse_preserves_previous(tmp_path):
    adapter = Su2Adapter()
    assert adapter.parse_mesh(_write(tmp_path, "m.su2", MESH))
    bad = _write(tmp_path, "bad.su2", MESH.replace("5 0 1 2 0", "5 0 1 99 0"))
    with pytest.raises(ValueError):
        adapter.parse_mesh(bad)
    assert len(adapter._points) == 3
    assert len(adapter._elements) == 1
    assert [b["name"] for b in adapter._boundaries] == ["wall"]
    assert adapter.setup.mesh_info.n_cells == 1
    assert len(adapter.setup.boundary_conditions) == 1


# --- config bounds / atomicity ---------------------------------------


@pytest.mark.parametrize(
    "text",
    [
        "SOLVER= EULER\nCUSTOM= " + "x" * 5000 + "\n",
        "KIND_TURB_MODEL= " + "x" * 5000 + "\n",
        "LINEAR_SOLVER= " + "x" * 5000 + "\n",
        "CUSTOM= a\x01b\n",
        "K" * 5000 + "= v\n",
    ],
)
def test_config_rejects_unrepresentable_without_mutation(tmp_path, text):
    adapter = Su2Adapter()
    assert adapter.parse_config(_write(tmp_path, "g.cfg", "MACH_NUMBER= 0.5\n"))
    assert not adapter.parse_config(_write(tmp_path, "b.cfg", text))
    assert adapter._cfg_params == {"MACH_NUMBER": "0.5"}
    assert adapter.setup.initial_condition.velocity == 170.0
    assert adapter.setup.turbulence_model == "laminar"


def test_config_too_many_keys_rejected(tmp_path):
    text = "\n".join(f"KEY_{i}= v" for i in range(100_001)) + "\n"
    assert not Su2Adapter().parse_config(_write(tmp_path, "c.cfg", text))


# --- solution CSV bounds / copies ------------------------------------


def test_solution_csv_huge_field_rejected_cleanly(tmp_path):
    csv_file = _write(tmp_path, "s.csv", "Density\n" + "1" * 200_000 + "\n")
    assert Su2Adapter().parse_solution_csv(csv_file) == ({}, {})


def test_solution_csv_too_many_columns_rejected(tmp_path):
    header = ",".join(f"C{i}" for i in range(100_001))
    csv_file = _write(tmp_path, "s.csv", header + "\n" + ",".join(["1"] * 100_001))
    assert Su2Adapter().parse_solution_csv(csv_file) == ({}, {})


def test_solution_csv_fields_are_copies(tmp_path):
    csv_file = _write(
        tmp_path,
        "s.csv",
        "Density,Velocity_x,Velocity_y,Velocity_z\n1.2,3,4,5\n",
    )
    scalars, vectors = Su2Adapter().parse_solution_csv(csv_file)
    scalars["Density"][0] = 99.0
    vectors["Velocity"][0, 0] = 99.0
    scalars2, vectors2 = Su2Adapter().parse_solution_csv(csv_file)
    assert scalars2["Density"][0] == 1.2
    assert vectors2["Velocity"][0, 0] == 3.0
    assert not np.shares_memory(scalars["Density"], vectors["Velocity"])


# --- convert state / aliasing / gap ----------------------------------


def test_convert_resets_stale_state_and_copies(tmp_path):
    _write(tmp_path, "m.su2", MESH)
    _write(tmp_path, "m.cfg", "MACH_NUMBER= 0.5\n")
    adapter = Su2Adapter()
    result = _result()
    assert adapter.convert(str(tmp_path / "m.su2"), result)
    assert result.source is not adapter.setup.source
    assert result.mesh["points"] is not adapter._mesh["points"]
    result.mesh["points"][0, 0] = 99.0
    assert adapter._mesh["points"][0, 0] == 0.0
    result.scalar_fields = [("Density", np.array([1.0]))]

    # Second conversion, mesh only in another directory: no stale cfg,
    # fields, mesh or setup from the first conversion.
    other = tmp_path / "other"
    other.mkdir()
    (other / "n.su2").write_text(MESH, encoding="utf-8")
    assert adapter.convert(str(other / "n.su2"), result)
    assert adapter._cfg_params == {}
    assert result.scalar_fields == []
    assert result.setup.initial_condition.velocity == 0.0

    # Failed conversion leaves no stale mesh/setup/fields behind.
    (other / "bad.su2").write_text("NDIME= 2\n", encoding="utf-8")
    assert not adapter.convert(str(other / "bad.su2"), result)
    assert result.mesh is None
    assert result.setup is None
    assert result.scalar_fields == []


def test_convert_gap_report_full_does_not_crash(tmp_path):
    _write(tmp_path, "m.su2", MESH)
    result = _result()
    for i in range(100_000):
        result.gap_report.supported("x", f"k{i}")
    assert Su2Adapter().convert(str(tmp_path / "m.su2"), result)


def test_convert_many_unmapped_cfg_keys_budgeted(tmp_path):
    _write(tmp_path, "m.su2", MESH)
    _write(
        tmp_path,
        "m.cfg",
        "\n".join(f"KEY_{i}= v" for i in range(2000)) + "\n",
    )
    result = _result()
    assert Su2Adapter().convert(str(tmp_path / "m.su2"), result)
    assert len(result.gap_report.findings) < 100_000


def test_import_results_mismatch_and_gap_full(tmp_path):
    adapter = Su2Adapter()
    assert adapter.parse_mesh(_write(tmp_path, "m.su2", MESH))
    result = _result()
    result.scalar_fields = [("Density", np.array([7.0]))]
    bad = _write(tmp_path, "bad.csv", "Density\n1\n2\n")
    assert not adapter.import_results(bad, result)
    assert result.scalar_fields[0][1][0] == 7.0

    good = _write(tmp_path, "good.csv", "Density\n1.5\n")
    # One blocking finding is already recorded; fill to the cap.
    for i in range(99_999):
        result.gap_report.supported("x", f"k{i}")
    assert adapter.import_results(good, result)
    assert result.scalar_fields[0][1][0] == 1.5
    assert result.field_data_source == good
