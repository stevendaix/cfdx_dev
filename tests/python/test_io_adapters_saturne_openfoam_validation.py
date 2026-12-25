"""Validation regressions for the Code_Saturne and OpenFOAM adapters.

Every case here was confirmed by execution against the previous code:
stale/duplicated state on re-parse, substring BC classification,
comment/string ``case.set`` extraction, silently dropped time controls,
non-finite imported fields, and OpenFOAM crashes (MemoryError on a huge
owner id, OverflowError on endTime=inf, AttributeError on a non-dict
turbulence entry) instead of gap reports.
"""

import numpy as np
import pytest
from cfdx.io.adapters.openfoam import OpenFOAMAdapter
from cfdx.io.adapters.saturne import SaturneAdapter
from cfdx.io.interfaces import ConversionResult, SourceInfo
from cfdx.io.schema import BCType, BCValueType


def _saturne_xml(tmp_path, body, name="case.xml"):
    path = tmp_path / name
    path.write_text(body, encoding="utf-8")
    return path


# ---------------------------------------------------------------- Saturne


def test_saturne_reparse_replaces_state(tmp_path):
    path = _saturne_xml(
        tmp_path,
        '<Case><model turbulence_model="KEPSILON"/>'
        '<material name="air" density="1.2" viscosity="1e-5"/>'
        '<boundary name="inlet" type="inlet"/></Case>',
    )
    adapter = SaturneAdapter()
    assert adapter.parse_xml_setup(str(path))
    assert adapter.parse_xml_setup(str(path))
    assert len(adapter._entries) == 1
    assert len(adapter.setup.boundary_conditions) == 1
    assert len(adapter.setup.materials) == 1


def test_saturne_failed_reparse_leaves_no_stale_setup(tmp_path):
    good = _saturne_xml(
        tmp_path,
        '<Case><model turbulence_model="KEPSILON"/>'
        '<boundary name="inlet" type="inlet"/></Case>',
        "good.xml",
    )
    bad = _saturne_xml(
        tmp_path, '<Case><material name="x" density="-1"/></Case>', "bad.xml"
    )
    adapter = SaturneAdapter()
    assert adapter.parse_xml_setup(str(good))
    assert not adapter.parse_xml_setup(str(bad))
    assert adapter.setup.boundary_conditions == []
    assert adapter.setup.materials == []
    assert adapter.setup.turbulence_model == "laminar"


def test_saturne_time_controls_applied_and_validated(tmp_path):
    path = _saturne_xml(
        tmp_path, "<Case><time_step>0.01</time_step><end_time>2.5</end_time></Case>"
    )
    adapter = SaturneAdapter()
    assert adapter.parse_xml_setup(str(path))
    assert adapter.setup.time_step == pytest.approx(0.01)
    assert adapter.setup.end_time == pytest.approx(2.5)

    for body in (
        "<Case><time_step>nan</time_step></Case>",
        "<Case><time_step>0</time_step></Case>",
        "<Case><end_time>-5</end_time></Case>",
        "<Case><transient>maybe</transient></Case>",
        "<Case><energy_model>banana</energy_model></Case>",
        "<Case><physics_model>quantum</physics_model></Case>",
        (
            '<Case><model turbulence_model="a" turbulence_model2="b"/>'
            "<turbulence_model>c</turbulence_model></Case>"
        ),
    ):
        bad = _saturne_xml(tmp_path, body, "bad.xml")
        assert not SaturneAdapter().parse_xml_setup(str(bad)), body


def test_saturne_bc_classification_uses_tokens(tmp_path):
    path = _saturne_xml(
        tmp_path,
        "<Case>"
        '<boundary name=" a " type="asymmetric"/>'
        '<boundary name="b" type="wallpaper"/>'
        '<boundary name="c" type="farm"/>'
        '<boundary name="d" type="inlet_wall"/>'
        '<boundary name="e" type="far_field"/>'
        '<boundary name="f" type="symmetryPlane"/>'
        "</Case>",
    )
    adapter = SaturneAdapter()
    assert adapter.parse_xml_setup(str(path))
    got = {bc.patch_name: bc.type for bc in adapter.setup.boundary_conditions}
    assert got == {
        "a": BCType.UNKNOWN,
        "b": BCType.UNKNOWN,
        "c": BCType.UNKNOWN,
        "d": BCType.WALL,
        "e": BCType.OUTLET,
        "f": BCType.SYMMETRY,
    }


def test_saturne_duplicate_bc_and_material_rejected(tmp_path):
    dup_bc = _saturne_xml(
        tmp_path,
        '<Case><boundary name="a" type="wall"/>'
        '<boundary name="A" type="inlet"/></Case>',
        "dup_bc.xml",
    )
    assert not SaturneAdapter().parse_xml_setup(str(dup_bc))
    dup_mat = _saturne_xml(
        tmp_path,
        '<Case><material name="air" density="1"/>'
        '<material name="air" density="2"/></Case>',
        "dup_mat.xml",
    )
    assert not SaturneAdapter().parse_xml_setup(str(dup_mat))
    unnamed = _saturne_xml(
        tmp_path, '<Case><boundary type="wall"/></Case>', "unnamed.xml"
    )
    assert not SaturneAdapter().parse_xml_setup(str(unnamed))


def test_saturne_material_viscosity_alias(tmp_path):
    path = _saturne_xml(
        tmp_path,
        '<Case><material name="air" density="1.2" dynamic_viscosity="1.8e-5"/></Case>',
    )
    adapter = SaturneAdapter()
    assert adapter.parse_xml_setup(str(path))
    assert adapter.setup.materials[0].dynamic_viscosity == pytest.approx(1.8e-5)


def test_saturne_python_extraction_ignores_comments_and_strings(tmp_path):
    script = tmp_path / "case.py"
    script.write_text(
        '# case.set("turbulence_model", "k-omega")\n'
        's = \'case.set("energy_model", "yes")\'\n'
        'mycase.set("transient", "yes")\n'
        'case.set("turbulence_model", "k-epsilon")\n',
        encoding="utf-8",
    )
    adapter = SaturneAdapter()
    assert adapter.parse_python_setup(str(script))
    assert [(e["key"], e["value"]) for e in adapter._entries] == [
        ("turbulence_model", "k-epsilon")
    ]
    assert adapter.setup.energy_model == "isothermal"
    assert not adapter.setup.transient
    # Re-parse replaces, never duplicates.
    assert adapter.parse_python_setup(str(script))
    assert len(adapter._entries) == 1
    # A missing file clears the previous extraction.
    assert not adapter.parse_python_setup(str(tmp_path / "nope.py"))
    assert adapter._entries == []
    assert adapter._python_extraction["status"] == "not_attempted"


def test_saturne_python_conflicting_duplicates_not_last_wins(tmp_path):
    script = tmp_path / "case.py"
    script.write_text(
        'case.set("turbulence_model", "k-epsilon")\n'
        'case.set("turbulence_model", "spalart")\n',
        encoding="utf-8",
    )
    adapter = SaturneAdapter()
    assert adapter.parse_python_setup(str(script))
    assert adapter.setup.turbulence_model == "laminar"
    assert adapter._python_extraction["status"] == "partial"


def test_saturne_python_literal_bool_and_number(tmp_path):
    script = tmp_path / "case.py"
    script.write_text(
        'case.set("transient", True)\ncase.set("time_step", 0.25)\n',
        encoding="utf-8",
    )
    adapter = SaturneAdapter()
    assert adapter.parse_python_setup(str(script))
    assert adapter.setup.transient
    assert adapter.setup.time_step == pytest.approx(0.25)


def test_saturne_detect_requires_real_marker(tmp_path):
    html = _saturne_xml(tmp_path, "<html><!-- saturne --><caseStudy/></html>", "w.xml")
    assert not SaturneAdapter().detect_source(str(html), SourceInfo())
    script = tmp_path / "script.py"
    script.write_text("cs_x = 1\n", encoding="utf-8")
    assert not SaturneAdapter().detect_source(str(script), SourceInfo())
    upper = _saturne_xml(
        tmp_path, '<Case><model turbulence_model="KEPSILON"/></Case>', "CASE.XML"
    )
    assert SaturneAdapter().detect_source(str(upper), SourceInfo())
    adapter = SaturneAdapter()
    adapter.convert(str(upper), ConversionResult(source=SourceInfo()))
    assert adapter.setup.turbulence_model == "k_epsilon"


def test_saturne_convert_twice_no_duplicate_bc(tmp_path):
    (tmp_path / "case.xml").write_text(
        '<Case><boundary name="inlet" type="inlet"/></Case>', encoding="utf-8"
    )
    (tmp_path / "mesh.vtk").write_text("x", encoding="utf-8")
    adapter = SaturneAdapter()
    first = ConversionResult(source=SourceInfo())
    adapter.convert(str(tmp_path), first)
    second = ConversionResult(source=SourceInfo())
    adapter.convert(str(tmp_path), second)
    assert len(first.setup.boundary_conditions) == 1
    assert len(second.setup.boundary_conditions) == 1


def test_saturne_import_rejects_nonfinite_and_dedupes(tmp_path):
    vtk = tmp_path / "res.vtk"
    vtk.write_text(
        "# vtk DataFile Version 3.0\nres\nASCII\nDATASET UNSTRUCTURED_GRID\n"
        "POINTS 4 float\n0 0 0 1 0 0 0 1 0 1 1 0\n"
        "CELLS 2 8\n3 0 1 2\n3 1 3 2\nCELL_TYPES 2\n5 5\n"
        "POINT_DATA 4\nSCALARS p float\nLOOKUP_TABLE default\nnan inf 1 2\n"
        "VECTORS v float\n0 0 0 0 0 0 0 0 0 0 0 0\n",
        encoding="utf-8",
    )
    adapter = SaturneAdapter()
    result = ConversionResult(source=SourceInfo())
    assert adapter.import_results(str(vtk), result)
    assert result.scalar_fields == []
    assert [name for name, _ in result.vec_fields] == ["v"]
    assert adapter.import_results(str(vtk), result)
    assert [name for name, _ in result.vec_fields] == ["v"]


# ---------------------------------------------------------------- OpenFOAM

_BOUNDARY = (
    "3\n(inlet { type patch; nFaces 1; startFace 0; } "
    "outlet { type patch; nFaces 1; startFace 1; } "
    "walls { type wall; nFaces 2; startFace 2; })\n"
)


def _openfoam_case(tmp_path, name="case", boundary=_BOUNDARY, owner=None, zero=None):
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
    (poly / "owner").write_text(owner or "4\n(0 0 0 0)\n", encoding="utf-8")
    (poly / "neighbour").write_text("0\n()\n", encoding="utf-8")
    if boundary is not None:
        (poly / "boundary").write_text(boundary, encoding="utf-8")
    if zero:
        zero_dir = case / "0"
        zero_dir.mkdir()
        for filename, content in zero.items():
            (zero_dir / filename).write_text(content, encoding="utf-8")
    return case


def test_openfoam_detect_and_convert_twice(tmp_path):
    case = _openfoam_case(tmp_path)
    adapter = OpenFOAMAdapter()
    info = SourceInfo()
    assert adapter.detect_source(str(case), info)
    assert info.solver == "OpenFOAM"
    first = ConversionResult(source=SourceInfo())
    assert adapter.convert(str(case), first)
    second = ConversionResult(source=SourceInfo())
    assert adapter.convert(str(case), second)
    assert len(first.setup.boundary_conditions) == 3
    assert len(second.setup.boundary_conditions) == 3
    assert first.setup is not second.setup
    wall = next(
        bc for bc in second.setup.boundary_conditions if bc.patch_name == "walls"
    )
    assert wall.type is BCType.WALL
    assert wall.value_type is BCValueType.WALL_NO_SLIP


def test_openfoam_missing_owner_and_boundary_named(tmp_path):
    case = _openfoam_case(tmp_path, "no_owner")
    (case / "constant" / "polyMesh" / "owner").unlink()
    result = ConversionResult(source=SourceInfo())
    assert not OpenFOAMAdapter().convert(str(case), result)
    assert "owner" in result.gap_report.findings[0].detail

    case = _openfoam_case(tmp_path, "no_boundary", boundary=None)
    result = ConversionResult(source=SourceInfo())
    assert not OpenFOAMAdapter().convert(str(case), result)
    assert "boundary" in result.gap_report.findings[0].detail


def test_openfoam_huge_owner_id_is_error_not_memoryerror(tmp_path):
    case = _openfoam_case(tmp_path, owner="4\n(0 0 0 100000000)\n")
    result = ConversionResult(source=SourceInfo())
    assert not OpenFOAMAdapter().convert(str(case), result)
    assert "impossible" in result.gap_report.findings[0].detail


def test_openfoam_boundary_junk_and_duplicate_keys_rejected(tmp_path):
    junk = _openfoam_case(
        tmp_path,
        "junk",
        boundary="3\n(inlet { type patch; nFaces 1; startFace 0; } "
        "outlet { type patch; nFaces 1; startFace 1; } "
        "walls { type wall; nFaces 2; startFace 2; } junk!!!)\n",
    )
    assert not OpenFOAMAdapter().convert(
        str(junk), ConversionResult(source=SourceInfo())
    )
    dup = _openfoam_case(
        tmp_path,
        "dup",
        boundary="3\n(inlet { type patch extra; nFaces 1; nFaces 99; "
        "startFace 0; } outlet { type patch; nFaces 1; startFace 1; } "
        "walls { type wall; nFaces 2; startFace 2; })\n",
    )
    assert not OpenFOAMAdapter().convert(
        str(dup), ConversionResult(source=SourceInfo())
    )


def test_openfoam_field_comment_does_not_win(tmp_path):
    case = _openfoam_case(
        tmp_path,
        zero={
            "p": "FoamFile { class volScalarField; }\n"
            "// internalField uniform 999;\n"
            "internalField uniform 3;\nboundaryField {}\n"
        },
    )
    result = ConversionResult(source=SourceInfo())
    assert OpenFOAMAdapter().convert(str(case), result)
    assert result.scalar_fields[0][1].tolist() == [3.0]


def test_openfoam_dictionaries_never_crash(tmp_path, monkeypatch):
    import cfdx.io.openfoam_case_reader as reader

    case = _openfoam_case(tmp_path)
    for dictionaries in (
        {
            "system/controlDict": {"deltaT": 0.1, "endTime": float("inf")},
            "system/fvSchemes": {"ddtSchemes": {"default": "Euler"}},
        },
        {"system/controlDict": {"deltaT": True, "endTime": float("nan")}},
        {"system/controlDict": {"deltaT": float("inf"), "endTime": 10}},
        {"constant/turbulenceProperties": {"simulationType": "RAS", "RAS": "k"}},
    ):
        monkeypatch.setattr(
            reader, "read_openfoam_dictionaries", lambda _, d=dictionaries: d
        )
        adapter = OpenFOAMAdapter()
        assert adapter.convert(str(case), ConversionResult(source=SourceInfo()))
        assert np.isfinite(adapter.setup.time_step)
        assert np.isfinite(adapter.setup.end_time)

    monkeypatch.setattr(
        reader,
        "read_openfoam_dictionaries",
        lambda _: {
            "constant/turbulenceProperties": {
                "simulationType": "ras",
                "RAS": {"model": "kEpsilon"},
            }
        },
    )
    adapter = OpenFOAMAdapter()
    assert adapter.convert(str(case), ConversionResult(source=SourceInfo()))
    assert adapter.setup.turbulence_model == "kEpsilon"


def test_openfoam_import_results_atomic_and_validated(tmp_path, monkeypatch):
    import cfdx.io.openfoam_case_reader as reader

    case = _openfoam_case(tmp_path)
    adapter = OpenFOAMAdapter()

    monkeypatch.setattr(
        reader,
        "read_openfoam_time_fields",
        lambda *a, **k: {
            "T": {"time": 1.0, "class": "surfaceScalarField", "internal": [1.0]}
        },
    )
    result = ConversionResult(source=SourceInfo())
    result.scalar_fields = [("old", np.array([1.0]))]
    assert not adapter.import_results(str(case), result)
    assert [name for name, _ in result.scalar_fields] == ["old"]

    for internal in (["abc"], [float("nan")], [1.0, 2.0]):
        monkeypatch.setattr(
            reader,
            "read_openfoam_time_fields",
            lambda *a, _i=internal, **k: {
                "p": {"time": 1.0, "class": "volScalarField", "internal": _i}
            },
        )
        result = ConversionResult(source=SourceInfo())
        assert not adapter.import_results(str(case), result)
        assert result.scalar_fields == []


def test_openfoam_patch_type_mapping():
    adapter = OpenFOAMAdapter()
    assert adapter._map_patch_bc("cyclicAMI")[0] is BCType.PERIODIC
    assert adapter._map_patch_bc("wedge")[0] is BCType.EMPTY
    assert adapter._map_patch_bc("processor")[0] is BCType.INTERNAL
    assert adapter._map_patch_bc("inletOutlet")[1] is BCValueType.MIXED
    assert adapter._map_patch_bc("wall") == (
        BCType.WALL,
        BCValueType.WALL_NO_SLIP,
    )
