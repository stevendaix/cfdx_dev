"""Pipeline ``include_results`` must not feed the case file as results.

``SolverAdapter.import_results`` takes a results path. Only OpenFOAM
(case directory) and a Code_Saturne neutral export satisfy that
contract; SU2/Fluent already import their adjacent results file during
``convert()`` and STAR-CCM+ already reports results as unsupported.
Re-calling ``import_results(case_path)`` for them added spurious or
duplicate gap findings (e.g. "No valid fields parsed from SU2
solution.csv: mesh.su2" when a valid solution.csv sat alongside).
"""

from __future__ import annotations

from pathlib import Path

import meshio
import numpy as np
import pytest
from cfdx.io.pipeline import convert, create_adapter, detect_adapter

_SU2_MESH = """\
NDIME= 2
NELEM= 1
5 0 1 2 0
NPOIN= 3
0.0 0.0 0
1.0 0.0 1
0.0 1.0 2
NMARK= 0
"""

_SU2_SOLUTION = (
    '"PointID","x","y","Density","Momentum_x","Momentum_y","Energy"\n'
    "0,0,0,1,0.1,0,2\n"
    "1,1,0,1,0.1,0,2\n"
    "2,0,1,1,0.1,0,2\n"
)


def _findings(result) -> list[tuple[str, str, str, str]]:
    return [
        (f.severity, f.category, f.feature, f.detail)
        for f in result.gap_report.findings
    ]


def test_include_results_su2_no_spurious_gap(tmp_path: Path) -> None:
    case = tmp_path / "mesh.su2"
    case.write_text(_SU2_MESH, encoding="utf-8")
    (tmp_path / "solution.csv").write_text(_SU2_SOLUTION, encoding="utf-8")

    without = convert(case)
    with_results = convert(case, include_results=True)

    assert _findings(with_results) == _findings(without)
    assert not any(
        "mesh.su2" in detail and "solution" in detail.lower()
        for _, _, _, detail in _findings(with_results)
    )


def test_include_results_saturne_xml_no_spurious_gap(tmp_path: Path) -> None:
    case = tmp_path / "case.xml"
    case.write_text(
        '<?xml version="1.0"?><Code_Saturne_GUI></Code_Saturne_GUI>',
        encoding="utf-8",
    )

    without = convert(case, solver="saturne")
    with_results = convert(case, solver="saturne", include_results=True)

    assert _findings(with_results) == _findings(without)


def test_include_results_starccm_no_duplicate_gap(tmp_path: Path) -> None:
    case = tmp_path / "case.sim"
    case.write_bytes(b"\x00" * 64)

    without = convert(case, solver="starccm")
    with_results = convert(case, solver="starccm", include_results=True)

    assert _findings(with_results) == _findings(without)


def _write_vtk_export(path: Path) -> None:
    meshio.Mesh(
        points=np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
        cells=[("triangle", np.array([[0, 1, 2]]))],
        point_data={"pressure": np.array([1.0, 2.0, 3.0])},
    ).write(str(path))


def _write_saturne_case(tmp_path: Path) -> Path:
    case = tmp_path / "case.xml"
    case.write_text(
        '<?xml version="1.0"?><Code_Saturne_GUI></Code_Saturne_GUI>',
        encoding="utf-8",
    )
    return case


def test_include_results_saturne_neutral_export_imports_fields(
    tmp_path: Path,
) -> None:
    export = tmp_path / "results.vtk"
    _write_vtk_export(export)

    result = convert(export, solver="saturne", include_results=True)

    assert [name for name, _ in result.scalar_fields] == ["pressure"]
    assert result.field_data_source == str(export)


def test_include_results_saturne_adjacent_export_imports_fields(
    tmp_path: Path,
) -> None:
    case = _write_saturne_case(tmp_path)
    export = tmp_path / "results.VTK"
    _write_vtk_export(export)
    (tmp_path / "not_an_export.vtk").mkdir()

    without = convert(case, solver="saturne")
    # The adjacent export is detected: no false "no neutral export" block.
    assert not any(feature == "neutral_mesh" for _, _, feature, _ in _findings(without))
    assert without.scalar_fields == []

    with_results = convert(case, solver="saturne", include_results=True)
    assert [name for name, _ in with_results.scalar_fields] == ["pressure"]
    assert with_results.field_data_source == str(export)


def test_include_results_saturne_case_directory_imports_fields(
    tmp_path: Path,
) -> None:
    _write_saturne_case(tmp_path)
    export = tmp_path / "results.vtk"
    _write_vtk_export(export)

    result = convert(tmp_path, solver="saturne", include_results=True)

    assert [name for name, _ in result.scalar_fields] == ["pressure"]
    assert result.field_data_source == str(export)


def test_include_results_saturne_ambiguous_exports_import_none(
    tmp_path: Path,
) -> None:
    case = _write_saturne_case(tmp_path)
    _write_vtk_export(tmp_path / "a.vtk")
    _write_vtk_export(tmp_path / "b.vtu")

    result = convert(case, solver="saturne", include_results=True)

    assert result.scalar_fields == []
    assert any(
        "none was imported automatically" in detail
        for _, _, _, detail in _findings(result)
    )


def test_detect_openfoam_requires_polymesh_directory(tmp_path: Path) -> None:
    case = tmp_path / "case"
    (case / "constant").mkdir(parents=True)
    (case / "constant" / "polyMesh").write_text("not a mesh", encoding="utf-8")
    assert detect_adapter(case) is None

    (case / "constant" / "polyMesh").unlink()
    (case / "constant" / "polyMesh").mkdir()
    assert detect_adapter(case) == "openfoam"


@pytest.mark.parametrize(
    ("content", "expected"),
    [
        ('(1 "COMPILED")\n', "fluent"),
        ('\ufeff(1 "COMPILED")\n', "fluent"),
        ("NDIME= 2\nNELEM= 1\n", "su2"),
        ("NDIME=3\n", "su2"),
        ('<Case name="saturne_test">\n', "saturne"),
        ('case.set("model", "k-epsilon")\n', "saturne"),
        # Prose / unrelated markup mentioning the keywords is not a case.
        ("NDIME= is a SU2 keyword\n", None),
        ("<casestudy>hi</casestudy>\n", None),
        ("see the case.set documentation\n", None),
        ("plain text\n", None),
    ],
)
def test_detect_adapter_content(
    tmp_path: Path, content: str, expected: str | None
) -> None:
    case = tmp_path / "casefile"
    case.write_text(content, encoding="utf-8")
    assert detect_adapter(case) == expected


def test_create_adapter_name_normalisation() -> None:
    assert type(create_adapter(" SU2 ")).__name__ == "Su2Adapter"
    with pytest.raises(ValueError, match="Unknown solver"):
        create_adapter("unknown")
    with pytest.raises(TypeError, match="must be a string"):
        create_adapter(None)  # type: ignore[arg-type]


def test_adapter_detection_reads_only_the_head(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Detection must not load a whole (possibly multi-GB) case file.

    ``read_text()[:N]`` reads the entire file to inspect its head; the
    adapters and the converter sniff now read bounded bytes instead.
    """
    from cfdx.io.adapters.fluent import FluentAdapter
    from cfdx.io.adapters.saturne import SaturneAdapter
    from cfdx.io.adapters.su2 import Su2Adapter
    from cfdx.io.converter import detect_solver
    from cfdx.io.schema import SourceInfo

    padding = "x" * 100_000
    fluent = tmp_path / "case.cas"
    fluent.write_text(f'(1 "COMPILED")\n{padding}', encoding="utf-8")
    saturne = tmp_path / "case.xml"
    saturne.write_text(f'<Case name="saturne_test">\n{padding}', encoding="utf-8")
    su2 = tmp_path / "mesh.su2"
    su2.write_text(f"NDIME= 2\n{padding}", encoding="utf-8")
    sniff = tmp_path / "casefile"
    sniff.write_text(f"NDIME= 2\n{padding}", encoding="utf-8")

    def _no_read_text(self: Path, *args: object, **kwargs: object) -> str:
        raise AssertionError("detection loaded the whole file via read_text()")

    monkeypatch.setattr(Path, "read_text", _no_read_text)
    assert FluentAdapter().detect_source(str(fluent), SourceInfo())
    assert SaturneAdapter().detect_source(str(saturne), SourceInfo())
    assert Su2Adapter().detect_source(str(su2), SourceInfo())
    assert detect_solver(sniff) == "su2"
