"""Fail-closed validation for the BFS SST hotspot VTU audit (v17)."""

from __future__ import annotations

import importlib.util
import json
import os
import signal
from pathlib import Path

import pytest

MODULE = (
    Path(__file__).resolve().parents[2] / "scripts" / "audit_bfs_sst_hotspots_v17.py"
)
SPEC = importlib.util.spec_from_file_location("audit_bfs_sst_hotspots_v17", MODULE)
assert SPEC is not None and SPEC.loader is not None
m = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(m)

FIELDS = {
    "k": "1 2",
    "omega": "4 5",
    "nu_t": "0.01 0.02",
    "sst_strain_rate": "20 30",
    "p": "10 12",
    "u_x": "2 2",
    "u_y": "0 0",
    "u_z": "0 0",
}


def _vtu_text(**overrides: str) -> str:
    fields = dict(FIELDS)
    for name in list(overrides):
        if name in fields:
            fields[name] = overrides.pop(name)
    data = overrides.pop(
        "cell_data",
        "\n".join(
            f'<DataArray Name="{name}" format="ascii">{values}</DataArray>'
            for name, values in fields.items()
        ),
    )
    points = overrides.pop("points", "0 0 0 1 0 0 2 0 0")
    connectivity = overrides.pop("connectivity", "0 1 1 2")
    offsets = overrides.pop("offsets", "2 4")
    piece_attrs = overrides.pop("piece_attrs", 'NumberOfCells="2" NumberOfPoints="3"')
    extra_cells = overrides.pop("extra_cells", "")
    piece = f"""<Piece {piece_attrs}>
<Points><DataArray format="ascii">{points}</DataArray></Points>
<CellData>{data}</CellData>
<Cells><DataArray Name="connectivity" format="ascii">{connectivity}</DataArray>
<DataArray Name="offsets" format="ascii">{offsets}</DataArray>{extra_cells}</Cells>
</Piece>"""
    piece = overrides.pop("piece", piece)
    assert not overrides, overrides
    return (
        '<VTKFile type="UnstructuredGrid"><UnstructuredGrid>'
        f"{piece}</UnstructuredGrid></VTKFile>"
    )


def _write(tmp_path: Path, text: str | None = None, **overrides: str) -> Path:
    path = tmp_path / "a.vtu"
    path.write_text(_vtu_text(**overrides) if text is None else text)
    return path


def _audit(path: Path, **kwargs: object) -> dict:
    params: dict[str, object] = {"rho": 1.0, "nu": 1e-5, "u_ref": 2.0, "k_inlet": 0.1}
    params.update(kwargs)
    return m.audit(path, **params)


def test_nominal_and_producer_shaped(tmp_path: Path) -> None:
    path = _write(tmp_path)
    assert _audit(path, top_n=1)["cells"] == 2
    # Producer shape: type attributes, types/faces/faceoffsets, extra field.
    text = _vtu_text(
        extra_cells=(
            '<DataArray type="UInt8" Name="types" format="ascii">42 42</DataArray>'
            '<DataArray type="UInt64" Name="faces" format="ascii">'
            "2 0 1 2 1 2</DataArray>"
            '<DataArray type="UInt64" Name="faceoffsets" format="ascii">'
            "3 6</DataArray>"
        )
    )
    text = text.replace(
        '<DataArray Name="k" format="ascii">',
        '<DataArray type="Float64" Name="k" format="ascii">'
        "1.000000000000e+00 2.000000000000e+00</DataArray>"
        '<DataArray type="Float64" Name="extra" format="ascii">7 8</DataArray>'
        '<DataArray type="Float64" Name="k_dup_guard" format="ascii">',
    )
    # The replacement above renames the original k array; restore its values.
    text = text.replace(
        '<DataArray type="Float64" Name="k_dup_guard" format="ascii">1 2</DataArray>',
        "",
    )
    text = text.replace(
        '<DataArray Name="connectivity" format="ascii">',
        '<DataArray type="UInt64" Name="connectivity" format="ascii">',
    ).replace(
        '<DataArray Name="offsets" format="ascii">',
        '<DataArray type="UInt64" Name="offsets" format="ascii">',
    )
    path.write_text(text)
    assert _audit(path)["cells"] == 2


@pytest.mark.parametrize(
    "cell_data",
    [
        # Duplicate required field: bad first, good last (last-wins forgery).
        '<DataArray Name="k" format="ascii">-5 -5</DataArray>'
        + "\n".join(
            f'<DataArray Name="{n}" format="ascii">{v}</DataArray>'
            for n, v in FIELDS.items()
        ),
        # Duplicate required field: good first, bad last.
        "\n".join(
            f'<DataArray Name="{n}" format="ascii">{v}</DataArray>'
            for n, v in FIELDS.items()
        )
        + '<DataArray Name="k" format="ascii">9 9</DataArray>',
        # Duplicate extra field.
        "\n".join(
            f'<DataArray Name="{n}" format="ascii">{v}</DataArray>'
            for n, v in FIELDS.items()
        )
        + '<DataArray Name="extra" format="ascii">1 1</DataArray>'
        + '<DataArray Name="extra" format="ascii">2 2</DataArray>',
    ],
)
def test_duplicate_cell_data_fields_rejected(tmp_path: Path, cell_data: str) -> None:
    with pytest.raises(ValueError):
        _audit(_write(tmp_path, cell_data=cell_data))


@pytest.mark.parametrize(
    "mutate",
    [
        lambda t: t.replace(
            '<DataArray Name="offsets"',
            '<DataArray Name="connectivity" format="ascii">0 1 1 2</DataArray>'
            '<DataArray Name="offsets"',
        ),
        lambda t: t.replace(
            "</Cells>",
            '<DataArray Name="offsets" format="ascii">2 4</DataArray></Cells>',
        ),
        lambda t: t.replace(
            "</Points>",
            '<DataArray format="ascii">0 0 0 1 0 0 2 0 0</DataArray></Points>',
        ),
        lambda t: t.replace("</CellData>", "</CellData><CellData></CellData>"),
        lambda t: t.replace("</Cells>", "</Cells><Cells></Cells>"),
        lambda t: t.replace("</Points>", "</Points><Points></Points>"),
        lambda t: t.replace("</Piece>", "</Piece><Piece></Piece>"),
        lambda t: t.replace(
            "</UnstructuredGrid>", "</UnstructuredGrid><UnstructuredGrid/>"
        ),
        lambda t: t.replace('type="UnstructuredGrid"', 'type="PolyData"'),
        lambda t: t.replace("<VTKFile", "<NotVTKFile").replace(
            "</VTKFile>", "</NotVTKFile>"
        ),
    ],
)
def test_duplicate_or_wrong_structure_rejected(tmp_path: Path, mutate) -> None:
    with pytest.raises(ValueError):
        _audit(_write(tmp_path, mutate(_vtu_text())))


@pytest.mark.parametrize(
    "attrs",
    [
        'NumberOfCells="2.0" NumberOfPoints="3"',
        'NumberOfCells="+2" NumberOfPoints="3"',
        'NumberOfCells=" 2" NumberOfPoints="3"',
        'NumberOfCells="02" NumberOfPoints="3"',
        'NumberOfCells="-2" NumberOfPoints="3"',
        'NumberOfCells="0" NumberOfPoints="3"',
        'NumberOfPoints="3"',
        'NumberOfCells="2"',
        'NumberOfCells="999999999999999999999" NumberOfPoints="3"',
        'NumberOfCells="100000001" NumberOfPoints="3"',
        'NumberOfCells="2" NumberOfPoints="4"',
        'NumberOfCells="2" NumberOfPoints="03"',
        'NumberOfCells="2" NumberOfPoints="0"',
    ],
)
def test_piece_counts_strict(tmp_path: Path, attrs: str) -> None:
    with pytest.raises(ValueError):
        _audit(_write(tmp_path, piece_attrs=attrs))


@pytest.mark.parametrize(
    "token",
    ["1_0", "1e-999", "-0.0", "inf", "0x1", "1e999", ".", "1..0", "+.e3"],
)
def test_float_tokens_strict(tmp_path: Path, token: str) -> None:
    with pytest.raises(ValueError):
        _audit(_write(tmp_path, k=f"{token} 2"))


@pytest.mark.parametrize(
    "overrides",
    [
        {"connectivity": "0.0 1 1 2"},
        {"connectivity": "0 1e0 1 2"},
        {"connectivity": "+0 1 1 2"},
        {"connectivity": "00 1 1 2"},
        {"connectivity": "-0 1 1 2"},
        {"offsets": "2.0 4"},
        {"offsets": "2 4e0"},
        {"offsets": "02 4"},
        {"connectivity": "0 0 1 2"},  # duplicate point in a cell
        {"connectivity": "0 1 2", "offsets": "1 3"},  # one-point cell
        {"extra_cells": '<DataArray Name="types" format="ascii">42</DataArray>'},
        {"extra_cells": '<DataArray Name="types" format="ascii">42.0 42</DataArray>'},
        {"extra_cells": '<DataArray Name="faceoffsets" format="ascii">3 3</DataArray>'},
    ],
)
def test_topology_tokens_and_shape_strict(tmp_path: Path, overrides: dict) -> None:
    with pytest.raises(ValueError):
        _audit(_write(tmp_path, **overrides))


@pytest.mark.parametrize(
    "mutate",
    [
        lambda t: t.replace(
            '<DataArray Name="k" format="ascii">',
            '<DataArray Name="k" format="binary">',
        ),
        lambda t: t.replace(
            '<DataArray Name="k" format="ascii">', '<DataArray Name="k">'
        ),
        lambda t: t.replace(
            '<DataArray Name="k" format="ascii">',
            '<DataArray Name="k" format="ASCII">',
        ),
        lambda t: t.replace(
            '<DataArray Name="k" format="ascii">',
            '<DataArray type="Float32" Name="k" format="ascii">',
        ),
        lambda t: t.replace(
            '<DataArray Name="connectivity" format="ascii">',
            '<DataArray type="Int64" Name="connectivity" format="ascii">',
        ),
        lambda t: t.replace(
            '<DataArray Name="k" format="ascii">',
            '<DataArray Name="k" NumberOfComponents="3" format="ascii">',
        ),
        lambda t: t.replace(
            "<Points><DataArray format=",
            '<Points><DataArray NumberOfComponents="2" format=',
        ),
        lambda t: t.replace(
            '<DataArray Name="offsets" format="ascii">',
            '<DataArray Name="offsets" NumberOfComponents="2" format="ascii">',
        ),
    ],
)
def test_array_attributes_strict(tmp_path: Path, mutate) -> None:
    with pytest.raises(ValueError):
        _audit(_write(tmp_path, mutate(_vtu_text())))


def test_doctype_entity_and_non_utf8_rejected(tmp_path: Path) -> None:
    laughs = (
        '<?xml version="1.0"?><!DOCTYPE VTKFile [<!ENTITY a "xxxxxxxxxx">'
        '<!ENTITY b "&a;&a;&a;&a;&a;&a;&a;&a;&a;&a;">]>'
        + _vtu_text().replace(">1 2<", ">&b;<")
    )
    with pytest.raises(ValueError):
        _audit(_write(tmp_path, laughs))
    path = tmp_path / "bad.vtu"
    path.write_bytes(b"\xff\xfe" + _vtu_text().encode())
    with pytest.raises(ValueError):
        _audit(path)


def test_symlink_and_fifo_input_rejected(tmp_path: Path) -> None:
    target = _write(tmp_path)
    link = tmp_path / "link.vtu"
    link.symlink_to(target)
    with pytest.raises(ValueError):
        _audit(link)
    fifo = tmp_path / "fifo.vtu"
    os.mkfifo(fifo)

    def _alarm(signum, frame):
        raise TimeoutError("FIFO read blocked")

    previous = signal.signal(signal.SIGALRM, _alarm)
    signal.setitimer(signal.ITIMER_REAL, 5)
    try:
        with pytest.raises(ValueError):
            _audit(fifo)
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)


def test_size_cap_enforced(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    path = _write(tmp_path)
    monkeypatch.setattr(m, "MAX_VTU_BYTES", 16)
    with pytest.raises(ValueError):
        _audit(path)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"rho": True},
        {"rho": "1.0"},
        {"rho": float("nan")},
        {"nu": None},
        {"u_ref": float("inf")},
        {"top_n": True},
        {"top_n": 1.0},
        {"top_n": "2"},
        {"top_n": 0},
        {"top_n": -1},
        {"top_n": 10**9},
    ],
)
def test_parameter_types_strict(tmp_path: Path, kwargs: dict) -> None:
    with pytest.raises(ValueError):
        _audit(_write(tmp_path), **kwargs)


def test_q_ref_overflow_and_centroid_overflow(tmp_path: Path) -> None:
    path = _write(tmp_path, k="0 0")
    with pytest.raises(ValueError):
        _audit(path, rho=1e308, u_ref=1e308)
    path = _write(tmp_path, points="1e308 0 0 1e308 0 0 2 0 0")
    with pytest.raises(ValueError):
        _audit(path)


def _cli(tmp_path: Path, *extra: str) -> tuple[int, Path, Path]:
    vtu = _write(tmp_path)
    out = tmp_path / "out.json"
    rc = m.main(["--vtu", str(vtu), "--output", str(out), *extra])
    return rc, vtu, out


def test_cli_nominal_and_parent_creation(tmp_path: Path) -> None:
    rc, _, out = _cli(tmp_path)
    assert rc == 0
    assert json.loads(out.read_text())["cells"] == 2
    vtu = tmp_path / "a.vtu"
    nested = tmp_path / "new" / "dir" / "out.json"
    assert m.main(["--vtu", str(vtu), "--output", str(nested)]) == 0
    assert nested.exists()


@pytest.mark.parametrize(
    "argv_tail",
    [
        ["--rho", "1_0"],
        ["--rho", "nan"],
        ["--rho", "1e999"],
        ["--top", "02"],
        ["--top", "+2"],
        ["--top", "1_0"],
        ["--rho", "1", "--rho", "2"],
        ["--top", "1", "--top=2"],
    ],
)
def test_cli_bad_values_and_duplicates_rc2(tmp_path: Path, argv_tail: list) -> None:
    rc, _, out = _cli(tmp_path, *argv_tail)
    assert rc == 2
    assert not out.exists()


def test_cli_abbreviation_and_errors_rc2_no_traceback(
    tmp_path: Path, capsys: pytest.CaptureFixture
) -> None:
    vtu = _write(tmp_path)
    out = tmp_path / "out.json"
    assert m.main(["--vt", str(vtu), "--output", str(out)]) == 2
    assert m.main(["--vtu", str(tmp_path / "missing.vtu"), "--output", str(out)]) == 2
    bad = tmp_path / "bad.vtu"
    bad.write_text("not xml")
    assert m.main(["--vtu", str(bad), "--output", str(out)]) == 2
    assert "Traceback" not in capsys.readouterr().err


def test_cli_output_refuses_input_and_symlink(tmp_path: Path) -> None:
    vtu = _write(tmp_path)
    before = vtu.read_text()
    assert m.main(["--vtu", str(vtu), "--output", str(vtu)]) == 2
    assert vtu.read_text() == before
    target = tmp_path / "target.json"
    target.write_text("keep")
    link = tmp_path / "link.json"
    link.symlink_to(target)
    assert m.main(["--vtu", str(vtu), "--output", str(link)]) == 2
    assert target.read_text() == "keep"
    # Existing regular output is replaced.
    target.write_text("old")
    assert m.main(["--vtu", str(vtu), "--output", str(target)]) == 0
    assert json.loads(target.read_text())["cells"] == 2
