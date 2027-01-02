"""Fail-closed validation for the TH-03 V21 VTU diagnostic."""

from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pytest

from scripts.qualify_th03_v21 import diagnostic, main, read_ascii_vtu, wall_sign_change

POINTS = "0 0 0 1 0 0 2 0 0 0 1 0 1 1 0 2 1 0"
CONN = "0 1 4 3 1 2 5 4"
OFFSETS = "4 8"
FIELDS = {"p": "10 20", "u_x": "-1 2", "u_y": "0 0", "u_z": "0 0"}


def make_vtu(
    *,
    points: str = POINTS,
    conn: str = CONN,
    offsets: str = OFFSETS,
    n_points: object = 6,
    n_cells: object = 2,
    fields: dict[str, str] | None = None,
    points_attrs: str = 'NumberOfComponents="3"',
    extra_cells: str = "",
    extra_pieces: str = "",
) -> str:
    chosen = FIELDS if fields is None else fields
    field_xml = "".join(
        f'<DataArray type="Float64" Name="{name}" format="ascii">{values}</DataArray>'
        for name, values in chosen.items()
    )
    return f"""<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid"><UnstructuredGrid>
<Piece NumberOfPoints="{n_points}" NumberOfCells="{n_cells}">
<Points><DataArray type="Float64" {points_attrs} format="ascii">{points}</DataArray></Points>
<Cells><DataArray type="Int64" Name="connectivity" format="ascii">{conn}</DataArray>
<DataArray type="Int64" Name="offsets" format="ascii">{offsets}</DataArray>{extra_cells}</Cells>
<CellData>{field_xml}</CellData>
</Piece>{extra_pieces}</UnstructuredGrid></VTKFile>"""


def write_case(
    tmp_path: Path, text: str | None = None, convergence: str | None = None
) -> Path:
    path = tmp_path / "result.vtu"
    path.write_text(make_vtu() if text is None else text, encoding="utf-8")
    if convergence is not None:
        (tmp_path / "convergence.json").write_text(convergence, encoding="utf-8")
    return path


def test_nominal_diagnostic_and_strict_json(tmp_path: Path) -> None:
    path = write_case(
        tmp_path,
        convergence=json.dumps(
            {
                "converged": False,
                "iterations": 7,
                "convergence_reason": "max iterations",
                "history": [
                    {
                        "momentum_equation_residual_rhs_relative": 0.25,
                        "continuity_normalized": 0.5,
                    }
                ],
            }
        ),
    )
    result = diagnostic(path)
    assert result["cells"] == 2
    assert result["physical_qualification"] == "NOT_QUALIFIED"
    assert result["convergence"]["iterations"] == 7
    assert result["convergence"]["last_momentum_rhs_relative"] == 0.25
    json.dumps(result, allow_nan=False)

    output = tmp_path / "report.json"
    assert main([str(path), "--output", str(output)]) == 0
    payload = json.loads(output.read_text(encoding="utf-8"))
    assert payload["results"][0]["cells"] == 2


@pytest.mark.parametrize(
    "text",
    [
        make_vtu(n_points=999),
        make_vtu(n_points="6.0"),
        make_vtu(n_cells=0),
        make_vtu(points_attrs='NumberOfComponents="1"'),
        make_vtu(points=POINTS + " 9"),
        make_vtu(points="0 0 0 1 0 0 2 0 0 0 1 0 1 1 0 2 1 nan"),
        make_vtu(points="0 0 0 1 0 0 2 0 0 0 1 0 1 1 0 2 1 1_0"),
        make_vtu(conn="0 1 4 3 1 2 5 5"),
        make_vtu(conn="0 1 4 4 1 2 5 4"),
        make_vtu(offsets="0 8"),
        make_vtu(offsets="2 8"),
        make_vtu(offsets="4 7"),
        make_vtu(
            extra_cells=(
                '<DataArray type="Int64" Name="connectivity" '
                'format="ascii">0 1 4 3 1 2 5 4</DataArray>'
            )
        ),
        make_vtu(fields={**FIELDS, "extra": "1"}),
        make_vtu(
            fields={
                **FIELDS,
                "k": "1",
                "omega": "1 1",
                "nu_t": "0 0",
                "wall_distance": "0 0",
                "sst_strain_rate": "0 0",
            }
        ),
        make_vtu(
            fields={
                **FIELDS,
                "k": "1 1",
                "omega": "1 1",
                "nu_t": "0 0",
                "wall_distance": "-1 0",
                "sst_strain_rate": "0 0",
            }
        ),
        make_vtu(
            fields={
                **FIELDS,
                "k": "1 1",
                "omega": "1 1",
                "nu_t": "0 0",
                "wall_distance": "0 0",
                "sst_strain_rate": "-1 0",
            }
        ),
        make_vtu().replace('Name="p"', 'Name="p" NumberOfComponents="3"'),
        make_vtu().replace('Name="u_x"', 'Name="p"'),
        make_vtu(extra_pieces=make_vtu().split("<Piece", 1)[1].join(["<Piece", ""])),
        "<!DOCTYPE VTKFile [<!ENTITY x 'boom'>]>" + make_vtu(),
        make_vtu(fields={**FIELDS, "p": "-1e308 1e308", "u_x": "-1e308 1e308"}),
    ],
)
def test_hostile_vtu_rejected(tmp_path: Path, text: str) -> None:
    with pytest.raises(ValueError):
        diagnostic(write_case(tmp_path, text))


@pytest.mark.parametrize(
    "convergence",
    [
        '{"converged": "false"}',
        '{"iterations": true}',
        '{"iterations": -1}',
        '{"iterations": 100000000000}',
        '{"convergence_reason": "bad\\u001b[31m"}',
        '{"history": [42]}',
        '{"history": [{"continuity_normalized": -1}]}',
        '{"history": [{"continuity_normalized": Infinity}]}',
        '{"converged": false, "converged": true}',
        "[1, 2]",
        "not json",
    ],
)
def test_hostile_convergence_rejected(tmp_path: Path, convergence: str) -> None:
    with pytest.raises((TypeError, ValueError)):
        diagnostic(write_case(tmp_path, convergence=convergence))


def test_fifo_and_directory_inputs_rejected(tmp_path: Path) -> None:
    fifo = tmp_path / "fifo.vtu"
    os.mkfifo(fifo)
    with pytest.raises(ValueError):
        read_ascii_vtu(fifo)
    with pytest.raises(ValueError):
        read_ascii_vtu(tmp_path)
    with pytest.raises(ValueError):
        diagnostic(write_case(tmp_path), require_sst="yes")  # type: ignore[arg-type]


@pytest.mark.parametrize(
    ("x", "u"),
    [
        (np.array([[1.0, 2.0]]), np.array([[-1.0, 1.0]])),
        (np.array([1.0, 2.0]), np.array([-1.0 + 1j, 1.0])),
        (np.array(["1", "2"]), np.array([-1.0, 1.0])),
        (np.array([True, True]), np.array([False, True])),
        ([1.0, 2.0], [-1.0, 1.0]),
    ],
)
def test_wall_sign_change_rejects_hostile_arrays(x: object, u: object) -> None:
    with pytest.raises((TypeError, ValueError)):
        wall_sign_change(x, u)  # type: ignore[arg-type]


def test_wall_sign_change_overflow_safe() -> None:
    assert wall_sign_change(np.array([-1e308, 1e308]), np.array([-1e308, 1e308])) == [
        0.0
    ]


def test_cli_refuses_overwrite_symlink_and_duplicate_inputs(tmp_path: Path) -> None:
    path = write_case(tmp_path)
    victim = tmp_path / "victim.json"
    victim.write_text("keep", encoding="utf-8")
    assert main([str(path), "--output", str(victim)]) == 2
    assert victim.read_text(encoding="utf-8") == "keep"

    link = tmp_path / "link.json"
    link.symlink_to(victim)
    assert main([str(path), "--output", str(link)]) == 2
    assert victim.read_text(encoding="utf-8") == "keep"

    output = tmp_path / "new.json"
    assert main([str(path), str(path), "--output", str(output)]) == 2
    assert not output.exists()

    missing_parent = tmp_path / "missing" / "report.json"
    assert main([str(path), "--output", str(missing_parent)]) == 2
    assert not missing_parent.parent.exists()
