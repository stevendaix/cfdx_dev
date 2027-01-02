from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (
    Path(__file__).resolve().parents[2]
    / "scripts"
    / "audit_bfs_unqualified_fields_v16.py"
)
SPEC = importlib.util.spec_from_file_location("bfs_field_audit_v16_validation", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
AUDIT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(AUDIT)

FIELDS = {
    "k": "1.0 2.0",
    "omega": "4.0 5.0",
    "nu_t": "0.1 0.2",
    "u_x": "-1.0 2.0",
    "u_y": "0.0 0.0",
    "u_z": "0.0 0.0",
    "p": "2.0 3.0",
    "wall_distance": "0.1 0.2",
}
POINTS = " ".join(
    f"{x}.0 {y}.0 {z}.0" for x in (0, 1, 2) for y in (0, 1) for z in (0, 1)
)
# Two unit cubes: points are x-major blocks of four (y,z in {0,1}^2).
CONNECTIVITY = "0 1 2 3 4 5 6 7 4 5 6 7 8 9 10 11"


def _faces(base: int) -> list[int]:
    # Cube faces in (y,z) block indexing: x- , x+ , y- , y+ , z- , z+.
    quads = [
        (0, 1, 3, 2),
        (4, 6, 7, 5),
        (0, 4, 5, 1),
        (2, 3, 7, 6),
        (0, 2, 6, 4),
        (1, 5, 7, 3),
    ]
    out = [6]
    for quad in quads:
        out.append(4)
        out.extend(base + i for i in quad)
    return out


FACES = " ".join(str(v) for v in _faces(0) + _faces(4))
FACE_OFFSETS = "31 62"


def _vtu(**overrides: str) -> str:
    fields = dict(FIELDS)
    for key in list(overrides):
        if key in fields:
            fields[key] = overrides.pop(key)
    arrays = "".join(
        f'<DataArray type="Float64" Name="{key}" format="ascii">\n{value}\n</DataArray>\n'
        for key, value in fields.items()
    )
    parts = {
        "decl": '<?xml version="1.0"?>\n',
        "root_attrs": (
            'type="UnstructuredGrid" version="1.0" '
            'byte_order="LittleEndian" header_type="UInt64"'
        ),
        "field_data": "",
        "piece_attrs": 'NumberOfPoints="12" NumberOfCells="2"',
        "points": POINTS,
        "connectivity": CONNECTIVITY,
        "offsets": "8 16",
        "types": "42 42",
        "faces": FACES,
        "faceoffsets": FACE_OFFSETS,
        "cell_data": arrays,
        "point_data": "",
        "extra_piece": "",
        "extra_grid": "",
    }
    parts.update(overrides)
    return (
        f"{parts['decl']}<VTKFile {parts['root_attrs']}>\n<UnstructuredGrid>\n"
        f"{parts['field_data']}"
        f"<Piece {parts['piece_attrs']}>\n"
        f'<Points><DataArray type="Float64" NumberOfComponents="3" '
        f'format="ascii">\n{parts["points"]}\n</DataArray></Points>\n'
        f"<Cells>"
        f'<DataArray type="UInt64" Name="connectivity" format="ascii">'
        f"{parts['connectivity']}</DataArray>"
        f'<DataArray type="UInt64" Name="offsets" format="ascii">'
        f"{parts['offsets']}</DataArray>"
        f'<DataArray type="UInt8" Name="types" format="ascii">'
        f"{parts['types']}</DataArray>"
        f'<DataArray type="UInt64" Name="faces" format="ascii">'
        f"{parts['faces']}</DataArray>"
        f'<DataArray type="UInt64" Name="faceoffsets" format="ascii">'
        f"{parts['faceoffsets']}</DataArray>"
        f"</Cells>\n"
        f"<CellData>{parts['cell_data']}</CellData>\n"
        f"{parts['point_data']}{parts['extra_piece']}"
        f"</Piece>{parts['extra_grid']}</UnstructuredGrid></VTKFile>\n"
    )


def _write(tmp_path: Path, text: str | None = None) -> Path:
    path = tmp_path / "snapshot.vtu"
    path.write_text(_vtu() if text is None else text, encoding="utf-8")
    return path


def _run(path, **kwargs):
    params = {"u_ref": 4.0, "molecular_nu": 0.01, "inlet_k": 0.01, "inlet_omega": 1.0}
    params.update(kwargs)
    return AUDIT.audit_vtu(path, **params)


def test_producer_form_accepted(tmp_path):
    report = _run(_write(tmp_path))
    assert report["cells"] == 2
    assert list(report["fields"])[:8] == list(FIELDS)
    assert report["diagnostic_ratios"]["negative_u_x_cells"] == 1


def test_field_and_point_data_accepted(tmp_path):
    text = _vtu(
        field_data=(
            "<FieldData>"
            '<DataArray type="Float64" Name="physical_time" '
            'NumberOfTuples="1" format="ascii">1.5</DataArray>'
            '<DataArray type="UInt64" Name="iteration" '
            'NumberOfTuples="1" format="ascii">7</DataArray>'
            "</FieldData>"
        ),
        point_data=(
            '<PointData><DataArray type="Float64" Name="temperature" '
            'format="ascii">' + " ".join(["300.0"] * 12) + "</DataArray></PointData>"
        ),
    )
    assert _run(_write(tmp_path, text))["cells"] == 2


@pytest.mark.parametrize(
    "kwargs",
    [
        {"u_ref": True},
        {"u_ref": "4.0"},
        {"u_ref": None},
        {"molecular_nu": float("nan")},
        {"inlet_k": float("inf")},
        {"inlet_omega": -1.0},
    ],
)
def test_reference_types_fail_closed(tmp_path, kwargs):
    with pytest.raises(ValueError):
        _run(_write(tmp_path), **kwargs)


@pytest.mark.parametrize("bad_path", [None, 42, b"snapshot.vtu"])
def test_path_types_fail_closed(tmp_path, bad_path):
    with pytest.raises(ValueError):
        _run(bad_path)


def test_symlink_rejected(tmp_path):
    target = _write(tmp_path)
    link = tmp_path / "link.vtu"
    link.symlink_to(target)
    with pytest.raises(ValueError):
        _run(link)


@pytest.mark.parametrize(
    "overrides",
    [
        {"decl": '<!DOCTYPE VTKFile [<!ENTITY x "1.0">]>\n'},
        {"decl": "<!-- comment -->\n"},
        {"root_attrs": 'type="UnstructuredGrid"'},
        {
            "root_attrs": (
                'type="UnstructuredGrid" version="1.0" '
                'byte_order="BigEndian" header_type="UInt64"'
            )
        },
        {"piece_attrs": 'NumberOfCells="2"'},
        {"piece_attrs": 'NumberOfPoints="12" NumberOfCells="02"'},
        {"piece_attrs": 'NumberOfPoints="12" NumberOfCells="2_0"'},
        {"piece_attrs": 'NumberOfPoints="12" NumberOfCells="+2"'},
        {"piece_attrs": 'NumberOfPoints="11" NumberOfCells="2"'},
        {"piece_attrs": 'NumberOfPoints="12" NumberOfCells="3"'},
        {"points": POINTS.rsplit(" ", 1)[0]},
        {"points": POINTS.replace("0.0", "nan", 1)},
        {"points": POINTS.replace("0.0", "1_0", 1)},
        {"connectivity": CONNECTIVITY.replace("11", "12")},
        {"connectivity": CONNECTIVITY.replace("7 4", "7 7", 1)},
        {"offsets": "8 15"},
        {"offsets": "16 8"},
        {"offsets": "8"},
        {"types": "42 12"},
        {"types": "42"},
        {"faces": FACES.rsplit(" ", 1)[0]},
        {"faceoffsets": "31 61"},
        {"faceoffsets": "62 31"},
        {"extra_piece": "<CellData></CellData>"},
        {"extra_grid": '<Piece NumberOfPoints="0" NumberOfCells="0"/>'},
        {
            "field_data": (
                "<FieldData>"
                '<DataArray type="Float64" Name="physical_time" '
                'NumberOfTuples="1" format="ascii">nan</DataArray>'
                "</FieldData>"
            )
        },
        {
            "point_data": (
                '<PointData><DataArray type="Float64" Name="temperature" '
                'format="ascii">300.0</DataArray></PointData>'
            )
        },
    ],
)
def test_structure_fail_closed(tmp_path, overrides):
    with pytest.raises(ValueError):
        _run(_write(tmp_path, _vtu(**overrides)))


@pytest.mark.parametrize(
    "field,value",
    [
        ("k", "1_0 2.0"),
        ("k", "+1.0 2.0"),
        ("k", ".5 2.0"),
        ("k", "00.5 2.0"),
        ("k", "1e-999 2.0"),
        ("k", "-0.0 2.0"),
        ("nu_t", "-0.0 0.2"),
        ("omega", "4.0 inf"),
        ("wall_distance", "0.1 0.0"),
        ("u_x", "-1.0 1e999"),
    ],
)
def test_field_tokens_fail_closed(tmp_path, field, value):
    with pytest.raises(ValueError):
        _run(_write(tmp_path, _vtu(**{field: value})))


@pytest.mark.parametrize(
    "mutate",
    [
        lambda t: t.replace('Name="k"', 'Name="k" NumberOfComponents="3"', 1),
        lambda t: t.replace(
            '<DataArray type="Float64" Name="k"',
            '<DataArray type="Float32" Name="k"',
            1,
        ),
        lambda t: t.replace('Name="omega"', 'Name="k"', 1),
        lambda t: t.replace('Name="omega"', 'Name="unknown"', 1),
        lambda t: t.replace(
            "</CellData>",
            '<DataArray type="Float64" '
            'Name="extra" format="ascii">1.0</DataArray>'
            "</CellData>",
            1,
        ),
        lambda t: t.replace('format="ascii">\n1.0 2.0', 'format="binary">\n1.0 2.0', 1),
    ],
)
def test_cell_data_form_fail_closed(tmp_path, mutate):
    with pytest.raises(ValueError):
        _run(_write(tmp_path, mutate(_vtu())))


def test_large_velocity_norm_does_not_overflow(tmp_path):
    text = _vtu(u_x="1.0e308 2.0", u_y="1.0e308 0.0")
    report = _run(_write(tmp_path, text), u_ref=1.0e308)
    assert report["fields"]["speed"]["max"] == pytest.approx(2**0.5 * 1.0e308)


def test_large_k_intensity_does_not_overflow(tmp_path):
    text = _vtu(k="1.0e308 2.0")
    report = _run(_write(tmp_path, text), u_ref=1.0e308, inlet_k=1.0e308)
    ratio = report["diagnostic_ratios"]["max_k_based_intensity_normalized_by_u_ref"]
    assert ratio == pytest.approx((2.0 / 3.0) ** 0.5 * 1.0e-154)


def _cli(tmp_path, *extra):
    vtu = _write(tmp_path)
    output = tmp_path / "out.json"
    argv = [
        "--vtu",
        str(vtu),
        "--output",
        str(output),
        "--u-ref",
        "4.0",
        "--nu",
        "0.01",
        "--inlet-k",
        "0.01",
        "--inlet-omega",
        "1.0",
        *extra,
    ]
    return vtu, output, argv


def test_cli_round_trip(tmp_path):
    _vtu_path, output, argv = _cli(tmp_path)
    assert AUDIT.main(argv) == 0
    assert json.loads(output.read_text())["cells"] == 2


@pytest.mark.parametrize(
    "argv_mutation",
    [
        lambda a: ["--vt", *a[1:]],
        lambda a: [*a, "--u-ref", "5.0"],
        lambda a: [x if x != "4.0" else "nan" for x in a],
        lambda a: [x if x != "4.0" else "1_0" for x in a],
        lambda a: [x if x != "0.01" else "-0.01" for x in a],
    ],
)
def test_cli_strict(tmp_path, argv_mutation):
    _vtu_path, _output, argv = _cli(tmp_path)
    assert AUDIT.main(argv_mutation(argv)) == 2


def test_cli_output_must_not_overwrite_input_or_follow_symlink(tmp_path):
    vtu, output, argv = _cli(tmp_path)
    argv[3] = str(vtu)
    assert AUDIT.main(argv) == 2
    assert "<VTKFile" in vtu.read_text()
    target = tmp_path / "target.json"
    target.write_text("keep", encoding="utf-8")
    output.symlink_to(target)
    _vtu2, _o, argv2 = _cli(tmp_path)
    assert AUDIT.main(argv2) == 2
    assert target.read_text() == "keep"


def test_cli_missing_input_is_clean_error(tmp_path):
    _vtu_path, _output, argv = _cli(tmp_path)
    argv[1] = str(tmp_path / "missing.vtu")
    assert AUDIT.main(argv) == 2


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO support")
def test_cli_fifo_does_not_block(tmp_path):
    fifo = tmp_path / "fifo.vtu"
    os.mkfifo(fifo)
    output = tmp_path / "out.json"
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--vtu",
            str(fifo),
            "--output",
            str(output),
            "--u-ref",
            "4.0",
            "--nu",
            "0.01",
            "--inlet-k",
            "0.01",
            "--inlet-omega",
            "1.0",
        ],
        check=False,
        capture_output=True,
        text=True,
        timeout=10,
    )
    assert proc.returncode == 2
    assert "Traceback" not in proc.stderr
