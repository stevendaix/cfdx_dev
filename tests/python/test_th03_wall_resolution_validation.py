"""Fail-closed contract regressions for the TH-03 wall-resolution audit."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.audit_th03_wall_resolution import WallResolutionError, audit

CELL = "cell_id,nu_t_m2_s\n0,9\n"
FACE = (
    "owner,patch,wall_normal_distance_m,wall_shear_x_Pa,wall_shear_y_Pa,"
    "wall_shear_z_Pa,wall_shear_method,wall_y_plus_estimate,owner_nu_t_over_nu\n"
    "0,wall,0.1,1,0,0,first_order_one_sided_diagnostic,0.1,9\n"
)


def _run(tmp_path: Path, face: str = FACE, cell: str = CELL, **kwargs):
    face_path = tmp_path / "faces.csv"
    cell_path = tmp_path / "cells.csv"
    face_path.write_text(face, encoding="utf-8")
    cell_path.write_text(cell, encoding="utf-8")
    args = {"wall_patches": ("wall",), "density": 1, "viscosity": 1}
    args.update(kwargs)
    return audit(face_path, cell_path, **args)


def _cli(tmp_path: Path, face: Path, cell: Path, output: Path, *extra: str):
    return subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/audit_th03_wall_resolution.py"),
            "--face-csv",
            str(face),
            "--cell-csv",
            str(cell),
            "--patch",
            "wall",
            "--density",
            "1",
            "--kinematic-viscosity",
            "1",
            "--output",
            str(output),
            *extra,
        ],
        capture_output=True,
        check=False,
        text=True,
        timeout=30,
    )


def test_native_producer_shape_still_passes(tmp_path: Path) -> None:
    # Wide C++ producer headers, empty non-wall / non-SST fields, quoted patch.
    cell = "cell_id,x_m,nu_t_m2_s,temperature_K\n0,0.5,9,300\n1,1.5,0,\n"
    face = (
        "face_id,owner,neighbour,patch,wall_normal_distance_m,wall_shear_x_Pa,"
        "wall_shear_y_Pa,wall_shear_z_Pa,wall_shear_method,"
        "wall_y_plus_estimate,owner_nu_t_over_nu\n"
        "0,0,1,,"
        ",,,,not_a_no_slip_wall,,\n"
        '1,0,-1,"wall",0.1,1,0,0,first_order_one_sided_diagnostic,0.1,9\n'
    )
    result = _run(tmp_path, face, cell)
    assert result["status"] == "PREFLIGHT_PASS" and result["n_faces"] == 1


@pytest.mark.parametrize(
    "kwargs",
    [
        {"density": True},
        {"density": "1"},
        {"density": 10**400},
        {"viscosity": None},
        {"max_y_plus": float("inf")},
        {"wall_patches": "wall"},
        {"wall_patches": (["wall"],)},
        {"wall_patches": ("",)},
        {"wall_patches": ("wall", "wall")},
        {"wall_patches": ("wa\u202ell",)},
        {"wall_patches": tuple(f"p{i}" for i in range(1025))},
    ],
)
def test_exact_scalar_and_patch_contract(tmp_path: Path, kwargs) -> None:
    with pytest.raises(WallResolutionError):
        _run(tmp_path, **kwargs)


@pytest.mark.parametrize(
    ("face", "cell"),
    [
        (FACE, "cell_id,cell_id,nu_t_m2_s\n999,0,9\n"),  # duplicate header
        (
            FACE.replace("owner,patch", "owner,patch,patch").replace(
                "0,wall,", "0,evil,wall,"
            ),
            CELL,
        ),
        (FACE.replace(",9\n", ",9,EXTRA\n"), CELL),  # extra field
        (FACE, CELL.replace(",9\n", ",9,EXTRA\n")),
        (FACE.replace(",0.1,9\n", "\n"), CELL),  # short row
        (FACE.replace(",0.1,9", ",banana,9"), CELL),  # declared garbage
        (
            FACE.replace(",0.1,9", ",-0.00000001,9").replace(",1,0,0,", ",0,0,0,"),
            "cell_id,nu_t_m2_s\n0,9\n",
        ),  # negative declared y+
        (FACE.replace("0,wall", "٠,wall"), CELL),  # unicode digit owner
        (FACE.replace("0,wall,0.1", " 0 ,wall, 0.1 "), CELL),  # padded numbers
        (FACE.replace(",1,0,0,", ",1_0,0,0,"), CELL),  # underscore number
        (FACE.replace("0,wall", "+0,wall"), CELL),
        (FACE, "cell_id,nu_t_m2_s\n00,9\n"),  # non-canonical id
        (FACE.replace("wall,0.1", "wall,1e400"), CELL),  # overflow literal
        ("\ufeff" + FACE, CELL),  # BOM header
        (FACE.replace("wall,0.1", "wall\x00,0.1"), CELL),
        (FACE, "cell_id,nu_t_m2_s\n0,9\n0,1\n"),  # duplicate cell
    ],
)
def test_strict_csv_contract(tmp_path: Path, face: str, cell: str) -> None:
    with pytest.raises(WallResolutionError):
        _run(tmp_path, face, cell)


def test_computed_overflow_fails_closed_not_inf(tmp_path: Path) -> None:
    face = FACE.replace("0.1,1,0,0", "1e308,1e308,0,0").replace(",0.1,9", ",,")
    with pytest.raises(WallResolutionError):
        _run(tmp_path, face, density=1e-308)
    face = FACE.replace(",0.1,9", ",,")
    with pytest.raises(WallResolutionError):
        _run(
            tmp_path,
            face,
            "cell_id,nu_t_m2_s\n0,1e308\n",
            viscosity=1e-308,
        )


def test_invalid_utf8_and_fifo_and_directory(tmp_path: Path) -> None:
    face = tmp_path / "faces.csv"
    cell = tmp_path / "cells.csv"
    face.write_text(FACE, encoding="utf-8")
    cell.write_bytes(b"cell_id,nu_t_m2_s\n0,\xff\n")
    with pytest.raises(WallResolutionError):
        audit(face, cell, wall_patches=("wall",), density=1, viscosity=1)
    cell.write_text(CELL, encoding="utf-8")
    fifo = tmp_path / "fifo.csv"
    os.mkfifo(fifo)
    with pytest.raises(WallResolutionError):
        audit(fifo, cell, wall_patches=("wall",), density=1, viscosity=1)
    with pytest.raises(WallResolutionError):
        audit(tmp_path, cell, wall_patches=("wall",), density=1, viscosity=1)


def test_cli_output_never_overwrites(tmp_path: Path) -> None:
    face = tmp_path / "faces.csv"
    cell = tmp_path / "cells.csv"
    face.write_text(FACE, encoding="utf-8")
    cell.write_text(CELL, encoding="utf-8")
    # Output aliasing an input must not destroy the evidence.
    result = _cli(tmp_path, face, cell, face)
    assert result.returncode == 2 and face.read_text(encoding="utf-8") == FACE
    # Symlink output must not truncate its target.
    victim = tmp_path / "victim.txt"
    victim.write_text("PRECIOUS", encoding="utf-8")
    link = tmp_path / "out.json"
    link.symlink_to(victim)
    result = _cli(tmp_path, face, cell, link)
    assert result.returncode == 2
    assert victim.read_text(encoding="utf-8") == "PRECIOUS"
    # Existing output is not silently replaced; fresh output works once.
    output = tmp_path / "wall.json"
    assert _cli(tmp_path, face, cell, output).returncode == 0
    first = output.read_text(encoding="utf-8")
    assert _cli(tmp_path, face, cell, output).returncode == 2
    assert output.read_text(encoding="utf-8") == first
