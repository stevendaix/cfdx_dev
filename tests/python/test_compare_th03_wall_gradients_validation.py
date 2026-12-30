"""Fail-closed validation regressions for compare_th03_wall_gradients."""

from __future__ import annotations

import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts import compare_th03_wall_gradients as diag

FACE_FIELDS = [
    "patch",
    "x_m",
    "y_m",
    "z_m",
    "area_x_m2",
    "area_y_m2",
    "area_z_m2",
    "area_m2",
    "wall_normal_distance_m",
    "wall_shear_x_Pa",
    "wall_shear_method",
]
KW = {
    "patch": "downstream_wall",
    "density": 2,
    "viscosity": 0.01,
    "bulk_speed": 3,
    "step_height": 1,
}


def make_fixtures(
    tmp_path: Path, stations=((1, -4, 0.5), (2, -2, 0.5), (3, 2, 0.5), (4, 4, 0.5))
) -> tuple[Path, Path]:
    """Stations are (x, quadratic coefficient a, z); U(d) = a*d + 5*d^2."""
    faces = tmp_path / "faces.csv"
    cells = tmp_path / "cells.csv"
    with faces.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FACE_FIELDS)
        w.writeheader()
        for x, a, z in stations:
            u1 = a * 0.1 + 5 * 0.1**2
            w.writerow(
                {
                    "patch": "downstream_wall",
                    "x_m": x,
                    "y_m": 0,
                    "z_m": z,
                    "area_x_m2": 0,
                    "area_y_m2": -1,
                    "area_z_m2": 0,
                    "area_m2": 1,
                    "wall_normal_distance_m": 0.1,
                    "wall_shear_x_Pa": 0.02 * u1 / 0.1,
                    "wall_shear_method": "first_order_one_sided_diagnostic",
                }
            )
    with cells.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["x_m", "y_m", "z_m", "u_x_m_s"])
        w.writeheader()
        for x, a, z in stations:
            for d in (0.1, 0.2):
                w.writerow({"x_m": x, "y_m": d, "z_m": z, "u_x_m_s": a * d + 5 * d * d})
    return faces, cells


def variant(tmp_path: Path, name: str, source: Path, transform) -> Path:
    path = tmp_path / name
    path.write_text(transform(source.read_text()))
    return path


@pytest.mark.parametrize(
    "override",
    [
        {"density": "2"},
        {"density": True},
        {"density": 10**400},
        {"viscosity": "0.01"},
        {"viscosity": True},
        {"viscosity": 10**400},
        {"step_x": "0"},
        {"patch": 123},
        {"patch": ""},
        {"patch": "downstream_wall\n"},
    ],
)
def test_compare_rejects_coerced_scalars(tmp_path: Path, override: dict) -> None:
    faces, cells = make_fixtures(tmp_path)
    with pytest.raises(diag.WallFitError):
        diag.compare(faces, cells, **{**KW, **override})


def test_compare_rejects_bad_paths_and_overflow(tmp_path: Path) -> None:
    faces, cells = make_fixtures(tmp_path)
    with pytest.raises(diag.WallFitError):
        diag.compare(123, cells, **KW)
    with pytest.raises(diag.WallFitError):
        diag.compare(faces, 123, **KW)
    with pytest.raises(diag.WallFitError, match="out of range"):
        diag.compare(faces, cells, **{**KW, "viscosity": 1e308})
    with pytest.raises(diag.WallFitError):
        diag.compare(faces, cells, **{**KW, "bulk_speed": 1e200})


@pytest.mark.parametrize(
    "transform",
    [
        lambda t: t.replace("x_m,y_m", "x_m,x_m", 1),  # duplicate header
        lambda t: t.replace("1,0.1,0.5", "1,0.1,0.5,EXTRA,EXTRA2", 1),  # width
        lambda t: t.replace("1,0.1,0.5", " 1 ,0.1,0.5", 1),  # padded number
        lambda t: t.replace("1,0.1,0.5", "1_0,0.1,0.5", 1),  # underscore
        lambda t: t.replace("1,0.1,0.5", "١,0.1,0.5", 1),  # unicode digit
        lambda t: "\ufeff" + t,  # BOM header
        lambda t: t.splitlines()[0] + "\n",  # header only
    ],
)
def test_compare_rejects_malformed_cell_csv(tmp_path: Path, transform) -> None:
    faces, cells = make_fixtures(tmp_path)
    bad = variant(tmp_path, "bad_cells.csv", cells, transform)
    with pytest.raises(diag.WallFitError):
        diag.compare(faces, bad, **KW)


def test_compare_rejects_huge_field_and_invalid_utf8(tmp_path: Path) -> None:
    faces, cells = make_fixtures(tmp_path)
    huge = variant(tmp_path, "huge.csv", cells, lambda t: t + "9" * 200000 + ",1,1,1\n")
    with pytest.raises(diag.WallFitError):
        diag.compare(faces, huge, **KW)
    raw = tmp_path / "raw.csv"
    raw.write_bytes(cells.read_bytes() + b"\xff,1,1,1\n")
    with pytest.raises(diag.WallFitError):
        diag.compare(faces, raw, **KW)


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO support")
def test_compare_does_not_block_on_cell_fifo(tmp_path: Path) -> None:
    faces, _cells = make_fixtures(tmp_path)
    fifo = tmp_path / "fifo_cells.csv"
    os.mkfifo(fifo)
    with pytest.raises(diag.WallFitError):
        diag.compare(faces, fifo, **KW)


def test_compare_rejects_malformed_face_csv(tmp_path: Path) -> None:
    faces, cells = make_fixtures(tmp_path)
    dup = variant(
        tmp_path, "dup_faces.csv", faces, lambda t: t.replace("x_m,y_m", "x_m,x_m", 1)
    )
    with pytest.raises(diag.WallFitError):
        diag.compare(dup, cells, **KW)
    negative = variant(
        tmp_path,
        "neg_faces.csv",
        faces,
        lambda t: t.replace(",0.1,", ",-1e-09,", 1),
    )
    with pytest.raises(diag.WallFitError):
        diag.compare(negative, cells, **KW)


def test_spanwise_stations_are_grouped_like_first_order(tmp_path: Path) -> None:
    # cf_quadratic = a/450 here; station x=2 has spanwise faces at
    # cf -10 and +1 (area-weighted mean -4.5), so the station-mean root
    # lies between x=2 and x=3, not at x=2.
    faces, cells = make_fixtures(
        tmp_path,
        stations=(
            (1, -450, 0.5),
            (2, -4500, 0.5),
            (2, 450, 1.5),
            (3, 450, 0.5),
            (4, 900, 0.5),
        ),
    )
    result = diag.compare(faces, cells, **KW)
    assert result["n_wall_stations"] == 4
    assert [p["x"] for p in result["profiles"]] == [1.0, 2.0, 3.0, 4.0]
    assert result["quadratic_reattachment_x_over_h"] == pytest.approx(
        2 + 4.5 / 5.5, abs=1e-9
    )


def test_duplicate_cell_centre_conflict_rejected_identical_deduped(
    tmp_path: Path,
) -> None:
    faces, cells = make_fixtures(tmp_path)
    conflict = variant(
        tmp_path, "conflict.csv", cells, lambda t: t + "1,0.1,0.5,-999\n"
    )
    with pytest.raises(diag.WallFitError, match="ambiguous|duplicate"):
        diag.compare(faces, conflict, **KW)
    first_row = cells.read_text().splitlines()[1]
    identical = variant(
        tmp_path, "identical.csv", cells, lambda t: t + first_row + "\n"
    )
    result = diag.compare(faces, identical, **KW)
    assert result["quadratic_reattachment_x_over_h"] == pytest.approx(2.5, abs=1e-12)


def test_quadratic_dudn_exact_scalars_and_denormal() -> None:
    with pytest.raises(diag.WallFitError):
        diag.quadratic_dudn(True, 1, 2, 1)
    with pytest.raises(diag.WallFitError):
        diag.quadratic_dudn("0.1", 1, 0.2, 1)
    assert diag.quadratic_dudn(1e-320, 1e-320, 2e-320, 2e-320) == pytest.approx(1.0)
    with pytest.raises(diag.WallFitError):
        diag.quadratic_dudn(1e-320, 1.0, 2e-320, 2.0)


def test_crossing_validates_points_and_stays_finite() -> None:
    assert diag.crossing([(-1e308, -1.0), (1e308, 1.0)]) == pytest.approx(0.0)
    with pytest.raises(diag.WallFitError):
        diag.crossing([(1, -1), (1, 1), (2, 1)])
    with pytest.raises(diag.WallFitError):
        diag.crossing([(1, -1), (2, float("nan")), (3, 1)])
    with pytest.raises(diag.WallFitError):
        diag.crossing([(1, -1), (2, True)])


def run_cli(tmp_path: Path, faces: Path, cells: Path, output: Path):
    return subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/compare_th03_wall_gradients.py"),
            "--face-csv",
            str(faces),
            "--cell-csv",
            str(cells),
            "--density",
            "2",
            "--kinematic-viscosity",
            "0.01",
            "--bulk-speed",
            "3",
            "--step-height",
            "1",
            "--output",
            str(output),
        ],
        capture_output=True,
        check=False,
        text=True,
        timeout=60,
    )


def test_cli_never_overwrites_output_symlink_or_input(tmp_path: Path) -> None:
    faces, cells = make_fixtures(tmp_path)
    out = tmp_path / "out.json"
    out.write_text("PREVIOUS EVIDENCE")
    run = run_cli(tmp_path, faces, cells, out)
    assert run.returncode == 2
    assert out.read_text() == "PREVIOUS EVIDENCE"

    victim = tmp_path / "victim.txt"
    victim.write_text("VICTIM")
    link = tmp_path / "link.json"
    link.symlink_to(victim)
    run = run_cli(tmp_path, faces, cells, link)
    assert run.returncode == 2
    assert victim.read_text() == "VICTIM"

    before = cells.read_text()
    run = run_cli(tmp_path, faces, cells, cells)
    assert run.returncode == 2
    assert cells.read_text() == before

    run = run_cli(tmp_path, faces, cells, tmp_path)
    assert run.returncode == 2
    assert "Traceback" not in run.stderr


def test_cli_success_writes_json(tmp_path: Path) -> None:
    faces, cells = make_fixtures(tmp_path)
    out = tmp_path / "nested" / "out.json"
    run = run_cli(tmp_path, faces, cells, out)
    assert run.returncode == 0, run.stderr
    payload = json.loads(out.read_text())
    assert payload["quadratic_reattachment_x_over_h"] == pytest.approx(2.5, abs=1e-12)
