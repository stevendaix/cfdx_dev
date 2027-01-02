"""Fail-closed contract regressions for the TH-03 wall diagnostic extractor."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.extract_th03_wall_diagnostics import (
    WallDiagnosticError,
    calculate_wall_diagnostics,
)

METHOD = "first_order_one_sided_diagnostic"
HEADER = "patch,x_m,area_m2,wall_shear_x_Pa,wall_shear_method\n"
GOOD = HEADER + "".join(
    f"lower_wall,{x},1,{tau},{METHOD}\n"
    for x, tau in [(0.01, -3), (0.02, -2), (0.04, 2), (0.06, 4)]
)
KWARGS = {"patch": "lower_wall", "density": 1.0, "bulk_speed": 1.0, "step_height": 0.01}


def _run(tmp_path: Path, content: str | bytes = GOOD, **kwargs):
    path = tmp_path / "face_fluxes.csv"
    if isinstance(content, bytes):
        path.write_bytes(content)
    else:
        path.write_text(content, encoding="utf-8")
    args = dict(KWARGS)
    args.update(kwargs)
    return calculate_wall_diagnostics(path, **args)


def _cli(face: Path, output_dir: Path, *extra: str):
    return subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/extract_th03_wall_diagnostics.py"),
            "--face-csv",
            str(face),
            "--patch",
            "lower_wall",
            "--density",
            "1",
            "--bulk-speed",
            "1",
            "--step-height",
            "0.01",
            "--output-dir",
            str(output_dir),
            *extra,
        ],
        capture_output=True,
        check=False,
        text=True,
        timeout=30,
    )


def test_native_producer_shape_still_passes(tmp_path: Path) -> None:
    # Wide C++ face_fluxes.csv: quoted patch, interior rows with empty patch
    # and empty shear fields, a non-Dirichlet other patch, an upstream
    # station, and ostream-style numbers must keep passing unchanged.
    header = (
        "face_id,owner,neighbour,patch,x_m,y_m,z_m,area_x_m2,area_y_m2,"
        "area_z_m2,area_m2,mass_flux_kg_s,wall_normal_distance_m,"
        "wall_shear_x_Pa,wall_shear_y_Pa,wall_shear_z_Pa,wall_shear_method,"
        "wall_y_plus_estimate,owner_nu_t_over_nu\n"
    )
    rows = [
        '0,0,1,"",0.01,0.005,0,0,0,0,0.001,0.1,,,,,not_a_no_slip_wall,,\n',
        (
            '1,1,-1,"inlet_wall",0.01,0.01,0,0,-0.001,0,0.001,0,,,,,'
            "not_available_non_dirichlet_wall,,\n"
        ),
    ]
    for face, x, tau in [
        (2, -0.01, -5),  # upstream of the step: validated, then dropped
        (3, 0.01, -3),
        (4, 0.02, -2),
        (5, 0.04, 2),
        (6, 0.06, 4),
    ]:
        rows.append(
            f'{face},{face},-1,"lower_wall",{x},0,0,0,-0.2,0,0.2,0,'
            f"1e-05,{tau},-0,0,{METHOD},0.5,9\n"
        )
    profiles, root = _run(tmp_path, header + "".join(rows), density=1, bulk_speed=-1)
    assert [p["x"] for p in profiles] == [1.0, 2.0, 4.0, 6.0]
    assert root == pytest.approx(3.0)


def test_str_path_accepted(tmp_path: Path) -> None:
    path = tmp_path / "face_fluxes.csv"
    path.write_text(GOOD, encoding="utf-8")
    _profiles, root = calculate_wall_diagnostics(str(path), **KWARGS)
    assert root == pytest.approx(3.0)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"density": True},
        {"density": "1"},
        {"density": 10**400},
        {"bulk_speed": True},
        {"bulk_speed": "1"},
        {"step_height": "0.01"},
        {"step_x": True},
        {"step_x": "0"},
        {"patch": ""},
        {"patch": None},
        {"patch": " lower_wall"},
        {"patch": "lower\x00wall"},
        {"patch": "lower\u202ewall"},
    ],
)
def test_scalar_and_patch_coercions_rejected(tmp_path: Path, kwargs: dict) -> None:
    with pytest.raises(WallDiagnosticError):
        _run(tmp_path, **kwargs)


@pytest.mark.parametrize(
    "content",
    [
        # Duplicate header: DictReader silently kept the last x_m column.
        "patch,x_m,x_m,area_m2,wall_shear_x_Pa,wall_shear_method\n"
        + "".join(
            f"lower_wall,9.99,{x},1,{tau},{METHOD}\n"
            for x, tau in [(0.01, -3), (0.02, -2), (0.04, 2), (0.06, 4)]
        ),
        # Extra and missing fields, including on a non-matching row.
        GOOD.replace(f"{METHOD}\n", f"{METHOD},EXTRA\n", 1),
        GOOD + "other_wall,0.01,1\n",
        # Non-canonical numbers float() would otherwise accept.
        GOOD.replace("0.01", " 0.01 ", 1),
        GOOD.replace(",4,", ",4_0,", 1),
        GOOD.replace(",4,", ",\u0664,", 1),  # Arabic-Indic digit four
        GOOD.replace(",-3,", ",nan,", 1),
        GOOD.replace(",-3,", ",inf,", 1),
        GOOD.replace(",-3,", ",,", 1),
        # Corrupted patch name must not silently drop a wall station.
        GOOD.replace("lower_wall", "low\x00er_wall", 1),
        # Oversized field (raw csv.Error before the fix).
        GOOD + "x" * 200_000 + "\n",
        # BOM glued to the first wide-producer header name.
        "\ufeffface_id,patch,x_m,area_m2,wall_shear_x_Pa,wall_shear_method\n"
        + "".join(
            f"{i},lower_wall,{x},1,{tau},{METHOD}\n"
            for i, (x, tau) in enumerate([(0.01, -3), (0.02, -2), (0.04, 2), (0.06, 4)])
        ),
    ],
)
def test_malformed_csv_rejected(tmp_path: Path, content: str) -> None:
    with pytest.raises(WallDiagnosticError):
        _run(tmp_path, content)


def test_invalid_utf8_rejected(tmp_path: Path) -> None:
    with pytest.raises(WallDiagnosticError):
        _run(tmp_path, GOOD.encode()[:-5] + b"\xff\xff\n")


def test_missing_file_rejected(tmp_path: Path) -> None:
    with pytest.raises(WallDiagnosticError):
        calculate_wall_diagnostics(tmp_path / "absent.csv", **KWARGS)


@pytest.mark.parametrize(
    ("content", "kwargs"),
    [
        # Cf = -inf next to the crossing used to return a NaN root.
        (
            HEADER
            + "".join(
                f"lower_wall,{x},1,{tau},{METHOD}\n"
                for x, tau in [(0.01, -3), (0.02, "-1e308"), (0.04, 2), (0.06, 4)]
            ),
            {"density": 1e-300},
        ),
        # shear*area overflow used to return Cf=inf and a wrong root.
        (
            HEADER
            + "".join(
                f"lower_wall,{x},{area},{tau},{METHOD}\n"
                for x, area, tau in [
                    (0.01, 1, -3),
                    (0.02, 1, -2),
                    (0.04, 10, "1e308"),
                    (0.06, 1, 4),
                ]
            ),
            {},
        ),
        # Area-sum overflow used to return a NaN Cf station silently.
        (
            GOOD.replace(
                f"lower_wall,0.06,1,4,{METHOD}\n",
                f"lower_wall,0.06,1e308,4,{METHOD}\nlower_wall,0.06,1e308,4,{METHOD}\n",
            ),
            {},
        ),
        # density*bulk_speed**2 underflow (ZeroDivisionError) and overflow.
        (GOOD, {"density": 1e-308, "bulk_speed": 1e-308}),
        (GOOD, {"density": 1e308, "bulk_speed": 10.0}),
        # x/h overflow used to emit an infinite station.
        (
            HEADER
            + "".join(
                f"lower_wall,{x},1,{tau},{METHOD}\n"
                for x, tau in [("1e308", -3), (0.02, -2), (0.04, 2), (0.06, 4)]
            ),
            {"step_height": 1e-308},
        ),
    ],
)
def test_overflow_rejected(tmp_path: Path, content: str, kwargs: dict) -> None:
    with pytest.raises(WallDiagnosticError):
        _run(tmp_path, content, **kwargs)


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="needs mkfifo")
def test_fifo_input_does_not_block(tmp_path: Path) -> None:
    fifo = tmp_path / "face_fluxes.csv"
    os.mkfifo(fifo)
    result = _cli(fifo, tmp_path / "out")
    assert result.returncode == 2
    assert "Traceback" not in result.stderr


def test_cli_writes_both_outputs(tmp_path: Path) -> None:
    face = tmp_path / "face_fluxes.csv"
    face.write_text(GOOD, encoding="utf-8")
    result = _cli(face, tmp_path / "out")
    assert result.returncode == 0, result.stderr
    payload = json.loads(
        (tmp_path / "out/reattachment_diagnostic.json").read_text(encoding="utf-8")
    )
    assert payload["reattachment_x_over_h"] == pytest.approx(3.0)
    assert (
        (tmp_path / "out/cf_diagnostic.csv")
        .read_text(encoding="utf-8")
        .startswith("x,value")
    )


def test_cli_never_overwrites_existing_outputs(tmp_path: Path) -> None:
    face = tmp_path / "face_fluxes.csv"
    face.write_text(GOOD, encoding="utf-8")
    out = tmp_path / "out"
    assert _cli(face, out).returncode == 0
    before = {p.name: p.read_bytes() for p in out.iterdir()}
    rerun = _cli(face, out)
    assert rerun.returncode == 2
    assert "Traceback" not in rerun.stderr
    assert {p.name: p.read_bytes() for p in out.iterdir()} == before


def test_cli_symlink_output_target_preserved(tmp_path: Path) -> None:
    face = tmp_path / "face_fluxes.csv"
    face.write_text(GOOD, encoding="utf-8")
    victim = tmp_path / "victim.txt"
    victim.write_text("VICTIM", encoding="utf-8")
    out = tmp_path / "out"
    out.mkdir()
    (out / "cf_diagnostic.csv").symlink_to(victim)
    result = _cli(face, out)
    assert result.returncode == 2
    assert victim.read_text(encoding="utf-8") == "VICTIM"
    assert not (out / "reattachment_diagnostic.json").exists()


def test_cli_input_inside_output_dir_preserved(tmp_path: Path) -> None:
    out = tmp_path / "out"
    out.mkdir()
    face = out / "cf_diagnostic.csv"
    face.write_text(GOOD, encoding="utf-8")
    result = _cli(face, out)
    assert result.returncode == 2
    assert face.read_text(encoding="utf-8") == GOOD


def test_cli_output_dir_is_file_fails_cleanly(tmp_path: Path) -> None:
    face = tmp_path / "face_fluxes.csv"
    face.write_text(GOOD, encoding="utf-8")
    blocker = tmp_path / "blocker"
    blocker.write_text("x", encoding="utf-8")
    result = _cli(face, blocker)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr


def test_cli_blocked_second_output_leaves_no_partial(tmp_path: Path) -> None:
    face = tmp_path / "face_fluxes.csv"
    face.write_text(GOOD, encoding="utf-8")
    out = tmp_path / "out"
    (out / "reattachment_diagnostic.json").mkdir(parents=True)
    result = _cli(face, out)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert not (out / "cf_diagnostic.csv").exists()
