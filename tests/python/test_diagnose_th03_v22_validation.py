"""Fail-closed validation for the TH-03 V22 failure diagnostic."""

from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pytest

from scripts.diagnose_th03_v22 import (
    analyse,
    compare_wall_reconstructions,
    main,
    momentum_hotspots,
    periodicity,
    quadratic_wall_derivative,
    upstream_reference_probe,
)
from scripts.qualify_th03_v21 import H

FIELD = "momentum_equation_residual_rhs_relative"


def grid() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    centres, bounds, ux = [], [], []
    for i, x in enumerate((1, 2, 3, 4)):
        for j, (y0, y1) in enumerate(((0, 1), (1, 2))):
            centres.append([(x - 0.5) * H, (y0 + 0.5) * H, 0])
            bounds.append([(x - 1) * H, x * H, y0 * H, y1 * H])
            ux.append((-1, -0.5, 0.5, 1)[i] if j == 0 else 2.0)
    return np.array(centres, float), np.array(bounds, float), np.array(ux, float)


def make_vtu() -> str:
    xs, ys = (-5, -4, 0, 1, 2, 3, 4), (0, 1, 2)
    points = " ".join(f"{x * H} {y * H} 0" for y in ys for x in xs)
    conn, offsets, ux = [], [], []
    for row in range(2):
        for col in range(6):
            a = row * 7 + col
            conn += [a, a + 1, a + 8, a + 7]
            offsets.append(len(conn))
            ux.append(
                40.0 if col < 2 else ((-1, -0.5, 0.5, 1)[col - 2] if row == 0 else 2.0)
            )

    def field(name: str, values: list[float]) -> str:
        joined = " ".join(map(str, values))
        return (
            f'<DataArray type="Float64" Name="{name}" '
            f'format="ascii">{joined}</DataArray>'
        )

    return (
        '<?xml version="1.0"?><VTKFile type="UnstructuredGrid"><UnstructuredGrid>'
        '<Piece NumberOfPoints="21" NumberOfCells="12">'
        f'<Points><DataArray type="Float64" NumberOfComponents="3" '
        f'format="ascii">{points}</DataArray></Points>'
        f'<Cells><DataArray type="Int64" Name="connectivity" format="ascii">'
        f"{' '.join(map(str, conn))}</DataArray>"
        f'<DataArray type="Int64" Name="offsets" format="ascii">'
        f"{' '.join(map(str, offsets))}</DataArray></Cells>"
        f"<CellData>{field('p', [0] * 12)}{field('u_x', ux)}"
        f"{field('u_y', [0] * 12)}{field('u_z', [0] * 12)}</CellData>"
        "</Piece></UnstructuredGrid></VTKFile>"
    )


def nominal_history() -> dict:
    return {
        "format": "CFDX-CONVERGENCE",
        "schema_version": 1,
        "converged": False,
        "iterations": 30,
        "history": [
            {FIELD: 0.01, "continuity_normalized": 0.5, "momentum_residual_cell": 0}
        ]
        * 30,
    }


def write_case(tmp_path: Path, history_text: str | None = None) -> tuple[Path, Path]:
    vtu = tmp_path / "result.vtu"
    vtu.write_text(make_vtu(), encoding="utf-8")
    history = tmp_path / "convergence.json"
    history.write_text(
        json.dumps(nominal_history()) if history_text is None else history_text,
        encoding="utf-8",
    )
    return vtu, history


def test_nominal_analyse_and_main(tmp_path: Path) -> None:
    vtu, history = write_case(tmp_path)
    result = analyse(vtu, history)
    assert result["physical_qualification"] == "NOT_QUALIFIED"
    assert result["convergence"]["solver_reported_converged"] is False
    assert result["convergence"]["last_momentum_relative"] == 0.01
    assert result["near_wall_reconstruction"]["linear_reattachment_x_over_h_proxy"] == [
        2.0
    ]
    assert result["upstream"]["nearest_sample_x_over_h"] == -4.5
    json.dumps(result, allow_nan=False)
    output = tmp_path / "report.json"
    assert (
        main(["--vtu", str(vtu), "--history", str(history), "--output", str(output)])
        == 0
    )
    assert json.loads(output.read_text(encoding="utf-8"))["physical_qualification"] == (
        "NOT_QUALIFIED"
    )


@pytest.mark.parametrize(
    "args",
    [
        (True, 1.0, 3.0, 2.0),
        ("0.001", 1.0, 0.003, 2.0),
        (0.001, None, 0.003, 2.0),
        (1e-320, 1.0, 3e-320, 1.0),  # derivative overflows float range
        (1e-5, 1e308, 3e-5, -1e308),
        (0.001, float("inf"), 0.003, 2.0),
    ],
)
def test_quadratic_rejects_coercions_and_nonfinite_result(args) -> None:
    with pytest.raises((TypeError, ValueError)):
        quadratic_wall_derivative(*args)


@pytest.mark.parametrize(
    "history",
    [
        [{FIELD: "0.01"}] * 30,
        [{FIELD: True}] * 30,
        [{FIELD: -0.01}] * 30,
        [{FIELD: float("nan")}] * 30,
        [{FIELD: None}] * 30,
        ["not-an-object"] * 30,
        [5] * 30,
    ],
)
def test_periodicity_rejects_coerced_or_negative_residuals(history) -> None:
    with pytest.raises((TypeError, ValueError)):
        periodicity(history)


def test_periodicity_huge_values_stay_finite() -> None:
    history = [{FIELD: v} for v in (1e308, 0.0) * 15]
    result = periodicity(history)
    assert result["status"] == "repeating_cycle_suspected"
    assert result["best_lag"] == 2
    json.dumps(result, allow_nan=False)


def test_periodicity_missing_field_is_insufficient_data() -> None:
    assert periodicity([{}] * 30)["status"] == "insufficient_data"


@pytest.mark.parametrize("cell", [True, 0.9, "1", float("inf"), None, [0], -1, 8])
def test_hotspots_reject_coerced_cell_index(cell) -> None:
    centres, bounds, _ = grid()
    with pytest.raises((TypeError, ValueError)):
        momentum_hotspots([{"momentum_residual_cell": cell}], centres, bounds)


def test_hotspots_reject_nonfinite_or_misshapen_mesh() -> None:
    centres, bounds, _ = grid()
    entry = [{"momentum_residual_cell": 0}]
    bad_centres = centres.copy()
    bad_centres[0, 0] = np.nan
    with pytest.raises(ValueError):
        momentum_hotspots(entry, bad_centres, bounds)
    bad_bounds = bounds.copy()
    bad_bounds[0, 1] = np.inf
    with pytest.raises(ValueError):
        momentum_hotspots(entry, centres, bad_bounds)
    with pytest.raises((TypeError, ValueError)):
        momentum_hotspots(entry, centres, np.zeros((8, 2)))
    with pytest.raises((TypeError, ValueError)):
        momentum_hotspots(["momentum_residual_cell"], centres, bounds)


def test_compare_rejects_silently_dropped_or_coerced_columns() -> None:
    centres, bounds, ux = grid()
    nan_centres = centres.copy()
    nan_centres[0, 0] = np.nan  # was silently dropping the first column
    with pytest.raises(ValueError):
        compare_wall_reconstructions(nan_centres, bounds, ux)
    nan_bounds = bounds.copy()
    nan_bounds[0, 2] = np.nan
    with pytest.raises(ValueError):
        compare_wall_reconstructions(centres, nan_bounds, ux)
    with pytest.raises((TypeError, ValueError)):
        compare_wall_reconstructions(centres, bounds, np.array([True] * 8))
    with pytest.raises((TypeError, ValueError)):
        compare_wall_reconstructions(centres, bounds, np.array(["1"] * 8))
    with pytest.raises((TypeError, ValueError)):
        compare_wall_reconstructions(centres[:, :2], bounds, ux)
    huge = ux.copy()
    huge[0] = 1e308
    with pytest.raises(ValueError):
        compare_wall_reconstructions(centres, bounds, huge)


def test_upstream_rejects_nonfinite_or_misshapen_inputs() -> None:
    centres, _, ux = grid()
    upstream = np.vstack((np.array([[-4.5 * H, 0.5 * H, 0.0]]), centres))
    values = np.concatenate(([40.0], ux))
    assert upstream_reference_probe(upstream, values)["nearest_sample_x_over_h"] == -4.5
    bad = values.copy()
    bad[0] = np.nan
    with pytest.raises(ValueError):
        upstream_reference_probe(upstream, bad)
    with pytest.raises((TypeError, ValueError)):
        upstream_reference_probe(upstream, values[:-1])
    with pytest.raises((TypeError, ValueError)):
        upstream_reference_probe(upstream[:, :2], values)


@pytest.mark.parametrize(
    "text",
    [
        json.dumps({**nominal_history(), "converged": "false"}),
        json.dumps({**nominal_history(), "converged": 1}),
        '{"converged": false, "converged": true, "history": []}',
        '{"converged": false, "history": [{"momentum_equation_residual_rhs_relative": NaN}]}',
        '{"converged": false, "history": [{"continuity_normalized": Infinity}]}',
        "[]",
        json.dumps({"converged": False, "history": ["x"]}),
        json.dumps(
            {
                "converged": False,
                "history": [{FIELD: {"a": 1}, "continuity_normalized": -5}],
            }
        ),
        json.dumps(
            {
                "converged": False,
                "history": [{FIELD: 0.01, "continuity_normalized": "0.5"}],
            }
        ),
        json.dumps({"converged": False, "history": [{"momentum_residual_cell": 0.9}]}),
        json.dumps({"converged": False, "history": {}}),
        "not json",
    ],
)
def test_analyse_rejects_malformed_history(tmp_path: Path, text: str) -> None:
    vtu, history = write_case(tmp_path, text)
    with pytest.raises((TypeError, ValueError)):
        analyse(vtu, history)


def test_analyse_rejects_missing_and_nonregular_history(tmp_path: Path) -> None:
    vtu, _ = write_case(tmp_path)
    with pytest.raises((TypeError, ValueError)):
        analyse(vtu, tmp_path / "missing.json")
    with pytest.raises((TypeError, ValueError)):
        analyse(vtu, tmp_path)
    if hasattr(os, "mkfifo"):
        fifo = tmp_path / "history.fifo"
        os.mkfifo(fifo)
        with pytest.raises((TypeError, ValueError)):
            analyse(vtu, fifo)


def test_main_is_clean_and_never_overwrites(tmp_path: Path, capsys) -> None:
    vtu, history = write_case(tmp_path)
    output = tmp_path / "report.json"
    output.write_text("evidence", encoding="utf-8")
    args = ["--vtu", str(vtu), "--history", str(history), "--output", str(output)]
    assert main(args) == 2
    assert output.read_text(encoding="utf-8") == "evidence"
    # Output must not destroy either input, directly or through a symlink.
    for target in (vtu, history):
        before = target.read_bytes()
        assert (
            main(
                ["--vtu", str(vtu), "--history", str(history), "--output", str(target)]
            )
            == 2
        )
        assert target.read_bytes() == before
    link = tmp_path / "link.json"
    link.symlink_to(history)
    before = history.read_bytes()
    assert (
        main(["--vtu", str(vtu), "--history", str(history), "--output", str(link)]) == 2
    )
    assert history.read_bytes() == before
    # Missing parent is an error, not a silent mkdir; bad history is exit 2.
    assert (
        main(
            [
                "--vtu",
                str(vtu),
                "--history",
                str(history),
                "--output",
                str(tmp_path / "nope" / "report.json"),
            ]
        )
        == 2
    )
    assert not (tmp_path / "nope").exists()
    history.write_text("[]", encoding="utf-8")
    assert (
        main(
            [
                "--vtu",
                str(vtu),
                "--history",
                str(history),
                "--output",
                str(tmp_path / "other.json"),
            ]
        )
        == 2
    )
    assert "Traceback" not in capsys.readouterr().err
