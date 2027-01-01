"""Fail-closed validation for the NASA BFS comparison (diagnostic only)."""

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from scripts.qualify_bfs_nasa_fields_v16 import (
    ComparisonError,
    audit_data,
    compare_cf,
    compare_cp,
    compare_profiles,
    compare_reattachment,
    main,
    read_nasa_cf,
    read_nasa_cp,
    read_nasa_profiles,
)

STATIONS = (-4.0, 1.0, 4.0, 6.0, 10.0)
SCRIPT = (
    Path(__file__).resolve().parents[2] / "scripts" / ("qualify_bfs_nasa_fields_v16.py")
)


def cf_text(rows=12):
    return "\n".join(f"{i} 0.001 0.0001" for i in range(rows)) + "\n"


def cp_text():
    return (
        'zone,t="bottom wall"\n'
        + "\n".join(f"{i} 0.1 0.2" for i in range(5))
        + '\nzone,t="top wall"\n'
        + "\n".join(f"{i} 0.3 0.4" for i in range(5))
        + "\n"
    )


def profiles_text(stations=STATIONS):
    return "".join(
        f'zone,t="exp, x/H={station:g}"\n'
        + "\n".join(f"{i} {i * 0.1} 0.5 0.2 1.0 1.0 -10.0 0 0 0 0" for i in range(1, 6))
        + "\n"
        for station in stations
    )


def write_nasa(root: Path) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    (root / "cf.exp.dat").write_text(cf_text())
    (root / "cp.expnew.dat").write_text(cp_text())
    (root / "profiles.exp.dat").write_text(profiles_text())
    return root


def prediction():
    return {
        "cf_method": "independent_second_order_wall_shear",
        "cf": [{"x_h": i, "cf": 0.001} for i in range(12)],
        "cp_convention": "original",
        "cp": {
            "bottom wall": [{"x_h": i, "cp": 0.2} for i in range(5)],
            "top wall": [{"x_h": i, "cp": 0.4} for i in range(5)],
        },
        "reattachment_x_h": 6.26,
        "reattachment_method": "wall_shear_zero_crossing",
        "profiles": {
            f"{station:g}": [
                {"y_h": i * 0.1, "u_ref": 0.5, "v_ref": 0.2, "uv_ref2": -0.01}
                for i in range(1, 6)
            ]
            for station in STATIONS
        },
    }


def test_valid_fixture_still_diagnostic_only(tmp_path):
    result = audit_data(write_nasa(tmp_path / "nasa"), prediction())
    assert result["physical_validation"] == "NOT_QUALIFIED"
    assert result["cf_diagnostic"]["max_abs_experimental_sigma"] == 0.0


@pytest.mark.parametrize(
    "bad_line",
    [
        "5 0.001 0.0001 9",  # extra column
        "5 0.001",  # truncated row
        "5 nan 0.0001",  # nonfinite value
        "5 1e999 0.0001",  # overflowing value
        "5 1e-999 0.0001",  # underflowing value silently becoming zero
        "5 0.00_1 0.0001",  # underscore literal is not Tecplot data
        "garbage row here",
    ],
)
def test_cf_malformed_row_is_not_silently_dropped(tmp_path, bad_line):
    path = tmp_path / "cf.exp.dat"
    lines = cf_text().splitlines()
    lines[5] = bad_line
    path.write_text("\n".join(lines) + "\n")
    with pytest.raises(ComparisonError):
        read_nasa_cf(path)


def test_cf_tecplot_forms_are_read_not_dropped(tmp_path):
    path = tmp_path / "cf.exp.dat"
    body = "\n".join(f"{i},1.0D-3,1.0D-4" for i in range(12))
    path.write_bytes(b'\xef\xbb\xbfvariables="x","cf","error"\n' + body.encode())
    rows = read_nasa_cf(path)
    assert len(rows) == 12
    assert rows[0] == {"x_h": 0.0, "cf": 0.001, "sigma": 0.0001}


def test_cf_second_zone_is_not_merged(tmp_path):
    path = tmp_path / "cf.exp.dat"
    second = "\n".join(f"{i} 0.001 0.0001" for i in range(12, 24))
    path.write_text('zone t="a"\n' + cf_text() + 'zone t="b"\n' + second + "\n")
    with pytest.raises(ComparisonError):
        read_nasa_cf(path)


def test_cf_symlink_and_fifo_are_rejected(tmp_path):
    target = tmp_path / "real.dat"
    target.write_text(cf_text())
    link = tmp_path / "cf.exp.dat"
    link.symlink_to(target)
    with pytest.raises(ComparisonError):
        read_nasa_cf(link)
    fifo = tmp_path / "fifo.dat"
    os.mkfifo(fifo)
    code = (
        "from pathlib import Path;"
        "from scripts.qualify_bfs_nasa_fields_v16 import read_nasa_cf;"
        f"read_nasa_cf(Path({str(fifo)!r}))"
    )
    proc = subprocess.run(
        [sys.executable, "-c", code],
        cwd=SCRIPT.parents[1],
        check=False,
        capture_output=True,
        text=True,
        timeout=10,
    )
    assert proc.returncode != 0
    assert "ComparisonError" in proc.stderr


def test_cf_oversized_file_is_rejected_by_size(tmp_path):
    path = tmp_path / "cf.exp.dat"
    with path.open("wb") as stream:
        stream.truncate(64 * 1024 * 1024 + 1)
    with pytest.raises(ComparisonError, match="size|bound|exceed"):
        read_nasa_cf(path)


@pytest.mark.parametrize(
    "text",
    [
        # duplicate bottom-wall zone merged into one curve
        'zone,t="bottom wall"\n'
        + "\n".join(f"{i} 0.1 0.2" for i in range(3))
        + '\nzone,t="bottom wall"\n'
        + "\n".join(f"{i} 0.1 0.2" for i in range(3, 6))
        + '\nzone,t="top wall"\n'
        + "\n".join(f"{i} 0.3 0.4" for i in range(5)),
        # nonmonotone x within a wall
        'zone,t="bottom wall"\n0 0.1 0.2\n2 0.1 0.2\n1 0.1 0.2\n3 0.1 0.2\n4 0.1 0.2\n'
        'zone,t="top wall"\n' + "\n".join(f"{i} 0.3 0.4" for i in range(5)),
        # duplicate x within a wall
        'zone,t="bottom wall"\n0 0.1 0.2\n1 0.1 0.2\n1 0.1 0.2\n3 0.1 0.2\n4 0.1 0.2\n'
        'zone,t="top wall"\n' + "\n".join(f"{i} 0.3 0.4" for i in range(5)),
        # trailing empty unknown zone
        cp_text() + 'zone,t="side wall"\n',
        # malformed data row
        cp_text()
        .replace("2 0.1 0.2", "2 0.1 0.2 0.3")
        .replace('zone,t="top wall"', '5 0.1 0.2\nzone,t="top wall"'),
    ],
)
def test_cp_corrupt_zones_are_rejected(tmp_path, text):
    path = tmp_path / "cp.expnew.dat"
    path.write_text(text)
    with pytest.raises(ComparisonError):
        read_nasa_cp(path)


@pytest.mark.parametrize(
    "mutate",
    [
        lambda text: text.replace("2 0.2 0.5", "2 0.1 0.5", 1),  # duplicate y
        lambda text: text.replace("1.0 1.0 -10.0", "-1.0 1.0 -10.0", 1),  # uu < 0
        lambda text: text.replace("1.0 1.0 -10.0", "1.0 -1.0 -10.0", 1),  # vv < 0
        lambda text: text.replace("0 0 0 0", "0 0 0 0 0", 1),  # extra column
        lambda text: text + 'zone,t="exp, x/H=1.2.3"\n',  # malformed station
        lambda text: text + 'zone,t="unlabelled"\n',  # empty unknown zone
        lambda text: text.replace("x/H=10", "x/H=10abc"),  # station suffix
    ],
)
def test_profiles_corrupt_rows_are_rejected(tmp_path, mutate):
    path = tmp_path / "profiles.exp.dat"
    path.write_text(mutate(profiles_text()))
    with pytest.raises(ComparisonError):
        read_nasa_profiles(path)


def test_compare_cf_rejects_bad_reference_and_prediction():
    nasa = [{"x_h": float(i), "cf": 0.001, "sigma": 0.0001} for i in range(3)]
    predicted = [{"x_h": i, "cf": 0.001} for i in range(3)]
    for bad_nasa in (
        [],
        [{**row, "sigma": 0.0} for row in nasa],
        [{**row, "sigma": -0.1} for row in nasa],
        [{**row, "sigma": True} for row in nasa],
        [{**row, "sigma": "0.0001"} for row in nasa],
        [{**row, "extra": 1} for row in nasa],
    ):
        with pytest.raises(ComparisonError):
            compare_cf(bad_nasa, predicted)
    for bad_predicted in (
        [{"x_h": 0, "cf": True}, {"x_h": 1, "cf": 0.1}, {"x_h": 2, "cf": 0.1}],
        [{"x_h": 0, "cf": "0.1"}, {"x_h": 1, "cf": 0.1}, {"x_h": 2, "cf": 0.1}],
        [predicted[1], predicted[0], predicted[2]],  # unsorted, not sorted for us
        [{**row, "extra": 1} for row in predicted],
        [{"x_h": 0, "cf": 10**400}, {"x_h": 1, "cf": 0.1}, {"x_h": 2, "cf": 0.1}],
        "not-a-list",
    ):
        with pytest.raises(ComparisonError):
            compare_cf(nasa, bad_predicted)


def test_compare_cf_extreme_values_do_not_return_infinity():
    nasa = [{"x_h": 0.0, "cf": -1e308, "sigma": 1e-308}]
    predicted = [{"x_h": 0, "cf": 1e308}, {"x_h": 1, "cf": 1e308}]
    with pytest.raises(ComparisonError):
        compare_cf(nasa, predicted)


def test_compare_cp_rejects_empty_extra_and_bad_walls():
    reference = {
        wall: [
            {"x_h": float(i), "cp_shifted": 0.1, "cp_original": 0.2} for i in range(3)
        ]
        for wall in ("bottom wall", "top wall")
    }
    predicted = {
        wall: [{"x_h": i, "cp": 0.2} for i in range(3)]
        for wall in ("bottom wall", "top wall")
    }
    with pytest.raises(ComparisonError):
        compare_cp({}, predicted, "original")
    with pytest.raises(ComparisonError):
        compare_cp({**reference, "bottom wall": []}, predicted, "original")
    with pytest.raises(ComparisonError):
        compare_cp(
            {**reference, "side wall": reference["bottom wall"]},
            {**predicted, "side wall": predicted["bottom wall"]},
            "original",
        )
    with pytest.raises(ComparisonError):
        compare_cp(
            reference, {**predicted, "side wall": predicted["top wall"]}, "original"
        )


def test_compare_profiles_rejects_extra_and_missing_stations(tmp_path):
    nasa = read_nasa_profiles(_write(tmp_path, profiles_text()))
    predicted = prediction()["profiles"]
    with pytest.raises(ComparisonError):
        compare_profiles(nasa, {**predicted, "2": predicted["1"]})
    incomplete = {k: v for k, v in nasa.items() if k != 10.0}
    with pytest.raises(ComparisonError):
        compare_profiles(incomplete, predicted)
    bad = {station: [dict(row) for row in rows] for station, rows in nasa.items()}
    bad[1.0][0]["uu_ref2"] = -0.001
    with pytest.raises(ComparisonError):
        compare_profiles(bad, predicted)


def _write(tmp_path, text):
    path = tmp_path / "profiles.exp.dat"
    path.write_text(text)
    return path


def test_compare_reattachment_rejects_huge_and_non_dict():
    with pytest.raises(ComparisonError):
        compare_reattachment(
            {
                "reattachment_x_h": 10**400,
                "reattachment_method": "wall_shear_zero_crossing",
            }
        )
    with pytest.raises(ComparisonError):
        compare_reattachment([6.26])


@pytest.mark.parametrize("method", ["banana", "First_Order", " first_order ", 123, ""])
def test_audit_rejects_undocumented_cf_method(tmp_path, method):
    pred = prediction()
    pred["cf_method"] = method
    with pytest.raises(ComparisonError):
        audit_data(write_nasa(tmp_path / "nasa"), pred)


def test_audit_rejects_symlinked_dir_and_file(tmp_path):
    nasa = write_nasa(tmp_path / "nasa")
    link_dir = tmp_path / "link"
    link_dir.symlink_to(nasa, target_is_directory=True)
    with pytest.raises(ComparisonError):
        audit_data(link_dir, None)
    target = tmp_path / "elsewhere.dat"
    target.write_text(cf_text())
    (nasa / "cf.exp.dat").unlink()
    (nasa / "cf.exp.dat").symlink_to(target)
    with pytest.raises(ComparisonError):
        audit_data(nasa, None)


def _run_main(tmp_path, prediction_text=None, output_name="report.json"):
    nasa = write_nasa(tmp_path / "nasa")
    argv = ["--nasa-dir", str(nasa), "--output", str(tmp_path / output_name)]
    if prediction_text is not None:
        pred = tmp_path / "prediction.json"
        pred.write_text(prediction_text)
        argv += ["--prediction-json", str(pred)]
    return main(argv), tmp_path / output_name, nasa


def test_main_rejects_duplicate_keys_nan_and_null_prediction(tmp_path):
    valid = json.dumps(prediction())
    duplicate = valid.replace(
        '"cf_method": "independent_second_order_wall_shear"',
        '"cf_method": "first_order", '
        '"cf_method": "independent_second_order_wall_shear"',
    )
    for index, text in enumerate([duplicate, valid[:-1] + ', "extra": NaN}', "null"]):
        case = tmp_path / str(index)
        case.mkdir()
        rc, output, _ = _run_main(case, text)
        assert rc == 3
        report = json.loads(output.read_text())
        assert "cf_diagnostic" not in report
        assert report["physical_validation"] == "NOT_QUALIFIED"


def test_main_output_must_not_overwrite_inputs(tmp_path):
    nasa = write_nasa(tmp_path / "nasa")
    original = (nasa / "cf.exp.dat").read_text()
    rc = main(["--nasa-dir", str(nasa), "--output", str(nasa / "cf.exp.dat")])
    assert rc == 2
    assert (nasa / "cf.exp.dat").read_text() == original
    target = tmp_path / "target.json"
    target.write_text("keep me")
    link = tmp_path / "report.json"
    link.symlink_to(target)
    rc = main(["--nasa-dir", str(nasa), "--output", str(link)])
    assert rc == 2
    assert target.read_text() == "keep me"


def test_main_duplicate_option_and_fifo_prediction(tmp_path):
    nasa = write_nasa(tmp_path / "nasa")
    output = tmp_path / "report.json"
    rc = main(
        [
            "--nasa-dir",
            str(nasa),
            "--nasa-dir",
            str(nasa),
            "--output",
            str(output),
        ]
    )
    assert rc == 2
    assert not output.exists()
    fifo = tmp_path / "prediction.json"
    os.mkfifo(fifo)
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--nasa-dir",
            str(nasa),
            "--prediction-json",
            str(fifo),
            "--output",
            str(output),
        ],
        cwd=SCRIPT.parents[1],
        check=False,
        capture_output=True,
        text=True,
        timeout=10,
    )
    assert proc.returncode == 3
    assert "cf_diagnostic" not in json.loads(output.read_text())
