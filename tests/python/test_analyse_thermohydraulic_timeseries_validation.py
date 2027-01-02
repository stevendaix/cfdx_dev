"""Fail-closed validation regressions for analyse_thermohydraulic_timeseries."""

from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts import analyse_thermohydraulic_timeseries as diag

HEADER = "time_s,station,u_x_m_s,u_y_m_s,u_z_m_s"
SCRIPT = ROOT / "scripts" / "analyse_thermohydraulic_timeseries.py"


def write_series(
    path: Path,
    n: int = 200,
    *,
    header: str = HEADER,
    station: str = "core",
    ux=None,
    extra: str = "",
) -> Path:
    lines = [header]
    for j in range(n):
        value = 1.0 + 0.1 * math.sin(j) if ux is None else ux(j)
        lines.append(f"{j * 0.02},{station},{value},0,0{extra}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def run_cli(samples: Path, output: Path, *extra: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--samples",
            str(samples),
            "--output",
            str(output),
            "--minimum-independent-samples",
            "2",
            *extra,
        ],
        capture_output=True,
        check=False,
        text=True,
        timeout=60,
    )


def test_valid_series_hash_and_extra_column(tmp_path):
    path = write_series(
        tmp_path / "s.csv", header=HEADER + ",pressure_pa", extra=",101325"
    )
    result = diag.compute(path, min_effective=2)
    assert result["source_sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
    json.dumps(result, allow_nan=False)
    # A plain string path is a legitimate path-like input.
    assert diag.compute(str(path), min_effective=2)["samples"] == 200


@pytest.mark.parametrize(
    "mutate",
    [
        # Duplicate header: the second u_x column must not silently win.
        lambda text: text.replace(
            HEADER, "time_s,station,u_x_m_s,u_x_m_s,u_y_m_s,u_z_m_s", 1
        ).replace(",core,", ",core,999,", 1),
        # Row wider than the header: trailing data must not be dropped.
        lambda text: text.replace(",0,0\n", ",0,0,EXTRA\n", 1),
        # Row narrower than the header.
        lambda text: text.replace(",0,0\n", ",0\n", 1),
        # Blank line inside the record block.
        lambda text: text.replace("\n", "\n\n", 1),
        # UTF-8 BOM corrupts the first header name.
        lambda text: "\ufeff" + text,
    ],
)
def test_malformed_csv_structure_rejected(tmp_path, mutate):
    path = write_series(tmp_path / "s.csv")
    path.write_text(mutate(path.read_text(encoding="utf-8")), encoding="utf-8")
    with pytest.raises(diag.TimeseriesError):
        diag.compute(path, min_effective=2)


@pytest.mark.parametrize(
    "payload",
    [
        b"\x00",  # NUL byte: csv.Error must not escape raw
        b"\xff",  # invalid UTF-8 must not escape raw
    ],
)
def test_binary_garbage_rejected_cleanly(tmp_path, payload):
    path = write_series(tmp_path / "s.csv")
    with path.open("ab") as stream:
        stream.write(b"9,cor" + payload + b"e,1,0,0\n")
    with pytest.raises(diag.TimeseriesError):
        diag.compute(path, min_effective=2)


@pytest.mark.parametrize(
    "value",
    ["1_0", " 1", "1 ", "١", "nan", "inf", "-inf", "1e999", "", "0x1", "1,5"],
)
def test_noncanonical_numbers_rejected(tmp_path, value):
    path = tmp_path / "s.csv"
    rows = "".join(f"{j * 0.02},core,{value},0,0\n" for j in range(200))
    if "," in value:  # keep the field count: quote it
        rows = "".join(f'{j * 0.02},core,"{value}",0,0\n' for j in range(200))
    path.write_text(HEADER + "\n" + rows, encoding="utf-8")
    with pytest.raises(diag.TimeseriesError):
        diag.compute(path, min_effective=2)


@pytest.mark.parametrize("value", ["+.5", "1.", "1e-3", "-0", "+2"])
def test_canonical_numbers_accepted(tmp_path, value):
    path = tmp_path / "s.csv"
    path.write_text(
        HEADER + "\n" + "".join(f"{j * 0.02},core,{value},0,0\n" for j in range(200)),
        encoding="utf-8",
    )
    result = diag.compute(path, min_effective=2)
    assert result["stations"]["core"]["mean"]["u_x_m_s"] == pytest.approx(
        float(value), rel=1e-12, abs=1e-15
    )


@pytest.mark.parametrize(
    "station",
    [" core", "core ", "co\x01re", "co\nre", "a/b", "a\\b", "", "x" * 257],
)
def test_invalid_station_rejected(tmp_path, station):
    path = tmp_path / "s.csv"
    quoted = '"' + station.replace('"', '""') + '"'
    path.write_text(
        HEADER + "\n" + "".join(f"{j * 0.02},{quoted},1,0,0\n" for j in range(200)),
        encoding="utf-8",
    )
    with pytest.raises(diag.TimeseriesError):
        diag.compute(path, min_effective=2)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"discard": True},
        {"discard": 2.0},
        {"discard": "2"},
        {"blocks": 2.0},
        {"blocks": True},
        {"min_samples": "64"},
        {"min_samples": True},
        {"min_effective": 2.5},
        {"min_effective": True},
        {"min_effective": "2"},
        {"max_relative_drift": True},
        {"max_relative_drift": "0.15"},
        {"max_relative_drift": float("nan")},
        {"max_relative_drift": float("inf")},
        {"max_relative_drift": 0},
    ],
)
def test_parameter_coercions_rejected(tmp_path, kwargs):
    path = write_series(tmp_path / "s.csv")
    with pytest.raises(diag.TimeseriesError):
        diag.compute(path, **{"min_effective": 2, **kwargs})


def test_int_drift_tolerance_accepted(tmp_path):
    path = write_series(tmp_path / "s.csv")
    assert diag.compute(path, min_effective=2, max_relative_drift=1)["samples"] == 200


@pytest.mark.parametrize("bad_path", [None, 42])
def test_invalid_path_rejected_cleanly(bad_path):
    with pytest.raises(diag.TimeseriesError):
        diag.compute(bad_path, min_effective=2)


def test_missing_and_directory_input_rejected_cleanly(tmp_path):
    with pytest.raises(diag.TimeseriesError):
        diag.compute(tmp_path / "absent.csv", min_effective=2)
    with pytest.raises(diag.TimeseriesError):
        diag.compute(tmp_path, min_effective=2)


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO support")
def test_fifo_input_does_not_block(tmp_path):
    fifo = tmp_path / "samples.csv"
    os.mkfifo(fifo)
    with pytest.raises(diag.TimeseriesError):
        diag.compute(fifo, min_effective=2)


def test_size_and_row_bounds_enforced(tmp_path, monkeypatch):
    path = write_series(tmp_path / "s.csv")
    monkeypatch.setattr(diag, "MAX_CSV_BYTES", 128)
    with pytest.raises(diag.TimeseriesError):
        diag.compute(path, min_effective=2)
    monkeypatch.setattr(diag, "MAX_CSV_BYTES", 256 << 20)
    monkeypatch.setattr(diag, "MAX_CSV_ROWS", 10)
    with pytest.raises(diag.TimeseriesError):
        diag.compute(path, min_effective=2)


def test_huge_fluctuation_overflow_rejected_not_promoted(tmp_path):
    path = write_series(tmp_path / "s.csv", ux=lambda j: 1e308 if j % 2 else -1e308)
    with pytest.raises(diag.TimeseriesError):
        diag.compute(path, min_effective=2)


def test_huge_constant_series_stays_finite(tmp_path):
    path = write_series(tmp_path / "s.csv", ux=lambda j: 1e308)
    result = diag.compute(path, min_effective=2)
    core = result["stations"]["core"]
    assert core["mean"]["u_x_m_s"] == 1e308
    assert core["rms"]["u_x_m_s"] == 0.0
    assert core["effective_samples_estimate"]["u_x_m_s"] == 200.0
    assert core["maximum_block_mean_drift"]["u_x_m_s"] == 0.0
    json.dumps(result, allow_nan=False)


def test_subnormal_time_step_rejected(tmp_path):
    path = tmp_path / "s.csv"
    path.write_text(
        HEADER + "\n" + "".join(f"{j * 5e-324!r},core,1,0,0\n" for j in range(200)),
        encoding="utf-8",
    )
    with pytest.raises(diag.TimeseriesError):
        diag.compute(path, min_effective=2)


def test_tiny_slow_fluctuation_not_fully_independent(tmp_path):
    # Same autocorrelation shape as an O(1) fluctuation (neff ~ 2.6 for
    # n=2000): a 1e-7 K ripple on 300 K must not claim 2000 independent
    # samples and pass the stationarity gate.
    path = tmp_path / "s.csv"
    lines = [HEADER + ",temperature_k"]
    for j in range(2000):
        temp = 300 + 1e-7 * math.sin(2 * math.pi * j / 2000)
        lines.append(f"{j * 0.02},core,1,0,0,{temp!r}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    result = diag.compute(path)
    core = result["stations"]["core"]
    assert core["effective_samples_estimate"]["temperature_k"] < 10
    assert core["stationary_at_declared_gates"] is False
    assert result["status"] == "INCOMPLETE_TIME_STATISTICS"


def test_tiny_signal_drift_not_crushed_by_absolute_floor(tmp_path):
    # Block means span ~0.75e-12 around a 1.5e-12 mean: relative drift
    # ~0.5, not the 0.0075 an absolute 1e-10 floor used to report.
    path = write_series(tmp_path / "s.csv", n=2000, ux=lambda j: 1e-12 * (1 + j / 2000))
    result = diag.compute(path, min_effective=2)
    drift = result["stations"]["core"]["maximum_block_mean_drift"]["u_x_m_s"]
    assert drift > 0.4


def test_cli_fresh_output_and_error_json(tmp_path):
    samples = write_series(tmp_path / "s.csv")
    output = tmp_path / "out.json"
    proc = run_cli(samples, output)
    assert proc.returncode == 0, proc.stderr
    assert json.loads(output.read_text(encoding="utf-8"))["samples"] == 200

    bad = write_series(tmp_path / "bad.csv", n=10)
    error_output = tmp_path / "error.json"
    proc = run_cli(bad, error_output)
    assert proc.returncode == 2
    payload = json.loads(error_output.read_text(encoding="utf-8"))
    assert payload["status"] == "INCOMPLETE_TIME_STATISTICS"
    assert "error" in payload


def test_cli_never_overwrites_existing_output(tmp_path):
    samples = write_series(tmp_path / "s.csv")
    output = tmp_path / "out.json"
    output.write_text("PREVIOUS EVIDENCE", encoding="utf-8")
    proc = run_cli(samples, output)
    assert proc.returncode == 2
    assert output.read_text(encoding="utf-8") == "PREVIOUS EVIDENCE"


def test_cli_symlink_output_target_untouched(tmp_path):
    samples = write_series(tmp_path / "s.csv")
    victim = tmp_path / "victim.txt"
    victim.write_text("VICTIM", encoding="utf-8")
    link = tmp_path / "link.json"
    link.symlink_to(victim)
    proc = run_cli(samples, link)
    assert proc.returncode == 2
    assert victim.read_text(encoding="utf-8") == "VICTIM"


def test_cli_output_equal_to_input_preserves_samples(tmp_path):
    samples = write_series(tmp_path / "s.csv")
    before = samples.read_bytes()
    proc = run_cli(samples, samples)
    assert proc.returncode == 2
    assert samples.read_bytes() == before


def test_cli_output_parent_is_file_fails_cleanly(tmp_path):
    samples = write_series(tmp_path / "s.csv")
    proc = run_cli(samples, samples / "sub" / "out.json")
    assert proc.returncode == 2
    assert "Traceback" not in proc.stderr


def test_cli_huge_fluctuation_writes_error_json(tmp_path):
    samples = write_series(tmp_path / "s.csv", ux=lambda j: 1e308 if j % 2 else -1e308)
    output = tmp_path / "out.json"
    proc = run_cli(samples, output)
    assert proc.returncode == 2
    assert "Traceback" not in proc.stderr
    payload = json.loads(output.read_text(encoding="utf-8"))
    assert payload["status"] == "INCOMPLETE_TIME_STATISTICS"
    assert "error" in payload
