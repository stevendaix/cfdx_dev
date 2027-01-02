"""Fail-closed validation for the two-grid NACA wall pressure audit."""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/naca_wall_pressure_grid_audit.py"
SPEC = importlib.util.spec_from_file_location("naca_grid_audit", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(MODULE)

HEADER = "face,x_over_c,y_over_c,Cp,Cf_tangent,Cd_pressure_face,Cd_viscous_face"


def rows(count=15, cd_pressure=0.01, cd_viscous=0.02):
    out = []
    edges = (0.0, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 1.0)
    for i in range(count):
        scaled = 7 * (i + 0.5) / count
        index = min(int(scaled), 6)
        x = edges[index] + (scaled - index) * (edges[index + 1] - edges[index])
        y = 0.0 if i == count // 2 else (0.02 if i % 2 else -0.02) + i * 1e-4
        out.append(
            {
                "face": i,
                "x_over_c": x,
                "y_over_c": y,
                "Cp": 0.4,
                "Cf_tangent": 0.01,
                "Cd_pressure_face": cd_pressure / count,
                "Cd_viscous_face": cd_viscous / count,
            }
        )
    return out


def text(data=None):
    data = rows() if data is None else data
    lines = [HEADER]
    for r in data:
        lines.append(
            ",".join(
                [str(r["face"])] + [format(r[k], ".17g") for k in MODULE.COLUMNS[1:]]
            )
        )
    return "\n".join(lines) + "\n"


def write(tmp_path, name="coarse.csv", content=None):
    path = tmp_path / name
    path.write_text(text() if content is None else content, encoding="utf-8")
    return path


def test_valid_profile_and_main(tmp_path):
    coarse = write(tmp_path, "coarse.csv", text(rows(15)))
    fine = write(tmp_path, "fine.csv", text(rows(31, 0.012, 0.018)))
    parsed = MODULE.read_profile(coarse)
    assert len(parsed) == 15 and parsed[0]["face"] == 0
    output = tmp_path / "out.json"
    assert (
        MODULE.main(
            ["--coarse", str(coarse), "--fine", str(fine), "--output", str(output)]
        )
        == 0
    )
    result = json.loads(output.read_text())
    assert result["status"] == "TWO_GRID_DIAGNOSTIC_NOT_QUALIFIED"
    assert sum(r["cd_pressure_coarse"] for r in result["regions"]) == pytest.approx(
        sum(r["Cd_pressure_face"] for r in parsed)
    )


@pytest.mark.parametrize(
    "mutate",
    [
        lambda t: t.replace("0.40000000000000002", "0.4", 1),  # short token
        lambda t: t.replace("\n0,", "\n+0,", 1),
        lambda t: t.replace("\n0,", "\n0.5,", 1),
        lambda t: t.replace("\n0,", "\n-1,", 1),
        lambda t: t.replace("0.40000000000000002", "1_0", 1),
        lambda t: t.replace("0.40000000000000002", "1e-999", 1),
        lambda t: t.replace("0.40000000000000002", " 0.40000000000000002", 1),
        lambda t: t.replace("0.40000000000000002", '"0.40000000000000002"', 1),
        lambda t: t + "\n",
        lambda t: t.replace("\n", "\r\n"),
        lambda t: t.rstrip("\n"),
        lambda t: t.replace(HEADER, HEADER + ",extra", 1),
        lambda t: "\n".join(t.splitlines()[:-1]) + ",9\n",
        lambda t: (
            "\n".join(t.splitlines()[:-1] + [t.splitlines()[-1].rsplit(",", 1)[0]])
            + "\n"
        ),
    ],
)
def test_non_producer_csv_rejected(tmp_path, mutate):
    with pytest.raises(ValueError):
        MODULE.read_profile(write(tmp_path, content=mutate(text())))


@pytest.mark.parametrize(
    "change",
    [
        lambda d: d[1].update(face=0),
        lambda d: d[1].update(x_over_c=d[0]["x_over_c"], y_over_c=d[0]["y_over_c"]),
        lambda d: [r.update(y_over_c=0.03 + i * 1e-4) for i, r in enumerate(d)],
        lambda d: d[0].update(y_over_c=0.0),
        lambda d: d[0].update(x_over_c=1.001),
        lambda d: d[0].update(x_over_c=-0.1),
        lambda d: d.pop(),
    ],
)
def test_incoherent_profile_rejected(tmp_path, change):
    data = rows()
    change(data)
    with pytest.raises(ValueError):
        MODULE.read_profile(write(tmp_path, content=text(data)))


def test_symlink_directory_and_non_utf8_rejected(tmp_path):
    target = write(tmp_path)
    link = tmp_path / "link.csv"
    link.symlink_to(target)
    with pytest.raises(ValueError):
        MODULE.read_profile(link)
    with pytest.raises(ValueError):
        MODULE.read_profile(tmp_path)
    bad = tmp_path / "bad.csv"
    bad.write_bytes(b"\xff\xfe\n")
    with pytest.raises(ValueError):
        MODULE.read_profile(bad)


def test_fifo_does_not_block(tmp_path):
    fifo = tmp_path / "fifo.csv"
    os.mkfifo(fifo)
    fine = write(tmp_path, "fine.csv", text(rows(31)))
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--coarse",
            str(fifo),
            "--fine",
            str(fine),
            "--output",
            str(tmp_path / "out.json"),
        ],
        check=False,
        capture_output=True,
        text=True,
        timeout=10,
    )
    assert proc.returncode == 2
    assert "Traceback" not in proc.stderr


@pytest.mark.parametrize(
    "change",
    [
        lambda c, f: c[1].update(face=0),
        lambda c, f: c[0].update(face=1.5),
        lambda c, f: c[0].update(face=True),
        lambda c, f: c[0].update(Cp="0.4"),
        lambda c, f: c[0].update(Cp=float("nan")),
        lambda c, f: c[0].pop("Cp"),
        lambda c, f: c[0].update(extra=1),
        lambda c, f: c[0].update(x_over_c=1.001),
        lambda c, f: c[0].update(x_over_c=-0.1),
    ],
)
def test_audit_api_rejects_incoherent_rows(change):
    coarse, fine = rows(15), rows(31)
    change(coarse, fine)
    with pytest.raises(ValueError):
        MODULE.audit(coarse, fine)


def test_audit_exact_sums_avoid_overflow_and_reject_unrepresentable():
    coarse, fine = rows(15), rows(31)
    for r in coarse:
        r["Cd_pressure_face"] = 0.0
    coarse[0]["Cd_pressure_face"] = 1e308
    coarse[2]["Cd_pressure_face"] = 1e308
    coarse[4]["Cd_pressure_face"] = -1e308
    result = MODULE.audit(coarse, fine)
    assert result["cd_pressure_delta"] == pytest.approx(0.01 - 1e308, rel=1e-12)
    # Region delta beyond float range must fail closed, not emit inf.
    coarse[0]["Cd_pressure_face"] = 1.7e308
    coarse[3]["Cd_pressure_face"] = -1.7e308
    coarse[2]["Cd_pressure_face"] = 0.0
    coarse[4]["Cd_pressure_face"] = 0.0
    fine[0]["Cd_pressure_face"] = -1.7e308
    fine[5]["Cd_pressure_face"] = 1.7e308
    with pytest.raises(ValueError):
        MODULE.audit(coarse, fine)


def test_main_rejects_unsafe_output_and_cli(tmp_path):
    coarse = write(tmp_path, "coarse.csv", text(rows(15)))
    fine = write(tmp_path, "fine.csv", text(rows(31)))
    before = coarse.read_text()
    assert (
        MODULE.main(
            ["--coarse", str(coarse), "--fine", str(fine), "--output", str(coarse)]
        )
        == 2
    )
    assert coarse.read_text() == before
    link = tmp_path / "link.json"
    link.symlink_to(tmp_path / "target.json")
    assert (
        MODULE.main(
            ["--coarse", str(coarse), "--fine", str(fine), "--output", str(link)]
        )
        == 2
    )
    assert not (tmp_path / "target.json").exists()
    hard = tmp_path / "hard.json"
    os.link(coarse, hard)
    assert (
        MODULE.main(
            ["--coarse", str(coarse), "--fine", str(fine), "--output", str(hard)]
        )
        == 2
    )
    assert coarse.read_text() == before
    out = tmp_path / "out.json"
    assert (
        MODULE.main(
            [
                "--coarse",
                str(coarse),
                "--coarse",
                str(coarse),
                "--fine",
                str(fine),
                "--output",
                str(out),
            ]
        )
        == 2
    )
    assert (
        MODULE.main(["--coar", str(coarse), "--fine", str(fine), "--output", str(out)])
        == 2
    )
    assert (
        MODULE.main(
            [
                "--coarse",
                str(coarse),
                "--fine",
                str(fine),
                "--output",
                str(tmp_path / "missing" / "out.json"),
            ]
        )
        == 2
    )
