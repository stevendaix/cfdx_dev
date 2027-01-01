import math
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "generate_vmfl036_axisymmetric_mesh.py"


def run(*args, timeout=30):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


def parse_mesh(path):
    lines = path.read_text().splitlines()
    assert lines[0] == "CFDX_AXISYMMETRIC_POLAR_V2"
    nr, nt, diameter, outer = lines[1].split()
    nr, nt = int(nr), int(nt)
    nodes = [tuple(float(v) for v in line.split()) for line in lines[2:]]
    assert len(nodes) == (nr + 1) * (nt + 1)
    return nr, nt, float(diameter), float(outer), nodes


def test_generates_polar_mesh(tmp_path):
    dest = tmp_path / "nested" / "mesh.axmesh"
    result = run("--nr", "8", "--nt", "16", "--output", str(dest))
    assert result.returncode == 0, result.stderr
    assert "VMFL036_AXISYMESH: PASS nr=8 nt=16 cells=128 nodes=153" in result.stdout
    nr, nt, diameter, outer, nodes = parse_mesh(dest)
    assert (nr, nt, diameter, outer) == (8, 16, 1.0, 50.0)
    radii = [math.hypot(x, r) for x, r in nodes]
    assert all(r >= 0.0 for _, r in nodes)
    assert radii[0] == pytest.approx(0.5)
    assert radii[-1] == pytest.approx(50.0)
    # Inner ring lies on the sphere meridian, outer ring on the farfield.
    assert all(v == pytest.approx(0.5) for v in radii[: nt + 1])
    assert all(v == pytest.approx(50.0) for v in radii[-nt - 1 :])


def test_defaults_are_80_by_120(tmp_path):
    dest = tmp_path / "mesh.axmesh"
    result = run("--output", str(dest))
    assert result.returncode == 0, result.stderr
    assert "nr=80 nt=120 cells=9600 nodes=9801" in result.stdout


def test_regeneration_replaces_existing_mesh(tmp_path):
    dest = tmp_path / "mesh.axmesh"
    dest.write_text("stale\n")
    result = run("--nr", "8", "--nt", "16", "--output", str(dest))
    assert result.returncode == 0, result.stderr
    assert dest.read_text().startswith("CFDX_AXISYMMETRIC_POLAR_V2\n")


@pytest.mark.parametrize(
    "args",
    [
        ["--out", "{dest}"],
        ["--nr", "8", "--nr", "9", "--output", "{dest}"],
        ["--output", "{dest}", "--output", "{other}"],
        ["--nr", "+8", "--output", "{dest}"],
        ["--nr", "08", "--output", "{dest}"],
        ["--nr", "7", "--output", "{dest}"],
        ["--nt", "15", "--output", "{dest}"],
        ["--nr", "-8", "--output", "{dest}"],
        ["--nr", "2049", "--output", "{dest}"],
        ["--nt", "2049", "--output", "{dest}"],
        ["--nr", "9" * 5000, "--output", "{dest}"],
        ["--output="],
        ["--output", "{dest}", "extra"],
        ["--nr", "8"],
    ],
)
def test_cli_rejected_cleanly(tmp_path, args):
    dest = tmp_path / "mesh.axmesh"
    other = tmp_path / "other.axmesh"
    argv = [a.format(dest=dest, other=other) for a in args]
    result = run(*argv)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert not dest.exists()
    assert not other.exists()


def test_symlink_destination_refused(tmp_path):
    victim = tmp_path / "victim.txt"
    victim.write_text("keep\n")
    dest = tmp_path / "mesh.axmesh"
    dest.symlink_to(victim)
    result = run("--nr", "8", "--nt", "16", "--output", str(dest))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert victim.read_text() == "keep\n"


def test_symlink_parent_refused(tmp_path):
    real = tmp_path / "real"
    real.mkdir()
    link = tmp_path / "link"
    link.symlink_to(real, target_is_directory=True)
    result = run("--nr", "8", "--nt", "16", "--output", str(link / "mesh.axmesh"))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert not (real / "mesh.axmesh").exists()


def test_directory_destination_refused(tmp_path):
    dest = tmp_path / "mesh.axmesh"
    dest.mkdir()
    result = run("--nr", "8", "--nt", "16", "--output", str(dest))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr


def test_parent_file_refused(tmp_path):
    parent = tmp_path / "file"
    parent.write_text("x\n")
    result = run("--nr", "8", "--nt", "16", "--output", str(parent / "mesh.axmesh"))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO support")
def test_fifo_destination_refused_without_blocking(tmp_path):
    dest = tmp_path / "mesh.axmesh"
    os.mkfifo(dest)
    result = run("--nr", "8", "--nt", "16", "--output", str(dest), timeout=10)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr


def test_write_mesh_validates_types(tmp_path):
    sys.path.append(str(ROOT / "scripts"))
    try:
        import generate_vmfl036_axisymmetric_mesh as module
    finally:
        sys.path.pop()
    dest = tmp_path / "mesh.axmesh"
    with pytest.raises((TypeError, ValueError)):
        module.write_mesh(8.0, 16, dest)
    with pytest.raises((TypeError, ValueError)):
        module.write_mesh(True, 16, dest)
    with pytest.raises((TypeError, ValueError)):
        module.write_mesh(8, 16, "")
    assert not dest.exists()
