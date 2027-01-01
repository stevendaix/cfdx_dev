import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "generate_naca_radial_family.py"


def run(*args, timeout=30):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


def test_help_works():
    result = run("--help")
    assert result.returncode == 0
    assert "--output-dir" in result.stdout
    assert "Traceback" not in result.stderr


def test_generates_family(tmp_path):
    out = tmp_path / "meshes"
    result = run("--output-dir", str(out), "--surface-points", "16")
    assert result.returncode == 0, result.stderr
    names = sorted(p.name for p in out.iterdir())
    assert names == [
        "naca0012_n16_r24.h5",
        "naca0012_n16_r36.h5",
        "naca0012_n16_r48.h5",
        "naca0012_n16_r72.h5",
    ]
    for name in names:
        assert (out / name).read_bytes()[:8] == b"\x89HDF\r\n\x1a\n"
        assert f"WROTE {out / name} cells=" in result.stdout


@pytest.mark.parametrize(
    "args",
    [
        ["--out", "x"],
        ["--output-dir", "x", "--output-dir", "y"],
        ["--output-dir", "x", "--surface-points", "16", "--surface-points", "32"],
        ["--output-dir="],
        ["--output-dir", "x", "--surface-points", "+64"],
        ["--output-dir", "x", "--surface-points", "064"],
        ["--output-dir", "x", "--surface-points", "15"],
        ["--output-dir", "x", "--surface-points", "4097"],
        ["--output-dir", "x", "--surface-points", "999999999999999999999"],
        ["--output-dir", "x", "extra"],
    ],
)
def test_cli_rejected_cleanly(tmp_path, args):
    result = run(*[a.replace("x", str(tmp_path / "x")) for a in args])
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert not (tmp_path / "x").exists()


def test_output_dir_file_or_symlink_rejected(tmp_path):
    target = tmp_path / "target"
    target.mkdir()
    link = tmp_path / "link"
    link.symlink_to(target, target_is_directory=True)
    plain = tmp_path / "plain"
    plain.write_text("x")
    for out in (link, plain):
        result = run("--output-dir", str(out), "--surface-points", "16")
        assert result.returncode == 2
        assert "Traceback" not in result.stderr
    assert list(target.iterdir()) == []


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO")
def test_destination_symlink_or_fifo_rejected(tmp_path):
    victim = tmp_path / "victim.h5"
    victim.write_bytes(b"keep")
    out = tmp_path / "out"
    out.mkdir()
    (out / "naca0012_n16_r24.h5").symlink_to(victim)
    result = run("--output-dir", str(out), "--surface-points", "16", timeout=10)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert victim.read_bytes() == b"keep"
    assert [p.name for p in out.iterdir()] == ["naca0012_n16_r24.h5"]

    out2 = tmp_path / "out2"
    out2.mkdir()
    os.mkfifo(out2 / "naca0012_n16_r36.h5")
    result = run("--output-dir", str(out2), "--surface-points", "16", timeout=10)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert [p.name for p in out2.iterdir()] == ["naca0012_n16_r36.h5"]


def test_regeneration_overwrites_regular_files(tmp_path):
    out = tmp_path / "meshes"
    assert run("--output-dir", str(out), "--surface-points", "16").returncode == 0
    result = run("--output-dir", str(out), "--surface-points", "16")
    assert result.returncode == 0, result.stderr
    assert len(list(out.iterdir())) == 4
