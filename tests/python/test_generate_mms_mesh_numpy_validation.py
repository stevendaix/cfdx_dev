import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "generate_mms_mesh_numpy.py"


def run(*args, blocked_numpy=None, timeout=30):
    env = dict(os.environ)
    if blocked_numpy is not None:
        env["PYTHONPATH"] = str(blocked_numpy)
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
        env=env,
    )


def parse_mesh(path):
    lines = path.read_text().splitlines()
    assert lines[:3] == ["$MeshFormat", "2.2 0 8", "$EndMeshFormat"]
    names_at = lines.index("$PhysicalNames")
    assert lines[names_at + 1] == "5"
    names = lines[names_at + 2 : names_at + 7]
    nodes_at = lines.index("$Nodes")
    n_nodes = int(lines[nodes_at + 1])
    nodes = {}
    for line in lines[nodes_at + 2 : nodes_at + 2 + n_nodes]:
        parts = line.split()
        nodes[int(parts[0])] = tuple(float(v) for v in parts[1:4])
    elements_at = lines.index("$Elements")
    n_elements = int(lines[elements_at + 1])
    elements = []
    for line in lines[elements_at + 2 : elements_at + 2 + n_elements]:
        parts = [int(v) for v in line.split()]
        elements.append(parts)
    assert lines[-1] == "$EndElements"
    return names, nodes, elements


def test_generates_structured_square(tmp_path):
    dest = tmp_path / "nested" / "mms_square_2x2.msh"
    result = run("--n", "2", "--output", str(dest))
    assert result.returncode == 0, result.stderr
    assert f"[OK] {dest} : 8 triangles, 8 lignes frontières, 9 points" in result.stdout
    names, nodes, elements = parse_mesh(dest)
    assert names == [
        '1 1 "left"',
        '1 2 "right"',
        '1 3 "bottom"',
        '1 4 "top"',
        '2 10 "fluid"',
    ]
    assert nodes == {
        j * 3 + i + 1: (i / 2, j / 2, 0.0) for j in range(3) for i in range(3)
    }
    assert [e[0] for e in elements] == list(range(1, 17))
    lines = [e for e in elements if e[1] == 1]
    triangles = [e for e in elements if e[1] == 2]
    assert len(lines) == 8
    assert sorted(e[3] for e in lines) == [1, 1, 2, 2, 3, 3, 4, 4]
    assert len(triangles) == 8
    assert all(e[2] == 1 and e[3] == 10 for e in triangles)
    area = 0.0
    for tri in triangles:
        (x1, y1, _), (x2, y2, _), (x3, y3, _) = (nodes[v] for v in tri[4:7])
        signed = ((x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)) / 2
        assert signed > 0
        area += signed
    assert area == pytest.approx(1.0)


def test_default_size_is_16(tmp_path):
    dest = tmp_path / "mesh.msh"
    result = run("--output", str(dest))
    assert result.returncode == 0, result.stderr
    assert "512 triangles, 64 lignes frontières, 289 points" in result.stdout


@pytest.mark.parametrize(
    "args",
    [
        ["--out", "{dest}"],
        ["--n", "2", "--n", "3", "--output", "{dest}"],
        ["--output", "{dest}", "--output", "{other}"],
        ["--n", "+3", "--output", "{dest}"],
        ["--n", "03", "--output", "{dest}"],
        ["--n", "0", "--output", "{dest}"],
        ["--n", "-3", "--output", "{dest}"],
        ["--n", "2049", "--output", "{dest}"],
        ["--n", "9" * 5000, "--output", "{dest}"],
        ["--output="],
        ["--output", "{dest}", "extra"],
        ["--n", "3"],
    ],
)
def test_cli_rejected_cleanly(tmp_path, args):
    dest = tmp_path / "mesh.msh"
    other = tmp_path / "other.msh"
    argv = [a.format(dest=dest, other=other) for a in args]
    result = run(*argv)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert not dest.exists()
    assert not other.exists()


def test_help_works_without_numpy(tmp_path):
    blocked = tmp_path / "blocked"
    blocked.mkdir()
    (blocked / "numpy.py").write_text("raise ModuleNotFoundError('numpy')\n")
    result = run("--help", blocked_numpy=blocked)
    assert result.returncode == 0
    assert "--output" in result.stdout
    assert "Traceback" not in result.stderr


def test_missing_numpy_is_clean_error(tmp_path):
    blocked = tmp_path / "blocked"
    blocked.mkdir()
    (blocked / "numpy.py").write_text("raise ModuleNotFoundError('numpy')\n")
    dest = tmp_path / "mesh.msh"
    result = run("--n", "2", "--output", str(dest), blocked_numpy=blocked)
    assert result.returncode == 2
    assert "numpy" in result.stderr
    assert "Traceback" not in result.stderr
    assert not dest.exists()


def test_invalid_size_preserves_existing_file(tmp_path):
    dest = tmp_path / "mesh.msh"
    dest.write_bytes(b"keep")
    result = run("--n", "0", "--output", str(dest))
    assert result.returncode == 2
    assert dest.read_bytes() == b"keep"


def test_output_symlink_parent_or_directory_rejected(tmp_path):
    victim = tmp_path / "victim.msh"
    victim.write_bytes(b"keep")
    link = tmp_path / "link.msh"
    link.symlink_to(victim)
    result = run("--n", "2", "--output", str(link))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert victim.read_bytes() == b"keep"

    target = tmp_path / "target"
    target.mkdir()
    parent_link = tmp_path / "parent_link"
    parent_link.symlink_to(target, target_is_directory=True)
    result = run("--n", "2", "--output", str(parent_link / "mesh.msh"))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert list(target.iterdir()) == []

    result = run("--n", "2", "--output", str(target))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr

    plain = tmp_path / "plain"
    plain.write_text("x")
    result = run("--n", "2", "--output", str(plain / "mesh.msh"))
    assert result.returncode == 2
    assert "Traceback" not in result.stderr


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO")
def test_destination_fifo_rejected(tmp_path):
    dest = tmp_path / "mesh.msh"
    os.mkfifo(dest)
    result = run("--n", "2", "--output", str(dest), timeout=10)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr


def test_regeneration_overwrites_regular_file(tmp_path):
    dest = tmp_path / "mesh.msh"
    assert run("--n", "2", "--output", str(dest)).returncode == 0
    result = run("--n", "3", "--output", str(dest))
    assert result.returncode == 0, result.stderr
    assert "18 triangles" in result.stdout
    assert [p.name for p in tmp_path.iterdir()] == ["mesh.msh"]
