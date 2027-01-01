import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "generate_benchmark_meshes.py"

FAKE_GMSH = """
import json
import os

LOG = os.environ["FAKE_GMSH_LOG"]
MODE = os.environ.get("FAKE_GMSH_MODE", "")
_state = {"points": [], "edges": [], "loops": [], "surfaces": [],
          "transfinite_curves": [], "transfinite_surfaces": [],
          "transfinite_volumes": [], "recombined": [], "physical": [],
          "names": [], "writes": [], "finalized": 0, "generated": []}


def _save():
    with open(LOG, "w") as fh:
        json.dump(_state, fh)


def initialize():
    pass


def finalize():
    _state["finalized"] += 1
    _save()


def write(path):
    _state["writes"].append(path)
    _save()
    if MODE == "fail_second" and len(_state["writes"]) == 2:
        raise RuntimeError("boom")
    with open(path, "w") as fh:
        fh.write("fake mesh\\n")


class _Option:
    def setNumber(self, name, value):
        pass


option = _Option()


class _GeoMesh:
    def setTransfiniteCurve(self, tag, num):
        _state["transfinite_curves"].append([tag, num])

    def setTransfiniteSurface(self, tag):
        _state["transfinite_surfaces"].append(tag)

    def setTransfiniteVolume(self, tag):
        _state["transfinite_volumes"].append(tag)

    def setRecombine(self, dim, tag):
        _state["recombined"].append([dim, tag])


class _Geo:
    mesh = _GeoMesh()

    def addPoint(self, x, y, z):
        _state["points"].append([x, y, z])
        return len(_state["points"])

    def addLine(self, a, b):
        _state["edges"].append([a, b])
        return len(_state["edges"])

    def addCurveLoop(self, curves):
        _state["loops"].append(curves)
        return len(_state["loops"])

    def addPlaneSurface(self, loops):
        _state["surfaces"].append(loops)
        return len(_state["surfaces"])

    def addSurfaceLoop(self, surfaces):
        _state["surface_loop"] = surfaces
        return 1

    def addVolume(self, loops):
        _state["volume"] = loops
        return 1

    def synchronize(self):
        pass


class _Mesh:
    def generate(self, dim):
        _state["generated"].append(dim)

    def getElements(self, dim, tag=-1):
        n = _state["transfinite_curves"][0][1] - 1
        count = n ** 3
        if MODE == "wrong_count":
            count -= 1
        return ([5], [list(range(count))], [[]])


class _Model:
    geo = _Geo()
    mesh = _Mesh()

    def add(self, name):
        _state["model"] = name

    def addPhysicalGroup(self, dim, tags, tag=-1):
        _state["physical"].append([dim, tags, tag])
        return tag

    def setPhysicalName(self, dim, tag, name):
        _state["names"].append([dim, tag, name])


model = _Model()
"""


def run(*args, fake=None, mode="", timeout=30):
    env = dict(os.environ)
    if fake is not None:
        env["PYTHONPATH"] = str(fake)
        env["FAKE_GMSH_LOG"] = str(fake / "log.json")
        env["FAKE_GMSH_MODE"] = mode
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
        env=env,
    )


@pytest.fixture()
def fake_gmsh(tmp_path):
    fake = tmp_path / "fake"
    fake.mkdir()
    (fake / "gmsh.py").write_text(FAKE_GMSH)
    return fake


def test_help_works_without_gmsh():
    result = run("--help")
    assert result.returncode == 0
    assert "--sizes" in result.stdout
    assert "Traceback" not in result.stderr


def test_generates_structured_cube(tmp_path, fake_gmsh):
    out = tmp_path / "meshes"
    result = run("--output-dir", str(out), "--sizes", "3", fake=fake_gmsh)
    assert result.returncode == 0, result.stderr
    dest = out / "bench_cube_3x3x3.msh"
    assert dest.read_text() == "fake mesh\n"
    assert f"[OK] {dest} : 27 cellules 3D" in result.stdout
    log = json.loads((fake_gmsh / "log.json").read_text())
    # Corners in ring order per z layer (no diagonal edges).
    assert log["points"] == [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ]
    assert log["edges"] == [
        [1, 2],
        [2, 3],
        [3, 4],
        [4, 1],
        [5, 6],
        [6, 7],
        [7, 8],
        [8, 5],
        [1, 5],
        [2, 6],
        [3, 7],
        [4, 8],
    ]
    assert len(log["surfaces"]) == 6
    assert log["surface_loop"] == [1, 2, 3, 4, 5, 6]
    assert log["volume"] == [1]
    # The requested size must actually drive the mesh: n+1 nodes per edge.
    assert sorted(log["transfinite_curves"]) == [[i, 4] for i in range(1, 13)]
    assert sorted(log["transfinite_surfaces"]) == [1, 2, 3, 4, 5, 6]
    assert log["transfinite_volumes"] == [1]
    assert sorted(log["recombined"]) == [[2, i] for i in range(1, 7)]
    assert log["generated"] == [3]
    # Physical names attach to physical groups, not bare surface tags.
    assert [name for _, _, name in log["names"]] == [
        "face_0",
        "face_1",
        "face_2",
        "face_3",
        "face_4",
        "face_5",
        "fluid",
    ]
    assert len(log["physical"]) == 7
    assert log["finalized"] == 1


@pytest.mark.parametrize(
    "args",
    [
        ["--out", "x"],
        ["--output-dir", "x", "--output-dir", "y"],
        ["--output-dir", "x", "--sizes", "3", "--sizes", "4"],
        ["--output-dir="],
        ["--output-dir", "x", "--sizes", "+3"],
        ["--output-dir", "x", "--sizes", "03"],
        ["--output-dir", "x", "--sizes", "0"],
        ["--output-dir", "x", "--sizes", "-3"],
        ["--output-dir", "x", "--sizes", "101"],
        ["--output-dir", "x", "--sizes", "999999999999999999999"],
        ["--output-dir", "x", "--sizes", "3", "3"],
        ["--output-dir", "x", "extra"],
    ],
)
def test_cli_rejected_cleanly(tmp_path, fake_gmsh, args):
    result = run(*[a.replace("x", str(tmp_path / "x")) for a in args], fake=fake_gmsh)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert not (tmp_path / "x").exists()


def test_missing_gmsh_is_clean_error(tmp_path):
    blocked = tmp_path / "blocked"
    blocked.mkdir()
    (blocked / "gmsh.py").write_text("raise ModuleNotFoundError('gmsh')\n")
    result = run("--output-dir", str(tmp_path / "x"), "--sizes", "3", fake=blocked)
    assert result.returncode == 2
    assert "gmsh" in result.stderr
    assert "Traceback" not in result.stderr


def test_output_dir_file_or_symlink_rejected(tmp_path, fake_gmsh):
    target = tmp_path / "target"
    target.mkdir()
    link = tmp_path / "link"
    link.symlink_to(target, target_is_directory=True)
    plain = tmp_path / "plain"
    plain.write_text("x")
    for out in (link, plain):
        result = run("--output-dir", str(out), "--sizes", "3", fake=fake_gmsh)
        assert result.returncode == 2
        assert "Traceback" not in result.stderr
    assert list(target.iterdir()) == []


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO")
def test_destination_symlink_or_fifo_rejected(tmp_path, fake_gmsh):
    victim = tmp_path / "victim.msh"
    victim.write_bytes(b"keep")
    out = tmp_path / "out"
    out.mkdir()
    (out / "bench_cube_3x3x3.msh").symlink_to(victim)
    result = run("--output-dir", str(out), "--sizes", "3", fake=fake_gmsh, timeout=10)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert victim.read_bytes() == b"keep"
    assert [p.name for p in out.iterdir()] == ["bench_cube_3x3x3.msh"]

    out2 = tmp_path / "out2"
    out2.mkdir()
    os.mkfifo(out2 / "bench_cube_3x3x3.msh")
    result = run("--output-dir", str(out2), "--sizes", "3", fake=fake_gmsh, timeout=10)
    assert result.returncode == 2
    assert "Traceback" not in result.stderr
    assert [p.name for p in out2.iterdir()] == ["bench_cube_3x3x3.msh"]


def test_failure_leaves_no_partial_family(tmp_path, fake_gmsh):
    out = tmp_path / "meshes"
    result = run(
        "--output-dir",
        str(out),
        "--sizes",
        "3",
        "4",
        fake=fake_gmsh,
        mode="fail_second",
    )
    assert result.returncode == 1
    assert "Traceback" not in result.stderr
    assert list(out.iterdir()) == []


def test_wrong_element_count_rejected(tmp_path, fake_gmsh):
    out = tmp_path / "meshes"
    result = run(
        "--output-dir",
        str(out),
        "--sizes",
        "3",
        fake=fake_gmsh,
        mode="wrong_count",
    )
    assert result.returncode == 1
    assert "Traceback" not in result.stderr
    assert list(out.iterdir()) == []


def test_regeneration_overwrites_regular_files(tmp_path, fake_gmsh):
    out = tmp_path / "meshes"
    assert run("--output-dir", str(out), "--sizes", "3", fake=fake_gmsh).returncode == 0
    result = run("--output-dir", str(out), "--sizes", "3", fake=fake_gmsh)
    assert result.returncode == 0, result.stderr
    assert [p.name for p in out.iterdir()] == ["bench_cube_3x3x3.msh"]
