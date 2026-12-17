"""Check the launcher's defaults without building a CFD mesh or solver."""

import os
import subprocess
from pathlib import Path


def test_bfs_fast_default_and_normal_override(tmp_path):
    root = Path(__file__).resolve().parents[2]
    launcher = root / "scripts/run_bfs_full_startup.sh"
    # Stand in for both invocations of Python (mesh export and inlet k).
    python = tmp_path / "python3"
    python.write_text("#!/bin/sh\necho 0.000001\n")
    python.chmod(0o755)
    solver = tmp_path / "solver"
    solver.write_text(
        '#!/bin/sh\necho "SST converged=0"\n'
        'echo "$BFS_HIGH_LOW:$BFS_SHORT_PRESSURE:$BFS_LIGHT:$BFS_BICG:$BFS_DIRECT:$BFS_CERT_POST"\n'
        'echo "$@"\nexit 4\n'
    )
    solver.chmod(0o755)
    env = dict(
        os.environ,
        PATH=f"{tmp_path}:{os.environ['PATH']}",
        BFS_BICG="1",
        BFS_DIRECT="1",
        BFS_OUT=str(tmp_path),
        BFS_STEPS="3",
        BFS_TIMEOUT="10",
    )

    for key in (
        "BFS_ALPHA_U",
        "BFS_ALPHA_P",
        "BFS_CASE",
        "BFS_LEVEL",
        "BFS_REFINE",
        "BFS_LIMITER",
        "BFS_PICARD",
        "BFS_SST_INNER",
    ):
        env.pop(key, None)

    def launch(*args):
        process = subprocess.run(
            ["bash", launcher, solver, *args], check=False, env=env
        )
        assert process.returncode == 4
        return (tmp_path / "startup.log").read_text().splitlines()[1:]

    assert (
        launch()
        == launch("fast")
        == ["1:1:1:1::1", "4 tvd 1 0.2 0.000001 0.009 3 0.15 0.5 2 1"]
    )
    assert launch("normal")[0] == ":::::1"
    assert launch("direct")[0] == "1:1:1::1:1"
    env.update(BFS_ALPHA_U="0.5", BFS_ALPHA_P="0.3")
    assert launch("direct")[1] == "4 tvd 1 0.5 0.000001 0.009 3 0.3 0.5 2 1"

    env.update(
        BFS_CASE="cmp32", BFS_PICARD="0.95", BFS_SST_INNER="1", BFS_FULL_MESH="unwanted"
    )
    solver.write_text(
        solver.read_text().replace(
            'echo "$@"',
            'echo "$BFS_CMP32:$BFS_GRADED:$BFS_PITOT:$BFS_FULL_MESH"\necho "$@"',
        )
    )
    assert launch("direct")[1:] == [
        "1:1::",
        "18 tvd 2 0.5 0.000001 0.009 3 0.3 0.95 1 1",
    ]
    env.update(BFS_CASE="cmp32-pitot")
    assert launch("direct")[1] == "1:1:1:"
    for limiter in ("vanleer", "vanalbada"):
        env.update(BFS_LIMITER=limiter)
        assert launch("direct")[2].split()[1] == limiter
    env.pop("BFS_LIMITER")
    env.update(BFS_CASE="full", BFS_PITOT="1", BFS_CMP32="1", BFS_GRADED="1")
    assert launch()[1] == f":::{tmp_path}/full.dat"

    solver.write_text("#!/bin/sh\necho 'UMFPACK unavailable' >&2\nexit 1\n")
    failure = subprocess.run(
        ["bash", launcher, solver, "direct"],
        check=False,
        env=env,
        capture_output=True,
        text=True,
    )
    assert failure.returncode == 1
    assert "UMFPACK unavailable" in failure.stderr
