"""Full-audit regressions for the read-only qualification status CLI."""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/cfdx_qualification_status.py"
STATUSES = ("PLANNED", "READY", "RUNNING", "DIAGNOSTIC", "PASS", "BLOCKED")


def _registry(cases: list[dict] | None = None) -> dict:
    return {
        "schema_version": "1.0",
        "campaign": "Campagne é",
        "status_policy": {status: f"Meaning {status}" for status in STATUSES},
        "cases": cases
        or [
            {
                "id": "EXT-NACA0012",
                "domain": "External flow",
                "case": "NACA é",
                "status": "DIAGNOSTIC",
            },
            {
                "id": "TUR-CHANNEL",
                "domain": "Turbulence",
                "case": "Channel",
                "status": "BLOCKED",
            },
        ],
    }


def _write(tmp_path: Path, data: dict | None = None) -> Path:
    path = tmp_path / "reg.json"
    path.write_text(json.dumps(data or _registry()), encoding="utf-8")
    return path


def _run(
    args: list[str],
    *,
    timeout: float = 10,
    env: dict[str, str] | None = None,
    cwd: Path | None = None,
) -> subprocess.CompletedProcess[str]:
    merged = dict(os.environ)
    merged.update(env or {})
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        timeout=timeout,
        env=merged,
        cwd=cwd,
        check=False,
    )


def test_nominal_table_and_json_unchanged(tmp_path: Path) -> None:
    source = _write(tmp_path)
    table = _run(["--registry", str(source)])
    assert table.returncode == 0, table.stderr
    assert "2/2 cases" in table.stdout
    assert f"Registry: {source.resolve()}" in table.stdout
    assert "EXT-NACA0012" in table.stdout
    payload = json.loads(_run(["--registry", str(source), "--format", "json"]).stdout)
    assert payload["total_cases"] == 2
    assert payload["campaign"] == "Campagne é"
    assert payload["filtered_cases"][0]["declared_status"] == "DIAGNOSTIC"


def test_symlink_to_regular_registry_still_accepted(tmp_path: Path) -> None:
    source = _write(tmp_path)
    link = tmp_path / "link.json"
    link.symlink_to(source)
    run = _run(["--registry", str(link)])
    assert run.returncode == 0, run.stderr
    assert f"Registry: {source.resolve()}" in run.stdout


@pytest.mark.parametrize(
    "args",
    [
        ["--stat", "PASS"],
        ["--quer", "naca"],
        ["--form", "json"],
        ["--bogus"],
        ["positional"],
    ],
)
def test_abbreviated_and_unknown_options_rejected(
    tmp_path: Path, args: list[str]
) -> None:
    source = _write(tmp_path)
    run = _run(["--registry", str(source), *args])
    assert run.returncode == 2
    assert "Traceback" not in run.stderr


@pytest.mark.parametrize(
    "args",
    [
        ["--status", "PASS", "--status", "BLOCKED"],
        ["--format", "table", "--format", "json"],
        ["--domain", "Turbulence", "--domain", "External flow"],
        ["--query", "naca", "--query", "channel"],
    ],
)
def test_duplicate_options_rejected(tmp_path: Path, args: list[str]) -> None:
    source = _write(tmp_path)
    run = _run(["--registry", str(source), *args])
    assert run.returncode == 2
    assert "duplicate" in run.stderr


def test_duplicate_registry_rejected(tmp_path: Path) -> None:
    source = _write(tmp_path)
    run = _run(["--registry", str(source), "--registry", str(source)])
    assert run.returncode == 2
    assert "duplicate" in run.stderr


@pytest.mark.parametrize(
    "args",
    [
        ["--registry="],
        ["--registry", ""],
        ["--query="],
        ["--query", ""],
        ["--domain="],
        ["--domain", ""],
    ],
)
def test_empty_option_values_rejected(tmp_path: Path, args: list[str]) -> None:
    source = _write(tmp_path)
    prefix = [] if args[0].startswith("--registry") else ["--registry", str(source)]
    run = _run([*prefix, *args])
    assert run.returncode == 2
    assert "empty" in run.stderr


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="FIFO unsupported")
def test_fifo_registry_rejected_without_blocking(tmp_path: Path) -> None:
    fifo = tmp_path / "fifo.json"
    os.mkfifo(fifo)
    run = _run(["--registry", str(fifo)], timeout=5)
    assert run.returncode == 2
    assert "regular file" in run.stderr


def test_device_and_directory_registry_rejected_as_not_regular(
    tmp_path: Path,
) -> None:
    for target in (Path(os.devnull), tmp_path):
        run = _run(["--registry", str(target)])
        assert run.returncode == 2
        assert "regular file" in run.stderr


@pytest.mark.parametrize("fmt", ["table", "json"])
def test_ascii_stdout_does_not_crash(tmp_path: Path, fmt: str) -> None:
    source = _write(tmp_path)
    run = _run(
        ["--registry", str(source), "--format", fmt],
        env={"PYTHONIOENCODING": "ascii"},
    )
    assert run.returncode == 0, run.stderr
    assert "Traceback" not in run.stderr
    if fmt == "json":
        assert json.loads(run.stdout)["campaign"] == "Campagne é"
    else:
        assert "NACA é" in run.stdout


def test_registry_path_controls_escaped_in_table(tmp_path: Path) -> None:
    bad = tmp_path / "bad\nFAKE PASS\x1b[31m"
    bad.mkdir()
    source = bad / "reg.json"
    source.write_text(json.dumps(_registry()), encoding="utf-8")
    run = _run(["--registry", str(source)])
    assert run.returncode == 0, run.stderr
    assert "\x1b" not in run.stdout
    assert "\nFAKE PASS" not in run.stdout
    payload = json.loads(_run(["--registry", str(source), "--format", "json"]).stdout)
    assert payload["source"] == str(source.resolve())


def test_error_messages_do_not_echo_terminal_controls(tmp_path: Path) -> None:
    source = _write(tmp_path)
    for args in (
        ["--registry", str(source), "--bogus\x1b[31m\nFAKE PASS"],
        ["--registry", str(source), "--status", "BAD\nFAKE PASS\x1b[31m"],
    ):
        run = _run(args)
        assert run.returncode == 2
        assert "\x1b" not in run.stderr
        assert "\nFAKE PASS" not in run.stderr


def test_deleted_cwd_without_registry_fails_cleanly(tmp_path: Path) -> None:
    gone = tmp_path / "gone"
    gone.mkdir()
    code = (
        "import os, subprocess, sys;"
        f"os.chdir({str(gone)!r}); os.rmdir({str(gone)!r});"
        "r = subprocess.run([sys.executable, sys.argv[1]],"
        " capture_output=True, text=True, timeout=10);"
        "print(r.returncode); print(r.stderr)"
    )
    run = subprocess.run(
        [sys.executable, "-c", code, str(SCRIPT)],
        capture_output=True,
        text=True,
        timeout=20,
        check=False,
    )
    assert run.returncode == 0, run.stderr
    assert run.stdout.startswith("2\n")
    assert "Traceback" not in run.stdout


def test_broken_pipe_fails_without_traceback(tmp_path: Path) -> None:
    cases = [
        {
            "id": f"CASE-{index:04d}",
            "domain": "D",
            "case": "N" * 100,
            "status": "PASS",
        }
        for index in range(2000)
    ]
    source = _write(tmp_path, _registry(cases))
    proc = subprocess.Popen(
        [sys.executable, str(SCRIPT), "--registry", str(source)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    assert proc.stdout is not None
    assert proc.stderr is not None
    assert "2000/2000 cases" in proc.stdout.readline()
    proc.stdout.close()
    stderr = proc.stderr.read()
    assert proc.wait(timeout=10) in (1, 2)
    assert "Traceback" not in stderr


def test_invalid_argv_type_fails_cleanly() -> None:
    spec = importlib.util.spec_from_file_location("cfdx_qualification_status", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    for argv in ([123], "--status PASS", [None]):
        assert module.main(argv) == 2
