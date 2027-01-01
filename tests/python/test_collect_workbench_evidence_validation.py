"""The evidence-index wrapper must fail closed on hostile output paths.

The manifest logic itself is covered by test_qualification_evidence.py;
this file covers only the CLI wrapper: it must never overwrite the
registry or a proof/artifact, never write through a symlink or FIFO,
and must report bad inputs as a clean exit code 2, not a traceback.
"""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts/ci/collect_workbench_evidence.py"
SHA = "a" * 40
STATUSES = ("PLANNED", "READY", "RUNNING", "DIAGNOSTIC", "PASS", "BLOCKED")


def _load():
    spec = importlib.util.spec_from_file_location("collect_workbench_evidence", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


collector = _load()


@pytest.fixture()
def workspace(tmp_path):
    registry = tmp_path / "reg.json"
    registry.write_text(
        json.dumps(
            {
                "schema_version": "1.0",
                "campaign": "T",
                "status_policy": {status: status for status in STATUSES},
                "cases": [
                    {
                        "id": "CASE-1",
                        "domain": "d",
                        "case": "n",
                        "status": "PASS",
                    }
                ],
            }
        )
    )
    root = tmp_path / "proofs"
    root.mkdir()
    return registry, root


def _argv(registry, root, output, commit=SHA):
    return [
        "--registry",
        str(registry),
        "--evidence-root",
        str(root),
        "--commit",
        commit,
        "--output",
        str(output),
    ]


def test_nominal_writes_manifest_and_creates_parent(workspace, tmp_path):
    registry, root = workspace
    output = tmp_path / "out" / "evidence.json"
    assert collector.main(_argv(registry, root, output)) == 0
    manifest = json.loads(output.read_text())
    assert manifest["format"] == "CFDX-CI-QUALIFICATION-EVIDENCE"
    assert manifest["commit_sha"] == SHA
    assert manifest["physically_evidenced"] == 0
    assert output.read_text().endswith("\n")


def test_rerun_over_regular_output_replaces_it(workspace, tmp_path):
    registry, root = workspace
    output = tmp_path / "evidence.json"
    output.write_text("stale contents that must not survive\n")
    assert collector.main(_argv(registry, root, output)) == 0
    assert "stale" not in output.read_text()


def test_output_over_registry_refused(workspace):
    registry, root = workspace
    before = registry.read_bytes()
    assert collector.main(_argv(registry, root, registry)) == 2
    assert registry.read_bytes() == before


def test_output_hardlink_to_registry_refused(workspace, tmp_path):
    registry, root = workspace
    alias = tmp_path / "alias.json"
    os.link(registry, alias)
    before = registry.read_bytes()
    assert collector.main(_argv(registry, root, alias)) == 2
    assert registry.read_bytes() == before


def test_output_inside_evidence_root_refused(workspace):
    registry, root = workspace
    proof = root / "CASE-1.json"
    proof.write_text("{}")
    assert collector.main(_argv(registry, root, proof)) == 2
    assert proof.read_text() == "{}"
    fresh = root / "index.json"
    assert collector.main(_argv(registry, root, fresh)) == 2
    assert not fresh.exists()


def test_output_symlink_refused(workspace, tmp_path):
    registry, root = workspace
    victim = tmp_path / "victim.txt"
    victim.write_text("keep me")
    link = tmp_path / "evidence.json"
    link.symlink_to(victim)
    assert collector.main(_argv(registry, root, link)) == 2
    assert victim.read_text() == "keep me"
    assert link.is_symlink()


def test_output_directory_refused(workspace, tmp_path):
    registry, root = workspace
    assert collector.main(_argv(registry, root, tmp_path)) == 2


def test_output_parent_symlink_refused(workspace, tmp_path):
    registry, root = workspace
    real = tmp_path / "real"
    real.mkdir()
    link = tmp_path / "linkdir"
    link.symlink_to(real, target_is_directory=True)
    assert collector.main(_argv(registry, root, link / "evidence.json")) == 2
    assert not (real / "evidence.json").exists()


def test_output_parent_is_file_refused(workspace, tmp_path):
    registry, root = workspace
    blocker = tmp_path / "blocker"
    blocker.write_text("x")
    assert collector.main(_argv(registry, root, blocker / "evidence.json")) == 2


def test_bad_commit_clean_error_no_output(workspace, tmp_path, capsys):
    registry, root = workspace
    output = tmp_path / "evidence.json"
    assert collector.main(_argv(registry, root, output, commit="XYZ")) == 2
    assert not output.exists()
    assert "Traceback" not in capsys.readouterr().err


def test_missing_registry_clean_error(workspace, tmp_path, capsys):
    _registry, root = workspace
    output = tmp_path / "evidence.json"
    argv = _argv(tmp_path / "absent.json", root, output)
    assert collector.main(argv) == 2
    assert not output.exists()
    assert "Traceback" not in capsys.readouterr().err


def test_cli_abbreviation_and_duplicate_refused(workspace, tmp_path):
    registry, root = workspace
    output = tmp_path / "evidence.json"
    abbreviated = [
        "--reg",
        str(registry),
        "--evidence-root",
        str(root),
        "--commit",
        SHA,
        "--output",
        str(output),
    ]
    with pytest.raises(SystemExit) as excinfo:
        collector.main(abbreviated)
    assert excinfo.value.code == 2
    duplicated = _argv(registry, root, output) + ["--commit", "b" * 40]
    with pytest.raises(SystemExit) as excinfo:
        collector.main(duplicated)
    assert excinfo.value.code == 2
    assert not output.exists()


def test_empty_paths_refused(workspace, tmp_path):
    registry, root = workspace
    output = tmp_path / "evidence.json"
    with pytest.raises(SystemExit) as excinfo:
        collector.main(_argv(registry, root, ""))
    assert excinfo.value.code == 2
    with pytest.raises(SystemExit) as excinfo:
        collector.main(_argv("", root, output))
    assert excinfo.value.code == 2
    assert not output.exists()


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no FIFO support")
def test_output_fifo_refused_without_blocking(workspace, tmp_path):
    registry, root = workspace
    fifo = tmp_path / "evidence.json"
    os.mkfifo(fifo)
    completed = subprocess.run(
        [sys.executable, str(SCRIPT), *_argv(registry, root, fifo)],
        capture_output=True,
        text=True,
        timeout=15,
        check=False,
    )
    assert completed.returncode == 2
    assert "Traceback" not in completed.stderr
