"""Malformed qualification proofs stay UNVERIFIED, never crash or PASS."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import pytest
from cfdx.qualification_evidence import qualification_evidence_manifest

SHA = "a" * 40
STATUSES = ("PLANNED", "READY", "RUNNING", "DIAGNOSTIC", "PASS", "BLOCKED")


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
    (root / "a.txt").write_bytes(b"hello")
    return registry, root


def _proof(root, **overrides):
    doc = {
        "case_id": "CASE-1",
        "commit_sha": SHA,
        "status": "PASS",
        "qualifier": "physical",
        "artifacts": ["a.txt"],
        "artifact_sha256": {"a.txt": hashlib.sha256(b"hello").hexdigest()},
        "checks": [{"name": "oracle", "error": 0.1, "limit": 1.0, "passed": True}],
    }
    doc.update(overrides)
    (root / "CASE-1.json").write_text(json.dumps(doc))
    return doc


def _status(registry, root):
    manifest = qualification_evidence_manifest(registry, root, SHA)
    return manifest["cases"][0]["proof_status"]


def test_valid_proof_still_evidenced(workspace):
    registry, root = workspace
    _proof(root)
    assert _status(registry, root) == "PASS_EVIDENCED"


@pytest.mark.parametrize(
    "checks",
    [
        [{"name": "x", "error": 10**400, "limit": 1, "passed": True}],
        [{"name": "x", "error": 0, "limit": 10**400, "passed": True}],
        [{"name": "", "error": 0, "limit": 0, "passed": True}],
        [{"name": "  ", "error": 0, "limit": 0, "passed": True}],
        [
            {"name": "x", "error": 0, "limit": 1, "passed": True},
            {"name": "x", "error": 0, "limit": 1, "passed": True},
        ],
    ],
)
def test_malformed_checks_stay_unverified(workspace, checks):
    registry, root = workspace
    _proof(root, checks=checks)
    assert _status(registry, root) == "UNVERIFIED"


def test_duplicate_artifacts_stay_unverified(workspace):
    registry, root = workspace
    _proof(root, artifacts=["a.txt", "a.txt"])
    assert _status(registry, root) == "UNVERIFIED"


def test_duplicate_json_key_and_nonfinite_constant_stay_unverified(workspace):
    registry, root = workspace
    doc = _proof(root)
    raw = json.dumps(doc).replace(
        '"status": "PASS"', '"status": "FAIL", "status": "PASS"'
    )
    (root / "CASE-1.json").write_text(raw)
    assert _status(registry, root) == "UNVERIFIED"
    (root / "CASE-1.json").write_text(json.dumps(doc)[:-1] + ', "extra": NaN}')
    assert _status(registry, root) == "UNVERIFIED"


@pytest.mark.parametrize("bad_sha", [123, None, b"a" * 40, True, "A" * 40])
def test_commit_sha_must_be_exact_string(workspace, bad_sha):
    registry, root = workspace
    with pytest.raises(ValueError, match="40-character"):
        qualification_evidence_manifest(registry, root, bad_sha)


@pytest.mark.parametrize("bad_root", [123, None, b"proofs"])
def test_evidence_root_must_be_string_path(workspace, bad_root):
    registry, _root = workspace
    with pytest.raises(TypeError, match="evidence_root"):
        qualification_evidence_manifest(registry, bad_root, SHA)


def test_deeply_nested_proof_json_stays_unverified(workspace):
    registry, root = workspace
    (root / "CASE-1.json").write_text("[" * 100_000 + "]" * 100_000)
    assert _status(registry, root) == "UNVERIFIED"


def test_commit_sha_str_subclass_is_rejected(workspace):
    registry, root = workspace
    _proof(root)

    class HostileSha(str):
        def __eq__(self, other):
            raise RuntimeError("hostile eq")

        __hash__ = str.__hash__

    with pytest.raises(ValueError, match="40-character"):
        qualification_evidence_manifest(registry, root, HostileSha(SHA))


def test_evidence_root_pathlike_is_snapshotted_once(workspace):
    registry, root = workspace
    _proof(root)
    calls = []

    class FlipFlop(os.PathLike):
        def __fspath__(self):
            calls.append(1)
            return str(root) if len(calls) == 1 else b"proofs"

    manifest = qualification_evidence_manifest(registry, FlipFlop(), SHA)
    assert manifest["cases"][0]["proof_status"] == "PASS_EVIDENCED"
    assert len(calls) == 1


def test_evidence_root_hostile_pathlike_is_type_error(workspace):
    registry, _root = workspace

    class Hostile(os.PathLike):
        def __fspath__(self):
            raise RuntimeError("hostile fspath")

    with pytest.raises(TypeError, match="evidence_root"):
        qualification_evidence_manifest(registry, Hostile(), SHA)


def test_unresolvable_evidence_root_stays_unverified(workspace, tmp_path):
    registry, root = workspace
    _proof(root)
    loop = tmp_path / "loop"
    loop.symlink_to(loop)
    manifest = qualification_evidence_manifest(registry, loop, SHA)
    assert manifest["cases"][0]["proof_status"] == "UNVERIFIED"
    manifest = qualification_evidence_manifest(registry, "bad\x00root", SHA)
    assert manifest["cases"][0]["proof_status"] == "UNVERIFIED"


def test_proof_vanishing_before_open_stays_unverified(workspace, monkeypatch):
    registry, root = workspace
    _proof(root)
    real_open = os.open

    def flaky_open(path, *args, **kwargs):
        if Path(path).name == "CASE-1.json":
            raise OSError("vanished")
        return real_open(path, *args, **kwargs)

    monkeypatch.setattr(os, "open", flaky_open)
    assert _status(registry, root) == "UNVERIFIED"
