"""Malformed qualification proofs stay UNVERIFIED, never crash or PASS."""

from __future__ import annotations

import hashlib
import json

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
