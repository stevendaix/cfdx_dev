"""Bounded, single-snapshot qualification proofs; shared artifacts hashed once."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import pytest
from cfdx.qualification_evidence import qualification_evidence_manifest

from cfdx import qualification_evidence

SHA = "a" * 40
STATUSES = ("PLANNED", "READY", "RUNNING", "DIAGNOSTIC", "PASS", "BLOCKED")


def _workspace(tmp_path, cases=("CASE-1",)):
    registry = tmp_path / "reg.json"
    registry.write_text(
        json.dumps(
            {
                "schema_version": "1.0",
                "campaign": "T",
                "status_policy": {status: status for status in STATUSES},
                "cases": [
                    {"id": case, "domain": "d", "case": "n", "status": "PASS"}
                    for case in cases
                ],
            }
        )
    )
    root = tmp_path / "proofs"
    root.mkdir()
    (root / "a.txt").write_bytes(b"hello")
    return registry, root


def _proof(root, case="CASE-1", **overrides):
    doc = {
        "case_id": case,
        "commit_sha": SHA,
        "status": "PASS",
        "qualifier": "physical",
        "artifacts": ["a.txt"],
        "artifact_sha256": {"a.txt": hashlib.sha256(b"hello").hexdigest()},
        "checks": [{"name": "oracle µ", "error": 0.1, "limit": 1.0, "passed": True}],
    }
    doc.update(overrides)
    (root / f"{case}.json").write_text(json.dumps(doc))
    return doc


def _status(registry, root):
    manifest = qualification_evidence_manifest(registry, root, SHA)
    return manifest["cases"][0]["proof_status"]


def test_empty_evidence_root_never_resolves_to_cwd(tmp_path, monkeypatch):
    registry, root = _workspace(tmp_path)
    _proof(root)
    monkeypatch.chdir(root)
    with pytest.raises(TypeError, match="evidence_root"):
        qualification_evidence_manifest(registry, "", SHA)


@pytest.mark.parametrize(
    "name",
    [
        "\u200b",  # zero-width space: visually blank
        "\ufeff",  # BOM / zero-width no-break space
        "\x1b[31moracle",  # terminal escape
        "oracle\u202e",  # bidi override
        " oracle",  # padded: duplicates "oracle" once displayed trimmed
        "oracle ",
        "x" * 4097,
    ],
)
def test_unclean_or_unbounded_check_names_stay_unverified(tmp_path, name):
    registry, root = _workspace(tmp_path)
    _proof(
        root,
        checks=[{"name": name, "error": 0, "limit": 1, "passed": True}],
    )
    assert _status(registry, root) == "UNVERIFIED"


def test_too_many_checks_stay_unverified(tmp_path):
    registry, root = _workspace(tmp_path)
    _proof(
        root,
        checks=[
            {"name": f"c{i}", "error": 0, "limit": 1, "passed": True}
            for i in range(1025)
        ],
    )
    assert _status(registry, root) == "UNVERIFIED"


def test_too_many_artifacts_stay_unverified(tmp_path):
    registry, root = _workspace(tmp_path)
    names = []
    for i in range(1025):
        name = f"f{i}.txt"
        (root / name).write_bytes(b"x")
        names.append(name)
    _proof(
        root,
        artifacts=names,
        artifact_sha256={name: hashlib.sha256(b"x").hexdigest() for name in names},
    )
    assert _status(registry, root) == "UNVERIFIED"


def test_control_character_artifact_name_stays_unverified(tmp_path):
    registry, root = _workspace(tmp_path)
    (root / "a\x1b.txt").write_bytes(b"y")
    _proof(
        root,
        artifacts=["a\x1b.txt"],
        artifact_sha256={"a\x1b.txt": hashlib.sha256(b"y").hexdigest()},
    )
    assert _status(registry, root) == "UNVERIFIED"


def test_evidence_hash_is_of_the_validated_proof_snapshot(tmp_path, monkeypatch):
    registry, root = _workspace(tmp_path)
    _proof(root)
    original = (root / "CASE-1.json").read_bytes()
    real_loads = json.loads

    def rewriting_loads(*args, **kwargs):
        # The proof file is replaced while it is being validated: the
        # reported evidence hash must still name the validated bytes.
        # (The registry parse happens first and must not trigger this.)
        if args and "qualifier" in str(args[0]):
            (root / "CASE-1.json").write_text('{"status": "FAIL"}')
        return real_loads(*args, **kwargs)

    monkeypatch.setattr(qualification_evidence.json, "loads", rewriting_loads)
    manifest = qualification_evidence_manifest(registry, root, SHA)
    assert manifest["cases"][0]["proof_status"] == "PASS_EVIDENCED"
    assert (
        manifest["cases"][0]["evidence_sha256"] == hashlib.sha256(original).hexdigest()
    )


def test_shared_artifact_is_hashed_once_across_cases(tmp_path, monkeypatch):
    cases = ("CASE-1", "CASE-2", "CASE-3")
    registry, root = _workspace(tmp_path, cases)
    for case in cases:
        _proof(root, case=case)
    hashed = []
    real_hash = qualification_evidence._hash

    def counting_hash(path, *args, **kwargs):
        hashed.append(Path(path).name)
        return real_hash(path, *args, **kwargs)

    monkeypatch.setattr(qualification_evidence, "_hash", counting_hash)
    manifest = qualification_evidence_manifest(registry, root, SHA)
    assert manifest["physically_evidenced"] == 3
    assert hashed.count("a.txt") == 1


def test_symlinked_proof_and_artifact_stay_unverified(tmp_path):
    registry, root = _workspace(tmp_path)
    _proof(root)
    target = tmp_path / "elsewhere.json"
    target.write_bytes((root / "CASE-1.json").read_bytes())
    (root / "CASE-1.json").unlink()
    (root / "CASE-1.json").symlink_to(target)
    assert _status(registry, root) == "UNVERIFIED"

    (root / "CASE-1.json").unlink()
    _proof(
        root,
        artifacts=["link.txt"],
        artifact_sha256={"link.txt": hashlib.sha256(b"hello").hexdigest()},
    )
    (root / "link.txt").symlink_to(root / "a.txt")
    assert _status(registry, root) == "UNVERIFIED"


def test_oversized_artifact_stays_unverified(tmp_path):
    registry, root = _workspace(tmp_path)
    big = root / "big.bin"
    with big.open("wb") as stream:
        stream.truncate(512 * 1024 * 1024 + 1)
    _proof(
        root,
        artifacts=["big.bin"],
        artifact_sha256={"big.bin": "0" * 64},
    )
    assert _status(registry, root) == "UNVERIFIED"
    assert os.path.getsize(big) > 512 * 1024 * 1024
