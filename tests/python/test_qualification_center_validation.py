"""Qualification registry contracts: constructors and hostile JSON shapes."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from cfdx.qualification_center import (
    STATUSES,
    QualificationCase,
    QualificationRegistry,
    discover_qualification_registry,
    read_qualification_registry,
)


def _registry(tmp_path: Path, **edits) -> Path:
    data = {
        "schema_version": "1.0",
        "campaign": "Fixture",
        "status_policy": {status: f"Meaning of {status}" for status in STATUSES},
        "cases": [
            {
                "id": "EXT-1",
                "domain": "External",
                "case": "Case",
                "status": "READY",
                "qoi": "Cd",
            }
        ],
    }
    data.update(edits)
    path = tmp_path / "registry.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    return path


def test_deeply_nested_json_is_a_value_error(tmp_path):
    path = tmp_path / "deep.json"
    path.write_text("[" * 100_000 + "]" * 100_000, encoding="utf-8")
    with pytest.raises(ValueError, match="nested too deeply"):
        read_qualification_registry(path)


def test_padded_detail_name_is_rejected(tmp_path):
    path = _registry(
        tmp_path,
        cases=[
            {
                "id": "EXT-1",
                "domain": "External",
                "case": "Case",
                "status": "READY",
                " qoi": "Cd",
            }
        ],
    )
    with pytest.raises(ValueError, match="must not be padded"):
        read_qualification_registry(path)


def test_policy_for_unknown_status_is_a_value_error(tmp_path):
    registry = read_qualification_registry(_registry(tmp_path))
    assert registry.policy_for("READY") == "Meaning of READY"
    for status in ("NOPE", None, ["READY"]):
        with pytest.raises(ValueError, match="unsupported qualification status"):
            registry.policy_for(status)


def test_path_arguments_are_validated(tmp_path):
    with pytest.raises(TypeError, match="registry source"):
        read_qualification_registry(123)
    with pytest.raises(TypeError, match="registry search start"):
        discover_qualification_registry(123)


def test_constructors_enforce_the_registry_contract(tmp_path):
    with pytest.raises(ValueError, match="case id"):
        QualificationCase(123, "External", "Case", "READY", ())
    with pytest.raises(ValueError, match="unsupported qualification status"):
        QualificationCase("EXT-1", "External", "Case", "NOPE", ())
    with pytest.raises(ValueError, match="duplicate case detail"):
        QualificationCase(
            "EXT-1", "External", "Case", "READY", (("qoi", "Cd"), ("qoi", "Cl"))
        )
    case = QualificationCase("EXT-1", "External", "Case", "READY", (("qoi", "Cd"),))
    policy = tuple((status, "text") for status in STATUSES)
    registry = QualificationRegistry(
        tmp_path / "registry.json", "Fixture", (case,), policy, (1, 2, 3, 4)
    )
    assert registry.counts()["READY"] == 1
    with pytest.raises(ValueError, match="duplicate qualification case id"):
        QualificationRegistry(
            tmp_path / "registry.json", "Fixture", (case, case), policy, (1, 2, 3, 4)
        )
    with pytest.raises(ValueError, match="incomplete status policy"):
        QualificationRegistry(
            tmp_path / "registry.json", "Fixture", (case,), policy[:-1], (1, 2, 3, 4)
        )
    with pytest.raises(ValueError, match="source signature"):
        QualificationRegistry(
            tmp_path / "registry.json", "Fixture", (case,), policy, (1, 2, -3, 4)
        )
