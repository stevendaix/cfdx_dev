"""Fail-closed bounds for the physical-evidence gate.

Malformed or hostile evidence must produce NOT_QUALIFIED records (and a
clean CLI failure), never crash the verifier or leave a stale report.
Fixture bytes are synthetic, reusing the mutation-test fixture.
"""

from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.append(str(ROOT / "scripts"))
import qualification_evidence_gate as gate

_spec = importlib.util.spec_from_file_location(
    "gate_fixture", Path(__file__).with_name("test_qualification_evidence_gate.py")
)
fixture_mod = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fixture_mod)


@pytest.fixture()
def fx():
    case = fixture_mod.EvidenceGateTests()
    case.setUp()
    yield case
    case.temp.cleanup()


def blocked(fx, check=None):
    report = fx.result()
    assert report["verification_status"] == "NOT_QUALIFIED"
    if check is not None:
        assert check in {
            row["check"] for row in report["checks"] if row["status"] == "FAIL"
        }
    return report


def test_missing_reference_fails_closed(fx):
    (fx.dir / "reference.json").unlink()
    blocked(fx, "reference_artifact")


def test_reference_not_an_object_fails_closed(fx):
    (fx.dir / "reference.json").write_text("[1, 2]\n", encoding="utf-8")
    fx.evidence["provenance"]["artifacts"]["reference"] = fixture_mod.file_item(
        fx.dir / "reference.json", fx.dir
    )
    fx.write_evidence()
    blocked(fx, "reference_artifact")


def test_oracle_not_an_object_fails_closed(fx):
    path = fx.dir / "N16.oracle.json"
    path.write_text("[1]\n", encoding="utf-8")
    fx.evidence["meshes"][0]["artifacts"]["independent_oracle"] = fixture_mod.file_item(
        path, fx.dir
    )
    fx.write_evidence()
    blocked(fx, "raw_evidence")


def test_oracle_residuals_not_an_object_fails_closed(fx):
    path = fx.dir / "N16.oracle.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    doc["residuals"] = [1]
    fixture_mod.EvidenceGateTests._save(path, doc)
    fx.evidence["meshes"][0]["artifacts"]["independent_oracle"] = fixture_mod.file_item(
        path, fx.dir
    )
    fx.write_evidence()
    blocked(fx, "raw_evidence")


def test_mesh_quantities_not_an_object_fails_closed(fx):
    fx.evidence["meshes"][0]["quantities"] = [1, 2]
    fx.write_evidence()
    blocked(fx)


def test_history_field_over_csv_limit_fails_closed(fx):
    path = fx.dir / "N16.csv"
    path.write_text(
        path.read_text(encoding="utf-8").replace("1e-05", "9" * 200_000, 1),
        encoding="utf-8",
    )
    fx.evidence["meshes"][0]["artifacts"]["history"] = fixture_mod.file_item(
        path, fx.dir
    )
    fx.write_evidence()
    blocked(fx, "raw_evidence")


def test_deeply_nested_reference_fails_closed(fx):
    (fx.dir / "reference.json").write_text(
        '{"a":' * 200_000 + "1" + "}" * 200_000, encoding="utf-8"
    )
    fx.evidence["provenance"]["artifacts"]["reference"] = fixture_mod.file_item(
        fx.dir / "reference.json", fx.dir
    )
    fx.write_evidence()
    blocked(fx, "reference_artifact")


def test_duplicate_json_keys_rejected(fx):
    (fx.dir / "evidence.json").write_text(
        '{"schema":"x","schema":"'
        + gate.SCHEMA
        + '","case_id":"LAM-COUETTE","setup":'
        + json.dumps(fx.setup)
        + ',"provenance":'
        + json.dumps(fx.evidence["provenance"])
        + ',"meshes":'
        + json.dumps(fx.evidence["meshes"])
        + "}",
        encoding="utf-8",
    )
    blocked(fx, "evidence_file")


def test_nonstandard_json_constant_rejected(fx):
    fx.evidence["meshes"][0]["quantities"]["extra"] = float("nan")
    fx.write_evidence()
    assert "NaN" in (fx.dir / "evidence.json").read_text(encoding="utf-8")
    blocked(fx, "evidence_file")


def test_same_artifact_reused_for_provenance_rejected(fx):
    item = fx.evidence["provenance"]["artifacts"]["binary"]
    for key in ("configuration", "solver_log", "oracle_source"):
        fx.evidence["provenance"]["artifacts"][key] = dict(item)
    fx.write_evidence()
    blocked(fx, "provenance")


def test_same_mesh_artifact_for_all_meshes_rejected(fx):
    item = fx.evidence["meshes"][0]["artifacts"]["mesh"]
    for mesh in fx.evidence["meshes"][1:]:
        mesh["artifacts"]["mesh"] = dict(item)
    fx.write_evidence()
    blocked(fx, "raw_evidence")


def test_bidi_mesh_id_rejected(fx):
    fx.evidence["meshes"][0]["id"] = "N16\u202eEVIL"
    path = fx.dir / "N16.oracle.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    doc["mesh_id"] = "N16\u202eEVIL"
    fixture_mod.EvidenceGateTests._save(path, doc)
    fx.evidence["meshes"][0]["artifacts"]["independent_oracle"] = fixture_mod.file_item(
        path, fx.dir
    )
    fx.write_evidence()
    blocked(fx, "solver")


def test_oversized_citation_rejected(fx):
    fx.ref["citation"] = "x" * 100_000
    fixture_mod.EvidenceGateTests._save(fx.dir / "reference.json", fx.ref)
    fx.evidence["provenance"]["artifacts"]["reference"] = fixture_mod.file_item(
        fx.dir / "reference.json", fx.dir
    )
    fx.write_evidence()
    blocked(fx, "case_contract")


def test_history_underscore_and_padded_numbers_rejected(fx):
    path = fx.dir / "N64.csv"
    path.write_text(
        path.read_text(encoding="utf-8").replace(",1e-11,", ",1_0e-12,"),
        encoding="utf-8",
    )
    fx.evidence["meshes"][2]["artifacts"]["history"] = fixture_mod.file_item(
        path, fx.dir
    )
    fx.write_evidence()
    blocked(fx, "raw_evidence")


def test_history_padded_iteration_rejected(fx):
    path = fx.dir / "N64.csv"
    lines = path.read_text(encoding="utf-8").splitlines()
    lines[-1] = " 4 " + lines[-1][1:]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    fx.evidence["meshes"][2]["artifacts"]["history"] = fixture_mod.file_item(
        path, fx.dir
    )
    fx.write_evidence()
    blocked(fx, "raw_evidence")


def test_registry_not_an_object_rejected(fx):
    with pytest.raises(ValueError):
        gate.evaluate_registry([1], fx.base)
    with pytest.raises(ValueError):
        gate.evaluate_registry({"cases": ["x"]}, fx.base)


def test_cli_missing_reference_removes_stale_output(fx):
    (fx.dir / "reference.json").unlink()
    output = fx.base / "coverage.json"
    output.write_text('{"all_evidence_gates_pass": true}\n', encoding="utf-8")
    proc = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/qualification_evidence_gate.py"),
            "--evidence-dir",
            str(fx.base),
            "--case",
            fx.case_id,
            "--require-all",
            "--output",
            str(output),
        ],
        check=False,
        text=True,
        capture_output=True,
    )
    assert proc.returncode == 2
    report = json.loads(output.read_text(encoding="utf-8"))
    assert report["coverage"]["evidence_pass"] == 0
    assert "Traceback" not in proc.stderr


def test_cli_refuses_to_overwrite_registry(fx):
    registry = fx.base / "registry.json"
    registry.write_text(
        (ROOT / "docs/validation/CFDX_QUALIFICATION_REGISTRY.json").read_text(
            encoding="utf-8"
        ),
        encoding="utf-8",
    )
    before = registry.read_bytes()
    proc = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/qualification_evidence_gate.py"),
            "--registry",
            str(registry),
            "--evidence-dir",
            str(fx.base / "none"),
            "--output",
            str(registry),
        ],
        check=False,
        text=True,
        capture_output=True,
    )
    assert proc.returncode == 2
    assert registry.read_bytes() == before
