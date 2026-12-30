"""Fail-closed validation regressions for the TH physical qualifier.

Synthetic fixtures only: these tests exercise the checker, never CFDX.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest
from test_thermohydraulic_physical_qualifier import (
    make_th03,
    pinned,
    provide_synthetic_native_traces,
    write_manifest,
)

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts import qualify_thermohydraulic_benchmarks as qual


def _profiles(data: dict):
    return [p for run in data["scenarios"][0]["runs"] for p in run["profiles"]]


def _rehash_native(folder: Path, data: dict, filename: str, mutate) -> None:
    for run in data["scenarios"][0]["runs"]:
        native_dir = folder / "native" / run["mesh_id"]
        path = native_dir / filename
        content = json.loads(path.read_text(encoding="utf-8"))
        mutate(content)
        path.write_text(json.dumps(content), encoding="utf-8")
        manifest_path = native_dir / "run_evidence.json"
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        if filename in manifest["files_sha256"]:
            manifest["files_sha256"][filename] = hashlib.sha256(
                path.read_bytes()
            ).hexdigest()
        manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
        run["native_run_evidence_sha256"] = hashlib.sha256(
            manifest_path.read_bytes()
        ).hexdigest()


MUTATIONS = [
    ("schema_bool", lambda d, p: d.update(schema_version=True)),
    ("schema_float", lambda d, p: d.update(schema_version=1.0)),
    ("extra_top_key", lambda d, p: d.update(physical_validation="QUALIFIED")),
    (
        "duplicate_mesh_id",
        lambda d, p: [r.update(mesh_id="same") for r in d["scenarios"][0]["runs"]],
    ),
    ("cells_float", lambda d, p: d["scenarios"][0]["runs"][0].update(cells=200.9)),
    ("cells_huge_int", lambda d, p: d["scenarios"][0]["runs"][0].update(cells=10**400)),
    (
        "url_javascript",
        lambda d, p: [
            pr.update(reference_source_url="javascript:alert(1)") for pr in _profiles(d)
        ],
    ),
    (
        "url_not_text",
        lambda d, p: [pr.update(reference_source_url=123) for pr in _profiles(d)],
    ),
    (
        "station_bidi",
        lambda d, p: [
            pr.update(station=pr["station"] + "\u202e")
            for pr in _profiles(d)
            if pr["name"] == "cf"
        ],
    ),
    (
        "absolute_path",
        lambda d, p: d.update(case_configuration_file=str(p / "input.toml")),
    ),
    (
        "dotdot_path",
        lambda d, p: d.update(case_configuration_file="sub/../input.toml"),
    ),
    (
        "qoi_extra_key",
        lambda d, p: d["scenarios"][0]["runs"][0]["qoi"].update(bogus=1.0),
    ),
    (
        "run_extra_key",
        lambda d, p: d["scenarios"][0]["runs"][0].update(bogus=True),
    ),
    (
        "profile_extra_key",
        lambda d, p: _profiles(d)[0].update(bogus=True),
    ),
]


@pytest.mark.parametrize("label,mutate", MUTATIONS, ids=[m[0] for m in MUTATIONS])
def test_manifest_mutations_fail_closed(tmp_path: Path, label, mutate) -> None:
    data = make_th03(tmp_path)
    mutate(data, tmp_path)
    write_manifest(tmp_path, data)
    result = qual.qualify_one("TH-03", tmp_path)
    assert result["status"] == "INCOMPLETE_OR_FAIL", (label, result)
    assert result["physical_validation"] == "NOT_QUALIFIED"


@pytest.mark.parametrize(
    "raw",
    [
        b"[1, 2, 3]",
        b"\xff\xfe{}",
        b'{"schema_version": 999, "schema_version": 1}',
    ],
    ids=["manifest_list", "manifest_bad_utf8", "manifest_duplicate_key"],
)
def test_malformed_manifest_never_crashes(tmp_path: Path, raw: bytes) -> None:
    make_th03(tmp_path)
    if raw.startswith(b'{"schema_version": 999'):
        data = json.loads((tmp_path / "TH-03.json").read_text(encoding="utf-8"))
        raw = ('{"schema_version": 999, ' + json.dumps(data)[1:]).encode()
    (tmp_path / "TH-03.json").write_bytes(raw)
    result = qual.qualify_one("TH-03", tmp_path)
    assert result["status"] == "INCOMPLETE_OR_FAIL", result


def _replace_csv(data: dict, folder: Path, name: str, body: bytes, key: str) -> None:
    (folder / name).write_bytes(body)
    digest = hashlib.sha256(body).hexdigest()
    for profile in _profiles(data):
        profile[key] = digest


CSV_MUTATIONS = [
    (
        "duplicate_sigma_column",
        "reference.csv",
        (
            "x,value,sigma,sigma\n"
            + "".join(f"{i},{1 + i / 10},0.01,999\n" for i in range(6))
        ).encode(),
        "reference_sha256",
    ),
    (
        "extra_column",
        "simulation.csv",
        (
            "x,value,extra\n" + "".join(f"{i},{1 + i / 10},junk\n" for i in range(6))
        ).encode(),
        "simulation_sha256",
    ),
    (
        "extra_field",
        "simulation.csv",
        ("x,value\n" + "".join(f"{i},{1 + i / 10},EXTRA\n" for i in range(6))).encode(),
        "simulation_sha256",
    ),
    (
        "underscore_number",
        "simulation.csv",
        ("x,value\n" + "".join(f"{i},1_0\n" for i in range(6))).encode(),
        "simulation_sha256",
    ),
    (
        "bad_utf8",
        "simulation.csv",
        b"x,value\n0,\xff\n1,1\n2,1\n3,1\n4,1\n5,1\n",
        "simulation_sha256",
    ),
]


@pytest.mark.parametrize(
    "label,name,body,key", CSV_MUTATIONS, ids=[m[0] for m in CSV_MUTATIONS]
)
def test_profile_csv_mutations_fail_closed(
    tmp_path: Path, label, name, body, key
) -> None:
    data = make_th03(tmp_path)
    _replace_csv(data, tmp_path, name, body, key)
    write_manifest(tmp_path, data)
    result = qual.qualify_one("TH-03", tmp_path)
    assert result["status"] == "INCOMPLETE_OR_FAIL", (label, result)


def test_native_exit_code_bool_and_history_junk_fail_closed(tmp_path: Path) -> None:
    data = make_th03(tmp_path)
    provide_synthetic_native_traces(tmp_path, data)
    assert (
        qual.qualify_one("TH-03", tmp_path, require_native_evidence=True)["status"]
        == "PREQUALIFICATION_PASS"
    )
    _rehash_native(
        tmp_path, data, "execution.json", lambda c: c.update(process_exit_code=False)
    )
    write_manifest(tmp_path, data)
    result = qual.qualify_one("TH-03", tmp_path, require_native_evidence=True)
    assert result["status"] == "INCOMPLETE_OR_FAIL", result

    second = tmp_path / "second"
    second.mkdir()
    data = make_th03(second)
    provide_synthetic_native_traces(second, data)
    _rehash_native(
        second, data, "convergence.json", lambda c: c.update(history=["junk"])
    )
    write_manifest(second, data)
    result = qual.qualify_one("TH-03", second, require_native_evidence=True)
    assert result["status"] == "INCOMPLETE_OR_FAIL", result


def test_native_extra_artifact_entry_fails_closed(tmp_path: Path) -> None:
    data = make_th03(tmp_path)
    provide_synthetic_native_traces(tmp_path, data)
    for run in data["scenarios"][0]["runs"]:
        manifest_path = tmp_path / "native" / run["mesh_id"] / "run_evidence.json"
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        manifest["files_sha256"]["../outside.json"] = "0" * 64
        manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
        run["native_run_evidence_sha256"] = hashlib.sha256(
            manifest_path.read_bytes()
        ).hexdigest()
    write_manifest(tmp_path, data)
    result = qual.qualify_one("TH-03", tmp_path, require_native_evidence=True)
    assert result["status"] == "INCOMPLETE_OR_FAIL", result


def test_output_must_not_overwrite_evidence(tmp_path: Path) -> None:
    make_th03(tmp_path)
    before = (tmp_path / "TH-03.json").read_bytes()
    completed = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/qualify_thermohydraulic_benchmarks.py"),
            "--case",
            "TH-03",
            "--evidence-dir",
            str(tmp_path),
            "--output",
            str(tmp_path / "TH-03.json"),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode != 0
    assert (tmp_path / "TH-03.json").read_bytes() == before


def test_baseline_still_passes(tmp_path: Path) -> None:
    make_th03(tmp_path)
    assert qual.qualify_one("TH-03", tmp_path)["status"] == "PREQUALIFICATION_PASS"
    pinned(tmp_path, "unused.txt", "unused\n")
