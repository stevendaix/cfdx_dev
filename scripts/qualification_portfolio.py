"""All-case qualification portfolio: metadata, CTest runs, and physical evidence.

This is deliberately a *tracker* rather than a physical-certification engine.
A CTest pass cannot promote a registry case. The authoritative independent
physical-evidence verifier is scripts/qualification_evidence_gate.py.

The tracker is read-only with respect to the registry, physics and tolerances.
Absent artifacts, skipped tests, duplicate JUnit records and stale reports
never turn into PASS. A source archive hash describes source provenance, not
proof that the executed binary was rebuilt from that source.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import stat
import sys
import tempfile
import unicodedata
import xml.etree.ElementTree as ET
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import qualification_evidence_gate as evidence_gate

ROOT = Path(__file__).resolve().parents[1]
REGISTRY = ROOT / "docs/validation/CFDX_QUALIFICATION_REGISTRY.json"
LINKS = ROOT / "docs/validation/QUALIFICATION_PORTFOLIO_LINKS.json"
SCHEMA = "cfdx-qualification-portfolio/v1"
REPORT_FILES = (
    "qualification_portfolio.json",
    "physical_evidence_gate.json",
    "qualification_portfolio.md",
    "qualification_portfolio.csv",
)
MAX_TEXT = 4096
MAX_COLLECTION = 1024
MAX_MANIFEST_TESTS = 20_000
MAX_JUNIT_CASES = 100_000
MAX_JSON_BYTES = 4 * 1024 * 1024
MAX_MANIFEST_BYTES = 16 * 1024 * 1024
MAX_JUNIT_BYTES = 64 * 1024 * 1024
MAX_JSON_DEPTH = 64
MAX_JSON_NODES = 500_000
_BAD_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})
_TEST_STATES = frozenset(
    {"PASS", "FAIL", "SKIPPED", "DUPLICATE", "NOT_REGISTERED", "DISABLED", "NOT_RUN"}
)


class PortfolioError(ValueError):
    """Input sources or the explicit qualification mapping are inconsistent."""


def _clean_text(value: Any, context: str, *, max_length: int = MAX_TEXT) -> str:
    if (
        type(value) is not str
        or not value
        or len(value) > max_length
        or value != value.strip()
        or any(unicodedata.category(char) in _BAD_CATEGORIES for char in value)
    ):
        raise PortfolioError(f"invalid {context}")
    return value


def _clean_path_text(path: Path, context: str) -> str:
    if not isinstance(path, Path):
        raise PortfolioError(f"invalid {context}")
    return _clean_text(str(path), context)


def _exact_dict(value: Any, context: str) -> dict:
    if type(value) is not dict:
        raise PortfolioError(f"invalid {context}")
    return value


def _exact_list(value: Any, context: str, *, max_length: int = MAX_COLLECTION) -> list:
    if type(value) is not list or len(value) > max_length:
        raise PortfolioError(f"invalid {context}")
    return value


def _clean_name_list(value: Any, context: str) -> list[str]:
    items = _exact_list(value, context)
    names = [_clean_text(item, context) for item in items]
    if len(names) != len(set(names)):
        raise PortfolioError(f"duplicated {context}")
    return names


def _read_bounded(path: Path, cap: int, context: str) -> bytes:
    """Read one regular file as a bounded snapshot, never blocking on a FIFO."""
    _clean_path_text(path, context)
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise PortfolioError(f"cannot open {context}") from exc
    try:
        before = os.fstat(fd)
        if not stat.S_ISREG(before.st_mode) or before.st_size > cap:
            raise PortfolioError(f"invalid {context}")
        chunks: list[bytes] = []
        remaining = cap + 1
        while remaining > 0:
            chunk = os.read(fd, min(1024 * 1024, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        data = b"".join(chunks)
        after = os.fstat(fd)
        signature = lambda info: (
            info.st_dev,
            info.st_ino,
            info.st_size,
            info.st_mtime_ns,
        )
        if len(data) > cap or signature(before) != signature(after):
            raise PortfolioError(f"invalid {context}")
        return data
    finally:
        os.close(fd)


def _check_json_structure(value: Any) -> None:
    nodes = 0
    stack: list[tuple[Any, int]] = [(value, 0)]
    while stack:
        node, depth = stack.pop()
        nodes += 1
        if nodes > MAX_JSON_NODES or depth > MAX_JSON_DEPTH:
            raise PortfolioError("JSON document is too large or too deeply nested")
        if type(node) is dict:
            stack.extend((item, depth + 1) for item in node.values())
        elif type(node) is list:
            stack.extend((item, depth + 1) for item in node)


def read_json(path: Path, *, max_bytes: int = MAX_JSON_BYTES) -> dict[str, Any]:
    data = _read_bounded(path, max_bytes, "JSON input")

    def reject_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        obj: dict[str, Any] = {}
        for key, item in pairs:
            if key in obj:
                raise PortfolioError("duplicated JSON key")
            obj[key] = item
        return obj

    def reject_constant(_name: str) -> Any:
        raise PortfolioError("non-standard JSON constant")

    try:
        obj = json.loads(
            data.decode("utf-8"),
            object_pairs_hook=reject_duplicates,
            parse_constant=reject_constant,
        )
    except PortfolioError:
        raise
    except (UnicodeDecodeError, json.JSONDecodeError, RecursionError) as exc:
        raise PortfolioError("invalid JSON input") from exc
    if type(obj) is not dict:
        raise PortfolioError("expected a JSON object")
    _check_json_structure(obj)
    return obj


def validate_links(registry: dict, mapping: dict) -> None:
    _exact_dict(registry, "registry")
    _exact_dict(mapping, "case-link catalog")
    cases = _exact_list(registry.get("cases"), "registry cases")
    links = _exact_dict(mapping.get("cases"), "case links")
    if type(mapping.get("schema_version")) is not int or mapping["schema_version"] != 1:
        raise PortfolioError("invalid case-link catalog schema")
    if not cases or len(links) > MAX_COLLECTION:
        raise PortfolioError("empty or oversized registry")
    ids: list[str] = []
    for entry in cases:
        _exact_dict(entry, "registry case")
        ids.append(_clean_text(entry.get("id"), "registry case id"))
        if "case" in entry:
            _clean_text(entry["case"], "registry case name")
        if "status" in entry:
            _clean_text(entry["status"], "registry case status")
    if len(ids) != len(set(ids)):
        raise PortfolioError("registry case IDs duplicated")
    if set(ids) != set(evidence_gate.REQUIRED_QOI):
        raise PortfolioError(
            "physical-evidence verifier no longer covers every case ID"
        )
    link_ids = [_clean_text(case_id, "case link id") for case_id in links]
    if set(ids) != set(link_ids):
        raise PortfolioError("case mapping drift")
    workflows_dir = (ROOT / ".github/workflows").resolve()
    for case_id in ids:
        link = _exact_dict(links[case_id], "case mapping")
        contract = _clean_name_list(link.get("contract_tests"), "contract tests")
        campaign = _clean_name_list(link.get("campaign_tests"), "campaign tests")
        workflows = _clean_name_list(
            link.get("reference_workflows"), "reference workflows"
        )
        if set(contract) & set(campaign):
            raise PortfolioError("duplicate contract/campaign test")
        if not contract:
            raise PortfolioError("missing contract tests")
        _clean_text(link.get("next_action"), "next action")
        _clean_text(link.get("domain_group"), "domain group")
        for workflow in workflows:
            candidate = ROOT / ".github/workflows" / workflow
            if (
                Path(workflow).name != workflow
                or not workflow.endswith(".yml")
                or len(workflow) <= len(".yml")
                or not candidate.is_file()
                or candidate.resolve().parent != workflows_dir
            ):
                raise PortfolioError("invalid or missing reference workflow")
    backlog = _exact_list(mapping.get("unregistered_backlog"), "unregistered backlog")
    backlog_ids: list[str] = []
    for item in backlog:
        _exact_dict(item, "backlog item")
        backlog_ids.append(_clean_text(item.get("id"), "backlog id"))
        _clean_text(item.get("domain"), "backlog domain")
        _clean_text(item.get("reason"), "backlog reason")
        _clean_name_list(item.get("existing_checks"), "backlog checks")
    if len(backlog_ids) != len(set(backlog_ids)) or set(backlog_ids) & set(ids):
        raise PortfolioError("backlog IDs duplicated or registered already")


def _cmake_boolean(value: Any) -> bool:
    if type(value) is bool:
        return value
    if type(value) is int and value in (0, 1):
        return bool(value)
    if type(value) is str:
        lowered = value.lower()
        if lowered in ("1", "on", "yes", "true", "y"):
            return True
        if lowered in ("0", "off", "no", "false", "n", "ignore", "notfound", "") or (
            lowered.endswith("-notfound")
        ):
            return False
    raise PortfolioError("invalid DISABLED property value")


def read_manifest(path: Path | None) -> dict[str, bool] | None:
    if path is None:
        return None
    doc = read_json(path, max_bytes=MAX_MANIFEST_BYTES)
    tests = _exact_list(
        doc.get("tests"), "CTest manifest tests", max_length=MAX_MANIFEST_TESTS
    )
    if not tests:
        raise PortfolioError("CTest JSON manifest is empty or invalid")
    # CTest accepts DISABLED tests in --show-only. They must not be counted as
    # executable or even a valid mandatory anchor in the strict inventory.
    enabled: dict[str, bool] = {}
    for item in tests:
        _exact_dict(item, "CTest manifest test")
        name = _clean_text(item.get("name"), "CTest manifest test name")
        if name in enabled:
            raise PortfolioError("CTest manifest has duplicated test names")
        properties = _exact_list(item.get("properties", []), "CTest test properties")
        seen: set[str] = set()
        disabled = False
        for prop in properties:
            _exact_dict(prop, "CTest test property")
            prop_name = _clean_text(prop.get("name"), "CTest property name")
            if prop_name in seen:
                raise PortfolioError("CTest manifest has duplicated properties")
            seen.add(prop_name)
            if prop_name == "DISABLED":
                disabled = _cmake_boolean(prop.get("value"))
        enabled[name] = not disabled
    return enabled


def read_junits(paths: list[Path]) -> dict[str, str]:
    if type(paths) is not list or len(paths) > MAX_COLLECTION:
        raise PortfolioError("invalid JUnit file list")
    results: dict[str, str] = {}
    for path in paths:
        data = _read_bounded(path, MAX_JUNIT_BYTES, "JUnit input")
        if b"<!DOCTYPE" in data:
            raise PortfolioError("JUnit DOCTYPE is not accepted")
        try:
            root = ET.fromstring(data)
        except ET.ParseError as exc:
            raise PortfolioError("invalid JUnit XML") from exc
        if root.tag not in ("testsuite", "testsuites"):
            raise PortfolioError("invalid JUnit XML root")
        nodes = list(root.iter("testcase"))
        if not nodes or len(nodes) > MAX_JUNIT_CASES:
            raise PortfolioError("JUnit file has no testcases or too many")
        for node in nodes:
            if any(child is not node for child in node.iter("testcase")):
                raise PortfolioError("nested JUnit testcase")
            name = _clean_text(node.get("name"), "JUnit testcase name")
            tags = {child.tag for child in node.iter() if child is not node}
            status = node.get("status")
            if (
                "failure" in tags
                or "error" in tags
                or status
                in (
                    "fail",
                    "failed",
                    "failure",
                    "error",
                )
            ):
                state = "FAIL"
            elif "skipped" in tags or status in ("notrun", "skipped"):
                state = "SKIPPED"
            elif status in (None, "run"):
                state = "PASS"
            else:
                raise PortfolioError("unrecognized JUnit testcase status")
            results[name] = "DUPLICATE" if name in results else state
    return results


def _validate_registered(
    registered: dict[str, bool] | set[str] | None,
) -> dict[str, bool] | set[str] | None:
    if registered is None:
        return None
    if type(registered) is set:
        if len(registered) > MAX_MANIFEST_TESTS:
            raise PortfolioError("CTest inventory is too large")
        for name in registered:
            _clean_text(name, "CTest test name")
        return registered
    if type(registered) is dict:
        if len(registered) > MAX_MANIFEST_TESTS:
            raise PortfolioError("CTest inventory is too large")
        for name, enabled in registered.items():
            _clean_text(name, "CTest test name")
            if type(enabled) is not bool:
                raise PortfolioError("invalid CTest enabled state")
        return registered
    raise PortfolioError("invalid CTest inventory")


def _validate_junit(junit: dict[str, str]) -> dict[str, str]:
    if type(junit) is not dict or len(junit) > MAX_JUNIT_CASES:
        raise PortfolioError("invalid JUnit results")
    for name, state in junit.items():
        _clean_text(name, "JUnit testcase name")
        if state not in _TEST_STATES:
            raise PortfolioError("invalid JUnit testcase state")
    return junit


def _test_state(
    name: str, registered: dict[str, bool] | set[str] | None, junit: dict[str, str]
) -> str:
    if registered is not None and name not in registered:
        return "NOT_REGISTERED"
    if type(registered) is dict and registered.get(name) is False:
        return "DISABLED"
    return junit.get(name, "NOT_RUN")


def test_state(
    name: str, registered: dict[str, bool] | set[str] | None, junit: dict[str, str]
) -> str:
    _clean_text(name, "test name")
    _validate_registered(registered)
    _validate_junit(junit)
    return _test_state(name, registered, junit)


def aggregate_status(records: dict[str, str]) -> str:
    if type(records) is not dict or len(records) > MAX_COLLECTION:
        raise PortfolioError("invalid test records")
    for name, state in records.items():
        _clean_text(name, "test name")
        if state not in _TEST_STATES:
            raise PortfolioError("invalid test state")
    if not records:
        return "NO_DEDICATED_TEST"
    all_statuses = set(records.values())
    if "DUPLICATE" in all_statuses:
        return "AMBIGUOUS"
    if "FAIL" in all_statuses:
        return "FAIL"
    if "NOT_REGISTERED" in all_statuses:
        return "NOT_REGISTERED"
    if "DISABLED" in all_statuses:
        return "DISABLED"
    if "SKIPPED" in all_statuses:
        return "SKIPPED"
    if all_statuses == {"PASS"}:
        return "PASS"
    if all_statuses == {"NOT_RUN"}:
        return "NOT_RUN"
    return "PARTIAL"


def file_sha256(path: Path) -> str:
    """Hash one regular file; a FIFO or directory is an input error, not a hang."""
    _clean_path_text(path, "source archive")
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise PortfolioError("cannot open source archive") from exc
    try:
        before = os.fstat(fd)
        if not stat.S_ISREG(before.st_mode):
            raise PortfolioError("source archive is not a regular file")
        digest = hashlib.sha256()
        while chunk := os.read(fd, 1024 * 1024):
            digest.update(chunk)
        after = os.fstat(fd)
        signature = lambda info: (
            info.st_dev,
            info.st_ino,
            info.st_size,
            info.st_mtime_ns,
        )
        if signature(before) != signature(after):
            raise PortfolioError("source archive changed while hashing")
        return digest.hexdigest()
    finally:
        os.close(fd)


def make_portfolio(
    registry: dict,
    mapping: dict,
    registered: dict[str, bool] | set[str] | None,
    junit: dict[str, str],
    evidence_dir: Path,
    source_archive: Path | None = None,
    source_revision: str | None = None,
) -> tuple[dict, dict]:
    validate_links(registry, mapping)
    _validate_registered(registered)
    _validate_junit(junit)
    _clean_path_text(evidence_dir, "evidence directory")
    if source_archive is not None:
        _clean_path_text(source_archive, "source archive")
    if source_revision is not None:
        _clean_text(source_revision, "declared source revision")
    evidence = evidence_gate.evaluate_registry(registry, evidence_dir)
    ev_by_id = {row["id"]: row for row in evidence["cases"]}
    rows: list[dict[str, Any]] = []
    for case in registry["cases"]:
        ident = case["id"]
        linked = mapping["cases"][ident]
        contract = {
            n: _test_state(n, registered, junit) for n in linked["contract_tests"]
        }
        campaign = {
            n: _test_state(n, registered, junit) for n in linked["campaign_tests"]
        }
        physical = ev_by_id[ident]
        physical_ok = physical["verification_status"] == "EVIDENCE_GATES_PASS"
        missing_checks = [
            item["check"] for item in physical["checks"] if item["status"] != "PASS"
        ]
        rows.append(
            {
                "id": ident,
                "domain_group": linked["domain_group"],
                "name": case.get("case", ident),
                "registry_status": case.get("status", "UNKNOWN"),
                "contracts": contract,
                "contract_status": aggregate_status(contract),
                "campaigns": campaign,
                "campaign_status": aggregate_status(campaign),
                "physical_evidence_status": physical["verification_status"],
                "physical_failed_checks": missing_checks,
                "reference_workflows": linked["reference_workflows"],
                "next_action": linked["next_action"],
                "tracking_note": (
                    "Physical evidence gates passed; independent physical review and exact-source correspondence still required"
                    if physical_ok
                    else "Not physically qualified on supplied evidence"
                ),
            }
        )
    backlog = []
    for item in mapping["unregistered_backlog"]:
        checks = {
            name: _test_state(name, registered, junit)
            for name in item["existing_checks"]
        }
        backlog.append(
            {
                "id": item["id"],
                "domain_group": item["domain"],
                "registry_status": "NOT_IN_REGISTRY",
                "checks": checks,
                "checks_status": aggregate_status(checks),
                "reason": item["reason"],
                "physical_evidence_status": "NOT_APPLICABLE_UNREGISTERED",
            }
        )
    missed = sorted(
        {
            name
            for row in rows
            for name, result in {**row["contracts"], **row["campaigns"]}.items()
            if result in ("NOT_REGISTERED", "DISABLED")
        }
    )
    by_domain = {}
    for domain in sorted({row["domain_group"] for row in rows}):
        subset = [row for row in rows if row["domain_group"] == domain]
        by_domain[domain] = {
            "cases": len(subset),
            "registry_legacy_pass": sum(r["registry_status"] == "PASS" for r in subset),
            "contract_run_pass": sum(r["contract_status"] == "PASS" for r in subset),
            "campaign_run_pass": sum(r["campaign_status"] == "PASS" for r in subset),
            "evidence_gates_pass": sum(
                r["physical_evidence_status"] == "EVIDENCE_GATES_PASS" for r in subset
            ),
        }
    board = {
        "schema": SCHEMA,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "provenance": {
            "source_archive": str(source_archive)
            if source_archive is not None
            else None,
            "source_archive_sha256": file_sha256(source_archive)
            if source_archive is not None
            else None,
            "declared_source_revision": source_revision,
            "physical_evidence_directory": str(evidence_dir),
            "ctest_manifest_provided": registered is not None,
            "junit_files_provided": len(junit) > 0,
            "binary_correspondence_proven": False,
        },
        "summary": {
            "registered_cases": len(rows),
            "registry_status": dict(
                sorted(Counter(row["registry_status"] for row in rows).items())
            ),
            "physical_evidence_gates_pass": evidence["coverage"]["evidence_pass"],
            "registered_missing_ctest_anchors": missed,
            "unregistered_backlog": len(backlog),
            "ctest_inventory_size": len(registered) if registered is not None else None,
            "provided_junit_test_results": len(junit),
            "ctest_junit_pass": sum(s == "PASS" for s in junit.values()),
            "ctest_junit_fail_or_ambiguous": sum(
                s in ("FAIL", "SKIPPED", "DUPLICATE") for s in junit.values()
            ),
            "by_domain": by_domain,
        },
        "cases": rows,
        "unregistered_backlog": backlog,
        "warnings": [
            "Legacy registry PASS is historical: not a qualification on the provided source.",
            "CTest PASS proves only the executed test's claims; it does not certify a CFD model.",
            "This tracker never promotes physical status. Check evidence gate, exact source/build correspondence and independent validation manually.",
            "Reference-only workflows do not prove that CFDX solver cases have executed.",
        ],
    }
    return board, evidence


def markdown_table_cell(value: Any) -> str:
    text = "".join(
        char for char in str(value) if unicodedata.category(char) not in _BAD_CATEGORIES
    )
    text = text.replace("\r", " ").replace("\n", " ")
    return (
        text.replace("\\", "\\\\")
        .replace("|", "\\|")
        .replace("`", "\\`")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
    )


def _validate_previous(previous: dict) -> dict[str, dict]:
    _exact_dict(previous, "previous portfolio report")
    cases = _exact_list(previous.get("cases"), "previous portfolio cases")
    by_id: dict[str, dict] = {}
    for row in cases:
        _exact_dict(row, "previous portfolio case")
        ident = _clean_text(row.get("id"), "previous portfolio case id")
        if ident in by_id:
            raise PortfolioError("previous portfolio case IDs duplicated")
        for key in (
            "registry_status",
            "contract_status",
            "campaign_status",
            "physical_evidence_status",
        ):
            if key in row:
                _clean_text(row[key], "previous portfolio status")
        by_id[ident] = row
    return by_id


def markdown_report(report: dict, previous: dict | None = None) -> str:
    summary = report["summary"]
    src = report["provenance"]
    out = [
        "# CFDX — Qualification simultanée : tableau de bord",
        "",
        f"Généré : {report['generated_at_utc']}.",
        (
            f"Source archive SHA-256 : `{src['source_archive_sha256'] or 'NON FOURNIE'}`. "
            "Correspondance binaire/source : **non attestée**."
        ),
        f"Révision source déclarée : `{markdown_table_cell(src['declared_source_revision'] or 'NON FOURNIE')}`.",
        "",
        (
            f"**{summary['registered_cases']} cas enregistrés ; {summary['unregistered_backlog']} "
            "campagnes supplémentaires à inscrire.** "
            f"Preuves physiques vérifiables dans le dossier fourni : **{summary['physical_evidence_gates_pass']}/{summary['registered_cases']}**. "
            f"Manifest CTest : **{summary['ctest_inventory_size'] if summary['ctest_inventory_size'] is not None else 'non fourni'}** tests, "
            f"JUnit importés : **{summary['provided_junit_test_results']}**."
        ),
        "",
        (
            "> `PASS` de la colonne registre = historique. `PASS` de test = résultat JUnit. "
            "Les deux sont indépendants de `EVIDENCE_GATES_PASS`, et ce dernier n'est pas une certification scientifique automatique."
        ),
        "",
        "## Vue par domaine",
        "",
        "| Domaine | Cas | PASS registre historique | Contrats tous exécutés PASS | Campagnes tous exécutées PASS | Preuves physiques |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for dom, row in summary["by_domain"].items():
        out.append(
            f"| {markdown_table_cell(dom)} | {row['cases']} | {row['registry_legacy_pass']} | "
            f"{row['contract_run_pass']} | {row['campaign_run_pass']} | {row['evidence_gates_pass']} |"
        )
    out += [
        "",
        "## Suivi détaillé des 25 cas",
        "",
        "| Cas | Domaine | Registre | Contrats CTest | Campagne CFDX CTest | Preuve physique | Prochaine action |",
        "|---|---|---|---|---|---|---|",
    ]
    for row in report["cases"]:
        out.append(
            "| "
            + " | ".join(
                markdown_table_cell(v)
                for v in (
                    f"`{row['id']}`",
                    row["domain_group"],
                    row["registry_status"],
                    row["contract_status"],
                    row["campaign_status"],
                    row["physical_evidence_status"],
                    row["next_action"],
                )
            )
            + " |"
        )
    out += ["", "## Tests réellement fournis / non exécutés", ""]
    for row in report["cases"]:
        line = [f"- **`{row['id']}`** :"]
        line.append(
            "contrats "
            + (
                ", ".join(
                    f"`{markdown_table_cell(n)}`={s}"
                    for n, s in row["contracts"].items()
                )
                or "aucun"
            )
        )
        line.append(
            "campagnes "
            + (
                ", ".join(
                    f"`{markdown_table_cell(n)}`={s}"
                    for n, s in row["campaigns"].items()
                )
                or "aucune"
            )
        )
        if row["reference_workflows"]:
            line.append(
                "workflows référence uniquement "
                + ", ".join(
                    f"`{markdown_table_cell(w)}`" for w in row["reference_workflows"]
                )
            )
        out.append(" ".join(line))
    out += [
        "",
        "## Campagnes à créer / déclarer dans le registre",
        "",
        "| Proposition | Tests déjà présents | Manque |",
        "|---|---|---|",
    ]
    for row in report["unregistered_backlog"]:
        out.append(
            f"| `{markdown_table_cell(row['id'])}` | {row['checks_status']} | {markdown_table_cell(row['reason'])} |"
        )
    missed = summary["registered_missing_ctest_anchors"]
    out += [
        "",
        "## Contrat de suivi et de promotion",
        "",
        f"- Ancrages CTest déclarés, absents ou désactivés : **{len(missed)}**"
        + (
            f" ({', '.join(markdown_table_cell(name) for name in missed)})"
            if missed
            else ""
        )
        + ".",
        "- Le dossier `qualification_evidence/<CAS>/` doit contenir des preuves réelles d'au moins trois maillages, la configuration, le binaire, le journal, la référence et les oracles hashés.",
        "- Chaque campagne en échec ou non exécutée reste visible : jamais de `PASS` par absence de résultat ni par héritage de la CI.",
        "- La comparaison aux références physiques et les bilans massiques/momentum/énergie/rayonnement sont obligatoires selon le cas.",
        "- Relancer le même tableau après chaque groupe de campagnes sur le même état du code; les tests de référence seuls ne changent pas les preuves du solveur.",
    ]
    if previous is not None:
        prev = _validate_previous(previous)
        out += ["", "## Changements depuis le précédent bilan", ""]
        changed = []
        for cur in report["cases"]:
            before = prev.get(cur["id"])
            if before is None:
                changed.append(f"- `{cur['id']}` : nouveau cas")
                continue
            for key in (
                "registry_status",
                "contract_status",
                "campaign_status",
                "physical_evidence_status",
            ):
                if before.get(key) != cur.get(key):
                    changed.append(
                        f"- `{cur['id']}` {key}: `{markdown_table_cell(before.get(key))}` → `{markdown_table_cell(cur.get(key))}`"
                    )
        out += (
            changed
            if changed
            else ["Aucun changement de statut mesuré entre ces deux bilans."]
        )
    out += ["", "*Document de suivi, non certificat de validation physique.*", ""]
    return "\n".join(out)


def atomic_write(path: Path, payload: str) -> None:
    _clean_path_text(path, "output path")
    if type(payload) is not str:
        raise PortfolioError("invalid output payload")
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=path.parent, prefix=path.name + ".", suffix=".tmp"
    )
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        os.chmod(tmp, 0o644)
        os.replace(tmp, path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def _csv_cell(value: Any) -> str:
    text = _clean_text(value, "CSV cell")
    # A spreadsheet must never execute a tracker cell as a formula.
    if text.lstrip()[:1] in ("=", "+", "-", "@"):
        return "'" + text
    return text


def _csv_payload(rows: list[dict]) -> str:
    if type(rows) is not list or len(rows) > MAX_COLLECTION:
        raise PortfolioError("invalid CSV rows")
    buffer = io.StringIO(newline="")
    writer = csv.writer(buffer)
    writer.writerow(
        (
            "case_id",
            "domain",
            "registry_status",
            "contract_status",
            "campaign_status",
            "physical_evidence_status",
            "next_action",
        )
    )
    for row in rows:
        _exact_dict(row, "CSV row")
        writer.writerow(
            [
                _csv_cell(row[key])
                for key in (
                    "id",
                    "domain_group",
                    "registry_status",
                    "contract_status",
                    "campaign_status",
                    "physical_evidence_status",
                    "next_action",
                )
            ]
        )
    return buffer.getvalue()


def write_csv(path: Path, rows: list[dict]) -> None:
    atomic_write(path, _csv_payload(rows))


def _remove_stale_reports(out: Path) -> None:
    for name in REPORT_FILES:
        candidate = out / name
        try:
            if candidate.is_symlink() or candidate.is_file():
                candidate.unlink()
        except OSError:
            pass


def _safe_error(exc: BaseException) -> str:
    text = "".join(
        char for char in str(exc) if unicodedata.category(char) not in _BAD_CATEGORIES
    )
    return text[:500] or type(exc).__name__


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registry", type=Path, default=REGISTRY)
    parser.add_argument("--links", type=Path, default=LINKS)
    parser.add_argument(
        "--ctest-manifest", type=Path, help="ctest --show-only=json-v1 output"
    )
    parser.add_argument(
        "--junit",
        type=Path,
        action="append",
        default=[],
        help="actual CTest JUnit XML; can repeat",
    )
    parser.add_argument(
        "--evidence-dir", type=Path, default=ROOT / "qualification_evidence"
    )
    parser.add_argument(
        "--source-archive", type=Path, help="optional immutable source ZIP, sha256 only"
    )
    parser.add_argument(
        "--source-revision",
        default=os.environ.get("GITHUB_SHA"),
        help="declared source commit (not proof of binary/source matching)",
    )
    parser.add_argument(
        "--previous-report", type=Path, help="previous board JSON for progress diff"
    )
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--strict-links",
        action="store_true",
        help="fail only on missing CTest anchor names",
    )
    parser.add_argument(
        "--require-evidence",
        action="store_true",
        help="fail if any registered case lacks independent physical evidence",
    )
    args = parser.parse_args(argv)
    out = args.output_dir
    outputs_checked = False
    try:
        _clean_path_text(out, "output directory")
        inputs = [args.registry, args.links, *args.junit]
        for optional in (
            args.ctest_manifest,
            args.previous_report,
            args.source_archive,
        ):
            if optional is not None:
                inputs.append(optional)
        resolved_outputs = {(out / name).resolve() for name in REPORT_FILES}
        if resolved_outputs & {path.resolve() for path in inputs}:
            raise PortfolioError("output directory would overwrite an input file")
        evidence_resolved = args.evidence_dir.resolve()
        out_resolved = out.resolve()
        if (
            out_resolved == evidence_resolved
            or evidence_resolved in out_resolved.parents
        ):
            raise PortfolioError("output directory is inside the evidence directory")
        summary_path = os.environ.get("GITHUB_STEP_SUMMARY")
        if summary_path:
            _clean_text(summary_path, "step summary path")
            if Path(summary_path).resolve() in resolved_outputs | {
                path.resolve() for path in inputs
            }:
                raise PortfolioError("step summary would overwrite an input or report")
        outputs_checked = True
        if args.strict_links and args.ctest_manifest is None:
            raise PortfolioError("--strict-links requires a CTest manifest")
        registry, mapping = read_json(args.registry), read_json(args.links)
        registered = read_manifest(args.ctest_manifest)
        junit = read_junits(args.junit)
        previous = (
            read_json(args.previous_report, max_bytes=MAX_MANIFEST_BYTES)
            if args.previous_report is not None
            else None
        )
        if previous is not None:
            if previous.get("schema") != SCHEMA:
                raise PortfolioError("incompatible previous portfolio report")
            _validate_previous(previous)
        report, physical = make_portfolio(
            registry,
            mapping,
            registered,
            junit,
            args.evidence_dir,
            args.source_archive,
            args.source_revision,
        )
        md = markdown_report(report, previous)
        payloads = {
            "qualification_portfolio.json": json.dumps(
                report, indent=2, ensure_ascii=False, allow_nan=False
            )
            + "\n",
            "physical_evidence_gate.json": json.dumps(
                physical, indent=2, ensure_ascii=False, allow_nan=False
            )
            + "\n",
            "qualification_portfolio.md": md,
            "qualification_portfolio.csv": _csv_payload(report["cases"]),
        }
        for name in REPORT_FILES:
            atomic_write(out / name, payloads[name])
        if summary_path:
            flags = (
                os.O_WRONLY | os.O_APPEND | os.O_CREAT | getattr(os, "O_NONBLOCK", 0)
            )
            fd = os.open(summary_path, flags, 0o644)
            try:
                if not stat.S_ISREG(os.fstat(fd).st_mode):
                    raise PortfolioError("step summary is not a regular file")
                os.write(
                    fd,
                    (md.split("## Tests réellement fournis")[0] + "\n").encode("utf-8"),
                )
            finally:
                os.close(fd)
        print(
            f"CFDX_PORTFOLIO: {report['summary']['registered_cases']} registered, "
            f"{report['summary']['unregistered_backlog']} backlog, "
            f"{report['summary']['physical_evidence_gates_pass']} physical evidence passes, "
            f"{len(report['summary']['registered_missing_ctest_anchors'])} missing CTest anchors; "
            f"report={out / 'qualification_portfolio.md'}"
        )
        if args.strict_links and report["summary"]["registered_missing_ctest_anchors"]:
            return 2
        if args.require_evidence and not physical["all_evidence_gates_pass"]:
            return 2
        return 0
    except (
        OSError,
        ValueError,
        TypeError,
        KeyError,
        ET.ParseError,
        RecursionError,
    ) as exc:
        if outputs_checked:
            # A failed run must not leave a stale board for an always() upload.
            _remove_stale_reports(out)
        print(f"CFDX_PORTFOLIO: INPUT_ERROR {_safe_error(exc)}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
