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
import importlib.util
import io
import json
import math
import os
import re
import stat
import sys
import tempfile
import unicodedata
import xml.etree.ElementTree as ET
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]


def _load_evidence_gate() -> Any:
    """Load the verifier beside this script, never through ``sys.path``.

    A same-named module earlier on ``sys.path`` (or a missing ``scripts/``
    entry when this file is imported by path) must not decide which
    physical-evidence verifier runs.
    """
    path = Path(__file__).resolve().parent / "qualification_evidence_gate.py"
    spec = importlib.util.spec_from_file_location(
        "cfdx_qualification_evidence_gate", path
    )
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load physical-evidence verifier: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


evidence_gate = _load_evidence_gate()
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
MAX_OUTPUT_BYTES = 64 * 1024 * 1024
_BAD_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})
_TEST_STATES = frozenset(
    {"PASS", "FAIL", "SKIPPED", "DUPLICATE", "NOT_REGISTERED", "DISABLED", "NOT_RUN"}
)
_AGGREGATE_STATES = frozenset(
    {
        "NO_DEDICATED_TEST",
        "AMBIGUOUS",
        "FAIL",
        "NOT_REGISTERED",
        "DISABLED",
        "SKIPPED",
        "PASS",
        "NOT_RUN",
        "PARTIAL",
    }
)
_REGISTRY_STATUSES = frozenset(
    {"PLANNED", "READY", "RUNNING", "DIAGNOSTIC", "PASS", "BLOCKED"}
)
_PHYSICAL_STATES = frozenset({"NOT_QUALIFIED", "EVIDENCE_GATES_PASS"})
_JUNIT_CHILDREN = frozenset(
    {"failure", "error", "skipped", "properties", "system-out", "system-err"}
)
_COUNT_RE = re.compile(r"0|[1-9][0-9]{0,9}")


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
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0) | getattr(os, "O_NOFOLLOW", 0)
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
        if type(node) is str and any(
            unicodedata.category(char) == "Cs" for char in node
        ):
            raise PortfolioError("JSON document contains a lone surrogate")
        if type(node) is dict:
            for key in node:
                if any(unicodedata.category(char) == "Cs" for char in key):
                    raise PortfolioError("JSON document contains a lone surrogate")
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

    def reject_overflow(text: str) -> float:
        value = float(text)
        if not math.isfinite(value):
            raise PortfolioError("non-finite JSON number")
        return value

    def bounded_int(text: str) -> int:
        if len(text.lstrip("-")) > 18:
            raise PortfolioError("JSON integer is too large")
        return int(text)

    try:
        obj = json.loads(
            data.decode("utf-8"),
            object_pairs_hook=reject_duplicates,
            parse_constant=reject_constant,
            parse_float=reject_overflow,
            parse_int=bounded_int,
        )
    except PortfolioError:
        raise
    except (UnicodeDecodeError, ValueError, RecursionError) as exc:
        raise PortfolioError("invalid JSON input") from exc
    if type(obj) is not dict:
        raise PortfolioError("expected a JSON object")
    _check_json_structure(obj)
    return obj


def validate_links(registry: dict, mapping: dict) -> None:
    _exact_dict(registry, "registry")
    _exact_dict(mapping, "case-link catalog")
    if registry.get("schema_version") != "1.0":
        raise PortfolioError("invalid qualification registry schema")
    policy = _exact_dict(registry.get("status_policy"), "registry status policy")
    if set(policy) != _REGISTRY_STATUSES:
        raise PortfolioError("incomplete registry status policy")
    for text in policy.values():
        _clean_text(text, "registry status policy text")
    if set(mapping) != {"schema_version", "purpose", "cases", "unregistered_backlog"}:
        raise PortfolioError("invalid case-link catalog shape")
    _clean_text(mapping.get("purpose"), "case-link catalog purpose")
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
        _clean_text(entry.get("case"), "registry case name")
        if (
            type(entry.get("status")) is not str
            or entry["status"] not in _REGISTRY_STATUSES
        ):
            raise PortfolioError("invalid registry case status")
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
        if set(link) != {
            "contract_tests",
            "campaign_tests",
            "reference_workflows",
            "next_action",
            "domain_group",
        }:
            raise PortfolioError("invalid case mapping shape")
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
        if set(item) != {"id", "domain", "reason", "existing_checks"}:
            raise PortfolioError("invalid backlog item shape")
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
    if doc.get("kind", "ctestInfo") != "ctestInfo":
        raise PortfolioError("unexpected CTest manifest kind")
    version = doc.get("version")
    if version is not None and (
        type(version) is not dict
        or type(version.get("major")) is not int
        or version.get("major") != 1
    ):
        raise PortfolioError("unsupported CTest manifest version")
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


def _junit_case_tags(node: ET.Element) -> set[str]:
    return {child.tag for child in node.iter() if child is not node}


def _validate_junit_counts(suite: ET.Element, cases: list[ET.Element]) -> None:
    """Declared suite counts, when present, must describe the testcases.

    CTest writes tests/failures/disabled/skipped on its single testsuite;
    a truncated or doctored file whose header still declares failures
    must not import as an all-PASS board.
    """
    computed = {
        "tests": len(cases),
        "failures": sum(
            "failure" in _junit_case_tags(node)
            or node.get("status") in ("fail", "failed", "failure")
            for node in cases
        ),
        "errors": sum(
            "error" in _junit_case_tags(node) or node.get("status") == "error"
            for node in cases
        ),
        "skipped": sum(
            "skipped" in _junit_case_tags(node)
            or node.get("status") in ("notrun", "skipped")
            for node in cases
        ),
        "disabled": sum(node.get("status") == "disabled" for node in cases),
    }
    for key, expected in computed.items():
        declared = suite.get(key)
        if declared is None:
            continue
        if not _COUNT_RE.fullmatch(declared) or int(declared) != expected:
            raise PortfolioError(f"JUnit {key} count disagrees with testcases")


def read_junits(paths: list[Path]) -> dict[str, str]:
    if type(paths) is not list or len(paths) > MAX_COLLECTION:
        raise PortfolioError("invalid JUnit file list")
    seen_paths: set[str] = set()
    for path in paths:
        _clean_path_text(path, "JUnit input")
        key = os.path.abspath(path)
        if key in seen_paths:
            raise PortfolioError("same JUnit file supplied twice")
        seen_paths.add(key)
    results: dict[str, str] = {}
    total_cases = 0
    for path in paths:
        data = _read_bounded(path, MAX_JUNIT_BYTES, "JUnit input")
        # A DOCTYPE in UTF-16/32 hides from an ASCII scan behind NUL bytes;
        # CTest writes UTF-8, and XML text never contains a literal NUL.
        if b"<!DOCTYPE" in data or b"\x00" in data:
            raise PortfolioError("JUnit DOCTYPE is not accepted")
        try:
            root = ET.fromstring(data)
        except ET.ParseError as exc:
            raise PortfolioError("invalid JUnit XML") from exc
        if root.tag == "testsuite":
            suites = [root]
        elif root.tag == "testsuites":
            suites = list(root)
            if not suites or any(suite.tag != "testsuite" for suite in suites):
                raise PortfolioError("invalid JUnit XML structure")
        else:
            raise PortfolioError("invalid JUnit XML root")
        nodes: list[ET.Element] = []
        for suite in suites:
            cases = []
            for child in suite:
                if child.tag == "testcase":
                    cases.append(child)
                elif child.tag != "properties":
                    raise PortfolioError("invalid JUnit XML structure")
            _validate_junit_counts(suite, cases)
            nodes.extend(cases)
        if root.tag == "testsuites":
            _validate_junit_counts(root, nodes)
        if not nodes:
            raise PortfolioError("JUnit file has no testcases")
        total_cases += len(nodes)
        if total_cases > MAX_JUNIT_CASES:
            raise PortfolioError("too many JUnit testcases")
        for node in nodes:
            if any(child is not node for child in node.iter("testcase")):
                raise PortfolioError("nested JUnit testcase")
            if any(child.tag not in _JUNIT_CHILDREN for child in node):
                raise PortfolioError("unexpected JUnit testcase child")
            name = _clean_text(node.get("name"), "JUnit testcase name")
            tags = _junit_case_tags(node)
            status = node.get("status")
            if (
                "failure" in tags
                or "error" in tags
                or status in ("fail", "failed", "failure", "error")
            ):
                state = "FAIL"
            elif "skipped" in tags or status in ("notrun", "skipped"):
                state = "SKIPPED"
            elif status == "disabled":
                # Real CTest output: status="disabled", no result child.
                state = "DISABLED"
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
        if type(state) is not str or state not in _TEST_STATES:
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
        if type(state) is not str or state not in _TEST_STATES:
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
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0) | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise PortfolioError("cannot open source archive") from exc
    try:
        before = os.fstat(fd)
        if not stat.S_ISREG(before.st_mode) or before.st_size == 0:
            raise PortfolioError("source archive is not a non-empty regular file")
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
    try:
        evidence_info = evidence_dir.lstat()
    except FileNotFoundError:
        evidence_info = None
    except OSError as exc:
        raise PortfolioError("cannot inspect evidence directory") from exc
    if evidence_info is not None and (
        stat.S_ISLNK(evidence_info.st_mode) or not stat.S_ISDIR(evidence_info.st_mode)
    ):
        raise PortfolioError("evidence directory is not a real directory")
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
                "name": case["case"],
                "registry_status": case["status"],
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
    # Backlog existing_checks claim tests already present in the tree; a
    # renamed or disabled one is the same anchor drift --strict-links
    # exists to catch for registered cases.
    backlog_missed = sorted(
        {
            name
            for row in backlog
            for name, result in row["checks"].items()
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
            "backlog_missing_ctest_anchors": backlog_missed,
            "unregistered_backlog": len(backlog),
            "ctest_inventory_size": len(registered) if registered is not None else None,
            "provided_junit_test_results": len(junit),
            "ctest_junit_pass": sum(s == "PASS" for s in junit.values()),
            "ctest_junit_fail_or_ambiguous": sum(
                s in ("FAIL", "SKIPPED", "DUPLICATE", "DISABLED")
                for s in junit.values()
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
    if type(value) is int:
        text = str(value)
    elif type(value) is str and len(value) <= MAX_TEXT:
        text = value
    else:
        raise PortfolioError("invalid markdown cell")
    text = "".join(
        char for char in text if unicodedata.category(char) not in _BAD_CATEGORIES
    )
    text = text.replace("\r", " ").replace("\n", " ")
    return (
        text.replace("\\", "\\\\")
        .replace("|", "\\|")
        .replace("`", "\\`")
        .replace("[", "\\[")
        .replace("]", "\\]")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
    )


def _validate_previous(previous: dict) -> dict[str, dict]:
    _exact_dict(previous, "previous portfolio report")
    if previous.get("schema") != SCHEMA:
        raise PortfolioError("incompatible previous portfolio report")
    cases = _exact_list(previous.get("cases"), "previous portfolio cases")
    by_id: dict[str, dict] = {}
    for row in cases:
        _exact_dict(row, "previous portfolio case")
        ident = _clean_text(row.get("id"), "previous portfolio case id")
        if ident in by_id:
            raise PortfolioError("previous portfolio case IDs duplicated")
        if (
            type(row.get("registry_status")) is not str
            or row["registry_status"] not in _REGISTRY_STATUSES
        ):
            raise PortfolioError("invalid previous registry status")
        for key in ("contract_status", "campaign_status"):
            if type(row.get(key)) is not str or row[key] not in _AGGREGATE_STATES:
                raise PortfolioError("invalid previous test status")
        if (
            type(row.get("physical_evidence_status")) is not str
            or row["physical_evidence_status"] not in _PHYSICAL_STATES
        ):
            raise PortfolioError("invalid previous physical status")
        by_id[ident] = row
    return by_id


def _validate_report(report: dict) -> None:
    _exact_dict(report, "portfolio report")
    if report.get("schema") != SCHEMA:
        raise PortfolioError("invalid portfolio report schema")
    _clean_text(report.get("generated_at_utc"), "report generation time")
    summary = _exact_dict(report.get("summary"), "portfolio summary")
    provenance = _exact_dict(report.get("provenance"), "portfolio provenance")
    for key in (
        "registered_cases",
        "unregistered_backlog",
        "physical_evidence_gates_pass",
        "provided_junit_test_results",
    ):
        if type(summary.get(key)) is not int or summary[key] < 0:
            raise PortfolioError("invalid portfolio summary count")
    inventory = summary.get("ctest_inventory_size")
    if inventory is not None and (type(inventory) is not int or inventory < 0):
        raise PortfolioError("invalid portfolio inventory size")
    _clean_name_list(
        summary.get("registered_missing_ctest_anchors"), "missing CTest anchors"
    )
    if "backlog_missing_ctest_anchors" in summary:
        _clean_name_list(
            summary["backlog_missing_ctest_anchors"], "missing backlog anchors"
        )
    by_domain = _exact_dict(summary.get("by_domain"), "portfolio domain summary")
    for domain, row in by_domain.items():
        _clean_text(domain, "portfolio domain")
        _exact_dict(row, "portfolio domain row")
        for key in (
            "cases",
            "registry_legacy_pass",
            "contract_run_pass",
            "campaign_run_pass",
            "evidence_gates_pass",
        ):
            if type(row.get(key)) is not int or row[key] < 0:
                raise PortfolioError("invalid portfolio domain count")
    for key in ("source_archive_sha256", "declared_source_revision"):
        if provenance.get(key) is not None:
            _clean_text(provenance[key], "portfolio provenance")
    for row in _exact_list(report.get("cases"), "portfolio cases"):
        _exact_dict(row, "portfolio case")
        for key in (
            "id",
            "domain_group",
            "registry_status",
            "contract_status",
            "campaign_status",
            "physical_evidence_status",
            "next_action",
        ):
            _clean_text(row.get(key), "portfolio case field")
        for key in ("contracts", "campaigns"):
            states = _exact_dict(row.get(key), "portfolio test states")
            for name, state in states.items():
                _clean_text(name, "portfolio test name")
                if type(state) is not str or state not in _TEST_STATES:
                    raise PortfolioError("invalid portfolio test state")
        _clean_name_list(row.get("reference_workflows"), "reference workflows")
    for row in _exact_list(report.get("unregistered_backlog"), "portfolio backlog"):
        _exact_dict(row, "portfolio backlog row")
        for key in ("id", "checks_status", "reason"):
            _clean_text(row.get(key), "portfolio backlog field")


def markdown_report(report: dict, previous: dict | None = None) -> str:
    _validate_report(report)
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
        f"- Ancrages backlog déclarés présents, absents ou désactivés : **{len(summary.get('backlog_missing_ctest_anchors') or [])}**"
        + (
            " ("
            + ", ".join(
                markdown_table_cell(name)
                for name in summary["backlog_missing_ctest_anchors"]
            )
            + ")"
            if summary.get("backlog_missing_ctest_anchors")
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
        current_ids = {cur["id"] for cur in report["cases"]}
        for ident in sorted(set(prev) - current_ids):
            changed.append(f"- `{markdown_table_cell(ident)}` : cas retiré")
        out += (
            changed
            if changed
            else ["Aucun changement de statut mesuré entre ces deux bilans."]
        )
    out += ["", "*Document de suivi, non certificat de validation physique.*", ""]
    return "\n".join(out)


def _check_no_symlink_ancestry(path: Path, context: str) -> None:
    """Refuse an existing symlink anywhere in the named ancestry.

    Reports must land in the directory the caller named, not wherever a
    planted link points; a not-yet-existing suffix is created below the
    deepest existing real directory.
    """
    absolute = path.absolute()
    existing = absolute
    while not existing.exists() and not existing.is_symlink():
        if existing.parent == existing:
            break
        existing = existing.parent
    probe = existing
    while True:
        if probe.is_symlink():
            raise PortfolioError(f"{context} traverses a symlink")
        if probe.parent == probe:
            break
        probe = probe.parent
    if existing.exists() and not existing.is_dir():
        raise PortfolioError(f"{context} is not a directory")


def atomic_write(path: Path, payload: str) -> None:
    _clean_path_text(path, "output path")
    if type(payload) is not str:
        raise PortfolioError("invalid output payload")
    try:
        data = payload.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise PortfolioError("invalid output payload") from exc
    if len(data) > MAX_OUTPUT_BYTES:
        raise PortfolioError("output payload is too large")
    _check_no_symlink_ancestry(path.parent, "output directory")
    try:
        info = path.lstat()
    except FileNotFoundError:
        info = None
    if info is not None and (
        stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode)
    ):
        raise PortfolioError("output path is not a regular file")
    path.parent.mkdir(parents=True, exist_ok=True)
    _check_no_symlink_ancestry(path.parent, "output directory")
    fd, tmp_name = tempfile.mkstemp(
        dir=path.parent, prefix=path.name + ".", suffix=".tmp"
    )
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "wb") as stream:
            stream.write(data)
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
                _csv_cell(row.get(key))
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


def _remove_stale_reports(out: Path) -> list[str]:
    """Remove stale boards; return names that could not be removed.

    A directory planted under a report name is not recursively deleted,
    but it must be named in the error instead of silently riding along
    in an always() artifact upload.
    """
    remaining: list[str] = []
    for name in REPORT_FILES:
        candidate = out / name
        try:
            info = candidate.lstat()
        except FileNotFoundError:
            continue
        except OSError:
            remaining.append(name)
            continue
        if stat.S_ISDIR(info.st_mode):
            remaining.append(name)
            continue
        try:
            candidate.unlink()
        except OSError:
            remaining.append(name)
    return remaining


def _safe_error(exc: BaseException) -> str:
    text = "".join(
        char for char in str(exc) if unicodedata.category(char) not in _BAD_CATEGORIES
    )
    return text[:500] or type(exc).__name__


class _Parser(argparse.ArgumentParser):
    def error(self, message: str) -> None:
        raise PortfolioError(message)


_VALUE_OPTIONS = frozenset(
    {
        "--registry",
        "--links",
        "--ctest-manifest",
        "--junit",
        "--evidence-dir",
        "--source-archive",
        "--source-revision",
        "--previous-report",
        "--output-dir",
    }
)


def _parse_cli(argv: list[str] | None) -> argparse.Namespace:
    if argv is not None and (
        type(argv) is not list or not all(type(item) is str for item in argv)
    ):
        raise PortfolioError("invalid argument list")
    tokens = list(sys.argv[1:] if argv is None else argv)
    seen: set[str] = set()
    for index, token in enumerate(tokens):
        name, separator, value = token.partition("=")
        if not name.startswith("--"):
            continue
        if name in seen and name != "--junit":
            raise PortfolioError(f"duplicate option {name}")
        seen.add(name)
        if name in _VALUE_OPTIONS:
            if separator and not value:
                raise PortfolioError(f"empty value for {name}")
            if not separator and index + 1 < len(tokens) and not tokens[index + 1]:
                raise PortfolioError(f"empty value for {name}")
    parser = _Parser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--registry", default=str(REGISTRY))
    parser.add_argument("--links", default=str(LINKS))
    parser.add_argument("--ctest-manifest", help="ctest --show-only=json-v1 output")
    parser.add_argument(
        "--junit",
        action="append",
        default=[],
        help="actual CTest JUnit XML; can repeat",
    )
    parser.add_argument("--evidence-dir", default=str(ROOT / "qualification_evidence"))
    parser.add_argument(
        "--source-archive", help="optional immutable source ZIP, sha256 only"
    )
    parser.add_argument(
        "--source-revision",
        help="declared source commit (not proof of binary/source matching)",
    )
    parser.add_argument(
        "--previous-report", help="previous board JSON for progress diff"
    )
    parser.add_argument("--output-dir", required=True)
    parser.add_argument(
        "--strict-links",
        action="store_true",
        help="fail on missing registered or backlog CTest anchor names",
    )
    parser.add_argument(
        "--require-evidence",
        action="store_true",
        help="fail if any registered case lacks independent physical evidence",
    )
    args = parser.parse_args(tokens)
    args.registry = Path(args.registry)
    args.links = Path(args.links)
    args.ctest_manifest = (
        Path(args.ctest_manifest) if args.ctest_manifest is not None else None
    )
    args.junit = [Path(path) for path in args.junit]
    args.evidence_dir = Path(args.evidence_dir)
    args.source_archive = (
        Path(args.source_archive) if args.source_archive is not None else None
    )
    args.previous_report = (
        Path(args.previous_report) if args.previous_report is not None else None
    )
    args.output_dir = Path(args.output_dir)
    if args.source_revision is None:
        # An empty GITHUB_SHA in a local shell means "not declared", not a
        # revision to validate; an explicit empty option is rejected above.
        args.source_revision = os.environ.get("GITHUB_SHA") or None
    return args


def main(argv: list[str] | None = None) -> int:
    out: Path | None = None
    outputs_checked = False
    try:
        args = _parse_cli(argv)
        out = args.output_dir
        _clean_path_text(out, "output directory")
        for path, context in (
            (args.registry, "registry"),
            (args.links, "case-link catalog"),
            (args.evidence_dir, "evidence directory"),
        ):
            _clean_path_text(path, context)
        inputs = [args.registry, args.links, *args.junit]
        for optional in (
            args.ctest_manifest,
            args.previous_report,
            args.source_archive,
        ):
            if optional is not None:
                _clean_path_text(optional, "input path")
                inputs.append(optional)
        if args.source_archive is not None and args.source_archive.resolve() in {
            path.resolve() for path in inputs if path is not args.source_archive
        }:
            raise PortfolioError("source archive is also another input file")
        _check_no_symlink_ancestry(out, "output directory")
        resolved_outputs = {(out / name).resolve() for name in REPORT_FILES}
        resolved_inputs = {path.resolve() for path in inputs}
        if resolved_outputs & resolved_inputs:
            raise PortfolioError("output directory would overwrite an input file")
        evidence_resolved = args.evidence_dir.resolve()
        out_resolved = out.resolve()
        if (
            out_resolved == evidence_resolved
            or evidence_resolved in out_resolved.parents
        ):
            raise PortfolioError("output directory is inside the evidence directory")
        summary_path = os.environ.get("GITHUB_STEP_SUMMARY") or None
        if summary_path is not None:
            _clean_text(summary_path, "step summary path")
            summary = Path(summary_path)
            summary_resolved = summary.resolve()
            if summary_resolved in resolved_outputs | resolved_inputs:
                raise PortfolioError("step summary would overwrite an input or report")
            if (
                summary_resolved == evidence_resolved
                or evidence_resolved in summary_resolved.parents
                or summary_resolved == out_resolved
                or out_resolved in summary_resolved.parents
            ):
                raise PortfolioError(
                    "step summary is inside the evidence or output directory"
                )
            try:
                summary_info = summary.lstat()
            except FileNotFoundError:
                summary_info = None
            if summary_info is not None and (
                stat.S_ISLNK(summary_info.st_mode)
                or not stat.S_ISREG(summary_info.st_mode)
            ):
                raise PortfolioError("step summary is not a regular file")
            summary_parent = summary.absolute().parent
            if summary_parent.is_symlink() or not summary_parent.is_dir():
                raise PortfolioError("step summary parent is not a real directory")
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
        # Preflight every target so a planted directory/symlink fails
        # before a partial new board replaces part of the old one.
        for name in REPORT_FILES:
            target = out / name
            try:
                info = target.lstat()
            except FileNotFoundError:
                continue
            if stat.S_ISLNK(info.st_mode) or not stat.S_ISREG(info.st_mode):
                raise PortfolioError(f"report target is not a regular file: {name}")
        for name in REPORT_FILES:
            atomic_write(out / name, payloads[name])
        if summary_path is not None:
            flags = (
                os.O_WRONLY
                | os.O_APPEND
                | os.O_CREAT
                | getattr(os, "O_NONBLOCK", 0)
                | getattr(os, "O_NOFOLLOW", 0)
            )
            fd = os.open(summary_path, flags, 0o644)
            try:
                if not stat.S_ISREG(os.fstat(fd).st_mode):
                    raise PortfolioError("step summary is not a regular file")
                data = (md.split("## Tests réellement fournis")[0] + "\n").encode(
                    "utf-8"
                )
                while data:
                    written = os.write(fd, data)
                    if written <= 0:
                        raise PortfolioError("cannot write step summary")
                    data = data[written:]
            finally:
                os.close(fd)
        missing = len(report["summary"]["registered_missing_ctest_anchors"]) + len(
            report["summary"]["backlog_missing_ctest_anchors"]
        )
        print(
            f"CFDX_PORTFOLIO: {report['summary']['registered_cases']} registered, "
            f"{report['summary']['unregistered_backlog']} backlog, "
            f"{report['summary']['physical_evidence_gates_pass']} physical evidence passes, "
            f"{missing} missing CTest anchors; "
            f"report={out / 'qualification_portfolio.md'}"
        )
        if args.strict_links and missing:
            return 2
        if args.require_evidence and not physical["all_evidence_gates_pass"]:
            return 2
        return 0
    except SystemExit as exc:  # --help
        return int(exc.code or 0)
    except (
        OSError,
        ValueError,
        TypeError,
        KeyError,
        ET.ParseError,
        RecursionError,
    ) as exc:
        message = _safe_error(exc)
        if outputs_checked and out is not None:
            # A failed run must not leave a stale board for an always() upload.
            remaining = _remove_stale_reports(out)
            if remaining:
                message += f"; stale reports remain: {', '.join(remaining)}"
        print(f"CFDX_PORTFOLIO: INPUT_ERROR {message}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
