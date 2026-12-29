#!/usr/bin/env python3
"""Validate the machine-readable numerical-method audits for #461.

Handles both audit schemas: the package-level maturity audit (``packages``,
keyed by N1-N17) and the finer-grained requirement matrix (``requirements``,
keyed by ``package_id``). Exactly one schema per file: a file declaring both
must not let one shadow the other. Every evidence entry must name a regular
file inside the repository: an audit whose evidence cannot be opened does not
document maturity, it only asserts it, which is exactly what rule R001
forbids. Inputs are read as bounded strict-JSON snapshots and every failure
is reported without echoing unvalidated values.
"""

from __future__ import annotations

import json
import os
import stat
import sys
import unicodedata
from pathlib import Path
from typing import Any

ALLOWED = {
    "planned",
    "missing",
    "partial",
    "implemented",
    "verified",
    "validated",
    "qualified",
}
PROMOTED = {"verified", "validated", "qualified"}
EXPECTED_IDS = {f"N{i}" for i in range(1, 18)}
PACKAGE_KEYS = {"id", "name", "status", "evidence", "gaps"}
PACKAGE_OPTIONAL_KEYS = {"merged_prs"}
REQUIREMENT_KEYS = {"package_id", "requirement", "status", "evidence"}
REQUIREMENT_OPTIONAL_KEYS = {"note", "scope"}
PACKAGES_TOP_KEYS = {
    "schema_version",
    "issue",
    "generated_for",
    "status_semantics",
    "packages",
    "rules",
}
REQUIREMENTS_TOP_KEYS = {"schema_version", "issue", "semantics", "requirements"}
REPO_ROOT = Path(__file__).resolve().parents[1]
MAX_AUDIT_BYTES = 1024 * 1024
MAX_FIELD_CHARACTERS = 8192
MAX_JSON_DEPTH = 32
MAX_JSON_NODES = 100_000
_BAD_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


class AuditError(ValueError):
    """The audit input cannot be read as a bounded strict JSON object."""


def _is_clean(value: Any) -> bool:
    if type(value) is not str or not value.strip():
        return False
    if value != value.strip() or len(value) > MAX_FIELD_CHARACTERS:
        return False
    try:
        value.encode("utf-8")
    except UnicodeEncodeError:
        return False
    return not any(unicodedata.category(char) in _BAD_CATEGORIES for char in value)


def _read_audit(path: Path) -> dict[str, Any]:
    """Read one regular file as a bounded snapshot, never blocking on a FIFO."""
    if not _is_clean(str(path)):
        raise AuditError("invalid audit path")
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise AuditError("cannot open audit file") from exc
    try:
        before = os.fstat(fd)
        if not stat.S_ISREG(before.st_mode) or before.st_size > MAX_AUDIT_BYTES:
            raise AuditError("invalid audit file")
        chunks: list[bytes] = []
        remaining = MAX_AUDIT_BYTES + 1
        while remaining > 0:
            chunk = os.read(fd, min(1024 * 1024, remaining))
            if not chunk:
                break
            chunks.append(chunk)
            remaining -= len(chunk)
        payload = b"".join(chunks)
        after = os.fstat(fd)
        signature = lambda info: (
            info.st_dev,
            info.st_ino,
            info.st_size,
            info.st_mtime_ns,
        )
        if len(payload) > MAX_AUDIT_BYTES or signature(before) != signature(after):
            raise AuditError("audit file changed during reading")
    finally:
        os.close(fd)

    def reject_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        obj: dict[str, Any] = {}
        for key, item in pairs:
            if key in obj:
                raise AuditError("duplicated JSON key")
            obj[key] = item
        return obj

    def reject_constant(_name: str) -> Any:
        raise AuditError("non-standard JSON constant")

    try:
        data = json.loads(
            payload.decode("utf-8"),
            object_pairs_hook=reject_duplicates,
            parse_constant=reject_constant,
        )
    except AuditError:
        raise
    except (UnicodeDecodeError, json.JSONDecodeError, RecursionError) as exc:
        raise AuditError("invalid audit JSON") from exc
    if type(data) is not dict:
        raise AuditError("audit must be a JSON object")
    nodes = 0
    stack: list[tuple[Any, int]] = [(data, 0)]
    while stack:
        node, depth = stack.pop()
        nodes += 1
        if nodes > MAX_JSON_NODES or depth > MAX_JSON_DEPTH:
            raise AuditError("audit JSON is too large or too deeply nested")
        if type(node) is dict:
            stack.extend((item, depth + 1) for item in node.values())
        elif type(node) is list:
            stack.extend((item, depth + 1) for item in node)
    return data


def _check_evidence(label: str, evidence: Any, failures: list[str]) -> None:
    if type(evidence) is not list:
        failures.append(f"{label}: evidence must be a list")
        return
    seen: set[str] = set()
    for entry in evidence:
        if not _is_clean(entry):
            failures.append(f"{label}: evidence entries must be clean paths")
            continue
        if entry in seen:
            failures.append(f"{label}: duplicate evidence entry")
            continue
        seen.add(entry)
        parts = entry.split("/")
        if (
            entry.startswith("/")
            or "\\" in entry
            or any(part in ("", ".", "..") for part in parts)
        ):
            failures.append(
                f"{label}: evidence must be a repository-relative file path"
            )
            continue
        resolved = (REPO_ROOT / entry).resolve()
        if not resolved.is_relative_to(REPO_ROOT) or not resolved.is_file():
            failures.append(
                f"dangling evidence: {label} cites {entry}, "
                "which is not a file in the repository"
            )


def _check_status(label: str, item: dict[str, Any], failures: list[str]) -> None:
    status = item["status"]
    if type(status) is not str or status not in ALLOWED:
        failures.append(f"{label}: invalid status")
        return
    evidence = item["evidence"]
    if status in PROMOTED and type(evidence) is list and not evidence:
        failures.append(f"{label}: promoted status requires evidence")


def _validate_packages(data: dict[str, Any]) -> list[str]:
    failures: list[str] = []
    if set(data) != PACKAGES_TOP_KEYS:
        failures.append("packages audit top-level keys do not match the contract")
    if not _is_clean(data.get("generated_for")):
        failures.append("invalid generated_for")
    semantics = data.get("status_semantics")
    if (
        type(semantics) is not dict
        or set(semantics) != ALLOWED
        or not all(_is_clean(value) for value in semantics.values())
    ):
        failures.append("status_semantics must describe every status")
    rules = data.get("rules")
    if type(rules) is not list or not rules:
        failures.append("rules must be a non-empty list")
    else:
        rule_ids: set[str] = set()
        for index, rule in enumerate(rules):
            if (
                type(rule) is not dict
                or set(rule) != {"id", "rule"}
                or not _is_clean(rule.get("id"))
                or not _is_clean(rule.get("rule"))
            ):
                failures.append(f"rule[{index}]: invalid rule entry")
                continue
            if rule["id"] in rule_ids:
                failures.append(f"rule[{index}]: duplicate rule id")
            rule_ids.add(rule["id"])

    packages = data.get("packages")
    if type(packages) is not list or not packages:
        failures.append("packages must be a non-empty list")
        return failures
    ids: set[str] = set()
    for index, item in enumerate(packages):
        label = f"package[{index}]"
        if (
            type(item) is not dict
            or not PACKAGE_KEYS <= set(item)
            or set(item) - PACKAGE_KEYS - PACKAGE_OPTIONAL_KEYS
        ):
            failures.append(f"{label}: package keys do not match the contract")
            continue
        ident = item["id"]
        if type(ident) is not str or ident not in EXPECTED_IDS:
            failures.append(f"{label}: package id outside N1-N17")
            continue
        label = ident
        if ident in ids:
            failures.append(f"{label}: duplicate package id")
        ids.add(ident)
        if not _is_clean(item["name"]):
            failures.append(f"{label}: invalid name")
        gaps = item["gaps"]
        if (
            type(gaps) is not list
            or not all(_is_clean(gap) for gap in gaps)
            or len(set(gaps)) != len(gaps)
        ):
            failures.append(f"{label}: gaps must be unique clean strings")
        if "merged_prs" in item:
            merged = item["merged_prs"]
            if (
                type(merged) is not list
                or not merged
                or not all(type(pr) is int and pr > 0 for pr in merged)
                or len(set(merged)) != len(merged)
            ):
                failures.append(f"{label}: merged_prs must be unique positive integers")
        _check_status(label, item, failures)
        _check_evidence(label, item["evidence"], failures)
    if ids != EXPECTED_IDS:
        failures.append("packages must declare N1-N17 exactly")
    return failures


def _validate_requirements(data: dict[str, Any]) -> list[str]:
    failures: list[str] = []
    if set(data) != REQUIREMENTS_TOP_KEYS:
        failures.append("requirements audit top-level keys do not match the contract")
    if not _is_clean(data.get("semantics")):
        failures.append("invalid semantics")

    requirements = data.get("requirements")
    if type(requirements) is not list or not requirements:
        failures.append("requirements must be a non-empty list")
        return failures
    seen: set[tuple[str, str]] = set()
    for index, item in enumerate(requirements):
        label = f"requirement[{index}]"
        if (
            type(item) is not dict
            or not REQUIREMENT_KEYS <= set(item)
            or set(item) - REQUIREMENT_KEYS - REQUIREMENT_OPTIONAL_KEYS
        ):
            failures.append(f"{label}: requirement keys do not match the contract")
            continue
        package_id = item["package_id"]
        if type(package_id) is not str or package_id not in EXPECTED_IDS:
            failures.append(f"{label}: package_id outside N1-N17")
            continue
        if not _is_clean(item["requirement"]):
            failures.append(f"{label}: invalid requirement text")
            continue
        label = f"{package_id}/{item['requirement']}"
        key = (package_id, item["requirement"])
        if key in seen:
            failures.append(f"{label}: duplicate requirement")
        seen.add(key)
        for optional in REQUIREMENT_OPTIONAL_KEYS & set(item):
            if not _is_clean(item[optional]):
                failures.append(f"{label}: invalid {optional} text")
        _check_status(label, item, failures)
        _check_evidence(label, item["evidence"], failures)
    return failures


def validate(data: dict[str, Any]) -> tuple[list[str], str]:
    """Return (failures, summary); exactly one schema per file."""
    failures: list[str] = []
    if data.get("schema_version") != "1.0":
        failures.append("invalid schema_version")
    issue = data.get("issue")
    if type(issue) is not int or issue != 461:
        failures.append("audit issue must be 461")
    has_packages = "packages" in data
    has_requirements = "requirements" in data
    if has_packages == has_requirements:
        failures.append(
            "audit must declare exactly one of 'packages' or 'requirements'"
        )
        return failures, ""
    if has_packages:
        failures.extend(_validate_packages(data))
        items, noun = data.get("packages"), "packages"
    else:
        failures.extend(_validate_requirements(data))
        items, noun = data.get("requirements"), "requirements"
    if failures or type(items) is not list:
        return failures, ""
    counts = {s: sum(x["status"] == s for x in items) for s in sorted(ALLOWED)}
    return failures, f"  {len(items)} {noun}, status counts: {counts}"


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print(
            "usage: validate_numerical_maturity_audit.py AUDIT.json [AUDIT.json ...]",
            file=sys.stderr,
        )
        return 2
    failed = False
    for arg in argv[1:]:
        try:
            data = _read_audit(Path(arg))
        except AuditError as exc:
            label = arg if _is_clean(arg) else "<invalid path>"
            print(f"{label}: {exc}", file=sys.stderr)
            failed = True
            continue
        failures, summary = validate(data)
        if failures:
            for failure in failures:
                print(f"{arg}: {failure}", file=sys.stderr)
            failed = True
            continue
        print(f"validating #461 audit: {arg}")
        print(summary)
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
