"""Validate the CFDX engineering qualification registry.

This is a metadata/contract check, not a numerical validation. Numerical PASS
requires the case executable and its retained calculation evidence.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import stat
import unicodedata
from pathlib import Path
from typing import Any

REQUIRED = {
    "reference",
    "parameters",
    "mesh",
    "boundary_conditions",
    "numerical_schemes",
    "solver_settings",
    "convergence_criteria",
    "conservation_criteria",
    "qoi",
    "reference_value",
    "error",
    "observed_order",
    "runtime",
    "regression_status",
}
STATUSES = {"PLANNED", "READY", "RUNNING", "DIAGNOSTIC", "PASS", "BLOCKED"}
CASE_ID_PATTERN = re.compile(r"[A-Z0-9][A-Z0-9_-]{1,79}\Z")
# Same bounds as the registry reader (cfdx.qualification_center): a registry
# this gate accepts must also be readable by the workbench/portfolio.
MAX_REGISTRY_BYTES = 4 * 1024 * 1024
MAX_REGISTRY_CASES = 5_000
MAX_FIELD_CHARACTERS = 8_192
MAX_JSON_DEPTH = 64
MAX_JSON_NODES = 500_000
_BAD_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


class RegistryError(ValueError):
    """The registry input cannot be read as a bounded strict JSON object."""


def _is_clean(
    value: Any,
    *,
    allow_empty: bool = False,
    multiline: bool = False,
    unpadded: bool = False,
) -> bool:
    if type(value) is not str or len(value) > MAX_FIELD_CHARACTERS:
        return False
    if not allow_empty and not value.strip():
        return False
    if unpadded and value != value.strip():
        return False
    try:
        value.encode("utf-8")
    except UnicodeEncodeError:
        return False
    allowed = {"\t", "\n"} if multiline else set()
    return not any(
        unicodedata.category(char) in _BAD_CATEGORIES and char not in allowed
        for char in value
    )


def _read_registry(path: Path) -> dict[str, Any]:
    """Read one regular file as a bounded snapshot, never blocking on a FIFO."""
    if not _is_clean(str(path), unpadded=True):
        raise RegistryError("invalid registry path")
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise RegistryError("cannot open registry") from exc
    try:
        before = os.fstat(fd)
        if not stat.S_ISREG(before.st_mode) or before.st_size > MAX_REGISTRY_BYTES:
            raise RegistryError("invalid registry file")
        chunks: list[bytes] = []
        remaining = MAX_REGISTRY_BYTES + 1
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
        if len(payload) > MAX_REGISTRY_BYTES or signature(before) != signature(after):
            raise RegistryError("registry changed during reading")
    finally:
        os.close(fd)

    def reject_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        obj: dict[str, Any] = {}
        for key, item in pairs:
            if key in obj:
                raise RegistryError("duplicated JSON key")
            obj[key] = item
        return obj

    def reject_constant(_name: str) -> Any:
        raise RegistryError("non-standard JSON constant")

    try:
        data = json.loads(
            payload.decode("utf-8"),
            object_pairs_hook=reject_duplicates,
            parse_constant=reject_constant,
        )
    except RegistryError:
        raise
    except (UnicodeDecodeError, json.JSONDecodeError, RecursionError) as exc:
        raise RegistryError("invalid registry JSON") from exc
    if type(data) is not dict:
        raise RegistryError("registry must be a JSON object")
    nodes = 0
    stack: list[tuple[Any, int]] = [(data, 0)]
    while stack:
        node, depth = stack.pop()
        nodes += 1
        if nodes > MAX_JSON_NODES or depth > MAX_JSON_DEPTH:
            raise RegistryError("registry JSON is too large or too deeply nested")
        if type(node) is dict:
            stack.extend((item, depth + 1) for item in node.values())
        elif type(node) is list:
            stack.extend((item, depth + 1) for item in node)
    return data


def validate(data: dict[str, Any]) -> list[str]:
    failures: list[str] = []

    if data.get("schema_version") != "1.0":
        failures.append("invalid qualification registry schema_version")
    if not _is_clean(data.get("campaign")):
        failures.append("invalid campaign")
    policy = data.get("status_policy")
    if type(policy) is not dict or set(policy) != STATUSES:
        failures.append("incomplete status_policy")
    elif not all(_is_clean(text) for text in policy.values()):
        failures.append("invalid status_policy text")
    declared = data.get("required_fields")
    if (
        type(declared) is not list
        or len(declared) != len(REQUIRED)
        or not all(_is_clean(field, unpadded=True) for field in declared)
        or set(declared) != REQUIRED
    ):
        failures.append("required_fields does not match the registry contract")

    cases = data.get("cases")
    if type(cases) is not list or not cases or len(cases) > MAX_REGISTRY_CASES:
        failures.append("qualification registry contains no bounded case list")
        return failures

    ids: set[str] = set()
    for index, case in enumerate(cases):
        label = f"case[{index}]"
        if type(case) is not dict:
            failures.append(f"{label}: case must be an object")
            continue
        if not all(_is_clean(key, unpadded=True) for key in case):
            failures.append(f"{label}: invalid field name")
        ident = case.get("id")
        if type(ident) is not str or not CASE_ID_PATTERN.fullmatch(ident):
            failures.append(f"{label}: invalid case id")
        else:
            label = ident
            if ident in ids:
                failures.append(f"{label}: duplicate case id")
            ids.add(ident)
        for field in ("domain", "case"):
            if not _is_clean(case.get(field), unpadded=True):
                failures.append(f"{label}: invalid {field}")
        status = case.get("status")
        if type(status) is not str or status not in STATUSES:
            failures.append(f"{label}: invalid status")

        missing = sorted(REQUIRED - set(case))
        if missing:
            failures.append(f"{label}: missing fields: {', '.join(missing)}")
        for field in sorted(REQUIRED & set(case)):
            if not _is_clean(case[field]):
                failures.append(f"{label}: invalid required field '{field}'")
        for field, value in case.items():
            if field not in REQUIRED | {"id", "domain", "case", "status"} and not (
                _is_clean(value, allow_empty=True, multiline=True)
            ):
                failures.append(f"{label}: invalid extra field")

        if status == "PASS":
            declaration = case.get("regression_status")
            if type(declaration) is not str or (
                "PASS" not in declaration and "regression" not in declaration.lower()
            ):
                failures.append(
                    f"{label}: PASS case lacks regression evidence declaration"
                )
    return failures


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "registry",
        nargs="?",
        default="docs/validation/CFDX_QUALIFICATION_REGISTRY.json",
    )
    args = parser.parse_args()

    try:
        data = _read_registry(Path(args.registry))
    except RegistryError as exc:
        print("CFDX_QUALIFICATION_REGISTRY: FAIL")
        print(f"  - {exc}")
        return 1

    failures = validate(data)
    if failures:
        print("CFDX_QUALIFICATION_REGISTRY: FAIL")
        for failure in failures:
            print(f"  - {failure}")
        return 1

    cases = data["cases"]
    print(
        "CFDX_QUALIFICATION_REGISTRY: PASS "
        f"cases={len(cases)} "
        f"required_fields={len(REQUIRED)}"
    )
    for case in cases:
        print(
            f"QUALIFICATION_CASE id={case['id']} "
            f"domain={case['domain']} status={case['status']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
