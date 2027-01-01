"""Validate the machine-readable N14 reference-code comparison matrix.

The matrix is a traceability claim: every record compares one CFDX method
against all five reference codes, cites benchmark evidence that must be a
regular file inside the repository, and never claims parity. A validator
that accepts an empty reference set, a directory or an absolute path as
evidence, or a qualified status without the gates below it would let the
matrix assert comparisons it does not document. The input is therefore
read as a bounded strict-JSON snapshot and every failure is reported
without echoing unvalidated values.
"""

from __future__ import annotations

import json
import os
import stat
import sys
import unicodedata
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
MATRIX = ROOT / "docs/validation/N14_REFERENCE_CODE_MATRIX.json"
CATEGORIES = {
    "same_mathematical_method",
    "similar_method",
    "different_method_same_purpose",
    "unavailable_in_cfdx",
}
STATUSES = {
    "planned",
    "missing",
    "partial",
    "implemented",
    "verified",
    "validated",
    "qualified",
}
STATUS_RANK = {
    "planned": 0,
    "missing": 0,
    "partial": 1,
    "implemented": 2,
    "verified": 3,
    "validated": 4,
    "qualified": 5,
}
PROMOTED = {"verified", "validated", "qualified"}
EXPECTED_REFERENCES = {"openfoam", "su2", "fluent", "cfx", "starccm"}
EVIDENCE_CLASSES = {
    "official_documentation",
    "official_source",
    "publication",
    "cfdx_executable",
    "not_available",
}
COMPARISON_FIELDS = [
    "cfdx_method",
    "reference_method",
    "mathematical_formulation",
    "mesh_assumptions",
    "implementation_status",
    "verification_status",
    "validation_status",
    "qualification_status",
    "comparison_category",
    "known_differences",
    "benchmark_evidence",
    "source_evidence",
    "parity_claim",
]
TOP_KEYS = {
    "schema_version",
    "issue",
    "package",
    "title",
    "status",
    "status_semantics",
    "comparison_categories",
    "reference_codes",
    "comparison_fields",
    "parity_claim_policy",
    "records",
    "unavailable_reference_capabilities",
    "source_dossiers",
    "benchmark_cross_reference",
}
RECORD_KEYS = {
    "id",
    "family",
    "cfdx_method",
    "mesh_assumptions",
    "implementation_status",
    "verification_status",
    "validation_status",
    "qualification_status",
    "references",
    "mathematical_formulation",
    "known_differences",
    "benchmark_evidence",
    "parity_claim",
}
STATUS_FIELDS = (
    "implementation_status",
    "verification_status",
    "validation_status",
    "qualification_status",
)
MAX_MATRIX_BYTES = 1024 * 1024
MAX_FIELD_CHARACTERS = 8192
MAX_JSON_DEPTH = 32
MAX_JSON_NODES = 100_000
_BAD_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


class MatrixError(ValueError):
    """The matrix cannot be read as a bounded strict JSON object."""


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


def _read_matrix(path: Path) -> dict[str, Any]:
    """Read one regular file as a bounded snapshot, never blocking on a FIFO."""
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise MatrixError("cannot open N14 matrix") from exc
    try:
        before = os.fstat(fd)
        if not stat.S_ISREG(before.st_mode) or before.st_size > MAX_MATRIX_BYTES:
            raise MatrixError("invalid N14 matrix file")
        chunks: list[bytes] = []
        remaining = MAX_MATRIX_BYTES + 1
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
        if len(payload) > MAX_MATRIX_BYTES or signature(before) != signature(after):
            raise MatrixError("N14 matrix changed during reading")
    finally:
        os.close(fd)

    def reject_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        obj: dict[str, Any] = {}
        for key, item in pairs:
            if key in obj:
                raise MatrixError("duplicated JSON key")
            obj[key] = item
        return obj

    def reject_constant(_name: str) -> Any:
        raise MatrixError("non-standard JSON constant")

    try:
        data = json.loads(
            payload.decode("utf-8"),
            object_pairs_hook=reject_duplicates,
            parse_constant=reject_constant,
        )
    except MatrixError:
        raise
    except (UnicodeDecodeError, json.JSONDecodeError, RecursionError) as exc:
        raise MatrixError("invalid N14 matrix JSON") from exc
    if type(data) is not dict:
        raise MatrixError("N14 matrix must be a JSON object")
    nodes = 0
    stack: list[tuple[Any, int]] = [(data, 0)]
    while stack:
        node, depth = stack.pop()
        nodes += 1
        if nodes > MAX_JSON_NODES or depth > MAX_JSON_DEPTH:
            raise MatrixError("N14 matrix JSON is too large or too deeply nested")
        if type(node) is dict:
            stack.extend((item, depth + 1) for item in node.values())
        elif type(node) is list:
            stack.extend((item, depth + 1) for item in node)
    return data


def _check_repo_file(label: str, value: Any, failures: list[str]) -> bool:
    """A cited path must name a regular file inside the repository."""
    if not _is_clean(value):
        failures.append(f"{label}: path must be a clean string")
        return False
    parts = value.split("/")
    if (
        value.startswith("/")
        or "\\" in value
        or any(part in ("", ".", "..") for part in parts)
    ):
        failures.append(f"{label}: path must be repository-relative")
        return False
    resolved = (ROOT / value).resolve()
    if not resolved.is_relative_to(ROOT) or not resolved.is_file():
        failures.append(f"{label}: cited path is not a file in the repository")
        return False
    return True


def _check_text_list(
    label: str, value: Any, failures: list[str], *, allow_empty: bool = False
) -> bool:
    if (
        type(value) is not list
        or (not value and not allow_empty)
        or not all(_is_clean(item) for item in value)
        or len(set(value)) != len(value)
    ):
        failures.append(f"{label}: must be a list of unique clean strings")
        return False
    return True


def _validate_reference_codes(data: dict[str, Any], failures: list[str]) -> dict:
    """Return {reference id: declared evidence classes} for valid entries."""
    declared: dict[str, set] = {}
    codes = data.get("reference_codes")
    if type(codes) is not list or not codes:
        failures.append("reference_codes must be a non-empty list")
        return declared
    for index, item in enumerate(codes):
        label = f"reference_code[{index}]"
        if type(item) is not dict or set(item) != {"id", "name", "evidence_classes"}:
            failures.append(f"{label}: keys do not match the contract")
            continue
        ref_id = item["id"]
        if type(ref_id) is not str or ref_id not in EXPECTED_REFERENCES:
            failures.append(f"{label}: unknown reference code")
            continue
        label = ref_id
        if ref_id in declared:
            failures.append(f"{label}: duplicate reference code")
        if not _is_clean(item["name"]):
            failures.append(f"{label}: invalid name")
        classes = item["evidence_classes"]
        if _check_text_list(f"{label} evidence_classes", classes, failures):
            if not set(classes) <= EVIDENCE_CLASSES:
                failures.append(f"{label}: unknown evidence class")
            declared[ref_id] = set(classes)
    if set(declared) != EXPECTED_REFERENCES:
        failures.append("reference_codes must declare the five reference codes")
    return declared


def _validate_record(
    index: int, record: Any, declared: dict, failures: list[str]
) -> str | None:
    label = f"record[{index}]"
    if type(record) is not dict or set(record) != RECORD_KEYS:
        failures.append(f"{label}: keys do not match the contract")
        return None
    record_id = record["id"]
    if not _is_clean(record_id):
        failures.append(f"{label}: invalid id")
        return None
    label = record_id
    for field in ("family", "cfdx_method", "mathematical_formulation"):
        if not _is_clean(record[field]):
            failures.append(f"{label}: invalid {field}")
    _check_text_list(f"{label} mesh_assumptions", record["mesh_assumptions"], failures)
    _check_text_list(
        f"{label} known_differences", record["known_differences"], failures
    )
    ranks: dict[str, int] = {}
    for field in STATUS_FIELDS:
        status = record[field]
        if type(status) is not str or status not in STATUSES:
            failures.append(f"{label}: invalid {field}")
        else:
            ranks[field] = STATUS_RANK[status]
    if len(ranks) == len(STATUS_FIELDS):
        if ranks["verification_status"] >= 3 and ranks["implementation_status"] < 2:
            failures.append(f"{label}: verified without an implementation")
        if ranks["validation_status"] >= 4 and (
            ranks["implementation_status"] < 2 or ranks["verification_status"] < 3
        ):
            failures.append(f"{label}: validated without verification")
        if ranks["qualification_status"] >= 5 and (
            ranks["implementation_status"] < 2
            or ranks["verification_status"] < 3
            or ranks["validation_status"] < 4
        ):
            failures.append(f"{label}: qualified without all gates satisfied")
    if record["parity_claim"] is not False:
        failures.append(f"{label}: N14 parity_claim must remain false")
    evidence = record["benchmark_evidence"]
    if type(evidence) is not list or len(set(map(str, evidence))) != len(evidence):
        failures.append(
            f"{label}: benchmark_evidence must be a list without duplicates"
        )
    else:
        for entry in evidence:
            _check_repo_file(f"{label} benchmark_evidence", entry, failures)
        promoted = any(
            type(record[field]) is str and record[field] in PROMOTED
            for field in STATUS_FIELDS
        )
        if promoted and not evidence:
            failures.append(f"{label}: promoted status requires benchmark evidence")
    references = record["references"]
    if type(references) is not dict or set(references) != EXPECTED_REFERENCES:
        failures.append(f"{label}: references must cover the five reference codes")
        return record_id
    for ref_id in sorted(EXPECTED_REFERENCES):
        ref = references[ref_id]
        ref_label = f"{label}/{ref_id}"
        if type(ref) is not dict or set(ref) != {
            "method",
            "category",
            "source_evidence",
        }:
            failures.append(f"{ref_label}: keys do not match the contract")
            continue
        if not _is_clean(ref["method"]):
            failures.append(f"{ref_label}: invalid method")
        category = ref["category"]
        if type(category) is not str or category not in CATEGORIES - {
            "unavailable_in_cfdx"
        }:
            failures.append(f"{ref_label}: invalid comparison category")
        source = ref["source_evidence"]
        if _check_text_list(f"{ref_label} source_evidence", source, failures):
            if not set(source) <= EVIDENCE_CLASSES:
                failures.append(f"{ref_label}: unknown evidence class")
            elif ref_id in declared and not set(source) <= declared[ref_id]:
                failures.append(
                    f"{ref_label}: source evidence not declared for this code"
                )
    return record_id


def validate(data: dict[str, Any]) -> list[str]:
    failures: list[str] = []
    if set(data) != TOP_KEYS:
        failures.append("top-level keys do not match the contract")
    if data.get("schema_version") != "1.0":
        failures.append("invalid schema_version")
    issue = data.get("issue")
    if type(issue) is not int or issue != 461:
        failures.append("N14 matrix issue must be 461")
    if data.get("package") != "N14":
        failures.append("N14 matrix package must be N14")
    for field in ("title", "parity_claim_policy"):
        if not _is_clean(data.get(field)):
            failures.append(f"invalid {field}")
    status = data.get("status")
    if type(status) is not str or status not in STATUSES:
        failures.append("invalid status")
    semantics = data.get("status_semantics")
    if (
        type(semantics) is not dict
        or set(semantics)
        != {"implementation", "verification", "validation", "qualification"}
        or not all(_is_clean(value) for value in semantics.values())
    ):
        failures.append("status_semantics must describe the four status axes")
    categories = data.get("comparison_categories")
    if (
        type(categories) is not list
        or len(categories) != len(CATEGORIES)
        or not all(type(item) is str for item in categories)
        or set(categories) != CATEGORIES
    ):
        failures.append("comparison_categories do not match the N14 contract")
    if data.get("comparison_fields") != COMPARISON_FIELDS:
        failures.append("comparison_fields do not match the N14 contract")
    _check_repo_file(
        "benchmark_cross_reference", data.get("benchmark_cross_reference"), failures
    )
    declared = _validate_reference_codes(data, failures)
    dossiers = data.get("source_dossiers")
    if type(dossiers) is not dict or set(dossiers) != EXPECTED_REFERENCES:
        failures.append("source_dossiers must cover the five reference codes")
    else:
        seen: set[str] = set()
        for ref_id in sorted(EXPECTED_REFERENCES):
            path = dossiers[ref_id]
            if type(path) is str:
                if path in seen:
                    failures.append(f"{ref_id}: duplicate source dossier")
                seen.add(path)
            _check_repo_file(f"{ref_id} source_dossier", path, failures)
    records = data.get("records")
    if type(records) is not list or not records:
        failures.append("records must be a non-empty list")
    else:
        ids: set[str] = set()
        for index, record in enumerate(records):
            record_id = _validate_record(index, record, declared, failures)
            if record_id is not None:
                if record_id in ids:
                    failures.append(f"{record_id}: duplicate record id")
                ids.add(record_id)
    unavailable = data.get("unavailable_reference_capabilities")
    if type(unavailable) is not list:
        failures.append("unavailable_reference_capabilities must be a list")
    else:
        seen_pairs: set[tuple[str, str]] = set()
        for index, item in enumerate(unavailable):
            label = f"unavailable[{index}]"
            if type(item) is not dict or set(item) != {
                "reference",
                "capability",
                "category",
            }:
                failures.append(f"{label}: keys do not match the contract")
                continue
            if item["category"] != "unavailable_in_cfdx":
                failures.append(f"{label}: wrong category")
            reference = item["reference"]
            if type(reference) is not str or reference not in EXPECTED_REFERENCES:
                failures.append(f"{label}: unknown reference")
                continue
            if not _is_clean(item["capability"]):
                failures.append(f"{label}: invalid capability")
                continue
            pair = (reference, item["capability"])
            if pair in seen_pairs:
                failures.append(f"{label}: duplicate unavailable capability")
            seen_pairs.add(pair)
    return failures


def main(argv: list[str]) -> int:
    if len(argv) != 1:
        print("usage: validate_n14_reference_matrix.py", file=sys.stderr)
        return 2
    try:
        data = _read_matrix(MATRIX)
    except MatrixError as exc:
        print(f"N14 matrix: {exc}", file=sys.stderr)
        return 1
    failures = validate(data)
    if failures:
        for failure in failures:
            print(f"N14 matrix: {failure}", file=sys.stderr)
        return 1
    print(
        f"N14 matrix OK: {len(data['records'])} method records, "
        f"{len(data['unavailable_reference_capabilities'])} unavailable capabilities"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
