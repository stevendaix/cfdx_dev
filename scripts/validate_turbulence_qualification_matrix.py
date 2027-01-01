"""Validate the canonical 13-model turbulence qualification matrix.

This is a metadata/contract gate: it checks that catalogue identity, model
status and qualification stages stay mutually coherent. It is not evidence
that any model is physically validated.
"""

from __future__ import annotations

import json
import os
import stat
import sys
import unicodedata
from pathlib import Path
from typing import Any

# Canonical catalogue identity (docs/validation/
# TURBULENCE_QUALIFICATION_MATRIX.md): family and wall-distance dependency
# are properties of each model, not free declarations.
CATALOGUE = {
    "LAMINAR": ("LAMINAR", False),
    "KEPSILON": ("RANS", False),
    "RNG_KEPSILON": ("RANS", False),
    "REALIZABLE_KEPSILON": ("RANS", False),
    "KOMEGA": ("RANS", False),
    "SST": ("RANS", True),
    "SPALART_ALLMARAS": ("RANS", True),
    "SMAGORINSKY": ("LES", False),
    "WALE": ("LES", False),
    "DYNAMIC_KEQN": ("LES", False),
    "DES": ("HYBRID", True),
    "DDES": ("HYBRID", True),
    "IDDES": ("HYBRID", True),
}
STAGES = {
    "equations",
    "constants",
    "implementation_audit",
    "term_tests",
    "invariants",
    "analytical_mms",
    "solver_verification",
    "physical_validation",
    "mesh_yplus",
    "conservation_convergence",
    "documentation",
}
STATUSES = {"SOLVER_READY", "COMPONENT_READY", "KERNEL_ONLY", "PLANNED"}
EQUATION_LEVELS = {"no_closure", "implemented", "kernel", "closure_kernel"}
PROMOTION_RULES = {
    "implementation_is_not_verification",
    "verification_is_not_validation",
    "wall_distance_is_not_turbulence_validation",
    "physical_validation_requires_reference_and_real_solver_execution",
    "no_tolerance_relaxation",
    "no_disabled_validation",
    "production_momentum_coupling_required",
}
TOP_LEVEL_KEYS = {
    "schema_version",
    "purpose",
    "authority",
    "models",
    "promotion_rules",
    "production_integration_audit",
}
MODEL_KEYS = {"key", "family", "status", "equation_level", "wall_distance", "stages"}
AUDIT_KEYS = {"status", "evidence", "note"}
MAX_MATRIX_BYTES = 1024 * 1024
MAX_FIELD_CHARACTERS = 8192
MAX_JSON_DEPTH = 32
MAX_JSON_NODES = 100_000
_BAD_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


class MatrixError(ValueError):
    """The matrix input cannot be read as a bounded strict JSON object."""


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
    if not _is_clean(str(path)):
        raise MatrixError("invalid matrix path")
    flags = os.O_RDONLY | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise MatrixError("cannot open matrix") from exc
    try:
        before = os.fstat(fd)
        if not stat.S_ISREG(before.st_mode) or before.st_size > MAX_MATRIX_BYTES:
            raise MatrixError("invalid matrix file")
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
            raise MatrixError("matrix changed during reading")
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
        raise MatrixError("invalid matrix JSON") from exc
    if type(data) is not dict:
        raise MatrixError("matrix must be a JSON object")
    nodes = 0
    stack: list[tuple[Any, int]] = [(data, 0)]
    while stack:
        node, depth = stack.pop()
        nodes += 1
        if nodes > MAX_JSON_NODES or depth > MAX_JSON_DEPTH:
            raise MatrixError("matrix JSON is too large or too deeply nested")
        if type(node) is dict:
            stack.extend((item, depth + 1) for item in node.values())
        elif type(node) is list:
            stack.extend((item, depth + 1) for item in node)
    return data


def validate(data: dict[str, Any]) -> list[str]:
    failures: list[str] = []

    if set(data) != TOP_LEVEL_KEYS:
        failures.append("matrix top-level keys do not match the contract")
    if type(data.get("schema_version")) is not int or data.get("schema_version") != 1:
        failures.append("invalid matrix schema_version")
    for field in ("purpose", "authority"):
        if not _is_clean(data.get(field)):
            failures.append(f"invalid {field}")

    audit = data.get("production_integration_audit")
    audit_status = None
    if type(audit) is not dict or set(audit) != AUDIT_KEYS:
        failures.append("invalid production_integration_audit")
    elif not all(_is_clean(audit[field]) for field in AUDIT_KEYS):
        failures.append("invalid production_integration_audit text")
    else:
        audit_status = audit["status"]

    rules = data.get("promotion_rules")
    if (
        type(rules) is not dict
        or set(rules) != PROMOTION_RULES
        or not all(value is True for value in rules.values())
    ):
        failures.append("promotion rules do not match the contract")

    models = data.get("models")
    if type(models) is not list or len(models) != len(CATALOGUE):
        failures.append("matrix must declare exactly the 13 catalogue models")
        return failures

    seen: set[str] = set()
    for index, model in enumerate(models):
        label = f"model[{index}]"
        if type(model) is not dict or set(model) != MODEL_KEYS:
            failures.append(f"{label}: model keys do not match the contract")
            continue
        key = model["key"]
        if type(key) is not str or key not in CATALOGUE:
            failures.append(f"{label}: unknown catalogue model")
            continue
        label = key
        if key in seen:
            failures.append(f"{label}: duplicate catalogue model")
        seen.add(key)

        expected_family, expected_wall = CATALOGUE[key]
        if model["family"] != expected_family:
            failures.append(f"{label}: family does not match the catalogue")
        if type(model["wall_distance"]) is not bool or (
            model["wall_distance"] is not expected_wall
        ):
            failures.append(f"{label}: wall_distance does not match the catalogue")
        status = model["status"]
        if type(status) is not str or status not in STATUSES:
            failures.append(f"{label}: invalid status")
            continue
        level = model["equation_level"]
        if type(level) is not str or level not in EQUATION_LEVELS:
            failures.append(f"{label}: invalid equation_level")
        elif (key == "LAMINAR") != (level == "no_closure"):
            failures.append(f"{label}: equation_level does not match the model")

        stages = model["stages"]
        if (
            type(stages) is not dict
            or set(stages) != STAGES
            or not all(type(value) is bool for value in stages.values())
        ):
            failures.append(f"{label}: invalid stage map")
            continue

        # Status/stage coherence: SOLVER_READY means the production solver
        # consumes the model, so it cannot be declared without solver
        # verification and coupled conservation; conversely no lesser
        # status may claim solver verification, and only SOLVER_READY may
        # claim physical validation.
        if status == "SOLVER_READY":
            if not stages["solver_verification"]:
                failures.append(
                    f"{label}: solver-ready model lacks solver verification"
                )
            if not stages["conservation_convergence"]:
                failures.append(
                    f"{label}: solver-ready model lacks conservation evidence"
                )
            if key != "LAMINAR" and audit_status == "BLOCKED":
                failures.append(
                    f"{label}: solver-ready while production integration "
                    "audit is BLOCKED"
                )
        else:
            if stages["solver_verification"]:
                failures.append(
                    f"{label}: non-solver-ready model claims solver verification"
                )
            if stages["physical_validation"]:
                failures.append(
                    f"{label}: non-solver-ready model claims physical validation"
                )
        if status in {"COMPONENT_READY", "PLANNED"} and stages["analytical_mms"]:
            failures.append(f"{label}: component/planned model claims transport MMS")
        if status != "SOLVER_READY" and stages["conservation_convergence"]:
            failures.append(
                f"{label}: non-solver-ready model claims coupled conservation"
            )

    if seen != set(CATALOGUE):
        failures.append("matrix does not declare every catalogue model")
    return failures


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print("TURBULENCE_QUALIFICATION_MATRIX: FAIL")
        print("  - expected exactly one matrix path")
        return 1
    try:
        data = _read_matrix(Path(argv[1]))
    except MatrixError as exc:
        print("TURBULENCE_QUALIFICATION_MATRIX: FAIL")
        print(f"  - {exc}")
        return 1

    failures = validate(data)
    if failures:
        print("TURBULENCE_QUALIFICATION_MATRIX: FAIL")
        for failure in failures:
            print(f"  - {failure}")
        return 1

    print(
        "TURBULENCE_QUALIFICATION_MATRIX: PASS "
        f"({len(data['models'])} catalogue models)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
