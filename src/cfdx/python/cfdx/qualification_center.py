"""Read-only qualification registry contract for the CFDX Workbench.

The registry is a *declaration* of engineering progress, not proof that a
particular solver checkout has passed a validation campaign.  This module
never promotes a case to PASS or changes a scientific acceptance threshold.
It is Qt-free and can be used by CI, CLI and the desktop application.
"""

from __future__ import annotations

import json
import os
import re
from dataclasses import dataclass
from pathlib import Path

REGISTRY_FILENAME = "CFDX_QUALIFICATION_REGISTRY.json"
REGISTRY_RELATIVE_PATH = Path("docs/validation") / REGISTRY_FILENAME
MAX_REGISTRY_BYTES = 4 * 1024 * 1024
MAX_REGISTRY_CASES = 5_000
MAX_FIELD_CHARACTERS = 8_192
SUPPORTED_SCHEMA_VERSION = "1.0"
CASE_ID_PATTERN = re.compile(r"[A-Z0-9][A-Z0-9_-]{1,79}\Z")
STATUSES = ("PLANNED", "READY", "RUNNING", "DIAGNOSTIC", "PASS", "BLOCKED")


@dataclass(frozen=True, slots=True)
class QualificationCase:
    id: str
    domain: str
    name: str
    status: str
    details: tuple[tuple[str, str], ...]

    def __post_init__(self) -> None:
        _bounded_string(self.id, "case id")
        if not CASE_ID_PATTERN.fullmatch(self.id):
            raise ValueError(f"invalid qualification case id: {self.id!r}")
        _bounded_string(self.domain, "case domain")
        _bounded_string(self.name, "case name")
        if self.status not in STATUSES:
            raise ValueError(f"unsupported qualification status: {self.status!r}")
        if not isinstance(self.details, tuple):
            raise ValueError("case details must be a tuple of name/value pairs")  # noqa: TRY004
        seen: set[str] = set()
        for pair in self.details:
            if not isinstance(pair, tuple) or len(pair) != 2:
                raise ValueError("case details must be name/value pairs")
            key, value = pair
            _bounded_string(key, "case detail name")
            if key != key.strip():
                raise ValueError("case detail name must not be padded")
            if key in seen:
                raise ValueError(f"duplicate case detail name: {key!r}")
            seen.add(key)
            _bounded_string(
                value, f"case detail {key}", allow_empty=True, multiline=True
            )

    def matches(self, query: str = "", *, domain: str = "", status: str = "") -> bool:
        if not all(isinstance(value, str) for value in (query, domain, status)):
            raise TypeError("qualification filters must be strings")
        if domain and self.domain != domain:
            return False
        if status and self.status != status:
            return False
        needle = query.casefold().strip()
        return not needle or any(
            needle in value.casefold()
            for value in (self.id, self.domain, self.name, self.status)
        )


@dataclass(frozen=True, slots=True)
class QualificationRegistry:
    source: Path
    campaign: str
    cases: tuple[QualificationCase, ...]
    policy: tuple[tuple[str, str], ...]
    source_signature: tuple[int, int, int, int]

    def __post_init__(self) -> None:
        object.__setattr__(self, "source", _validated_path(self.source, "source"))
        _bounded_string(self.campaign, "campaign")
        if not isinstance(self.cases, tuple) or len(self.cases) > MAX_REGISTRY_CASES:
            raise ValueError("registry cases must be a bounded tuple")
        seen: set[str] = set()
        for case in self.cases:
            if not isinstance(case, QualificationCase):
                raise ValueError("registry cases must be QualificationCase values")  # noqa: TRY004
            if case.id in seen:
                raise ValueError(f"duplicate qualification case id: {case.id!r}")
            seen.add(case.id)
        if not isinstance(self.policy, tuple):
            raise ValueError("registry policy must be a tuple of status/text pairs")  # noqa: TRY004
        policy: dict[str, str] = {}
        for pair in self.policy:
            if not isinstance(pair, tuple) or len(pair) != 2:
                raise ValueError("registry policy must be status/text pairs")
            status, text = pair
            if status in policy:
                raise ValueError(f"duplicate status policy: {status!r}")
            policy[status] = _bounded_string(text, f"status_policy.{status}")
        if set(policy) != set(STATUSES):
            raise ValueError("qualification registry has incomplete status policy")
        object.__setattr__(
            self, "policy", tuple((status, policy[status]) for status in STATUSES)
        )
        signature = self.source_signature
        if (
            not isinstance(signature, tuple)
            or len(signature) != 4
            or any(
                isinstance(value, bool) or not isinstance(value, int) or value < 0
                for value in signature
            )
        ):
            raise ValueError("registry source signature must be four nonnegative ints")

    def filter(
        self, query: str = "", *, domain: str = "", status: str = ""
    ) -> tuple[QualificationCase, ...]:
        return tuple(
            case
            for case in self.cases
            if case.matches(query, domain=domain, status=status)
        )

    def counts(self) -> dict[str, int]:
        return {
            status: sum(case.status == status for case in self.cases)
            for status in STATUSES
        }

    def policy_for(self, status: str) -> str:
        if status not in STATUSES:
            raise ValueError(f"unsupported qualification status: {status!r}")
        return dict(self.policy)[status]


def _unique_json_keys(pairs: list[tuple[str, object]]) -> dict[str, object]:
    """Reject ambiguous duplicate JSON keys rather than trusting the last one."""
    result: dict[str, object] = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key!r}")
        result[key] = value
    return result


def _reject_json_constant(value: str):
    raise ValueError(f"non-finite JSON constant: {value}")


def _bounded_string(
    value: object,
    label: str,
    *,
    allow_empty: bool = False,
    multiline: bool = False,
) -> str:
    if not isinstance(value, str) or len(value) > MAX_FIELD_CHARACTERS:
        raise ValueError(f"{label} must be a bounded string")
    if not allow_empty and not value.strip():
        raise ValueError(f"{label} must not be empty")
    try:
        value.encode("utf-8")
    except UnicodeEncodeError:
        raise ValueError(f"{label} must be valid UTF-8 text") from None
    allowed_controls = {"\t", "\n"} if multiline else set()
    if any(
        (ord(character) < 0x20 or ord(character) == 0x7F)
        and character not in allowed_controls
        for character in value
    ):
        raise ValueError(f"{label} must not contain control characters")
    return value


def _validated_path(value: object, label: str) -> Path:
    if not isinstance(value, (str, os.PathLike)):
        raise TypeError(f"{label} must be a string or path")
    text = os.fspath(value)
    if not isinstance(text, str) or not text:
        raise TypeError(f"{label} must be a nonempty string path")
    try:
        text.encode("utf-8")
    except UnicodeEncodeError:
        raise ValueError(f"{label} must be valid UTF-8 text") from None
    return Path(text)


def _signature(source: Path) -> tuple[int, int, int, int]:
    stat = source.stat()
    return int(stat.st_dev), int(stat.st_ino), int(stat.st_size), int(stat.st_mtime_ns)


def read_qualification_registry(source: str | Path) -> QualificationRegistry:
    """Parse a bounded registry snapshot without altering its source.

    A changed file is rejected instead of returning a mixed/stale snapshot.
    A declared PASS is *not* evidence of a PASS on the running Git HEAD.
    """
    path = _validated_path(source, "registry source").resolve()
    before = _signature(path)
    if before[2] > MAX_REGISTRY_BYTES:
        raise ValueError("qualification registry exceeds the 4 MiB input limit")
    payload = path.read_bytes()
    if len(payload) != before[2] or _signature(path) != before:
        raise RuntimeError("qualification registry changed during reading")
    try:
        raw = json.loads(
            payload.decode("utf-8"),
            object_pairs_hook=_unique_json_keys,
            parse_constant=_reject_json_constant,
        )
    except RecursionError:
        raise ValueError("qualification registry JSON is nested too deeply") from None
    if (
        not isinstance(raw, dict)
        or raw.get("schema_version") != SUPPORTED_SCHEMA_VERSION
    ):
        raise ValueError("unsupported qualification registry schema version")
    campaign = _bounded_string(raw.get("campaign"), "campaign")
    policies = raw.get("status_policy")
    if not isinstance(policies, dict) or set(policies) != set(STATUSES):
        raise ValueError("qualification registry has incomplete status policy")
    policy = tuple(
        (status, _bounded_string(policies[status], f"status_policy.{status}"))
        for status in STATUSES
    )
    data = raw.get("cases")
    if not isinstance(data, list) or len(data) > MAX_REGISTRY_CASES:
        raise ValueError("invalid qualification registry case list")
    cases: list[QualificationCase] = []
    seen: set[str] = set()
    for index, item in enumerate(data):
        if not isinstance(item, dict):
            raise ValueError(f"case[{index}] must be an object")  # noqa: TRY004
        case_id = _bounded_string(item.get("id"), f"case[{index}].id")
        if not CASE_ID_PATTERN.fullmatch(case_id):
            raise ValueError(f"invalid qualification case id: {case_id!r}")
        if case_id in seen:
            raise ValueError(f"duplicate qualification case id: {case_id!r}")
        seen.add(case_id)
        domain = _bounded_string(item.get("domain"), f"case[{index}].domain")
        name = _bounded_string(item.get("case"), f"case[{index}].case")
        status = _bounded_string(item.get("status"), f"case[{index}].status")
        if status not in STATUSES:
            raise ValueError(
                f"unsupported qualification status for {case_id}: {status}"
            )
        details = tuple(
            (
                _bounded_string(key, f"{case_id} detail name"),
                _bounded_string(
                    value,
                    f"{case_id}.{key}",
                    allow_empty=True,
                    multiline=True,
                ),
            )
            for key, value in item.items()
            if key not in {"id", "domain", "case", "status"}
        )
        cases.append(QualificationCase(case_id, domain, name, status, details))
    return QualificationRegistry(path, campaign, tuple(cases), policy, before)


def discover_qualification_registry(start: str | Path | None = None) -> Path | None:
    """Find the existing repository registry; do not generate a second copy."""
    roots = (
        [_validated_path(start, "registry search start").resolve()]
        if start is not None
        else [Path.cwd().resolve(), Path(__file__).resolve()]
    )
    for root in roots:
        for parent in (root, *root.parents):
            candidate = parent / REGISTRY_RELATIVE_PATH
            if candidate.is_file():
                return candidate
    return None
