"""Headless setup contracts consumed by CLI, TUI and GUI.

The objects in this module describe user-editable values without introducing a
second numerical model. Numerical ownership stays with the C++ mesh/field and
physics implementations.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass
from enum import Enum
from typing import Any


class ChangeImpact(str, Enum):
    HOT = "Hot"
    REQUIRES_RESTART = "RequiresRestart"
    REQUIRES_REBUILD = "RequiresRebuild"


class ParameterType(str, Enum):
    BOOL = "bool"
    INTEGER = "integer"
    REAL = "real"
    STRING = "string"
    CHOICE = "choice"


Validator = Callable[[Any], str | None]

_INT64_MIN = -(2**63)
_INT64_MAX = 2**63 - 1
_UINT64_MAX = 2**64 - 1


def _require_text(
    value: Any,
    field: str,
    *,
    allow_empty: bool = False,
    allow_whitespace: bool = True,
    multiline: bool = False,
) -> str:
    """Return ``value`` if it is clean, JSON-safe text, else raise ValueError."""
    if not isinstance(value, str):
        raise ValueError(f"{field} must be a string")  # noqa: TRY004
    if not allow_empty and not value.strip():
        raise ValueError(f"{field} must not be empty")
    if not allow_whitespace and any(char.isspace() for char in value):
        raise ValueError(f"{field} must not contain whitespace")
    for char in value:
        code = ord(char)
        if multiline and char in "\n\t":
            continue
        if code < 0x20 or 0x7F <= code < 0xA0:
            raise ValueError(f"{field} must not contain control characters")
    try:
        value.encode("utf-8", "strict")
    except UnicodeEncodeError as exc:
        raise ValueError(f"{field} must be valid UTF-8 text") from exc
    return value


def _normalize_choices(choices: Any, field: str = "choices") -> tuple[Any, ...]:
    if isinstance(choices, tuple):
        return choices
    if isinstance(choices, list):
        return tuple(choices)
    raise ValueError(f"{field} must be a tuple of supported values")


def _value_matches_kind(value: Any, kind: ParameterType) -> bool:
    if kind is ParameterType.BOOL:
        return isinstance(value, bool)
    if kind is ParameterType.INTEGER:
        return (
            isinstance(value, int)
            and not isinstance(value, bool)
            and _INT64_MIN <= value <= _INT64_MAX
        )
    if kind is ParameterType.REAL:
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            return False
        try:
            return math.isfinite(float(value))
        except OverflowError:
            return False
    # STRING and CHOICE
    if not isinstance(value, str):
        return False
    try:
        _require_text(value, "value", allow_empty=True)
    except ValueError:
        return False
    return True


@dataclass(frozen=True)
class Parameter:
    """A typed user-facing parameter contract."""

    name: str
    value: Any
    kind: ParameterType
    unit: str | None = None
    choices: tuple[Any, ...] = ()
    validator: Validator | None = None
    impact: ChangeImpact = ChangeImpact.HOT

    def __post_init__(self) -> None:
        _require_text(self.name, "parameter name", allow_whitespace=False)
        if not isinstance(self.kind, ParameterType):
            raise ValueError(f"{self.name}: kind must be a ParameterType")  # noqa: TRY004
        if self.unit is not None:
            _require_text(self.unit, f"{self.name}: unit")
        object.__setattr__(self, "choices", _normalize_choices(self.choices))
        if self.validator is not None and not callable(self.validator):
            raise ValueError(f"{self.name}: validator must be callable")
        if not isinstance(self.impact, ChangeImpact):
            raise ValueError(f"{self.name}: impact must be a ChangeImpact")  # noqa: TRY004

    def validate(self) -> None:
        # Re-check metadata: fields may have been assigned after construction
        # through object.__setattr__ or unpickling.
        self.__post_init__()
        if not _value_matches_kind(self.value, self.kind):
            expected = {
                ParameterType.BOOL: "bool",
                ParameterType.INTEGER: "integer",
                ParameterType.REAL: "finite real",
                ParameterType.STRING: "string",
                ParameterType.CHOICE: "string",
            }[self.kind]
            raise ValueError(f"{self.name}: expected {expected}")
        for choice in self.choices:
            if not _value_matches_kind(choice, self.kind):
                raise ValueError(
                    f"{self.name}: choice {choice!r} does not match {self.kind.value}"
                )
        if self.choices and self.value not in self.choices:
            raise ValueError(f"{self.name}: unsupported value {self.value!r}")
        if self.validator is not None:
            message = self.validator(self.value)
            if message is None:
                return
            if not isinstance(message, str) or not message.strip():
                raise ValueError(f"{self.name}: validator returned an invalid message")
            _require_text(message, f"{self.name}: validator message", multiline=True)
            raise ValueError(f"{self.name}: {message}")


@dataclass(frozen=True)
class MeshSelection:
    """Stable application identity for a mesh object."""

    kind: str
    index: int
    name: str | None = None
    stable_id: str | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.kind, str) or self.kind not in {
            "body",
            "face",
            "edge",
            "region",
            "patch",
            "cell",
        }:
            raise ValueError(f"unsupported mesh selection kind: {self.kind!r}")
        if isinstance(self.index, bool) or not hasattr(self.index, "__index__"):
            raise ValueError("mesh selection index must be an integer")
        index = self.index.__index__()
        if not isinstance(index, int) or isinstance(index, bool):
            raise ValueError("mesh selection index must be an integer")  # noqa: TRY004
        if index < 0 or index > _UINT64_MAX:
            raise ValueError("mesh selection index is out of range")
        object.__setattr__(self, "index", index)
        if self.name is not None:
            _require_text(self.name, "mesh selection name", allow_empty=True)
        if self.stable_id is not None:
            _require_text(
                self.stable_id, "mesh selection stable_id", allow_whitespace=False
            )


@dataclass(frozen=True)
class SetupDiagnostic:
    """Shared diagnostic contract consumed by setup, execution and results."""

    severity: str
    code: str
    message: str
    path: str = ""
    domain: str = "setup"
    source: str = "application"
    affected_object: str | None = None
    remediation: str | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.severity, str) or self.severity not in {
            "info",
            "warning",
            "error",
        }:
            raise ValueError("severity must be info, warning or error")
        _require_text(self.code, "diagnostic code", allow_whitespace=False)
        _require_text(self.message, "diagnostic message", multiline=True)
        _require_text(self.path, "diagnostic path", allow_empty=True)
        _require_text(self.domain, "diagnostic domain", allow_whitespace=False)
        _require_text(self.source, "diagnostic source", allow_whitespace=False)
        if self.affected_object is not None:
            _require_text(self.affected_object, "diagnostic affected_object")
        if self.remediation is not None:
            _require_text(self.remediation, "diagnostic remediation", multiline=True)

    def to_dict(self) -> dict[str, str | None]:
        """Return a JSON-safe diagnostic representation for frontends."""
        return {
            "severity": self.severity,
            "code": self.code,
            "message": self.message,
            "path": self.path,
            "domain": self.domain,
            "source": self.source,
            "affected_object": self.affected_object,
            "remediation": self.remediation,
        }


def typed_parameter(
    name: str,
    value: Any,
    *,
    unit: str | None = None,
    choices: tuple[Any, ...] = (),
    impact: ChangeImpact = ChangeImpact.HOT,
) -> Parameter:
    """Infer the supported user-facing parameter type."""
    if isinstance(value, bool):
        kind = ParameterType.BOOL
    elif isinstance(value, int):
        kind = ParameterType.INTEGER
    elif isinstance(value, float):
        kind = ParameterType.REAL
    elif isinstance(value, str):
        kind = ParameterType.CHOICE if choices else ParameterType.STRING
    else:
        raise TypeError(f"unsupported parameter value type: {type(value).__name__}")
    parameter = Parameter(name, value, kind, unit, choices, None, impact)
    parameter.validate()
    return parameter
