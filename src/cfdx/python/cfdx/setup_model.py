"""Headless setup contracts consumed by CLI, TUI and GUI.

The objects in this module describe user-editable values without introducing a
second numerical model. Numerical ownership stays with the C++ mesh/field and
physics implementations.
"""

from __future__ import annotations

import math
import unicodedata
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

_MAX_TEXT = 4096
_MAX_MESSAGE = 16384
_MAX_CHOICES = 1024
_MAX_INDEX = 2**63 - 1


def _is_clean_text(value: object, *, allow_newlines: bool = False) -> bool:
    if not isinstance(value, str):
        return False
    for char in value:
        if allow_newlines and char in "\n\r\t":
            continue
        if unicodedata.category(char) in {"Cc", "Cf", "Cs"}:
            return False
    return True


def _require_text(
    value: object,
    field: str,
    *,
    max_length: int = _MAX_TEXT,
    allow_empty: bool = False,
    allow_newlines: bool = False,
    allow_whitespace: bool = True,
) -> str:
    if not _is_clean_text(value, allow_newlines=allow_newlines):
        raise ValueError(f"{field} must be clean text")
    assert isinstance(value, str)
    if len(value) > max_length:
        raise ValueError(f"{field} is too long")
    if not allow_empty and not value.strip():
        raise ValueError(f"{field} must not be empty")
    if not allow_whitespace and any(char.isspace() for char in value):
        raise ValueError(f"{field} must not contain whitespace")
    return value


def _value_matches_kind(value: Any, kind: ParameterType) -> bool:
    if kind is ParameterType.BOOL:
        return isinstance(value, bool)
    if kind is ParameterType.INTEGER:
        return (
            isinstance(value, int)
            and not isinstance(value, bool)
            and abs(value) <= _MAX_INDEX
        )
    if kind is ParameterType.REAL:
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            return False
        try:
            return math.isfinite(float(value))
        except OverflowError:
            return False
    # STRING and CHOICE
    return _is_clean_text(value) and len(value) <= _MAX_TEXT


def _validate_choices(
    name: str, kind: ParameterType, choices: object
) -> tuple[Any, ...]:
    if not isinstance(choices, tuple):
        raise ValueError(f"{name}: choices must be a tuple")  # noqa: TRY004
    if len(choices) > _MAX_CHOICES:
        raise ValueError(f"{name}: too many choices")
    seen: list[tuple[type, Any]] = []
    for choice in choices:
        if not _value_matches_kind(choice, kind):
            raise ValueError(f"{name}: choice {choice!r} does not match {kind.value}")
        marker = (type(choice), choice)
        if marker in seen:
            raise ValueError(f"{name}: duplicate choice {choice!r}")
        seen.append(marker)
    return choices


@dataclass(frozen=True)
class Parameter:
    """A typed user-facing parameter contract.

    Construction validates the contract metadata (name, kind, unit, choices,
    validator, impact) so a malformed contract can never masquerade as a
    typed parameter; :meth:`validate` validates the carried value.
    """

    name: str
    value: Any
    kind: ParameterType
    unit: str | None = None
    choices: tuple[Any, ...] = ()
    validator: Validator | None = None
    impact: ChangeImpact = ChangeImpact.HOT

    def __post_init__(self) -> None:
        _require_text(
            self.name, "parameter name", max_length=256, allow_whitespace=False
        )
        if not isinstance(self.kind, ParameterType):
            raise ValueError(f"{self.name}: kind must be a ParameterType")  # noqa: TRY004
        if self.unit is not None:
            _require_text(self.unit, f"{self.name} unit", max_length=256)
        _validate_choices(self.name, self.kind, self.choices)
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
        if self.choices:
            if self.kind is ParameterType.REAL:
                supported = any(
                    float(choice) == float(self.value) for choice in self.choices
                )
            else:
                supported = (type(self.value), self.value) in [
                    (type(choice), choice) for choice in self.choices
                ]
            if not supported:
                raise ValueError(f"{self.name}: unsupported value {self.value!r}")
        if self.validator is not None:
            message = self.validator(self.value)
            if message is not None:
                if (
                    not _is_clean_text(message, allow_newlines=True)
                    or len(message) > _MAX_MESSAGE
                    or not message.strip()
                ):
                    raise ValueError(
                        f"{self.name}: validator returned an invalid message"
                    )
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
            raise ValueError("mesh selection index must be a non-negative integer")
        try:
            index = self.index.__index__()
        except Exception:  # noqa: BLE001 -- a hostile __index__ must not leak
            raise ValueError(
                "mesh selection index must be a non-negative integer"
            ) from None
        if (
            not isinstance(index, int)
            or isinstance(index, bool)
            or not 0 <= index <= _MAX_INDEX
        ):
            raise ValueError("mesh selection index must be a non-negative integer")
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
        _require_text(
            self.code, "diagnostic code", max_length=256, allow_whitespace=False
        )
        _require_text(
            self.message,
            "diagnostic message",
            max_length=_MAX_MESSAGE,
            allow_newlines=True,
        )
        _require_text(self.path, "diagnostic path", allow_empty=True)
        _require_text(
            self.domain,
            "diagnostic domain",
            max_length=256,
            allow_whitespace=False,
        )
        _require_text(
            self.source,
            "diagnostic source",
            max_length=256,
            allow_whitespace=False,
        )
        if self.affected_object is not None:
            _require_text(self.affected_object, "diagnostic affected_object")
        if self.remediation is not None:
            _require_text(
                self.remediation,
                "diagnostic remediation",
                max_length=_MAX_MESSAGE,
                allow_newlines=True,
            )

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
