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


def _exact_text(value: object) -> str | None:
    """Exact ``str`` copy of a string, read through the C slot.

    A subclass may carry hostile ``__iter__``/``strip``/``__eq__``/
    ``__hash__`` hooks; normalizing once at the boundary means every
    later check, lookup and stored field only sees an exact ``str``
    (legitimate subclasses, str enums included, keep their text).
    """
    if not isinstance(value, str):
        return None
    return str.__str__(value)


def _is_clean_text(value: object, *, allow_newlines: bool = False) -> bool:
    exact = _exact_text(value)
    if exact is None:
        return False
    for char in exact:
        if allow_newlines and char in "\n\r\t":
            continue
        if unicodedata.category(char) in {"Cc", "Cf", "Cs"} or char in {
            "\u2028",
            "\u2029",
        }:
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
    exact = _exact_text(value)
    if exact is None or not _is_clean_text(exact, allow_newlines=allow_newlines):
        raise ValueError(f"{field} must be clean text")
    if len(exact) > max_length:
        raise ValueError(f"{field} is too long")
    if not allow_empty and not exact.strip():
        raise ValueError(f"{field} must not be empty")
    if not allow_whitespace and any(char.isspace() for char in exact):
        raise ValueError(f"{field} must not contain whitespace")
    return exact


def _exact_scalar(value: Any) -> Any:
    """Exact bool/int/float/str copy of a scalar, via the C slots.

    Hostile subclass hooks (``__float__``, ``__abs__``, ``__iter__``...)
    never run; legitimate subclasses (numpy float64 included) keep
    their stored value. Non-scalars are returned unchanged so the
    caller's kind check rejects them.
    """
    if isinstance(value, bool):
        return bool(value)
    if isinstance(value, int):
        return int.__int__(value)
    if isinstance(value, float):
        return float.__float__(value)
    exact = _exact_text(value)
    return exact if exact is not None else value


def _value_matches_kind(value: Any, kind: ParameterType) -> bool:
    value = _exact_scalar(value)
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
    # Snapshot through the C slots: a tuple subclass may lie about its
    # length or iteration.
    snapshot = tuple(
        tuple.__getitem__(choices, index) for index in range(tuple.__len__(choices))
    )
    if len(snapshot) > _MAX_CHOICES:
        raise ValueError(f"{name}: too many choices")
    normalized: list[Any] = []
    seen: list[tuple[type, Any]] = []
    for choice in snapshot:
        exact = _exact_scalar(choice)
        if not _value_matches_kind(exact, kind):
            raise ValueError(f"{name}: choice does not match {kind.value}")
        marker = (type(exact), exact)
        if marker in seen:
            raise ValueError(f"{name}: duplicate choice")
        seen.append(marker)
        normalized.append(exact)
    return tuple(normalized)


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
        object.__setattr__(
            self,
            "name",
            _require_text(
                self.name, "parameter name", max_length=256, allow_whitespace=False
            ),
        )
        if not isinstance(self.kind, ParameterType):
            raise ValueError(f"{self.name}: kind must be a ParameterType")  # noqa: TRY004
        if self.unit is not None:
            object.__setattr__(
                self,
                "unit",
                _require_text(self.unit, f"{self.name} unit", max_length=256),
            )
        object.__setattr__(
            self, "choices", _validate_choices(self.name, self.kind, self.choices)
        )
        # Store scalars exact so downstream readers never meet a hostile
        # subclass hook, even before validate() runs; validate() still
        # decides whether the value matches the kind.
        object.__setattr__(self, "value", _exact_scalar(self.value))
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
                raise ValueError(f"{self.name}: unsupported value")
        if self.validator is not None:
            raw_message = self.validator(self.value)
            message = _exact_text(raw_message)
            if raw_message is not None and message is None:
                raise ValueError(f"{self.name}: validator returned an invalid message")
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
        kind = _exact_text(self.kind)
        if kind not in {
            "body",
            "face",
            "edge",
            "region",
            "patch",
            "cell",
        }:
            raise ValueError("unsupported mesh selection kind")
        object.__setattr__(self, "kind", kind)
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
            object.__setattr__(
                self,
                "name",
                _require_text(self.name, "mesh selection name", allow_empty=True),
            )
        if self.stable_id is not None:
            object.__setattr__(
                self,
                "stable_id",
                _require_text(
                    self.stable_id,
                    "mesh selection stable_id",
                    allow_whitespace=False,
                ),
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
        severity = _exact_text(self.severity)
        if severity not in {"info", "warning", "error"}:
            raise ValueError("severity must be info, warning or error")
        object.__setattr__(self, "severity", severity)
        object.__setattr__(
            self,
            "code",
            _require_text(
                self.code, "diagnostic code", max_length=256, allow_whitespace=False
            ),
        )
        object.__setattr__(
            self,
            "message",
            _require_text(
                self.message,
                "diagnostic message",
                max_length=_MAX_MESSAGE,
                allow_newlines=True,
            ),
        )
        object.__setattr__(
            self, "path", _require_text(self.path, "diagnostic path", allow_empty=True)
        )
        object.__setattr__(
            self,
            "domain",
            _require_text(
                self.domain,
                "diagnostic domain",
                max_length=256,
                allow_whitespace=False,
            ),
        )
        object.__setattr__(
            self,
            "source",
            _require_text(
                self.source,
                "diagnostic source",
                max_length=256,
                allow_whitespace=False,
            ),
        )
        if self.affected_object is not None:
            object.__setattr__(
                self,
                "affected_object",
                _require_text(self.affected_object, "diagnostic affected_object"),
            )
        if self.remediation is not None:
            object.__setattr__(
                self,
                "remediation",
                _require_text(
                    self.remediation,
                    "diagnostic remediation",
                    max_length=_MAX_MESSAGE,
                    allow_newlines=True,
                ),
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
