"""Schema-driven setup contracts shared by GUI, TUI and CLI.

This module contains metadata only. It does not introduce a second CFD model:
the authoritative values remain on Case and existing physics/boundary schemas
remain the source of supported capabilities.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

from .boundary_setup import fields_for_boundary_type
from .case import Case
from .physics_setup import TURBULENCE_MODELS, physics_spec
from .setup_model import (
    ChangeImpact,
    ParameterType,
    _normalize_choices,
    _require_text,
    _value_matches_kind,
)

ValueReader = Callable[[Case], Any]


@dataclass(frozen=True)
class SetupField:
    """Stable metadata for one user-facing setup property."""

    key: str
    label: str
    kind: ParameterType
    reader: ValueReader
    unit: str | None = None
    choices: tuple[Any, ...] = ()
    editable: bool = True
    impact: ChangeImpact = ChangeImpact.HOT

    def __post_init__(self) -> None:
        _require_text(self.key, "setup field key", allow_whitespace=False)
        _require_text(self.label, "setup field label")
        if not isinstance(self.kind, ParameterType):
            raise ValueError(f"{self.key}: kind must be a ParameterType")  # noqa: TRY004
        if not callable(self.reader):
            raise ValueError(f"{self.key}: reader must be callable")  # noqa: TRY004
        if self.unit is not None:
            _require_text(self.unit, f"{self.key}: unit")
        choices = _normalize_choices(self.choices, f"{self.key}: choices")
        for choice in choices:
            if not _value_matches_kind(choice, self.kind):
                raise ValueError(
                    f"{self.key}: choice {choice!r} does not match {self.kind.value}"
                )
        object.__setattr__(self, "choices", choices)
        if not isinstance(self.editable, bool):
            raise ValueError(f"{self.key}: editable must be a bool")  # noqa: TRY004
        if not isinstance(self.impact, ChangeImpact):
            raise ValueError(f"{self.key}: impact must be a ChangeImpact")  # noqa: TRY004

    def value(self, case: Case) -> Any:
        return self.reader(case)


@dataclass(frozen=True)
class SetupDomain:
    """A named group of setup fields exposed by the application contract."""

    key: str
    label: str
    fields: tuple[SetupField, ...]

    def __post_init__(self) -> None:
        _require_text(self.key, "setup domain key", allow_whitespace=False)
        _require_text(self.label, "setup domain label")
        if isinstance(self.fields, list):
            object.__setattr__(self, "fields", tuple(self.fields))
        if not isinstance(self.fields, tuple) or not all(
            isinstance(field, SetupField) for field in self.fields
        ):
            raise ValueError(f"{self.key}: fields must be a tuple of SetupField")
        keys = [field.key for field in self.fields]
        if len(set(keys)) != len(keys):
            raise ValueError(f"{self.key}: duplicate setup field keys")


@dataclass(frozen=True)
class SetupSchema:
    """Immutable schema consumed by generic setup editors."""

    domains: tuple[SetupDomain, ...]

    def __post_init__(self) -> None:
        if isinstance(self.domains, list):
            object.__setattr__(self, "domains", tuple(self.domains))
        if not isinstance(self.domains, tuple) or not all(
            isinstance(domain, SetupDomain) for domain in self.domains
        ):
            raise ValueError("domains must be a tuple of SetupDomain")
        domain_keys = [domain.key for domain in self.domains]
        if len(set(domain_keys)) != len(domain_keys):
            raise ValueError("duplicate setup domain keys")
        field_keys = [field.key for domain in self.domains for field in domain.fields]
        if len(set(field_keys)) != len(field_keys):
            raise ValueError("duplicate setup field keys")

    def domain(self, key: str) -> SetupDomain:
        if not isinstance(key, str):
            raise TypeError("setup domain key must be a string")
        for domain in self.domains:
            if domain.key == key:
                return domain
        raise KeyError(key)

    def field(self, key: str) -> SetupField:
        if not isinstance(key, str):
            raise TypeError("setup field key must be a string")
        for domain in self.domains:
            for field in domain.fields:
                if field.key == key:
                    return field
        raise KeyError(key)


def _physics_fields(case: Case) -> tuple[SetupField, ...]:
    fields: list[SetupField] = []
    physics = case.physics if isinstance(case.physics, dict) else {}
    for spec_key in ("incompressible", "energy", "turbulence"):
        spec = physics_spec(spec_key)
        model = physics.get(spec_key)
        if not isinstance(model, dict) or model.get("enabled", False) is not True:
            continue
        for field in spec.fields:
            key = f"physics.{spec_key}.{field.name}"
            choices = (
                TURBULENCE_MODELS
                if spec_key == "turbulence" and field.kind is ParameterType.CHOICE
                else ()
            )
            fields.append(
                SetupField(
                    key,
                    f"{spec.label}: {field.name.replace('_', ' ').title()}",
                    field.kind,
                    lambda c, sk=spec_key, fn=field.name, default=field.default: (
                        c.physics[sk].get(fn, default)
                        if isinstance(c.physics, dict)
                        and isinstance(c.physics.get(sk), dict)
                        else default
                    ),
                    field.unit,
                    choices,
                    True,
                    ChangeImpact.REQUIRES_RESTART,
                )
            )
    return tuple(fields)


def _boundary_fields(case: Case) -> tuple[SetupField, ...]:
    fields: list[SetupField] = []
    boundaries = case.boundaries if isinstance(case.boundaries, dict) else {}
    for name, boundary in sorted(boundaries.items(), key=lambda item: str(item[0])):
        if not isinstance(boundary, dict):
            continue
        # The field key is dot-separated, so a boundary name that is not
        # clean text without dots cannot be addressed unambiguously.
        try:
            _require_text(name, "boundary name", allow_whitespace=False)
        except ValueError:
            continue
        if "." in name:
            continue
        boundary_type = boundary.get("type")
        if not isinstance(boundary_type, str):
            continue
        try:
            specs = fields_for_boundary_type(boundary_type)
        except KeyError:
            continue
        for spec in specs:
            if spec.name == "type":
                continue
            key = f"boundaries.{name}.{spec.name}"
            fields.append(
                SetupField(
                    key,
                    f"{name}: {spec.name.replace('_', ' ').title()}",
                    spec.kind,
                    lambda c, bn=name, fn=spec.name: (
                        c.boundaries[bn].get(fn)
                        if isinstance(c.boundaries, dict)
                        and isinstance(c.boundaries.get(bn), dict)
                        else None
                    ),
                    spec.unit,
                    (),
                    True,
                    spec.impact,
                )
            )
    return tuple(fields)


def build_setup_schema(case: Case) -> SetupSchema:
    """Build the current schema without copying or mutating case state."""
    if not isinstance(case, Case):
        raise TypeError("case must be a Case")
    numerics = SetupDomain(
        "numerics",
        "Numerics",
        (
            SetupField(
                "numerics.cfl",
                "CFL",
                ParameterType.REAL,
                lambda c: (
                    c.numerics.get("cfl", 1.0) if isinstance(c.numerics, dict) else 1.0
                ),
                impact=ChangeImpact.HOT,
            ),
        ),
    )
    solver = SetupDomain(
        "solver",
        "Solver",
        (
            SetupField(
                "execution.solver",
                "Solver executable",
                ParameterType.STRING,
                lambda c: (
                    c.execution.solver
                    if isinstance(getattr(c.execution, "solver", None), str)
                    else ""
                ),
                impact=ChangeImpact.REQUIRES_RESTART,
            ),
        ),
    )
    return SetupSchema(
        (
            SetupDomain("physics", "Physics", _physics_fields(case)),
            SetupDomain("boundaries", "Boundary conditions", _boundary_fields(case)),
            numerics,
            solver,
        )
    )


def setup_fields_for_selection(
    case: Case, stable_id: str | None
) -> tuple[SetupField, ...]:
    """Resolve a navigation domain to fields of the shared setup schema."""
    if stable_id is None:
        return ()
    if not isinstance(stable_id, str):
        raise TypeError("stable_id must be a string or None")
    return build_setup_schema(case).domain(stable_id).fields
