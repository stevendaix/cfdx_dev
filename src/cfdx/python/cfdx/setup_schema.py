"""Schema-driven setup contracts shared by GUI, TUI and CLI.

This module contains metadata only. It does not introduce a second CFD model:
the authoritative values remain on Case and existing physics/boundary schemas
remain the source of supported capabilities.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

from .boundary_editor import condition_for_field
from .boundary_setup import fields_for_boundary_type, fields_for_field
from .case import Case
from .physics_setup import TURBULENCE_MODELS, physics_spec
from .setup_model import (
    ChangeImpact,
    Parameter,
    ParameterType,
    _require_text,
    _validate_choices,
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
        # The key doubles as the Parameter name in value(), whose contract
        # caps names at 256 chars; reject longer keys here instead of
        # exposing a field whose value() can never succeed.
        object.__setattr__(
            self,
            "key",
            _require_text(
                self.key, "setup field key", max_length=256, allow_whitespace=False
            ),
        )
        object.__setattr__(
            self,
            "label",
            _require_text(self.label, "setup field label", max_length=1024),
        )
        if not isinstance(self.kind, ParameterType):
            raise ValueError(f"{self.key}: kind must be a ParameterType")  # noqa: TRY004
        if not callable(self.reader):
            raise ValueError(f"{self.key}: reader must be callable")  # noqa: TRY004
        if self.unit is not None:
            object.__setattr__(
                self,
                "unit",
                _require_text(self.unit, f"{self.key} unit", max_length=256),
            )
        object.__setattr__(
            self, "choices", _validate_choices(self.key, self.kind, self.choices)
        )
        if not isinstance(self.editable, bool):
            raise ValueError(f"{self.key}: editable must be bool")  # noqa: TRY004
        if not isinstance(self.impact, ChangeImpact):
            raise ValueError(f"{self.key}: impact must be a ChangeImpact")  # noqa: TRY004

    def value(self, case: Case) -> Any:
        if not isinstance(case, Case):
            raise ValueError("setup field value requires a Case")  # noqa: TRY004
        result = self.reader(case)
        if result is None:
            # An unset boundary value is a legitimate absence, not a
            # mistyped value.
            return None
        Parameter(self.key, result, self.kind, self.unit, self.choices).validate()
        return result


@dataclass(frozen=True)
class SetupDomain:
    """A named group of setup fields exposed by the application contract."""

    key: str
    label: str
    fields: tuple[SetupField, ...]

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "key",
            _require_text(
                self.key, "setup domain key", max_length=256, allow_whitespace=False
            ),
        )
        object.__setattr__(
            self,
            "label",
            _require_text(self.label, "setup domain label", max_length=1024),
        )
        if not isinstance(self.fields, tuple) or not all(
            isinstance(field, SetupField) for field in self.fields
        ):
            raise ValueError("setup domain fields must be a tuple of SetupField")
        keys = [field.key for field in self.fields]
        if len(set(keys)) != len(keys):
            raise ValueError(f"duplicate setup field key in domain {self.key!r}")


@dataclass(frozen=True)
class SetupSchema:
    """Immutable schema consumed by generic setup editors."""

    domains: tuple[SetupDomain, ...]

    def __post_init__(self) -> None:
        if not isinstance(self.domains, tuple) or not all(
            isinstance(domain, SetupDomain) for domain in self.domains
        ):
            raise ValueError("setup schema domains must be a tuple of SetupDomain")
        domain_keys = [domain.key for domain in self.domains]
        if len(set(domain_keys)) != len(domain_keys):
            raise ValueError("duplicate setup domain key")
        field_keys = [field.key for domain in self.domains for field in domain.fields]
        if len(set(field_keys)) != len(field_keys):
            raise ValueError("duplicate setup field key")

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
        if not isinstance(model, dict):
            continue
        # A present model without an explicit flag is enabled, matching
        # validation and the setup panel; a non-bool flag such as the
        # string "false" must not read as enabled through truthiness.
        enabled = model.get("enabled", True)
        if not isinstance(enabled, bool):
            raise ValueError(f"physics.{spec_key}.enabled must be bool")  # noqa: TRY004
        if not enabled:
            continue
        for field in spec.fields:
            key = f"physics.{spec_key}.{field.name}"

            def reader(
                c: Case,
                sk: str = spec_key,
                fn: str = field.name,
                default: Any = field.default,
            ) -> Any:
                current = c.physics.get(sk) if isinstance(c.physics, dict) else None
                if not isinstance(current, dict):
                    return default
                return current.get(fn, default)

            fields.append(
                SetupField(
                    key,
                    f"{spec.label}: {field.name.replace('_', ' ').title()}",
                    field.kind,
                    reader,
                    field.unit,
                    TURBULENCE_MODELS
                    if spec_key == "turbulence"
                    and field.name == "model"
                    and field.kind is ParameterType.CHOICE
                    else (),
                    True,
                    ChangeImpact.REQUIRES_RESTART,
                )
            )
    return tuple(fields)


def _boundary_fields(case: Case) -> tuple[SetupField, ...]:
    fields: list[SetupField] = []
    for name, boundary in sorted(
        case.boundaries.items(), key=lambda item: str(item[0])
    ):
        _require_text(name, "boundary name")
        if not isinstance(boundary, dict):
            continue
        # The field key is dot-separated, so a boundary name with dots or
        # whitespace cannot be addressed unambiguously; skip it rather
        # than exposing a colliding key.
        if "." in name or any(char.isspace() for char in name):
            continue
        boundary_type = boundary.get("type")
        if not isinstance(boundary_type, str):
            continue
        # A single declared field determines the exposed specs: a pressure
        # outlet exposes value/gradient, not velocity components. Without
        # a single declaration, fall back to the patch-type specs.
        declared = boundary.get("fields")
        single_field = (
            declared[0]
            if isinstance(declared, (list, tuple))
            and len(declared) == 1
            and isinstance(declared[0], str)
            else None
        )
        try:
            patch_specs = fields_for_boundary_type(boundary_type)
            specs = (
                fields_for_field(single_field)
                if single_field is not None
                and any(spec.name != "type" for spec in patch_specs)
                else patch_specs
            )
        except KeyError:
            continue
        # A name too long for the field-key contract cannot be addressed
        # either; skip the whole boundary rather than exposing fields
        # whose value() always fails, or only some of its fields.
        if any(
            len(f"boundaries.{name}.{spec.name}") > 256
            for spec in specs
            if spec.name != "type"
        ):
            continue
        for spec in specs:
            if spec.name == "type":
                continue
            key = f"boundaries.{name}.{spec.name}"

            def reader(
                c: Case,
                bn: str = name,
                fn: str = spec.name,
                field: str | None = single_field,
            ) -> Any:
                current = (
                    c.boundaries.get(bn) if isinstance(c.boundaries, dict) else None
                )
                if not isinstance(current, dict):
                    return None
                # value_x/value_y/value_z are virtual per-component names
                # for the canonical velocity_value vector (legacy, staged
                # or single-field); no producer stores them as wire keys.
                # A stored component is only a fallback when no canonical
                # vector is present.
                if fn in ("value_x", "value_y", "value_z"):
                    vector = condition_for_field(current, "velocity").get(
                        "velocity_value"
                    )
                    if isinstance(vector, (list, tuple)) and len(vector) == 3:
                        return vector[("value_x", "value_y", "value_z").index(fn)]
                    return current.get(fn)
                if field is not None and field != "velocity":
                    condition = condition_for_field(current, field)
                    if fn in condition:
                        return condition[fn]
                return current.get(fn)

            fields.append(
                SetupField(
                    key,
                    f"{name}: {spec.name.replace('_', ' ').title()}",
                    spec.kind,
                    reader,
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
        raise ValueError("setup schema requires a Case")  # noqa: TRY004
    for attribute in ("physics", "boundaries", "numerics"):
        if not isinstance(getattr(case, attribute), dict):
            raise ValueError(f"case.{attribute} must be a mapping")  # noqa: TRY004
    if not hasattr(case.execution, "solver"):
        raise ValueError("case.execution must carry a solver")

    def cfl_reader(c: Case) -> Any:
        if not isinstance(c.numerics, dict):
            return 1.0
        return c.numerics.get("cfl", 1.0)

    def solver_reader(c: Case) -> Any:
        solver = getattr(c.execution, "solver", None)
        # Only an unset solver reads as empty; a falsy non-text value must
        # fail validation in value(), not masquerade as unconfigured.
        return "" if solver is None else solver

    numerics = SetupDomain(
        "numerics",
        "Numerics",
        (
            SetupField(
                "numerics.cfl",
                "CFL",
                ParameterType.REAL,
                cfl_reader,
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
                solver_reader,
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
