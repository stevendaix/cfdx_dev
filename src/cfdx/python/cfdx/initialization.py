"""Initialization capabilities exposed by the application layer."""

from __future__ import annotations

import unicodedata
from dataclasses import dataclass
from enum import Enum
from math import isfinite

from .setup_model import ChangeImpact

_MAX_FIELD_LENGTH = 1024


class InitializationMode(str, Enum):
    UNIFORM = "uniform"
    FIELD = "field"


@dataclass(frozen=True)
class InitializationSpec:
    mode: InitializationMode
    field: str | None = None
    value: float | None = None

    @property
    def change_impact(self) -> ChangeImpact:
        return ChangeImpact.REQUIRES_RESTART

    def validate(self) -> None:
        if not isinstance(self.mode, InitializationMode):
            # Never repr() an arbitrary object here: a hostile __repr__
            # would raise raw, and a huge string would flood diagnostics.
            shown = (
                repr(self.mode)[:64]
                if type(self.mode) in (str, int, float, bool) or self.mode is None
                else type(self.mode).__name__[:64]
            )
            raise ValueError(f"unsupported initialization mode: {shown}")  # noqa: TRY004
        # A padded, whitespace-bearing or control/format-character field
        # name would not match the solver field it is meant to initialize
        # or read from; Zl/Zp and lone surrogates also corrupt or crash
        # downstream serialization. Exact str only: a subclass can raise
        # raw errors here or in consumers hashing/serializing the spec.
        field_ok = (
            type(self.field) is str
            and bool(self.field.strip())
            and self.field == self.field.strip()
            and len(self.field) <= _MAX_FIELD_LENGTH
            and not any(
                char.isspace()
                or unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
                for char in self.field
            )
        )
        if self.mode is InitializationMode.UNIFORM:
            if self.value is None:
                raise ValueError("uniform initialization requires a value")
            try:
                # Exact int/float only (bool excluded): a subclass can
                # raise raw errors in isfinite() or later when the
                # stored value is hashed or serialized.
                finite = type(self.value) in (int, float) and isfinite(self.value)
            except OverflowError:
                finite = False
            if not finite:
                raise ValueError("uniform initialization value must be finite")
            if not field_ok:
                raise ValueError("uniform initialization requires a field")
        else:
            if not field_ok:
                raise ValueError("field initialization requires a source field")
            # A value alongside a source field would be silently ignored,
            # hiding a case definition the solver never applies.
            if self.value is not None:
                raise ValueError("field initialization does not take a value")


def supported_initialization_modes() -> tuple[InitializationMode, ...]:
    # Standard/hybrid initialization is intentionally absent until the solver
    # exposes a corresponding numerical contract.
    return (InitializationMode.UNIFORM, InitializationMode.FIELD)
