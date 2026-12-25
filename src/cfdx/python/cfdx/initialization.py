"""Initialization capabilities exposed by the application layer."""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from math import isfinite

from .setup_model import ChangeImpact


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
            raise ValueError(f"unsupported initialization mode: {self.mode!r}")  # noqa: TRY004
        # A padded or control-character field name would not match the
        # solver field it is meant to initialize or read from.
        field_ok = (
            isinstance(self.field, str)
            and bool(self.field.strip())
            and self.field == self.field.strip()
            and not any(ord(char) < 0x20 or ord(char) == 0x7F for char in self.field)
        )
        if self.mode is InitializationMode.UNIFORM:
            if self.value is None:
                raise ValueError("uniform initialization requires a value")
            try:
                finite = (
                    not isinstance(self.value, bool)
                    and isinstance(self.value, (int, float))
                    and isfinite(self.value)
                )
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
