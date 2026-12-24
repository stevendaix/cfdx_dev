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
            if not isinstance(self.field, str) or not self.field.strip():
                raise ValueError("uniform initialization requires a field")
        elif not isinstance(self.field, str) or not self.field.strip():
            raise ValueError("field initialization requires a source field")


def supported_initialization_modes() -> tuple[InitializationMode, ...]:
    # Standard/hybrid initialization is intentionally absent until the solver
    # exposes a corresponding numerical contract.
    return (InitializationMode.UNIFORM, InitializationMode.FIELD)
