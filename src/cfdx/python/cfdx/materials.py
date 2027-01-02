"""Material property schema for professional CFDX setup."""

from __future__ import annotations

import unicodedata
from dataclasses import dataclass

from .setup_model import Parameter, ParameterType

_MAX_NAME = 1024


@dataclass(frozen=True)
class MaterialSpec:
    name: str
    density: float
    dynamic_viscosity: float
    cp: float = 1000.0
    conductivity: float = 0.0

    def parameters(self) -> tuple[Parameter, ...]:
        return (
            Parameter("density", self.density, ParameterType.REAL, "kg/m^3"),
            Parameter(
                "dynamic_viscosity", self.dynamic_viscosity, ParameterType.REAL, "Pa s"
            ),
            Parameter("cp", self.cp, ParameterType.REAL, "J/(kg K)"),
            Parameter("conductivity", self.conductivity, ParameterType.REAL, "W/(m K)"),
        )

    def validate(self) -> None:
        # Exact str only: a hostile subclass could raise from strip()
        # instead of validating, and a padded name is a distinct material
        # from its stripped form in case/HDF5 artifacts, so " air " would
        # silently not be "air".
        if type(self.name) is not str or not self.name.strip():
            raise ValueError("material name must not be empty")
        if self.name != self.name.strip():
            raise ValueError("material name must not have surrounding whitespace")
        # The name is written to case/HDF5 artifacts: control/format
        # characters, line/paragraph separators and lone surrogates would
        # corrupt or crash that serialization later, and a format-character
        # variant (ZWSP, bidi) would alias a distinct material. Bound the
        # length so the name also stays safe to quote in messages.
        if len(self.name) > _MAX_NAME or any(
            unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
            for char in self.name
        ):
            raise ValueError("material name must be clean bounded text")
        # Type/finiteness first: range comparisons on str/None crash with
        # TypeError instead of the documented ValueError. Exact int/float
        # only, checked on the stored fields themselves: Parameter now
        # normalizes subclasses to exact scalars, so checking
        # parameter.value would miss a hostile subclass still stored here
        # whose comparison operators below raise raw instead of comparing
        # (bool is already excluded by the exact-type check).
        raw_values = (
            self.density,
            self.dynamic_viscosity,
            self.cp,
            self.conductivity,
        )
        for parameter, raw_value in zip(self.parameters(), raw_values, strict=True):
            if type(raw_value) not in (int, float):
                raise ValueError(f"{parameter.name}: expected finite real")
            try:
                parameter.validate()
            except OverflowError:
                # e.g. density=10**400: float conversion inside validate
                # must surface as the documented ValueError, not raw.
                raise ValueError(f"{parameter.name}: expected finite real") from None
        if self.density <= 0.0:
            raise ValueError("density must be positive")
        if self.dynamic_viscosity < 0.0:
            raise ValueError("dynamic viscosity must be non-negative")
        if self.cp <= 0.0:
            raise ValueError("specific heat must be positive")
        if self.conductivity < 0.0:
            raise ValueError("conductivity must be non-negative")
