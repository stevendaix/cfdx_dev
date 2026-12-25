"""Material property schema for professional CFDX setup."""

from __future__ import annotations

from dataclasses import dataclass

from .setup_model import Parameter, ParameterType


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
        if not isinstance(self.name, str) or not self.name.strip():
            raise ValueError("material name must not be empty")
        # A padded name is a distinct material from its stripped form in
        # case/HDF5 artifacts, so " air " would silently not be "air".
        if self.name != self.name.strip():
            raise ValueError("material name must not have surrounding whitespace")
        # The name is written to case/HDF5 artifacts: control characters and
        # lone surrogates would corrupt or crash that serialization later.
        if any(ord(char) < 0x20 or ord(char) == 0x7F for char in self.name):
            raise ValueError("material name must not contain control characters")
        try:
            self.name.encode("utf-8")
        except UnicodeEncodeError:
            raise ValueError("material name must be encodable text") from None
        # Type/finiteness first: range comparisons on str/None crash with
        # TypeError instead of the documented ValueError.
        for parameter in self.parameters():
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
