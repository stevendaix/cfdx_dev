"""Non-destructive, replayable result-visualization operations.

The pipeline keeps the loaded dataset as its source of truth. Every evaluation
starts from that source and applies an ordered sequence of derived operations.
Inputs are validated before any VTK/PyVista algorithm is invoked.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from numbers import Real
from operator import index as _index
from typing import Any


def _finite_number(value: float, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"{label} must be a finite number")  # noqa: TRY004
    try:
        number = float(value)
    except (ValueError, OverflowError) as exc:
        raise ValueError(f"{label} must be a finite number") from exc
    if not math.isfinite(number):
        raise ValueError(f"{label} must be a finite number")
    return number


def _vector3(
    vector: tuple[float, float, float], label: str
) -> tuple[float, float, float]:
    if not isinstance(vector, (list, tuple)) or len(vector) != 3:
        raise ValueError(f"{label} must contain three finite coordinates")
    values = tuple(_finite_number(value, label) for value in vector)
    return values  # type: ignore[return-value]


def _clean_field_name(value: object) -> bool:
    return (
        isinstance(value, str)
        and bool(value.strip())
        and value == value.strip()
        and all(ord(char) >= 0x20 and ord(char) != 0x7F for char in value)
        and not any(0xD800 <= ord(char) <= 0xDFFF for char in value)
    )


@dataclass(frozen=True, slots=True)
class VisualizationOperation:
    """A validated operation that derives a dataset from its input.

    Threshold is explicitly cell-preferred (matching PyVista's documented
    default); ``clip(..., inplace=False)`` preserves authoritative source data.
    """

    kind: str
    scalars: str | None = None
    isosurfaces: int = 10
    normal: tuple[float, float, float] = (1.0, 0.0, 0.0)
    factor: float = 1.0
    minimum: float = 0.0
    maximum: float = 1.0
    origin: tuple[float, float, float] = (0.0, 0.0, 0.0)
    invert: bool = False

    def __post_init__(self) -> None:
        if not isinstance(self.kind, str) or self.kind not in {
            "contour",
            "slice",
            "glyph",
            "clip",
            "threshold",
        }:
            raise ValueError(f"unsupported visualization operation: {self.kind!r}")
        if self.kind in {"contour", "glyph", "threshold"}:
            if not _clean_field_name(self.scalars):
                raise ValueError(f"{self.kind} requires a scalar or vector field name")
        elif self.scalars is not None:
            raise ValueError(f"{self.kind} does not take a field name")
        if isinstance(self.isosurfaces, bool):
            raise ValueError("isosurfaces must be between 1 and 1000")  # noqa: TRY004
        try:
            # __index__ accepts int and integer-like (e.g. numpy) values,
            # like the pipeline indices below, but rejects floats.
            isosurfaces = _index(self.isosurfaces)
        except TypeError as exc:
            raise ValueError("isosurfaces must be between 1 and 1000") from exc
        if not 1 <= isosurfaces <= 1000:
            raise ValueError("isosurfaces must be between 1 and 1000")
        factor = _finite_number(self.factor, "glyph factor")
        if factor <= 0:
            raise ValueError("glyph factor must be positive")
        normal = _vector3(self.normal, "plane normal")
        if not any(component != 0 for component in normal):
            raise ValueError("plane normal must be a non-zero 3-vector")
        origin = _vector3(self.origin, "plane origin")
        lower = _finite_number(self.minimum, "threshold minimum")
        upper = _finite_number(self.maximum, "threshold maximum")
        if lower > upper:
            raise ValueError("threshold minimum must not exceed maximum")
        if not isinstance(self.invert, bool):
            raise ValueError("invert must be a boolean")  # noqa: TRY004
        if self.invert and self.kind not in {"clip", "threshold"}:
            raise ValueError(f"{self.kind} does not support invert")
        # Normalize to immutable floats so later mutation of a caller-owned
        # list (or a Fraction/Decimal-like Real) cannot bypass validation.
        object.__setattr__(self, "isosurfaces", isosurfaces)
        object.__setattr__(self, "normal", normal)
        object.__setattr__(self, "origin", origin)
        object.__setattr__(self, "factor", factor)
        object.__setattr__(self, "minimum", lower)
        object.__setattr__(self, "maximum", upper)

    @classmethod
    def contour(cls, scalars: str, isosurfaces: int = 10) -> VisualizationOperation:
        return cls(kind="contour", scalars=scalars, isosurfaces=isosurfaces)

    @classmethod
    def slice(
        cls, normal: tuple[float, float, float] = (1.0, 0.0, 0.0)
    ) -> VisualizationOperation:
        return cls(kind="slice", normal=normal)

    @classmethod
    def glyph(cls, scalars: str, factor: float = 1.0) -> VisualizationOperation:
        return cls(kind="glyph", scalars=scalars, factor=factor)

    @classmethod
    def clip(
        cls,
        normal: tuple[float, float, float] = (1.0, 0.0, 0.0),
        origin: tuple[float, float, float] = (0.0, 0.0, 0.0),
        *,
        invert: bool = True,
    ) -> VisualizationOperation:
        return cls(kind="clip", normal=normal, origin=origin, invert=invert)

    @classmethod
    def threshold(
        cls, scalars: str, minimum: float, maximum: float, *, invert: bool = False
    ) -> VisualizationOperation:
        return cls(
            kind="threshold",
            scalars=scalars,
            minimum=minimum,
            maximum=maximum,
            invert=invert,
        )

    def apply(self, dataset: Any) -> Any:
        """Return a derived dataset without mutating the supplied source."""
        point_data = getattr(dataset, "point_data", None)
        cell_data = getattr(dataset, "cell_data", None)
        if point_data is None or cell_data is None:
            raise TypeError("dataset must expose point_data and cell_data")
        fields = set(point_data.keys()) | set(cell_data.keys())
        if self.scalars is not None and self.scalars not in fields:
            raise KeyError(self.scalars)
        if self.kind == "contour":
            return dataset.contour(isosurfaces=self.isosurfaces, scalars=self.scalars)
        if self.kind == "slice":
            return dataset.slice(normal=self.normal)
        if self.kind == "clip":
            return dataset.clip(
                normal=self.normal,
                origin=self.origin,
                invert=self.invert,
                inplace=False,
            )
        if self.kind == "threshold":
            return dataset.threshold(
                value=(self.minimum, self.maximum),
                scalars=self.scalars,
                invert=self.invert,
                preference="cell",
            )
        array = point_data.get(self.scalars)
        if array is None:
            array = cell_data.get(self.scalars)
        if array is None:
            raise KeyError(self.scalars)
        kwargs: dict[str, Any] = {"scale": self.scalars, "factor": self.factor}
        shape = getattr(array, "shape", ())
        if getattr(array, "ndim", 1) == 2 and len(shape) > 1 and shape[1] == 3:
            kwargs["orient"] = self.scalars
        return dataset.glyph(**kwargs)


@dataclass(frozen=True, slots=True)
class VisualizationPipeline:
    """Immutable ordered operations evaluated against an original dataset."""

    operations: tuple[VisualizationOperation, ...] = ()

    def __post_init__(self) -> None:
        if not isinstance(self.operations, (list, tuple)) or any(
            not isinstance(operation, VisualizationOperation)
            for operation in self.operations
        ):
            raise TypeError("operations must be VisualizationOperation values")
        object.__setattr__(self, "operations", tuple(self.operations))

    @staticmethod
    def _checked_index(index: int, length: int) -> int:
        if isinstance(index, bool):
            raise TypeError("index must be an integer")
        try:
            position = _index(index)
        except TypeError as exc:
            raise TypeError("index must be an integer") from exc
        if position < 0 or position >= length:
            raise IndexError(index)
        return position

    def append(self, operation: VisualizationOperation) -> VisualizationPipeline:
        if not isinstance(operation, VisualizationOperation):
            raise TypeError("operation must be a VisualizationOperation")
        return replace(self, operations=(*self.operations, operation))

    def remove(self, index: int) -> VisualizationPipeline:
        position = self._checked_index(index, len(self.operations))
        return replace(
            self,
            operations=self.operations[:position] + self.operations[position + 1 :],
        )

    def replace(
        self, index: int, operation: VisualizationOperation
    ) -> VisualizationPipeline:
        position = self._checked_index(index, len(self.operations))
        if not isinstance(operation, VisualizationOperation):
            raise TypeError(
                f"operation must be a VisualizationOperation, got {operation!r}"
            )
        operations = list(self.operations)
        operations[position] = operation
        return replace(self, operations=tuple(operations))

    def move(self, from_index: int, to_index: int) -> VisualizationPipeline:
        source = self._checked_index(from_index, len(self.operations))
        target = self._checked_index(to_index, len(self.operations))
        operations = list(self.operations)
        operations.insert(target, operations.pop(source))
        return replace(self, operations=tuple(operations))

    def clear(self) -> VisualizationPipeline:
        return VisualizationPipeline()

    def evaluate(self, source: Any) -> Any:
        """Replay all operations from the unchanged source dataset."""
        result = source
        for operation in self.operations:
            result = operation.apply(result)
        return result
