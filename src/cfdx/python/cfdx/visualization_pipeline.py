"""Non-destructive, replayable result-visualization operations.

The pipeline keeps the loaded dataset as its source of truth. Every evaluation
starts from that source and applies an ordered sequence of derived operations.
Inputs are validated before any VTK/PyVista algorithm is invoked.
"""

from __future__ import annotations

import math
import unicodedata
from dataclasses import dataclass, replace
from numbers import Real
from operator import index as _index
from typing import Any

_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})
_MAX_FIELD_CHARS = 4096
_MAX_OPERATIONS = 4096
_KINDS = frozenset({"contour", "slice", "glyph", "clip", "threshold"})
_OPERATIONS_ERROR = (
    f"operations must be at most {_MAX_OPERATIONS} VisualizationOperation values"
)


def _finite_number(value: float, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"{label} must be a finite number")  # noqa: TRY004
    try:
        number = float(value)
    except Exception:  # noqa: BLE001 - hostile conversion is invalid input
        raise ValueError(f"{label} must be a finite number") from None
    if not math.isfinite(number):
        raise ValueError(f"{label} must be a finite number")
    return number


def _vector3(
    vector: tuple[float, float, float], label: str
) -> tuple[float, float, float]:
    if not isinstance(vector, (list, tuple)):
        raise ValueError(f"{label} must contain three finite coordinates")  # noqa: TRY004
    # Read at most four items: a list/tuple subclass may lie about its
    # length, yield more items than it claims, or never terminate.
    items: list[object] = []
    try:
        iterator = iter(vector)
        for _ in range(4):
            try:
                items.append(next(iterator))
            except StopIteration:
                break
    except Exception:  # noqa: BLE001 - a hostile iterator is invalid input
        raise ValueError(f"{label} must contain three finite coordinates") from None
    if len(items) != 3:
        raise ValueError(f"{label} must contain three finite coordinates")
    values = tuple(_finite_number(value, label) for value in items)  # type: ignore[arg-type]
    return values  # type: ignore[return-value]


def _clean_field_name(value: object) -> str | None:
    """Return the exact field name, or None when it is not clean text."""
    if not isinstance(value, str):
        return None
    # Judge and store the exact text, ignoring str-subclass behaviour.
    exact = str.__str__(value)
    if (
        not exact
        or len(exact) > _MAX_FIELD_CHARS
        or exact != exact.strip()
        or any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in exact)
    ):
        return None
    return exact


def _exact_index(value: object) -> int | None:
    """Return the exact integer for an integer-like value, or None."""
    if isinstance(value, bool):
        return None
    try:
        position = _index(value)  # type: ignore[arg-type]
    except Exception:  # noqa: BLE001 - a hostile __index__ is invalid input
        return None
    return position if type(position) is int else None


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

    def _normalized_fields(self) -> tuple[object, ...]:
        """Validate every field and return the values to store, in order."""
        kind = str.__str__(self.kind) if isinstance(self.kind, str) else None
        if kind not in _KINDS:
            detail = f": {kind!r}" if kind is not None and len(kind) <= 64 else ""
            raise ValueError(f"unsupported visualization operation{detail}")
        if kind in {"contour", "glyph", "threshold"}:
            scalars = _clean_field_name(self.scalars)
            if scalars is None:
                raise ValueError(f"{kind} requires a scalar or vector field name")
        elif self.scalars is not None:
            raise ValueError(f"{kind} does not take a field name")
        else:
            scalars = None
        # __index__ accepts int and integer-like (e.g. numpy) values,
        # like the pipeline indices below, but rejects floats.
        isosurfaces = _exact_index(self.isosurfaces)
        if isosurfaces is None or not 1 <= isosurfaces <= 1000:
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
        if type(self.invert) is not bool:
            raise ValueError("invert must be a boolean")
        if self.invert and kind not in {"clip", "threshold"}:
            raise ValueError(f"{kind} does not support invert")
        # Normalize to immutable exact values so later mutation of a
        # caller-owned list (or a Fraction/Decimal-like Real, or a str
        # subclass) cannot bypass validation.
        return (
            kind,
            scalars,
            isosurfaces,
            normal,
            factor,
            lower,
            upper,
            origin,
            self.invert,
        )

    def __post_init__(self) -> None:
        fields = (
            "kind",
            "scalars",
            "isosurfaces",
            "normal",
            "factor",
            "minimum",
            "maximum",
            "origin",
            "invert",
        )
        for name, value in zip(fields, self._normalized_fields(), strict=True):
            object.__setattr__(self, name, value)

    def _revalidate(self) -> None:
        """Reject a subclass or a frozen operation tampered after creation."""
        if type(self) is not VisualizationOperation:
            raise TypeError("operation must be a VisualizationOperation")
        normalized = self._normalized_fields()
        stored = (
            self.kind,
            self.scalars,
            self.isosurfaces,
            self.normal,
            self.factor,
            self.minimum,
            self.maximum,
            self.origin,
            self.invert,
        )
        # The stored values themselves must already be the exact normalized
        # ones; a list normal or a str-subclass kind is not validated state,
        # even when it would normalize to the same value.
        if stored != normalized or any(
            type(value) is not type(expected)
            for value, expected in zip(stored, normalized, strict=True)
        ):
            raise ValueError("visualization operation is not in a validated state")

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
        self._revalidate()
        try:
            point_data = getattr(dataset, "point_data", None)
            cell_data = getattr(dataset, "cell_data", None)
        except Exception:  # noqa: BLE001 - a hostile dataset attribute
            point_data = cell_data = None
        if point_data is None or cell_data is None:
            raise TypeError("dataset must expose point_data and cell_data")
        try:
            fields = {
                key
                for data in (point_data, cell_data)
                for key in data.keys()  # noqa: SIM118 - dataset attributes API
                if type(key) is str
            }
        except Exception:  # noqa: BLE001 - a hostile keys() is not a dataset
            raise TypeError("dataset must expose point_data and cell_data") from None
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
        try:
            array = point_data.get(self.scalars)
            if array is None:
                array = cell_data.get(self.scalars)
        except Exception:  # noqa: BLE001 - a hostile get() is not a dataset
            raise TypeError("dataset must expose point_data and cell_data") from None
        if array is None:
            raise KeyError(self.scalars)
        kwargs: dict[str, Any] = {"scale": self.scalars, "factor": self.factor}
        try:
            shape = getattr(array, "shape", ())
            ndim = getattr(array, "ndim", 1)
        except Exception:  # noqa: BLE001 - a hostile array attribute
            shape, ndim = (), 1
        if (
            type(ndim) is int
            and ndim == 2
            and type(shape) is tuple
            and len(shape) > 1
            and type(shape[1]) is int
            and shape[1] == 3
        ):
            kwargs["orient"] = self.scalars
        return dataset.glyph(**kwargs)


@dataclass(frozen=True, slots=True)
class VisualizationPipeline:
    """Immutable ordered operations evaluated against an original dataset."""

    operations: tuple[VisualizationOperation, ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "operations", self._collect(self.operations))

    @staticmethod
    def _collect(value: object) -> tuple[VisualizationOperation, ...]:
        if not isinstance(value, (list, tuple)):
            raise TypeError(_OPERATIONS_ERROR)
        # Read at most one item past the bound: a list/tuple subclass may
        # lie about its length or never terminate.
        operations: list[object] = []
        try:
            iterator = iter(value)
            for _ in range(_MAX_OPERATIONS + 1):
                try:
                    operations.append(next(iterator))
                except StopIteration:
                    break
        except Exception:  # noqa: BLE001 - a hostile iterator is invalid input
            raise TypeError(_OPERATIONS_ERROR) from None
        if len(operations) > _MAX_OPERATIONS:
            raise TypeError(_OPERATIONS_ERROR)
        for operation in operations:
            if not isinstance(operation, VisualizationOperation):
                raise TypeError(_OPERATIONS_ERROR)
            operation._revalidate()
        return tuple(operations)  # type: ignore[return-value]

    def _current_operations(self) -> tuple[VisualizationOperation, ...]:
        """Return the stored operations, rejecting tampered pipeline state."""
        if (
            type(self) is not VisualizationPipeline
            or type(self.operations) is not tuple
        ):
            raise TypeError(_OPERATIONS_ERROR)
        if len(self.operations) > _MAX_OPERATIONS:
            raise TypeError(_OPERATIONS_ERROR)
        for operation in self.operations:
            if not isinstance(operation, VisualizationOperation):
                raise TypeError(_OPERATIONS_ERROR)
            operation._revalidate()
        return self.operations

    @staticmethod
    def _checked_index(index: int, length: int) -> int:
        position = _exact_index(index)
        if position is None:
            raise TypeError("index must be an integer")
        if position < 0 or position >= length:
            raise IndexError(position)
        return position

    @staticmethod
    def _checked_operation(operation: VisualizationOperation) -> None:
        if not isinstance(operation, VisualizationOperation):
            detail = (
                f", got {operation!r}"
                if type(operation) is str and len(operation) <= 64
                else ""
            )
            raise TypeError(f"operation must be a VisualizationOperation{detail}")
        operation._revalidate()

    def append(self, operation: VisualizationOperation) -> VisualizationPipeline:
        operations = self._current_operations()
        self._checked_operation(operation)
        if len(operations) >= _MAX_OPERATIONS:
            raise TypeError(_OPERATIONS_ERROR)
        return replace(self, operations=(*operations, operation))

    def remove(self, index: int) -> VisualizationPipeline:
        operations = self._current_operations()
        position = self._checked_index(index, len(operations))
        return replace(
            self,
            operations=operations[:position] + operations[position + 1 :],
        )

    def replace(
        self, index: int, operation: VisualizationOperation
    ) -> VisualizationPipeline:
        operations = self._current_operations()
        position = self._checked_index(index, len(operations))
        self._checked_operation(operation)
        updated = list(operations)
        updated[position] = operation
        return replace(self, operations=tuple(updated))

    def move(self, from_index: int, to_index: int) -> VisualizationPipeline:
        operations = self._current_operations()
        source = self._checked_index(from_index, len(operations))
        target = self._checked_index(to_index, len(operations))
        updated = list(operations)
        updated.insert(target, updated.pop(source))
        return replace(self, operations=tuple(updated))

    def clear(self) -> VisualizationPipeline:
        return VisualizationPipeline()

    def evaluate(self, source: Any) -> Any:
        """Replay all operations from the unchanged source dataset."""
        result = source
        for operation in self._current_operations():
            result = operation.apply(result)
        return result
