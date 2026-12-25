"""Dependency-free scalar post-processing primitives."""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from fractions import Fraction

# Bytes-like objects iterate as byte values (0-255), not as the field values
# the caller meant to pass; a mapping/set would silently iterate
# keys/members in arbitrary order instead of ordered field values.
_NOT_A_SEQUENCE = (str, bytes, bytearray, memoryview, Mapping, set, frozenset)


def _finite_components(values: Sequence[float], label: str) -> tuple[float, ...]:
    if isinstance(values, _NOT_A_SEQUENCE):
        raise ValueError(f"{label} must be a sequence of finite numbers")  # noqa: TRY004
    try:
        iterator = iter(values)
    except TypeError:
        raise ValueError(f"{label} must be a sequence of finite numbers") from None
    components = []
    for value in iterator:
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(f"{label} must contain finite numbers")  # noqa: TRY004
        try:
            number = float(value)
        except OverflowError:
            raise ValueError(f"{label} must contain finite numbers") from None
        if not math.isfinite(number):
            raise ValueError(f"{label} must contain finite numbers")
        components.append(number)
    return tuple(components)


def _finite_result(value: float, label: str) -> float:
    if not math.isfinite(value):
        raise ValueError(f"{label} overflowed the finite range")
    return value


def derived_magnitude(values: Mapping[str, Sequence[float]]) -> tuple[float, ...]:
    """Compute Euclidean magnitude from vector component arrays."""
    if not isinstance(values, Mapping) or not values:
        raise ValueError("at least one component is required")
    # Padded or control-character names would alias a distinct component
    # ("x" vs " x") instead of naming the one the caller meant.
    if any(
        not isinstance(name, str)
        or not name.strip()
        or name != name.strip()
        or any(ord(char) < 0x20 or ord(char) == 0x7F for char in name)
        for name in values
    ):
        raise ValueError("component names must be non-empty strings")
    columns = {
        name: _finite_components(component, f"component {name!r}")
        for name, component in values.items()
    }
    names = tuple(columns)
    size = len(columns[names[0]])
    if not size:
        raise ValueError("component fields must not be empty")
    if any(len(columns[name]) != size for name in names):
        raise ValueError("component lengths must match")
    # math.hypot avoids the intermediate overflow of sum(x**2) for large
    # but representable magnitudes.
    return tuple(
        _finite_result(math.hypot(*(columns[name][i] for name in names)), "magnitude")
        for i in range(size)
    )


def derived_vector_magnitude(vector: Sequence[Sequence[float]]) -> tuple[float, ...]:
    """Compute the Euclidean magnitude of each cell's vector value.

    The production solver stores ``U`` as one cell field with three components
    per cell (``Field<double, Location::CELL>(n, "U", "m/s", 3)`` in
    ``apps/production_solver/main.cpp``), so ``vector`` is the per-cell array
    ``[[u_x_0, u_y_0, u_z_0], [u_x_1, u_y_1, u_z_1], ...]`` and the result has
    one magnitude per cell. Computing from the vector array directly (rather
    than from separately named component scalars) keeps the derived field
    aligned with how the dataset actually stores the velocity.
    """
    if isinstance(vector, _NOT_A_SEQUENCE):
        raise ValueError("at least one cell is required")  # noqa: TRY004
    try:
        cells = tuple(vector)
    except TypeError:
        raise ValueError("at least one cell is required") from None
    if not cells:
        raise ValueError("at least one cell is required")
    components = tuple(_finite_components(cell, "vector cell") for cell in cells)
    if not components[0]:
        raise ValueError("at least one component is required")
    if any(len(cell) != len(components[0]) for cell in components):
        raise ValueError("vector component lengths must match")
    return tuple(_finite_result(math.hypot(*cell), "magnitude") for cell in components)


def derived_sum(*fields: Sequence[float]) -> tuple[float, ...]:
    """Compute pointwise sum of equally-sized scalar fields."""
    if not fields:
        raise ValueError("at least one field is required")
    columns = tuple(_finite_components(field, "field") for field in fields)
    size = len(columns[0])
    if not size:
        raise ValueError("fields must not be empty")
    if any(len(field) != size for field in columns):
        raise ValueError("field lengths must match")
    return tuple(_pointwise_sum(field[i] for field in columns) for i in range(size))


def _pointwise_sum(values) -> float:
    materialized = tuple(values)
    try:
        return _finite_result(math.fsum(materialized), "sum")
    except OverflowError:
        # fsum overflows on intermediate partials even when cancellation
        # brings the true sum back in range (1e308 + 1e308 - 1e308); fall
        # back to exact rational arithmetic, rejecting only a genuine
        # overflow of the final result instead of returning inf.
        exact = sum((Fraction(value) for value in materialized), Fraction(0))
        try:
            return _finite_result(float(exact), "sum")
        except OverflowError:
            raise ValueError("sum overflowed the finite range") from None
