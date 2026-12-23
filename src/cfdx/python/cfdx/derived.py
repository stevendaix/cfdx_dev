"""Dependency-free scalar post-processing primitives."""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence


def _finite_components(values: Sequence[float], label: str) -> tuple[float, ...]:
    if isinstance(values, (str, bytes)):
        raise ValueError(f"{label} must be a sequence of finite numbers")  # noqa: TRY004
    components = []
    for value in values:
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(f"{label} must contain finite numbers")  # noqa: TRY004
        number = float(value)
        if not math.isfinite(number):
            raise ValueError(f"{label} must contain finite numbers")
        components.append(number)
    return tuple(components)


def derived_magnitude(values: Mapping[str, Sequence[float]]) -> tuple[float, ...]:
    """Compute Euclidean magnitude from vector component arrays."""
    if not values:
        raise ValueError("at least one component is required")
    columns = {
        name: _finite_components(component, f"component {name!r}")
        for name, component in values.items()
    }
    names = tuple(columns)
    size = len(columns[names[0]])
    if any(len(columns[name]) != size for name in names):
        raise ValueError("component lengths must match")
    # math.hypot avoids the intermediate overflow of sum(x**2) for large
    # but representable magnitudes.
    return tuple(math.hypot(*(columns[name][i] for name in names)) for i in range(size))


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
    if isinstance(vector, (str, bytes)) or not vector:
        raise ValueError("at least one cell is required")
    components = tuple(_finite_components(cell, "vector cell") for cell in vector)
    if not components[0]:
        raise ValueError("at least one component is required")
    if any(len(cell) != len(components[0]) for cell in components):
        raise ValueError("vector component lengths must match")
    return tuple(math.hypot(*cell) for cell in components)


def derived_sum(*fields: Sequence[float]) -> tuple[float, ...]:
    """Compute pointwise sum of equally-sized scalar fields."""
    if not fields:
        raise ValueError("at least one field is required")
    columns = tuple(_finite_components(field, "field") for field in fields)
    size = len(columns[0])
    if any(len(field) != size for field in columns):
        raise ValueError("field lengths must match")
    return tuple(sum(field[i] for field in columns) for i in range(size))
