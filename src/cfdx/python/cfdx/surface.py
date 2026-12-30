"""Generic surface reduction primitives for forces and fluxes."""

from __future__ import annotations

import math
from collections.abc import Iterable
from numbers import Real

_NOT_A_SEQUENCE = (str, bytes, bytearray, memoryview, dict, set, frozenset)


def _finite_values(values: object, name: str) -> tuple[float, ...]:
    """Materialize finite real numbers, rejecting silent coercions.

    Strings, bytes, mappings and sets are not face sequences even though some
    are iterable, and booleans are not physical values.  Malformed input is
    a clean ``TypeError``/``ValueError``, never a raw ``OverflowError``.
    """
    if isinstance(values, _NOT_A_SEQUENCE):
        raise TypeError(f"{name} must be a sequence of finite real numbers")
    try:
        items = tuple(values)  # type: ignore[arg-type]
    except TypeError:
        raise TypeError(f"{name} must be a sequence of finite real numbers") from None
    result: list[float] = []
    for item in items:
        if isinstance(item, bool) or not isinstance(item, Real):
            raise TypeError(f"{name} must contain only finite real numbers")
        try:
            number = float(item)
        except OverflowError:
            raise ValueError(f"{name} must contain only finite real numbers") from None
        if not math.isfinite(number):
            raise ValueError(f"{name} must contain only finite real numbers")
        result.append(number)
    return tuple(result)


def _areas(areas: object) -> tuple[float, ...]:
    checked = _finite_values(areas, "areas")
    if any(area < 0.0 for area in checked):
        raise ValueError("face areas must be non-negative magnitudes")
    return checked


def _finite_result(terms: Iterable[float]) -> float:
    try:
        total = math.fsum(terms)
    except (OverflowError, ValueError):
        raise ValueError("surface integral overflowed the finite float range") from None
    if not math.isfinite(total):
        raise ValueError("surface integral overflowed the finite float range")
    return total


def surface_integral(values: Iterable[float], areas: Iterable[float]) -> float:
    """Compute a scalar surface integral from face values and face areas."""
    checked_values = _finite_values(values, "values")
    checked_areas = _areas(areas)
    if len(checked_values) != len(checked_areas):
        raise ValueError("values and areas must have equal lengths")
    if not checked_values:
        raise ValueError("surface integral requires at least one face")
    return _finite_result(
        value * area for value, area in zip(checked_values, checked_areas)
    )


def vector_surface_integral(
    values: Iterable[Iterable[float]], areas: Iterable[float]
) -> tuple[float, ...]:
    """Integrate vector-valued face quantities component-wise."""
    if isinstance(values, _NOT_A_SEQUENCE):
        raise TypeError("values must be a sequence of finite real vectors")
    try:
        raw_rows = tuple(values)
    except TypeError:
        raise TypeError("values must be a sequence of finite real vectors") from None
    rows = tuple(_finite_values(row, "values") for row in raw_rows)
    checked_areas = _areas(areas)
    if not rows or len(rows) != len(checked_areas):
        raise ValueError("values and areas must describe the same non-empty faces")
    width = len(rows[0])
    if width == 0 or any(len(row) != width for row in rows):
        raise ValueError("vector components must have consistent width")
    return tuple(
        _finite_result(row[j] * area for row, area in zip(rows, checked_areas))
        for j in range(width)
    )
