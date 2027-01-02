"""Generic surface reduction primitives for forces and fluxes."""

from __future__ import annotations

import math
from collections.abc import Iterable, Iterator
from numbers import Real

_NOT_A_SEQUENCE = (str, bytes, bytearray, memoryview, dict, set, frozenset)

# A vector width is a component count, not a face count: cap it like the
# neighbouring post-processing contracts.  The number of faces is a mesh
# size and stays unbounded, so face iterables are read in lockstep with
# their areas instead of being materialized (or trusted to terminate).
_MAX_COMPONENTS = 4096

_EXHAUSTED = object()


def _iterator(values: object, message: str) -> Iterator[object]:
    if isinstance(values, _NOT_A_SEQUENCE):
        raise TypeError(message)
    try:
        return iter(values)  # type: ignore[arg-type]
    except Exception:  # noqa: BLE001 - a hostile __iter__ is invalid input
        raise TypeError(message) from None


def _next(iterator: Iterator[object], message: str) -> object:
    try:
        return next(iterator)
    except StopIteration:
        return _EXHAUSTED
    except Exception:  # noqa: BLE001 - a hostile iterator is invalid input
        raise TypeError(message) from None


def _finite_number(item: object, name: str) -> float:
    """Judge one finite real number, rejecting silent coercions.

    Booleans are not physical values, and int/float subclasses are judged
    on their stored value through the C slots, so a hostile or lying
    ``__float__`` cannot escape as a raw error or change the value.
    Other ``Real`` values (``Fraction``, numpy scalars) convert normally,
    with any conversion failure reported as invalid input, never a raw
    ``OverflowError``.
    """
    if isinstance(item, bool) or not isinstance(item, Real):
        raise TypeError(f"{name} must contain only finite real numbers")
    try:
        if isinstance(item, float):
            number = float.__float__(item)
        elif isinstance(item, int):
            number = float(int.__int__(item))
        else:
            number = float(item)  # type: ignore[arg-type]
    except Exception:  # noqa: BLE001 - hostile conversion is invalid input
        raise ValueError(f"{name} must contain only finite real numbers") from None
    if not math.isfinite(number):
        raise ValueError(f"{name} must contain only finite real numbers")
    return number


def _area(item: object) -> float:
    area = _finite_number(item, "areas")
    if area < 0.0:
        raise ValueError("face areas must be non-negative magnitudes")
    return area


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
    values_message = "values must be a sequence of finite real numbers"
    areas_message = "areas must be a sequence of finite real numbers"
    value_iterator = _iterator(values, values_message)
    area_iterator = _iterator(areas, areas_message)
    terms: list[float] = []
    while True:
        value = _next(value_iterator, values_message)
        area = _next(area_iterator, areas_message)
        if value is _EXHAUSTED or area is _EXHAUSTED:
            if value is not _EXHAUSTED:
                _finite_number(value, "values")
            if area is not _EXHAUSTED:
                _area(area)
            if value is _EXHAUSTED and area is _EXHAUSTED:
                break
            raise ValueError("values and areas must have equal lengths")
        terms.append(_finite_number(value, "values") * _area(area))
    if not terms:
        raise ValueError("surface integral requires at least one face")
    return _finite_result(terms)


def _row(row: object, width: int | None) -> tuple[float, ...]:
    """Read one vector row, bounded by the width cap or the first row.

    Reading stops one component past the bound, so an infinite row fails
    fast instead of hanging.
    """
    message = "values must be a sequence of finite real vectors"
    iterator = _iterator(row, message)
    limit = _MAX_COMPONENTS if width is None else width
    components: list[float] = []
    while len(components) <= limit:
        item = _next(iterator, message)
        if item is _EXHAUSTED:
            break
        components.append(_finite_number(item, "values"))
    if width is None and len(components) > _MAX_COMPONENTS:
        raise ValueError(
            f"vector components must not exceed {_MAX_COMPONENTS} components"
        )
    if width is not None and len(components) != width:
        raise ValueError("vector components must have consistent width")
    return tuple(components)


def vector_surface_integral(
    values: Iterable[Iterable[float]], areas: Iterable[float]
) -> tuple[float, ...]:
    """Integrate vector-valued face quantities component-wise."""
    values_message = "values must be a sequence of finite real vectors"
    areas_message = "areas must be a sequence of finite real numbers"
    row_iterator = _iterator(values, values_message)
    area_iterator = _iterator(areas, areas_message)
    width: int | None = None
    component_terms: list[list[float]] = []
    faces = 0
    while True:
        raw_row = _next(row_iterator, values_message)
        area = _next(area_iterator, areas_message)
        if raw_row is _EXHAUSTED or area is _EXHAUSTED:
            if raw_row is not _EXHAUSTED:
                _row(raw_row, width)
            if area is not _EXHAUSTED:
                _area(area)
            if raw_row is _EXHAUSTED and area is _EXHAUSTED:
                break
            raise ValueError("values and areas must describe the same non-empty faces")
        checked_area = _area(area)
        row = _row(raw_row, width)
        if width is None:
            width = len(row)
            if width == 0:
                raise ValueError("vector components must have consistent width")
            component_terms = [[] for _ in range(width)]
        faces += 1
        for index, component in enumerate(row):
            component_terms[index].append(component * checked_area)
    if not faces:
        raise ValueError("values and areas must describe the same non-empty faces")
    return tuple(_finite_result(terms) for terms in component_terms)
