"""Dependency-free scalar post-processing primitives."""

from __future__ import annotations

import math
import unicodedata
from collections.abc import Mapping, Sequence
from fractions import Fraction

# Bytes-like objects iterate as byte values (0-255), not as the field values
# the caller meant to pass; a mapping/set would silently iterate
# keys/members in arbitrary order instead of ordered field values.
_NOT_A_SEQUENCE = (str, bytes, bytearray, memoryview, Mapping, set, frozenset)

# Dimension counts (named components, per-cell components, summed fields)
# get the same 4096 cap as the other post-processing contracts; a field's
# length is a mesh cell count and stays unbounded, so iteration below is
# capped by the sequence's declared length instead of a fixed limit.
_MAX_COMPONENTS = 4096


def _sequence_iterator(values: object, message: str):
    """Return ``(declared_size, iterator)`` for a real sequence.

    A generator or other bare iterable has no declared length, so an
    infinite one would hang the caller forever instead of failing; a
    hostile sequence whose iterator disagrees with ``len()`` is rejected
    by the callers once they have read the declared number of items.
    """
    if isinstance(values, _NOT_A_SEQUENCE) or not isinstance(values, Sequence):
        raise ValueError(message)  # noqa: TRY004
    try:
        size = len(values)
        iterator = iter(values)
    except Exception:  # noqa: BLE001 - a hostile __len__/__iter__ is invalid
        raise ValueError(message) from None
    return size, iterator


def _check_exhausted(iterator, message: str) -> None:
    try:
        next(iterator)
    except StopIteration:
        return
    except Exception:  # noqa: BLE001 - a hostile iterator is invalid input
        raise ValueError(message) from None
    raise ValueError(message)


def _finite_components(
    values: Sequence[float], label: str, *, max_items: int | None = None
) -> tuple[float, ...]:
    message = f"{label} must be a sequence of finite numbers"
    size, iterator = _sequence_iterator(values, message)
    if max_items is not None and size > max_items:
        raise ValueError(f"{label} must contain at most {_MAX_COMPONENTS} components")
    components = []
    for _ in range(size):
        try:
            value = next(iterator)
        except StopIteration:
            raise ValueError(message) from None
        except Exception:  # noqa: BLE001 - a hostile iterator is invalid input
            raise ValueError(message) from None
        # Exact int/float only: a hostile subclass could raise from
        # __float__ instead of converting (bool is already excluded).
        if type(value) not in (int, float):
            raise ValueError(f"{label} must contain finite numbers")
        try:
            number = float(value)
        except OverflowError:
            raise ValueError(f"{label} must contain finite numbers") from None
        if not math.isfinite(number):
            raise ValueError(f"{label} must contain finite numbers")
        components.append(number)
    _check_exhausted(iterator, message)
    return tuple(components)


def _finite_result(value: float, label: str) -> float:
    if not math.isfinite(value):
        raise ValueError(f"{label} overflowed the finite range")
    return value


def derived_magnitude(values: Mapping[str, Sequence[float]]) -> tuple[float, ...]:
    """Compute Euclidean magnitude from vector component arrays."""
    if not isinstance(values, Mapping):
        raise ValueError("at least one component is required")  # noqa: TRY004
    try:
        # Snapshot once: a hostile Mapping could raise from __bool__ /
        # items(), mutate between the name check and the read, or yield
        # a duplicate name that would silently overwrite a component.
        # Read it bounded: an items() view yielding entries forever
        # would otherwise hang instead of failing.
        items_iterator = iter(values.items())
    except Exception:  # noqa: BLE001 - a hostile Mapping is invalid input
        raise ValueError("at least one component is required") from None
    items = []
    while True:
        try:
            entry = next(items_iterator)
        except StopIteration:
            break
        except Exception:  # noqa: BLE001 - a hostile iterator is invalid input
            raise ValueError("at least one component is required") from None
        items.append(entry)
        if len(items) > _MAX_COMPONENTS:
            raise ValueError(f"at most {_MAX_COMPONENTS} components are allowed")
    if not items:
        raise ValueError("at least one component is required")
    entries = []
    for entry in items:
        try:
            name, component = entry
        except Exception:  # noqa: BLE001 - a hostile entry is invalid input
            raise ValueError("component names must be non-empty strings") from None
        entries.append((name, component))
    # Padded or control/format-character names would alias a distinct
    # component ("x" vs " x", a ZWSP/bidi/line-separator variant)
    # instead of naming the one the caller meant; exact str, bounded,
    # so the name is also safe to quote in error messages.
    if any(
        type(name) is not str
        or not name.strip()
        or name != name.strip()
        or len(name) > 1024
        or any(
            unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
            for char in name
        )
        for name, _component in entries
    ):
        raise ValueError("component names must be non-empty strings")
    if len({name for name, _component in entries}) != len(entries):
        raise ValueError("component names must not contain duplicates")
    columns = {
        name: _finite_components(component, f"component {name!r}")
        for name, component in entries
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
    message = "at least one cell is required"
    size, iterator = _sequence_iterator(vector, message)
    if not size:
        raise ValueError(message)
    cells = []
    for _ in range(size):
        try:
            cells.append(next(iterator))
        except StopIteration:
            raise ValueError(message) from None
        except Exception:  # noqa: BLE001 - a hostile iterator is invalid input
            raise ValueError(message) from None
    _check_exhausted(iterator, message)
    components = tuple(
        _finite_components(cell, "vector cell", max_items=_MAX_COMPONENTS)
        for cell in cells
    )
    if not components[0]:
        raise ValueError("at least one component is required")
    if any(len(cell) != len(components[0]) for cell in components):
        raise ValueError("vector component lengths must match")
    return tuple(_finite_result(math.hypot(*cell), "magnitude") for cell in components)


def derived_sum(*fields: Sequence[float]) -> tuple[float, ...]:
    """Compute pointwise sum of equally-sized scalar fields."""
    if not fields:
        raise ValueError("at least one field is required")
    if len(fields) > _MAX_COMPONENTS:
        raise ValueError(f"at most {_MAX_COMPONENTS} fields are allowed")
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
