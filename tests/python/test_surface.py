import pytest
from cfdx.surface import surface_integral, vector_surface_integral


def test_surface_integral() -> None:
    assert surface_integral((2, 3), (0.5, 2.0)) == 7.0


def test_vector_surface_integral() -> None:
    assert vector_surface_integral(((1, 2), (3, 4)), (2, 1)) == (5.0, 8.0)


def test_surface_shape_is_validated() -> None:
    with pytest.raises(ValueError):
        surface_integral((1,), (1, 2))


def test_surface_rejects_coercions_and_non_finite_values() -> None:
    import math

    for values, areas in (
        ("12", (1, 1)),
        ((2, 3), "12"),
        (b"\x02\x03", (1, 1)),
        ((True,), (2,)),
        ((math.nan,), (1,)),
        ((1,), (math.inf,)),
        ((2,), (-3,)),
        ((10**400,), (1,)),
        ((1 + 2j,), (1,)),
        (({1: 9, 2: 9}), (1, 1)),
        (None, (1,)),
    ):
        with pytest.raises((TypeError, ValueError)):
            surface_integral(values, areas)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="overflowed"):
        surface_integral((1e308,), (10,))
    assert surface_integral((x for x in (1, 2)), (1, 1)) == 3.0
    assert surface_integral((2,), (0,)) == 0.0


def test_vector_surface_rejects_coercions_and_non_finite_values() -> None:
    import math

    for values, areas in (
        (("12",), (1,)),
        (((1, 2),), "3"),
        (((True, math.nan),), (1,)),
        (((1, 2),), (-1,)),
        ((1, 2), (1, 1)),
        (((10**400,),), (1,)),
        (((1,),), None),
    ):
        with pytest.raises((TypeError, ValueError)):
            vector_surface_integral(values, areas)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="overflowed"):
        vector_surface_integral(((1e308,),), (10,))


def test_surface_hostile_and_unbounded_inputs_fail_fast() -> None:
    class HostileFloat(float):
        def __float__(self) -> float:
            raise RuntimeError("boom")

    class LyingFloat(float):
        def __float__(self) -> float:
            return 999.0

    class HostileInt(int):
        def __float__(self) -> float:
            raise RuntimeError("boom")

    class HostileIterable:
        def __iter__(self):  # type: ignore[no-untyped-def]
            raise RuntimeError("boom")

    class HostileIterator:
        def __iter__(self):  # type: ignore[no-untyped-def]
            return self

        def __next__(self) -> float:
            raise RuntimeError("boom")

    # Subclasses are judged on their stored value, never through a
    # hostile or lying __float__.
    assert surface_integral((HostileFloat(2),), (1,)) == 2.0
    assert surface_integral((LyingFloat(2),), (1,)) == 2.0
    assert surface_integral((HostileInt(2),), (1,)) == 2.0
    for values in (HostileIterable(), HostileIterator()):
        with pytest.raises(TypeError):
            surface_integral(values, (1,))  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="4096"):
        vector_surface_integral((tuple([1.0] * 4097),), (1,))

    def infinite():  # type: ignore[no-untyped-def]
        while True:
            yield 1.0

    # An infinite iterable against a finite counterpart is a length
    # mismatch, not a hang; likewise an infinite vector row.
    with pytest.raises(ValueError, match="equal lengths"):
        surface_integral(infinite(), (1,))
    with pytest.raises(ValueError, match="equal lengths"):
        surface_integral((1,), infinite())
    with pytest.raises(ValueError, match="same non-empty faces"):
        vector_surface_integral((((1.0,) for _ in infinite())), (1,))
    with pytest.raises(ValueError, match="4096"):
        vector_surface_integral((infinite(),), (1,))
