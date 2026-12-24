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
