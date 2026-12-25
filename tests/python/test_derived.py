import pytest
from cfdx.derived import derived_magnitude, derived_sum, derived_vector_magnitude


def test_vector_magnitude() -> None:
    assert derived_magnitude({"x": (3, 0), "y": (4, 0)}) == (5.0, 0.0)


def test_vector_field_magnitude_per_cell() -> None:
    """The production solver stores U as one cell field with three components.

    ``U -> [[u_x, u_y, u_z], ...]`` so the magnitude is computed per cell from
    the vector array, matching how the dataset actually stores the velocity.
    """
    assert derived_vector_magnitude([[3.0, 0.0, 0.0], [0.0, 4.0, 0.0]]) == (3.0, 4.0)


def test_vector_field_magnitude_rejects_empty() -> None:
    with pytest.raises(ValueError, match="at least one cell"):
        derived_vector_magnitude([])


def test_vector_field_magnitude_rejects_mismatched_components() -> None:
    with pytest.raises(ValueError, match="lengths"):
        derived_vector_magnitude([[3.0, 0.0], [4.0, 0.0, 0.0]])


def test_derived_sum() -> None:
    assert derived_sum((1, 2), (3, 4)) == (4.0, 6.0)


def test_mismatched_fields_are_rejected() -> None:
    with pytest.raises(ValueError, match="lengths"):
        derived_sum((1,), (1, 2))


def test_magnitude_does_not_overflow_on_large_components() -> None:
    result = derived_magnitude({"x": (1e308,), "y": (1e308,)})
    assert result[0] == pytest.approx(1.4142135623730951e308)
    assert derived_vector_magnitude([[1e308, 1e308]]) == result


@pytest.mark.parametrize(
    "call",
    [
        lambda: derived_magnitude({"x": (float("nan"),)}),
        lambda: derived_magnitude({"x": "12"}),
        lambda: derived_vector_magnitude(["123"]),
        lambda: derived_vector_magnitude([[True, 0.0]]),
        lambda: derived_sum("12", "34"),
        lambda: derived_sum((float("inf"),)),
    ],
)
def test_derived_rejects_non_finite_or_text_components(call) -> None:
    with pytest.raises(ValueError, match="finite"):
        call()


@pytest.mark.parametrize(
    "call",
    [
        lambda: derived_magnitude([("x", (3.0,))]),
        lambda: derived_magnitude({1: (3.0,)}),
        lambda: derived_magnitude({"x": {1: 2}}),
        lambda: derived_magnitude({"x": (10**400,)}),
        lambda: derived_vector_magnitude({0: (3.0, 4.0)}),
        lambda: derived_vector_magnitude({(3.0, 4.0)}),
        lambda: derived_vector_magnitude(42),
        lambda: derived_sum({1: 2}),
        lambda: derived_sum((10**400,)),
    ],
)
def test_derived_rejects_malformed_containers(call) -> None:
    with pytest.raises(ValueError):
        call()


def test_derived_sum_cancellation_is_exact_and_overflow_rejected() -> None:
    assert derived_sum((1e308,), (1e308,), (-1e308,)) == (1e308,)
    with pytest.raises(ValueError, match="overflow"):
        derived_sum((1e308,), (1e308,))


@pytest.mark.parametrize(
    "call",
    [
        lambda: derived_magnitude({"x": bytearray(b"\x03"), "y": (4.0,)}),
        lambda: derived_magnitude({"x": memoryview(b"\x03"), "y": (4.0,)}),
        lambda: derived_vector_magnitude([bytearray(b"\x03\x04")]),
        lambda: derived_vector_magnitude([memoryview(b"\x03\x04")]),
        lambda: derived_sum(bytearray(b"\x01\x02")),
        lambda: derived_sum(memoryview(b"\x01\x02")),
        lambda: derived_magnitude({" x": (3.0,), "x": (4.0,)}),
        lambda: derived_magnitude({"x\ny": (3.0,)}),
        lambda: derived_magnitude({"x": (), "y": ()}),
        lambda: derived_sum(()),
        lambda: derived_sum((), ()),
    ],
)
def test_derived_rejects_bytes_like_padded_names_and_empty_fields(call) -> None:
    with pytest.raises(ValueError):
        call()


def test_derived_magnitude_overflow_rejected() -> None:
    with pytest.raises(ValueError, match="overflow"):
        derived_magnitude({"x": (1.5e308,), "y": (1.5e308,)})
    with pytest.raises(ValueError, match="overflow"):
        derived_vector_magnitude([[1.5e308, 1.5e308]])
