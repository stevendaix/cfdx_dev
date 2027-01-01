"""Physical BC presets should preserve the native C++ wire contract."""

from array import array

import pytest
from cfdx.fluent_boundary_presets import (
    SIMPLE_BOUNDARY_CHOICES,
    UNSUPPORTED_CHOICE_REASONS,
    make_simple_boundary,
)
from cfdx.io.schema import BCType, BCValueType, BoundarySpec


def test_presets_cover_only_supported_physical_meanings():
    names = {name for name, _, _ in SIMPLE_BOUNDARY_CHOICES}
    assert {
        "velocity-inlet",
        "pressure-outlet",
        "no-slip-wall",
        "moving-wall",
        "symmetry",
    } <= names
    assert names.isdisjoint(UNSUPPORTED_CHOICE_REASONS)


def test_velocity_inlet_preserves_vector_and_native_schema():
    spec = make_simple_boundary(" in ", "velocity-inlet", velocity=(0, 1.25, 0))
    assert spec.type == BCType.INLET
    assert spec.value_type == BCValueType.FIXED
    assert spec.velocity_vector == [0, 1.25, 0]
    assert BoundarySpec.model_validate_json(spec.model_dump_json()) == spec


def test_pressure_outlet_preserves_gauge_pressure():
    spec = make_simple_boundary("out", "pressure-outlet", pressure_pa=-20.0)
    assert spec.type == BCType.PRESSURE_OUTLET
    assert spec.value_type == BCValueType.OUTLET_PRESSURE
    assert spec.pressure == -20.0
    assert spec.back_pressure == -20.0


def test_walls_symmetry_empty_outflow():
    assert (
        make_simple_boundary("wall", "no-slip-wall").value_type
        == BCValueType.WALL_NO_SLIP
    )
    moving = make_simple_boundary("wall", "moving-wall", velocity=(2, 0, 0))
    assert moving.value_type == BCValueType.FIXED
    assert moving.velocity_vector == [2, 0, 0]
    heated = make_simple_boundary("wall", "no-slip-wall", wall_temperature_k=320)
    assert heated.value_type == BCValueType.WALL_THERMAL
    assert heated.wall_temperature == 320
    assert make_simple_boundary("sym", "symmetry").type == BCType.SYMMETRY
    assert make_simple_boundary("front", "empty").type == BCType.EMPTY
    assert (
        make_simple_boundary("out", "outflow").value_type == BCValueType.ZERO_GRADIENT
    )


@pytest.mark.parametrize("kind", sorted(UNSUPPORTED_CHOICE_REASONS))
def test_unimplemented_fluent_types_are_rejected(kind):
    with pytest.raises(ValueError, match="non disponible"):
        make_simple_boundary("patch", kind)


@pytest.mark.parametrize(
    "data",
    [(), (1,), (1, 2), (1, 2, float("inf")), (1, 2, float("nan")), (True, 0, 0)],
)
def test_inlet_rejects_malformed_velocity(data):
    with pytest.raises(ValueError, match="vitesse"):
        make_simple_boundary("in", "velocity-inlet", velocity=data)


def test_parameters_are_not_silently_assigned_to_wrong_bc():
    with pytest.raises(ValueError, match="pression"):
        make_simple_boundary("in", "velocity-inlet", velocity=(1, 0, 0), pressure_pa=0)
    with pytest.raises(ValueError, match="vitesse"):
        make_simple_boundary("in", "velocity-inlet")
    with pytest.raises(ValueError, match="kelvins"):
        make_simple_boundary("wall", "no-slip-wall", wall_temperature_k=-1)
    with pytest.raises(ValueError, match="temperature de paroi"):
        make_simple_boundary(
            "in", "velocity-inlet", velocity=(1, 0, 0), wall_temperature_k=300
        )


@pytest.mark.parametrize("patch_name", [123, ["in"], "a\nb", "a\udcff", "  "])
def test_patch_name_must_be_clean_text(patch_name):
    with pytest.raises(ValueError, match="patch"):
        make_simple_boundary(patch_name, "symmetry")


def test_kind_must_be_text_and_is_normalised():
    with pytest.raises(ValueError, match="inconnue"):
        make_simple_boundary("patch", ["symmetry"])
    assert make_simple_boundary("patch", " Symmetry ").type == BCType.SYMMETRY


@pytest.mark.parametrize(
    "velocity",
    [
        b"\x01\x02\x03",
        memoryview(b"\x01\x02\x03"),
        memoryview(bytearray(b"\x01\x02\x03")),
        {1: 0, 2: 0, 3: 0},
        {1.0, 2.0, 3.0},
        (10**400, 0, 0),
        5,
    ],
)
def test_velocity_must_be_an_ordered_real_vector(velocity):
    with pytest.raises(ValueError, match="vitesse"):
        make_simple_boundary("in", "velocity-inlet", velocity=velocity)


def test_velocity_accepts_a_numeric_memoryview():
    spec = make_simple_boundary(
        "in", "velocity-inlet", velocity=memoryview(array("d", [1.0, 0.0, 0.0]))
    )
    assert spec.velocity_vector == [1.0, 0.0, 0.0]


@pytest.mark.parametrize("pressure", ["1", 1j, 10**400])
def test_pressure_must_be_a_finite_real(pressure):
    with pytest.raises(ValueError, match="pression"):
        make_simple_boundary("out", "pressure-outlet", pressure_pa=pressure)


def test_wall_temperature_huge_int_is_rejected_cleanly():
    with pytest.raises(ValueError, match="kelvins"):
        make_simple_boundary("wall", "no-slip-wall", wall_temperature_k=10**400)


def test_hostile_subclasses_and_unbounded_inputs_fail_closed():
    class EvilPatch(str):
        def strip(self, *args):
            return 123

    class EvilKind(str):
        def strip(self, *args):
            return ["symmetry"]

    class HostileFloat(float):
        def __float__(self):
            raise RuntimeError("boom")

    class RaisingVelocity:
        def __iter__(self):
            raise RuntimeError("boom")

    def endless_velocity():
        while True:
            yield 1.0

    with pytest.raises(ValueError, match="patch"):
        make_simple_boundary(EvilPatch("in"), "symmetry")
    with pytest.raises(ValueError, match="inconnue"):
        make_simple_boundary("patch", EvilKind("symmetry"))
    with pytest.raises(ValueError, match="patch"):
        make_simple_boundary("x" * 257, "symmetry")
    with pytest.raises(ValueError, match="patch"):
        make_simple_boundary("in\u202elet", "symmetry")
    # The unknown-kind message must not echo an unbounded raw kind.
    with pytest.raises(ValueError, match="inconnue") as excinfo:
        make_simple_boundary("patch", "y" * 100_000)
    assert len(str(excinfo.value)) < 200
    # A float subclass is read through the C slot: its stored value is
    # used and its hostile __float__ never runs (perimeter convention).
    spec = make_simple_boundary(
        "in", "velocity-inlet", velocity=(HostileFloat(1.0), 0.0, 0.0)
    )
    assert spec.velocity_vector == [1.0, 0.0, 0.0]
    spec = make_simple_boundary("out", "pressure-outlet", pressure_pa=HostileFloat(2.0))
    assert spec.pressure == 2.0
    with pytest.raises(ValueError, match="vitesse"):
        make_simple_boundary("in", "velocity-inlet", velocity=RaisingVelocity())
    with pytest.raises(ValueError, match="vitesse"):
        make_simple_boundary("in", "velocity-inlet", velocity=endless_velocity())
