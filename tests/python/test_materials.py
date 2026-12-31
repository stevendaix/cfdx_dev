import pytest
from cfdx.materials import MaterialSpec


def test_material_properties_have_physical_units():
    m = MaterialSpec("air", 1.2, 1.8e-5, 1005, 0.026)
    m.validate()
    units = {p.name: p.unit for p in m.parameters()}
    assert units["density"] == "kg/m^3"
    assert units["conductivity"] == "W/(m K)"


def test_material_rejects_nonphysical_values():
    with pytest.raises(ValueError, match="density"):
        MaterialSpec("bad", 0, 1e-3).validate()
    with pytest.raises(ValueError, match="specific heat"):
        MaterialSpec("bad", 1, 1e-3, 0).validate()


def test_material_spec_rejects_malformed_types_with_value_error() -> None:
    import pytest

    for spec in (
        MaterialSpec(None, 1.0, 1.0),
        MaterialSpec("air", "1.2", 1.0),
        MaterialSpec("air", float("nan"), 1.0),
        MaterialSpec("air", True, 1.0),
    ):
        with pytest.raises(ValueError):
            spec.validate()


def test_material_spec_rejects_unserializable_name_and_huge_values() -> None:
    for spec in (
        MaterialSpec("a\ud800", 1.0, 1.0),
        MaterialSpec("a\nb", 1.0, 1.0),
        MaterialSpec("air", 10**400, 1.0),
    ):
        with pytest.raises(ValueError):
            spec.validate()


def test_material_spec_rejects_padded_name() -> None:
    with pytest.raises(ValueError, match="surrounding whitespace"):
        MaterialSpec(" air ", 1.2, 1.0).validate()
    # Inner spaces stay valid: only padding aliases another material.
    MaterialSpec("dry air", 1.2, 1.0).validate()


def test_material_spec_rejects_unclean_or_unbounded_name() -> None:
    for name in (
        "a\u2028b",  # line separator
        "a\u2029b",  # paragraph separator
        "a\u200bb",  # zero-width space (format character)
        "a\u202eb",  # bidi override (format character)
        "a\x85b",  # C1 control
        "a" * 1025,
    ):
        with pytest.raises(ValueError, match="clean bounded"):
            MaterialSpec(name, 1.0, 1.0).validate()


def test_material_spec_rejects_hostile_subclasses_with_value_error() -> None:
    class HostileStr(str):
        def strip(self, *args):
            raise RuntimeError("boom")

    class HostileFloat(float):
        def __le__(self, other):
            raise RuntimeError("boom")

        __lt__ = __le__

    class HostileInt(int):
        def __le__(self, other):
            raise RuntimeError("boom")

    for spec in (
        MaterialSpec(HostileStr("air"), 1.0, 1.0),
        MaterialSpec("air", HostileFloat(1.0), 1.0),
        MaterialSpec("air", HostileInt(1), 1.0),
        MaterialSpec("air", 1.0, HostileFloat(1.0)),
        MaterialSpec("air", 1.0, HostileInt(1)),
        MaterialSpec("air", 1.0, 1.0, HostileFloat(1000.0)),
        MaterialSpec("air", 1.0, 1.0, HostileInt(1000)),
        MaterialSpec("air", 1.0, 1.0, 1000.0, HostileFloat(0.0)),
        MaterialSpec("air", 1.0, 1.0, 1000.0, HostileInt(0)),
    ):
        with pytest.raises(ValueError):
            spec.validate()
