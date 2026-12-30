"""Hostile/mutated-input regressions for the numerical selection boundary.

The schema bounds these fields at construction, but a mutated scheme must
still fail closed: exact text only, bounded error echoes, and recorded
unmapped settings that can neither vanish nor forge report lines.
"""

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "cfdx" / "python"))

from cfdx.io.numerical_selection import (
    build_numerical_selection,
    validate_numerical_selection,
)
from cfdx.io.schema import NumericalScheme


def _mutated(**kwargs):
    scheme = NumericalScheme()
    for name, value in kwargs.items():
        object.__setattr__(scheme, name, value)
    return scheme


class _EvilStr(str):
    def strip(self, *args):
        raise RuntimeError("evil strip")

    def lower(self):
        raise RuntimeError("evil lower")


class _EvilBool:
    def __bool__(self):
        raise RuntimeError("evil bool")

    def __repr__(self):
        raise RuntimeError("evil repr")


def test_numerics_argument_must_be_exact_scheme():
    for bad in (None, object(), {"gradient_operator": "least_squares"}):
        with pytest.raises(TypeError, match="must be a NumericalScheme"):
            build_numerical_selection(bad)
        with pytest.raises(TypeError, match="must be a NumericalScheme"):
            validate_numerical_selection(bad)


def test_hostile_text_subclass_and_hooks_fail_closed():
    scheme = _mutated(gradient_operator=_EvilStr("least_squares"))
    selection = build_numerical_selection(scheme)
    assert all(entry.family != "gradient" for entry in selection.entries)
    assert validate_numerical_selection(scheme) == [
        "invalid numerical setting for gradient: _EvilStr"
    ]

    scheme = _mutated(linear_solver=_EvilBool())
    selection = build_numerical_selection(scheme)
    assert all(entry.family != "linear_solver" for entry in selection.entries)
    assert validate_numerical_selection(scheme) == [
        "invalid numerical setting for linear_solver: _EvilBool"
    ]


def test_unbounded_or_dirty_field_text_is_not_echoed():
    scheme = _mutated(gradient_operator="x" * 1_000_000)
    errors = validate_numerical_selection(scheme)
    assert errors == [
        "invalid numerical setting for gradient: text exceeds 4096 characters"
    ]
    assert all(
        entry.family != "gradient"
        for entry in build_numerical_selection(scheme).entries
    )

    scheme = _mutated(gradient_operator="bad\x1b[31m\nforged")
    assert validate_numerical_selection(scheme) == [
        (
            "invalid numerical setting for gradient: "
            "text contains control or format characters"
        )
    ]

    scheme = _mutated(gradient_operator="bad\ud800")
    assert validate_numerical_selection(scheme) == [
        "invalid numerical setting for gradient: text must be encodable as UTF-8"
    ]


def test_recorded_unmapped_settings_must_be_exact_bounded_list():
    for bad in ("convection: JST", None, {"convection": "JST"}):
        errors = validate_numerical_selection(_mutated(unmapped_settings=bad))
        assert len(errors) == 1
        assert errors[0].startswith("invalid unmapped numerical settings:")

    class EvilList(list):
        def __iter__(self):
            raise RuntimeError("evil iter")

    errors = validate_numerical_selection(
        _mutated(unmapped_settings=EvilList(["convection: JST"]))
    )
    assert len(errors) == 1
    assert errors[0].startswith("invalid unmapped numerical settings:")


def test_recorded_unmapped_entries_neither_vanish_nor_forge():
    scheme = _mutated(
        unmapped_settings=[
            123,
            None,
            b"convection: JST",
            _EvilStr("convection: JST"),
            "convection: " + "y" * 1_000_000,
            "convection: JST\x1b[31m\nforged",
        ]
    )
    errors = validate_numerical_selection(scheme)
    assert errors == ["invalid unmapped numerical setting entries: 6"]
    assert all(len(error) < 200 for error in errors)


def test_recorded_unmapped_excess_is_aggregated():
    scheme = _mutated(unmapped_settings=[f"family{i}: x" for i in range(100_005)])
    errors = validate_numerical_selection(scheme)
    assert len(errors) == 100_001
    assert errors[-1] == (
        "unmapped numerical settings exceed 100000 entries: "
        "5 additional entries not reported"
    )


def test_missing_field_after_mutation_is_invalid_not_attribute_error():
    scheme = NumericalScheme()
    object.__delattr__(scheme, "gradient_operator")
    selection = build_numerical_selection(scheme)
    assert all(entry.family != "gradient" for entry in selection.entries)
    assert validate_numerical_selection(scheme) == [
        "invalid numerical setting for gradient: missing"
    ]


def test_legitimate_values_still_map_and_report():
    scheme = NumericalScheme(
        gradient_operator=" Least-Squares ",
        momentum_scheme="",
        unmapped_settings=["convection: 'JST'", "", "convection: 'JST'"],
    )
    selection = build_numerical_selection(scheme)
    assert ("gradient", "numerics.gradient.least_squares") in [
        (entry.family, entry.configuration_key) for entry in selection.entries
    ]
    assert validate_numerical_selection(scheme) == [
        "unmapped numerical setting for convection: 'JST'"
    ]
