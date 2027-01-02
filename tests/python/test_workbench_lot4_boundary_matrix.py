import pytest
from cfdx.boundary_editor import apply_boundary_condition, boundary_runtime_support
from cfdx.boundary_matrix import (
    FIELD_UNITS,
    boundary_matrix,
    field_rows,
    remove_field_condition,
    setup_advice,
)
from cfdx.boundary_setup import validate_boundary_definition


def _scalar(field, value):
    return apply_boundary_condition(
        {}, patch_type="outlet", field=field, mode="FIXED_VALUE", value=value
    )


def test_pressure_and_temperature_rows_have_explicit_units():
    pressure = _scalar("pressure", 101325.0)
    staged = apply_boundary_condition(
        pressure,
        patch_type="outlet",
        field="temperature",
        mode="FIXED_VALUE",
        value=300.0,
    )
    rows = field_rows("exit", staged)
    assert [(r.field, r.value, r.units) for r in rows] == [
        ("pressure", "101325", "Pa"),
        ("temperature", "300", "K"),
    ]
    assert all(not row.native_supported for row in rows)
    assert "native run blocked" in " ".join(setup_advice({"exit": staged}))
    assert FIELD_UNITS["omega"] == "1/s"


def test_field_removal_is_transactional_and_collapses_to_native_wire_shape():
    pressure = _scalar("pressure", 101325)
    pressure["private_extension"] = {"x": [1]}
    staged = apply_boundary_condition(
        pressure,
        patch_type="outlet",
        field="temperature",
        mode="FIXED_VALUE",
        value=310.0,
    )
    original = dict(staged)
    result = remove_field_condition(staged, "temperature")
    assert staged == original
    assert result == pressure
    assert boundary_runtime_support(result)[0]
    validate_boundary_definition(result)


def test_removing_last_field_does_not_invent_a_default():
    result = remove_field_condition(_scalar("pressure", 0), "pressure")
    assert result == {"type": "outlet"}
    assert any(
        "no explicit field" in message for message in setup_advice({"out": result})
    )


def test_geometry_and_mesh_patch_coverage_advice():
    boundaries = {"sym": {"type": "symmetry"}, "out": _scalar("pressure", 0)}
    assert boundary_matrix(boundaries)[0].patch == "out"
    advice = setup_advice(boundaries, mesh_patch_names=("wall", "out"))
    assert any("Configured patches absent" in item for item in advice)
    assert any("without explicit editor settings" in item for item in advice)


@pytest.mark.parametrize("name", ["not-configured", "temperature"])
def test_removing_nonexistent_field_is_rejected(name):
    with pytest.raises(ValueError, match="not configured"):
        remove_field_condition(_scalar("pressure", 1), name)


def test_bad_staged_vector_never_treated_as_native_mapping():
    staged = {
        "type": "inlet",
        "fields": ["velocity", "pressure"],
        "field_conditions": {
            "velocity": {"velocity_type": "FIXED_VALUE", "velocity_value": [1, 2]}
        },
    }
    with pytest.raises(ValueError, match="velocity"):
        field_rows("inlet", staged)


def test_direct_launch_and_restart_block_staged_boundary_before_process(tmp_path):
    import sys

    from cfdx import CFDXSession, ExecutionController, SolverRunner

    original = _scalar("pressure", 101325.0)
    staged = apply_boundary_condition(
        original,
        patch_type="outlet",
        field="temperature",
        mode="FIXED_VALUE",
        value=298.0,
    )
    session = CFDXSession()
    session.case.boundaries["exit"] = staged
    controller = ExecutionController(
        session, SolverRunner([sys.executable, "-c", "pass"])
    )
    with pytest.raises(ValueError, match="exit.*multi-field"):
        controller.start()
    assert session.state.value == "CREATED"
    assert controller.runner._thread is None

    dat = tmp_path / "checkpoint.dat"
    dat.write_bytes(b"test checkpoint")
    with pytest.raises(ValueError, match="exit.*multi-field"):
        controller.restart(dat)
    assert session.state.value == "CREATED"
    assert controller.runner._thread is None


def test_setup_advice_rejects_malformed_names_and_field_list() -> None:
    import pytest

    advice = setup_advice({"inlet": {"type": "inlet", "fields": 123}})
    assert any("invalid field list" in message for message in advice)
    with pytest.raises(ValueError, match="mesh patch names"):
        setup_advice({"inlet": {"type": "inlet", "fields": []}}, "inlet")
    with pytest.raises(ValueError, match="patch names"):
        setup_advice({1: {"type": "inlet", "fields": []}}, ("inlet",))


def test_matrix_rejects_unknown_modes_and_huge_components():
    with pytest.raises(ValueError, match="unsupported pressure"):
        field_rows(
            "out",
            {
                "type": "outlet",
                "fields": ["pressure"],
                "scalar_type": "GARBAGE",
                "value": 3,
            },
        )
    with pytest.raises(ValueError, match="non-finite velocity"):
        field_rows(
            "in",
            {
                "type": "inlet",
                "fields": ["velocity"],
                "velocity_type": "FIXED_VALUE",
                "velocity_value": [10**400, 0, 0],
            },
        )
    # Wall-specific scalar modes remain valid display rows.
    rows = field_rows(
        "wall",
        {"type": "wall", "fields": ["k"], "scalar_type": "WALL_K_ZERO", "value": 0},
    )
    assert rows[0].mode == "WALL_K_ZERO"


def test_matrix_and_advice_reject_malformed_containers():
    with pytest.raises(ValueError, match="patch names"):
        boundary_matrix({1: {"type": "outlet"}, "a": {"type": "outlet"}})
    with pytest.raises(ValueError, match="field is not configured"):
        remove_field_condition(
            {"type": "outlet", "fields": [{"x": 1}, "pressure"]}, "pressure"
        )
    assert any(
        "invalid patch type" in item for item in setup_advice({"a": {"type": ["wall"]}})
    )
    assert any(
        "invalid boundary field list" in item
        for item in setup_advice({"a": {"type": "outlet", "fields": ["bogus"]}})
    )


def test_matrix_rejects_padded_format_and_huge_patch_names():
    boundary = {
        "type": "outlet",
        "fields": ["pressure"],
        "scalar_type": "FIXED_VALUE",
        "value": 1,
    }
    for name in (" inlet ", "in\u202elet", "x" * 257):
        with pytest.raises(ValueError, match="patch"):
            field_rows(name, boundary)
    with pytest.raises(ValueError, match="mesh patch names"):
        setup_advice({"out": boundary}, mesh_patch_names=(" out ",))


def test_matrix_rejects_hostile_str_subclasses():
    class BadStr(str):
        def __hash__(self):
            raise RuntimeError("hash boom")

    with pytest.raises(ValueError, match="invalid patch type"):
        field_rows("out", {"type": BadStr("outlet"), "fields": []})
    with pytest.raises(ValueError, match="field names"):
        field_rows("out", {"type": "outlet", "fields": [BadStr("pressure")]})
    with pytest.raises(ValueError, match="unsupported pressure"):
        field_rows(
            "out",
            {
                "type": "outlet",
                "fields": ["pressure"],
                "scalar_type": BadStr("FIXED_VALUE"),
                "value": 1,
            },
        )
    with pytest.raises(ValueError, match="mesh patch names"):
        setup_advice({}, mesh_patch_names=[BadStr("out")])


@pytest.mark.parametrize(
    "remaining",
    [
        {"scalar_type": "FIXED_VALUE"},
        {"scalar_type": "GARBAGE", "value": "hot"},
        {"scalar_type": "FIXED_VALUE", "value": 300, "evil_key": "x"},
        {"value": 300},
    ],
)
def test_remove_field_rejects_incomplete_remaining_condition(remaining):
    staged = {
        "type": "outlet",
        "fields": ["pressure", "temperature"],
        "field_conditions": {
            "pressure": {"scalar_type": "FIXED_VALUE", "value": 1, "gradient": 0},
            "temperature": remaining,
        },
    }
    original = {
        **staged,
        "field_conditions": dict(staged["field_conditions"]),
    }
    with pytest.raises(ValueError):
        remove_field_condition(staged, "pressure")
    assert staged == original


def test_remove_field_rejects_invalid_patch_type():
    with pytest.raises(ValueError, match="must not declare"):
        remove_field_condition(
            {
                "type": "symmetry",
                "fields": ["pressure", "temperature"],
                "field_conditions": {
                    "temperature": {
                        "scalar_type": "FIXED_VALUE",
                        "value": 300,
                        "gradient": 0,
                    }
                },
            },
            "pressure",
        )
    with pytest.raises(ValueError, match="invalid patch type"):
        remove_field_condition({"type": "garbage", "fields": ["pressure"]}, "pressure")


def _fixed(value):
    return {"scalar_type": "FIXED_VALUE", "value": value, "gradient": 0.0}


@pytest.mark.parametrize(
    ("boundary", "field", "match"),
    [
        # A third staged condition for an undeclared field is invisible
        # in the matrix; removing a declared field must not drop it and
        # launder the boundary into an apparently valid one.
        (
            {
                "type": "outlet",
                "fields": ["pressure", "temperature"],
                "field_conditions": {
                    "pressure": _fixed(1),
                    "temperature": _fixed(300),
                    "k": _fixed(0.01),
                },
            },
            "temperature",
            "undeclared",
        ),
        (
            {
                "type": "outlet",
                "fields": ["pressure", "temperature", "k"],
                "field_conditions": {
                    "pressure": _fixed(1),
                    "temperature": _fixed(300),
                    "k": _fixed(0.01),
                    "omega": _fixed(10),
                },
            },
            "k",
            "undeclared",
        ),
        (
            {
                "type": "wall",
                "fields": ["velocity"],
                "velocity_type": "FIXED_VALUE",
                "velocity_value": [0, 0, 0],
                "field_conditions": {"pressure": _fixed(999)},
            },
            "velocity",
            "undeclared",
        ),
        # A malformed staged container must not vanish with the last field.
        (
            {
                "type": "outlet",
                "fields": ["pressure"],
                **_fixed(5),
                "field_conditions": "junk",
            },
            "pressure",
            "staged field conditions",
        ),
        # Stray legacy keys are a condition the matrix does not display.
        (
            {
                "type": "inlet",
                "fields": ["pressure", "temperature"],
                "field_conditions": {
                    "pressure": _fixed(1),
                    "temperature": _fixed(300),
                },
                "velocity_type": "FIXED_VALUE",
                "velocity_value": [9, 0, 0],
            },
            "temperature",
            "legacy",
        ),
        (
            {
                "type": "wall",
                "fields": ["velocity"],
                "velocity_type": "FIXED_VALUE",
                "velocity_value": [0, 0, 0],
                **_fixed(999),
            },
            "velocity",
            "legacy",
        ),
        # Legacy keys duplicating a staged single field may disagree
        # with it; neither representation may silently win by deletion.
        (
            {
                "type": "outlet",
                "fields": ["pressure"],
                **_fixed(5),
                "field_conditions": {"pressure": _fixed(7)},
            },
            "pressure",
            "legacy",
        ),
    ],
)
def test_remove_field_rejects_undeclared_or_stray_condition_data(
    boundary, field, match
):
    import copy

    original = copy.deepcopy(boundary)
    with pytest.raises(ValueError, match=match):
        remove_field_condition(boundary, field)
    assert boundary == original


def test_remove_field_keeps_canonical_single_field_shapes():
    # Empty staged container beside the legacy shape, and a lone staged
    # entry, are the removed field's own condition: removal stays legal.
    assert remove_field_condition(
        {
            "type": "outlet",
            "fields": ["pressure"],
            **_fixed(5),
            "field_conditions": {},
        },
        "pressure",
    ) == {"type": "outlet"}
    assert remove_field_condition(
        {
            "type": "outlet",
            "fields": ["pressure"],
            "field_conditions": {"pressure": _fixed(5)},
        },
        "pressure",
    ) == {"type": "outlet"}


def test_patch_field_row_rejects_garbage_direct_construction():
    from cfdx.boundary_matrix import PatchFieldRow

    with pytest.raises(ValueError):
        PatchFieldRow("", "", "", "", "", "", "yes", None)


def test_matrix_boundary_inputs_fail_closed_on_hostile_objects():
    from collections.abc import Mapping

    from cfdx.boundary_matrix import PatchFieldRow

    class HostileFloat(float):
        def __float__(self):
            raise RuntimeError("boom")

    class HostileList(list):
        def __iter__(self):
            raise RuntimeError("boom")

    class HostileMapping(Mapping):
        def __getitem__(self, key):
            raise RuntimeError("boom")

        def __iter__(self):
            return iter(["type"])

        def __len__(self):
            return 1

    # Hostile numeric subclass: exact stored value is used, no raw error.
    rows = field_rows(
        "out",
        {
            "type": "outlet",
            "fields": HostileList(["pressure"]),
            "scalar_type": "FIXED_VALUE",
            "value": HostileFloat(2.0),
            "gradient": 0.0,
        },
    )
    assert rows[0].value == "2"
    # Hostile containers/iterables become labeled ValueError.
    with pytest.raises(ValueError, match="mapping"):
        field_rows("out", HostileMapping())
    with pytest.raises(ValueError, match="patch names"):
        boundary_matrix(HostileMapping())

    def hostile_names():
        raise RuntimeError("boom")
        yield "out"

    with pytest.raises(ValueError, match="mesh patch names"):
        setup_advice({}, hostile_names())
    # Line/paragraph separators are format spoofing in displayed names.
    with pytest.raises(ValueError, match="patch name"):
        field_rows("a\u2028b", _scalar("pressure", 1))
    # Direct rows enforce the same clean/bounded text contract.
    for value, units, note in [
        ("1\u202e999", "Pa", "note"),
        ("9" * 129, "Pa", "note"),
        ("1", "Pa", "n" * 513),
        ("1", "Pa\u202e", "note"),
    ]:
        with pytest.raises(ValueError, match="invalid patch field row"):
            PatchFieldRow(
                "out", "outlet", "pressure", "FIXED_VALUE", value, units, True, note
            )


def test_matrix_bounds_collections_and_does_not_alias_metadata():
    from collections.abc import Mapping

    # The mesh-name cap must hold for list/tuple too, not only for
    # generators, and duplicate mesh names are not silently merged.
    too_many = [f"p{i}" for i in range(100_001)]
    for names in (too_many, tuple(too_many)):
        with pytest.raises(ValueError, match="mesh patch names"):
            setup_advice({}, names)
    with pytest.raises(ValueError, match="mesh patch names"):
        setup_advice({}, ["wall", "wall"])
    # Patch collections are bounded like the mesh catalogue, and a
    # mapping yielding the same patch twice must not let the second
    # definition silently win.
    huge = {f"p{i}": {"type": "symmetry", "fields": []} for i in range(100_001)}
    with pytest.raises(ValueError, match="patch names"):
        boundary_matrix(huge)
    with pytest.raises(ValueError, match="patch names"):
        setup_advice(huge)

    class DuplicatePatches(Mapping):
        def __getitem__(self, key):
            return {"type": "symmetry", "fields": []}

        def __iter__(self):
            return iter(["wall", "wall"])

        def __len__(self):
            return 2

    with pytest.raises(ValueError, match="patch names"):
        boundary_matrix(DuplicatePatches())
    # Advice stays displayable: name lists and per-patch warnings are
    # truncated with an explicit remainder count instead of producing
    # megabyte-sized messages for the panel label.
    advice = setup_advice({}, [f"patch_{i:05d}" for i in range(5_000)])
    assert len(advice) == 1
    assert len(advice[0]) < 2_000
    assert "more" in advice[0]
    many = {f"p{i:04d}": {"type": "outlet", "fields": []} for i in range(500)}
    advice = setup_advice(many)
    assert len(advice) <= 102
    assert any("more" in message for message in advice)
    # Removing a field must not alias nested metadata: mutating the
    # result may not rewrite the stored boundary it came from.
    meta = {"nested": {"x": 1}, "lst": [1, 2]}
    staged = {
        "type": "outlet",
        "fields": ["pressure", "temperature"],
        "field_conditions": {
            "pressure": {"scalar_type": "FIXED_VALUE", "value": 1, "gradient": 0},
            "temperature": {
                "scalar_type": "FIXED_VALUE",
                "value": 300,
                "gradient": 0,
            },
        },
        "meta": meta,
    }
    result = remove_field_condition(staged, "pressure")
    result["meta"]["nested"]["x"] = 99
    result["meta"]["lst"].append(3)
    assert meta == {"nested": {"x": 1}, "lst": [1, 2]}
