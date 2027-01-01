from __future__ import annotations

import pytest
from cfdx.application.postprocessing import (
    PostProcessingRegistry,
    PostProcessingSpec,
    execute_derived,
)


def _spec(**overrides: object) -> PostProcessingSpec:
    values: dict[str, object] = {
        "stable_id": "derived:test",
        "name": "Test quantity",
        "category": "derived_field",
        "units": "m/s",
        "inputs": ("U",),
        "availability": "available",
        "computation_owner": "test.owner",
        "validation_status": "implemented",
    }
    values.update(overrides)
    return PostProcessingSpec(**values)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    "overrides",
    [
        {"stable_id": 123},
        {"stable_id": " derived:test"},
        {"stable_id": "derived:test\n"},
        {"stable_id": "derived:te st"},
        {"name": ["Test"]},
        {"name": "  "},
        {"category": ["derived_field"]},
        {"units": 123},
        {"units": ""},
        {"inputs": "U"},
        {"inputs": None},
        {"inputs": (1,)},
        {"inputs": ("U", "U")},
        {"availability": ["available"]},
        {"validation_status": None},
        {"computation_owner": 123},
        {"computation_owner": "test owner"},
    ],
)
def test_spec_rejects_malformed_metadata(overrides: dict[str, object]) -> None:
    with pytest.raises(ValueError):
        _spec(**overrides)


def test_spec_inputs_list_is_copied_to_tuple() -> None:
    inputs = ["U"]
    spec = _spec(inputs=inputs)
    inputs.append("V")
    assert spec.inputs == ("U",)


def test_registry_rejects_duck_typed_spec_and_bad_lookups() -> None:
    registry = PostProcessingRegistry()
    with pytest.raises(ValueError):
        registry.register(object())  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        registry.get(["derived:test"])  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        registry.by_category(["probe"])  # type: ignore[arg-type]
    with pytest.raises(KeyError):
        registry.get("derived:missing")


def test_registry_extend_is_atomic() -> None:
    registry = PostProcessingRegistry()
    registry.register(_spec())
    with pytest.raises(ValueError, match="already registered"):
        registry.extend([_spec(stable_id="derived:new"), _spec()])
    assert [spec.stable_id for spec in registry.all()] == ["derived:test"]
    with pytest.raises(ValueError, match="already registered"):
        registry.extend([_spec(stable_id="derived:a"), _spec(stable_id="derived:a")])
    assert [spec.stable_id for spec in registry.all()] == ["derived:test"]
    with pytest.raises(ValueError):
        registry.extend("abc")  # type: ignore[arg-type]


def test_registry_copies_initial_specs() -> None:
    initial = {"derived:test": _spec()}
    registry = PostProcessingRegistry(_specs=initial)
    initial["derived:other"] = _spec(stable_id="derived:other")
    assert [spec.stable_id for spec in registry.all()] == ["derived:test"]
    with pytest.raises(ValueError):
        PostProcessingRegistry(_specs={"wrong:key": _spec()})


class _Dataset:
    def __init__(self, value: object) -> None:
        self._value = value

    def get(self, name: str) -> object:
        return self._value

    def names(self) -> tuple[str, ...]:
        return ("U",)


@pytest.mark.parametrize(
    "value",
    [
        [[1.0, 0.0, 0.0], "345"],
        [["3", "4", "0"]],
        [[True, 0.0, 0.0]],
        [[10**400, 0.0, 0.0]],
        [[float("nan"), 0.0, 0.0]],
        [[float("inf"), 0.0, 0.0]],
        [[1.0, 0.0, 0.0], 2.0],
    ],
)
def test_execute_derived_rejects_coerced_components(value: object) -> None:
    with pytest.raises((TypeError, ValueError)):
        execute_derived("derived:u_magnitude", _Dataset(value))  # type: ignore[arg-type]


def test_execute_derived_valid_and_bad_id() -> None:
    assert execute_derived(
        "derived:u_magnitude",
        _Dataset(((3.0, 4.0, 0.0),)),  # type: ignore[arg-type]
    ) == (5.0,)
    with pytest.raises(ValueError):
        execute_derived(["derived:u_magnitude"], _Dataset([[1.0, 0.0, 0.0]]))  # type: ignore[arg-type]
    with pytest.raises(KeyError):
        execute_derived("derived:unknown", _Dataset([[1.0, 0.0, 0.0]]))  # type: ignore[arg-type]


def test_postprocessing_rejects_unclean_unbounded_and_hostile() -> None:
    class EvilStr(str):
        def __hash__(self) -> int:
            raise RuntimeError("hash boom")

        def strip(self, *args: object) -> str:
            raise RuntimeError("strip boom")

    class EvilList(list):  # type: ignore[type-arg]
        def __iter__(self):  # type: ignore[no-untyped-def]
            raise RuntimeError("iter boom")

    class EvilDict(dict):  # type: ignore[type-arg]
        def items(self):  # type: ignore[no-untyped-def,override]
            raise RuntimeError("items boom")

    class EvilFloat(float):
        def __float__(self) -> float:
            raise RuntimeError("float boom")

    # Displayed name: line/paragraph separators and unbounded text were
    # accepted, unlike the results contracts frontends render alongside.
    for overrides in (
        {"name": "a\u2028b"},
        {"name": "a\u2029b"},
        {"name": "x" * 100_000},
        {"stable_id": "x" * 100_000},
        {"inputs": tuple(f"f{i}" for i in range(50_000))},
        {"inputs": ("x" * 100_000,)},
        {"computation_owner": "x" * 100_000},
        {"name": EvilStr("Test")},
        {"category": EvilStr("derived_field")},
        {"category": "x" * 100_000},
        {"inputs": EvilList(["U"])},
    ):
        with pytest.raises(ValueError) as caught:
            _spec(**overrides)
        assert len(str(caught.value)) < 200

    registry = PostProcessingRegistry()
    registry.register(_spec())
    with pytest.raises(ValueError):
        registry.get(EvilStr("derived:test"))  # type: ignore[arg-type]
    with pytest.raises(KeyError) as caught:
        registry.get("x" * 100_000)
    assert len(str(caught.value)) < 200
    with pytest.raises(ValueError):
        registry.by_category(EvilStr("probe"))  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        PostProcessingRegistry(_specs=EvilDict())  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        PostProcessingRegistry().extend(EvilList([_spec()]))  # type: ignore[arg-type]

    def hostile_batch():  # type: ignore[no-untyped-def]
        yield _spec(stable_id="derived:a")
        raise RuntimeError("gen boom")

    empty = PostProcessingRegistry()
    with pytest.raises(ValueError):
        empty.extend(hostile_batch())  # type: ignore[arg-type]
    assert empty.all() == ()
    with pytest.raises(ValueError):
        PostProcessingRegistry().extend(
            [_spec(stable_id=f"derived:{i}") for i in range(50_000)]
        )

    with pytest.raises(ValueError):
        execute_derived(EvilStr("derived:u_magnitude"), _Dataset([[1.0, 0.0, 0.0]]))  # type: ignore[arg-type]
    with pytest.raises(KeyError) as caught:
        execute_derived("x" * 100_000, _Dataset([[1.0, 0.0, 0.0]]))  # type: ignore[arg-type]
    assert len(str(caught.value)) < 200
    for value in (
        EvilList([[1.0, 0.0, 0.0]]),
        [EvilList([1.0, 0.0, 0.0])],
        [[EvilFloat(1.0), 0.0, 0.0]],
    ):
        with pytest.raises((TypeError, ValueError)):
            execute_derived("derived:u_magnitude", _Dataset(value))  # type: ignore[arg-type]
