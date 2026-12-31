"""Strict contracts for solver-state presentation and the methods catalog."""

import pytest
from cfdx.modern_methods import (
    MethodInfo,
    compare_methods,
    method_by_key,
    methods_for_family,
    search_methods,
)
from cfdx.solver_states import (
    CONVERGENCE_STATUS_VIEWS,
    SESSION_STATE_VIEWS,
    SolverStateView,
    convergence_status_view,
    session_state_view,
    unknown_state_view,
)


def test_state_views_cannot_be_rewritten_to_fake_convergence() -> None:
    with pytest.raises(TypeError):
        SESSION_STATE_VIEWS["RUNNING"] = SESSION_STATE_VIEWS["CONVERGED"]  # type: ignore[index]
    with pytest.raises(TypeError):
        CONVERGENCE_STATUS_VIEWS["RUNNING"] = SESSION_STATE_VIEWS["CONVERGED"]  # type: ignore[index]
    assert not session_state_view("RUNNING").converged


@pytest.mark.parametrize(
    "value", [["RUNNING"], {"state": "RUNNING"}, None, 123, b"RUNNING", ""]
)
def test_unrecognized_state_values_never_crash_or_coerce(value: object) -> None:
    for lookup in (session_state_view, convergence_status_view):
        view = lookup(value)  # type: ignore[arg-type]
        assert view.marker == "?"
        assert not view.converged
        assert not view.terminal


def test_unknown_state_text_is_display_safe_and_bounded() -> None:
    view = unknown_state_view("X\x1b[31mRED\ud800")
    assert "\x1b" not in view.label
    view.label.encode("utf-8")
    assert len(unknown_state_view("X" * 10_000).label) <= 128
    assert unknown_state_view("   ").label == "(empty)"

    class Broken:
        def __str__(self) -> str:
            raise RuntimeError("boom")

    assert unknown_state_view(Broken()).label == "<Broken>"


@pytest.mark.parametrize(
    "kwargs",
    [
        {"key": 123},
        {"label": None},
        {"marker": ["x"]},
        {"token": 5},
        {"token": "red"},
        {"converged": "yes"},
        {"terminal": 1},
        {"converged": True},  # converged but not terminal
        {"label": "bad\x1b[31m"},
    ],
)
def test_solver_state_view_rejects_garbage(kwargs: dict) -> None:
    fields = {"key": "X", "label": "X", "marker": "?", "token": "status.warning"}
    fields.update(kwargs)
    with pytest.raises(ValueError):
        SolverStateView(**fields)  # type: ignore[arg-type]


def _method(**overrides: object) -> MethodInfo:
    fields: dict[str, object] = {
        "key": "TEST",
        "family": "Family",
        "label": "Test",
        "integration": "Adapter mapping exists",
        "purpose": "Purpose.",
        "qualification": "Qualify it.",
        "reference": "https://example.invalid/doc",
    }
    fields.update(overrides)
    return MethodInfo(**fields)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    "overrides",
    [
        {"key": 123},
        {"key": "lower"},
        {"family": None},
        {"label": ["x"]},
        {"integration": "Production ready"},
        {"purpose": True},
        {"qualification": b"bytes"},
        {"reference": "http://example.invalid/doc"},
        {"reference": "https://example.invalid/a b"},
        {"purpose": "bad\x00text"},
        {"label": ""},
    ],
)
def test_method_info_rejects_garbage_and_production_claims(
    overrides: dict,
) -> None:
    with pytest.raises(ValueError):
        _method(**overrides)


@pytest.mark.parametrize(
    "call",
    [
        lambda: methods_for_family(None),  # type: ignore[arg-type]
        lambda: methods_for_family(["x"]),  # type: ignore[arg-type]
        lambda: method_by_key(None),  # type: ignore[arg-type]
        lambda: search_methods(None),  # type: ignore[arg-type]
        lambda: search_methods(family=None),  # type: ignore[arg-type]
        lambda: search_methods(integration=["all"]),  # type: ignore[arg-type]
        lambda: compare_methods(None, None),  # type: ignore[arg-type]
        lambda: compare_methods(["AMG"], "AMG"),  # type: ignore[arg-type]
    ],
)
def test_catalog_lookups_reject_non_string_filters(call: object) -> None:
    with pytest.raises(ValueError):
        call()  # type: ignore[operator]


def test_catalog_valid_lookups_unchanged() -> None:
    assert method_by_key("AMG").key == "AMG"
    with pytest.raises(KeyError):
        method_by_key("amg")
    assert methods_for_family("No such family") == ()
    assert search_methods("xxxxx") == ()
    with pytest.raises(ValueError, match="different numerical methods"):
        compare_methods("AMG", "AMG")


def test_state_lookup_survives_hostile_str_subclass() -> None:
    class Evil(str):
        def __hash__(self) -> int:
            raise RuntimeError("boom")

    for lookup in (session_state_view, convergence_status_view):
        view = lookup(Evil("CONVERGED"))  # type: ignore[arg-type]
        assert view.marker == "?"
        assert not view.converged


def test_state_view_rejects_padded_text_and_unknown_is_trimmed() -> None:
    fields = {"key": "X", "label": " padded ", "marker": "?", "token": "status.warning"}
    with pytest.raises(ValueError):
        SolverStateView(**fields)
    assert unknown_state_view("  SOMETHING_NEW  ").label == "SOMETHING_NEW"


def test_state_views_judge_exact_text_and_unknown_never_crashes() -> None:
    class Hostile(str):
        def strip(self, *args: object) -> str:
            raise RuntimeError("strip boom")

        def __hash__(self) -> int:
            raise RuntimeError("hash boom")

    class Liar(str):
        def strip(self, *args: object) -> str:
            return str(self)

        def __len__(self) -> int:
            return 1

        def __eq__(self, other: object) -> bool:
            return True

        __hash__ = str.__hash__  # type: ignore[assignment]

    # Hostile subclasses are judged on their stored text, stored exact.
    view = SolverStateView(
        Hostile("X"), Hostile("Label"), Hostile("?"), Hostile("status.warning")
    )
    assert type(view.key) is str and type(view.token) is str
    hash(view)
    assert unknown_state_view(Hostile("SOMETHING")).label == "SOMETHING"
    assert not session_state_view(Hostile("CONVERGED")).converged

    # A lying subclass cannot bypass blank/length/marker limits.
    for fields in (
        {"key": Liar("   ")},
        {"key": Liar("  X" + "Y" * 5000)},
        {"marker": Liar("?" * 100)},
        {"token": "a." + "b" * 1000},
        {"key": "X\u2028Y"},
        {"label": "X\u2029Y"},
    ):
        merged = {"key": "X", "label": "X", "marker": "?", "token": "status.warning"}
        merged.update(fields)
        with pytest.raises(ValueError):
            SolverStateView(**merged)  # type: ignore[arg-type]

    # Line/paragraph separators are display-unsafe in unknown values too.
    for separator in ("\u2028", "\u2029"):
        assert separator not in unknown_state_view(f"X{separator}Y").label

    # A broken __str__ whose type name also raises still surfaces unknown.
    class BadNameMeta(type):
        @property
        def __name__(cls) -> str:  # type: ignore[override]
            raise RuntimeError("name boom")

    class Broken(metaclass=BadNameMeta):
        def __str__(self) -> str:
            raise RuntimeError("str boom")

    view = unknown_state_view(Broken())
    assert view.marker == "?" and not view.converged

    class ReturnsHostile:
        def __str__(self) -> str:
            return Hostile("SOMETHING")

    assert unknown_state_view(ReturnsHostile()).label == "SOMETHING"
