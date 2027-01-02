"""Strict contracts for application events, edit history, and properties."""

import math

import pytest
from cfdx.application.events import (
    ApplicationEvent,
    ApplicationStateChanged,
    EventBus,
    ProbeSampleReceived,
    ProjectChanged,
)
from cfdx.application.history import EditHistory, HistoryEntry
from cfdx.application.properties import (
    PropertyState,
    get_property,
    mesh_selection_properties,
    properties_for_selection,
    set_property,
)
from cfdx.mesh_model import MeshCatalog, MeshPatch, MeshRegion
from cfdx.probe_stream import ProbeStreamSample
from cfdx.setup_model import ParameterType

from cfdx import CFDXSession
from cfdx.application import Application


def _state():
    return Application(CFDXSession()).state


def _entry(label, log=None, fail_undo=False, fail_redo=False):
    def undo():
        if fail_undo:
            raise RuntimeError("undo failed")
        if log is not None:
            log.append(f"undo {label}")

    def redo():
        if fail_redo:
            raise RuntimeError("redo failed")
        if log is not None:
            log.append(f"redo {label}")

    return HistoryEntry(label, undo, redo)


# --- events ---


def test_event_requires_a_real_state_and_sample() -> None:
    with pytest.raises(TypeError, match="ApplicationState"):
        ProjectChanged(state=None)
    with pytest.raises(TypeError, match="ProbeStreamSample"):
        ProbeSampleReceived(_state(), sample=42)
    sample = ProbeStreamSample("p", "T", "K", 1, 0.1, 300.0)
    assert ProbeSampleReceived(_state(), sample).sample is sample


def test_subscribe_validates_type_and_callback_and_dedupes() -> None:
    bus = EventBus()
    calls = []
    with pytest.raises(TypeError, match="ApplicationEvent subclass"):
        bus.subscribe(int, calls.append)
    with pytest.raises(TypeError, match="callable"):
        bus.subscribe(ProjectChanged, 42)
    bus.subscribe(ProjectChanged, calls.append)
    bus.subscribe(ProjectChanged, calls.append)
    bus.publish(ProjectChanged(_state()))
    assert len(calls) == 1
    bus.unsubscribe(ProjectChanged, calls.append)
    bus.publish(ProjectChanged(_state()))
    assert len(calls) == 1


def test_publish_rejects_non_events_without_fanning_out() -> None:
    bus = EventBus()
    calls = []
    bus.subscribe(ApplicationStateChanged, calls.append)
    with pytest.raises(TypeError, match="ApplicationEvent"):
        bus.publish(None)
    assert calls == []


def test_subclass_events_reach_base_and_state_subscribers_once() -> None:
    class DetailedProjectChanged(ProjectChanged):
        pass

    bus = EventBus()
    specific, base, state = [], [], []
    bus.subscribe(ProjectChanged, specific.append)
    bus.subscribe(ApplicationEvent, base.append)
    bus.subscribe(ApplicationStateChanged, state.append)
    bus.publish(DetailedProjectChanged(_state()))
    assert len(specific) == len(base) == len(state) == 1
    bus.publish(ApplicationStateChanged(_state()))
    assert len(state) == 2
    assert len(base) == 2


def test_probe_samples_stay_outside_the_state_fan_out() -> None:
    bus = EventBus()
    state, probes = [], []
    bus.subscribe(ApplicationStateChanged, state.append)
    bus.subscribe(ProbeSampleReceived, probes.append)
    sample = ProbeStreamSample("p", "T", "K", 1, 0.1, 300.0)
    bus.publish(ProbeSampleReceived(_state(), sample))
    assert state == []
    assert len(probes) == 1


def test_failing_subscriber_does_not_starve_the_others() -> None:
    bus = EventBus()
    order = []

    def boom(_event):
        order.append("boom")
        raise RuntimeError("subscriber failed")

    bus.subscribe(ProjectChanged, boom)
    bus.subscribe(ProjectChanged, lambda _e: order.append("second"))
    bus.subscribe(ApplicationStateChanged, lambda _e: order.append("state"))
    with pytest.raises(RuntimeError, match="subscriber failed"):
        bus.publish(ProjectChanged(_state()))
    assert order == ["boom", "second", "state"]


def test_events_and_bus_reject_hostile_and_corrupt_inputs() -> None:
    from cfdx.application.state import ApplicationState

    state = _state()
    sample = ProbeStreamSample("p", "T", "K", 1, 0.1, 300.0)

    class EvilState(ApplicationState):
        @property
        def project(self):  # type: ignore[override]
            raise RuntimeError("evil project")

    evil_state = object.__new__(EvilState)
    evil_state.__dict__.update(state.__dict__)
    with pytest.raises(TypeError, match="ApplicationState"):
        ProjectChanged(evil_state)

    class EvilSample(ProbeStreamSample):
        @property
        def name(self):  # type: ignore[override]
            raise RuntimeError("evil name")

    evil_sample = object.__new__(EvilSample)
    evil_sample.__dict__.update(sample.__dict__)
    with pytest.raises(TypeError, match="ProbeStreamSample"):
        ProbeSampleReceived(state, evil_sample)

    # Frozen fields can be tampered with after construction; publish must
    # revalidate instead of delivering a corrupt event to every panel.
    bus = EventBus()
    seen = []
    bus.subscribe(ProjectChanged, seen.append)
    tampered = ProjectChanged(state)
    object.__setattr__(tampered, "state", None)
    with pytest.raises(TypeError, match="ApplicationState"):
        bus.publish(tampered)
    assert seen == []
    tampered_probe = ProbeSampleReceived(state, sample)
    object.__setattr__(tampered_probe, "sample", 42)
    with pytest.raises(TypeError, match="ProbeStreamSample"):
        bus.publish(tampered_probe)

    # Callback equality is only trusted for bound/builtin methods (the
    # panel-rebuild dedupe): a hostile __eq__ must neither crash subscribe
    # nor block other callbacks by claiming equality with everything.
    class EvilEq:
        def __call__(self, _event):
            pass

        def __eq__(self, _other):
            raise RuntimeError("evil eq")

        __hash__ = object.__hash__

    class AlwaysEq:
        def __call__(self, _event):
            pass

        def __eq__(self, _other):
            return True

        __hash__ = object.__hash__

    bus = EventBus()
    bus.subscribe(ProjectChanged, EvilEq())
    bus.subscribe(ProjectChanged, AlwaysEq())
    calls = []
    bus.subscribe(ProjectChanged, calls.append)
    bus.publish(ProjectChanged(state))
    assert len(calls) == 1
    bus.unsubscribe(ProjectChanged, calls.append)
    bus.publish(ProjectChanged(state))
    assert len(calls) == 1

    # A corrupt subscriber registry fails closed with a clean error
    # instead of leaking AttributeError/TypeError from its internals.
    class EvilDict(dict):
        def get(self, *_args):
            raise RuntimeError("evil get")

        def setdefault(self, *_args):
            raise RuntimeError("evil setdefault")

    for corrupt in (EvilDict(), "junk", {ProjectChanged: "notalist"}, {int: []}):
        bus = EventBus()
        bus._subscribers = corrupt
        with pytest.raises(TypeError, match="subscribers"):
            bus.subscribe(ProjectChanged, calls.append)
        with pytest.raises(TypeError, match="subscribers"):
            bus.publish(ProjectChanged(state))
    bus = EventBus()
    bus._subscribers = {ProjectChanged: [42]}
    with pytest.raises(TypeError, match="subscribers"):
        bus.publish(ProjectChanged(state))

    # Subscriptions are bounded like every neighbouring registry.
    bus = EventBus()
    for _ in range(4096):
        bus.subscribe(ProjectChanged, lambda _e: None)
    with pytest.raises(ValueError, match="too many"):
        bus.subscribe(ProjectChanged, lambda _e: None)


# --- history ---


@pytest.mark.parametrize("depth", [0, -1])
def test_history_depth_must_be_positive(depth) -> None:
    with pytest.raises(ValueError, match="at least 1"):
        EditHistory(max_depth=depth)


@pytest.mark.parametrize("depth", [True, 2.5, "3", None])
def test_history_depth_must_be_an_integer(depth) -> None:
    with pytest.raises(TypeError, match="integer"):
        EditHistory(max_depth=depth)


def test_history_entry_validates_label_and_callables() -> None:
    with pytest.raises(TypeError, match="string"):
        HistoryEntry(42, lambda: None, lambda: None)
    with pytest.raises(ValueError, match="empty"):
        HistoryEntry("  ", lambda: None, lambda: None)
    with pytest.raises(ValueError, match="control"):
        HistoryEntry("a\nb", lambda: None, lambda: None)
    with pytest.raises(ValueError, match="UTF-8"):
        HistoryEntry("a\ud800b", lambda: None, lambda: None)
    with pytest.raises(TypeError, match="callable"):
        HistoryEntry("x", 42, lambda: None)


def test_push_rejects_non_entries_without_clearing_redo() -> None:
    history = EditHistory()
    history.push(_entry("first"))
    history.undo()
    with pytest.raises(TypeError, match="HistoryEntry"):
        history.push("nope")
    assert history.can_redo


def test_failed_undo_keeps_the_entry() -> None:
    history = EditHistory()
    history.push(_entry("edit", fail_undo=True))
    with pytest.raises(RuntimeError, match="undo failed"):
        history.undo()
    assert history.can_undo
    assert not history.can_redo


def test_failed_redo_keeps_the_entry() -> None:
    history = EditHistory()
    history.push(_entry("edit", fail_redo=True))
    history.undo()
    with pytest.raises(RuntimeError, match="redo failed"):
        history.redo()
    assert history.can_redo
    assert not history.can_undo


def test_history_is_not_reentrant_during_undo() -> None:
    history = EditHistory()

    def nested_push():
        history.push(_entry("nested"))

    history.push(HistoryEntry("first", nested_push, lambda: None))
    with pytest.raises(RuntimeError, match="not be modified"):
        history.undo()
    assert history.can_undo
    assert not history.can_redo


def test_history_rejects_unclean_unbounded_and_tampered_entries() -> None:
    class EvilStr(str):
        def strip(self, *args):
            raise RuntimeError("evil strip")

    class EvilInt(int):
        def __lt__(self, other):
            raise RuntimeError("evil lt")

    for label in ("a\u202eb", "a\u2028b", "x" * 32769):
        with pytest.raises(ValueError, match="control|too long"):
            HistoryEntry(label, lambda: None, lambda: None)
    with pytest.raises(TypeError, match="string"):
        HistoryEntry(EvilStr("x"), lambda: None, lambda: None)
    with pytest.raises(TypeError, match="integer"):
        EditHistory(max_depth=EvilInt(5))
    with pytest.raises(ValueError, match="at most"):
        EditHistory(max_depth=10**18)

    history = EditHistory()
    history.push(_entry("first"))
    history.undo()
    tampered = _entry("bad")
    object.__setattr__(tampered, "undo", 42)
    object.__setattr__(tampered, "description", None)
    with pytest.raises(TypeError, match="string|callable"):
        history.push(tampered)
    assert history.can_redo
    assert not history.can_undo

    history = EditHistory()
    history.push(_entry("first"))
    history._max_depth = -1
    with pytest.raises(ValueError, match="at least 1"):
        history.push(_entry("second"))


# --- properties ---


def _case():
    return CFDXSession().case


def test_property_state_rejects_mistyped_values() -> None:
    with pytest.raises(TypeError, match="bool"):
        PropertyState("k", "K", "false", ParameterType.BOOL)
    with pytest.raises(TypeError, match="integer"):
        PropertyState("k", "K", True, ParameterType.INTEGER)
    with pytest.raises(ValueError, match="finite real"):
        PropertyState("k", "K", math.nan, ParameterType.REAL)
    with pytest.raises(TypeError, match="string"):
        PropertyState("k", "K", 42, ParameterType.STRING)


def test_properties_reject_non_string_stable_id() -> None:
    with pytest.raises(TypeError, match="stable_id"):
        properties_for_selection(_case(), 42)


def test_malformed_mesh_id_raises_even_without_catalog() -> None:
    with pytest.raises(ValueError, match="invalid selection"):
        properties_for_selection(_case(), "region:")
    assert properties_for_selection(_case(), "region:fluid") == ()


@pytest.mark.parametrize("cfl", ["fast", math.nan, math.inf, -2.0, 0, True, 10**400])
def test_cfl_contract_is_finite_and_positive(cfl) -> None:
    case = _case()
    case.numerics["cfl"] = cfl
    with pytest.raises(ValueError, match="cfl"):
        properties_for_selection(case, "numerics")
    with pytest.raises(ValueError, match="cfl"):
        get_property(case, "numerics.cfl")
    with pytest.raises(ValueError, match="cfl"):
        set_property(case, "numerics.cfl", cfl)


def test_physics_enabled_is_never_coerced() -> None:
    case = _case()
    case.physics = {"energy": {"enabled": "false"}}
    with pytest.raises(ValueError, match="must be boolean"):
        properties_for_selection(case, "physics")
    with pytest.raises(ValueError, match="must be boolean"):
        get_property(case, "physics.energy.enabled")


def test_physics_rows_skip_non_mappings_and_flag_unroutable_names() -> None:
    case = _case()
    case.physics = {
        "model": "incompressible",
        "energy": {"enabled": True},
        "a.b": {"enabled": False},
    }
    rows = properties_for_selection(case, "physics")
    assert [row.key for row in rows] == [
        "physics.energy.enabled",
        "physics.a.b.enabled",
    ]
    assert rows[0].editable
    assert not rows[1].editable
    assert rows[1].message


def test_non_string_entry_names_raise_cleanly() -> None:
    case = _case()
    case.physics = {7: {"enabled": True}}
    with pytest.raises(TypeError, match="entry name"):
        properties_for_selection(case, "physics")
    case.materials = {9: "steel"}
    with pytest.raises(TypeError, match="entry name"):
        properties_for_selection(case, "materials")


def test_material_and_boundary_rows_are_honest_strings() -> None:
    case = _case()
    case.materials = {"steel": {"density": 7800}}
    case.boundaries = {"inlet": {"type": None}, "wall": {"type": "wall"}}
    material = properties_for_selection(case, "materials")[0]
    assert isinstance(material.value, str)
    boundaries = properties_for_selection(case, "boundaries")
    assert [row.value for row in boundaries] == ["", "wall"]


def test_solver_property_contract() -> None:
    case = _case()
    case.execution.solver = 42
    with pytest.raises(ValueError, match="must be a string"):
        properties_for_selection(case, "solver")
    with pytest.raises(ValueError, match="control"):
        set_property(case, "execution.solver", "/bin/x\nrm")
    set_property(case, "execution.solver", "   ")
    assert case.execution.solver is None
    set_property(case, "execution.solver", "  /bin/solver  ")
    assert case.execution.solver == "/bin/solver"
    assert get_property(case, "execution.solver") == "/bin/solver"


def test_set_and_get_reject_bad_keys_and_names() -> None:
    case = _case()
    with pytest.raises(TypeError, match="property key"):
        set_property(case, 42, 1.0)
    with pytest.raises(TypeError, match="property key"):
        get_property(case, None)
    with pytest.raises(ValueError, match="physics model name"):
        set_property(case, "physics..enabled", True)
    assert "" not in case.physics


def test_mesh_properties_validate_catalog_and_counts() -> None:
    inlet = MeshPatch(0, "inlet", "inlet", 2, "fluid")
    region = MeshRegion("fluid", 16, 19, 5, (inlet,), ("c0",))
    catalog = MeshCatalog(16, 19, 5, (inlet,), (region,))
    with pytest.raises(TypeError, match="catalog"):
        mesh_selection_properties(None, "region:fluid")
    with pytest.raises(TypeError, match="stable_id"):
        mesh_selection_properties(catalog, 42)
    bad = MeshCatalog(
        16, 19, 5, (MeshPatch(0, "inlet", "inlet", "two", "fluid"),), (region,)
    )
    with pytest.raises(TypeError, match="integer"):
        mesh_selection_properties(bad, "region:fluid/patch:inlet")
    with pytest.raises(TypeError, match="integer"):
        mesh_selection_properties(bad, "region:fluid/patch:inlet/face:0")
    duplicate = MeshCatalog(16, 19, 5, (inlet, inlet), (region,))
    with pytest.raises(ValueError, match="ambiguous"):
        mesh_selection_properties(duplicate, "region:fluid/patch:inlet")


def test_properties_reject_unclean_unbounded_and_hostile_inputs() -> None:
    class EvilStr(str):
        def strip(self, *args):
            raise RuntimeError("evil strip")

        def startswith(self, *args):
            raise RuntimeError("evil startswith")

        def split(self, *args):
            raise RuntimeError("evil split")

    class EvilInt(int):
        def __format__(self, *args):
            raise RuntimeError("evil format")

    class EvilDict(dict):
        def items(self):
            raise RuntimeError("evil items")

    # Displayed text follows the neighbouring contracts: no bidi/format or
    # line/paragraph separators, bounded length, exact types only.
    with pytest.raises(ValueError, match="control"):
        PropertyState("k", "a\u202eb", 1, ParameterType.INTEGER)
    with pytest.raises(ValueError, match="control"):
        PropertyState("a\u2028b", "K", 1, ParameterType.INTEGER)
    with pytest.raises(ValueError, match="too long"):
        PropertyState("k", "x" * 5000, 1, ParameterType.INTEGER)
    with pytest.raises(TypeError, match="string"):
        PropertyState("k", EvilStr("K"), 1, ParameterType.INTEGER)
    # Integer rows are rendered as text by the panel: keep them inside the
    # native unsigned range and free of hostile subclasses.
    with pytest.raises(ValueError, match="integer"):
        PropertyState("k", "K", 10**5000, ParameterType.INTEGER)
    with pytest.raises(TypeError, match="integer"):
        PropertyState("k", "K", EvilInt(3), ParameterType.INTEGER)
    assert repr(PropertyState("k", "K", -0.0, ParameterType.REAL).value) == "0.0"

    case = _case()
    with pytest.raises(TypeError, match="stable_id"):
        properties_for_selection(case, EvilStr("numerics"))
    with pytest.raises(TypeError, match="property key"):
        set_property(case, EvilStr("numerics.cfl"), 2.0)
    with pytest.raises(KeyError, match="not editable") as excinfo:
        set_property(case, "x" * 100_000, 1)
    assert len(str(excinfo.value)) < 200

    # Section rows feed one editor widget per entry: bounded, exact dicts.
    case.materials = {f"m{i}": "steel" for i in range(5000)}
    with pytest.raises(ValueError, match="too many"):
        properties_for_selection(case, "materials")
    case.materials = {"steel": {"density": "x" * 100_000}}
    with pytest.raises(ValueError, match="too long"):
        properties_for_selection(case, "materials")
    case.physics = EvilDict(energy={"enabled": True})
    with pytest.raises(ValueError, match="mapping"):
        properties_for_selection(case, "physics")

    # Solver paths are displayed and reach argv: clean and bounded.
    with pytest.raises(ValueError, match="control"):
        set_property(case, "execution.solver", "/bin/\u202esolver")
    with pytest.raises(ValueError, match="too long"):
        set_property(case, "execution.solver", "/" + "x" * 100_000)

    # Mesh counts are native unsigned values, not arbitrary-precision ints
    # that crash text rendering.
    patch = MeshPatch(0, "inlet", "inlet", 10**5000, "fluid")
    region = MeshRegion("fluid", 16, 19, 10**5000, (patch,), ("c0",))
    catalog = MeshCatalog(16, 19, 5, (patch,), (region,))
    with pytest.raises(ValueError, match="integer"):
        mesh_selection_properties(catalog, "region:fluid")
    with pytest.raises(ValueError, match="integer"):
        mesh_selection_properties(catalog, "region:fluid/patch:inlet")
