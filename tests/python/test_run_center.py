from cfdx.metrics import SolverMetrics
from cfdx.probe_stream import ProbeStreamSample
from cfdx.runner import ProcessResult

from cfdx import CFDXSession
from cfdx.application import RunCenterModel


class FakeController:
    def __init__(self) -> None:
        self.session = CFDXSession()
        self.latest_metrics = None
        self.error = None
        self.on_output = None
        self.on_metrics = None
        self.on_probe_sample = None
        self.on_complete = None


def test_run_center_tracks_output_metrics_and_completion() -> None:
    controller = FakeController()
    model = RunCenterModel(controller, max_output_lines=2)
    changes = []
    model.on_change = changes.append

    controller.on_output("Iteration 4 Time = 0.25", False)
    controller.on_metrics(SolverMetrics(iteration=4, time=0.25, cfl=0.5))
    controller.on_output("solver warning", True)
    controller.on_output("last line", False)
    controller.on_complete(ProcessResult(0, ("solver",)))

    assert model.state.output == ("STDERR | solver warning", "last line")
    assert model.state.latest_metrics.cfl == 0.5
    assert len(changes) == 5
    model.close()
    assert controller.on_output is None


def test_run_center_forwards_and_restores_probe_sample_callback() -> None:
    controller = FakeController()
    previous_samples = []
    previous_callback = previous_samples.append
    controller.on_probe_sample = previous_callback
    model = RunCenterModel(controller)
    received = []
    model.on_probe_sample = received.append
    sample = ProbeStreamSample("p1", "p", "Pa", 3, 0.0, 101325.0)

    controller.on_probe_sample(sample)

    assert received == [sample]
    assert previous_samples == [sample]
    model.close()
    assert controller.on_probe_sample is previous_callback


def test_run_center_stale_close_does_not_clobber_newer_model() -> None:
    controller = FakeController()
    stale = RunCenterModel(controller)
    current = RunCenterModel(controller)

    stale.close()
    assert controller.on_output == current._on_output
    controller.on_output("still received", False)
    assert current.state.output == ("still received",)

    current.close()
    assert controller.on_output is None
    # A repeated close after a newer model attached must stay a no-op.
    newer = RunCenterModel(controller)
    current.close()
    assert controller.on_output == newer._on_output


def test_run_center_rejects_invalid_max_output_lines() -> None:
    import pytest

    for value in (-1, True, 2.5, "10"):
        with pytest.raises(ValueError, match="max_output_lines"):
            RunCenterModel(FakeController(), max_output_lines=value)


def test_run_center_rejects_hostile_or_unbounded_inputs() -> None:
    import pytest
    from cfdx.session import SimulationState

    from cfdx.application import RunCenterState

    class HostileInt(int):
        def __lt__(self, other):
            raise RuntimeError("boom")

    for value in (HostileInt(5), 4097, 10**18):
        with pytest.raises(ValueError, match="max_output_lines"):
            RunCenterModel(FakeController(), max_output_lines=value)
    with pytest.raises(TypeError, match="controller"):
        RunCenterModel(None)

    # A controller slot that refuses assignment must not leak a partial
    # attachment: the slots already replaced are rolled back.
    class PartialController(FakeController):
        @property
        def on_metrics(self):
            return self._on_metrics

        @on_metrics.setter
        def on_metrics(self, value):
            if value is not None:
                raise RuntimeError("no metrics slot")
            self._on_metrics = value

    partial = PartialController()
    partial._on_metrics = None
    with pytest.raises(TypeError, match="controller"):
        RunCenterModel(partial)
    assert partial.on_output is None
    assert partial.on_probe_sample is None
    assert partial.on_complete is None

    # A non-callable previous callback is rejected before attaching.
    junk = FakeController()
    junk.on_output = 42
    with pytest.raises(TypeError, match="on_output"):
        RunCenterModel(junk)
    assert junk.on_output == 42

    controller = FakeController()
    model = RunCenterModel(controller)
    for line, is_stderr in ((None, False), (b"bytes", False), ("x", "false")):
        with pytest.raises(TypeError):
            controller.on_output(line, is_stderr)
    assert model.output == []
    with pytest.raises(TypeError, match="metrics"):
        controller.on_metrics(object())
    with pytest.raises(TypeError, match="probe sample"):
        controller.on_probe_sample(object())
    with pytest.raises(TypeError, match="process result"):
        controller.on_complete(object())
    assert model.state.latest_metrics is None

    # A long or spoofing solver line must not kill the output stream or
    # poison the panel: it is stored bounded and sanitized, tab kept.
    controller.on_output("a\u202eb\tc" + "z" * 100_000, True)
    stored = model.state.output[-1]
    assert stored.startswith("STDERR | a\ufffdb\tc")
    assert len(stored) <= 16384
    assert "\n".join(model.state.output)

    # Direct state construction obeys the snapshot contract.
    for kwargs in (
        {"simulation_state": "RUNNING"},
        {"iteration": -1},
        {"iteration": 10**5000},
        {"time": float("nan")},
        {"time": -1.0},
        {"latest_metrics": object()},
        {"output": ("ok", 42)},
        {"output": ("x" * 16385,)},
        {"output": ("a\u202eb",)},
        {"convergence_verdict": 1},
        {"convergence_evidence": object()},
        {"convergence_evidence_error": 42},
    ):
        fields = {
            "simulation_state": SimulationState.CREATED,
            "iteration": 0,
            "time": 0.0,
            "latest_metrics": None,
            "output": (),
            "error": None,
        }
        fields.update(kwargs)
        with pytest.raises((TypeError, ValueError)):
            RunCenterState(**fields)


def test_run_center_close_and_callbacks_survive_hostile_objects() -> None:
    import pytest

    class HostileEq:
        def __eq__(self, other):
            raise RuntimeError("boom")

    class HostileBool:
        def __bool__(self):
            raise RuntimeError("boom")

    controller = FakeController()
    model = RunCenterModel(controller)
    controller.on_output = HostileEq()
    model.close()  # must still detach the other three callbacks
    assert controller.on_metrics is None
    assert controller.on_probe_sample is None
    assert controller.on_complete is None
    model.close()

    # A closed model no longer stores or notifies, but still forwards to
    # the previous callback so an in-flight chain is not broken.
    forwarded = []
    controller2 = FakeController()
    controller2.on_output = lambda line, is_stderr: forwarded.append(line)
    model2 = RunCenterModel(controller2)
    changes = []
    model2.on_change = changes.append
    model2.close()
    model2._on_output("ghost", False)
    assert model2.output == []
    assert forwarded == ["ghost"]
    assert changes == []

    # Hostile on_change truthiness must not raise raw after storing.
    controller3 = FakeController()
    model3 = RunCenterModel(controller3)
    model3.on_change = HostileBool()
    with pytest.raises(TypeError, match="on_change"):
        controller3.on_output("x", False)
