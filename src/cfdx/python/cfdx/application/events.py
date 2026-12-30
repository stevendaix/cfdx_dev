"""Application events independent from Qt."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import TypeVar

from ..probe_stream import ProbeStreamSample
from .state import ApplicationState


@dataclass(frozen=True)
class ApplicationEvent:
    state: ApplicationState

    def __post_init__(self) -> None:
        if not isinstance(self.state, ApplicationState):
            raise TypeError("event state must be an ApplicationState")


@dataclass(frozen=True)
class ApplicationStateChanged(ApplicationEvent):
    pass


@dataclass(frozen=True)
class ProjectChanged(ApplicationEvent):
    pass


@dataclass(frozen=True)
class SelectionChanged(ApplicationEvent):
    pass


@dataclass(frozen=True)
class ValidationChanged(ApplicationEvent):
    pass


@dataclass(frozen=True)
class ExecutionChanged(ApplicationEvent):
    pass


@dataclass(frozen=True)
class ResultsChanged(ApplicationEvent):
    pass


@dataclass(frozen=True)
class CapabilitiesChanged(ApplicationEvent):
    pass


@dataclass(frozen=True)
class ProbeSampleReceived(ApplicationEvent):
    """One solver-committed probe sample, transported outside state fan-out."""

    sample: ProbeStreamSample

    def __post_init__(self) -> None:
        super().__post_init__()
        if not isinstance(self.sample, ProbeStreamSample):
            raise TypeError("probe sample must be a ProbeStreamSample")


EventT = TypeVar("EventT", bound=ApplicationEvent)
Subscriber = Callable[[EventT], None]


def _validate_subscription(event_type: object, callback: object) -> None:
    if not (isinstance(event_type, type) and issubclass(event_type, ApplicationEvent)):
        raise TypeError("event_type must be an ApplicationEvent subclass")
    if not callable(callback):
        raise TypeError("callback must be callable")


class EventBus:
    """Small synchronous event bus suitable for GUI adapters and tests.

    Delivery is snapshot-based: subscribing or unsubscribing from inside a
    callback only affects later publications. Subscribers registered for a
    base event class receive subclass events. Every event except
    ``ApplicationStateChanged`` itself and probe samples is also fanned out
    to ``ApplicationStateChanged`` subscribers, so a single subscription can
    refresh a whole frontend. A failing subscriber never starves the
    others: all callbacks run, then the first failure is re-raised.
    """

    def __init__(self) -> None:
        self._subscribers: dict[type[ApplicationEvent], list[Subscriber]] = {}

    def subscribe(self, event_type: type[EventT], callback: Subscriber[EventT]) -> None:
        _validate_subscription(event_type, callback)
        callbacks = self._subscribers.setdefault(event_type, [])
        # Re-subscribing the same callback (e.g. a panel rebuilt on every
        # refresh) must not multiply deliveries.
        if callback not in callbacks:
            callbacks.append(callback)

    def unsubscribe(
        self, event_type: type[EventT], callback: Subscriber[EventT]
    ) -> None:
        _validate_subscription(event_type, callback)
        callbacks = self._subscribers.get(event_type, [])
        if callback in callbacks:
            callbacks.remove(callback)

    def publish(self, event: EventT) -> None:
        if not isinstance(event, ApplicationEvent):
            raise TypeError("event must be an ApplicationEvent")
        callbacks: list[Subscriber] = []
        for event_class in type(event).__mro__:
            callbacks.extend(self._subscribers.get(event_class, ()))
            if event_class is ApplicationEvent:
                break
        if not isinstance(event, (ApplicationStateChanged, ProbeSampleReceived)):
            callbacks.extend(self._subscribers.get(ApplicationStateChanged, ()))
        first_failure: Exception | None = None
        for callback in callbacks:
            try:
                callback(event)
            except Exception as exc:  # noqa: BLE001 - re-raised after delivery
                if first_failure is None:
                    first_failure = exc
        if first_failure is not None:
            raise first_failure
