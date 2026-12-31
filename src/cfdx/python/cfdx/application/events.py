"""Application events independent from Qt."""

from __future__ import annotations

import types
from collections.abc import Callable
from dataclasses import dataclass
from typing import TypeVar

from ..probe_stream import ProbeStreamSample
from .state import ApplicationState

_MAX_SUBSCRIBERS = 4096


def _require_state(state: object) -> ApplicationState:
    # Exact type only: a subclass can override a field with a hostile
    # property that raises inside every panel refreshing from the event.
    if type(state) is not ApplicationState:
        raise TypeError("event state must be an ApplicationState")
    return state


def _require_sample(sample: object) -> ProbeStreamSample:
    if type(sample) is not ProbeStreamSample:
        raise TypeError("probe sample must be a ProbeStreamSample")
    return sample


@dataclass(frozen=True)
class ApplicationEvent:
    state: ApplicationState

    def __post_init__(self) -> None:
        _require_state(self.state)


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
        _require_sample(self.sample)


EventT = TypeVar("EventT", bound=ApplicationEvent)
Subscriber = Callable[[EventT], None]


def _is_event_type(event_type: object) -> bool:
    # Exact metaclass only: a hostile metaclass can lie to issubclass /
    # isinstance and to the MRO walk in publish.
    return type(event_type) is type and issubclass(event_type, ApplicationEvent)


def _validate_subscription(event_type: object, callback: object) -> None:
    if not _is_event_type(event_type):
        raise TypeError("event_type must be an ApplicationEvent subclass")
    if not callable(callback):
        raise TypeError("callback must be callable")


def _same_callback(left: object, right: object) -> bool:
    """Identity, plus equality only where it is safe and needed.

    Re-subscribing a panel handler must dedupe even though each attribute
    access builds a new bound/builtin method object, so those two kinds
    may compare equal. Any other callable is matched by identity only: a
    hostile ``__eq__`` previously crashed subscribe/unsubscribe with a raw
    error, or claimed equality with everything and silently blocked every
    later subscription for that event type.
    """
    if left is right:
        return True
    if type(left) is not type(right):
        return False
    if not isinstance(left, (types.MethodType, types.BuiltinFunctionType)):
        return False
    try:
        return (left == right) is True
    except Exception:  # noqa: BLE001 - a hostile comparison means "different"
        return False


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

    def _require_subscribers(
        self,
    ) -> tuple[dict[type[ApplicationEvent], list[Subscriber]], int]:
        """Validate the registry before trusting it.

        The registry is a plain public-by-convention attribute, so a
        corrupt value (hostile dict subclass, non-list bucket, non-callable
        entry, unbounded growth) must fail closed with a clean error
        instead of leaking raw errors from its internals at publish time,
        when panels are mid-refresh.
        """
        subscribers = self._subscribers
        if type(subscribers) is not dict or len(subscribers) > _MAX_SUBSCRIBERS:
            raise TypeError("event bus subscribers are corrupt")
        total = 0
        for event_type, callbacks in subscribers.items():
            if not _is_event_type(event_type) or type(callbacks) is not list:
                raise TypeError("event bus subscribers are corrupt")
            total += len(callbacks)
            if total > _MAX_SUBSCRIBERS or not all(
                callable(callback) for callback in callbacks
            ):
                raise TypeError("event bus subscribers are corrupt")
        return subscribers, total

    def subscribe(self, event_type: type[EventT], callback: Subscriber[EventT]) -> None:
        _validate_subscription(event_type, callback)
        subscribers, total = self._require_subscribers()
        callbacks = subscribers.setdefault(event_type, [])
        # Re-subscribing the same callback (e.g. a panel rebuilt on every
        # refresh) must not multiply deliveries.
        if any(_same_callback(existing, callback) for existing in callbacks):
            return
        if total >= _MAX_SUBSCRIBERS:
            raise ValueError("too many event subscribers")
        callbacks.append(callback)

    def unsubscribe(
        self, event_type: type[EventT], callback: Subscriber[EventT]
    ) -> None:
        _validate_subscription(event_type, callback)
        subscribers, _total = self._require_subscribers()
        callbacks = subscribers.get(event_type)
        if callbacks is None:
            return
        callbacks[:] = [
            existing for existing in callbacks if not _same_callback(existing, callback)
        ]

    def publish(self, event: EventT) -> None:
        if not isinstance(event, ApplicationEvent) or not _is_event_type(type(event)):
            raise TypeError("event must be an ApplicationEvent")
        # Revalidate: frozen fields can still be tampered with through
        # object.__setattr__ after construction, and a corrupt event must
        # be rejected before any panel sees it.
        try:
            _require_state(event.state)
            if isinstance(event, ProbeSampleReceived):
                _require_sample(event.sample)
        except TypeError:
            raise
        except Exception as exc:
            raise TypeError("event must be an ApplicationEvent") from exc
        subscribers, _total = self._require_subscribers()
        callbacks: list[Subscriber] = []
        for event_class in type(event).__mro__:
            callbacks.extend(subscribers.get(event_class, ()))
            if event_class is ApplicationEvent:
                break
        if not isinstance(event, (ApplicationStateChanged, ProbeSampleReceived)):
            callbacks.extend(subscribers.get(ApplicationStateChanged, ()))
        first_failure: Exception | None = None
        for callback in callbacks:
            try:
                callback(event)
            except Exception as exc:  # noqa: BLE001 - re-raised after delivery
                if first_failure is None:
                    first_failure = exc
        if first_failure is not None:
            raise first_failure
