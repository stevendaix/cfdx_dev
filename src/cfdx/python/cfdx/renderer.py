"""Backend-independent rendering contracts for CFDX post-processing."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Protocol


@dataclass(frozen=True)
class RenderObject:
    """Stable object identity exposed to a view."""

    object_id: str
    label: str

    def __post_init__(self) -> None:
        if not isinstance(self.object_id, str):
            raise TypeError(
                f"render object_id must be a string, got {self.object_id!r}"
            )
        if not self.object_id.strip():
            raise ValueError("render object_id must not be empty")
        if not isinstance(self.label, str):
            raise TypeError(f"render label must be a string, got {self.label!r}")


class Renderer(Protocol):
    """Minimal renderer contract usable by GUI and headless clients."""

    def load(self, source: str) -> Sequence[RenderObject]:
        """Load a dataset and return stable selectable objects."""

    def clear(self) -> None:
        """Remove the current scene."""

    def select(self, object_id: str) -> None:
        """Select an object by stable logical identifier."""


class NullRenderer:
    """Headless renderer useful for tests and non-visual execution."""

    def __init__(self) -> None:
        self.objects: tuple[RenderObject, ...] = ()
        self.selected: str | None = None

    def load(self, source: str) -> tuple[RenderObject, ...]:
        if not isinstance(source, str):
            raise TypeError(f"renderer source must be a string, got {source!r}")
        if not source.strip():
            raise ValueError("renderer source must not be empty")
        self.objects = (RenderObject("dataset", source),)
        self.selected = None
        return self.objects

    def clear(self) -> None:
        self.objects = ()
        self.selected = None

    def select(self, object_id: str) -> None:
        if not any(obj.object_id == object_id for obj in self.objects):
            raise KeyError(object_id)
        self.selected = object_id
