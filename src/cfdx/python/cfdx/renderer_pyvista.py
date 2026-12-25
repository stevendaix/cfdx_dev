"""Optional PyVista renderer adapter for CFDX result datasets."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from .renderer import RenderObject


class PyVistaRenderer:
    """Thin adapter; PyVista remains an optional visualization dependency."""

    def __init__(self) -> None:
        try:
            import pyvista as pv
        except ImportError as exc:
            raise RuntimeError("PyVista is required for 3D rendering") from exc
        self._pv = pv
        self.dataset: Any | None = None
        self.source: str | None = None
        self.selected: str | None = None

    def load(self, source: str) -> tuple[RenderObject, ...]:
        # Same source contract as NullRenderer, plus a real file: an empty
        # string would otherwise resolve to "." and a directory would fail
        # inside PyVista with an opaque error. Validation and reading happen
        # before any state changes, so a failed load keeps the old scene.
        if not isinstance(source, str):
            raise TypeError(f"renderer source must be a string, got {source!r}")
        if not source.strip():
            raise ValueError("renderer source must not be empty")
        if "\0" in source:
            raise ValueError("renderer source must not contain NUL")
        path = Path(source)
        if not path.exists():
            raise FileNotFoundError(source)
        if not path.is_file():
            raise ValueError(f"renderer source is not a file: {source}")
        dataset = self._pv.read(path)
        self.dataset = dataset
        self.source = str(path)
        self.selected = None
        return (RenderObject("dataset", path.name),)

    def clear(self) -> None:
        self.dataset = None
        self.source = None
        self.selected = None

    def select(self, object_id: str) -> None:
        if object_id != "dataset" or self.dataset is None:
            raise KeyError(object_id)
        self.selected = object_id

    def slice(self, **kwargs: Any) -> Any:
        if self.dataset is None:
            raise RuntimeError("no dataset loaded")
        return self.dataset.slice(**kwargs)

    def contour(self, isosurfaces: Any, scalars: str) -> Any:
        if self.dataset is None:
            raise RuntimeError("no dataset loaded")
        if not isinstance(scalars, str):
            raise TypeError(f"contour scalars must be a string, got {scalars!r}")
        if not scalars.strip():
            raise ValueError("contour scalars must not be empty")
        return self.dataset.contour(isosurfaces=isosurfaces, scalars=scalars)

    def glyph(self, **kwargs: Any) -> Any:
        if self.dataset is None:
            raise RuntimeError("no dataset loaded")
        return self.dataset.glyph(**kwargs)
