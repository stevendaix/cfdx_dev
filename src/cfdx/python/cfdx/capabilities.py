"""Stable capability registry for the CFDX Scientific Workbench.

Gap G3 of the Phase 0 audit (docs/gui/PHASE0_AUDIT.md): actions must never be
silently disabled. Every capability exposes a stable identifier matching its
Qt action objectName, a human label, its roadmap lot, and prerequisites that
are evaluated against a plain context object. This module has no Qt import so
availability rules stay testable headlessly and reusable by CLI/TUI clients.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType


def _text(value: object, name: str) -> str:
    if (
        not isinstance(value, str)
        or not value.strip()
        or value != value.strip()
        or any(ord(character) < 32 or ord(character) == 127 for character in value)
    ):
        raise ValueError(f"{name} must be non-empty text without control characters")
    try:
        value.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"{name} must be UTF-8 encodable") from exc
    return value


@dataclass(frozen=True)
class Prerequisite:
    key: str
    description: str

    def __post_init__(self) -> None:
        _text(self.key, "prerequisite key")
        _text(self.description, "prerequisite description")


PREREQUISITES: Mapping[str, Prerequisite] = MappingProxyType(
    {
        "renderer": Prerequisite("renderer", "a 3D renderer"),
        "dataset": Prerequisite(
            "dataset", "a mesh or result loaded in the 3D viewport"
        ),
        "idle": Prerequisite("idle", "no simulation currently running or paused"),
        "active": Prerequisite("active", "a running or paused simulation"),
        "undo": Prerequisite("undo", "an edit to undo"),
        "redo": Prerequisite("redo", "an edit to redo"),
    }
)


@dataclass(frozen=True)
class CapabilityContext:
    """Facts availability is computed from; never holds domain state."""

    renderer_ready: bool = False
    dataset_loaded: bool = False
    simulation_active: bool = False
    undo_available: bool = False
    redo_available: bool = False

    def __post_init__(self) -> None:
        for name in (
            "renderer_ready",
            "dataset_loaded",
            "simulation_active",
            "undo_available",
            "redo_available",
        ):
            if not isinstance(getattr(self, name), bool):
                raise ValueError(f"{name} must be a boolean")  # noqa: TRY004


@dataclass(frozen=True)
class Capability:
    id: str
    label: str
    lot: int
    prerequisites: tuple[Prerequisite, ...]

    def __post_init__(self) -> None:
        _text(self.id, "capability id")
        if any(character.isspace() for character in self.id):
            raise ValueError("capability id must not contain whitespace")
        _text(self.label, "capability label")
        if isinstance(self.lot, bool) or not isinstance(self.lot, int) or self.lot < 1:
            raise ValueError("capability lot must be a positive integer")
        if not isinstance(self.prerequisites, tuple) or any(
            not isinstance(item, Prerequisite) for item in self.prerequisites
        ):
            raise ValueError("capability prerequisites must be Prerequisite values")
        keys = [item.key for item in self.prerequisites]
        if len(keys) != len(set(keys)):
            raise ValueError("capability prerequisites must not repeat")
        unknown = [key for key in keys if key not in PREREQUISITES]
        if unknown:
            raise ValueError(f"unknown capability prerequisite: {unknown[0]}")

    @property
    def prerequisites_tip(self) -> str:
        if not self.prerequisites:
            return ""
        names = " and ".join(p.description for p in self.prerequisites)
        return f"Requires: {names}"


@dataclass(frozen=True)
class CapabilityStatus:
    capability: Capability
    available: bool
    missing: tuple[Prerequisite, ...]

    def __post_init__(self) -> None:
        if not isinstance(self.capability, Capability):
            raise ValueError("status capability must be a Capability")  # noqa: TRY004
        if not isinstance(self.available, bool):
            raise ValueError("status availability must be a boolean")  # noqa: TRY004
        if not isinstance(self.missing, tuple) or any(
            not isinstance(item, Prerequisite) for item in self.missing
        ):
            raise ValueError("status missing prerequisites must be Prerequisite values")
        if any(item not in self.capability.prerequisites for item in self.missing):
            raise ValueError(
                "status missing prerequisites must belong to the capability"
            )
        if self.available != (not self.missing):
            raise ValueError("status availability must match its missing prerequisites")

    @property
    def reason(self) -> str:
        if not self.missing:
            return ""
        names = " and ".join(p.description for p in self.missing)
        return f"requires {names}"

    @property
    def tip(self) -> str:
        """Clear-text tip naming only the currently missing prerequisites."""
        if self.available:
            return ""
        names = " and ".join(p.description for p in self.missing)
        return f"Requires: {names}"


_EVALUATORS = {
    "renderer": lambda context: context.renderer_ready,
    "dataset": lambda context: context.dataset_loaded,
    "idle": lambda context: not context.simulation_active,
    "active": lambda context: context.simulation_active,
    "undo": lambda context: context.undo_available,
    "redo": lambda context: context.redo_available,
}


_CAPABILITY_DEFS = (
    Capability(
        "workbench.action.contour",
        "Contour",
        3,
        (PREREQUISITES["renderer"], PREREQUISITES["dataset"]),
    ),
    Capability(
        "workbench.action.slice",
        "Slice",
        3,
        (PREREQUISITES["renderer"], PREREQUISITES["dataset"]),
    ),
    Capability(
        "workbench.action.glyph",
        "Glyph",
        3,
        (PREREQUISITES["renderer"], PREREQUISITES["dataset"]),
    ),
    Capability(
        "workbench.action.clip",
        "Clip",
        3,
        (PREREQUISITES["renderer"], PREREQUISITES["dataset"]),
    ),
    Capability(
        "workbench.action.threshold",
        "Threshold",
        3,
        (PREREQUISITES["renderer"], PREREQUISITES["dataset"]),
    ),
    Capability("workbench.action.run", "Run", 1, (PREREQUISITES["idle"],)),
    Capability("workbench.action.check", "Check", 1, (PREREQUISITES["idle"],)),
    Capability("workbench.action.save", "Save", 1, (PREREQUISITES["idle"],)),
    Capability("workbench.action.stop", "Stop", 1, (PREREQUISITES["active"],)),
    Capability("workbench.action.undo", "Undo", 2, (PREREQUISITES["undo"],)),
    Capability("workbench.action.redo", "Redo", 2, (PREREQUISITES["redo"],)),
    Capability("workbench.action.new_project", "New Project", 1, ()),
    Capability("workbench.action.open", "Open", 1, ()),
    Capability("workbench.action.open_mesh", "Open Mesh", 1, ()),
    Capability("workbench.action.open_dat_result", "Open DAT Result", 1, ()),
    Capability("workbench.action.open_dat_checkpoint", "Open DAT Checkpoint", 1, ()),
    Capability("workbench.workspace.overview", "Overview workspace", 7, ()),
    Capability("workbench.workspace.setup", "Setup workspace", 1, ()),
    Capability("workbench.workspace.mesh", "Mesh workspace", 1, ()),
    Capability("workbench.workspace.run", "Run workspace", 1, ()),
    Capability("workbench.workspace.analyze", "Analyze workspace", 1, ()),
    Capability("workbench.workspace.validate", "Validate workspace", 1, ()),
)

CAPABILITIES: Mapping[str, Capability] = MappingProxyType(
    {c.id: c for c in _CAPABILITY_DEFS}
)


def get_capability(capability_id: str) -> Capability | None:
    if not isinstance(capability_id, str):
        return None
    return CAPABILITIES.get(capability_id)


def evaluate_capability(
    capability_id: str, context: CapabilityContext
) -> CapabilityStatus:
    if not isinstance(context, CapabilityContext):
        raise ValueError("capability context must be a CapabilityContext")  # noqa: TRY004
    capability = get_capability(capability_id)
    if capability is None:
        raise KeyError(f"unknown capability: {capability_id!r}")
    missing = tuple(
        prerequisite
        for prerequisite in capability.prerequisites
        if not _EVALUATORS[prerequisite.key](context)
    )
    return CapabilityStatus(capability, not missing, missing)
