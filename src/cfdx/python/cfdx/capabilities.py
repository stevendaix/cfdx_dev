"""Stable capability registry for the CFDX Scientific Workbench.

Gap G3 of the Phase 0 audit (docs/gui/PHASE0_AUDIT.md): actions must never be
silently disabled. Every capability exposes a stable identifier matching its
Qt action objectName, a human label, its roadmap lot, and prerequisites that
are evaluated against a plain context object. This module has no Qt import so
availability rules stay testable headlessly and reusable by CLI/TUI clients.
"""

from __future__ import annotations

import unicodedata
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType


def _text(value: object, name: str, limit: int) -> str:
    # Exact str only: a subclass can carry a hostile __hash__/__eq__ that
    # crashes registry/status consumers later. Zl/Zp (U+2028/U+2029) spoof
    # multiline labels and tips like the control/format characters.
    if (
        type(value) is not str
        or not value.strip()
        or value != value.strip()
        or len(value) > limit
        or any(
            unicodedata.category(character) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
            for character in value
        )
    ):
        raise ValueError(
            f"{name} must be non-empty bounded text without control "
            "or format characters"
        )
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
        _text(self.key, "prerequisite key", 64)
        _text(self.description, "prerequisite description", 256)


def _validated_prerequisite(value: object) -> Prerequisite:
    # Frozen dataclasses can be mutated through object.__setattr__, so
    # boundaries reconstruct prerequisites instead of trusting the
    # construction-time checks (a mutated key/description must not make
    # a clear-text tip lie, and a hostile key must not crash hashing).
    if type(value) is not Prerequisite:
        raise ValueError("prerequisite must be a Prerequisite")
    return Prerequisite(
        getattr(value, "key", None), getattr(value, "description", None)
    )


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
        _text(self.id, "capability id", 128)
        if any(character.isspace() for character in self.id):
            raise ValueError("capability id must not contain whitespace")
        _text(self.label, "capability label", 256)
        # Exact bounded int: a subclass __lt__ must not crash validation,
        # and an unbounded lot makes reprs/logs unbounded.
        if type(self.lot) is not int or not 1 <= self.lot <= 10_000:
            raise ValueError("capability lot must be a bounded positive integer")
        if type(self.prerequisites) is not tuple:
            raise ValueError("capability prerequisites must be Prerequisite values")
        prerequisites = tuple(
            _validated_prerequisite(item) for item in self.prerequisites
        )
        keys = [item.key for item in prerequisites]
        if len(keys) != len(set(keys)):
            raise ValueError("capability prerequisites must not repeat")
        for item in prerequisites:
            registered = PREREQUISITES.get(item.key)
            if registered is None:
                raise ValueError(f"unknown capability prerequisite: {item.key}")
            if item != registered:
                # A known key with a rewritten description would make the
                # clear-text tip lie about what the action requires.
                raise ValueError(
                    "capability prerequisites must be the registered "
                    f"prerequisites: {item.key}"
                )

    @property
    def prerequisites_tip(self) -> str:
        prerequisites = _validated_capability(self).prerequisites
        if not prerequisites:
            return ""
        names = " and ".join(p.description for p in prerequisites)
        return f"Requires: {names}"


def _validated_capability(value: object) -> Capability:
    if type(value) is not Capability:
        raise ValueError("capability must be a Capability")
    prerequisites = getattr(value, "prerequisites", None)
    if type(prerequisites) is tuple:
        prerequisites = tuple(_validated_prerequisite(item) for item in prerequisites)
    return Capability(
        getattr(value, "id", None),
        getattr(value, "label", None),
        getattr(value, "lot", None),
        prerequisites,
    )


def _validated_context(value: object) -> CapabilityContext:
    if type(value) is not CapabilityContext:
        raise ValueError("capability context must be a CapabilityContext")
    return CapabilityContext(
        renderer_ready=getattr(value, "renderer_ready", None),
        dataset_loaded=getattr(value, "dataset_loaded", None),
        simulation_active=getattr(value, "simulation_active", None),
        undo_available=getattr(value, "undo_available", None),
        redo_available=getattr(value, "redo_available", None),
    )


@dataclass(frozen=True)
class CapabilityStatus:
    capability: Capability
    available: bool
    missing: tuple[Prerequisite, ...]

    def __post_init__(self) -> None:
        capability = _validated_capability(self.capability)
        if not isinstance(self.available, bool):
            raise ValueError("status availability must be a boolean")  # noqa: TRY004
        if type(self.missing) is not tuple:
            raise ValueError("status missing prerequisites must be Prerequisite values")
        missing = tuple(_validated_prerequisite(item) for item in self.missing)
        missing_keys = [item.key for item in missing]
        if len(missing_keys) != len(set(missing_keys)):
            raise ValueError("status missing prerequisites must not repeat")
        if any(item not in capability.prerequisites for item in missing):
            raise ValueError(
                "status missing prerequisites must belong to the capability"
            )
        positions = [capability.prerequisites.index(item) for item in missing]
        if positions != sorted(positions):
            raise ValueError("status missing prerequisites must be in canonical order")
        if self.available != (not missing):
            raise ValueError("status availability must match its missing prerequisites")

    def _validated_missing(self) -> tuple[Prerequisite, ...]:
        # Reconstructing the status revalidates capability, availability
        # and missing prerequisites mutated after construction.
        status = CapabilityStatus(
            getattr(self, "capability", None),
            getattr(self, "available", None),
            getattr(self, "missing", None),
        )
        return tuple(_validated_prerequisite(item) for item in status.missing)

    @property
    def reason(self) -> str:
        missing = self._validated_missing()
        if not missing:
            return ""
        names = " and ".join(p.description for p in missing)
        return f"requires {names}"

    @property
    def tip(self) -> str:
        """Clear-text tip naming only the currently missing prerequisites."""
        missing = self._validated_missing()
        if not missing:
            return ""
        names = " and ".join(p.description for p in missing)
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
    # New/Open replace the session (refused while a solver is active) and
    # Open DAT Checkpoint arms a restart, so they require an idle
    # simulation like Run/Check/Save.  Open Mesh / Open DAT Result only
    # inspect data and stay available while the solver runs.
    Capability(
        "workbench.action.new_project", "New Project", 1, (PREREQUISITES["idle"],)
    ),
    Capability("workbench.action.open", "Open", 1, (PREREQUISITES["idle"],)),
    Capability("workbench.action.open_mesh", "Open Mesh", 1, ()),
    Capability("workbench.action.open_dat_result", "Open DAT Result", 1, ()),
    Capability(
        "workbench.action.open_dat_checkpoint",
        "Open DAT Checkpoint",
        1,
        (PREREQUISITES["idle"],),
    ),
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
    # Exact str only: a str subclass can carry a hostile __hash__/__eq__
    # and must not crash (or spoof) the registry lookup.
    if type(capability_id) is not str:
        return None
    capability = CAPABILITIES.get(capability_id)
    if capability is None:
        return None
    try:
        validated = _validated_capability(capability)
    except ValueError:
        return None
    # A registry entry mutated after import must not answer under a
    # different identifier than the one it now claims.
    return capability if validated.id == capability_id else None


def evaluate_capability(
    capability_id: str, context: CapabilityContext
) -> CapabilityStatus:
    context = _validated_context(context)
    capability = get_capability(capability_id)
    if capability is None:
        if type(capability_id) is str:
            shown = repr(capability_id[:64])
            if len(capability_id) > 64:
                shown += "…"
        else:
            shown = f"<{type(capability_id).__name__[:64]}>"
        raise KeyError(f"unknown capability: {shown}")
    missing = tuple(
        prerequisite
        for prerequisite in capability.prerequisites
        if not _EVALUATORS[prerequisite.key](context)
    )
    return CapabilityStatus(capability, not missing, missing)
