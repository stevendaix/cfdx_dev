"""Contextual property contracts for the Workbench Properties panel.

The same resolver serves every frontend: workflow selections resolve to
editable typed properties owned by the Case, while mesh selections
(regions, patches, faces) resolve to read-only typed facts owned by the
C++/HDF5 mesh topology.

Every emitted row is typed honestly: a ``REAL`` row always carries a
finite number, a ``BOOL`` row a real boolean, a ``STRING`` row clean
text. Malformed Case or catalog content raises instead of being coerced
into a plausible-looking row (``bool("false")`` is ``True``) or crashing
the panel editor that trusts the declared kind.
"""

from __future__ import annotations

import math
import unicodedata
from dataclasses import dataclass
from typing import Any

from ..case import Case, ExecutionConfig
from ..mesh_model import MeshCatalog, MeshPatch, MeshRegion
from ..selection import FACE_KIND, REGION_KIND, SelectionTarget, parse_selection_id
from ..setup_model import ChangeImpact, ParameterType

# Bounds mirror the neighbouring display contracts: names/labels rendered
# by the panel get the same clean-text rules, paths and displayed values
# the same 4096-char cap, and one editor row per section entry the same
# 4096-entry cap. Counts cross into the native (uint64) mesh layer.
_MAX_TEXT_CHARS = 1024
_MAX_DISPLAY_CHARS = 4096
_MAX_ROWS = 4096
_MAX_COUNT = 2**64 - 1
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def _is_unclean(text: str) -> bool:
    return any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in text)


def _clean_text(value: object, field: str, max_chars: int = _MAX_TEXT_CHARS) -> str:
    # Exact str: a hostile subclass overriding strip crashed validation
    # with a raw RuntimeError, and bidi/format or line/paragraph
    # separators were displayed verbatim unlike every neighbouring row.
    if type(value) is not str:
        raise TypeError(f"{field} must be a string")
    if not value.strip():
        raise ValueError(f"{field} must not be empty")
    if len(value) > max_chars:
        raise ValueError(f"{field} is too long")
    if _is_unclean(value):
        raise ValueError(f"{field} must not contain control characters")
    return value


def _display_text(value: object, field: str) -> str:
    """Text for a read-only row: strings verbatim, other values stringified."""
    if type(value) is str:
        text = value
    elif value is None or type(value) is bool:
        text = str(value)
    elif type(value) is int:
        if abs(value) > _MAX_COUNT:
            raise ValueError(f"{field} is too long")
        text = str(value)
    elif type(value) is float:
        if not math.isfinite(value):
            raise ValueError(f"{field}: expected finite real")
        text = repr(value + 0.0)
    elif type(value) in (dict, list, tuple):
        try:
            text = str(value)
        except Exception as exc:
            raise ValueError(f"{field} must be displayable text") from exc
    else:
        raise ValueError(f"{field} must be displayable text")
    if len(text) > _MAX_DISPLAY_CHARS:
        raise ValueError(f"{field} is too long")
    if _is_unclean(text):
        raise ValueError(f"{field} must not contain control characters")
    return text


def _finite_real(value: object, field: str) -> float:
    # Exact int/float: a hostile subclass __float__ escaped as RuntimeError.
    if type(value) not in (int, float):
        raise ValueError(f"{field}: expected finite real")
    try:
        number = float(value)
    except OverflowError as exc:
        raise ValueError(f"{field}: expected finite real") from exc
    if not math.isfinite(number):
        raise ValueError(f"{field}: expected finite real")
    return number + 0.0


def _cfl(value: object) -> float:
    """CFL contract shared with the setup validator: finite and positive."""
    number = _finite_real(value, "cfl")
    if number <= 0:
        raise ValueError("cfl: must be positive")
    return number


def _count(value: object, field: str) -> int:
    # Exact int inside the native unsigned range: an arbitrary-precision
    # count crashed the panel's text rendering, a hostile subclass its
    # formatting.
    if type(value) is not int:
        raise TypeError(f"{field} must be an integer")
    if value < 0 or value > _MAX_COUNT:
        raise ValueError(f"{field} must be an integer in the native range")
    return value


def _check_case(case: object) -> Case:
    if type(case) is not Case:
        raise TypeError("case must be a Case")
    return case


def _check_key(key: object) -> str:
    if type(key) is not str:
        raise TypeError("property key must be a string")
    return key


def _mapping(case: Case, field: str) -> dict[str, Any]:
    value = getattr(case, field)
    if type(value) is not dict:
        raise ValueError(f"case.{field} must be a mapping")
    return value


def _section(case: Case, field: str) -> dict[str, Any]:
    """A Case section rendered as one editor row per entry, hence bounded."""
    value = _mapping(case, field)
    if len(value) > _MAX_ROWS:
        raise ValueError(f"case.{field} has too many entries")
    return value


@dataclass(frozen=True)
class PropertyState:
    key: str
    label: str
    value: Any
    kind: ParameterType
    unit: str | None = None
    editable: bool = True
    impact: ChangeImpact = ChangeImpact.HOT
    message: str | None = None

    def __post_init__(self) -> None:
        _clean_text(self.key, "property key", _MAX_DISPLAY_CHARS)
        _clean_text(self.label, "property label", _MAX_DISPLAY_CHARS)
        if type(self.kind) is not ParameterType:
            raise TypeError("property kind must be a ParameterType")
        if self.unit is not None:
            _clean_text(self.unit, "property unit")
        if type(self.editable) is not bool:
            raise TypeError("property editable must be boolean")
        if type(self.impact) is not ChangeImpact:
            raise TypeError("property impact must be a ChangeImpact")
        if self.message is not None:
            _clean_text(self.message, "property message")
        if self.kind is ParameterType.BOOL and type(self.value) is not bool:
            raise TypeError("property value: expected bool value")
        if self.kind is ParameterType.INTEGER:
            if type(self.value) is not int:
                raise TypeError("property value: expected integer value")
            if abs(self.value) > _MAX_COUNT:
                raise ValueError("property value: integer out of range")
        if self.kind is ParameterType.REAL:
            # Store the normalised float so -0.0 and int inputs render
            # exactly as the validated value.
            object.__setattr__(
                self, "value", _finite_real(self.value, "property value")
            )
        if self.kind in {ParameterType.STRING, ParameterType.CHOICE}:
            if type(self.value) is not str:
                raise TypeError("property value: expected string value")
            if self.value:
                _display_text(self.value, "property value")


def properties_for_selection(
    case: Case, stable_id: str | None, catalog: MeshCatalog | None = None
) -> tuple[PropertyState, ...]:
    """Resolve a stable navigation ID to typed application properties.

    Mesh selection ids (``region:``/``patch:``) are delegated to the mesh
    resolver and raise when they are malformed or reference objects
    missing from the catalog; without a catalog a well-formed mesh id
    simply has no properties yet. Unknown workflow ids resolve to no
    properties, but a known workflow id over malformed Case content
    raises rather than emitting a mistyped row.
    """
    _check_case(case)
    if stable_id is None:
        return ()
    if type(stable_id) is not str:
        raise TypeError("stable_id must be a string or None")
    if catalog is not None and type(catalog) is not MeshCatalog:
        raise TypeError("catalog must be a MeshCatalog or None")
    if stable_id.startswith(("region:", "patch:")):
        parse_selection_id(stable_id)
        if catalog is None:
            return ()
        return mesh_selection_properties(catalog, stable_id)
    if stable_id == "numerics":
        value = _cfl(_mapping(case, "numerics").get("cfl", 1.0))
        return (PropertyState("numerics.cfl", "CFL", value, ParameterType.REAL),)
    if stable_id == "solver":
        return (
            PropertyState(
                "execution.solver",
                "Solver executable",
                _solver_text(case),
                ParameterType.STRING,
                impact=ChangeImpact.REQUIRES_RESTART,
            ),
        )
    if stable_id == "physics":
        return _physics_properties(case)
    if stable_id == "materials":
        return tuple(
            PropertyState(
                f"materials.{_entry_name(name, 'materials')}",
                name.title(),
                _display_text(value, f"materials.{name}"),
                ParameterType.STRING,
                editable=False,
            )
            for name, value in _section(case, "materials").items()
        )
    if stable_id == "boundaries":
        return _boundary_properties(case)
    return ()


def _entry_name(name: object, section: str) -> str:
    return _clean_text(name, f"{section} entry name")


def _physics_properties(case: Case) -> tuple[PropertyState, ...]:
    rows = []
    for name, value in _section(case, "physics").items():
        _entry_name(name, "physics")
        if type(value) is not dict:
            if isinstance(value, dict):
                raise ValueError(f"physics.{name} must be a mapping")
            # Non-mapping physics entries (e.g. model = "incompressible")
            # carry no enabled toggle to expose.
            continue
        enabled = value.get("enabled", True)
        if type(enabled) is not bool:
            raise ValueError(f"physics.{name}.enabled must be boolean")
        routable = "." not in name
        rows.append(
            PropertyState(
                f"physics.{name}.enabled",
                name.title(),
                enabled,
                ParameterType.BOOL,
                editable=routable,
                impact=ChangeImpact.REQUIRES_RESTART,
                message=(
                    None
                    if routable
                    else "Physics model names containing '.' are not editable here"
                ),
            )
        )
    return tuple(rows)


def _boundary_properties(case: Case) -> tuple[PropertyState, ...]:
    rows = []
    for name, value in _section(case, "boundaries").items():
        _entry_name(name, "boundaries")
        if type(value) is not dict:
            if isinstance(value, dict):
                raise ValueError(f"boundaries.{name} must be a mapping")
            continue
        boundary_type = value.get("type", "")
        rows.append(
            PropertyState(
                f"boundaries.{name}.type",
                name,
                ""
                if boundary_type is None
                else _display_text(boundary_type, f"boundaries.{name}.type"),
                ParameterType.STRING,
                editable=False,
            )
        )
    return tuple(rows)


def _solver_value(value: object) -> str:
    if type(value) is not str:
        raise ValueError("solver executable must be a string")
    solver = value.strip()
    if solver:
        _clean_text(solver, "solver executable", _MAX_DISPLAY_CHARS)
    return solver


def _solver_text(case: Case) -> str:
    if type(case.execution) is not ExecutionConfig:
        raise ValueError("case.execution must be an ExecutionConfig")
    solver = case.execution.solver
    if solver is None:
        return ""
    if type(solver) is not str:
        raise ValueError("execution.solver must be a string")
    return _solver_value(solver)


def mesh_selection_properties(
    catalog: MeshCatalog, stable_id: str
) -> tuple[PropertyState, ...]:
    """Resolve one canonical mesh selection id to read-only typed rows.

    Mesh topology is owned by the C++/HDF5 layer: the inspector may
    describe it, never offer to edit it, so every row is read-only.
    """
    if type(catalog) is not MeshCatalog:
        raise TypeError("catalog must be a MeshCatalog")
    if type(stable_id) is not str:
        raise TypeError("stable_id must be a string")
    target = parse_selection_id(stable_id)
    if target.kind == REGION_KIND:
        return _region_properties(_region_in_catalog(catalog, target.name))
    patch = _patch_in_catalog(catalog, target)
    if target.kind == FACE_KIND:
        face_count = _count(patch.face_count, "mesh patch face_count")
        if target.face_index is None or target.face_index >= face_count:
            raise ValueError("mesh face out of range")
        return (
            _read_only("mesh.object", "Object type", "Face", ParameterType.STRING),
            _read_only(
                "mesh.face", "Face index", target.face_index, ParameterType.INTEGER
            ),
            _read_only("mesh.patch", "Patch", patch.name, ParameterType.STRING),
            _read_only("mesh.region", "Region", patch.region, ParameterType.STRING),
        )
    return _patch_properties(patch)


def set_property(case: Case, key: str, value: Any) -> ChangeImpact:
    """Apply an explicitly routed property to the authoritative Case."""
    _check_case(case)
    _check_key(key)
    parts = key.split(".")
    if key == "numerics.cfl":
        _mapping(case, "numerics")["cfl"] = _cfl(value)
        return ChangeImpact.HOT
    if key == "execution.solver":
        solver = _solver_value(value)
        if type(case.execution) is not ExecutionConfig:
            raise ValueError("case.execution must be an ExecutionConfig")
        case.execution.solver = solver or None
        return ChangeImpact.REQUIRES_RESTART
    if len(parts) == 3 and parts[0] == "physics" and parts[2] == "enabled":
        name = _physics_name(parts[1])
        if type(value) is not bool:
            raise ValueError("physics enabled must be boolean")
        physics = _mapping(case, "physics")
        if name not in physics:
            model: dict[str, Any] = {}
            physics[name] = model
        else:
            model = physics[name]
        if type(model) is not dict:
            raise ValueError(f"physics.{name} must be a mapping")
        model["enabled"] = value
        return ChangeImpact.REQUIRES_RESTART
    raise KeyError("property is not editable")


def get_property(case: Case, key: str) -> Any:
    """Return the current effective value of one routed property key.

    Mirrors the routing and validation of :func:`set_property` so a
    reversible edit captures a value it can actually restore: malformed
    stored content (a non-boolean ``enabled``, a non-positive CFL)
    raises here instead of producing an undo that fails later. A missing
    physics model still exposes the effective enabled default. Keys
    outside the routed surface raise ``KeyError`` exactly like
    ``set_property``.
    """
    _check_case(case)
    _check_key(key)
    if key == "numerics.cfl":
        return _cfl(_mapping(case, "numerics").get("cfl", 1.0))
    if key == "execution.solver":
        return _solver_text(case)
    parts = key.split(".")
    if len(parts) == 3 and parts[0] == "physics" and parts[2] == "enabled":
        name = _physics_name(parts[1])
        model = _mapping(case, "physics").get(name)
        if model is None:
            return True
        if type(model) is not dict:
            raise ValueError(f"physics.{name} must be a mapping")
        enabled = model.get("enabled", True)
        if type(enabled) is not bool:
            raise ValueError(f"physics.{name}.enabled must be boolean")
        return enabled
    raise KeyError("property is not editable")


def _physics_name(name: str) -> str:
    if not name or name != name.strip():
        raise ValueError("physics model name must not be empty")
    return _clean_text(name, "physics model name")


def _read_only(key: str, label: str, value: Any, kind: ParameterType) -> PropertyState:
    """Build one read-only inspector row for a mesh fact."""
    return PropertyState(key, label, value, kind, editable=False)


def _region_properties(region: MeshRegion) -> tuple[PropertyState, ...]:
    return (
        _read_only("mesh.object", "Object type", "Region", ParameterType.STRING),
        _read_only(
            "mesh.cells",
            "Cells",
            _count(region.n_cells, "mesh region n_cells"),
            ParameterType.INTEGER,
        ),
        _read_only(
            "mesh.faces",
            "Faces",
            _count(region.n_faces, "mesh region n_faces"),
            ParameterType.INTEGER,
        ),
        _read_only(
            "mesh.points",
            "Points",
            _count(region.n_points, "mesh region n_points"),
            ParameterType.INTEGER,
        ),
        _read_only(
            "mesh.patches",
            "Patches",
            _patch_count(region),
            ParameterType.INTEGER,
        ),
    )


def _patch_count(region: MeshRegion) -> int:
    if type(region.patches) is not tuple:
        raise TypeError("mesh region patches must be a tuple")
    return len(region.patches)


def _patch_properties(patch: MeshPatch) -> tuple[PropertyState, ...]:
    return (
        _read_only("mesh.object", "Object type", "Patch", ParameterType.STRING),
        _read_only("mesh.patch_type", "Patch type", patch.type, ParameterType.STRING),
        _read_only(
            "mesh.faces",
            "Faces",
            _count(patch.face_count, "mesh patch face_count"),
            ParameterType.INTEGER,
        ),
        _read_only("mesh.region", "Region", patch.region, ParameterType.STRING),
    )


def _region_in_catalog(catalog: MeshCatalog, name: str) -> MeshRegion:
    if type(catalog.regions) is not tuple:
        raise TypeError("mesh catalog regions must be a tuple")
    matches = []
    for region in catalog.regions:
        if type(region) is not MeshRegion or type(region.name) is not str:
            raise TypeError("mesh catalog regions must be MeshRegion entries")
        if region.name == name:
            matches.append(region)
    if not matches:
        raise KeyError("mesh region not found")
    if len(matches) > 1:
        raise ValueError("mesh region is ambiguous in catalog")
    return matches[0]


def _patch_in_catalog(catalog: MeshCatalog, target: SelectionTarget) -> MeshPatch:
    if type(catalog.patches) is not tuple:
        raise TypeError("mesh catalog patches must be a tuple")
    region = target.region or "default"
    matches = []
    for patch in catalog.patches:
        if (
            type(patch) is not MeshPatch
            or type(patch.name) is not str
            or type(patch.region) is not str
        ):
            raise TypeError("mesh catalog patches must be MeshPatch entries")
        if patch.name == target.name and patch.region == region:
            matches.append(patch)
    if not matches:
        raise KeyError("mesh patch not found")
    if len(matches) > 1:
        raise ValueError("mesh patch is ambiguous in catalog")
    return matches[0]
