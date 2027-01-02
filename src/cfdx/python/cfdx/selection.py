"""Stable selection identity scheme shared by the GUI browser and 3D view.

The mesh browser and the PyVistaQt view navigate the same mesh objects, so
both consume one canonical id scheme: ``region:<name>`` for regions,
``[region:<r>/]patch:<name>`` for patches and ``<patch id>/face:<k>`` for
zero-based faces.  The default region carries no prefix, ids are strict,
and anything the parser rejects can never reach the renderer.
"""

from __future__ import annotations

import re
import unicodedata
from dataclasses import dataclass

PATCH_KIND = "patch"
FACE_KIND = "face"
REGION_KIND = "region"

_INVALID_ID = "invalid selection stable id"
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})
_DEFAULT_REGION = "default"
# Face indices cross into the native (size_t) mesh layer.
_MAX_FACE_INDEX = 2**64 - 1

_FACE_PATTERN = (
    r"^(?:(?P<region_kind>region):(?P<region>[^/:]+)/)?"
    r"(?P<patch_kind>patch):(?P<patch>[^/:]+)/"
    r"(?P<face_kind>face):(?P<face_index>(0|[1-9][0-9]*))$"
)
_PATCH_PATTERN = (
    r"^(?:(?P<region_kind>region):(?P<region>[^/:]+)/)?"
    r"(?P<patch_kind>patch):(?P<patch>[^/:]+)$"
)
_REGION_PATTERN = r"^region:(?P<region>[^/:]+)$"

_FACE_RE = re.compile(_FACE_PATTERN)
_PATCH_RE = re.compile(_PATCH_PATTERN)
_REGION_RE = re.compile(_REGION_PATTERN)


@dataclass(frozen=True)
class SelectionTarget:
    """One canonical mesh selection: a region, a patch or a single face."""

    kind: str
    stable_id: str
    name: str
    region: str | None = None
    face_index: int | None = None


def _exact_text(value: str) -> str:
    """Return the exact stored text, ignoring str-subclass behaviour."""
    if not isinstance(value, str):
        raise TypeError(_INVALID_ID)
    return str.__str__(value)


def _canonical_name(value: str) -> str:
    """Reject names that would break the canonical id syntax."""
    exact = _exact_text(value)
    if (
        not exact
        or exact != exact.strip()
        or "/" in exact
        or ":" in exact
        or any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in exact)
    ):
        raise ValueError(_INVALID_ID)
    return exact


def _scoped_region(region: str | None) -> str | None:
    """Validate a patch/face region; the default region carries no prefix."""
    if region is None:
        return None
    canonical = _canonical_name(region)
    if canonical == _DEFAULT_REGION:
        raise ValueError(_INVALID_ID)
    return canonical


def _face_index(value: object) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise TypeError(_INVALID_ID)
    # Judge and return the exact stored integer, not subclass behaviour.
    exact = int.__int__(value)
    if exact < 0 or exact > _MAX_FACE_INDEX:
        raise ValueError(_INVALID_ID)
    return exact


def parse_selection_id(stable_id: str) -> SelectionTarget:
    """Parse one canonical selection id or raise ``ValueError``."""
    stable_id = _exact_text(stable_id)
    match = _FACE_RE.match(stable_id)
    if match is not None:
        digits = match.group("face_index")
        if len(digits) > 20:
            raise ValueError(_INVALID_ID)
        return SelectionTarget(
            FACE_KIND,
            stable_id,
            _canonical_name(match.group("patch")),
            region=_scoped_region(match.group("region")),
            face_index=_face_index(int(digits)),
        )
    match = _PATCH_RE.match(stable_id)
    if match is not None:
        return SelectionTarget(
            PATCH_KIND,
            stable_id,
            _canonical_name(match.group("patch")),
            region=_scoped_region(match.group("region")),
        )
    match = _REGION_RE.match(stable_id)
    if match is not None:
        return SelectionTarget(
            REGION_KIND, stable_id, _canonical_name(match.group("region"))
        )
    raise ValueError(_INVALID_ID)


def patch_selection_id(name: str, region: str | None = None) -> str:
    """Build the canonical patch id; the default region adds no prefix."""
    canonical = _canonical_name(name)
    if region is None:
        return f"patch:{canonical}"
    canonical_region = _canonical_name(region)
    if canonical_region == _DEFAULT_REGION:
        return f"patch:{canonical}"
    return f"region:{canonical_region}/patch:{canonical}"


def region_selection_id(name: str) -> str:
    """Build the canonical region id."""
    return f"region:{_canonical_name(name)}"


def face_selection_id(patch_id: str, face_index: int) -> str:
    """Build the canonical zero-based face id for a loaded patch id."""
    target = parse_selection_id(patch_id)
    if target.kind != PATCH_KIND:
        raise ValueError(_INVALID_ID)
    return f"{target.stable_id}/face:{_face_index(face_index)}"


def selection_label(target: SelectionTarget) -> str:
    """Return a short human-readable label for status bars."""
    if not isinstance(target, SelectionTarget):
        raise TypeError(_INVALID_ID)
    # A hand-built target must still be the canonical target its id parses to,
    # so a label can never describe a selection the renderer would reject.
    # Fields are judged on their exact stored values, and the label is built
    # from the parsed target, never from subclass behaviour.
    parsed = parse_selection_id(target.stable_id)
    try:
        exact_region = None if target.region is None else _exact_text(target.region)
        exact_face = (
            None if target.face_index is None else _face_index(target.face_index)
        )
        matches = (
            _exact_text(target.kind) == parsed.kind
            and _exact_text(target.name) == parsed.name
            and exact_region == parsed.region
            and exact_face == parsed.face_index
        )
    except (TypeError, ValueError):
        raise ValueError(_INVALID_ID) from None
    if not matches:
        raise ValueError(_INVALID_ID)
    target = parsed
    if target.kind == REGION_KIND:
        return f"Region {target.name}"
    if target.kind == FACE_KIND:
        patch_part = f"Face {target.face_index} on patch {target.name}"
        if target.region is None:
            return patch_part
        return f"{patch_part} — region {target.region}"
    if target.kind == PATCH_KIND:
        if target.region is None:
            return f"Patch {target.name}"
        return f"Patch {target.name} — region {target.region}"
    raise ValueError(_INVALID_ID)
