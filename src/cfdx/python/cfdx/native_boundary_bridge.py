"""Explicit, lossless Workbench field-boundary to native CFDX C++ CaseSetup bridge.

Only a native case with existing case_setup_json can be the source. Preserve
all numerical, turbulence, and material settings; do not invent them from a
GUI form. A new output case is created transactionally (never in-place).
"""

from __future__ import annotations

import json
import math
import os
import shutil
import tempfile
import unicodedata
from collections.abc import Mapping
from pathlib import Path

import h5py

from .boundary_editor import condition_for_field

_ALLOWED = {"velocity", "pressure", "temperature", "k", "omega"}
_KIND = {"inlet", "outlet", "wall", "symmetry", "pressure_outlet"}
_NATIVE_FIELDS = {"velocity", "pressure", "temperature"}
_FIELD_MODES = {"FIXED_VALUE", "ZERO_GRADIENT", "FIXED_GRADIENT"}
_SST_FIELDS = {"k", "omega"}
_SST_TYPES = {
    "fixed_value",
    "zero_gradient",
    "wall_k_zero",
    "wall_kq_r",
    "wall_omega_sst",
}
_MAX_NAME_CHARS = 256
_MAX_TEXT_CHARS = 4096
_MAX_STRING_CHARS = 1024 * 1024
_MAX_PATCHES = 4096
_MAX_JSON_CHARS = 16 * 1024 * 1024
_MAX_DEPTH = 100
_MAX_NODES = 1024 * 1024
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


class NativeBoundaryError(ValueError):
    """Editor data cannot be applied to the native C++ solver safely."""


def _exact_text(value, max_chars, *, clean=False):
    """Exact bounded str judged on its stored value, or None.

    Subclass hooks (__eq__/__hash__/__format__) never run: the stored text
    is round-tripped through the C encode/decode slots, which also rejects
    surrogates that JSON/HDF5 cannot carry.
    """
    if not isinstance(value, str):
        return None
    try:
        text = str.encode(value, "utf-8").decode("utf-8")
    except (UnicodeEncodeError, UnicodeDecodeError):
        return None
    if len(text) > max_chars:
        return None
    if clean and any(
        unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in text
    ):
        return None
    return text


def _patch_name(value):
    text = _exact_text(value, _MAX_NAME_CHARS, clean=True)
    if text is None or not text.strip():
        return None
    return text


def _member(value, allowed):
    text = _exact_text(value, _MAX_NAME_CHARS, clean=True)
    return text if text in allowed else None


def _finite(value, name):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise NativeBoundaryError(f"{name} must be finite")
    try:
        # C slots: a hostile subclass __float__ must not leak a raw error,
        # and a lying one must not replace the stored value.
        number = (
            float.__float__(value) if isinstance(value, float) else int.__float__(value)
        )
    except (OverflowError, ValueError):
        raise NativeBoundaryError(f"{name} must be finite") from None
    if not math.isfinite(number):
        raise NativeBoundaryError(f"{name} must be finite")
    return number if number else 0.0


def _snapshot_mapping(value, max_entries=_MAX_TEXT_CHARS):
    """Exact dict copy of a mapping, read through the C slots when possible.

    A dict subclass with lying get/items overrides is read on its stored
    contents; any failure (hostile key hash/eq) is a clean rejection.
    """
    if isinstance(value, dict):
        if dict.__len__(value) > max_entries:
            return None
        try:
            return {key: dict.__getitem__(value, key) for key in dict.__iter__(value)}
        except Exception:  # noqa: BLE001 - hostile key hash/eq
            return None
    if isinstance(value, Mapping):
        try:
            snapshot = {}
            for key in value:
                if len(snapshot) >= max_entries:
                    return None
                snapshot[key] = value[key]
            return snapshot
        except Exception:  # noqa: BLE001 - hostile mapping hooks
            return None
    return None


def _snapshot_sequence(value, max_items):
    """Exact list copy of a list/tuple, bypassing hostile subclass hooks."""
    if isinstance(value, list):
        if list.__len__(value) > max_items:
            return None
        return [list.__getitem__(value, i) for i in range(list.__len__(value))]
    if isinstance(value, tuple):
        if tuple.__len__(value) > max_items:
            return None
        return [tuple.__getitem__(value, i) for i in range(tuple.__len__(value))]
    return None


def _deep_copy_json(value, _depth=0, _counter=None, _seen=None):
    """Validated deep copy of a JSON value; the result aliases nothing.

    Preserved native metadata must be strict JSON (exact text keys, finite
    numbers, bounded depth/size, no cycles) so the payload handed to the
    C++ solver is exactly the payload that was validated here.
    """
    if _counter is None:
        _counter = [0]
        _seen = set()
    _counter[0] += 1
    if _counter[0] > _MAX_NODES or _depth > _MAX_DEPTH:
        raise NativeBoundaryError("native CaseSetup payload is too large or too deep")
    if value is None or isinstance(value, bool):
        return value
    if isinstance(value, int):
        number = int.__int__(value)
        if not -(2**63) <= number <= 2**64 - 1:
            raise NativeBoundaryError("native CaseSetup integer is out of range")
        return number
    if isinstance(value, float):
        number = float.__float__(value)
        if not math.isfinite(number):
            raise NativeBoundaryError("native CaseSetup payload is not strict JSON")
        return number if number else 0.0
    if isinstance(value, str):
        text = _exact_text(value, _MAX_STRING_CHARS)
        if text is None:
            raise NativeBoundaryError("native CaseSetup text is malformed or too long")
        return text
    if isinstance(value, (list, tuple, Mapping)):
        if id(value) in _seen:
            raise NativeBoundaryError("native CaseSetup payload is not strict JSON")
        _seen.add(id(value))
        try:
            if isinstance(value, Mapping):
                snapshot = _snapshot_mapping(value, max_entries=_MAX_NODES)
                if snapshot is None:
                    raise NativeBoundaryError(
                        "native CaseSetup payload is not strict JSON"
                    )
                result = {}
                for key, item in snapshot.items():
                    exact_key = _exact_text(key, _MAX_TEXT_CHARS)
                    if exact_key is None or exact_key in result:
                        raise NativeBoundaryError(
                            "native CaseSetup payload is not strict JSON"
                        )
                    result[exact_key] = _deep_copy_json(
                        item, _depth + 1, _counter, _seen
                    )
                return result
            items = _snapshot_sequence(value, _MAX_NODES)
            if items is None:
                raise NativeBoundaryError("native CaseSetup payload is too large")
            return [
                _deep_copy_json(item, _depth + 1, _counter, _seen) for item in items
            ]
        finally:
            _seen.discard(id(value))
    raise NativeBoundaryError("native CaseSetup payload must contain only JSON values")


def _sanitized_editor(editor, kind, fields):
    """Exact-container editor view so condition_for_field sees no hooks."""
    sanitized = {"type": kind, "fields": list(fields)}
    staged = _snapshot_mapping(editor.get("field_conditions"))
    if "field_conditions" in editor:
        conditions = {}
        if staged is not None:
            for key, entry in staged.items():
                exact_key = _exact_text(key, _MAX_NAME_CHARS, clean=True)
                if exact_key is None:
                    continue
                entry_snapshot = _snapshot_mapping(entry)
                if entry_snapshot is None:
                    conditions[exact_key] = entry
                    continue
                clean_entry = {}
                for entry_key, entry_value in entry_snapshot.items():
                    exact_entry_key = _exact_text(
                        entry_key, _MAX_NAME_CHARS, clean=True
                    )
                    if exact_entry_key is None:
                        continue
                    if exact_entry_key == "velocity_value":
                        vector = _snapshot_sequence(entry_value, _MAX_TEXT_CHARS)
                        if vector is not None:
                            entry_value = vector
                    clean_entry[exact_entry_key] = entry_value
                conditions[exact_key] = clean_entry
        sanitized["field_conditions"] = conditions
    for legacy_key in (
        "velocity_type",
        "velocity_value",
        "scalar_type",
        "value",
        "gradient",
    ):
        if legacy_key in editor:
            legacy_value = editor[legacy_key]
            if legacy_key == "velocity_value":
                vector = _snapshot_sequence(legacy_value, _MAX_TEXT_CHARS)
                if vector is not None:
                    legacy_value = vector
            sanitized[legacy_key] = legacy_value
    return sanitized


def translate_patch(
    name: str, editor: Mapping[str, object], original: Mapping[str, object]
) -> dict:
    """Translate all declared fields; preserve unrelated native BC metadata."""
    name = _patch_name(name)
    if name is None:
        raise NativeBoundaryError("invalid native patch name")
    editor = _snapshot_mapping(editor)
    if editor is None or not isinstance(original, Mapping):
        raise NativeBoundaryError(f"{name}: editor and native patch must be mappings")
    result = _deep_copy_json(original)
    if not isinstance(result, dict):
        raise NativeBoundaryError(f"{name}: editor and native patch must be mappings")
    if "patch_name" in result and _patch_name(result["patch_name"]) != name:
        raise NativeBoundaryError(f"{name}: native patch name differs")
    result["patch_name"] = name
    kind = _member(editor.get("type"), _KIND)
    if kind is None:
        raise NativeBoundaryError(f"unsupported native patch kind for {name}")
    original_kind = _exact_text(result.get("type"), _MAX_NAME_CHARS, clean=True)
    if kind != original_kind and not (
        kind == "outlet" and original_kind == "pressure_outlet"
    ):
        raise NativeBoundaryError(
            f"{name}: patch kind differs from native case; do not reinterpret geometry"
        )
    result["type"] = original_kind
    raw_fields = editor.get("fields", [])
    field_items = (
        _snapshot_sequence(raw_fields, len(_ALLOWED))
        if isinstance(raw_fields, list)
        else None
    )
    fields = (
        [_member(field, _ALLOWED) for field in field_items]
        if field_items is not None
        else None
    )
    if (
        fields is None
        or any(field is None for field in fields)
        or len(fields) != len(set(fields))
    ):
        raise NativeBoundaryError(
            f"{name}: duplicate, unsupported or malformed field list"
        )
    if kind == "symmetry" and fields:
        raise NativeBoundaryError(
            f"{name}: symmetry cannot declare explicit fields in this bridge"
        )
    # Preserve unmodified SST conditions and case provenance. Do not project a
    # velocity condition onto pressure or temperature via the legacy value_type.
    # Preserved conditions the editor does not overwrite must already satisfy
    # the native C++ contract; copying them through unchecked would export a
    # case the solver rejects (or silently reads as UNKNOWN).
    raw_native_fields = _snapshot_mapping(result.get("field_conditions", {}))
    if raw_native_fields is None:
        raise NativeBoundaryError(f"{name}: malformed native field_conditions")
    native_fields = {}
    for key, condition in raw_native_fields.items():
        field = _member(key, _NATIVE_FIELDS)
        if field is None or field in native_fields:
            raise NativeBoundaryError(f"{name}: malformed native field_conditions")
        native_fields[field] = condition
        if field in fields:
            continue  # replaced by the editor condition below
        condition_snapshot = _snapshot_mapping(condition)
        mode = (
            _member(condition_snapshot.get("type"), _FIELD_MODES)
            if condition_snapshot is not None
            else None
        )
        values = (
            _snapshot_sequence(condition_snapshot.get("value"), 3)
            if condition_snapshot is not None
            else None
        )
        if (
            mode is None
            or values is None
            or len(values) != (3 if field == "velocity" else 1)
            or (field == "velocity" and mode == "FIXED_GRADIENT")
        ):
            raise NativeBoundaryError(f"{name}: malformed native field_conditions")
        checked = [_finite(v, f"{name}.{field}") for v in values]
        if field == "temperature" and (
            checked[0] < 0 or (mode == "FIXED_VALUE" and checked[0] == 0)
        ):
            raise NativeBoundaryError("absolute temperature must be positive kelvin")
        condition["type"] = mode
        condition["value"] = checked
        if "gradient" in condition:
            condition["gradient"] = _finite(
                condition["gradient"], f"{name}.{field}.gradient"
            )
    raw_sst = result.get("sst_scalar_conditions", [])
    sst_items = (
        _snapshot_sequence(raw_sst, _MAX_PATCHES) if isinstance(raw_sst, list) else None
    )
    if sst_items is None:
        raise NativeBoundaryError(f"{name}: malformed native sst_scalar_conditions")
    sst_conditions = {}
    for item in sst_items:
        item_snapshot = _snapshot_mapping(item)
        field = (
            _member(item_snapshot.get("field"), _SST_FIELDS)
            if item_snapshot is not None
            else None
        )
        if field is None or field in sst_conditions:
            raise NativeBoundaryError(
                f"{name}: malformed or duplicated native SST condition field"
            )
        sst_conditions[field] = item
        if field in fields:
            continue  # replaced by the editor condition below
        sst_type = _member(item_snapshot.get("type"), _SST_TYPES)
        if sst_type is None:
            raise NativeBoundaryError(f"{name}: malformed native sst_scalar_conditions")
        item["field"] = field
        item["type"] = sst_type
        if "value" in item:
            value = _finite(item["value"], f"{name}.{field}.value")
            if value < 0:
                raise NativeBoundaryError(
                    f"{field} boundary value must be non-negative"
                )
            item["value"] = value
    sanitized = _sanitized_editor(editor, kind, fields)
    for field in fields:
        info = condition_for_field(sanitized, field)
        mode = _exact_text(
            info.get("velocity_type" if field == "velocity" else "scalar_type"),
            _MAX_NAME_CHARS,
            clean=True,
        )
        if field == "velocity":
            if mode not in {"FIXED_VALUE", "ZERO_GRADIENT"}:
                raise NativeBoundaryError(f"{name}: velocity mode is not supported")
            velocity = _snapshot_sequence(info.get("velocity_value"), 3)
            if velocity is None or len(velocity) != 3:
                raise NativeBoundaryError(f"{name}: velocity requires three components")
            values = [_finite(v, f"{name}.velocity") for v in velocity]
            native_fields[field] = {"type": mode, "value": values, "gradient": 0.0}
        elif field in ("pressure", "temperature"):
            if mode not in _FIELD_MODES:
                raise NativeBoundaryError(f"{name}: {field} mode unsupported")
            if mode == "FIXED_VALUE" and "value" not in info:
                raise NativeBoundaryError(f"{name}: {field} value is required")
            if mode == "FIXED_GRADIENT" and "gradient" not in info:
                raise NativeBoundaryError(f"{name}: {field} gradient is required")
            value = _finite(info.get("value", 0), f"{name}.{field}.value")
            gradient = _finite(info.get("gradient", 0), f"{name}.{field}.gradient")
            if field == "temperature" and (
                value < 0 or (mode == "FIXED_VALUE" and value == 0)
            ):
                raise NativeBoundaryError(
                    "absolute temperature must be positive kelvin"
                )
            native_fields[field] = {
                "type": mode,
                "value": [value],
                "gradient": gradient,
            }
        elif field in ("k", "omega"):
            if mode != "ZERO_GRADIENT" and "value" not in info:
                raise NativeBoundaryError(f"{name}: {field} value is required")
            value = _finite(info.get("value", 0), f"{name}.{field}.value")
            if value < 0:
                raise NativeBoundaryError(
                    f"{field} boundary value must be non-negative"
                )
            if kind == "wall":
                if (
                    field == "k"
                    and mode in ("WALL_K_ZERO", "FIXED_VALUE")
                    and value == 0
                ):
                    native_type = "wall_k_zero"
                elif field == "omega" and mode == "WALL_OMEGA_SST":
                    native_type = "wall_omega_sst"
                else:
                    raise NativeBoundaryError(
                        f"{name}: wall {field} requires a certified wall condition"
                    )
            elif mode in {"FIXED_VALUE", "ZERO_GRADIENT"}:
                if mode == "FIXED_VALUE" and value == 0:
                    raise NativeBoundaryError(
                        f"{field} fixed boundary must be positive"
                    )
                native_type = mode.lower()
            else:
                raise NativeBoundaryError(f"{name}: unsupported SST mode for {field}")
            sst_conditions[field] = {
                "field": field,
                "type": native_type,
                "value": value,
            }
    result["field_conditions"] = native_fields
    result["sst_scalar_conditions"] = [
        sst_conditions[key] for key in sorted(sst_conditions)
    ]
    return result


def build_native_boundary_payload(
    existing: dict, editor_boundaries: Mapping[str, object]
) -> dict:
    """Update only known patch boundaries in the existing native C++ JSON."""
    if not isinstance(existing, dict):
        raise NativeBoundaryError("native CaseSetup boundary_conditions missing")
    result = _deep_copy_json(existing)
    original = result.get("boundary_conditions")
    if not isinstance(original, list) or not original or len(original) > _MAX_PATCHES:
        raise NativeBoundaryError("native CaseSetup boundary_conditions malformed")
    if any(not isinstance(entry, dict) for entry in original):
        raise NativeBoundaryError("native CaseSetup boundary_conditions malformed")
    names = [_patch_name(entry.get("patch_name")) for entry in original]
    if any(name is None for name in names) or len(names) != len(set(names)):
        raise NativeBoundaryError("invalid or duplicated native patch names")
    editor_snapshot = _snapshot_mapping(editor_boundaries, max_entries=_MAX_PATCHES)
    if editor_snapshot is None:
        raise NativeBoundaryError("editor boundaries must be a mapping")
    editor_by_name = {}
    for key, value in editor_snapshot.items():
        exact_key = _patch_name(key)
        if exact_key is None or exact_key in editor_by_name:
            raise NativeBoundaryError(
                "editor and native mesh patches differ; all native patches must be configured"
            )
        editor_by_name[exact_key] = value
    if set(editor_by_name) != set(names):
        raise NativeBoundaryError(
            "editor and native mesh patches differ; all native patches must be configured"
        )
    result["boundary_conditions"] = [
        translate_patch(name, editor_by_name[name], entry)
        for name, entry in zip(names, original)
    ]
    return result


def _resolve_path_text(value):
    """Resolve a path argument exactly once to clean bounded text, or None."""
    if isinstance(value, str):
        raw = value
    elif isinstance(value, os.PathLike):
        try:
            raw = os.fspath(value)
        except Exception:  # noqa: BLE001 - hostile __fspath__
            return None
    else:
        return None
    text = _exact_text(raw, _MAX_TEXT_CHARS, clean=True)
    return text if text else None


def _read_case_setup_json(path):
    """Raw case_setup_json text of an HDF5 case, or a clean rejection."""
    try:
        with h5py.File(path, "r") as h5:
            raw = h5.attrs.get("case_setup_json")
    except (OSError, RuntimeError, ValueError) as exc:
        raise NativeBoundaryError("source is not a readable HDF5 native case") from exc
    if isinstance(raw, bytes):
        try:
            raw = raw.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise NativeBoundaryError(
                "native C++ case_setup_json is not valid UTF-8"
            ) from exc
    text = _exact_text(raw, _MAX_JSON_CHARS)
    if text is None:
        raise NativeBoundaryError(
            "source has no native C++ case_setup_json; cannot synthesize physics"
        )
    return text


def write_native_boundary_case(
    source: str | Path, destination: str | Path, editor_boundaries: Mapping[str, object]
) -> Path:
    """Create a separate, solver-readable HDF5 artifact; leave source untouched.

    This writes the native C++ root attribute, not /case/config. A caller must
    clearly label the result an exported *solver case*, not an editor save.
    """
    source_text = _resolve_path_text(source)
    destination_text = _resolve_path_text(destination)
    if source_text is None or destination_text is None:
        raise NativeBoundaryError("source and destination must be non-empty paths")
    try:
        source_path = Path(source_text).resolve()
        destination_path = Path(destination_text).absolute()
        source_is_file = source_path.is_file()
        destination_is_symlink = destination_path.is_symlink()
    except (OSError, RuntimeError, ValueError) as exc:
        raise NativeBoundaryError(
            "source must exist and output must be a different, non-symlink path"
        ) from exc
    if not source_is_file or source_path == destination_path or destination_is_symlink:
        raise NativeBoundaryError(
            "source must exist and output must be a different, non-symlink path"
        )
    if not destination_path.name.endswith(".cfdx.h5"):
        raise NativeBoundaryError("native solver case output must end in .cfdx.h5")
    try:
        destination_exists = destination_path.exists()
    except OSError as exc:
        raise NativeBoundaryError(
            "native solver case destination is not usable"
        ) from exc
    if destination_exists:
        raise NativeBoundaryError(
            "destination exists; refuse to overwrite another case"
        )
    raw = _read_case_setup_json(source_path)

    def _strict_object(pairs):
        obj = {}
        for key, value in pairs:
            if key in obj:
                raise NativeBoundaryError(
                    f"duplicated key in native case_setup_json: {key!r}"
                )
            obj[key] = value
        return obj

    def _reject_constant(constant):
        raise NativeBoundaryError(
            f"non-finite constant in native case_setup_json: {constant}"
        )

    def _strict_float(text):
        number = float(text)
        if not math.isfinite(number):
            raise NativeBoundaryError("non-finite number in native case_setup_json")
        return number

    def _strict_int(text):
        number = int(text)
        if not -(2**63) <= number <= 2**64 - 1:
            raise NativeBoundaryError("integer out of range in native case_setup_json")
        return number

    try:
        original = json.loads(
            raw,
            object_pairs_hook=_strict_object,
            parse_constant=_reject_constant,
            parse_float=_strict_float,
            parse_int=_strict_int,
        )
    except NativeBoundaryError:
        raise
    except (ValueError, RecursionError) as exc:
        raise NativeBoundaryError(
            "native C++ case_setup_json is not valid JSON"
        ) from exc
    payload = build_native_boundary_payload(original, editor_boundaries)
    try:
        data = json.dumps(
            payload, separators=(",", ":"), sort_keys=True, allow_nan=False
        )
    except (ValueError, RecursionError) as exc:
        raise NativeBoundaryError(
            "native CaseSetup payload is not strict JSON"
        ) from exc
    try:
        destination_path.parent.mkdir(parents=True, exist_ok=True)
        handle, temp = tempfile.mkstemp(
            prefix=".cfdx-native-bcs-", suffix=".cfdx.h5", dir=destination_path.parent
        )
    except OSError as exc:
        raise NativeBoundaryError(
            "native solver case destination directory is not usable"
        ) from exc
    os.close(handle)
    try:
        try:
            shutil.copyfile(source_path, temp)  # stream copy, not load mesh into RAM
        except OSError as exc:
            raise NativeBoundaryError("native solver case could not be copied") from exc
        # The copied file must be the case that was validated: if the source
        # changed between validation and copy, abort instead of exporting a
        # hybrid of one mesh with another case's boundary conditions.
        if _read_case_setup_json(temp) != raw:
            raise NativeBoundaryError(
                "source changed during export; refusing to write a hybrid case"
            )
        try:
            with h5py.File(temp, "r+") as h5:
                h5.attrs["case_setup_json"] = data
                h5.attrs["workbench_native_boundary_bridge_version"] = "1"
        except (OSError, RuntimeError, ValueError) as exc:
            raise NativeBoundaryError(
                "native solver case could not be written"
            ) from exc
        # Link, never replace: a destination created during the copy must
        # not be overwritten.
        try:
            os.link(temp, destination_path)
        except FileExistsError as exc:
            raise NativeBoundaryError(
                "destination exists; refuse to overwrite another case"
            ) from exc
        except OSError as exc:
            raise NativeBoundaryError(
                "native solver case could not be created"
            ) from exc
    finally:
        try:
            if os.path.exists(temp):
                os.unlink(temp)
        except OSError:
            pass
    return destination_path
