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
from collections.abc import Mapping
from pathlib import Path

import h5py

from .boundary_editor import condition_for_field

_ALLOWED = {"velocity", "pressure", "temperature", "k", "omega"}
_KIND = {"inlet", "outlet", "wall", "symmetry", "pressure_outlet"}


class NativeBoundaryError(ValueError):
    """Editor data cannot be applied to the native C++ solver safely."""


def _finite(value, name):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise NativeBoundaryError(f"{name} must be finite")
    try:
        number = float(value)
    except OverflowError:
        raise NativeBoundaryError(f"{name} must be finite") from None
    if not math.isfinite(number):
        raise NativeBoundaryError(f"{name} must be finite")
    return number


def _valid_patch_name(name) -> bool:
    return (
        isinstance(name, str)
        and bool(name)
        and all(ord(char) >= 32 and ord(char) != 127 for char in name)
        and not any(0xD800 <= ord(char) <= 0xDFFF for char in name)
    )


def _is_member(value, allowed) -> bool:
    return isinstance(value, str) and value in allowed


def translate_patch(
    name: str, editor: Mapping[str, object], original: Mapping[str, object]
) -> dict:
    """Translate all declared fields; preserve unrelated native BC metadata."""
    if not _valid_patch_name(name):
        raise NativeBoundaryError(f"invalid native patch name: {name!r}")
    if not isinstance(editor, Mapping) or not isinstance(original, Mapping):
        raise NativeBoundaryError(f"{name}: editor and native patch must be mappings")
    kind = editor.get("type")
    if not _is_member(kind, _KIND):
        raise NativeBoundaryError(f"unsupported native patch kind for {name}: {kind}")
    if kind != original.get("type") and not (
        kind == "outlet" and original.get("type") == "pressure_outlet"
    ):
        raise NativeBoundaryError(
            f"{name}: patch kind differs from native case; do not reinterpret geometry"
        )
    fields = editor.get("fields", [])
    if (
        not isinstance(fields, list)
        or any(not _is_member(field, _ALLOWED) for field in fields)
        or len(fields) != len(set(fields))
    ):
        raise NativeBoundaryError(
            f"{name}: duplicate, unsupported or malformed field list"
        )
    if kind == "symmetry" and fields:
        raise NativeBoundaryError(
            f"{name}: symmetry cannot declare explicit fields in this bridge"
        )
    result = dict(original)
    # Preserve unmodified SST conditions and case provenance. Do not project a
    # velocity condition onto pressure or temperature via the legacy value_type.
    raw_native_fields = result.get("field_conditions", {})
    if not isinstance(raw_native_fields, Mapping) or any(
        not isinstance(key, str) or not key for key in raw_native_fields
    ):
        raise NativeBoundaryError(f"{name}: malformed native field_conditions")
    native_fields = dict(raw_native_fields)
    raw_sst = result.get("sst_scalar_conditions", [])
    if not isinstance(raw_sst, list) or any(
        not isinstance(item, Mapping) or not _valid_patch_name(item.get("field"))
        for item in raw_sst
    ):
        raise NativeBoundaryError(f"{name}: malformed native sst_scalar_conditions")
    if len({item["field"] for item in raw_sst}) != len(raw_sst):
        raise NativeBoundaryError(f"{name}: duplicated native SST condition field")
    sst_conditions = {item["field"]: dict(item) for item in raw_sst}
    for field in fields:
        info = condition_for_field(editor, field)
        mode = info.get("velocity_type" if field == "velocity" else "scalar_type")
        if field == "velocity":
            if not _is_member(mode, {"FIXED_VALUE", "ZERO_GRADIENT"}):
                raise NativeBoundaryError(f"{name}: velocity mode is not supported")
            velocity = info.get("velocity_value")
            if not isinstance(velocity, (tuple, list)) or len(velocity) != 3:
                raise NativeBoundaryError(f"{name}: velocity requires three components")
            values = [_finite(v, f"{name}.velocity") for v in velocity]
            native_fields[field] = {"type": mode, "value": values, "gradient": 0.0}
        elif field in ("pressure", "temperature"):
            if not _is_member(mode, {"FIXED_VALUE", "ZERO_GRADIENT", "FIXED_GRADIENT"}):
                raise NativeBoundaryError(f"{name}: {field} mode unsupported")
            if mode == "FIXED_VALUE" and "value" not in info:
                raise NativeBoundaryError(f"{name}: {field} value is required")
            if mode == "FIXED_GRADIENT" and "gradient" not in info:
                raise NativeBoundaryError(f"{name}: {field} gradient is required")
            value = _finite(info.get("value", 0), f"{name}.{field}.value")
            gradient = _finite(info.get("gradient", 0), f"{name}.{field}.gradient")
            if field == "temperature" and mode == "FIXED_VALUE" and value <= 0:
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
            elif _is_member(mode, {"FIXED_VALUE", "ZERO_GRADIENT"}):
                if mode == "FIXED_VALUE" and value <= 0:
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
    if not isinstance(existing, dict) or not isinstance(
        existing.get("boundary_conditions"), list
    ):
        raise NativeBoundaryError("native CaseSetup boundary_conditions missing")
    if not isinstance(editor_boundaries, Mapping):
        raise NativeBoundaryError("editor boundaries must be a mapping")
    original = existing["boundary_conditions"]
    if not original or any(not isinstance(entry, dict) for entry in original):
        raise NativeBoundaryError("native CaseSetup boundary_conditions malformed")
    names = [entry.get("patch_name") for entry in original]
    if any(not _valid_patch_name(name) for name in names) or len(names) != len(
        set(names)
    ):
        raise NativeBoundaryError("invalid or duplicated native patch names")
    if set(editor_boundaries) != set(names):
        raise NativeBoundaryError(
            "editor and native mesh patches differ; all native patches must be configured"
        )
    result = dict(existing)
    result["boundary_conditions"] = [
        translate_patch(name, editor_boundaries[name], entry)
        for name, entry in zip(names, original)
    ]
    return result


def write_native_boundary_case(
    source: str | Path, destination: str | Path, editor_boundaries: Mapping[str, object]
) -> Path:
    """Create a separate, solver-readable HDF5 artifact; leave source untouched.

    This writes the native C++ root attribute, not /case/config. A caller must
    clearly label the result an exported *solver case*, not an editor save.
    """
    if any(
        not isinstance(path, (str, os.PathLike))
        or not isinstance(os.fspath(path), str)
        or not os.fspath(path)
        for path in (source, destination)
    ):
        raise NativeBoundaryError("source and destination must be non-empty paths")
    source, destination = Path(source).resolve(), Path(destination).absolute()
    if not source.is_file() or source == destination or destination.is_symlink():
        raise NativeBoundaryError(
            "source must exist and output must be a different, non-symlink path"
        )
    if not destination.name.endswith(".cfdx.h5"):
        raise NativeBoundaryError("native solver case output must end in .cfdx.h5")
    if destination.exists():
        raise NativeBoundaryError(
            "destination exists; refuse to overwrite another case"
        )
    with h5py.File(source, "r") as h5:
        raw = h5.attrs.get("case_setup_json")
        if not isinstance(raw, (str, bytes)):
            raise NativeBoundaryError(
                "source has no native C++ case_setup_json; cannot synthesize physics"
            )
        if isinstance(raw, bytes):
            try:
                raw = raw.decode("utf-8")
            except UnicodeDecodeError as exc:
                raise NativeBoundaryError(
                    "native C++ case_setup_json is not valid UTF-8"
                ) from exc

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

        try:
            original = json.loads(
                raw, object_pairs_hook=_strict_object, parse_constant=_reject_constant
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
        destination.parent.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise NativeBoundaryError(
            "native solver case destination directory is not usable"
        ) from exc
    handle, temp = tempfile.mkstemp(
        prefix=".cfdx-native-bcs-", suffix=".cfdx.h5", dir=destination.parent
    )
    os.close(handle)
    try:
        shutil.copyfile(source, temp)  # stream copy, not load whole mesh into RAM
        with h5py.File(temp, "r+") as h5:
            h5.attrs["case_setup_json"] = data
            h5.attrs["workbench_native_boundary_bridge_version"] = "1"
        os.replace(temp, destination)
    finally:
        if os.path.exists(temp):
            os.unlink(temp)
    return destination
