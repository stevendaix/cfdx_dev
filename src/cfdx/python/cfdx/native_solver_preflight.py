"""Strict GUI/CLI hand-off to the C++ incompressible production solver.

The GUI HDF5 /case/config document and the native root case_setup_json
attribute are distinct schemas. They are intentionally *not* conflated.
A future translator must synchronise them before editable dual-schema cases
can be executed via the native solver.
"""

from __future__ import annotations

import json
import os
import unicodedata
from pathlib import Path

import h5py

_NATIVE_EXECUTABLES = {
    "cfdx_production_solver",
    "cfdx_production_solver.exe",
}

# The native CLI parses the iteration count as a C++ int.
_MAX_ITERATIONS = 2_147_483_647
_MAX_PATCH_NAME_CHARS = 256
_MAX_BOUNDARIES = 4096
_MAX_PATH_CHARS = 4096
_MAX_JSON_CHARS = 16 * 1024 * 1024
_UNCLEAN_CATEGORIES = {"Cc", "Cf", "Cs", "Zl", "Zp"}


def _is_argv_text(text: object) -> bool:
    """Exact clean bounded text usable as one argv token."""
    if type(text) is not str or not text or len(text) > _MAX_PATH_CHARS:
        return False
    return not any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in text)


def _resolve_path_text(value: object) -> str | None:
    """Resolve a path exactly once to exact text, or return None.

    Calling os.fspath repeatedly would let a flip-flopping PathLike
    validate one executable/case and hand another to the solver argv,
    and a hostile str subclass must never run its own methods here.
    """
    if type(value) is str:
        return value
    if isinstance(value, os.PathLike):
        try:
            resolved = os.fspath(value)
        except Exception:  # noqa: BLE001 - hostile __fspath__
            return None
        if type(resolved) is str:
            return resolved
    return None


def is_native_production_solver(executable: str | os.PathLike[str] | None) -> bool:
    text = _resolve_path_text(executable)
    if not _is_argv_text(text):
        return False
    # A trailing separator names a directory, not the solver binary.
    if text.endswith(("/", "\\")):
        return False
    return Path(text).name.lower() in _NATIVE_EXECUTABLES


def _strict_json(raw: object, message: str) -> object:
    """Decode a stored JSON document, rejecting ambiguous encodings.

    Duplicate keys must not let a later value silently override an earlier
    one (an empty boundary list followed by a full one, or GUI boundaries
    followed by an empty list), and the non-JSON constants NaN/Infinity
    are not accepted.
    """
    if type(raw) is bytes:
        if len(raw) > _MAX_JSON_CHARS:
            raise ValueError(message)
        try:
            raw = raw.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise ValueError(message) from exc
    if type(raw) is not str or len(raw) > _MAX_JSON_CHARS:
        raise ValueError(message)

    def no_duplicates(pairs: list[tuple[str, object]]) -> dict[str, object]:
        result: dict[str, object] = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(message)
            result[key] = value
        return result

    def no_constant(name: str) -> object:
        raise ValueError(message)

    try:
        return json.loads(
            raw, object_pairs_hook=no_duplicates, parse_constant=no_constant
        )
    except (TypeError, ValueError, RecursionError) as exc:
        raise ValueError(message) from exc


def check_native_production_case(case_path: Path) -> None:
    """Fail before run when boundary settings cannot reach native runtime.

    An editable GUI document and a native case may coexist, but without a
    translation/synchronisation contract we cannot prove the GUI values are
    the values consumed by the C++ solver. Reject that ambiguous state.
    """
    if not isinstance(case_path, (str, os.PathLike)) or isinstance(case_path, bytes):
        raise TypeError("le chemin du cas natif doit etre un chemin")
    text = _resolve_path_text(case_path)
    if not _is_argv_text(text):
        raise ValueError("le chemin du cas natif doit etre un chemin valide")
    path = Path(text)
    if not path.name.lower().endswith(".cfdx.h5"):
        raise ValueError("le solveur natif exige un cas .cfdx.h5")
    try:
        with h5py.File(path, "r") as h5:
            raw = h5.attrs.get("case_setup_json")
            if raw is None:
                raise ValueError(
                    "case_setup_json absent : la sauvegarde GUI /case/config "
                    "ne renseigne pas les conditions limites du solveur natif. "
                    "Exporter un cas de production au schema natif avant Run."
                )
            setup = _strict_json(raw, "case_setup_json du solveur natif est invalide")
            if not isinstance(setup, dict) or not isinstance(
                setup.get("boundary_conditions"), list
            ):
                raise ValueError("case_setup_json doit declarer boundary_conditions")  # noqa: TRY004
            boundaries = setup["boundary_conditions"]
            if not boundaries:
                raise ValueError("case_setup_json ne contient aucune condition limite")
            if len(boundaries) > _MAX_BOUNDARIES:
                raise ValueError("case_setup_json contient trop de conditions limites")
            # The native reader silently skips non-object entries and looks
            # boundaries up by patch name, so anything else would not reach
            # the runtime as declared.
            seen_patches: set[str] = set()
            for boundary in boundaries:
                patch = (
                    boundary.get("patch_name") if isinstance(boundary, dict) else None
                )
                if (
                    not isinstance(patch, str)
                    or not patch.strip()
                    or patch != patch.strip()
                    or len(patch) > _MAX_PATCH_NAME_CHARS
                    or any(
                        unicodedata.category(char) in _UNCLEAN_CATEGORIES
                        for char in patch
                    )
                ):
                    raise ValueError(
                        "case_setup_json contient une condition limite sans "
                        "patch_name valide"
                    )
                if patch in seen_patches:
                    raise ValueError(
                        "case_setup_json declare plusieurs conditions limites "
                        "pour le meme patch"
                    )
                seen_patches.add(patch)
            if "case/config" in h5:
                try:
                    node = h5["case/config"]
                except KeyError as exc:
                    raise ValueError(
                        "configuration GUI /case/config non reconnue"
                    ) from exc
                if (
                    not isinstance(node, h5py.Dataset)
                    or node.shape != ()
                    or node.dtype.kind not in "OSU"
                    or node.nbytes > _MAX_JSON_CHARS
                ):
                    raise ValueError("configuration GUI /case/config non reconnue")
                gui_config = _strict_json(
                    node[()], "configuration GUI /case/config invalide"
                )
                if not isinstance(gui_config, dict):
                    raise ValueError("configuration GUI /case/config non reconnue")
                # The GUI stores boundaries as a name -> spec mapping; a list
                # form is also recognised so it cannot slip past the check.
                gui_boundaries = gui_config.get("boundaries")
                if gui_boundaries is not None and not isinstance(
                    gui_boundaries, (dict, list)
                ):
                    raise ValueError("configuration GUI /case/config non reconnue")
                if gui_boundaries:
                    raise ValueError(
                        "conditions limites GUI et natives coexistent sans "
                        "synchronisation prouvee : une modification dans le GUI "
                        "pourrait ne pas atteindre le solveur. Export natif requis."
                    )
    except OSError as exc:
        raise ValueError("cas natif illisible ou absent") from exc


def native_production_command(
    executable: str,
    case_path: Path,
    *,
    output_dir: str | Path,
    max_iterations: int,
) -> list[str]:
    """Use the actual native C++ CLI, never a positional GUI case argument."""
    executable_text = _resolve_path_text(executable)
    if not is_native_production_solver(executable_text):
        raise ValueError("executable different de cfdx_production_solver")
    case_text = _resolve_path_text(case_path)
    if not _is_argv_text(case_text):
        raise ValueError("le chemin du cas natif doit etre un chemin valide")
    if isinstance(max_iterations, bool):
        raise ValueError(  # noqa: TRY004
            "max_iterations doit etre un entier strictement positif"
        )
    try:
        iterations = max_iterations.__index__()
    except Exception as exc:
        raise ValueError(
            "max_iterations doit etre un entier strictement positif"
        ) from exc
    # A hostile __index__ must not smuggle True/3.5/"3" into the CLI argv.
    if type(iterations) is not int or not 0 < iterations <= _MAX_ITERATIONS:
        raise ValueError("max_iterations doit etre un entier strictement positif")
    output = _resolve_path_text(output_dir)
    if not _is_argv_text(output) or not output.strip():
        raise ValueError("output_dir du solveur natif est vide")
    check_native_production_case(case_text)
    return [
        executable_text,
        "--mesh",
        case_text,
        "--output-dir",
        output,
        "--iterations",
        str(iterations),
    ]
