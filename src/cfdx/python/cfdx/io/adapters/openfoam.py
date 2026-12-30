"""OpenFOAM case directory adapter for CFDX I/O.

Parses OpenFOAM case directory structure:
  - constant/polyMesh/points, faces, owner, neighbour, boundary
  - 0/ field files (U, p, T, etc.)

Corresponds to the C++ header:
  src/cfdx/io/openfoam/openfoam_importer.h
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np

from cfdx.io.interfaces import ConversionResult, SolverAdapter
from cfdx.io.mapping_rules import MappingRules
from cfdx.io.schema import BCType, BCValueType, BoundarySpec, CaseSetup, SourceInfo

_FIELD_DIMS = {"scalar": 1, "vector": 3, "symmTensor": 6, "tensor": 9}


def _extract_foam_block(content: str):
    """Extract the first parenthesised list block from a FoamFile ascii file.

    Returns ``(block, count)`` where ``block`` is the comment-stripped text
    inside the block and ``count`` is the integer written just before the
    opening parenthesis (``None`` when absent).  Returns ``(None, None)``
    when no complete list block is present.
    """
    content = re.sub(r"/\*.*?\*/", " ", content, flags=re.DOTALL)
    content = re.sub(r"//[^\n]*", " ", content)
    start = content.find("(")
    if start < 0:
        return None, None

    depth = 0
    end = -1
    for i in range(start, len(content)):
        ch = content[i]
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
            if depth == 0:
                end = i
                break
    if end < 0:
        return None, None

    count = None
    prefix_match = re.search(r"(?<![\w.])(-?\d+)\s*$", content[:start])
    if prefix_match:
        count = int(prefix_match.group(1))

    return content[start + 1 : end], count


def _extract_foam_list(content: str):
    """Extract the first parenthesised list block from a FoamFile ascii file.

    Returns ``(lines, count)`` where ``lines`` are the comment-stripped,
    non-empty lines inside the block and ``count`` is the integer written just
    before the opening parenthesis (``None`` when absent).  Returns
    ``(None, None)`` when no list block is present.
    """
    block, count = _extract_foam_block(content)
    if block is None:
        return None, None
    lines = [line.strip() for line in block.splitlines() if line.strip()]
    return lines, count


def _check_declared_count(kind: str, count: int | None, parsed: int) -> None:
    if count is not None and count != parsed:
        raise ValueError(
            f"OpenFOAM {kind} declares {count} entries but {parsed} were parsed"
        )


class OpenFOAMAdapter(SolverAdapter):
    solver_name = "OpenFOAM"
    format_name = "openfoam"

    def __init__(self, rules: MappingRules | None = None) -> None:
        self.rules = rules or MappingRules.load_default()
        self.setup = CaseSetup(source=SourceInfo(solver="OpenFOAM", format="openfoam"))
        self._boundary_patches: list = []

    def detect_source(self, case_path: str, info: SourceInfo) -> bool:
        """An OpenFOAM case is a directory holding constant/polyMesh/."""
        path = Path(str(case_path)).expanduser()
        if path.is_dir() and (path / "constant" / "polyMesh").is_dir():
            info.solver = "OpenFOAM"
            info.format = "openfoam"
            info.case_path = str(path)
            info.case_name = path.name
            info.version = "unknown"
            return True
        return False

    def convert(self, case_path: str | Path, result: ConversionResult) -> bool:
        # A conversion never inherits BCs/setup from a previous conversion
        # on the same adapter instance (boundary conditions used to be
        # appended again on every convert()).
        self.setup = CaseSetup(source=SourceInfo(solver="OpenFOAM", format="openfoam"))
        self._boundary_patches = []
        path = Path(str(case_path)).expanduser()

        if not path.is_dir():
            result.gap_report.unsupported_blocking(
                "case_path",
                "openfoam_case_directory",
                f"OpenFOAM case must be a directory: {path}",
            )
            return False

        poly_mesh = path / "constant" / "polyMesh"
        if not poly_mesh.is_dir():
            result.gap_report.unsupported_blocking(
                "case_path",
                "openfoam_polymesh",
                f"Missing constant/polyMesh directory: {poly_mesh}",
            )
            return False

        # Parse mesh
        self._mesh_parse_error = "unknown parser error"
        points, cells = self._parse_mesh(poly_mesh)
        if points is None or cells is None:
            result.gap_report.unsupported_blocking(
                "mesh",
                "openfoam_polymesh_parse",
                "Failed to parse OpenFOAM mesh: "
                f"{getattr(self, '_mesh_parse_error', 'unknown parser error')}",
            )
            return False

        result.mesh = {"points": points, **cells}
        cfdx_csr = cells.get("cfdx_csr", {})
        if cfdx_csr:
            self.setup.mesh_info.n_vertices = int(cfdx_csr["n_points"])
            self.setup.mesh_info.n_faces = int(cfdx_csr["n_faces"])
            self.setup.mesh_info.n_cells = int(cfdx_csr["n_cells"])
            self.setup.mesh_info.n_boundary_faces = int(
                np.count_nonzero(np.asarray(cfdx_csr["neighbour"]) < 0)
            )
            self.setup.mesh_info.n_internal_faces = (
                self.setup.mesh_info.n_faces - self.setup.mesh_info.n_boundary_faces
            )
            self.setup.mesh_info.n_patches = len(
                cfdx_csr.get("boundary_patch_assignment", [])
            )
            self.setup.mesh_info.has_polyhedral = True
            self.setup.mesh_info.cell_types = ["polyhedron"]
        result.gap_report.supported("mesh", "native OpenFOAM polyhedral CSR topology")

        # Parse boundary conditions
        self._parse_boundary(poly_mesh, result)
        result.gap_report.supported("boundary", "boundary patches")

        # Parse fields from 0/ directory
        zero_dir = path / "0"
        if zero_dir.is_dir():
            n_parsed = self._parse_fields(zero_dir, result)
            if n_parsed:
                result.gap_report.supported(
                    "fields", "0/ directory fields", f"{n_parsed} field(s) parsed"
                )
            else:
                result.gap_report.unavailable(
                    "fields",
                    "zero_directory",
                    f"No readable fields in {zero_dir}",
                )
        else:
            result.gap_report.unavailable(
                "fields", "zero_directory", "0/ directory not found"
            )

        self._translate_setup_dictionaries(path, result)
        if any(name == "T" for name, _ in result.scalar_fields):
            self.setup.energy_model = "energy"

        # Deep copy, as in the other adapters: result.setup must not alias
        # the adapter state a later convert() would mutate.
        self.setup.source.case_path = str(path)
        self.setup.source.case_name = path.name
        result.setup = self.setup.model_copy(deep=True)
        result.source.case_path = str(path)
        result.source.solver = "OpenFOAM"
        result.source.format = "openfoam"

        return result.success

    def _translate_setup_dictionaries(
        self, case_path: Path, result: ConversionResult
    ) -> None:
        """Preserve setup dictionaries and map only explicitly supported controls."""
        from cfdx.io.openfoam_case_reader import read_openfoam_dictionaries

        try:
            dictionaries = read_openfoam_dictionaries(case_path)
        except (OSError, ValueError) as exc:
            # Keep source configuration recoverable when a dictionary uses
            # syntax outside the native parser's supported ASCII subset.
            raw_dictionaries = {}
            for relative in (
                "system/controlDict",
                "system/fvSchemes",
                "system/fvSolution",
                "system/fvOptions",
                "constant/transportProperties",
                "constant/physicalProperties",
                "constant/thermophysicalProperties",
                "constant/turbulenceProperties",
                "constant/radiationProperties",
                "constant/g",
            ):
                source_file = case_path / relative
                if source_file.is_file():
                    try:
                        raw_dictionaries[relative] = source_file.read_text()
                    except (OSError, UnicodeError):
                        continue
            self.setup.source_metadata["openfoam_raw_dictionaries_json"] = json.dumps(
                raw_dictionaries, sort_keys=True
            )
            result.gap_report.unsupported_nonblocking(
                "configuration",
                "openfoam_dictionary_parser",
                f"Setup dictionaries were preserved as raw text but not parsed: {exc}",
                "The native parser supports common ASCII dictionaries; inspect preserved raw text for unsupported syntax.",
            )
            return

        self.setup.source_metadata["openfoam_dictionaries_json"] = json.dumps(
            dictionaries, sort_keys=True, default=str
        )

        def as_dict(value: object) -> dict:
            return value if isinstance(value, dict) else {}

        control = as_dict(dictionaries.get("system/controlDict", {}))
        application = str(control.get("application", "")).strip()
        if application:
            self.setup.source_metadata["openfoam_application"] = application

        def numeric_setting(mapping: dict, key: str) -> float | None:
            value = mapping.get(key)
            # bool is an int subclass: deltaT=true is not a time step.
            if isinstance(value, bool):
                return None
            if isinstance(value, (int, float)):
                number = float(value)
            else:
                try:
                    number = float(str(value))
                except (TypeError, ValueError):
                    return None
            # nan/inf used to land in the setup (endTime=nan) or crash the
            # max_time_steps conversion below (endTime=inf).
            return number if math.isfinite(number) else None

        delta_t = numeric_setting(control, "deltaT")
        end_time = numeric_setting(control, "endTime")
        if delta_t is not None and delta_t > 0:
            self.setup.time_step = delta_t
        if end_time is not None and end_time >= 0:
            self.setup.end_time = end_time

        fv_schemes = as_dict(dictionaries.get("system/fvSchemes", {}))
        ddt_schemes = as_dict(fv_schemes.get("ddtSchemes", {}))
        ddt_default = str(ddt_schemes.get("default", "")).strip().lower()
        if ddt_default:
            self.setup.transient = ddt_default != "steadystate"
            self.setup.solver_mode = "transient" if self.setup.transient else "steady"
        elif application.lower() in {
            "pimplefoam",
            "icofoam",
            "interfoam",
            "rhopimplefoam",
            "rhointerfoam",
            "reactingfoam",
            "buoyantpimplefoam",
        }:
            self.setup.transient = True
            self.setup.solver_mode = "transient"

        if (
            self.setup.transient
            and self.setup.time_step > 0
            and self.setup.end_time > 0
        ):
            ratio = self.setup.end_time / self.setup.time_step
            if math.isfinite(ratio) and ratio <= 2**63 - 1:
                self.setup.max_time_steps = int(ratio)

        turbulence = as_dict(dictionaries.get("constant/turbulenceProperties", {}))
        simulation_type = str(turbulence.get("simulationType", "")).strip()
        if simulation_type.lower() == "laminar":
            self.setup.turbulence_model = "laminar"
        elif simulation_type.upper() in {"RAS", "LES"}:
            # Case-insensitive key lookup, and a non-dict model entry is
            # ignored instead of crashing convert() with AttributeError.
            wanted = simulation_type.upper()
            model_dict = {}
            for key, value in turbulence.items():
                if str(key).upper() == wanted:
                    model_dict = as_dict(value)
                    break
            model_name = model_dict.get(
                "model", model_dict.get("RASModel", model_dict.get("LESModel", ""))
            )
            if model_name:
                self.setup.turbulence_model = str(model_name)

        radiation = as_dict(dictionaries.get("constant/radiationProperties", {}))
        radiation_model = radiation.get("radiationModel")
        if radiation_model is not None:
            self.setup.radiation_model = str(radiation_model)

        for key in ("system/fvSchemes", "system/fvSolution"):
            if key in dictionaries:
                self.setup.numerics.raw_settings[f"openfoam.{key}"] = json.dumps(
                    dictionaries[key], sort_keys=True, default=str
                )

        if any(
            key in dictionaries for key in ("system/fvSchemes", "system/fvSolution")
        ):
            result.gap_report.unsupported_nonblocking(
                "numerics",
                "openfoam_numerics_not_fully_mapped",
                "fvSchemes and fvSolution were preserved, but are not yet translated "
                "to equivalent CFDX numerical registry selections.",
            )
        result.gap_report.supported(
            "configuration",
            "openfoam_dictionary_snapshot",
            f"Preserved {len(dictionaries)} parsed OpenFOAM setup dictionaries.",
        )

    def import_results(self, results_path: str, result: ConversionResult) -> bool:
        """Import cell-centred scalar/vector fields from an OpenFOAM time.

        The latest numeric time directory is selected. The native parser supports
        ASCII OpenFOAM fields and reports binary or unsupported syntax explicitly.
        """
        path = Path(results_path).expanduser()
        if not path.is_dir():
            result.gap_report.unsupported_blocking(
                "results",
                "openfoam_results_path",
                f"OpenFOAM results path must be a case directory: {path}",
            )
            return False

        try:
            from cfdx.io.openfoam_case_reader import (
                read_openfoam_time_fields,
            )

            owner_file = path / "constant" / "polyMesh" / "owner"
            owner = self._parse_label_list(owner_file) if owner_file.is_file() else None
            if owner and min(owner) < 0:
                raise ValueError("OpenFOAM owner list contains a negative cell")
            cell_count = max(owner) + 1 if owner else None
            fields = read_openfoam_time_fields(path, "latest", cell_count=cell_count)
        except (
            FileNotFoundError,
            NotADirectoryError,
            ValueError,
        ) as exc:
            result.gap_report.unsupported_blocking(
                "results",
                "openfoam_results_read",
                str(exc),
            )
            return False

        if not fields:
            result.gap_report.unavailable(
                "results",
                "openfoam_empty_time",
                f"No readable fields found in the latest time directory of {path}",
            )
            return False

        # Validate every field before touching the result: clearing the
        # previous fields first destroyed them when nothing importable
        # followed, and string/NaN values crashed or imported verbatim.
        latest_time = next(iter(fields.values()))["time"]
        if not isinstance(latest_time, (int, float)) or not math.isfinite(
            float(latest_time)
        ):
            result.gap_report.unsupported_blocking(
                "results",
                "openfoam_results_read",
                f"Latest OpenFOAM time is not finite: {latest_time!r}",
            )
            return False
        time_key = f"{float(latest_time):g}"

        new_scalars: list[tuple[str, np.ndarray]] = []
        new_vecs: list[tuple[str, np.ndarray]] = []
        for name, field_data in fields.items():
            source_class = field_data["class"]
            # Surface fields and point fields have different locations and
            # cannot be placed in CFDX's cell-centred field arrays.
            if not source_class.startswith("vol"):
                result.gap_report.unsupported_nonblocking(
                    "results",
                    name,
                    f"Field class {source_class} is not a volume field; values were not imported.",
                )
                continue
            try:
                values = np.asarray(field_data["internal"], dtype=np.float64)
            except (TypeError, ValueError):
                result.gap_report.unsupported_nonblocking(
                    "results",
                    name,
                    "Field values are not numeric; values were not imported.",
                )
                continue
            if not np.all(np.isfinite(values)):
                result.gap_report.unsupported_nonblocking(
                    "results",
                    name,
                    "Field contains non-finite values; values were not imported.",
                )
                continue

            if source_class.endswith("ScalarField"):
                if values.ndim != 1:
                    result.gap_report.unsupported_nonblocking(
                        "results",
                        name,
                        f"Expected a cell-centred scalar array; got shape {values.shape}.",
                    )
                    continue
                if cell_count is not None and values.size != cell_count:
                    result.gap_report.unsupported_nonblocking(
                        "results",
                        name,
                        f"Field has {values.size} values but mesh has {cell_count} cells.",
                    )
                    continue
                new_scalars.append((name, values))
            elif source_class.endswith("VectorField"):
                if values.ndim == 1 and values.size == 3:
                    values = values.reshape(1, 3)
                if values.ndim != 2 or values.shape[1] != 3:
                    result.gap_report.unsupported_nonblocking(
                        "results",
                        name,
                        f"Expected a cell-centred 3-component vector array; got shape {values.shape}.",
                    )
                    continue
                if cell_count is not None and values.shape[0] != cell_count:
                    result.gap_report.unsupported_nonblocking(
                        "results",
                        name,
                        f"Field has {values.shape[0]} vectors but mesh has {cell_count} cells.",
                    )
                    continue
                new_vecs.append((name, values))
            else:
                result.gap_report.unsupported_nonblocking(
                    "results",
                    name,
                    f"Field class {source_class} is not yet representable in ConversionResult.",
                    "Tensor and other field types remain available in the source OpenFOAM case.",
                )

        imported = len(new_scalars) + len(new_vecs)
        if imported:
            # Latest-time data supersedes any initial values parsed from 0/.
            result.scalar_fields = new_scalars
            result.vec_fields = new_vecs
            result.available_fields[time_key] = sorted(fields)
            result.field_data_source = f"OpenFOAM time {time_key}"
            result.gap_report.supported(
                "results",
                "openfoam_time_fields",
                f"Imported {imported} scalar/vector volume field(s) from time {time_key}.",
            )
        else:
            result.gap_report.unavailable(
                "results",
                "openfoam_no_supported_fields",
                f"No scalar/vector volume fields could be imported from time {time_key}.",
            )
        return imported > 0

    def _parse_mesh(self, poly_mesh: Path) -> tuple[np.ndarray | None, dict | None]:
        """Parse OpenFOAM polyMesh files."""
        try:
            for list_name in ("points", "faces", "owner", "neighbour"):
                list_path = poly_mesh / list_name
                if list_path.is_file():
                    with list_path.open("rb") as stream:
                        header = stream.read(4096).decode("ascii", errors="ignore")
                    if re.search(r"\bformat\s+binary\s*;", header):
                        raise ValueError(
                            f"Binary OpenFOAM polyMesh file is not supported: {list_path}"
                        )
            # Parse points
            points = self._parse_points(poly_mesh / "points")
            if points is None:
                return None, None
            self._mesh_points = points

            # Parse faces
            faces = self._parse_faces(poly_mesh / "faces")
            if faces is None:
                return None, None

            # Parse owner/neighbour/boundary. A missing file is an
            # explicit error naming the file, not "unknown parser error".
            owner = self._parse_label_list(poly_mesh / "owner")
            neighbour = self._parse_label_list(poly_mesh / "neighbour")
            patches = self._parse_boundary_file(poly_mesh / "boundary")
            self._boundary_patches = patches

            # Build cell connectivity from owner/neighbour
            cells = self._build_cells_from_faces(faces, owner, neighbour, patches)

            return points, cells

        except (
            OSError,
            ValueError,
            TypeError,
            IndexError,
            KeyError,
            UnicodeError,
        ) as e:
            self._mesh_parse_error = str(e)
            return None, None

    def _parse_points(self, points_file: Path) -> np.ndarray | None:
        """Parse an ASCII OpenFOAM points list.

        Every entry must be a parenthesised triple of finite coordinates and
        the parsed count must match the declared list size: silently dropping
        a malformed point would shift every subsequent vertex index.
        """
        content = points_file.read_text(encoding="utf-8")
        if re.search(r"\bformat\s+binary\s*;", content):
            raise ValueError(
                "Binary OpenFOAM polyMesh is not supported by the native Python reader"
            )

        block, count = _extract_foam_block(content)
        if block is None:
            raise ValueError(f"No points list found in {points_file}")

        entry_pattern = re.compile(r"(?:vector\s*)?\(([^()]*)\)")
        if entry_pattern.sub(" ", block).strip(" \t\r\n;"):
            raise ValueError(f"Malformed entry in OpenFOAM points list {points_file}")

        points = []
        for match in entry_pattern.finditer(block):
            coords = match.group(1).replace(",", " ").split()
            if len(coords) != 3:
                raise ValueError(
                    f"OpenFOAM point {len(points)} has {len(coords)} coordinates, "
                    "expected 3"
                )
            try:
                point = [float(c) for c in coords]
            except ValueError:
                raise ValueError(
                    f"OpenFOAM point {len(points)} has a non-numeric coordinate: "
                    f"{match.group(1).strip()!r}"
                ) from None
            if not all(math.isfinite(c) for c in point):
                raise ValueError(
                    f"OpenFOAM point {len(points)} has a non-finite coordinate: "
                    f"{match.group(1).strip()!r}"
                )
            points.append(point)

        _check_declared_count("points list", count, len(points))
        if not points:
            raise ValueError(f"OpenFOAM points list in {points_file} is empty")
        return np.array(points, dtype=np.float64)

    def _parse_faces(self, faces_file: Path) -> list | None:
        """Parse OpenFOAM faces file.

        Handles both the compact ``4(0 1 2 3)`` form written by OpenFOAM and
        the parenthesised ``(0 1 2 3)`` form.
        """
        content = faces_file.read_text(encoding="utf-8")
        if re.search(r"\bformat\s+binary\s*;", content):
            raise ValueError(
                "Binary OpenFOAM polyMesh is not supported by the native Python reader"
            )

        block, count = _extract_foam_block(content)
        if block is None:
            raise ValueError(f"No faces list found in {faces_file}")

        entry_pattern = re.compile(r"(\d*)\s*\(([^()]*)\)")
        if entry_pattern.sub(" ", block).strip(" \t\r\n;"):
            raise ValueError(f"Malformed entry in OpenFOAM faces list {faces_file}")

        faces = []
        for match in entry_pattern.finditer(block):
            tokens = match.group(2).replace(",", " ").split()
            if not all(re.fullmatch(r"-?\d+", tok) for tok in tokens):
                raise ValueError(
                    f"OpenFOAM face {len(faces)} has a non-integer vertex index: "
                    f"{match.group(2).strip()!r}"
                )
            indices = [int(tok) for tok in tokens]
            if match.group(1) and int(match.group(1)) != len(indices):
                raise ValueError(
                    f"OpenFOAM face {len(faces)} declares {match.group(1)} "
                    f"vertices but lists {len(indices)}"
                )
            if len(indices) < 3:
                raise ValueError(
                    f"OpenFOAM face {len(faces)} has fewer than three vertices"
                )
            if any(vertex < 0 for vertex in indices):
                raise ValueError(
                    f"OpenFOAM face {len(faces)} has a negative vertex index"
                )
            if len(set(indices)) != len(indices):
                raise ValueError(f"OpenFOAM face {len(faces)} repeats a vertex index")
            faces.append(indices)

        _check_declared_count("faces list", count, len(faces))
        if not faces:
            raise ValueError(f"OpenFOAM faces list in {faces_file} is empty")
        return faces

    def _parse_label_list(self, label_file: Path) -> list | None:
        """Parse OpenFOAM label list (owner, neighbour).

        A missing/unreadable file and malformed content both raise
        ``ValueError`` naming the file, so the caller can report the
        actual problem instead of a generic parser error.
        """
        try:
            content = label_file.read_text(encoding="utf-8")
        except OSError as exc:
            raise ValueError(
                f"Cannot read OpenFOAM label list {label_file}: {exc}"
            ) from None
        if re.search(r"\bformat\s+binary\s*;", content):
            raise ValueError(
                "Binary OpenFOAM polyMesh is not supported by the native Python reader"
            )

        block, count = _extract_foam_block(content)
        if block is None:
            raise ValueError(f"No label list found in {label_file}")

        labels = []
        for token in block.replace(";", " ").split():
            if not re.fullmatch(r"-?\d+", token):
                raise ValueError(
                    f"OpenFOAM label list {label_file} has a non-integer "
                    f"entry: {token!r}"
                )
            labels.append(int(token))

        _check_declared_count(f"label list {label_file.name}", count, len(labels))
        return labels

    def _parse_boundary_file(self, boundary_file: Path) -> list:
        """Parse named OpenFOAM boundary patches and their face ranges."""
        try:
            content = boundary_file.read_text(encoding="utf-8")
        except OSError as exc:
            raise ValueError(
                f"Cannot read OpenFOAM boundary file {boundary_file}: {exc}"
            ) from None

        block, count = _extract_foam_block(content)
        if block is None:
            raise ValueError(f"No boundary patch list found in {boundary_file}")
        patch_pattern = re.compile(
            r"([A-Za-z_][A-Za-z0-9_.-]*)\s*\{([^}]*)\}", re.DOTALL
        )
        # Anything in the list that is not a patch entry is malformed,
        # not silently skipped.
        if patch_pattern.sub(" ", block).strip(" \t\r\n;"):
            raise ValueError(
                f"Malformed entry in OpenFOAM boundary patch list {boundary_file}"
            )
        patches = []
        for match in patch_pattern.finditer(block):
            name, body = match.groups()
            values: dict[str, str] = {}
            for key, pattern in (
                ("type", r"\btype\s+([^;]+);"),
                ("nFaces", r"\bnFaces\s+([^;]+);"),
                ("startFace", r"\bstartFace\s+([^;]+);"),
            ):
                found = re.findall(pattern, body)
                if len(found) > 1:
                    raise ValueError(
                        f"OpenFOAM boundary patch {name!r} declares {key} "
                        f"{len(found)} times"
                    )
                if found:
                    values[key] = found[0].strip()
            if set(values) != {"type", "nFaces", "startFace"}:
                raise ValueError(
                    f"OpenFOAM boundary patch {name!r} is missing type, "
                    "nFaces or startFace"
                )
            if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_.-]*", values["type"]):
                raise ValueError(
                    f"OpenFOAM boundary patch {name!r} has invalid type "
                    f"{values['type']!r}"
                )
            if not re.fullmatch(r"-?\d+", values["nFaces"]) or not re.fullmatch(
                r"-?\d+", values["startFace"]
            ):
                raise ValueError(
                    f"OpenFOAM boundary patch {name!r} has non-integer "
                    f"nFaces={values['nFaces']!r} or "
                    f"startFace={values['startFace']!r}"
                )
            n_faces = int(values["nFaces"])
            start_face = int(values["startFace"])
            if n_faces < 0 or start_face < 0:
                raise ValueError(
                    f"OpenFOAM boundary patch {name!r} has negative "
                    f"nFaces={n_faces} or startFace={start_face}"
                )
            if any(patch["name"] == name for patch in patches):
                raise ValueError(f"Duplicate OpenFOAM boundary patch {name!r}")
            patches.append(
                {
                    "name": name,
                    "type": values["type"],
                    "n_faces": n_faces,
                    "start_face": start_face,
                }
            )
        _check_declared_count("boundary patch list", count, len(patches))
        return patches

    def _build_cells_from_faces(self, faces, owner, neighbour, patches):
        """Build native CFDX face/cell CSR topology from OpenFOAM polyMesh.

        OpenFOAM already stores the exact polyhedral topology as faces, owner,
        neighbour, and boundary patch ranges. Preserve that topology directly;
        do not pretend boundary surface triangles are volume cells.
        """
        if len(owner) != len(faces):
            raise ValueError(
                f"owner has {len(owner)} entries but faces has {len(faces)}"
            )
        if neighbour is None:
            raise ValueError("Cannot parse OpenFOAM neighbour list")
        if len(neighbour) > len(faces):
            raise ValueError(
                f"neighbour has {len(neighbour)} entries but faces has {len(faces)}"
            )
        if any(cell < 0 for cell in owner):
            raise ValueError("OpenFOAM owner list contains a negative cell")
        if any(cell < 0 for cell in neighbour):
            raise ValueError("OpenFOAM neighbour list contains a negative cell")
        for face_id, neighbour_cell in enumerate(neighbour):
            if neighbour_cell == owner[face_id]:
                raise ValueError(
                    f"OpenFOAM face {face_id} has the same owner and neighbour "
                    f"cell {neighbour_cell}"
                )

        n_faces = len(faces)
        neighbour_full = np.full(n_faces, -1, dtype=np.int64)
        if neighbour:
            neighbour_full[: len(neighbour)] = np.asarray(neighbour, dtype=np.int64)

        max_cell = max(
            max(owner, default=-1),
            int(np.max(neighbour_full)) if np.any(neighbour_full >= 0) else -1,
        )
        n_cells = max_cell + 1
        if n_cells <= 0:
            raise ValueError("OpenFOAM mesh contains no cells")
        # Every cell owns at least one face incidence and there are at
        # most two incidences per face, so a larger cell count is
        # malformed. Checking before allocating cell_faces turns a
        # hostile owner id (e.g. 10**8) into an error, not a MemoryError.
        if n_cells > 2 * len(faces):
            raise ValueError(
                f"OpenFOAM mesh declares {n_cells} cells for "
                f"{len(faces)} faces, which is impossible"
            )

        cell_faces: list[list[int]] = [[] for _ in range(n_cells)]
        for face_id, owner_cell in enumerate(owner):
            if owner_cell < 0 or owner_cell >= n_cells:
                raise ValueError(f"Invalid owner cell {owner_cell} for face {face_id}")
            cell_faces[owner_cell].append(face_id)
            neighbour_cell = int(neighbour_full[face_id])
            if neighbour_cell >= 0:
                if neighbour_cell >= n_cells:
                    raise ValueError(
                        f"Invalid neighbour cell {neighbour_cell} for face {face_id}"
                    )
                cell_faces[neighbour_cell].append(face_id)

        face_offsets = np.zeros(n_faces + 1, dtype=np.uint64)
        face_vertex_ids: list[int] = []
        for face_id, face in enumerate(faces):
            if len(face) < 3:
                raise ValueError(
                    f"OpenFOAM face {face_id} has fewer than three vertices"
                )
            if any(vertex < 0 or vertex >= len(self._mesh_points) for vertex in face):
                raise ValueError(f"Invalid vertex index in OpenFOAM face {face_id}")
            face_vertex_ids.extend(int(vertex) for vertex in face)
            face_offsets[face_id + 1] = len(face_vertex_ids)

        cell_offsets = np.zeros(n_cells + 1, dtype=np.uint64)
        cell_face_ids: list[int] = []
        for cell_id, cell_face_list in enumerate(cell_faces):
            if not cell_face_list:
                raise ValueError(f"OpenFOAM cell {cell_id} has no faces")
            cell_face_ids.extend(cell_face_list)
            cell_offsets[cell_id + 1] = len(cell_face_ids)

        patch_assignment = []
        seen_patch_names = set()
        for patch in patches:
            if patch["name"] in seen_patch_names:
                raise ValueError(f"Duplicate OpenFOAM boundary patch {patch['name']!r}")
            seen_patch_names.add(patch["name"])
            first = int(patch["start_face"])
            count = int(patch["n_faces"])
            stop = first + count
            if first < len(neighbour) or first < 0 or count < 0 or stop > n_faces:
                raise ValueError(
                    f"Invalid boundary range for patch {patch['name']!r}: "
                    f"startFace={first}, nFaces={count}"
                )
            patch_assignment.append(
                {
                    "name": patch["name"],
                    "type": patch["type"],
                    "face_ids": list(range(first, stop)),
                }
            )

        boundary_face_ids = set(np.flatnonzero(neighbour_full < 0).tolist())
        assigned_face_ids = {
            face_id for patch in patch_assignment for face_id in patch["face_ids"]
        }
        if sum(len(patch["face_ids"]) for patch in patch_assignment) != len(
            assigned_face_ids
        ):
            raise ValueError("OpenFOAM boundary patch ranges overlap")
        if assigned_face_ids != boundary_face_ids:
            missing = sorted(boundary_face_ids - assigned_face_ids)
            extra = sorted(assigned_face_ids - boundary_face_ids)
            raise ValueError(
                "OpenFOAM boundary patch ranges do not cover exactly the boundary "
                f"faces (missing={missing[:8]}, extra={extra[:8]})"
            )

        cfdx_csr = {
            "points": np.asarray(self._mesh_points, dtype=np.float64),
            "face_vertices": np.asarray(face_vertex_ids, dtype=np.uint64),
            "face_offsets": face_offsets,
            "owner": np.asarray(owner, dtype=np.uint64),
            "neighbour": neighbour_full,
            "cell_faces": np.asarray(cell_face_ids, dtype=np.uint64),
            "cell_offsets": cell_offsets,
            "n_points": len(self._mesh_points),
            "n_faces": n_faces,
            "n_cells": n_cells,
            "boundary_patch_assignment": patch_assignment,
        }

        # Keep a surface-only representation for lightweight VTK export. The
        # HDF5 writer must use cfdx_csr above for actual solver topology.
        triangles = []
        for face in faces:
            for index in range(1, len(face) - 1):
                triangles.append([face[0], face[index], face[index + 1]])
        surface_cells = (
            {"triangle": np.asarray(triangles, dtype=np.int64)} if triangles else {}
        )

        return {"cells": surface_cells, "cfdx_csr": cfdx_csr}

    def _parse_boundary(self, poly_mesh: Path, result: ConversionResult):
        """Add the boundary patches parsed with the mesh to the setup."""
        patches = self._boundary_patches or self._parse_boundary_file(
            poly_mesh / "boundary"
        )
        for patch in patches:
            bc_type, bc_value = self._map_patch_bc(patch["type"])
            self.setup.boundary_conditions.append(
                BoundarySpec(
                    patch_name=patch["name"],
                    type=bc_type,
                    value_type=bc_value,
                    source_zone_name=patch["name"],
                    source_type_name=patch["type"],
                )
            )

    def _map_patch_type(self, of_type: str) -> BCType:
        """Map an OpenFOAM patch type to a BCType."""
        return self._map_patch_bc(of_type)[0]

    def _map_patch_bc(self, of_type: str) -> tuple[BCType, BCValueType]:
        """Map an OpenFOAM patch type to (BCType, BCValueType)."""
        mapping = {
            "patch": (BCType.UNKNOWN, BCValueType.UNKNOWN),
            "wall": (BCType.WALL, BCValueType.WALL_NO_SLIP),
            "inlet": (BCType.INLET, BCValueType.FIXED),
            "outlet": (BCType.OUTLET, BCValueType.ZERO_GRADIENT),
            "inletoutlet": (BCType.OUTLET, BCValueType.MIXED),
            "outletinlet": (BCType.INLET, BCValueType.MIXED),
            "pressureinletoutletvelocity": (
                BCType.PRESSURE_OUTLET,
                BCValueType.OUTLET_PRESSURE,
            ),
            "pressureoutlet": (BCType.PRESSURE_OUTLET, BCValueType.OUTLET_PRESSURE),
            "symmetry": (BCType.SYMMETRY, BCValueType.ZERO_GRADIENT),
            "symmetryplane": (BCType.SYMMETRY, BCValueType.ZERO_GRADIENT),
            "cyclic": (BCType.PERIODIC, BCValueType.ZERO_GRADIENT),
            "cyclicami": (BCType.PERIODIC, BCValueType.ZERO_GRADIENT),
            "wedge": (BCType.EMPTY, BCValueType.ZERO_GRADIENT),
            "processor": (BCType.INTERNAL, BCValueType.ZERO_GRADIENT),
            "empty": (BCType.EMPTY, BCValueType.ZERO_GRADIENT),
        }
        return mapping.get(of_type.lower(), (BCType.UNKNOWN, BCValueType.UNKNOWN))

    def _parse_fields(self, zero_dir: Path, result: ConversionResult) -> int:
        """Import supported scalar/vector volume fields from the initial time."""
        parsed = 0
        cell_count = self.setup.mesh_info.n_cells
        for field_file in sorted(zero_dir.iterdir()):
            if not field_file.is_file() or field_file.name.startswith("."):
                continue
            try:
                content = field_file.read_text(encoding="utf-8")
            except (OSError, UnicodeError) as exc:
                result.gap_report.unavailable(
                    "fields", field_file.name, f"Cannot read field file: {exc}"
                )
                continue

            # Comments must not supply the class or the internalField:
            # a commented-out "internalField uniform 999;" used to win
            # over the real entry.
            content = re.sub(r"/\*.*?\*/", " ", content, flags=re.DOTALL)
            content = re.sub(r"//[^\n]*", " ", content)
            class_matches = re.findall(r"\bclass\s+([A-Za-z0-9_]+)\s*;", content)
            if len(class_matches) > 1:
                result.gap_report.unsupported_nonblocking(
                    "fields",
                    field_file.name,
                    "Field file declares its class more than once.",
                )
                continue
            source_class = class_matches[0] if class_matches else ""
            if source_class not in {"volScalarField", "volVectorField"}:
                result.gap_report.unsupported_nonblocking(
                    "fields",
                    field_file.name,
                    f"Field class {source_class or 'unknown'} is not imported as a "
                    "cell-centred scalar/vector field.",
                    "Only volScalarField and volVectorField are currently supported.",
                )
                continue

            internal_matches = list(
                re.finditer(r"\binternalField\s+([^;]+);", content, re.DOTALL)
            )
            if len(internal_matches) > 1:
                result.gap_report.unsupported_nonblocking(
                    "fields",
                    field_file.name,
                    "Field file declares internalField more than once.",
                )
                continue
            match = internal_matches[0] if internal_matches else None
            if not match:
                result.gap_report.unavailable(
                    "fields",
                    field_file.name,
                    "No internalField entry found (boundary-only or unsupported syntax)",
                )
                continue

            name = field_file.name
            parsed_field = self._parse_field_value(match.group(1))
            if parsed_field is None:
                result.gap_report.unsupported_nonblocking(
                    "fields",
                    name,
                    f"Unsupported internalField syntax: {' '.join(match.group(1).split())[:80]}",
                    "Use a uniform or nonuniform List<scalar/vector> internalField.",
                )
                continue

            is_uniform = match.group(1).lstrip().startswith("uniform")
            if source_class == "volScalarField":
                if parsed_field.ndim != 1:
                    result.gap_report.unsupported_nonblocking(
                        "fields",
                        name,
                        f"Expected scalar values; got shape {parsed_field.shape}.",
                    )
                    continue
                if is_uniform and parsed_field.size == 1 and cell_count > 1:
                    parsed_field = np.full(
                        cell_count, parsed_field[0], dtype=np.float64
                    )
                elif cell_count and parsed_field.size != cell_count:
                    result.gap_report.unsupported_nonblocking(
                        "fields",
                        name,
                        f"Field has {parsed_field.size} values but mesh has {cell_count} cells.",
                    )
                    continue
                result.scalar_fields = [
                    (n, v) for n, v in result.scalar_fields if n != name
                ]
                result.scalar_fields.append((name, parsed_field))
            else:
                if is_uniform and parsed_field.shape == (3,) and cell_count > 0:
                    parsed_field = np.broadcast_to(parsed_field, (cell_count, 3)).copy()
                if (
                    parsed_field.ndim != 2
                    or parsed_field.shape[1] != 3
                    or (cell_count and parsed_field.shape[0] != cell_count)
                ):
                    result.gap_report.unsupported_nonblocking(
                        "fields",
                        name,
                        f"Expected {cell_count} three-component vectors; got shape "
                        f"{parsed_field.shape}.",
                    )
                    continue
                result.vec_fields = [(n, v) for n, v in result.vec_fields if n != name]
                result.vec_fields.append((name, parsed_field))
            parsed += 1

        return parsed

    def _parse_field_value(self, text: str) -> np.ndarray | None:
        """Parse an OpenFOAM internalField value into a numpy array."""
        text = re.sub(r"/\*.*?\*/", " ", text, flags=re.DOTALL)
        text = re.sub(r"//.*$", "", text, flags=re.MULTILINE).strip()
        if not text:
            return None

        uniform = re.match(r"^uniform\s+(.+?)\s*$", text, re.DOTALL)
        if uniform:
            tokens = uniform.group(1).replace("(", " ").replace(")", " ").split()
            try:
                values = [float(t) for t in tokens]
            except ValueError:
                return None
            # Only scalar/vector volume fields reach this parser.
            if len(values) not in (1, 3) or not all(math.isfinite(v) for v in values):
                return None
            arr = np.array(values, dtype=np.float64)
            return arr

        nonuniform = re.match(r"^nonuniform\s+(.*)$", text, re.DOTALL)
        body = nonuniform.group(1) if nonuniform else text

        block = re.match(
            r"^(?:List<(\w+)>|(\w+))\s*(\d+)?\s*\((.*)\)\s*$", body, re.DOTALL
        )
        if not block:
            return None
        kind = block.group(1) or block.group(2)
        dims = _FIELD_DIMS.get(kind)
        if dims is None:
            return None

        entries = [e for e in re.split(r"[()]", block.group(4)) if e.strip()]
        values: list[float] = []
        for entry in entries:
            tokens = entry.replace(",", " ").split()
            # Parenthesised entries must each carry exactly one value
            # (a scalar list of vectors must not be reinterpreted as
            # more scalars); a single flat entry is split by dimension.
            if len(entries) > 1 and len(tokens) != dims:
                return None
            try:
                values.extend(float(t) for t in tokens)
            except ValueError:
                return None
        if not values or len(values) % dims != 0:
            return None
        if not all(math.isfinite(v) for v in values):
            return None
        if block.group(3) is not None and int(block.group(3)) != len(values) // dims:
            return None
        arr = np.array(values, dtype=np.float64)
        return arr if dims == 1 else arr.reshape(-1, dims)
