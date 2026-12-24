"""SU2 (.su2 mesh + .cfg config) adapter for CFDX I/O.

Parses the actual SU2 file format:
  - NDIME= <n>           dimensionality
  - NELEM= <n>           element count, then `<type> <n1> <n2> ... <cell_id>` lines
  - NPOIN= <n>           node count, then `x y z idx` lines
  - NMARK= <n>           boundary marker count
  - MARKER_TAG <name>   marker name
  - MARKER_ELEMS <n>    face count for this marker
    then `<type> <n1> ...` lines

.cfg format: `%-commented, `KEY = value` pairs.

Solution files:
  - solution.csv (SU2 CSV format with primitive variables per cell/vertex)
  - history.csv (convergence history)

Corresponds to the C++ header:
  src/cfdx/io/su2/su2_adapter.h
"""

from __future__ import annotations

import csv
import math
import re
from pathlib import Path

import numpy as np

from cfdx.io.gap_analysis import GapAnalysis
from cfdx.io.interfaces import (
    ConversionResult,
    SolverAdapter,
)
from cfdx.io.mapping_rules import MappingRules
from cfdx.io.schema import (
    BCType,
    BCValueType,
    BoundarySpec,
    CaseSetup,
    MaterialSpec,
    SourceInfo,
)

# SU2 element type codes → (name, n_nodes)
_SU2_ELEM_TYPES: dict[int, tuple[str, int]] = {
    1: ("NODE", 1),
    3: ("LINE", 2),
    5: ("TRIANGLE", 3),
    6: ("QUADRILATERAL", 4),
    9: ("TETRAHEDRON", 4),
    10: ("HEXAHEDRON", 8),
    11: ("PRISM", 6),
    12: ("PYRAMID", 5),
}


# SU2 spells the second-order reconstruction across several keys, and renamed
# MUSCL to SLOPE_LIMITER in v8.  MUSCL_FLOW / SLOPE_LIMITER_FLOW_FLOW switch it
# on for the flow equations; MUSCL_LIMITER_FLOW, MUSCL_LIMITER, SLOPE_LIMITER and
# SLOPE_LIMITER_FLOW name the limiter.  The CFDX convection registry keys
# describe exactly that reconstruction — "MUSCL with psi=<limiter>" — so the
# limiter drives the mapping.
_SU2_MUSCL_LIMITERS: dict[str, str] = {
    "VAN_ALBADA": "tvd_vanalbada",
    "MINMOD": "tvd_minmod",
    "VAN_LEER": "tvd_vanleer",
    "SUPERBEE": "tvd_superbee",
    "MONOTONIZED_CENTRAL": "tvd_mc",
}

# SU2 limiter keys, most specific first.
_SU2_LIMITER_KEYS = (
    "MUSCL_LIMITER_FLOW",
    "SLOPE_LIMITER_FLOW",
    "MUSCL_LIMITER",
    "SLOPE_LIMITER",
)

# SU2 keys that enable the second-order reconstruction for the flow equations.
_SU2_MUSCL_ON_KEYS = ("MUSCL_FLOW", "MUSCL", "SLOPE_LIMITER_FLOW")

# SU2 default limiter when the reconstruction is enabled and no limiter key is
# present.
_SU2_DEFAULT_MUSCL_LIMITER = "VAN_ALBADA"

# SU2 convection families that carry no reconstruction at all.
_SU2_CENTRAL_SCHEMES = {"NO_UPWIND", "NO_CONV"}

# SU2 flux families that are plain first-order upwind when no second-order
# reconstruction is requested, so they map onto the CFDX upwind key.  Families
# with inherent sensor-based limiting (AUSM family, SLAU/SLAU2) and centre-based
# reconstructions (JST, FDS) are deliberately absent: none of them is
# first-order upwind, and CFDX has no equivalent key.
_SU2_FIRST_ORDER_UPWIND_SCHEMES = {"ROE", "HLLC", "HLLEM"}

_TRUE_VALUES = {"yes", "true", "1"}

_INT_TOKEN = re.compile(r"^[+-]?\d+$")
_FLOAT_TOKEN = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?$")


def _strict_int(token: str, what: str) -> int:
    if not _INT_TOKEN.match(token.strip()):
        raise ValueError(f"invalid SU2 {what}: {token!r}")
    return int(token)


def _strict_float(token: str, what: str) -> float:
    text = token.strip()
    if not _FLOAT_TOKEN.match(text):
        raise ValueError(f"invalid SU2 {what}: {token!r}")
    value = float(text.replace("D", "E").replace("d", "e"))
    if not math.isfinite(value):
        raise ValueError(f"invalid SU2 {what}: {token!r}")
    return value


def _first_param(params: dict[str, str], keys: tuple[str, ...]) -> str:
    for key in keys:
        value = params.get(key, "")
        if value.strip():
            return value
    return ""


def _canonical_convection_scheme(params: dict[str, str]) -> str:
    """Resolve SU2 convection settings onto a canonical CFDX convection family.

    SU2 splits the scheme over CONV_NUM_METHOD_FLOW (flux/scheme family), the
    MUSCL/SLOPE_LIMITER enable flag and the limiter name.  The CFDX registry
    keys describe the reconstruction and its limiter rather than the numerical
    flux, so an active MUSCL reconstruction maps through its limiter and a plain
    Roe-like flux maps to first-order upwind.

    Everything else is returned unresolved: centre-based and sensor-based
    families (JST, FDS, AUSM family, SLAU) and unbounded MUSCL.  CFDX has no
    ``numerics.convection`` key for any of them, and every key it does have
    carries an explicit boundedness claim, so mapping them would misstate the
    discretisation.  The caller turns an unresolved family into a blocking
    conversion gap.
    """
    scheme = params.get("CONV_NUM_METHOD_FLOW", "").strip().upper()
    if scheme in _SU2_CENTRAL_SCHEMES:
        return "central"

    if _first_param(params, _SU2_MUSCL_ON_KEYS).strip().lower() in _TRUE_VALUES:
        limiter = _first_param(params, _SU2_LIMITER_KEYS).strip().upper()
        if not limiter:
            limiter = _SU2_DEFAULT_MUSCL_LIMITER
        return _SU2_MUSCL_LIMITERS.get(limiter, "")

    if scheme:
        if scheme in _SU2_FIRST_ORDER_UPWIND_SCHEMES:
            return "upwind"
        return ""
    return ""


def _cfg_number(
    params: dict[str, str],
    key: str,
    *,
    minimum: float | None = None,
    exclusive_minimum: bool = False,
    maximum: float | None = None,
) -> float | None:
    """Parse a numeric .cfg value, or return None when the key is absent.

    A present value must be a finite number within the given bounds:
    ``float()`` alone accepts ``nan``/``inf`` and overflows such as
    ``1e999`` to ``inf`` without raising, which used to flow straight
    into the case setup (NaN velocity, infinite pressure, ...).
    """
    if key not in params:
        return None
    raw = params[key].strip()
    try:
        value = _strict_float(raw, f"config {key}")
    except ValueError:
        raise ValueError(f"invalid SU2 config {key}: {raw!r}") from None
    if minimum is not None and (
        value <= minimum if exclusive_minimum else value < minimum
    ):
        raise ValueError(f"invalid SU2 config {key}: {raw!r}")
    if maximum is not None and value > maximum:
        raise ValueError(f"invalid SU2 config {key}: {raw!r}")
    return value


class Su2Adapter(SolverAdapter):
    solver_name = "SU2"
    format_name = "su2"

    def __init__(self, rules: MappingRules | None = None) -> None:
        self.rules = rules or MappingRules.load_default()
        self.setup = CaseSetup(source=SourceInfo(solver="SU2", format="su2"))
        self._points: list[np.ndarray] = []
        self._elements: list[tuple[str, list[int]]] = []
        self._boundaries: list[dict] = []
        self._cfg_params: dict[str, str] = {}
        self._cfg_material: MaterialSpec | None = None
        self._mesh: dict | None = None

    def detect_source(self, case_path: str, info: SourceInfo) -> bool:
        p = Path(str(case_path))
        candidates: list[Path] = []
        if p.is_file():
            candidates.append(p)
        elif p.is_dir():
            for pattern in ("*.su2", "*.cfg", "*.SU2", "*.CFG"):
                candidates.extend(sorted(p.glob(pattern)))
        else:
            for f in (p, Path(str(p) + ".su2"), Path(str(p) + ".cfg")):
                if f.is_file():
                    candidates.append(f)

        for cand in candidates:
            suffix = cand.suffix.lower()
            if suffix not in (".su2", ".cfg"):
                continue
            try:
                with cand.open("rb") as f:
                    first = f.read(65536).decode(errors="replace")
            except OSError:
                continue
            upper = first.upper()
            is_mesh = suffix == ".su2" and "NDIME" in upper
            # A '%' comment alone does not make a file an SU2 config:
            # require at least one recognisable SU2 key.
            is_cfg = suffix == ".cfg" and any(
                re.search(rf"(?m)^\s*{key}\s*=", upper)
                for key in (
                    "SOLVER",
                    "MACH_NUMBER",
                    "MESH_FILENAME",
                    "CONV_NUM_METHOD_FLOW",
                    "INC_DENSITY_INIT",
                )
            )
            if is_mesh or is_cfg:
                info.solver = "SU2"
                info.format = "su2" if suffix == ".su2" else "cfg"
                info.case_path = str(cand.parent)
                info.case_name = cand.stem
                info.version = "unknown"
                return True
        return False

    def convert(self, case_path: str | Path, result: ConversionResult) -> bool:
        base = Path(str(case_path))
        su2_file = base
        cfg_file = base

        if base.is_file():
            suffix = base.suffix.lower()
            if suffix == ".su2":
                su2_file = base
                cfg_file = base.with_suffix(".cfg")
            elif suffix == ".cfg":
                cfg_file = base
                su2_file = base.with_suffix(".su2")
            else:
                su2_file = base.with_suffix(".su2")
                cfg_file = base.with_suffix(".cfg")
        elif base.is_dir():
            su2_candidates = sorted(base.glob("*.su2")) + sorted(base.glob("*.SU2"))
            cfg_candidates = sorted(base.glob("*.cfg")) + sorted(base.glob("*.CFG"))
            su2_file = su2_candidates[0] if su2_candidates else base / "mesh.su2"
            same_stem = [c for c in cfg_candidates if c.stem == su2_file.stem]
            if same_stem:
                cfg_file = same_stem[0]
            elif (base / "config.cfg").exists():
                cfg_file = base / "config.cfg"
            elif cfg_candidates:
                cfg_file = cfg_candidates[0]
            else:
                cfg_file = base / "config.cfg"
        else:
            su2_file = base.with_suffix(".su2")
            cfg_file = base.with_suffix(".cfg")

        try:
            mesh_ok = self.parse_mesh(str(su2_file)) if su2_file.exists() else False
        except (OSError, ValueError) as exc:
            result.gap_report.unsupported_blocking(
                "mesh",
                "su2_mesh",
                f"Cannot parse SU2 mesh file: {su2_file}: {exc}",
                "Ensure the .su2 file uses the standard NDIME/NELEM/NPOIN/NMARK format",
            )
            return False
        try:
            cfg_ok = self.parse_config(str(cfg_file)) if cfg_file.exists() else False
        except (OSError, ValueError):
            cfg_ok = False

        if not mesh_ok:
            result.gap_report.unsupported_blocking(
                "mesh",
                "su2_mesh",
                f"Cannot parse SU2 mesh file: {su2_file}",
                "Ensure the .su2 file uses the standard NDIME/NELEM/NPOIN/NMARK format",
            )
            return False

        if not cfg_ok:
            result.gap_report.unsupported_nonblocking(
                "config",
                "su2_cfg",
                f"Cannot parse SU2 config file: {cfg_file}",
                "Config parsing is optional; mesh will still be imported",
            )

        # Try to import solution.csv if it exists (non-blocking)
        solution_file = su2_file.with_name(su2_file.stem + "_solution.csv")
        if not solution_file.exists():
            # Try common alternative names
            for alt_name in ["solution.csv", "flow.csv", "surface_flow.csv"]:
                alt = su2_file.with_name(alt_name)
                if alt.exists():
                    solution_file = alt
                    break

        if solution_file.exists():
            self.import_results(str(solution_file), result)
        else:
            result.gap_report.unsupported_nonblocking(
                "results",
                "solution_csv",
                f"No SU2 solution.csv found alongside mesh (looked for {solution_file.name})",
                "Run SU2 simulation to generate solution.csv, or provide it manually",
            )

        result.source = self.setup.source
        result.setup = self.setup.model_copy(deep=True)
        result.mesh = self._mesh
        self._populate_gap_report(result.gap_report)
        return not result.gap_report.has_blocking()

    def parse_mesh(self, su2_file: str) -> bool:
        text = Path(su2_file).read_text(errors="replace")
        # A fresh parse replaces the previous mesh instead of appending
        # boundary conditions or keeping stale points/elements when a
        # section is absent from the new file.
        self._points = []
        self._elements = []
        self._boundaries = []
        self._mesh = None
        self.setup.boundary_conditions = []
        self.setup.mesh_info.n_vertices = 0
        self.setup.mesh_info.n_cells = 0
        self.setup.mesh_info.n_patches = 0
        self.setup.mesh_info.n_boundary_faces = 0
        self.setup.mesh_info.cell_types = []

        lines = text.splitlines()
        idx = 0
        n_dim: int | None = None
        points: list[list[float]] = []
        elements: list[tuple[str, list[int]]] = []
        boundaries: list[dict] = []
        seen_sections: set[str] = set()

        def next_record() -> str | None:
            nonlocal idx
            while idx < len(lines):
                raw = lines[idx].strip()
                idx += 1
                if raw and not raw.startswith("%"):
                    return raw.split("%", 1)[0].strip()
            return None

        def header_value(line: str, key: str) -> int:
            if key in seen_sections:
                raise ValueError(f"duplicate SU2 {key} section")
            seen_sections.add(key)
            raw = line.split("=", 1)[1].split("%", 1)[0].strip()
            value = _strict_int(raw, key)
            if value < 0:
                raise ValueError(f"invalid SU2 {key}: {value}")
            return value

        while idx < len(lines):
            line = lines[idx].strip()
            idx += 1
            if not line or line.startswith("%"):
                continue
            upper = line.upper()
            key = upper.split("=", 1)[0].strip() if "=" in upper else ""

            if key == "NDIME":
                n_dim = header_value(line, "NDIME")
                if n_dim not in (2, 3):
                    raise ValueError(f"invalid SU2 NDIME: {n_dim}")
                self.setup.mesh_info.dimension = n_dim
            elif key == "NELEM":
                if n_dim is None:
                    raise ValueError("SU2 NELEM section before NDIME")
                n_elem = header_value(line, "NELEM")
                cell_ids: set[int] = set()
                for _ in range(n_elem):
                    record = next_record()
                    if record is None:
                        raise ValueError(
                            f"truncated SU2 element section: {len(elements)} of "
                            f"{n_elem} elements parsed"
                        )
                    tokens = record.split()
                    elem_type = _strict_int(tokens[0], "element type")
                    if elem_type not in _SU2_ELEM_TYPES:
                        # Dropping the record (or keeping it with no
                        # nodes) would desynchronise n_cells from the
                        # connectivity actually imported.
                        raise ValueError(f"unsupported SU2 element type: {elem_type}")
                    name, n_nodes = _SU2_ELEM_TYPES[elem_type]
                    if len(tokens) not in (1 + n_nodes, 2 + n_nodes):
                        raise ValueError(f"malformed SU2 element record: {record!r}")
                    if len(tokens) == 2 + n_nodes:
                        cell_id = _strict_int(tokens[1 + n_nodes], "element cell id")
                        if cell_id < 0 or cell_id in cell_ids:
                            raise ValueError(f"invalid SU2 element cell id: {cell_id}")
                        cell_ids.add(cell_id)
                    node_ids = [
                        _strict_int(t, "element node id")
                        for t in tokens[1 : 1 + n_nodes]
                    ]
                    if any(n < 0 for n in node_ids):
                        raise ValueError(f"negative SU2 element node id: {node_ids}")
                    if len(set(node_ids)) != len(node_ids):
                        raise ValueError(f"degenerate SU2 element: {node_ids}")
                    elements.append((name, node_ids))
                self._elements = elements
            elif key == "NPOIN":
                if n_dim is None:
                    raise ValueError("SU2 NPOIN section before NDIME")
                n_points = header_value(line, "NPOIN")
                indexed: list[tuple[int | None, list[float]]] = []
                for _ in range(n_points):
                    record = next_record()
                    if record is None:
                        raise ValueError(
                            f"truncated SU2 point section: {len(indexed)} of "
                            f"{n_points} points parsed"
                        )
                    tokens = record.split()
                    if len(tokens) not in (n_dim, n_dim + 1):
                        raise ValueError(f"malformed SU2 point record: {record!r}")
                    point_index = None
                    if len(tokens) == n_dim + 1:
                        point_index = _strict_int(tokens[n_dim], "point index")
                        if point_index < 0:
                            raise ValueError(f"negative SU2 point index: {point_index}")
                    coords = [
                        _strict_float(t, "point coordinate") for t in tokens[:n_dim]
                    ]
                    if n_dim == 2:
                        coords.append(0.0)
                    indexed.append((point_index, coords))
                if any(i is not None for i, _ in indexed):
                    # Connectivity refers to the declared index, so a
                    # permuted listing must be reordered, not read in
                    # file order.  A partial/duplicated index set is
                    # ambiguous and rejected.
                    indices = [i for i, _ in indexed]
                    if any(i is None for i in indices) or sorted(indices) != list(
                        range(n_points)
                    ):
                        raise ValueError(
                            f"SU2 point indices are not a permutation of "
                            f"0..{n_points - 1}: {indices}"
                        )
                    indexed.sort(key=lambda item: item[0])  # type: ignore[arg-type]
                points = [coords for _, coords in indexed]
                self._points = [np.array(pt) for pt in points]
                self.setup.mesh_info.n_vertices = len(points)
            elif key == "NMARK":
                n_mark = header_value(line, "NMARK")
                marker_names: set[str] = set()
                for _ in range(n_mark):
                    tag_line = next_record()
                    if tag_line is None or not tag_line.upper().startswith(
                        "MARKER_TAG"
                    ):
                        raise ValueError(f"malformed SU2 marker tag: {tag_line!r}")
                    if "=" not in tag_line:
                        raise ValueError(f"malformed SU2 marker tag: {tag_line!r}")
                    marker_name = tag_line.split("=", 1)[1].strip()
                    if not marker_name:
                        raise ValueError(f"empty SU2 marker tag: {tag_line!r}")
                    if marker_name in marker_names:
                        raise ValueError(f"duplicate SU2 marker: {marker_name!r}")
                    marker_names.add(marker_name)

                    elems_line = next_record()
                    if elems_line is None or not elems_line.upper().startswith(
                        "MARKER_ELEMS"
                    ):
                        raise ValueError(
                            f"SU2 marker {marker_name!r} has no MARKER_ELEMS section"
                        )
                    if "=" not in elems_line:
                        raise ValueError(f"malformed SU2 MARKER_ELEMS: {elems_line!r}")
                    n_elems = _strict_int(
                        elems_line.split("=", 1)[1].strip(), "MARKER_ELEMS"
                    )
                    if n_elems <= 0:
                        raise ValueError(f"invalid SU2 MARKER_ELEMS: {n_elems}")

                    face_nodes: list[list[int]] = []
                    face_ids_seen: set[int] = set()
                    for _ in range(n_elems):
                        record = next_record()
                        if record is None:
                            raise ValueError(
                                f"truncated SU2 marker section {marker_name!r}: "
                                f"{len(face_nodes)} of {n_elems} faces parsed"
                            )
                        ftokens = record.split()
                        ftype = _strict_int(ftokens[0], "marker element type")
                        if ftype not in _SU2_ELEM_TYPES:
                            raise ValueError(
                                f"unsupported SU2 marker element type: {ftype}"
                            )
                        _fname, fn_nodes = _SU2_ELEM_TYPES[ftype]
                        if len(ftokens) not in (1 + fn_nodes, 2 + fn_nodes):
                            raise ValueError(f"malformed SU2 marker record: {record!r}")
                        if len(ftokens) == 2 + fn_nodes:
                            face_id = _strict_int(
                                ftokens[1 + fn_nodes], "marker face id"
                            )
                            if face_id < 0 or face_id in face_ids_seen:
                                raise ValueError(
                                    f"invalid SU2 marker face id: {face_id}"
                                )
                            face_ids_seen.add(face_id)
                        face_ids = [
                            _strict_int(t, "marker node id")
                            for t in ftokens[1 : 1 + fn_nodes]
                        ]
                        if any(n < 0 for n in face_ids):
                            raise ValueError(f"negative SU2 marker node id: {face_ids}")
                        if len(set(face_ids)) != len(face_ids):
                            raise ValueError(f"degenerate SU2 marker face: {face_ids}")
                        face_nodes.append(face_ids)

                    boundaries.append(
                        {
                            "name": marker_name,
                            "n_elements": len(face_nodes),
                            "node_ids": [n for face in face_nodes for n in face],
                            "face_nodes": face_nodes,
                        }
                    )
                self._boundaries = boundaries

                # Build boundary BC specs
                for bnd in boundaries:
                    bc = BoundarySpec(
                        patch_name=bnd["name"],
                        source_zone_name=bnd["name"],
                    )
                    mapped = self.rules.map_boundary_type(bnd["name"].lower())
                    bc.type = mapped
                    bc.value_type = self.rules.map_bc_value_type(bnd["name"].lower())
                    if bnd["name"].lower().find("wall") >= 0:
                        bc.type = BCType.WALL
                        bc.value_type = BCValueType.WALL_NO_SLIP
                    elif (
                        bnd["name"].lower().find("far") >= 0
                        or bnd["name"].lower().find("inlet") >= 0
                    ):
                        bc.type = (
                            BCType.INLET
                            if "inlet" in bnd["name"].lower()
                            else BCType.OUTLET
                        )
                        bc.value_type = BCValueType.FIXED
                    elif bnd["name"].lower().find("sym") >= 0:
                        bc.type = BCType.SYMMETRY
                        bc.value_type = BCValueType.ZERO_GRADIENT
                    elif bc.type == BCType.UNKNOWN:
                        # SU2 markers such as "airfoil" are not in the vendor
                        # taxonomy table; treat them as walls so the solver's
                        # BC matching has a concrete type to validate against.
                        bc.type = BCType.WALL
                        bc.value_type = BCValueType.WALL_NO_SLIP
                    self.setup.boundary_conditions.append(bc)
            elif key in ("MARKER_TAG", "MARKER_ELEMS"):
                raise ValueError(f"SU2 {key} outside NMARK section")
            # Other top-level lines are ignored, as before.

        missing = {"NDIME", "NELEM", "NPOIN"} - seen_sections
        if missing:
            raise ValueError(f"missing SU2 mesh section(s): {sorted(missing)}")
        if not self._points or not self._elements:
            raise ValueError("empty SU2 mesh (no points or no elements)")

        # Node ids are only meaningful against the parsed point count
        # (NELEM usually precedes NPOIN, so this cannot be checked inline).
        n_parsed_points = len(self._points)
        for elem_name, node_ids in self._elements:
            if node_ids and max(node_ids) >= n_parsed_points:
                raise ValueError(
                    f"SU2 {elem_name} node id out of range "
                    f"({max(node_ids)} >= {n_parsed_points} points): {node_ids}"
                )
        for bnd in self._boundaries:
            for face_ids in bnd["face_nodes"]:
                if face_ids and max(face_ids) >= n_parsed_points:
                    raise ValueError(
                        f"SU2 marker {bnd['name']!r} node id out of range "
                        f"({max(face_ids)} >= {n_parsed_points} points): {face_ids}"
                    )

        # Build mesh dict (meshio-style)
        cells: dict[str, np.ndarray] = {}
        for elem_type in {e[0] for e in self._elements}:
            conn = [e[1] for e in self._elements if e[0] == elem_type]
            arr = np.array(conn, dtype=np.int32)
            meshio_type = _to_meshio_type(elem_type)
            if meshio_type:
                cells[meshio_type] = arr

        points_arr = np.array(self._points, dtype=np.float64)
        self._mesh = {
            "points": points_arr,
            "cells": cells,
            "cell_data": {},
            "boundary_patch_assignment": [
                {
                    "name": bnd["name"],
                    "faces": bnd["face_nodes"],
                }
                for bnd in self._boundaries
            ],
        }
        self.setup.mesh_info.n_vertices = len(self._points)
        self.setup.mesh_info.cell_types = sorted({e[0] for e in self._elements})
        self.setup.mesh_info.n_cells = len(self._elements)
        self.setup.mesh_info.n_patches = len(self._boundaries)
        self.setup.mesh_info.n_boundary_faces = sum(
            b["n_elements"] for b in self._boundaries
        )
        self.setup.source.case_path = su2_file
        self.setup.source.case_name = Path(su2_file).stem
        return True

    def parse_config(self, cfg_file: str) -> bool:
        text = Path(cfg_file).read_text(errors="replace")
        # Parse and validate into a local dict first: a malformed or
        # invalid config must not destroy the previous parse's
        # parameters, material or source identity.
        params: dict[str, str] = {}
        for line in text.splitlines():
            # SU2 comments start with '%', anywhere on the line.  ';' is
            # not a comment character: it separates list entries such as
            # DEFINITION_DV, and cutting values there truncated them.
            stripped = line.split("%", 1)[0].strip()
            if not stripped:
                continue
            eq = stripped.find("=")
            if eq == -1:
                return False
            key = stripped[:eq].strip().upper()
            val = stripped[eq + 1 :].strip()
            if not re.fullmatch(r"[A-Z0-9_]+", key):
                return False
            if key in params:
                # Duplicate keys used to be last-wins silently.
                return False
            params[key] = val

        p = params
        # Validate every known numeric value before applying any of
        # them: a present-but-invalid value (nan/inf/overflow, negative
        # pressure/density/viscosity, fractional or negative ITER, ...)
        # rejects the config instead of silently flowing into the setup
        # or being dropped while the rest is applied.  convert() turns
        # the False return into a gap report entry.
        try:
            mach = _cfg_number(p, "MACH_NUMBER", minimum=0.0)
            aoa = _cfg_number(p, "AOA")
            pressure = _cfg_number(
                p, "FREESTREAM_PRESSURE", minimum=0.0, exclusive_minimum=True
            )
            temperature = _cfg_number(
                p, "FREESTREAM_TEMPERATURE", minimum=0.0, exclusive_minimum=True
            )
            inc_density = _cfg_number(
                p, "INC_DENSITY_INIT", minimum=0.0, exclusive_minimum=True
            )
            inc_velocity = None
            if "INC_VELOCITY_INIT" in p:
                raw = p["INC_VELOCITY_INIT"].strip()
                if raw.startswith("(") and raw.endswith(")"):
                    raw = raw[1:-1]
                parts = [v.strip() for v in raw.split(",")]
                if len(parts) != 3:
                    raise ValueError(
                        f"invalid SU2 config INC_VELOCITY_INIT: "
                        f"{p['INC_VELOCITY_INIT']!r}"
                    )
                inc_velocity = [
                    float(_cfg_number({"v": part}, "v"))  # type: ignore[arg-type]
                    for part in parts
                ]
            ref_density = _cfg_number(
                p, "INC_DENSITY_REF", minimum=0.0, exclusive_minimum=True
            )
            ref_velocity = _cfg_number(p, "INC_VELOCITY_REF", minimum=0.0)
            mu = _cfg_number(p, "MU_CONSTANT", minimum=0.0)
            iterations = _cfg_number(p, "ITER", minimum=0.0, maximum=1e9)
            if iterations is not None and not float(iterations).is_integer():
                raise ValueError(f"invalid SU2 config ITER: {p['ITER']!r}")
            # CFL_NUMBER has no canonical field; it stays in
            # raw_settings.  It used to be turned into a residual
            # target ("1e-<CFL>"), which conflates two unrelated
            # settings: the residual target is CONV_RESIDUAL_MINVAL,
            # the log10 of the minimum residual.
            _cfg_number(p, "CFL_NUMBER", minimum=0.0, exclusive_minimum=True)
            residual_minval = _cfg_number(
                p, "CONV_RESIDUAL_MINVAL", minimum=-100.0, maximum=0.0
            )
            freestream_density = _cfg_number(
                p, "FREESTREAM_DENSITY", minimum=0.0, exclusive_minimum=True
            )
            visc = _cfg_number(p, "VISC", minimum=0.0)
        except ValueError:
            return False

        # Validation passed: commit, replacing the previous parse.
        if self._cfg_material is not None:
            if self._cfg_material in self.setup.materials:
                self.setup.materials.remove(self._cfg_material)
            self._cfg_material = None
        self._cfg_params = params
        self.setup.source.case_path = cfg_file
        self.setup.source.case_name = Path(cfg_file).stem
        self.setup.physics_model = "incompressible_laminar"
        self.setup.energy_model = "isothermal"
        self.setup.transient = False
        self.setup.solver_mode = "steady"
        self.setup.initial_condition.velocity = 0.0
        self.setup.initial_condition.velocity_vector = []
        self.setup.initial_condition.pressure = 0.0
        self.setup.initial_condition.temperature = 288.15
        self.setup.ref_density = 1.0
        self.setup.ref_velocity = 1.0
        numerics = self.setup.numerics
        numerics.momentum_scheme = "first_order"
        numerics.transient_scheme = "steady"
        numerics.gradient_operator = "green_gauss_cell"
        numerics.linear_solver = ""
        numerics.residual_target = "1e-5"
        numerics.max_iterations = 500
        numerics.raw_settings = {}
        numerics.unmapped_settings = []

        # Map known keys
        if mach is not None:
            self.setup.initial_condition.velocity = mach * 340.0
        if aoa is not None:
            alpha = aoa * np.pi / 180.0
            # The vector must carry the freestream magnitude, not a
            # unit vector contradicting the scalar velocity.
            magnitude = self.setup.initial_condition.velocity or 1.0
            self.setup.initial_condition.velocity_vector = [
                float(magnitude * np.cos(alpha)),
                float(magnitude * np.sin(alpha)),
                0.0,
            ]
        if pressure is not None:
            self.setup.initial_condition.pressure = pressure
        if temperature is not None:
            self.setup.initial_condition.temperature = temperature
        if "SOLVER" in p:
            solver_val = p["SOLVER"].strip().lower()

            # SU2 uses distinct INC_* solver names for incompressible flows.
            # Check these before the generic "euler"/"navier" substrings:
            # otherwise INC_EULER and INC_NAVIER_STOKES would be classified
            # incorrectly as compressible.
            if solver_val == "inc_euler":
                self.setup.physics_model = "incompressible_euler"
                self.setup.energy_model = "isothermal"
            elif solver_val == "inc_navier_stokes":
                self.setup.physics_model = "incompressible_navier_stokes"
                self.setup.energy_model = "isothermal"
            elif solver_val == "inc_rans":
                self.setup.physics_model = "incompressible_rans"
                self.setup.energy_model = "isothermal"
            elif "euler" in solver_val:
                self.setup.physics_model = "compressible_euler"
                self.setup.energy_model = "compressible"
            elif "navier" in solver_val:
                self.setup.physics_model = "compressible_navier_stokes"
                self.setup.energy_model = "compressible"
            elif "heat" in solver_val:
                self.setup.physics_model = "heat_equation"
                self.setup.energy_model = "buoyant"
            elif solver_val:
                self.setup.numerics.unmapped_settings.append(
                    f"solver: {p['SOLVER'].strip()!r} "
                    f"(no faithful CFDX physics model equivalent)"
                )

        # Incompressible SU2 initial conditions.
        if inc_density is not None:
            self.setup.ref_density = inc_density
            if self.setup.materials:
                self.setup.materials[0].density = inc_density
            else:
                self._cfg_material = MaterialSpec(name="fluid", density=inc_density)
                self.setup.materials.append(self._cfg_material)
        if inc_velocity is not None:
            self.setup.initial_condition.velocity_vector = inc_velocity
            self.setup.initial_condition.velocity = float(np.linalg.norm(inc_velocity))
            self.setup.ref_velocity = self.setup.initial_condition.velocity
        if ref_density is not None:
            self.setup.ref_density = ref_density
        if ref_velocity is not None:
            self.setup.ref_velocity = ref_velocity
        if mu is not None:
            if self.setup.materials:
                self.setup.materials[0].dynamic_viscosity = mu
            else:
                self._cfg_material = MaterialSpec(name="fluid", dynamic_viscosity=mu)
                self.setup.materials.append(self._cfg_material)

        # Turbulence model
        if "KIND_TURB_MODEL" in p:
            mapped = self.rules.map_turbulence(p["KIND_TURB_MODEL"])
            self.setup.turbulence_model = (
                mapped if mapped else p["KIND_TURB_MODEL"].lower()
            )
        elif "TURB_MODEL" in p:
            mapped = self.rules.map_turbulence(p["TURB_MODEL"])
            self.setup.turbulence_model = mapped if mapped else p["TURB_MODEL"].lower()
        else:
            self.setup.turbulence_model = "laminar"

        # Numerical schemes
        if "NUM_METHOD_GRAD" in p:
            mapped = self.rules.map_scheme(p["NUM_METHOD_GRAD"])
            self.setup.numerics.gradient_operator = (
                mapped if mapped else "green_gauss_cell"
            )
        if "CONV_NUM_METHOD_FLOW" in p:
            self.setup.numerics.momentum_scheme = _canonical_convection_scheme(p)
            if not self.setup.numerics.momentum_scheme:
                self.setup.numerics.unmapped_settings.append(
                    f"convection: {p['CONV_NUM_METHOD_FLOW'].strip()!r} "
                    f"(no faithful CFDX convection registry equivalent)"
                )
        if "LINEAR_SOLVER" in p:
            self.setup.numerics.linear_solver = p["LINEAR_SOLVER"].strip().lower()
        if "TIME_DISCRE_FLOW" in p:
            td = p["TIME_DISCRE_FLOW"].lower()
            self.setup.numerics.transient_scheme = td
            if "runge" in td:
                self.setup.transient = True
                self.setup.solver_mode = "transient"
        if iterations is not None:
            self.setup.numerics.max_iterations = int(iterations)
        if residual_minval is not None:
            if float(residual_minval).is_integer():
                self.setup.numerics.residual_target = f"1e{int(residual_minval)}"
            else:
                self.setup.numerics.residual_target = f"{10.0**residual_minval:.6e}"

        # Materials
        if visc is not None and mu is None and freestream_density is None:
            if self._cfg_material is not None:
                self._cfg_material.dynamic_viscosity = visc
            elif self.setup.materials:
                self.setup.materials[0].dynamic_viscosity = visc
            else:
                self._cfg_material = MaterialSpec(name="fluid", dynamic_viscosity=visc)
                self.setup.materials.append(self._cfg_material)
        if freestream_density is not None:
            if self._cfg_material is not None:
                mat = self._cfg_material
                mat.density = freestream_density
            else:
                mat = MaterialSpec(name="fluid", density=freestream_density)
                self._cfg_material = mat
                self.setup.materials.append(mat)
            if visc is not None:
                mat.dynamic_viscosity = visc

        self.setup.numerics.raw_settings = dict(p)
        return True

    def parse_solution_csv(
        self, csv_file: str
    ) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
        """Parse SU2 solution.csv file and return scalar and vector fields.

        Returns:
            tuple of (scalar_fields, vec_fields) where each is a dict mapping
            field name to numpy array of values per cell.
        """
        scalar_fields: dict[str, np.ndarray] = {}
        vec_fields: dict[str, np.ndarray] = {}

        path = Path(csv_file)
        if not path.exists():
            return scalar_fields, vec_fields

        try:
            with open(csv_file, "r", encoding="utf-8-sig", newline="") as f:
                reader = csv.reader(f)
                header = next(reader, None)
                if not header:
                    return scalar_fields, vec_fields

                # Normalize header names.  Duplicate or empty names make
                # column mapping ambiguous, so reject the whole file
                # (the caller records a non-blocking gap) instead of
                # silently keeping the last duplicate.
                header = [h.strip().strip('"') for h in header]
                if not all(header) or len({h.lower() for h in header}) != len(header):
                    return scalar_fields, vec_fields
                col_indices = {col: i for i, col in enumerate(header)}

                # Read all data rows.  A malformed or non-finite row
                # rejects the whole file: silently dropping it would
                # shift every later value onto the wrong cell.
                data_rows: list[list[float]] = []
                for row in reader:
                    if not row or all(not v.strip() for v in row):
                        continue
                    if len(row) != len(header):
                        return scalar_fields, vec_fields
                    values = [_strict_float(v, "solution value") for v in row]
                    data_rows.append(values)

                if not data_rows:
                    return scalar_fields, vec_fields

                data = np.array(data_rows, dtype=np.float64)

                # Map scalar fields (primitive variables)
                scalar_mapping = {
                    "Density": "Density",
                    "Pressure": "Pressure",
                    "Temperature": "Temperature",
                    "Mach": "Mach",
                    "Pressure_Coeff": "Pressure_Coeff",
                    "Laminar_Viscosity": "Laminar_Viscosity",
                    "Eddy_Viscosity": "Eddy_Viscosity",
                    "Turbulent_Kinetic_Energy": "Turbulent_Kinetic_Energy",
                    "Dissipation_Rate": "Dissipation_Rate",
                }

                for su2_name, cfdx_name in scalar_mapping.items():
                    if su2_name in col_indices:
                        col = col_indices[su2_name]
                        scalar_fields[cfdx_name] = data[:, col]

                # Map vector fields (velocity components)
                vel_components = ["Velocity_x", "Velocity_y", "Velocity_z"]
                vel_alt = ["Vel_x", "Vel_y", "Vel_z"]
                vel_su2 = ["VEL_X", "VEL_Y", "VEL_Z"]

                vel_cols = None
                for comp_set in [vel_components, vel_alt, vel_su2]:
                    if all(c in col_indices for c in comp_set):
                        vel_cols = [col_indices[c] for c in comp_set]
                        break
                    # 2-D SU2 solutions carry only x/y components.
                    if all(c in col_indices for c in comp_set[:2]):
                        vel_cols = [col_indices[c] for c in comp_set[:2]]
                        break

                if vel_cols is not None:
                    vel_data = data[:, vel_cols]
                    if vel_data.shape[1] == 2:
                        vel_data = np.column_stack([vel_data, np.zeros(len(vel_data))])
                    vec_fields["Velocity"] = vel_data

                # Also check for momentum (rho * velocity) - convert to velocity if density available
                if "Velocity" not in vec_fields:
                    mom_cols = None
                    for comp_set in [
                        ["Momentum_x", "Momentum_y", "Momentum_z"],
                        ["MOMENTUM-X", "MOMENTUM-Y", "MOMENTUM-Z"],
                    ]:
                        if all(c in col_indices for c in comp_set):
                            mom_cols = [col_indices[c] for c in comp_set]
                            break
                        if all(c in col_indices for c in comp_set[:2]):
                            mom_cols = [col_indices[c] for c in comp_set[:2]]
                            break
                    if mom_cols is not None and "Density" in scalar_fields:
                        rho = scalar_fields["Density"]
                        # Momentum is rho * velocity: only a strictly
                        # positive density yields a velocity.  Masking a
                        # zero/negative density to 0.0 would fabricate
                        # a stagnant field, so omit Velocity instead.
                        if np.all(rho > 0):
                            with np.errstate(over="ignore", invalid="ignore"):
                                velocity = data[:, mom_cols] / rho[:, np.newaxis]
                            if np.all(np.isfinite(velocity)):
                                if velocity.shape[1] == 2:
                                    velocity = np.column_stack(
                                        [velocity, np.zeros(len(velocity))]
                                    )
                                vec_fields["Velocity"] = velocity

        except (OSError, ValueError):
            # A malformed SU2 solution CSV is a non-blocking gap: the caller
            # records it through the gap report and moves on. The exception is
            # deliberately narrow (parsing/IO failures) rather than a blanket
            # ``Exception`` so a programming error in this adapter still raises.
            pass

        return scalar_fields, vec_fields

    def import_results(self, results_path: str, result: ConversionResult) -> bool:
        """Import SU2 results (solution.csv) into an existing ConversionResult.

        This can be called after convert() to add solution fields.
        """
        base = Path(results_path)
        if base.is_dir():
            solution_file = base / "solution.csv"
        else:
            solution_file = base

        if not solution_file.exists():
            result.gap_report.unsupported_nonblocking(
                "results",
                "solution_csv",
                f"SU2 solution file not found: {solution_file}",
                "Provide solution.csv or run SU2 to generate results",
            )
            return False

        scalar_fields, vec_fields = self.parse_solution_csv(str(solution_file))

        if not scalar_fields and not vec_fields:
            result.gap_report.unsupported_nonblocking(
                "results",
                "solution_csv",
                f"No valid fields parsed from SU2 solution.csv: {solution_file}",
                "Check that the CSV has proper headers and numeric data",
            )
            return False

        n_cells_expected = self.setup.mesh_info.n_cells
        mismatches = []
        for name, arr in scalar_fields.items():
            if arr.shape[0] != n_cells_expected:
                mismatches.append(
                    f"Scalar field '{name}' has {arr.shape[0]} values, expected {n_cells_expected} (n_cells)"
                )
        for name, arr in vec_fields.items():
            if arr.shape[0] != n_cells_expected:
                mismatches.append(
                    f"Vector field '{name}' has {arr.shape[0]} values, expected {n_cells_expected} (n_cells)"
                )

        if mismatches:
            # Nothing is appended on mismatch: a partial import would
            # leave fields from a rejected file in the result.
            result.gap_report.unsupported_blocking(
                "results",
                "field_size_mismatch",
                "; ".join(mismatches),
                "Provide a solution file whose field localisation and cardinality match the imported SU2 mesh",
            )
            return False

        for name, arr in scalar_fields.items():
            result.scalar_fields = [
                (n, a) for n, a in result.scalar_fields if n != name
            ]
            result.scalar_fields.append((name, arr))
        for name, arr in vec_fields.items():
            result.vec_fields = [(n, a) for n, a in result.vec_fields if n != name]
            result.vec_fields.append((name, arr))

        result.gap_report.supported(
            "results",
            "solution_csv",
            f"Imported SU2 solution.csv: {solution_file} ({len(result.scalar_fields)} scalars, {len(result.vec_fields)} vectors)",
        )
        result.field_data_source = str(solution_file)
        return True

    def _populate_gap_report(self, gap: GapAnalysis) -> None:
        gap.supported(
            "mesh", "points", f"Parsed {len(self._points)} vertices from .su2"
        )
        gap.supported(
            "mesh", "elements", f"Parsed {len(self._elements)} elements from .su2"
        )

        for bnd in self._boundaries:
            gap.supported(
                "boundary",
                bnd["name"],
                f"Detected boundary marker '{bnd['name']}' with {bnd['n_elements']} faces",
            )

        for bc in self.setup.boundary_conditions:
            gap.supported(
                "boundary_condition",
                bc.patch_name,
                f"Mapped SU2 marker '{bc.source_zone_name}' to CFDX BC type '{bc.type.value}'",
            )

        if self._cfg_params:
            gap.supported(
                "config",
                "su2_cfg",
                f"Parsed {len(self._cfg_params)} config parameters from .cfg",
            )

        unmapped_keys = [
            k
            for k, v in self._cfg_params.items()
            if k
            not in (
                "MACH_NUMBER",
                "AOA",
                "FREESTREAM_PRESSURE",
                "FREESTREAM_TEMPERATURE",
                "SOLVER",
                "KIND_TURB_MODEL",
                "TURB_MODEL",
                "NUM_METHOD_GRAD",
                "CONV_NUM_METHOD_FLOW",
                "TIME_DISCRE_FLOW",
                "MUSCL",
                "LINEAR_SOLVER",
                "ITER",
                "CFL_NUMBER",
                "FREESTREAM_DENSITY",
                "VISC",
            )
        ]
        for k in unmapped_keys:
            gap.unsupported_nonblocking(
                "config",
                k,
                f"Unmapped SU2 config parameter: {k} = {self._cfg_params[k]}",
                "Manually verify the parameter is applied in CFDX setup",
            )

        if not self._cfg_params:
            gap.unavailable(
                "config",
                "su2_cfg",
                "No .cfg config file found — physics and BCs not extracted",
            )

        gap.unsupported_nonblocking(
            "features",
            "multiphase",
            "SU2 multiphase (VOF) extensions not supported",
            "Use single-phase SU2 configuration",
        )
        gap.unsupported_nonblocking(
            "features",
            "turbomachinery",
            "SU2 turbomachinery extensions not supported",
            "Use base SU2 configuration without turbo machinery options",
        )
        gap.unsupported_nonblocking(
            "features",
            "deforming_mesh",
            "SU2 dynamic mesh options not supported",
            "Use static mesh for CFDX conversion",
        )


def _to_meshio_type(su2_type: str) -> str:
    mapping = {
        "TRIANGLE": "triangle",
        "QUADRILATERAL": "quad",
        "TETRAHEDRON": "tetra",
        "HEXAHEDRON": "hexahedron",
        "PRISM": "wedge",
        "PYRAMID": "pyramid",
        "LINE": "line",
        "NODE": "vertex",
    }
    return mapping.get(su2_type, "")
