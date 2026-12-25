"""Fluent legacy ASCII .cas/.dat adapter for CFDX I/O.

Parses the S-expression format used in Fluent legacy ASCII case files:
  - Section 1:  Header (string tags)
  - Section 2:  Nodes (coordinates)
  - Section 3:  Face nodes (connectivity, variable-length per face)
  - Section 4:  Faces (owner/neighbour cell per face)
  - Section 5:  Cells (cell-to-node connectivity)
  - Section 31: Boundary conditions (zone + BC type)
  - Section 39: Materials (name, density, viscosity, etc.)
  - Section 45: Cell zone conditions
  - Section 48: Model settings (turbulence, transient, schemes)

S-expr format: top-level `(id n_values ...data...)` groups; data may
span multiple lines. Nested parens are tracked for correctness.

Also supports HDF5-based .cas.h5 files via pyfluent's CaseFile reader
(no Fluent license required — uses h5py directly for mesh extraction).

.. warning::
    ``.cas.h5`` import is **surface / metadata only**.  The pyfluent
    ``CaseFile`` reader exposes 2-D face-zone (surface) connectivity and
    RP-variable metadata, but does NOT provide 3-D volumetric cell
    connectivity.  This adapter therefore imports surface vertices,
    boundary zones, materials, and physics metadata, but refuses to
    fabricate volume cells from surface connectivity.  Volumetric mesh
    topology is reported as ``unsupported_blocking`` in the gap report
    until proper volumetric reconstruction is demonstrated.  For full
    volumetric meshes, use the legacy ASCII ``.cas`` reader
    (``parse_cas``) or export to CGNS/VTK from Fluent.

Corresponds to the C++ header:
  src/cfdx/io/fluent/fluent_adapter.h
"""

from __future__ import annotations

import math
import re
import warnings
from pathlib import Path

import numpy as np

from cfdx.io.gap_analysis import GapAnalysis
from cfdx.io.interfaces import (
    ConversionResult,
    SolverAdapter,
    SourceInfo,
)
from cfdx.io.mapping_rules import MappingRules
from cfdx.io.schema import (
    BoundarySpec,
    CaseSetup,
    MaterialSpec,
)


def _try_pyfluent() -> bool:
    """Check if pyfluent CaseFile reader is available (no license needed for .cas.h5)."""
    try:
        from ansys.fluent.core.filereader.case_file import CaseFile  # noqa: F401

        return True
    except ImportError:
        return False
    except AttributeError as exc:
        # An installed but ABI/API-incompatible PyFluent/ansys-units package
        # may fail during module initialization. Keep ASCII case support
        # importable; the dedicated dependency-compatibility test must still
        # fail on CI if PyFluent is installed but broken.
        warnings.warn(
            f"PyFluent installed but incompatible with its dependencies: {exc}",
            RuntimeWarning,
            stacklevel=2,
        )
        return False


def _rp_flag(rp_vars: dict, key: str) -> bool:
    # Only a real boolean True enables a model; a truthy string such
    # as "false" must not switch turbulence on.
    return rp_vars.get(key) is True


def _infer_turbulence_model(rp_vars: dict) -> str:
    """Infer Fluent turbulence model from RP variables."""
    if not isinstance(rp_vars, dict):
        raise TypeError("Fluent RP variables must be a dict")
    if _rp_flag(rp_vars, "rp-sa?"):
        return "sa"
    if _rp_flag(rp_vars, "rp-ke?"):
        if _rp_flag(rp_vars, "ke-realizable?"):
            return "ke-realizable-viscous"
        if _rp_flag(rp_vars, "rng-ke-on?"):
            return "rng-ke"
        return "ke-standard-viscous"
    if _rp_flag(rp_vars, "rp-kw?"):
        if _rp_flag(rp_vars, "kw-sst-on?"):
            return "k-omega-sst"
        if _rp_flag(rp_vars, "kw-bsl-on?"):
            return "bsl-ke"
        return "kw-standard-viscous"
    if _rp_flag(rp_vars, "rp-les?"):
        return "les"
    return "laminar"


def _infer_zone_type(name: str) -> str:
    """Infer Fluent boundary zone type from surface name.

    Token-based: "asymmetric" is not symmetry, and a wall token wins
    over inlet/outlet ("inlet_wall" is a wall).
    """
    tokens = [t for t in re.split(r"[^a-z0-9]+", name.lower()) if t]
    token_set = set(tokens)
    if "wall" in token_set:
        return "wall"
    if "inlet" in token_set:
        return "velocity-inlet"
    if "outlet" in token_set:
        return "pressure-outlet"
    if token_set & {"sym", "symmetry"}:
        return "symmetry"
    if "interior" in token_set:
        return "interior"
    if "periodic" in token_set:
        return "periodic"
    if "farfield" in token_set or {"far", "field"} <= token_set:
        return "pressure-far-field"
    return "wall"


def _rp_number(rp_vars: dict, key: str, default: float) -> float:
    value = rp_vars.get(key, default)
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError(f"invalid Fluent RP variable {key}: {value!r}")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"invalid Fluent RP variable {key}: {value!r}")
    return result


# Fluent zone type → (zone_type_string, ZoneType)
_FLUENT_ZONE_TYPES: dict[int, str] = {
    0: "interior",
    1: "velocity-inlet",
    2: "pressure-inlet",
    3: "pressure-outlet",
    4: "wall",
    5: "symmetry",
    6: "periodic",
    7: "exterior",
    8: "internal",
    9: "mass-outflow",
    10: "pressure-far-field",
    11: "outlet-vent",
    12: "overset",
    13: "degenerate",
    14: "slip-wall",
}

# Section name → section ID
_FLUENT_SECTIONS: dict[int, str] = {
    1: "header",
    2: "nodes",
    3: "face_nodes",
    4: "faces",
    5: "cells",
    31: "boundary_zones",
    39: "materials",
    45: "cell_zone_conditions",
    48: "model_settings",
    64: "custom_functions",
}


class FluentAdapter(SolverAdapter):
    solver_name = "Fluent"
    format_name = "cas_dat"

    def __init__(self, rules: MappingRules | None = None) -> None:
        self.rules = rules or MappingRules.load_default()
        self.setup = CaseSetup(source=SourceInfo(solver="Fluent", format="cas_dat"))
        self._points: list[list[float]] = []
        self._face_nodes: list[list[int]] = []
        self._face_owner: list[int] = []
        self._face_neighbour: list[int] = []
        self._cell_nodes: list[list[int]] = []
        self._zones: list[dict] = []
        self._materials: list[dict] = []
        self._model_settings: list[str] = []

    def detect_source(self, case_path: str, info: SourceInfo) -> bool:
        p = Path(str(case_path))

        def claim_h5(h5: Path) -> bool:
            if not h5.is_file() or not _try_pyfluent():
                return False
            info.solver = "Fluent"
            info.format = "cas_h5"
            info.case_path = str(h5.parent)
            info.case_name = (
                h5.name[: -len(".cas.h5")]
                if h5.name.lower().endswith(".cas.h5")
                else h5.stem
            )
            info.version = "hdf5"
            return True

        lower_name = p.name.lower()
        if lower_name.endswith((".cas.h5", ".cas_h5")):
            return claim_h5(p)
        if p.is_dir():
            for h5 in sorted(p.glob("*.cas.h5")) + sorted(p.glob("*.cas_h5")):
                if claim_h5(h5):
                    return True
            cas_candidates = sorted(p.glob("*.cas")) + sorted(p.glob("*.CAS"))
            cas_file = cas_candidates[0] if cas_candidates else p / "case.cas"
        elif p.is_file() and p.suffix.lower() == ".cas":
            cas_file = p
        elif p.is_file() and p.suffix.lower() == ".dat":
            cas_file = p.with_suffix(".cas")
        elif p.suffix.lower() == ".cas":
            cas_file = p
        else:
            cas_file = p.with_suffix(".cas")
        if not cas_file.is_file():
            for h5 in (
                sorted(p.glob("*.cas.h5")) if p.is_dir() else [Path(str(p) + ".cas.h5")]
            ):
                if claim_h5(h5):
                    return True
            return False
        try:
            with cas_file.open("rb") as f:
                first = f.read(1024).decode(errors="replace")
        except OSError:
            return False
        stripped = first.lstrip()
        if stripped.startswith("(") and (
            '"COMPILED"' in first or re.match(r"\(\s*\d+\b", stripped)
        ):
            info.solver = "Fluent"
            info.format = "cas_dat"
            info.case_path = str(cas_file.parent)
            info.case_name = cas_file.stem
            info.version = "legacy_ascii"
            return True
        return False

    def convert(self, case_path: str | Path, result: ConversionResult) -> bool:
        base = Path(str(case_path))
        cas_file = base
        dat_file = base
        h5_file: Path | None = None

        if base.is_file():
            if base.name.lower().endswith((".cas.h5", ".cas_h5")):
                h5_file = base
                cas_file = base
            elif base.suffix.lower() == ".dat":
                cas_file = base.with_suffix(".cas")
                dat_file = base
            else:
                cas_file = base
                dat_file = base.with_suffix(".dat")
        elif base.is_dir():
            cas_candidates = sorted(base.glob("*.cas")) + sorted(base.glob("*.CAS"))
            h5_candidates = sorted(base.glob("*.cas.h5")) + sorted(
                base.glob("*.cas_h5")
            )
            if cas_candidates:
                cas_file = cas_candidates[0]
                # Pair the .dat with the chosen .cas stem, never an
                # arbitrary first .dat from another case.
                dat_file = cas_file.with_suffix(".dat")
            elif h5_candidates:
                h5_file = h5_candidates[0]
                cas_file = h5_file
                dat_file = base / "case.dat"
            else:
                cas_file = base / "case.cas"
                dat_file = base / "case.dat"
        else:
            cas_file = base.with_suffix(".cas")
            dat_file = base.with_suffix(".dat")
            h5_candidate = Path(str(base) + ".cas.h5")
            if not cas_file.exists() and h5_candidate.exists():
                h5_file = h5_candidate

        if h5_file is not None:
            mesh_ok = self.parse_cas_h5(str(h5_file))
            if not mesh_ok:
                result.gap_report.unsupported_blocking(
                    "mesh",
                    "fluent_cas_h5",
                    f"Cannot parse Fluent .cas.h5 file: {h5_file}",
                    "pyfluent CaseFile is available; see gap report for details",
                )
                return False
        else:
            try:
                mesh_ok = self.parse_cas(str(cas_file)) if cas_file.exists() else False
            except ValueError as exc:
                result.gap_report.unsupported_blocking(
                    "mesh",
                    "fluent_cas",
                    f"Cannot parse Fluent .cas file: {cas_file}: {exc}",
                    "Ensure the file is a legacy ASCII Fluent .cas (not binary .cas.h5)",
                )
                return False
            if not mesh_ok:
                result.gap_report.unsupported_blocking(
                    "mesh",
                    "fluent_cas",
                    f"Cannot parse Fluent .cas file: {cas_file}",
                    "Ensure the file is a legacy ASCII Fluent .cas (not binary .cas.h5)",
                )
                return False

        # Attempt results import — check for .dat.h5 alongside .cas.h5
        if h5_file is not None:
            stem = h5_file.name
            for suffix in (".cas.h5", ".cas_h5"):
                if stem.lower().endswith(suffix):
                    stem = stem[: -len(suffix)]
                    break
            h5_dat = h5_file.parent / f"{stem}.dat.h5"
            if h5_dat.exists():
                self.import_results(str(h5_dat), result)
            else:
                result.gap_report.unsupported_nonblocking(
                    "results",
                    "fluent_dat_h5",
                    "No .dat.h5 solution file found alongside .cas.h5",
                    "Copy the .dat.h5 file alongside the .cas.h5 for solution data import",
                )
        elif dat_file.exists():
            self.import_results(str(dat_file), result)

        result.source = self.setup.source
        result.setup = self.setup.model_copy(deep=True)

        # Build mesh dict — handle mixed cell types (tetra/hexa/prism/etc.)
        points_arr = (
            np.array(self._points, dtype=np.float64)
            if self._points
            else np.empty((0, 3))
        )
        cells: dict[str, np.ndarray] = {}
        if self._cell_nodes:
            type_map = {4: "tetra", 5: "pyramid", 6: "wedge", 8: "hexahedron"}
            by_type: dict[str, list[list[int]]] = {}
            skipped = 0
            for cell in self._cell_nodes:
                n = len(cell)
                key = type_map.get(n)
                if key:
                    by_type.setdefault(key, []).append(cell)
                else:
                    skipped += 1
            for key, cell_list in by_type.items():
                cells[key] = np.array(cell_list, dtype=np.int32)
            if skipped > 0:
                result.gap_report.approximated(
                    "mesh",
                    "polyhedral_cells",
                    f"Skipped {skipped} polyhedral/unknown cells",
                    "Use Fluent export to VTM or CGNS for polyhedral mesh support",
                )

        mesh = {"points": points_arr, "cells": cells, "cell_data": {}}

        if self._points:
            result.mesh = mesh
            result.setup.mesh_info.n_vertices = len(self._points)
            result.setup.mesh_info.n_cells = len(self._cell_nodes)
            result.setup.mesh_info.n_faces = len(self._face_nodes)
            result.setup.mesh_info.dimension = (
                3 if any(len(p) >= 3 for p in self._points) else 2
            )

        self._populate_gap_report(result.gap_report)
        return not result.gap_report.has_blocking()

    def parse_cas(self, cas_file: str) -> bool:
        text = Path(cas_file).read_text(errors="replace")
        sections = _parse_s_expressions(text)

        # A fresh parse replaces the previous case instead of
        # appending points/zones/materials/BCs to it.
        self._points = []
        self._face_nodes = []
        self._face_owner = []
        self._face_neighbour = []
        self._cell_nodes = []
        self._zones = []
        self._materials = []
        self._model_settings = []
        self.setup.materials = []
        self.setup.boundary_conditions = []

        def strict_int(token: str, what: str) -> int:
            if not re.fullmatch(r"[+-]?\d+", token):
                raise ValueError(f"invalid Fluent {what}: {token!r}")
            return int(token)

        def strict_float(token: str, what: str) -> float:
            if not re.fullmatch(
                r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?", token
            ):
                raise ValueError(f"invalid Fluent {what}: {token!r}")
            value = float(token.replace("D", "E").replace("d", "e"))
            if not math.isfinite(value):
                raise ValueError(f"invalid Fluent {what}: {token!r}")
            return value

        def node_ids(tokens: list[str], what: str) -> list[int]:
            # File ids are 1-based; 0 would become -1 and silently
            # wrap when indexing points downstream.
            ids = [strict_int(t, what) - 1 for t in tokens]
            if any(i < 0 for i in ids):
                raise ValueError(f"invalid Fluent {what}: {tokens}")
            if len(set(ids)) != len(ids):
                raise ValueError(f"degenerate Fluent {what}: {tokens}")
            return ids

        seen_sections: set[int] = set()
        for section_id, data_tokens in sections:
            if section_id in seen_sections:
                raise ValueError(f"duplicate Fluent section {section_id}")
            seen_sections.add(section_id)
            if section_id == 1:
                self.setup.source_metadata = {"header_tags": " ".join(data_tokens)}
            elif section_id == 2:
                if len(data_tokens) < 2:
                    raise ValueError("truncated Fluent node section header")
                n_nodes = strict_int(data_tokens[0], "node count")
                if n_nodes <= 0:
                    raise ValueError(f"invalid Fluent node count: {n_nodes}")
                coord_tokens = data_tokens[2:]
                if len(coord_tokens) != 3 * n_nodes:
                    # Truncated coordinates used to be padded with
                    # fabricated 0.0 values, extra ones ignored.
                    raise ValueError(
                        f"Fluent node section has {len(coord_tokens)} "
                        f"coordinates for {n_nodes} nodes"
                    )
                coords = [strict_float(t, "node coordinate") for t in coord_tokens]
                self._points = [coords[i * 3 : i * 3 + 3] for i in range(n_nodes)]
            elif section_id == 3:
                if len(data_tokens) < 2:
                    raise ValueError("truncated Fluent face-node section header")
                n_faces = strict_int(data_tokens[0], "face count")
                if n_faces < 0:
                    raise ValueError(f"invalid Fluent face count: {n_faces}")
                i = 2
                for _ in range(n_faces):
                    if i >= len(data_tokens):
                        raise ValueError("truncated Fluent face-node section")
                    n_fn = strict_int(data_tokens[i], "face-node record size")
                    i += 1
                    if n_fn < 2 or i + n_fn > len(data_tokens):
                        raise ValueError(
                            f"invalid Fluent face-node record size: {n_fn}"
                        )
                    self._face_nodes.append(
                        node_ids(data_tokens[i : i + n_fn], "face node id")
                    )
                    i += n_fn
                if i != len(data_tokens):
                    raise ValueError("extra tokens in Fluent face-node section")
            elif section_id == 4:
                if len(data_tokens) < 2:
                    raise ValueError("truncated Fluent face section header")
                n_faces = strict_int(data_tokens[0], "face count")
                if n_faces < 0:
                    raise ValueError(f"invalid Fluent face count: {n_faces}")
                i = 2
                for _ in range(n_faces):
                    if i >= len(data_tokens):
                        raise ValueError("truncated Fluent face section")
                    n_cells = strict_int(data_tokens[i], "face cell count")
                    i += 1
                    if n_cells not in (1, 2) or i + n_cells > len(data_tokens):
                        raise ValueError(f"invalid Fluent face cell count: {n_cells}")
                    owner = strict_int(data_tokens[i], "face owner") - 1
                    i += 1
                    if owner < 0:
                        raise ValueError("invalid Fluent face owner")
                    neighbour = -1
                    if n_cells == 2:
                        # Neighbour 0 in the file marks a boundary face.
                        neighbour = strict_int(data_tokens[i], "face neighbour") - 1
                        i += 1
                        if neighbour < -1 or neighbour == owner:
                            raise ValueError("invalid Fluent face neighbour")
                    self._face_owner.append(owner)
                    self._face_neighbour.append(neighbour)
                if i != len(data_tokens):
                    raise ValueError("extra tokens in Fluent face section")
            elif section_id == 5:
                if len(data_tokens) < 2:
                    raise ValueError("truncated Fluent cell section header")
                n_cells = strict_int(data_tokens[0], "cell count")
                if n_cells < 0:
                    raise ValueError(f"invalid Fluent cell count: {n_cells}")
                i = 2
                for _ in range(n_cells):
                    if i >= len(data_tokens):
                        raise ValueError("truncated Fluent cell section")
                    n_cn = strict_int(data_tokens[i], "cell-node record size")
                    i += 1
                    if n_cn < 3 or i + n_cn > len(data_tokens):
                        raise ValueError(
                            f"invalid Fluent cell-node record size: {n_cn}"
                        )
                    self._cell_nodes.append(
                        node_ids(data_tokens[i : i + n_cn], "cell node id")
                    )
                    i += n_cn
                if i != len(data_tokens):
                    raise ValueError("extra tokens in Fluent cell section")
            elif section_id in (31, 45):
                min_fields = 6 if section_id == 31 else 5
                if len(data_tokens) < 2:
                    raise ValueError("truncated Fluent zone header")
                n_zones = strict_int(data_tokens[0], "zone count")
                fields_per_zone = strict_int(data_tokens[1], "zone field count")
                if n_zones < 0 or fields_per_zone < min_fields:
                    raise ValueError(
                        f"invalid Fluent zone header: {n_zones} zones, "
                        f"{fields_per_zone} fields"
                    )
                if len(data_tokens) != 2 + n_zones * fields_per_zone:
                    raise ValueError("malformed Fluent zone section size")
                i = 2
                for _ in range(n_zones):
                    zone_id = strict_int(data_tokens[i], "zone id")
                    zone_name = data_tokens[i + 1].strip('"')
                    node_type = data_tokens[i + 2]
                    elem_type = data_tokens[i + 3].strip('"')
                    n_elems = strict_int(data_tokens[i + 4], "zone element count")
                    if zone_id <= 0 or not zone_name or n_elems < 0:
                        raise ValueError(
                            f"invalid Fluent zone record: {data_tokens[i : i + 5]}"
                        )
                    if any(z["zone_id"] == zone_id for z in self._zones):
                        raise ValueError(f"duplicate Fluent zone id: {zone_id}")
                    zone: dict = {
                        "zone_id": zone_id,
                        "name": zone_name,
                        "node_type": node_type,
                        "element_type": elem_type,
                        "n_elements": n_elems,
                        "zone_type": elem_type if section_id == 31 else "cell",
                    }
                    if section_id == 31:
                        zone["zone_type_id"] = strict_int(
                            data_tokens[i + 5], "zone type id"
                        )
                    self._zones.append(zone)
                    i += fields_per_zone
            elif section_id == 39:
                if len(data_tokens) < 2:
                    raise ValueError("truncated Fluent material section header")
                n_mats = strict_int(data_tokens[0], "material count")
                if n_mats < 0 or len(data_tokens) != 2 + 7 * n_mats:
                    raise ValueError("malformed Fluent material section size")
                i = 2
                for _ in range(n_mats):
                    mat_name = data_tokens[i].strip('"')
                    mat_type = data_tokens[i + 1].strip('"')
                    density, viscosity, cond, cp, mw = (
                        strict_float(data_tokens[i + k], "material property")
                        for k in range(2, 7)
                    )
                    if (
                        not mat_name
                        or not mat_type
                        or density <= 0
                        or viscosity < 0
                        or cond < 0
                        or cp <= 0
                        or mw <= 0
                    ):
                        raise ValueError(
                            f"invalid Fluent material properties for {mat_name!r}"
                        )
                    if any(m["name"] == mat_name for m in self._materials):
                        raise ValueError(f"duplicate Fluent material: {mat_name!r}")
                    i += 7
                    self._materials.append(
                        {
                            "name": mat_name,
                            "type": mat_type,
                            "density": density,
                            "viscosity": viscosity,
                            "conductivity": cond,
                            "cp": cp,
                            "mw": mw,
                        }
                    )
            elif section_id == 48:
                if len(data_tokens) < 2:
                    raise ValueError("truncated Fluent model-settings header")
                self._model_settings = list(data_tokens[2:])

        if not self._points:
            return False
        n_points = len(self._points)
        for what, records in (
            ("face", self._face_nodes),
            ("cell", self._cell_nodes),
        ):
            for record in records:
                if record and max(record) >= n_points:
                    raise ValueError(
                        f"Fluent {what} node id out of range "
                        f"({max(record)} >= {n_points} points): {record}"
                    )
        if (
            self._face_nodes
            and self._face_owner
            and (len(self._face_nodes) != len(self._face_owner))
        ):
            raise ValueError(
                "Fluent face-node and face sections disagree on face count"
            )
        n_cells = len(self._cell_nodes)
        for owner, neighbour in zip(self._face_owner, self._face_neighbour):
            if n_cells and (owner >= n_cells or neighbour >= n_cells):
                raise ValueError(
                    f"Fluent face owner/neighbour out of range: "
                    f"{owner}/{neighbour} for {n_cells} cells"
                )

        self.setup.source.solver = "Fluent"
        self.setup.source.format = "cas_dat"
        self.setup.source.case_path = cas_file
        self.setup.source.case_name = Path(cas_file).stem
        self.setup.source.version = "legacy_ascii"

        for mat in self._materials:
            self.setup.materials.append(
                MaterialSpec(
                    name=mat["name"],
                    density=mat["density"],
                    dynamic_viscosity=mat["viscosity"],
                    thermal_conductivity=mat["conductivity"],
                    specific_heat=mat["cp"],
                    molecular_weight=mat["mw"],
                    eos_model="ideal_gas" if mat["type"] == "constant" else "real_gas",
                )
            )

        for zone in self._zones:
            if zone.get("node_type") == "face":
                bc = BoundarySpec(
                    patch_name=zone["name"],
                    source_zone_name=zone["name"],
                    source_type_name=zone.get("zone_type", "unknown"),
                )
                mapped = self.rules.map_boundary_type(zone.get("zone_type", ""))
                bc.type = mapped
                bc.value_type = self.rules.map_bc_value_type(zone.get("zone_type", ""))
                self.setup.boundary_conditions.append(bc)

        _parse_model_settings(self._model_settings, self.setup, self.rules)

        self.setup.mesh_info.n_vertices = len(self._points)
        self.setup.mesh_info.n_cells = len(self._cell_nodes)
        self.setup.mesh_info.n_faces = len(self._face_nodes)
        self.setup.mesh_info.dimension = 3

        return True

    def parse_cas_h5(self, cas_h5_file: str) -> bool:
        """Parse Fluent HDF5 case file (.cas.h5) using pyfluent CaseFile.

        .. warning::
            Surface / metadata import only — see module docstring.

            The CaseFile reader does NOT provide volumetric (3-D cell)
            connectivity.  This method imports surface vertices (shared
            nodes) and per-surface face-node connectivity, but does NOT
            fabricate volume cells.  ``self._cell_nodes`` is left empty.
        """
        if not _try_pyfluent():
            self.setup.source.version = "pyfluent_not_available"
            return False

        try:
            from ansys.fluent.core.filereader.case_file import CaseFile
        except ImportError:
            return False

        try:
            reader = CaseFile(case_file_name=cas_h5_file)
        except Exception as e:  # noqa: BLE001 - pyfluent robustness (gap report)
            self.setup.source.version = f"pyfluent_error: {e}"
            return False

        # Reset state so a second parse cannot append to the first.
        self._points = []
        self._face_nodes = []
        self._face_owner = []
        self._face_neighbour = []
        self._cell_nodes = []
        self._zones = []
        self._materials = []
        self.setup.materials = []
        self.setup.boundary_conditions = []
        try:
            mesh = reader.get_mesh()
            surface_ids = list(mesh.get_surface_ids())
            surface_names = list(mesh.get_surface_names())
            if len(surface_names) != len(surface_ids):
                raise ValueError("surface id/name count mismatch")
            dim = reader.num_dimensions()
            if dim not in (2, 3):
                raise ValueError(f"invalid Fluent dimension: {dim!r}")

            # Deduplicate shared vertices across surfaces, remembering
            # each surface's local index -> global index mapping:
            # face connectivity refers to the surface-local ordering,
            # so storing it verbatim against the deduplicated points
            # pointed at the wrong vertices.
            seen: dict[tuple[float, ...], int] = {}
            local_to_global: list[list[int]] = []
            for sid in surface_ids:
                v = mesh.get_vertices(int(sid))
                pts = np.asarray(v, dtype=np.float64).reshape(-1, dim)
                if not np.all(np.isfinite(pts)):
                    raise ValueError("non-finite Fluent surface vertex")
                mapping: list[int] = []
                for point in pts:
                    key = tuple(float(c) for c in point)
                    if key not in seen:
                        seen[key] = len(self._points)
                        pt_3d = [key[0], key[1], key[2] if dim == 3 else 0.0]
                        self._points.append(pt_3d)
                    mapping.append(seen[key])
                local_to_global.append(mapping)

            if not self._points:
                return False

            for idx, sid in enumerate(surface_ids):
                sid_int = int(sid)
                name = surface_names[idx]
                if not isinstance(name, str) or not name:
                    raise ValueError(f"invalid Fluent surface name: {name!r}")
                face_conn = list(mesh.get_connectivity(sid_int))
                mapping = local_to_global[idx]
                n_faces = 0
                j = 0
                while j < len(face_conn):
                    n_fn = int(face_conn[j])
                    j += 1
                    if n_fn < 2 or j + n_fn > len(face_conn):
                        raise ValueError(f"invalid Fluent surface face size: {n_fn}")
                    # pyfluent connectivity is 0-based surface-local
                    # (verified on mixing_elbow.cas.h5: max index is
                    # n_surface_points - 1 on every surface).
                    local_ids = [int(face_conn[j + k]) for k in range(n_fn)]
                    j += n_fn
                    if any(i < 0 or i >= len(mapping) for i in local_ids):
                        raise ValueError(
                            f"Fluent surface face node out of range: {local_ids}"
                        )
                    global_ids = [mapping[i] for i in local_ids]
                    if len(set(global_ids)) != len(global_ids):
                        raise ValueError(f"degenerate Fluent surface face: {local_ids}")
                    self._face_nodes.append(global_ids)
                    n_faces += 1
                self._zones.append(
                    {
                        "zone_id": sid_int,
                        "name": name,
                        "node_type": "face",
                        "element_type": name,
                        "n_elements": n_faces,
                        "zone_type": _infer_zone_type(name),
                        "zone_type_id": 4,
                    }
                )

            self.setup.source.solver = "Fluent"
            self.setup.source.format = "cas_h5"
            self.setup.source.case_path = cas_h5_file
            self.setup.source.case_name = Path(cas_h5_file).stem.replace(".cas", "")
            self.setup.source.version = "hdf5"
            self.setup.source_metadata = {
                "precision": str(reader.precision()),
                "num_dimensions": str(reader.num_dimensions()),
                "iter_count": str(reader.iter_count()),
            }

            rp_vars = reader.rp_vars()
            turb_model = _infer_turbulence_model(rp_vars)
            mapped = self.rules.map_turbulence(turb_model)
            self.setup.turbulence_model = mapped if mapped else turb_model

            if _rp_flag(rp_vars, "pseudo-transient-formulation?"):
                self.setup.transient = True
                self.setup.solver_mode = "transient"
            else:
                self.setup.transient = False
                self.setup.solver_mode = "steady"

            _parse_rp_materials(rp_vars, self.setup)
            _extract_cas_h5_reference_values(rp_vars, self.setup)
            _parse_rp_boundary_conditions(rp_vars, self.setup, self._zones, self.rules)
        except Exception as e:  # noqa: BLE001 - pyfluent robustness (gap report)
            self.setup.source.version = f"pyfluent_error: {e}"
            return False

        self.setup.mesh_info.n_vertices = len(self._points)
        self.setup.mesh_info.n_cells = len(self._cell_nodes)
        self.setup.mesh_info.n_faces = sum(z.get("n_elements", 0) for z in self._zones)
        self.setup.mesh_info.dimension = dim
        return True

    def import_results(self, dat_file: str, result: ConversionResult) -> bool:
        """Import Fluent .dat.h5 solution data via pyfluent FileSession (no license needed)."""
        if not str(dat_file).lower().endswith(".dat.h5"):
            result.gap_report.unsupported_nonblocking(
                "results",
                "fluent_dat",
                f"Legacy ASCII .dat results are not parsed natively: {dat_file}",
                "Export results as .dat.h5, .cgns, .vtk, or .plt via Fluent File \u2192 Export",
            )
            return False
        if not _try_pyfluent():
            result.gap_report.unsupported_nonblocking(
                "results",
                "fluent_dat_h5",
                "pyfluent not installed; cannot read .dat.h5 solution data",
                "Install ansys-fluent-core for offline result import",
            )
            return False

        try:
            from ansys.fluent.core.file_session import FileSession
            from ansys.fluent.core.filereader.data_file import DataFile  # noqa: F401
        except ImportError:
            return False

        try:
            session = FileSession()
            case_file = self.setup.source.case_path
            session.read_case(case_file)
            session.read_data(dat_file)
        except Exception as e:  # noqa: BLE001 - pyfluent robustness (gap report)
            result.gap_report.unsupported_nonblocking(
                "results",
                "fluent_dat_h5",
                f"Cannot read Fluent .dat.h5 file: {e}",
                "Ensure both .cas.h5 and .dat.h5 are from the same case",
            )
            return False

        # Extract available scalar and vector fields info
        field_data = session.fields.field_data
        scalar_fields = field_data.scalar_fields()
        vector_fields = field_data.vector_fields()

        result.available_fields = {
            "scalar": list(scalar_fields.keys()),
            "vector": list(vector_fields.keys()),
        }
        result.field_data_source = str(dat_file)
        result.gap_report.supported(
            "results",
            "fluent_dat_h5",
            f"Extracted {len(scalar_fields)} scalar and {len(vector_fields)} vector fields via pyfluent FileSession",
        )

        # Map Fluent variable names to CFDX field names
        # Scalar fields (cell-centered)
        scalar_field_map = {
            "SV_P": ("pressure", "Pa"),
            "SV_T": ("temperature", "K"),
            "SV_DENSITY": ("density", "kg/m3"),
            "SV_H": ("enthalpy", "J/kg"),
            "SV_K": ("turbulent_kinetic_energy", "m2/s2"),
            "SV_O": ("turbulent_dissipation_rate", "m2/s3"),
            "SV_EPS": ("turbulent_dissipation_rate", "m2/s3"),
            "SV_NUT": ("turbulent_viscosity", "Pa*s"),
            "SV_VISCOUS_MU": ("dynamic_viscosity", "Pa*s"),
        }

        # Vector fields (cell-centered) - Fluent stores as separate components
        vector_field_map = {
            ("SV_U", "SV_V", "SV_W"): ("velocity", "m/s"),
        }

        # Get phases from data file
        phases = session._data_file.get_phases()
        if not phases:
            result.gap_report.unsupported_nonblocking(
                "results",
                "no_phases",
                "No phases found in .dat.h5 file",
                "Check that the data file contains solution data",
            )
            return False

        # Use first phase (phase-1 for single-phase)
        phase_name = phases[0]

        # Import scalar cell fields
        try:
            cell_variables = session._data_file.get_cell_variables(phase_name)
        except Exception as e:  # noqa: BLE001 - pyfluent robustness (gap report)
            result.gap_report.unsupported_nonblocking(
                "results",
                "cell_variables",
                f"Cannot get cell variables: {e}",
                "Data file may not contain cell-centered solution data",
            )
            cell_variables = []

        # Access the raw HDF5 field data structure for cells
        # Structure: _field_data[phase_name]["cells"][field_name] -> h5py Dataset
        field_data_cells = session._data_file._field_data.get(phase_name, {}).get(
            "cells", {}
        )

        for fluent_name, (cfdx_name, units) in scalar_field_map.items():
            if fluent_name in cell_variables:
                try:
                    # Get the HDF5 dataset for this field
                    field_dataset = field_data_cells.get(fluent_name)
                    if field_dataset is not None:
                        # Read all cell data (cell-centered, no surface slicing needed)
                        data = field_dataset[:]
                        if data.size > 0:
                            result.scalar_fields.append(
                                (cfdx_name, np.asarray(data, dtype=np.float64))
                            )
                            result.gap_report.supported(
                                "results",
                                cfdx_name,
                                f"Imported cell field '{fluent_name}' -> '{cfdx_name}' [{units}], {data.size} cells",
                            )
                except Exception as e:  # noqa: BLE001 - pyfluent robustness (gap report)
                    result.gap_report.approximated(
                        "results",
                        cfdx_name,
                        f"Failed to import cell field '{fluent_name}': {e}",
                        "Field data may be corrupted or in unexpected format",
                    )

        # Import vector cell fields (velocity from SV_U, SV_V, SV_W)
        for (fluent_u, fluent_v, fluent_w), (
            cfdx_name,
            units,
        ) in vector_field_map.items():
            if all(f in cell_variables for f in (fluent_u, fluent_v, fluent_w)):
                try:
                    u_data = field_data_cells.get(fluent_u)
                    v_data = field_data_cells.get(fluent_v)
                    w_data = field_data_cells.get(fluent_w)
                    if u_data is not None and v_data is not None and w_data is not None:
                        u_arr = u_data[:]
                        v_arr = v_data[:]
                        w_arr = w_data[:]
                        if u_arr.size == v_arr.size == w_arr.size and u_arr.size > 0:
                            # Combine into (N, 3) array
                            vec_data = np.column_stack([u_arr, v_arr, w_arr]).astype(
                                np.float64
                            )
                            result.vec_fields.append((cfdx_name, vec_data))
                            result.gap_report.supported(
                                "results",
                                cfdx_name,
                                f"Imported cell vector field '{fluent_u}/{fluent_v}/{fluent_w}' -> '{cfdx_name}' [{units}], {u_arr.size} cells",
                            )
                except Exception as e:  # noqa: BLE001 - pyfluent robustness (gap report)
                    result.gap_report.approximated(
                        "results",
                        cfdx_name,
                        f"Failed to import cell vector field '{fluent_u}/{fluent_v}/{fluent_w}': {e}",
                        "Vector component data may be corrupted or mismatched",
                    )

        # Also import face/surface fields if needed (boundary data)
        # This can be extended later using session.fields.field_data.get_scalar_field_data()

        return True

    def _populate_gap_report(self, gap: GapAnalysis) -> None:
        source_version = self.setup.source.version

        if source_version == "legacy_ascii" or source_version == "cas_dat":
            self._populate_gap_report_legacy(gap)
        elif source_version == "hdf5" or source_version == "cas_h5":
            self._populate_gap_report_hdf5(gap)
        else:
            gap.unsupported_blocking(
                "mesh",
                "unknown",
                f"Unknown source version: {source_version}",
                "Use a valid Fluent case file or install pyfluent for .cas.h5 support",
            )

    def _populate_gap_report_legacy(self, gap: GapAnalysis) -> None:
        gap.supported("mesh", "nodes", f"Parsed {len(self._points)} vertices from .cas")
        gap.supported(
            "mesh",
            "face_nodes",
            f"Parsed {len(self._face_nodes)} face-node connectivities from .cas",
        )
        gap.supported(
            "mesh",
            "cells",
            f"Parsed {len(self._cell_nodes)} cells from .cas",
        )

        for zone in self._zones:
            gap.supported(
                "boundary_zone",
                zone.get("name", "?"),
                f"Detected zone '{zone.get('name', '?')}' type={zone.get('zone_type', 'unknown')}",
            )

        for mat in self._materials:
            gap.supported(
                "material",
                mat["name"],
                f"Parsed material '{mat['name']}' (ρ={mat['density']}, μ={mat['viscosity']})",
            )

        for bc in self.setup.boundary_conditions:
            gap.supported(
                "boundary_condition",
                bc.patch_name,
                f"Mapped Fluent zone '{bc.source_zone_name}' to {bc.type.value}",
            )

        gap.unsupported_nonblocking(
            "features",
            "binary_cas",
            "Binary .cas.h5 format not supported (only legacy ASCII .cas)",
            "Export as legacy ASCII: File → Export → Case...",
        )
        gap.unsupported_nonblocking(
            "features",
            "dpm",
            "Discrete Phase Model (DPM) particles not supported",
            "Use single-phase flow for CFDX conversion",
        )
        gap.unsupported_nonblocking(
            "features",
            "udfs",
            "UDFs and custom field functions not supported",
            "Pre-compute and export field values via Fluent surface or volume monitor",
        )
        gap.unsupported_nonblocking(
            "features",
            "multiphase",
            "Multiphase models (VOF/Mixture/Eulerian) not supported",
            "Use single-phase configuration for CFDX conversion",
        )
        gap.unsupported_nonblocking(
            "features",
            "sliding_mesh",
            "Sliding mesh and dynamic mesh not supported",
            "Use steady-state or static mesh for CFDX conversion",
        )
        gap.unsupported_nonblocking(
            "features",
            "results",
            "Fluent .dat results import requires meshio or neutral export; not parsed natively",
            "Export results as .cgns, .vtk, or .plt via Fluent File → Export",
        )

    def _populate_gap_report_hdf5(self, gap: GapAnalysis) -> None:
        gap.supported(
            "mesh",
            "nodes",
            f"Parsed {len(self._points)} vertices from .cas.h5 via pyfluent CaseFile",
        )
        gap.unsupported_blocking(
            "mesh",
            "volume_topology",
            f"No volumetric cell connectivity available from .cas.h5 "
            f"(extracted {len(self._cell_nodes)} volume cells, {len(self._face_nodes)} surface faces only)",
            "For volumetric mesh import, use the legacy ASCII .cas reader (parse_cas) "
            "or export the mesh to CGNS/VTK from Fluent",
        )
        for zone in self._zones:
            gap.supported(
                "boundary_zone",
                zone.get("name", "?"),
                f"Detected zone '{zone.get('name', '?')}' type={zone.get('zone_type', 'unknown')}",
            )
        for mat in self.setup.materials:
            gap.supported(
                "material",
                mat.name,
                f"Parsed material '{mat.name}' (ρ={mat.density}, μ={mat.dynamic_viscosity})",
            )
        for bc in self.setup.boundary_conditions:
            gap.supported(
                "boundary_condition",
                bc.patch_name,
                f"Mapped Fluent zone '{bc.source_zone_name}' to {bc.type.value}",
            )
        gap.supported(
            "mesh",
            "pyfluent_reader",
            "pyfluent CaseFile reader provided offline access to HDF5 mesh data",
        )
        gap.supported(
            "physics",
            "turbulence",
            f"Inferred turbulence model: {self.setup.turbulence_model}",
        )
        gap.supported(
            "physics",
            "reference_values",
            "Extracted reference length, density, velocity, temperature, pressure",
        )
        gap.approximated(
            "features",
            "dpm",
            "Discrete Phase Model (DPM) particles not extracted from .cas.h5 (CaseFile mesh-only reader)",
            "Export DPM data separately via Fluent surface monitors or .cgns/.vtk export",
        )
        gap.approximated(
            "features",
            "udfs",
            "UDFs and custom field functions not available via CaseFile (mesh-only reader)",
            "Pre-compute and export field values via Fluent surface or volume monitor",
        )
        gap.unsupported_nonblocking(
            "features",
            "solution_data",
            "CaseFile reader provides mesh only; no .dat.h5 solution data extracted",
            "Use FileSession or export results as .cgns, .vtk, or .plt via Fluent File → Export",
        )
        gap.unsupported_nonblocking(
            "features",
            "multiphase",
            "Multiphase models (VOF/Mixture/Eulerian) not supported via CaseFile",
            "Use single-phase configuration for CFDX conversion",
        )
        gap.unsupported_nonblocking(
            "features",
            "sliding_mesh",
            "Sliding mesh and dynamic mesh not supported via CaseFile",
            "Use steady-state or static mesh for CFDX conversion",
        )
        gap.unsupported_nonblocking(
            "features",
            "results",
            "Fluent .dat.h5 results import requires FileSession (license needed); not parsed natively",
            "Export results as .cgns, .vtk, or .plt via Fluent File → Export",
        )


def _parse_s_expressions(text: str) -> list[tuple[int, list[str]]]:
    """Parse top-level S-expressions from Fluent .cas ASCII text.

    Returns a list of (section_id, [tokens]).
    Each section: `(id n_values tok1 tok2 ... )`
    Tokens are split on whitespace; string literals in double quotes are kept
    as single tokens.  Unbalanced parentheses, unterminated strings and
    non-numeric section ids raise ValueError instead of silently
    dropping the section.
    """
    sections: list[tuple[int, list[str]]] = []
    i = 0
    n = len(text)

    while i < n:
        c = text[i]
        if c in (" ", "\t", "\n", "\r"):
            i += 1
            continue
        if c == ")":
            raise ValueError("unbalanced Fluent S-expression: stray ')'")
        if c != "(":
            raise ValueError(
                f"unexpected text outside Fluent section: {text[i : i + 20]!r}"
            )
        depth = 1
        i += 1
        tokens: list[str] = []
        while i < n and depth > 0:
            c = text[i]
            if c == "(":
                depth += 1
                i += 1
            elif c == ")":
                depth -= 1
                i += 1
            elif c == '"':
                j = i + 1
                chars: list[str] = []
                while j < n and text[j] != '"':
                    if text[j] == "\\" and j + 1 < n:
                        chars.append(text[j + 1])
                        j += 2
                    else:
                        chars.append(text[j])
                        j += 1
                if j >= n:
                    raise ValueError("unterminated string in Fluent section")
                tokens.append('"' + "".join(chars) + '"')
                i = j + 1
            elif c in (" ", "\t", "\n", "\r"):
                i += 1
            else:
                j = i
                while j < n and text[j] not in '()\t\n\r" ':
                    j += 1
                tokens.append(text[i:j])
                i = j
        if depth != 0:
            raise ValueError("unbalanced Fluent S-expression: missing ')'")
        if not tokens or not re.fullmatch(r"[+-]?\d+", tokens[0]):
            raise ValueError(f"invalid Fluent section id: {tokens[:1]}")
        sections.append((int(tokens[0]), tokens[1:]))
    return sections


_MODEL_FLAG_KEYS = {
    "ke-realizable-viscous",
    "ke-standard-viscous",
    "kw-viscous",
    "mixing-length",
    "transition-to-turbulence",
    "simple",
}


def _parse_model_settings(
    settings: list[str], setup: CaseSetup, rules: MappingRules
) -> None:
    """Parse model settings tokens from Fluent section 48.

    Flag keys (turbulence model names, SIMPLE) carry no value and
    consume one token; treating them as key-value pairs shifted every
    following setting.  Numeric values must be finite and in range.
    """
    i = 0
    while i < len(settings):
        key = settings[i].lower()
        if key in _MODEL_FLAG_KEYS:
            if key == "simple":
                setup.numerics.coupled_solver = "SIMPLE"
            else:
                mapped = rules.map_turbulence(key)
                setup.turbulence_model = mapped if mapped else key
            i += 1
            continue
        if i + 1 >= len(settings):
            break
        val = settings[i + 1]
        i += 2
        if key == "transient-formulation":
            setup.solver_mode = val
            setup.transient = not val.lower().startswith("steady")
        elif key in ("time-step", "end-time", "number-of-time-steps"):
            if not re.fullmatch(
                r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?", val
            ):
                raise ValueError(f"invalid Fluent model setting {key}: {val!r}")
            number = float(val.replace("D", "E").replace("d", "e"))
            if not math.isfinite(number):
                raise ValueError(f"invalid Fluent model setting {key}: {val!r}")
            if key == "time-step":
                if number <= 0:
                    raise ValueError(f"invalid Fluent time-step: {val!r}")
                setup.time_step = number
            elif key == "end-time":
                if number < 0:
                    raise ValueError(f"invalid Fluent end-time: {val!r}")
                setup.end_time = number
            else:
                if number < 0 or not number.is_integer():
                    raise ValueError(f"invalid Fluent number-of-time-steps: {val!r}")
                setup.max_time_steps = int(number)


def _parse_rp_materials(rp_vars: dict, setup: CaseSetup) -> None:
    """Extract materials from Fluent RP variables (materials key)."""
    materials_raw = rp_vars.get("materials")
    if not materials_raw or not isinstance(materials_raw, list):
        return

    for entry in materials_raw:
        if not isinstance(entry, list) or len(entry) < 2:
            continue
        name = str(entry[0])
        mat_type = str(entry[1])

        if not name or any(m.name == name for m in setup.materials):
            continue
        mat = MaterialSpec(name=name)
        # MaterialSpec defaults are 0.0 = unspecified (e.g. a solid has no
        # viscosity/molecular weight), so only properties actually present
        # in the file are range-checked; an explicit non-positive density,
        # specific heat or molecular weight is still rejected.
        provided: dict[str, float] = {}
        for prop in entry[2:]:
            if isinstance(prop, (list, tuple)) and len(prop) >= 2:
                pname = str(prop[0])
                if isinstance(prop[1], tuple) and len(prop[1]) == 2:
                    model, value = prop[1]
                    if (
                        model == "constant"
                        and isinstance(value, (int, float))
                        and not isinstance(value, bool)
                        and math.isfinite(float(value))
                    ):
                        if pname == "density":
                            mat.density = float(value)
                        elif pname == "viscosity":
                            mat.dynamic_viscosity = float(value)
                        elif pname == "thermal-conductivity":
                            mat.thermal_conductivity = float(value)
                        elif pname == "specific-heat":
                            mat.specific_heat = float(value)
                        elif pname == "molecular-weight":
                            mat.molecular_weight = float(value)
                        else:
                            continue
                        provided[pname] = float(value)
        if (
            provided.get("density", 1.0) <= 0
            or provided.get("viscosity", 0.0) < 0
            or provided.get("thermal-conductivity", 0.0) < 0
            or provided.get("specific-heat", 1.0) <= 0
            or provided.get("molecular-weight", 1.0) <= 0
        ):
            raise ValueError(f"invalid Fluent RP material properties for {name!r}")
        mat.eos_model = "ideal_gas" if mat_type == "fluid" else "solid"
        setup.materials.append(mat)


def _parse_rp_boundary_conditions(
    rp_vars: dict,
    setup: CaseSetup,
    zones: list[dict],
    rules: MappingRules | None = None,
) -> None:
    rules = rules or MappingRules.load_default()
    """Extract boundary condition info from RP variables and zones."""
    for zone in zones:
        bc = BoundarySpec(
            patch_name=zone.get("name", ""),
            source_zone_name=zone.get("name", ""),
            source_type_name=zone.get("zone_type", ""),
        )
        bc.type = rules.map_boundary_type(zone.get("zone_type", ""))
        bc.value_type = rules.map_bc_value_type(zone.get("zone_type", ""))
        setup.boundary_conditions.append(bc)


def _extract_cas_h5_reference_values(rp_vars: dict, setup: CaseSetup) -> None:
    """Extract reference values, gravity, and solver settings from RP vars."""
    if not isinstance(rp_vars, dict):
        raise TypeError("Fluent RP variables must be a dict")
    setup.ref_length = _rp_number(rp_vars, "reference-length", 1.0)
    setup.ref_density = _rp_number(rp_vars, "reference-density", 1.0)
    setup.ref_velocity = _rp_number(rp_vars, "reference-velocity", 1.0)
    setup.ref_temperature = _rp_number(rp_vars, "reference-temperature", 293.15)
    setup.ref_pressure = _rp_number(rp_vars, "reference-pressure", 101325.0)
    # reference-pressure is a nondimensionalisation reference, not the
    # operating pressure: Fluent stores 0 for absolute-pressure
    # formulations (mixing_elbow.cas.h5, VMFL002), so 0 is legitimate.
    if (
        setup.ref_length <= 0
        or setup.ref_density <= 0
        or setup.ref_velocity < 0
        or setup.ref_temperature <= 0
        or setup.ref_pressure < 0
    ):
        raise ValueError("invalid Fluent reference values")

    if _rp_flag(rp_vars, "gravity?"):
        gx = _rp_number(rp_vars, "gravity/x", 0.0)
        gy = _rp_number(rp_vars, "gravity/y", 0.0)
        gz = _rp_number(rp_vars, "gravity/z", 0.0)
        setup.gravity_vector = f"{gx:.17g} {gy:.17g} {gz:.17g}"
    else:
        setup.gravity_vector = "0 0 0"

    setup.energy_model = "energy" if _rp_flag(rp_vars, "energy?") else "isothermal"

    if rp_vars.get("pressure/relax") is not None:
        relax = _rp_number(rp_vars, "pressure/relax", 0.3)
        if not 0.0 < relax <= 1.0:
            raise ValueError(f"invalid Fluent pressure/relax: {relax}")
        setup.numerics.under_relaxation_pressure = relax

    if rp_vars.get("piso/scheme") is not None or _rp_flag(rp_vars, "piso/coupling?"):
        setup.numerics.coupled_solver = "PISO"
    elif rp_vars.get("simplec/skew-iter") is not None:
        setup.numerics.coupled_solver = "SIMPLEC"
