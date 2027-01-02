"""Generate an auditable CFDX HDF5 *debug* backward-facing step mesh.

A single-layer hex extrusion with EMPTY span planes and explicit step/no-slip
patches. This is for production SST integration and wall-shear debugging, not
a Driver-Seegmiller validation mesh: the NASA reference requires measured
inlet boundary layer, documented farfield geometry, wall y+, and 3-grid
convergence. No synthetic empirical observations are produced.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import stat
import sys
import unicodedata
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src/cfdx/python"))

import h5py
import numpy as np
from cfdx.io.schema import (
    BCType,
    BCValueType,
    BoundarySpec,
    CaseSetup,
    InitialCondition,
    MaterialSpec,
    NumericalSelection,
    NumericalSelectionConfig,
    SourceInfo,
    SSTScalarBoundarySpec,
    SSTScalarBoundaryType,
)

FNV_OFFSET = 1469598103934665603
FNV_PRIME = 1099511628211
PATCH_TYPES = {
    "inlet": 1,
    "outlet": 2,
    "upstream_wall": 0,
    "step_wall": 0,
    "downstream_wall": 0,
    "top": 0,
    "front": 6,
    "back": 6,
}

# Fail-closed bounds, aligned with the hardened TH family: exact types only,
# bounded clean text, descriptor snapshots, and outputs that are created
# exclusively (an existing case file is evidence, never a scratch file).
MAX_PATH_CHARS = 4096
MAX_NAME_CHARS = 256
MAX_RAW_SETTING_CHARS = 8192
MAX_SETUP_JSON_BYTES = 16 << 20
MAX_SETUP_NODES = 200_000
MAX_SELECTION_ENTRIES = 1024
MAX_RAW_SETTINGS = 4096
MAX_REFERENCE_BYTES = 2 << 30
_HASH_RE = re.compile(r"[0-9a-f]{16}")
_COUNT_RE = re.compile(r"0|[1-9][0-9]{0,19}")


def _is_clean_text(value: object, max_chars: int) -> bool:
    return (
        type(value) is str
        and bool(value)
        and len(value) <= max_chars
        and value == value.strip()
        and not any(
            unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
            for char in value
        )
    )


def _exact_int(value: object) -> int | None:
    return value if type(value) is int else None


def _finite_float(value: object) -> float | None:
    if type(value) not in (int, float):
        return None
    try:
        result = float(value)
    except OverflowError:
        return None
    return result if math.isfinite(result) else None


def _path_text(value: object, label: str) -> str:
    try:
        resolved = os.fspath(value)  # type: ignore[arg-type]
    except TypeError as exc:
        raise ValueError(f"{label}: invalid path") from exc
    if not _is_clean_text(resolved, MAX_PATH_CHARS):
        raise ValueError(f"{label}: invalid path")
    return resolved


def _create_output(path_text: str):
    """Create a brand-new output file; never overwrite or follow a symlink."""
    parent = os.path.dirname(path_text)
    if parent:
        try:
            os.makedirs(parent, exist_ok=True)
        except OSError as exc:
            raise ValueError("output directory cannot be created") from exc
    try:
        descriptor = os.open(
            path_text,
            os.O_RDWR | os.O_CREAT | os.O_EXCL | os.O_NONBLOCK,
            0o644,
        )
    except FileExistsError as exc:
        raise FileExistsError(
            "output already exists; refusing to overwrite BFS case evidence"
        ) from exc
    except OSError as exc:
        raise ValueError("output cannot be created") from exc
    return os.fdopen(descriptor, "w+b")


def _discard_created(path_text: str, stream) -> None:
    """Remove a partial output we created, only if it is still that file."""
    try:
        created = os.fstat(stream.fileno())
        current = os.stat(path_text)
        if (created.st_dev, created.st_ino) == (current.st_dev, current.st_ino):
            os.unlink(path_text)
    except OSError:
        pass


def fnv(hash_value: int, array: np.ndarray) -> int:
    for byte in np.ascontiguousarray(array).tobytes():
        hash_value = ((hash_value ^ byte) * FNV_PRIME) & ((1 << 64) - 1)
    return hash_value


def make_mesh(
    n_up: int,
    n_down: int,
    ny: int,
    step_cells: int,
    height: float = 0.0127,
    wall_stretch: float = 0.0,
) -> dict:
    checked_height = _finite_float(height)
    checked_stretch = _finite_float(wall_stretch)
    if (
        _exact_int(n_up) is None
        or _exact_int(n_down) is None
        or _exact_int(ny) is None
        or _exact_int(step_cells) is None
        or checked_height is None
        or checked_stretch is None
        or not (
            2 <= n_up <= 500
            and 4 <= n_down <= 1500
            and 4 <= ny <= 500
            and 1 <= step_cells < ny // 2
            and checked_height > 0
            # The channel spans x in [-6h, 40h], y in [0, 8h]: those extents
            # must stay representable, not overflow to inf/nan coordinates.
            and math.isfinite(40.0 * checked_height)
            and 0 <= checked_stretch <= 5.0
        )
    ):
        raise ValueError("invalid step resolution or wall stretching")
    height = checked_height
    wall_stretch = checked_stretch
    if wall_stretch and min(step_cells, ny - step_cells) < 3:
        raise ValueError("wall stretching requires at least 3 cells in each y segment")
    xs = np.concatenate(
        (
            np.linspace(-6 * height, 0, n_up + 1),
            np.linspace(0, 40 * height, n_down + 1)[1:],
        )
    )

    # Two-sided tanh grading keeps the exact step grid line, while targeting
    # y=0, y=h (including the upstream wall) and the opposite wall y=8h.
    # This is a *debug* grid improvement; y+ must still be checked with CFDX.
    def cluster(steps: int) -> np.ndarray:
        s = np.linspace(0.0, 1.0, steps + 1)
        if not wall_stretch:
            return s
        return 0.5 * (1 + np.tanh(wall_stretch * (2 * s - 1)) / np.tanh(wall_stretch))

    low = height * cluster(step_cells)
    high = height + 7 * height * cluster(ny - step_cells)
    ys = np.concatenate((low, high[1:]))
    if not (np.all(np.isfinite(xs)) and np.all(np.isfinite(ys))):
        raise ValueError("invalid step resolution or wall stretching")
    if np.min(np.diff(ys)) <= 1e-12 * height:
        raise ValueError("wall stretching produces degenerate y cells")
    nx = n_up + n_down
    points = np.empty(((nx + 1) * (ny + 1) * 2, 3), dtype=np.float64)

    def pid(i, j, k):
        return (j * (nx + 1) + i) * 2 + k

    for j, y in enumerate(ys):
        for i, x in enumerate(xs):
            points[pid(i, j, 0)] = (x, y, 0.0)
            points[pid(i, j, 1)] = (x, y, height)
    faces: list[list[int]] = []
    owners: list[int] = []
    neighbours: list[int] = []
    cell_faces: list[list[int]] = []
    fmap: dict[tuple[int, ...], int] = {}

    def add_face(verts, cell):
        key = tuple(sorted(verts))
        if key in fmap:
            fid = fmap[key]
            if neighbours[fid] >= 0:
                raise AssertionError("nonmanifold face")
            neighbours[fid] = cell
            return fid
        fid = len(faces)
        fmap[key] = fid
        faces.append(list(verts))
        owners.append(cell)
        neighbours.append(-1)
        return fid

    for j in range(ny):
        for i in range(nx):
            if i < n_up and j < step_cells:
                continue
            c = len(cell_faces)
            a, b = pid(i, j, 0), pid(i + 1, j, 0)
            c0, d = pid(i + 1, j + 1, 0), pid(i, j + 1, 0)
            e, f = pid(i, j, 1), pid(i + 1, j, 1)
            g, h = pid(i + 1, j + 1, 1), pid(i, j + 1, 1)
            cell_faces.append(
                [
                    add_face((a, d, c0, b), c),
                    add_face((e, f, g, h), c),
                    add_face((a, b, f, e), c),
                    add_face((d, h, g, c0), c),
                    add_face((a, e, h, d), c),
                    add_face((b, c0, g, f), c),
                ]
            )
    patches = {p: [] for p in PATCH_TYPES}
    tolerance = 1e-9 * height
    for fid, verts in enumerate(faces):
        if neighbours[fid] >= 0:
            continue
        xyz = points[verts].mean(axis=0)
        x, y, z = xyz
        if abs(z) < tolerance:
            name = "front"
        elif abs(z - height) < tolerance:
            name = "back"
        elif abs(y - 8 * height) < tolerance:
            name = "top"
        elif abs(x + 6 * height) < tolerance:
            name = "inlet"
        elif abs(x - 40 * height) < tolerance:
            name = "outlet"
        elif abs(y - height) < tolerance and x < 0:
            name = "upstream_wall"
        elif abs(x) < tolerance and y < height:
            name = "step_wall"
        elif abs(y) < tolerance and x > 0:
            name = "downstream_wall"
        else:
            raise ValueError(f"unclassified boundary face at {xyz}")
        patches[name].append(fid)
    if any(not f for f in patches.values()):
        raise ValueError("empty critical patch")
    fv = np.asarray([v for f in faces for v in f], dtype=np.uint64)
    fo = np.zeros(len(faces) + 1, dtype=np.uint64)
    for i, f in enumerate(faces):
        fo[i + 1] = fo[i] + len(f)
    cf = np.asarray([v for face in cell_faces for v in face], dtype=np.uint64)
    co = np.zeros(len(cell_faces) + 1, dtype=np.uint64)
    for i, f in enumerate(cell_faces):
        co[i + 1] = co[i] + len(f)
    own = np.asarray(owners, dtype=np.uint64)
    nei = np.asarray(neighbours, dtype=np.int64)
    topology = FNV_OFFSET
    for a in (fv, fo, own, nei, cf, co):
        topology = fnv(topology, a)
    geometry = FNV_OFFSET
    for comp in range(3):
        geometry = fnv(geometry, np.asarray(points[:, comp], dtype=np.float64))
    mh = topology
    for comp in range(3):
        mh = fnv(mh, np.asarray(points[:, comp], dtype=np.float64))
    patch_ids = []
    patch_offsets = [0]
    patch_metadata = []
    for name, ids in patches.items():
        patch_ids += ids
        patch_offsets.append(len(patch_ids))
        patch_metadata.append(f"{name}:{ids[0]}:{len(ids)}:{PATCH_TYPES[name]}")
    return {
        "points": points,
        "face_vertices": fv,
        "face_offsets": fo,
        "owner": own,
        "neighbour": nei,
        "cell_faces": cf,
        "cell_offsets": co,
        "patch_face_ids": np.asarray(patch_ids, dtype=np.uint64),
        "patch_face_offsets": np.asarray(patch_offsets, dtype=np.uint64),
        "patch_metadata": ";".join(patch_metadata),
        "topology_hash": f"{topology:016x}",
        "geometry_hash": f"{geometry:016x}",
        "mesh_hash": f"{mh:016x}",
        "n_cells": len(cell_faces),
        "n_faces": len(faces),
    }


SCHUR_MODELS = ("pcd", "block_local", "lsc", "bfbt", "simple", "simplec")
COUPLED_PRECONDITIONERS = (
    "auto",
    "pcd",
    "coupled_block_schur",
    "mgr",
    "braess_sarazin",
)


def validate_solver_selection(
    algorithm: str, schur: str | None, preconditioner: str | None
) -> None:
    """Fail before the HDF5 write; never silently substitute a Schur or PC."""
    if type(algorithm) is not str or algorithm not in (
        "simple",
        "simplec",
        "coupled",
    ):
        raise ValueError("algorithm must be simple, simplec or coupled")
    if algorithm != "coupled":
        if schur is not None or preconditioner is not None:
            raise ValueError(
                "segregated BFS must not request a Schur or coupled preconditioner"
            )
        return
    if type(schur) is not str or schur not in SCHUR_MODELS:
        raise ValueError("coupled BFS requires one of six explicit Schur models")
    if type(preconditioner) is not str or preconditioner not in COUPLED_PRECONDITIONERS:
        raise ValueError(
            "coupled BFS requires an explicit supported preconditioner policy"
        )
    if preconditioner == "braess_sarazin" and schur != "block_local":
        raise ValueError("Braess-Sarazin requires block_local Schur")


def make_setup(
    height: float,
    reynolds: float,
    velocity: float,
    *,
    algorithm: str = "simple",
    schur: str | None = None,
    preconditioner: str | None = None,
    iterations: int = 250,
) -> str:
    validate_solver_selection(algorithm, schur, preconditioner)
    if _exact_int(iterations) is None or not 1 <= iterations <= 100000:
        raise ValueError("BFS iteration budget must be in [1,100000]")
    checked_height = _finite_float(height)
    checked_reynolds = _finite_float(reynolds)
    checked_velocity = _finite_float(velocity)
    if (
        checked_height is None
        or checked_reynolds is None
        or checked_velocity is None
        or checked_height <= 0
        or checked_reynolds <= 0
        or checked_velocity <= 0
    ):
        raise ValueError("invalid Reynolds or velocity")
    height, reynolds, velocity = checked_height, checked_reynolds, checked_velocity
    density = 1.2
    viscosity = density * velocity * height / reynolds
    try:
        k = 1.5 * (velocity * 0.05) ** 2
    except OverflowError as exc:
        raise ValueError("BFS derived SST values out of representable range") from exc
    omega = (k**0.5) / (0.09**0.25 * height)
    if not all(math.isfinite(value) and value > 0 for value in (viscosity, k, omega)):
        raise ValueError("BFS derived SST values out of representable range")
    setup = CaseSetup(
        source=SourceInfo(
            solver="cfdx",
            version="bfs-smoke-v1",
            case_name="TH03_debug_only",
            format="cfdx",
        )
    )
    setup.physics_model = "incompressible_laminar"  # experimental SST opt-in
    setup.turbulence_model = "k_omega_sst"
    setup.energy_model = "isothermal"
    setup.solver_mode = "steady"
    setup.units = "SI"
    setup.materials = [
        MaterialSpec(
            name="air",
            density=density,
            dynamic_viscosity=viscosity,
            turbulence_model="k_omega_sst",
        )
    ]
    names = list(PATCH_TYPES)
    bc = []
    for name in names:
        if name == "inlet":
            spec = BoundarySpec(
                patch_name=name,
                type=BCType.INLET,
                value_type=BCValueType.FIXED,
                velocity_vector=[velocity, 0, 0],
                velocity_magnitude=velocity,
                turbulence_intensity=0.05,
                turbulence_length_scale=height,
                sst_scalar_conditions=[
                    SSTScalarBoundarySpec(
                        field="k", type=SSTScalarBoundaryType.FIXED_VALUE, value=k
                    ),
                    SSTScalarBoundarySpec(
                        field="omega",
                        type=SSTScalarBoundaryType.FIXED_VALUE,
                        value=omega,
                    ),
                ],
            )
        elif name == "outlet":
            spec = BoundarySpec(
                patch_name=name,
                type=BCType.PRESSURE_OUTLET,
                value_type=BCValueType.OUTLET_PRESSURE,
                pressure=0,
                sst_scalar_conditions=[
                    SSTScalarBoundarySpec(
                        field="k", type=SSTScalarBoundaryType.ZERO_GRADIENT
                    ),
                    SSTScalarBoundarySpec(
                        field="omega", type=SSTScalarBoundaryType.ZERO_GRADIENT
                    ),
                ],
            )
        elif name in ("front", "back"):
            spec = BoundarySpec(
                patch_name=name,
                type=BCType.EMPTY,
                value_type=BCValueType.ZERO_GRADIENT,
                sst_scalar_conditions=[
                    SSTScalarBoundarySpec(
                        field="k", type=SSTScalarBoundaryType.ZERO_GRADIENT
                    ),
                    SSTScalarBoundarySpec(
                        field="omega", type=SSTScalarBoundaryType.ZERO_GRADIENT
                    ),
                ],
            )
        else:
            spec = BoundarySpec(
                patch_name=name,
                type=BCType.WALL,
                value_type=BCValueType.WALL_NO_SLIP,
                velocity_vector=[0, 0, 0],
                sst_scalar_conditions=[
                    SSTScalarBoundarySpec(
                        field="k", type=SSTScalarBoundaryType.WALL_K_ZERO
                    ),
                    SSTScalarBoundarySpec(
                        field="omega", type=SSTScalarBoundaryType.WALL_OMEGA_SST
                    ),
                ],
            )
        bc.append(spec)
    setup.boundary_conditions = bc
    setup.initial_condition = InitialCondition(
        velocity=velocity,
        pressure=0,
        velocity_vector=[velocity, 0, 0],
        scalar_fields={"k": k, "omega": omega},
    )
    setup.numerics.max_iterations = iterations
    setup.numerics.raw_settings["sst_transport_max_iterations"] = "600"
    setup.numerics.raw_settings["v8_global_nonlinear_residual"] = "true"
    setup.numerics.raw_settings["v7_post_sst_momentum_gate"] = "true"
    selections = [
        NumericalSelection(
            family="gradient", configuration_key="numerics.gradient.gauss"
        ),
        NumericalSelection(
            family="convection",
            configuration_key="numerics.convection.second_order_upwind",
        ),
        NumericalSelection(
            family="pressure_velocity",
            configuration_key=f"pressure_velocity.{algorithm}",
        ),
        NumericalSelection(family="linear_solver", configuration_key="linear.fgmres"),
    ]
    if algorithm == "coupled":
        selections.append(
            NumericalSelection(family="schur", configuration_key=f"schur.{schur}")
        )
        if preconditioner != "auto":
            selections.append(
                NumericalSelection(
                    family="preconditioner",
                    configuration_key=f"preconditioner.{preconditioner}",
                )
            )
    setup.numerics.selection = NumericalSelectionConfig(
        entries=selections,
        required_families=["gradient", "convection", "pressure_velocity"]
        + (["schur"] if algorithm == "coupled" else []),
    )
    return json.dumps(setup.model_dump(mode="json"), allow_nan=False)


def write_case(
    path: Path,
    *,
    n_up: int = 4,
    n_down: int = 16,
    ny: int = 10,
    step_cells: int = 2,
    height: float = 0.0127,
    reynolds: float = 36000,
    velocity: float = 44.2,
    wall_stretch: float = 0.0,
    algorithm: str = "simple",
    schur: str | None = None,
    preconditioner: str | None = None,
    iterations: int = 250,
) -> dict:
    # Validate and build everything before creating the output, so an
    # invalid request can neither truncate an existing case nor leave a
    # partial HDF5 file behind.
    path_text = _path_text(path, "output")
    validate_solver_selection(algorithm, schur, preconditioner)
    setup_json = make_setup(
        height,
        reynolds,
        velocity,
        algorithm=algorithm,
        schur=schur,
        preconditioner=preconditioner,
        iterations=iterations,
    )
    mesh = make_mesh(n_up, n_down, ny, step_cells, height, wall_stretch)
    height = float(height)
    reynolds = float(reynolds)
    velocity = float(velocity)
    wall_stretch = float(wall_stretch)
    attributes = {
        "format": "CFDX-HDF5-mesh-v1",
        "format_version": "1",
        "schema_version": "1",
        "cfdx_version": "0.7",
        "mesh_topology": "cfdx-csr-v1",
        "n_points": str(len(mesh["points"])),
        "n_faces": str(mesh["n_faces"]),
        "n_cells": str(mesh["n_cells"]),
        "topology_hash": mesh["topology_hash"],
        "geometry_hash": mesh["geometry_hash"],
        "mesh_hash": mesh["mesh_hash"],
        "boundary_patches": mesh["patch_metadata"],
        "source_solver": "cfdx",
        "source_format": "cfdx",
        "source_version": "bfs-smoke-v1",
        "source_case_path": "",
        "source_case_name": "TH03_debug_only",
        "case_setup_json": setup_json,
    }
    stream = _create_output(path_text)
    try:
        with h5py.File(stream, "w") as h5:
            for key, value in attributes.items():
                h5.attrs[key] = value
            for key, value in mesh.items():
                if isinstance(value, np.ndarray):
                    h5.create_dataset(key, data=value)
        stream.flush()
    except (OSError, ValueError) as exc:
        _discard_created(path_text, stream)
        raise ValueError("BFS case cannot be written") from exc
    finally:
        stream.close()
    return {
        "path": path_text,
        "cells": mesh["n_cells"],
        "faces": mesh["n_faces"],
        "reference_velocity_m_s": velocity,
        "reynolds_step": reynolds,
        "step_height_m": height,
        "wall_stretch": wall_stretch,
        "algorithm": algorithm,
        "schur": schur,
        "preconditioner": preconditioner,
        "iterations": iterations,
        "geometry_hash": mesh["geometry_hash"],
        "topology_hash": mesh["topology_hash"],
        "physical_qualification": "NOT_QUALIFIED",
        "reason": "uniform inlet, simplified channel geometry and no wall y+ or grid-convergence evidence",
    }


def _attr_text(attrs, key: str, max_chars: int) -> str | None:
    value = attrs.get(key)
    if isinstance(value, bytes):
        try:
            value = value.decode("utf-8")
        except UnicodeDecodeError:
            return None
    if type(value) is not str or len(value) > max_chars:
        return None
    return value


def _strict_setup(payload: str) -> dict:
    """Parse persisted case setup: bounded, no duplicate keys, no NaN/Infinity."""

    def unique_object(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError("duplicate key in BFS case setup")
            result[key] = value
        return result

    def reject_constant(name):
        raise ValueError(f"non-finite constant in BFS case setup: {name}")

    try:
        setup = json.loads(
            payload,
            object_pairs_hook=unique_object,
            parse_constant=reject_constant,
        )
    except (ValueError, RecursionError) as exc:
        raise ValueError("BFS reference input has malformed case setup") from exc
    if not isinstance(setup, dict):
        raise ValueError("BFS reference input has malformed case setup")  # noqa: TRY004
    # Bound total structure iteratively; size alone allows millions of nodes.
    nodes = 0
    stack = [(setup, 0)]
    while stack:
        node, depth = stack.pop()
        nodes += 1
        if nodes > MAX_SETUP_NODES or depth > 100:
            raise ValueError("BFS reference input case setup is too large")
        if isinstance(node, dict):
            stack.extend((value, depth + 1) for value in node.values())
        elif isinstance(node, list):
            stack.extend((value, depth + 1) for value in node)
    return setup


def _validate_reference_case(h5) -> tuple[dict, str, str, int, int]:
    """Validate fingerprint attrs, dataset shapes and setup coherence.

    Returns the parsed setup plus the fingerprint/counts it vouches for.
    Mesh contents themselves stay the C++ reader's hash-verified domain.
    """
    if _attr_text(h5.attrs, "format", MAX_NAME_CHARS) != "CFDX-HDF5-mesh-v1":
        raise ValueError("unsupported BFS HDF5 source format")
    topology = _attr_text(h5.attrs, "topology_hash", MAX_NAME_CHARS)
    geometry = _attr_text(h5.attrs, "geometry_hash", MAX_NAME_CHARS)
    setup_json = _attr_text(h5.attrs, "case_setup_json", MAX_SETUP_JSON_BYTES)
    if (
        topology is None
        or _HASH_RE.fullmatch(topology) is None
        or geometry is None
        or _HASH_RE.fullmatch(geometry) is None
        or not setup_json
    ):
        raise ValueError("BFS reference input requires mesh fingerprint and case setup")
    counts = {}
    for key in ("n_cells", "n_faces"):
        text = _attr_text(h5.attrs, key, 32)
        if text is None or _COUNT_RE.fullmatch(text) is None or int(text) < 1:
            raise ValueError("BFS reference input has invalid mesh counts")
        counts[key] = int(text)
    shapes = {}
    for key in (
        "points",
        "face_vertices",
        "face_offsets",
        "owner",
        "neighbour",
        "cell_faces",
        "cell_offsets",
        "patch_face_ids",
        "patch_face_offsets",
    ):
        dataset = h5.get(key)
        if not isinstance(dataset, h5py.Dataset):
            # Invalid persisted case metadata is a domain failure.
            raise ValueError("BFS reference input is missing mesh datasets")  # noqa: TRY004
        shapes[key] = dataset.shape
    if (
        len(shapes["points"]) != 2
        or shapes["points"][1] != 3
        or shapes["face_offsets"] != (counts["n_faces"] + 1,)
        or shapes["cell_offsets"] != (counts["n_cells"] + 1,)
        or shapes["owner"] != (counts["n_faces"],)
        or shapes["neighbour"] != (counts["n_faces"],)
        or any(
            len(shapes[key]) != 1
            for key in ("face_vertices", "cell_faces", "patch_face_ids")
        )
        or len(shapes["patch_face_offsets"]) != 1
        or shapes["patch_face_offsets"][0] < 2
    ):
        raise ValueError("BFS reference input mesh datasets are incoherent")
    return (
        _strict_setup(setup_json),
        topology,
        geometry,
        counts["n_cells"],
        counts["n_faces"],
    )


def reconfigure_bfs_reference_case(
    source_path: Path,
    output_path: Path,
    *,
    algorithm: str,
    schur: str | None,
    preconditioner: str | None,
    iterations: int,
) -> dict:
    """Change only numerical selection and certificate opt-ins on an existing BFS case.

    The imported mesh, BCs, SST inlet data and initial condition stay byte-identical
    at the dataset level. A reference case's experimental fidelity is NOT certified
    merely because its mesh/setup file can be used for this campaign.
    """
    validate_solver_selection(algorithm, schur, preconditioner)
    if _exact_int(iterations) is None or not 1 <= iterations <= 100000:
        raise ValueError("invalid BFS iteration budget")
    source_text = _path_text(source_path, "reference input")
    output_text = _path_text(output_path, "output")
    if os.path.realpath(source_text) == os.path.realpath(output_text):
        raise ValueError("reference input must exist and differ from configured case")
    # Snapshot the source through a descriptor into the exclusively created
    # output, hashing the exact bytes copied. Validation then runs on that
    # copy, so setup, datasets, fingerprint and reported SHA-256 always
    # describe one stable snapshot; a FIFO or growing file cannot block or
    # slip different bytes between the checks and the copy.
    try:
        source_descriptor = os.open(source_text, os.O_RDONLY | os.O_NONBLOCK)
    except OSError as exc:
        raise ValueError(
            "reference input must exist and differ from configured case"
        ) from exc
    stream = None
    try:
        before = os.fstat(source_descriptor)
        if not stat.S_ISREG(before.st_mode) or before.st_size > MAX_REFERENCE_BYTES:
            raise ValueError(
                "reference input must exist and differ from configured case"
            )
        stream = _create_output(output_text)
        digest = hashlib.sha256()
        total = 0
        while True:
            chunk = os.read(source_descriptor, 1 << 20)
            if not chunk:
                break
            total += len(chunk)
            if total > MAX_REFERENCE_BYTES:
                raise ValueError("BFS reference input exceeds size bound")
            digest.update(chunk)
            stream.write(chunk)
        after = os.fstat(source_descriptor)
        if (before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns) != (
            after.st_dev,
            after.st_ino,
            after.st_size,
            after.st_mtime_ns,
        ) or total != before.st_size:
            raise ValueError("BFS reference input changed while being read")
        stream.flush()
        stream.seek(0)
        with h5py.File(stream, "r+") as configured:
            setup, topology, geometry, n_cells, n_faces = _validate_reference_case(
                configured
            )
            numerics = setup.get("numerics")
            if not isinstance(numerics, dict):
                # Invalid persisted case metadata is a domain failure.
                raise ValueError("reference input has no numerical configuration")  # noqa: TRY004
            selection = numerics.get("selection")
            if (
                not isinstance(selection, dict)
                or not isinstance(selection.get("entries"), list)
                or len(selection["entries"]) > MAX_SELECTION_ENTRIES
            ):
                raise ValueError("reference input has no explicit numerical selection")
            entries = selection["entries"]
            families = []
            for entry in entries:
                if (
                    not isinstance(entry, dict)
                    or not _is_clean_text(entry.get("family"), MAX_NAME_CHARS)
                    or not _is_clean_text(
                        entry.get("configuration_key"), MAX_NAME_CHARS
                    )
                    or not all(_is_clean_text(key, MAX_NAME_CHARS) for key in entry)
                ):
                    raise ValueError(
                        "reference input has no explicit numerical selection"
                    )
                families.append(entry["family"])
            if len(set(families)) != len(families):
                raise ValueError("reference input has duplicate selection families")
            retained = [
                entry
                for entry in entries
                if entry["family"]
                not in ("pressure_velocity", "schur", "preconditioner")
            ]
            if not any(
                entry["family"] == "convection"
                and entry["configuration_key"]
                in (
                    "numerics.convection.second_order_upwind",
                    "numerics.convection.tvd.vanleer",
                    "numerics.convection.tvd.vanalbada",
                    "numerics.convection.tvd.mc",
                    "numerics.convection.tvd.superbee",
                )
                for entry in retained
            ):
                raise ValueError(
                    "reference input must explicitly use a bounded order-two scheme"
                )
            retained.append(
                {
                    "family": "pressure_velocity",
                    "configuration_key": f"pressure_velocity.{algorithm}",
                }
            )
            if algorithm == "coupled":
                retained.append(
                    {"family": "schur", "configuration_key": f"schur.{schur}"}
                )
                if preconditioner != "auto":
                    retained.append(
                        {
                            "family": "preconditioner",
                            "configuration_key": f"preconditioner.{preconditioner}",
                        }
                    )
            required_source = selection.get("required_families", [])
            if (
                not isinstance(required_source, list)
                or len(required_source) > MAX_SELECTION_ENTRIES
                or not all(
                    _is_clean_text(name, MAX_NAME_CHARS) for name in required_source
                )
                or len(set(required_source)) != len(required_source)
            ):
                raise ValueError("reference input has incoherent required families")
            required = [
                name
                for name in required_source
                if name not in ("schur", "preconditioner")
            ]
            if algorithm == "coupled":
                required.append("schur")
            if not set(required).issubset({entry["family"] for entry in retained}):
                raise ValueError("reference input has incoherent required families")
            raw_settings = numerics.get("raw_settings", {})
            if (
                not isinstance(raw_settings, dict)
                or len(raw_settings) > MAX_RAW_SETTINGS
                or not all(
                    _is_clean_text(key, MAX_NAME_CHARS)
                    and (value == "" or _is_clean_text(value, MAX_RAW_SETTING_CHARS))
                    for key, value in raw_settings.items()
                )
            ):
                raise ValueError("reference input has incoherent raw settings")
            selection["entries"] = retained
            selection["required_families"] = required
            numerics["max_iterations"] = iterations
            raw_settings["v8_global_nonlinear_residual"] = "true"
            raw_settings["v7_post_sst_momentum_gate"] = "true"
            numerics["raw_settings"] = raw_settings
            configured.attrs["case_setup_json"] = json.dumps(setup, allow_nan=False)
            if (
                _attr_text(configured.attrs, "topology_hash", MAX_NAME_CHARS)
                != topology
                or _attr_text(configured.attrs, "geometry_hash", MAX_NAME_CHARS)
                != geometry
            ):
                raise ValueError("BFS reference fingerprint changed while writing")
        stream.flush()
    except FileExistsError:
        raise
    except (OSError, ValueError) as exc:
        if stream is not None:
            _discard_created(output_text, stream)
        if isinstance(exc, ValueError):
            raise
        raise ValueError("BFS reference input cannot be reconfigured") from exc
    finally:
        os.close(source_descriptor)
        if stream is not None:
            stream.close()
    return {
        "path": output_text,
        "cells": n_cells,
        "faces": n_faces,
        "topology_hash": topology,
        "geometry_hash": geometry,
        "algorithm": algorithm,
        "schur": schur,
        "preconditioner": preconditioner,
        "input_kind": "EXTERNAL_BFS_REFERENCE_CANDIDATE",
        "source_case_sha256": digest.hexdigest(),
        "physical_qualification": "NOT_QUALIFIED",
        "reason": "experimental geometry, inlet profiles, wall y+ and grid study not yet independently qualified",
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--upstream", type=int, default=4)
    parser.add_argument("--downstream", type=int, default=16)
    parser.add_argument("--ny", type=int, default=10)
    parser.add_argument("--step-cells", type=int, default=2)
    parser.add_argument(
        "--wall-stretch",
        type=float,
        default=0.0,
        help="tanh clustering at y=0,h,8h, 0 means uniform",
    )
    parser.add_argument(
        "--algorithm", choices=("simple", "simplec", "coupled"), default="simple"
    )
    parser.add_argument("--schur", choices=SCHUR_MODELS)
    parser.add_argument("--preconditioner", choices=COUPLED_PRECONDITIONERS)
    parser.add_argument("--iterations", type=int, default=250)
    args = parser.parse_args()
    if not str(args.output).endswith(".cfdx.h5"):
        parser.error(
            "native production case must end in .cfdx.h5 to load physical boundary conditions"
        )
    try:
        result = write_case(
            args.output,
            n_up=args.upstream,
            n_down=args.downstream,
            ny=args.ny,
            step_cells=args.step_cells,
            wall_stretch=args.wall_stretch,
            algorithm=args.algorithm,
            schur=args.schur,
            preconditioner=args.preconditioner,
            iterations=args.iterations,
        )
    except (OSError, ValueError) as exc:
        print(f"TH03 BFS case FAIL: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
