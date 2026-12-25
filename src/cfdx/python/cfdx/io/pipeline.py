"""CFDX I/O pipeline orchestrator.

Coordinates conversion of external solver data into the CFDX intermediate
representation. Selects the appropriate adapter based on file extension,
runs conversion, and exports GapAnalysis reports.
"""

from __future__ import annotations

import json
import os
import re
from pathlib import Path

import numpy as np

from cfdx.io.adapters.fluent import FluentAdapter
from cfdx.io.adapters.openfoam import OpenFOAMAdapter
from cfdx.io.adapters.saturne import SaturneAdapter
from cfdx.io.adapters.starccm import StarCCMAdapter
from cfdx.io.adapters.su2 import Su2Adapter
from cfdx.io.gap_analysis import GapAnalysis, GapAnalysisReport
from cfdx.io.interfaces import ConversionResult, mesh_has_points
from cfdx.io.schema import CaseSetup, SourceInfo


def _as_path(value: str | Path, name: str) -> Path:
    """Validate a path argument instead of stringifying arbitrary objects.

    ``Path(str(value))`` turned an integer output path into a directory
    named ``12345`` in the current directory and ``""`` into ``"."``.
    """
    if not isinstance(value, (str, os.PathLike)):
        raise TypeError(f"{name} must be a string or path, got {type(value).__name__}")
    raw = os.fspath(value)
    if isinstance(raw, bytes) or not isinstance(raw, str):
        raise TypeError(f"{name} must be a text path, not bytes")
    if not raw.strip():
        raise ValueError(f"{name} must not be empty")
    if "\x00" in raw:
        raise ValueError(f"{name} must not contain NUL")
    return Path(raw)


def _require_bool(value: bool, name: str) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    raise TypeError(f"{name} must be a bool, got {type(value).__name__}")


def _safe_text(value: object) -> str:
    """Text that can always be written as UTF-8 (no lone surrogates)."""
    return str(value).encode("utf-8", "replace").decode("utf-8")


_ADAPTER_REGISTRY = {
    "fluent": (FluentAdapter, (".cas",)),
    "su2": (Su2Adapter, (".su2", ".cfg")),
    "starccm": (StarCCMAdapter, (".sim",)),
    "saturne": (SaturneAdapter, (".xml", ".py")),
    "openfoam": (OpenFOAMAdapter, ()),
}


def detect_adapter(path: str | Path) -> str | None:
    """Detect solver type from file extension and content."""
    p = _as_path(path, "path")

    # Check for OpenFOAM case directory first. polyMesh must be a
    # directory: a regular file there is not a mesh, and claiming
    # OpenFOAM only defers the failure to a confusing parse error.
    if p.is_dir() and (p / "constant" / "polyMesh").is_dir():
        return "openfoam"

    ext = p.suffix.lower()
    # Extension-based detection
    ext_map = {
        ".cas": "fluent",
        ".dat": "fluent",
        ".cas.h5": "fluent",
        ".dat.h5": "fluent",
        ".sim": "starccm",
    }
    # Check compound extensions first
    for comp_ext in [".cas.h5", ".dat.h5"]:
        if str(p).lower().endswith(comp_ext):
            return ext_map[comp_ext]

    if ext in ext_map:
        return ext_map[ext]

    if ext == ".su2":
        return "su2"
    if ext == ".xml":
        return "saturne"
    if ext == ".py":
        # Could be a Code_Saturne Python setup
        return "saturne"
    if ext == ".cfg":
        return "su2"

    # Content-based detection. Read only the head: read_text() would
    # load a whole (possibly multi-GB) results file to inspect 2 KiB.
    try:
        with p.open("rb") as f:
            head = f.read(2048).decode(errors="replace")
    except OSError:
        return None

    if head.lstrip("\ufeff \t\r\n").startswith("(") and "COMPILED" in head:
        return "fluent"
    # NDIME only ever takes 2 or 3; requiring the value keeps prose
    # mentioning the keyword ("NDIME= is a SU2 keyword") from matching.
    if re.search(r"\bNDIME\s*=\s*[23]\b", head):
        return "su2"
    if p.is_file() and p.parent.name.lower() == "starccm":
        return "starccm"
    # A <Case ...> element, not any tag starting with "case"
    # (<casestudy>, <casefile>, ...).
    if re.search(r"<[Cc]ase[\s>]", head):
        return "saturne"
    if re.search(r"\bcase\.set\s*\(", head):
        return "saturne"

    return None


# Neutral Code_Saturne result exports: the only Saturne case paths that are
# themselves results files (mirrors the adapter's recognised export set).
_SATURNE_RESULT_EXTS = frozenset(
    {".med", ".cgns", ".vtk", ".vtu", ".case", ".geo", ".scl"}
)


def _case_path_is_results_path(solver: str, path: Path) -> bool:
    """Whether ``import_results(case_path)`` is meaningful for this solver.

    ``SolverAdapter.import_results`` takes a *results* path, not a case
    path. Only OpenFOAM (the case directory holds the time directories)
    and a Code_Saturne neutral export file satisfy that contract. For the
    other adapters ``convert()`` already imports the adjacent results
    file itself (SU2 ``solution.csv``, Fluent ``.dat``/``.dat.h5``) or
    already reports results as unsupported (STAR-CCM+ ``.sim``); feeding
    it the case file again only adds a spurious or duplicate gap finding
    (e.g. "No valid fields parsed from SU2 solution.csv: mesh.su2").
    """
    name = solver.strip().lower()
    if name == "openfoam":
        return True
    if name == "saturne":
        return path.suffix.lower() in _SATURNE_RESULT_EXTS
    return False


def _import_requested_results(adapter, solver: str, path: Path, result) -> None:
    """Import results for ``include_results=True`` without inventing a path.

    Code_Saturne is the one adapter whose results live in a separate
    neutral export next to the case file/directory, so resolve that
    export from what ``convert()`` detected: import it when exactly one
    readable export is present, and report the ambiguity instead of
    guessing when several are.
    """
    importer = getattr(adapter, "import_results", None)
    if importer is None:
        return
    if solver.strip().lower() == "saturne":
        exports = getattr(adapter, "readable_neutral_exports", [])
        if not isinstance(exports, (list, tuple)):
            exports = []
        readable = []
        for entry in exports:
            if isinstance(entry, (str, os.PathLike)):
                candidate = os.fspath(entry)
                if isinstance(candidate, str) and candidate and Path(candidate) != path:
                    readable.append(candidate)
        if path.suffix.lower() not in {".vtk", ".vtu"} and readable:
            if len(readable) == 1:
                importer(readable[0], result)
            else:
                result.gap_report.unsupported_nonblocking(
                    "results",
                    "saturne_results",
                    f"Found {len(readable)} readable Code_Saturne neutral "
                    f"exports next to the case ({', '.join(readable)}); "
                    "none was imported automatically",
                    "Call import_results() on the intended .vtk/.vtu export",
                )
            return
    if _case_path_is_results_path(solver, path):
        importer(str(path), result)  # The adapter records compatibility findings.


def create_adapter(solver_name: str):
    """Create an adapter instance by solver name."""
    if not isinstance(solver_name, str):
        raise TypeError(f"solver name must be a string: {solver_name!r}")
    entry = _ADAPTER_REGISTRY.get(solver_name.strip().lower())
    if entry is None:
        raise ValueError(f"Unknown solver: {solver_name}")
    adapter_cls = entry[0]
    return adapter_cls()


def _prepare_mesh_vtk(result: ConversionResult):
    """Build the meshio mesh in memory, or record why it cannot be written.

    Malformed adapter mesh data (cells as a string, flat points, ...)
    used to crash output writing *after* the gap reports were already
    on disk, leaving a partial output directory and no result.
    """
    mesh = result.mesh
    if not isinstance(mesh, dict):
        result.gap_report.unsupported_nonblocking(
            "output",
            "mesh_vtk",
            f"Adapter returned a malformed mesh: {type(mesh).__name__}; "
            "mesh.vtk was not written",
        )
        return None
    points = mesh.get("points")
    if points is None:
        return None
    if not mesh_has_points(mesh):
        result.gap_report.unsupported_nonblocking(
            "output",
            "mesh_vtk",
            "Mesh points are not finite (n, 3) coordinates; mesh.vtk was not written",
        )
        return None
    cells = mesh.get("cells", {})
    if not isinstance(cells, dict):
        result.gap_report.unsupported_nonblocking(
            "output",
            "mesh_vtk",
            f"Mesh cells are not a mapping: {type(cells).__name__}; "
            "mesh.vtk was not written",
        )
        return None
    cell_blocks = []
    for cell_type, connectivity in cells.items():
        if not isinstance(cell_type, str) or not cell_type:
            result.gap_report.unsupported_nonblocking(
                "output",
                "mesh_vtk",
                f"Invalid cell type {cell_type!r}; mesh.vtk was not written",
            )
            return None
        conn = np.asarray(connectivity)
        if conn.dtype.kind not in "iu" or conn.ndim != 2:
            result.gap_report.unsupported_nonblocking(
                "output",
                "mesh_vtk",
                f"Connectivity for {cell_type!r} is not a 2-D integer "
                "array; mesh.vtk was not written",
            )
            return None
        cell_blocks.append((cell_type, conn))
    try:
        import meshio
    except ImportError:
        result.gap_report.unsupported_blocking(
            "output",
            "mesh_vtk",
            "meshio is not installed; mesh.vtk was not written",
            "Install meshio to export the mesh",
        )
        return None
    pts = np.asarray(points, dtype=np.float64).reshape(-1, 3)
    try:
        return meshio.Mesh(points=pts, cells=cell_blocks)
    except Exception as exc:  # noqa: BLE001 - adapter mesh is untrusted
        result.gap_report.unsupported_nonblocking(
            "output",
            "mesh_vtk",
            f"Cannot build mesh.vtk: {type(exc).__name__}: {_safe_text(exc)}",
        )
        return None


def convert(
    case_path: str | Path,
    output_path: str | Path | None = None,
    solver: str | None = None,
    write_reports: bool = True,
    include_results: bool = False,
) -> ConversionResult:
    """Convert an external solver case to CFDX IR.

    Args:
        case_path: Path to the solver case file or directory.
        output_path: Optional directory to write GapAnalysis reports and mesh.
        solver: Force a specific solver (auto-detect if None).
        write_reports: Whether to write Markdown/JSON gap reports.
        include_results: Import result fields when the case path is itself
            a results location (OpenFOAM latest time directory, Code_Saturne
            neutral export) or, for Code_Saturne, from the single readable
            neutral export detected next to the case. SU2 and Fluent
            adapters already import their adjacent results file during
            conversion.

    Returns:
        ConversionResult with mesh, setup, fields, and gap_report.
    """
    path = _as_path(case_path, "case_path")
    out_dir = _as_path(output_path, "output_path") if output_path is not None else None
    write_reports = _require_bool(write_reports, "write_reports")
    include_results = _require_bool(include_results, "include_results")
    if out_dir is not None and out_dir.exists() and not out_dir.is_dir():
        raise ValueError(f"output_path is an existing file: {out_dir}")

    if solver is None:
        solver = detect_adapter(path)
    if solver is None:
        raise ValueError(f"Cannot detect solver type for: {path}")

    adapter = create_adapter(solver)

    info = SourceInfo()
    result = ConversionResult(source=info)
    detect = getattr(adapter, "detect_source", None)
    if callable(detect):
        try:
            detect(str(path), info)
        except Exception as exc:  # noqa: BLE001 - detection is best-effort
            result.gap_report.unsupported_nonblocking(
                "source",
                "source_detection",
                f"Source detection failed: {type(exc).__name__}: {_safe_text(exc)}",
            )
    try:
        adapter.convert(str(path), result)
    except Exception as exc:  # noqa: BLE001 - recorded like converter.py
        if not isinstance(result.gap_report, GapAnalysis):
            result.gap_report = GapAnalysis()
        result.gap_report.unsupported_blocking(
            "adapter",
            "exception",
            f"{solver} adapter raised {type(exc).__name__}: {_safe_text(exc)}",
            "Report this as a bug with the source case attached",
        )
    if not isinstance(result.gap_report, GapAnalysis):
        result.gap_report = GapAnalysis()
        result.gap_report.unsupported_blocking(
            "adapter", "gap_report", "Adapter returned a malformed gap report"
        )
    if include_results:
        try:
            _import_requested_results(adapter, solver, path, result)
        except Exception as exc:  # noqa: BLE001 - recorded, not raised
            result.gap_report.unsupported_blocking(
                "results",
                "import_results",
                f"Results import raised {type(exc).__name__}: {_safe_text(exc)}",
            )

    if out_dir is not None:
        # Prepare every artifact before writing any of them, so a
        # malformed mesh/setup/finding cannot leave a half-written
        # output directory behind.
        vtk_mesh = _prepare_mesh_vtk(result) if result.mesh is not None else None
        setup_json = None
        if result.setup is not None:
            if isinstance(result.setup, CaseSetup):
                try:
                    setup_json = json.dumps(
                        result.setup.model_dump(mode="json"),
                        indent=2,
                        ensure_ascii=False,
                    )
                    setup_json.encode("utf-8")
                except (TypeError, ValueError, UnicodeEncodeError) as exc:
                    result.gap_report.unsupported_nonblocking(
                        "output",
                        "case_setup_json",
                        "Case setup is not writable as UTF-8 JSON: "
                        f"{_safe_text(exc)}; case_setup.json was not written",
                    )
                    setup_json = None
            else:
                result.gap_report.unsupported_nonblocking(
                    "output",
                    "case_setup_json",
                    "Adapter returned a malformed case setup: "
                    f"{type(result.setup).__name__}; "
                    "case_setup.json was not written",
                )
        csr = result.mesh.get("cfdx_csr") if isinstance(result.mesh, dict) else None
        write_csr = csr is not None
        if write_csr and not isinstance(csr, dict):
            result.gap_report.unsupported_nonblocking(
                "output",
                "case_cfdx_h5",
                f"Mesh cfdx_csr is not a mapping: {type(csr).__name__}; "
                "case.cfdx.h5 was not written",
            )
            write_csr = False
        report_md = report_json = None
        if write_reports:
            report = GapAnalysisReport(result.gap_report)
            report_md = _safe_text(report.to_markdown())
            report_json = _safe_text(report.to_json())

        out_dir.mkdir(parents=True, exist_ok=True)
        if write_reports:
            (out_dir / "gap_analysis.md").write_text(report_md, encoding="utf-8")
            (out_dir / "gap_analysis.json").write_text(report_json, encoding="utf-8")
        if vtk_mesh is not None:
            vtk_mesh.write(str(out_dir / "mesh.vtk"))
        if setup_json is not None:
            (out_dir / "case_setup.json").write_text(setup_json, encoding="utf-8")

        # OpenFOAM's native face/owner/neighbour topology is directly
        # representable in CFDX CSR. Only emit the solver-ready HDF5 artifact
        # when that topology has been assembled and validated by the adapter.
        if write_csr:
            from cfdx.io.hdf5_writer import write_case_cfdx_h5

            try:
                write_case_cfdx_h5(result, out_dir / "case.cfdx.h5")
            except Exception as exc:  # noqa: BLE001 - recorded, not raised
                result.gap_report.unsupported_blocking(
                    "output",
                    "case_cfdx_h5",
                    f"Cannot write case.cfdx.h5: {type(exc).__name__}: "
                    f"{_safe_text(exc)}",
                )

    return result


def get_available_adapters() -> list[str]:
    """Return list of available solver adapter names."""
    return list(_ADAPTER_REGISTRY.keys())
