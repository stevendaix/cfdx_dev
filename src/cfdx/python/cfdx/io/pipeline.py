"""CFDX I/O pipeline orchestrator.

Coordinates conversion of external solver data into the CFDX intermediate
representation. Selects the appropriate adapter based on file extension,
runs conversion, and exports GapAnalysis reports.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

from cfdx.io.adapters.fluent import FluentAdapter
from cfdx.io.adapters.openfoam import OpenFOAMAdapter
from cfdx.io.adapters.saturne import SaturneAdapter
from cfdx.io.adapters.starccm import StarCCMAdapter
from cfdx.io.adapters.su2 import Su2Adapter
from cfdx.io.gap_analysis import GapAnalysisReport
from cfdx.io.interfaces import ConversionResult
from cfdx.io.schema import SourceInfo

_ADAPTER_REGISTRY = {
    "fluent": (FluentAdapter, (".cas",)),
    "su2": (Su2Adapter, (".su2", ".cfg")),
    "starccm": (StarCCMAdapter, (".sim",)),
    "saturne": (SaturneAdapter, (".xml", ".py")),
    "openfoam": (OpenFOAMAdapter, ()),
}


def detect_adapter(path: str | Path) -> str | None:
    """Detect solver type from file extension and content."""
    p = Path(str(path))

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
        readable = [
            f
            for f in getattr(adapter, "readable_neutral_exports", [])
            if Path(f) != path
        ]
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
    path = Path(str(case_path))

    if solver is None:
        solver = detect_adapter(path)
    if solver is None:
        raise ValueError(f"Cannot detect solver type for: {path}")

    adapter = create_adapter(solver)

    info = SourceInfo()
    adapter.detect_source(str(path), info)

    result = ConversionResult(source=info)
    adapter.convert(str(path), result)
    if include_results:
        _import_requested_results(adapter, solver, path, result)

    if output_path is not None:
        out_dir = Path(str(output_path))
        out_dir.mkdir(parents=True, exist_ok=True)

        if write_reports:
            report = GapAnalysisReport(result.gap_report)
            (out_dir / "gap_analysis.md").write_text(report.to_markdown())
            (out_dir / "gap_analysis.json").write_text(report.to_json())

        if result.mesh is not None:
            import meshio

            points = result.mesh.get("points", None)
            cells = result.mesh.get("cells", {})
            if points is not None:
                mesh = meshio.Mesh(
                    points=points,
                    cells=[(k, v) for k, v in cells.items()],
                )
                mesh.write(str(out_dir / "mesh.vtk"))

        if result.setup is not None:
            setup_dict = result.setup.model_dump(mode="json")
            with open(out_dir / "case_setup.json", "w") as f:
                json.dump(setup_dict, f, indent=2)

        # OpenFOAM's native face/owner/neighbour topology is directly
        # representable in CFDX CSR. Only emit the solver-ready HDF5 artifact
        # when that topology has been assembled and validated by the adapter.
        if result.mesh is not None and result.mesh.get("cfdx_csr") is not None:
            from cfdx.io.hdf5_writer import write_case_cfdx_h5

            write_case_cfdx_h5(result, out_dir / "case.cfdx.h5")

    return result


def get_available_adapters() -> list[str]:
    """Return list of available solver adapter names."""
    return list(_ADAPTER_REGISTRY.keys())
