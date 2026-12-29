"""CFDX I/O pipeline orchestrator.

Coordinates conversion of external solver data into the CFDX intermediate
representation. Selects the appropriate adapter based on file extension,
runs conversion, and exports GapAnalysis reports.
"""

from __future__ import annotations

import json
import os
import re
import unicodedata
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

# Bounds aligned with the io schema/gap report (text 4096, detail 16384,
# collections 100_000): adapter messages, solver names and paths embedded
# in findings or error messages must stay bounded documents, not copies
# of an unbounded input.
_MAX_PATH_CHARS = 4096
_MAX_SOLVER_CHARS = 256
_MAX_MESSAGE_CHARS = 8192
_MAX_CELL_BLOCKS = 256
_MAX_EXPORTS = 4096
_MAX_FINDINGS = 100_000


def _type_name(value: object) -> str:
    name = type(value).__name__
    if type(name) is str and len(name) <= 64 and name.isprintable():
        return name
    return "object"


def _as_path(value: str | Path, name: str) -> Path:
    """Validate a path argument instead of stringifying arbitrary objects.

    ``Path(str(value))`` turned an integer output path into a directory
    named ``12345`` in the current directory and ``""`` into ``"."``.
    Exact text only: a str subclass can hook ``strip()``/``__contains__``
    and a hostile ``__fspath__`` must surface as a clean TypeError, not
    as whatever it raises.
    """
    if not isinstance(value, (str, os.PathLike)):
        raise TypeError(f"{name} must be a string or path, got {_type_name(value)}")
    try:
        raw = os.fspath(value)
    except Exception as exc:
        raise TypeError(f"{name} must be a text path, not {_type_name(value)}") from exc
    if type(raw) is not str:
        raise TypeError(f"{name} must be a text path, not bytes")
    if not raw.strip():
        raise ValueError(f"{name} must not be empty")
    if "\x00" in raw:
        raise ValueError(f"{name} must not contain NUL")
    if len(raw) > _MAX_PATH_CHARS:
        raise ValueError(f"{name} exceeds {_MAX_PATH_CHARS} characters")
    return Path(raw)


def _require_bool(value: bool, name: str) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    raise TypeError(f"{name} must be a bool, got {_type_name(value)}")


def _bounded_text(value: object, limit: int = _MAX_MESSAGE_CHARS) -> str:
    """Bounded, terminal-safe text for a finding or error message.

    Adapter exception messages are untrusted: ``str(exc)`` can itself
    raise, the message can be megabytes (which the gap report then
    rejects, crashing the very handler recording the failure), and raw
    control/bidi characters spoof the rendered report.
    """
    try:
        text = str(value)
    except Exception:  # noqa: BLE001 - untrusted __str__
        return f"<unprintable {_type_name(value)}>"
    if type(text) is not str:
        text = text.encode("utf-8", "replace").decode("utf-8")
    text = text.encode("utf-8", "replace").decode("utf-8")
    escaped = "".join(
        ch
        if ch in "\n\t" or unicodedata.category(ch) not in ("Cc", "Cf", "Zl", "Zp")
        else f"\\u{ord(ch):04x}"
        for ch in text[:limit]
    )
    if len(text) > limit:
        escaped = escaped[: limit - 1] + "…"
    return escaped[:limit]


def _safe_text(value: object) -> str:
    """Text that can always be written as UTF-8 (no lone surrogates)."""
    return str(value).encode("utf-8", "replace").decode("utf-8")


def _record(
    result: ConversionResult,
    *,
    blocking: bool,
    category: str,
    feature: str,
    detail: str,
    suggestion: str = "",
) -> None:
    """Record a finding; recording a failure must never itself fail.

    A gap report already at the findings cap (or corrupted by the
    adapter) used to make the exception handler raise ValueError and
    lose the conversion result entirely. A blocking finding is
    fail-closed: the last finding is dropped to make room, and only a
    truly unusable report is replaced.
    """
    detail = _bounded_text(detail, 16_384)
    suggestion = _bounded_text(suggestion, 4096)
    method = (
        result.gap_report.unsupported_blocking
        if blocking
        else result.gap_report.unsupported_nonblocking
    )
    try:
        method(category, feature, detail, suggestion)
        return
    except Exception:  # noqa: BLE001 - recording must not fail
        if not blocking:
            return
    gap = result.gap_report
    findings = getattr(gap, "_findings", None)
    if type(findings) is list and findings:
        findings.pop()
        try:
            gap.unsupported_blocking(category, feature, detail, suggestion)
            return
        except Exception:  # noqa: BLE001, S110 - fall through to fresh report
            pass
    fresh = GapAnalysis()
    fresh.unsupported_blocking(
        category,
        feature,
        _bounded_text(
            detail + " (the original gap report was malformed or at capacity "
            "and was replaced)",
            16_384,
        ),
        suggestion,
    )
    result.gap_report = fresh


def _normalize_gap_report(result: ConversionResult) -> None:
    """Make ``result.gap_report`` an exact, validated GapAnalysis.

    Assignment accepts subclasses, but GapAnalysisReport requires the
    exact type, so an adapter storing a subclass (or corrupting the
    findings list) used to crash output writing after conversion.
    Valid findings are preserved; a corrupted report is replaced by a
    blocking finding instead of crashing ``success``/report writing.
    """
    gap = result.gap_report
    try:
        validated = gap._validated()
    except Exception:  # noqa: BLE001 - corrupted adapter report
        fresh = GapAnalysis()
        fresh.unsupported_blocking(
            "adapter", "gap_report", "Adapter returned a malformed gap report"
        )
        result.gap_report = fresh
        return
    if type(gap) is GapAnalysis and len(validated) <= _MAX_FINDINGS:
        return
    exact = GapAnalysis()
    exact._findings.extend(validated[: _MAX_FINDINGS - 1])
    result.gap_report = exact
    if len(validated) > _MAX_FINDINGS:
        _record(
            result,
            blocking=True,
            category="adapter",
            feature="gap_report",
            detail=(
                f"Adapter recorded {len(validated)} findings, over the "
                f"{_MAX_FINDINGS} cap; the excess was dropped"
            ),
        )
    elif type(gap) is not GapAnalysis:
        _record(
            result,
            blocking=False,
            category="adapter",
            feature="gap_report",
            detail=(
                f"Adapter returned a {_type_name(gap)} gap report; "
                "its findings were kept in a plain GapAnalysis"
            ),
        )


_ADAPTER_REGISTRY = {
    "fluent": (FluentAdapter, (".cas",)),
    "su2": (Su2Adapter, (".su2", ".cfg")),
    "starccm": (StarCCMAdapter, (".sim",)),
    "saturne": (SaturneAdapter, (".xml", ".py")),
    "openfoam": (OpenFOAMAdapter, ()),
}


def _is_dir(path: Path) -> bool:
    try:
        return path.is_dir()
    except OSError:
        return False


def _is_file(path: Path) -> bool:
    try:
        return path.is_file()
    except OSError:
        return False


def detect_adapter(path: str | Path) -> str | None:
    """Detect solver type from file extension and content."""
    p = _as_path(path, "path")

    # Check for OpenFOAM case directory first. polyMesh must be a
    # directory: a regular file there is not a mesh, and claiming
    # OpenFOAM only defers the failure to a confusing parse error.
    if _is_dir(p) and _is_dir(p / "constant" / "polyMesh"):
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

    # Content-based detection, regular files only: opening a FIFO (or
    # device/socket) with an unknown extension blocks forever waiting
    # for a writer. Read only the head: read_text() would load a whole
    # (possibly multi-GB) results file to inspect 2 KiB.
    if not _is_file(p):
        return None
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
    if p.parent.name.lower() == "starccm":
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


def _import_one(importer, target: str, result: ConversionResult) -> None:
    """Import one results path; a silent False must be reported.

    ``import_results`` returns False both for "recorded as unsupported"
    (normal, finding present) and, from a faulty adapter, for a silent
    failure with no finding at all.
    """
    before = len(result.gap_report.findings)
    returned = importer(target, result)
    _normalize_gap_report(result)
    if returned is False and len(result.gap_report.findings) == before:
        _record(
            result,
            blocking=False,
            category="results",
            feature="import_results",
            detail=(
                "Results import reported failure without recording "
                f"why: {_bounded_text(target, 1024)}"
            ),
        )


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
    if not callable(importer):
        _record(
            result,
            blocking=True,
            category="results",
            feature="import_results",
            detail=f"Adapter import_results is not callable: {_type_name(importer)}",
        )
        return
    if solver.strip().lower() == "saturne":
        exports = getattr(adapter, "readable_neutral_exports", [])
        if type(exports) not in (list, tuple):
            _record(
                result,
                blocking=False,
                category="results",
                feature="saturne_results",
                detail=(
                    "Adapter readable_neutral_exports is not a list: "
                    f"{_type_name(exports)}; it was ignored"
                ),
            )
            exports = []
        readable: list[str] = []
        seen: set[str] = set()
        for entry in exports[:_MAX_EXPORTS]:
            if type(entry) is str or type(entry) is type(Path()):
                candidate = os.fspath(entry)
                if (
                    type(candidate) is str
                    and candidate
                    and len(candidate) <= _MAX_PATH_CHARS
                    and "\x00" not in candidate
                ):
                    # Dedupe by normalised path: the same export listed
                    # as "results.vtk" and "./results.vtk" is one export,
                    # not an ambiguity.
                    key = str(Path(candidate))
                    if key not in seen and Path(candidate) != path:
                        seen.add(key)
                        readable.append(candidate)
        if path.suffix.lower() not in {".vtk", ".vtu"} and readable:
            if len(readable) == 1:
                _import_one(importer, readable[0], result)
            else:
                shown = ", ".join(_bounded_text(entry, 512) for entry in readable[:8])
                if len(readable) > 8:
                    shown += f", and {len(readable) - 8} more"
                _record(
                    result,
                    blocking=False,
                    category="results",
                    feature="saturne_results",
                    detail=(
                        f"Found {len(readable)} readable Code_Saturne neutral "
                        f"exports next to the case ({shown}); "
                        "none was imported automatically"
                    ),
                    suggestion="Call import_results() on the intended .vtk/.vtu export",
                )
            return
    if _case_path_is_results_path(solver, path):
        # The adapter records compatibility findings.
        _import_one(importer, str(path), result)


def _normalize_solver_name(solver_name: str) -> str:
    """Exact, bounded solver name; subclasses can spoof eq/hash lookup."""
    if type(solver_name) is not str:
        raise TypeError(f"solver name must be a string, got {_type_name(solver_name)}")
    if len(solver_name) > _MAX_SOLVER_CHARS:
        raise ValueError(
            f"Unknown solver: {_bounded_text(solver_name, _MAX_SOLVER_CHARS)}"
        )
    return solver_name.strip().lower()


def create_adapter(solver_name: str):
    """Create an adapter instance by solver name."""
    entry = _ADAPTER_REGISTRY.get(_normalize_solver_name(solver_name))
    if entry is None:
        raise ValueError(
            f"Unknown solver: {_bounded_text(solver_name, _MAX_SOLVER_CHARS)}"
        )
    adapter_cls = entry[0]
    return adapter_cls()


def _prepare_mesh_vtk(result: ConversionResult):
    """Build the meshio mesh in memory, or record why it cannot be written.

    Malformed adapter mesh data (cells as a string, flat points, ...)
    used to crash output writing *after* the gap reports were already
    on disk, leaving a partial output directory and no result.
    """
    mesh = result.mesh
    if type(mesh) is not dict:
        _record(
            result,
            blocking=False,
            category="output",
            feature="mesh_vtk",
            detail=(
                f"Adapter returned a malformed mesh: {_type_name(mesh)}; "
                "mesh.vtk was not written"
            ),
        )
        return None
    points = mesh.get("points")
    if points is None:
        return None
    try:
        has_points = mesh_has_points(mesh)
    except Exception:  # noqa: BLE001 - untrusted points object
        has_points = False
    if not has_points:
        _record(
            result,
            blocking=False,
            category="output",
            feature="mesh_vtk",
            detail=(
                "Mesh points are not finite (n, 3) coordinates; "
                "mesh.vtk was not written"
            ),
        )
        return None
    # A missing connectivity mapping is not the same as an explicitly
    # empty point-cloud mesh. The result normalizer can safely snapshot
    # a dict subclass, but it cannot invent the absent topology.
    if "cells" not in mesh:
        _record(
            result,
            blocking=False,
            category="output",
            feature="mesh_vtk",
            detail="Mesh connectivity is missing; mesh.vtk was not written",
        )
        return None
    cells = mesh.get("cells")
    if type(cells) is not dict:
        _record(
            result,
            blocking=False,
            category="output",
            feature="mesh_vtk",
            detail=(
                f"Mesh cells are not a mapping: {_type_name(cells)}; "
                "mesh.vtk was not written"
            ),
        )
        return None
    if len(cells) > _MAX_CELL_BLOCKS:
        _record(
            result,
            blocking=False,
            category="output",
            feature="mesh_vtk",
            detail=(
                f"Mesh has {len(cells)} cell blocks, over the "
                f"{_MAX_CELL_BLOCKS} cap; mesh.vtk was not written"
            ),
        )
        return None
    try:
        pts = np.asarray(points, dtype=np.float64).reshape(-1, 3)
    except Exception as exc:  # noqa: BLE001 - adapter mesh is untrusted
        _record(
            result,
            blocking=False,
            category="output",
            feature="mesh_vtk",
            detail=(f"Cannot build mesh.vtk: {_type_name(exc)}: {_bounded_text(exc)}"),
        )
        return None
    cell_blocks = []
    for cell_type, connectivity in cells.items():
        if (
            type(cell_type) is not str
            or not cell_type
            or len(cell_type) > 64
            or not cell_type.isascii()
            or not cell_type.isprintable()
            or " " in cell_type
        ):
            _record(
                result,
                blocking=False,
                category="output",
                feature="mesh_vtk",
                detail=(
                    f"Invalid cell type {_bounded_text(cell_type, 128)!r}; "
                    "mesh.vtk was not written"
                ),
            )
            return None
        if np.ma.isMaskedArray(connectivity) and np.ma.is_masked(connectivity):
            conn = None
        else:
            try:
                conn = np.asarray(connectivity)
            except Exception:  # noqa: BLE001 - untrusted connectivity
                conn = None
        if (
            conn is None
            or conn.dtype.kind not in "iu"
            or conn.ndim != 2
            or conn.shape[1] == 0
        ):
            _record(
                result,
                blocking=False,
                category="output",
                feature="mesh_vtk",
                detail=(
                    f"Connectivity for {cell_type!r} is not a 2-D integer "
                    "array; mesh.vtk was not written"
                ),
            )
            return None
        if conn.size and (int(conn.min()) < 0 or int(conn.max()) >= len(pts)):
            _record(
                result,
                blocking=False,
                category="output",
                feature="mesh_vtk",
                detail=(
                    f"Connectivity for {cell_type!r} references points "
                    f"outside [0, {len(pts)}); mesh.vtk was not written"
                ),
            )
            return None
        cell_blocks.append((cell_type, conn))
    try:
        import meshio
    except ImportError:
        _record(
            result,
            blocking=True,
            category="output",
            feature="mesh_vtk",
            detail="meshio is not installed; mesh.vtk was not written",
            suggestion="Install meshio to export the mesh",
        )
        return None
    try:
        return meshio.Mesh(points=pts, cells=cell_blocks)
    except Exception as exc:  # noqa: BLE001 - adapter mesh is untrusted
        _record(
            result,
            blocking=False,
            category="output",
            feature="mesh_vtk",
            detail=(f"Cannot build mesh.vtk: {_type_name(exc)}: {_bounded_text(exc)}"),
        )
        return None


def _preflight_output_targets(path: Path, out_dir: Path, write_reports: bool) -> None:
    """Fail before converting if an artifact target cannot be written.

    A pre-existing directory named ``gap_analysis.md`` used to surface
    as a raw IsADirectoryError halfway through writing, and an output
    directory equal to the case directory could overwrite the source
    case itself (``mesh.vtk`` in, ``mesh.vtk`` out).
    """
    names = ["mesh.vtk", "case_setup.json", "case.cfdx.h5"]
    if write_reports:
        names += ["gap_analysis.md", "gap_analysis.json"]
    try:
        case_resolved = path.resolve()
    except OSError:
        case_resolved = None
    for name in names:
        target = out_dir / name
        if (target.exists() or target.is_symlink()) and not _is_file(target):
            raise ValueError(f"output target is not a regular file: {target}")
        if case_resolved is not None:
            try:
                if target.resolve() == case_resolved:
                    raise ValueError(
                        f"output would overwrite the source case: {target}"
                    )
            except OSError:
                pass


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
    if out_dir is not None and out_dir.exists() and not _is_dir(out_dir):
        raise ValueError(f"output_path is an existing file: {out_dir}")
    if out_dir is not None and _is_dir(out_dir):
        _preflight_output_targets(path, out_dir, write_reports)

    if solver is None:
        solver = detect_adapter(path)
    if solver is None:
        raise ValueError(f"Cannot detect solver type for: {path}")
    solver = _normalize_solver_name(solver)

    adapter = create_adapter(solver)

    info = SourceInfo()
    result = ConversionResult(source=info)
    detect = getattr(adapter, "detect_source", None)
    if callable(detect):
        try:
            detect(str(path), info)
        except Exception as exc:  # noqa: BLE001 - detection is best-effort
            _record(
                result,
                blocking=False,
                category="source",
                feature="source_detection",
                detail=(
                    f"Source detection failed: {_type_name(exc)}: {_bounded_text(exc)}"
                ),
            )
    returned = None
    try:
        returned = adapter.convert(str(path), result)
    except Exception as exc:  # noqa: BLE001 - recorded like converter.py
        _record(
            result,
            blocking=True,
            category="adapter",
            feature="exception",
            detail=(f"{solver} adapter raised {_type_name(exc)}: {_bounded_text(exc)}"),
            suggestion="Report this as a bug with the source case attached",
        )
    _normalize_gap_report(result)
    if returned is False and not result.gap_report.has_blocking():
        # The adapter contract returns False only for a blocking
        # incompatibility; a silent False must not read as success.
        _record(
            result,
            blocking=True,
            category="adapter",
            feature="convert",
            detail=(
                f"{solver} adapter reported failure without recording "
                "a blocking finding"
            ),
        )
    if include_results:
        try:
            _import_requested_results(adapter, solver, path, result)
        except Exception as exc:  # noqa: BLE001 - recorded, not raised
            _record(
                result,
                blocking=True,
                category="results",
                feature="import_results",
                detail=(
                    f"Results import raised {_type_name(exc)}: {_bounded_text(exc)}"
                ),
            )
        _normalize_gap_report(result)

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
                except Exception as exc:  # noqa: BLE001 - adapter setup untrusted
                    _record(
                        result,
                        blocking=False,
                        category="output",
                        feature="case_setup_json",
                        detail=(
                            "Case setup is not writable as UTF-8 JSON: "
                            f"{_type_name(exc)}: {_bounded_text(exc)}; "
                            "case_setup.json was not written"
                        ),
                    )
                    setup_json = None
            else:
                _record(
                    result,
                    blocking=False,
                    category="output",
                    feature="case_setup_json",
                    detail=(
                        "Adapter returned a malformed case setup: "
                        f"{_type_name(result.setup)}; "
                        "case_setup.json was not written"
                    ),
                )
        csr = result.mesh.get("cfdx_csr") if type(result.mesh) is dict else None
        write_csr = csr is not None
        if write_csr and type(csr) is not dict:
            _record(
                result,
                blocking=False,
                category="output",
                feature="case_cfdx_h5",
                detail=(
                    f"Mesh cfdx_csr is not a mapping: {_type_name(csr)}; "
                    "case.cfdx.h5 was not written"
                ),
            )
            write_csr = False

        out_dir.mkdir(parents=True, exist_ok=True)
        # Artifacts first, gap reports last: a failed artifact write is
        # itself a finding, and the reports on disk must include it
        # (the case.cfdx.h5 failure used to be recorded only after the
        # reports were already written).
        if vtk_mesh is not None:
            try:
                vtk_mesh.write(str(out_dir / "mesh.vtk"))
            except Exception as exc:  # noqa: BLE001 - recorded, not raised
                _record(
                    result,
                    blocking=True,
                    category="output",
                    feature="mesh_vtk",
                    detail=(
                        f"Cannot write mesh.vtk: {_type_name(exc)}: "
                        f"{_bounded_text(exc)}"
                    ),
                )
        if setup_json is not None:
            try:
                (out_dir / "case_setup.json").write_text(setup_json, encoding="utf-8")
            except OSError as exc:
                _record(
                    result,
                    blocking=True,
                    category="output",
                    feature="case_setup_json",
                    detail=(
                        f"Cannot write case_setup.json: {_type_name(exc)}: "
                        f"{_bounded_text(exc)}"
                    ),
                )
        # OpenFOAM's native face/owner/neighbour topology is directly
        # representable in CFDX CSR. Only emit the solver-ready HDF5 artifact
        # when that topology has been assembled and validated by the adapter.
        if write_csr:
            from cfdx.io.hdf5_writer import write_case_cfdx_h5

            try:
                write_case_cfdx_h5(result, out_dir / "case.cfdx.h5")
            except Exception as exc:  # noqa: BLE001 - recorded, not raised
                _record(
                    result,
                    blocking=True,
                    category="output",
                    feature="case_cfdx_h5",
                    detail=(
                        f"Cannot write case.cfdx.h5: {_type_name(exc)}: "
                        f"{_bounded_text(exc)}"
                    ),
                )
        if write_reports:
            _normalize_gap_report(result)
            report = GapAnalysisReport(result.gap_report)
            (out_dir / "gap_analysis.md").write_text(
                _safe_text(report.to_markdown()), encoding="utf-8"
            )
            (out_dir / "gap_analysis.json").write_text(
                _safe_text(report.to_json()), encoding="utf-8"
            )

    return result


def get_available_adapters() -> list[str]:
    """Return list of available solver adapter names."""
    return list(_ADAPTER_REGISTRY.keys())
