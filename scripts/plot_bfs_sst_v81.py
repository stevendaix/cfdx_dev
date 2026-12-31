"""Read-only V81 evidence plots from actual CFDX logs, fail-closed.

Producer contract: ``steady_incompressible_solver.h`` emits one
``BFS_PHASE_V10`` ``SST_TRANSPORT_BEGIN`` (budget/target) and
``SST_TRANSPORT_END`` (committed/converged/iterations/residuals/floor
events) pair per transport; ``sst_solver.h`` emits
``SST_TRANSPORT_DIAGNOSTIC`` only at iteration 1, multiples of 100 and
the final iteration, and ``SST_CELL_BUDGET`` k/omega pairs for one
requested cell at iteration 1, multiples of 100 and the budget, always
with ``qualified=0``.  Only the FIRST private SST transport is read, and
it must be a rejected, nonconverged candidate at the unchanged 1e-8
target.  Anything else -- junk or reordered fields, coerced numbers,
off-cadence rows, inconsistent budget identities, a qualification
claim, symlinked/aliased evidence, a forged mesh -- fails closed
instead of being reinterpreted.

Do not interpret these plots as converged BFS physical results or NASA
validation.  No mesh size is claimed from the logs; the optional HDF5
mesh is checked for the exact 20,540-cell shape its hotspot plot needs,
and plotted cell locations are vertex averages, not centroids.
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import io
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

_MAX_LOG_BYTES = 2 * 1024**3
_MAX_LINE_CHARS = 65536
_MAX_LINES = 1_000_000
_MAX_ITERATION = 10_000_000
_MAX_COUNT = 10**12
_TARGET = 1e-8

# Canonical C++ stream numbers: no plus sign, no underscores, no leading
# zeros, exponent always signed with at least two digits.  inf/nan and
# Python coercions (``1_0``, ``.5``, ``1.``) never match.
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:e[+-][0-9]{2,})?")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)")
_MARKER = re.compile(r"[A-Z][A-Z0-9_]*")
_KEY = re.compile(r"[a-z][a-z0-9_]*")

_CLAIM = re.compile(
    r"(?i)(?:qualified|qualified_bfs|physical_qualified|"
    r"physical_qualification|solver_qualified|solver_qualified_last|"
    r"bfs_qualified|bfs_physically_converged)[\"']?\s*[:=]\s*[\"']?"
    r"(?:true|yes|0*1(?:\.0+)?)\b"
)

_MARKERS = ("BFS_PHASE_V10", "SST_TRANSPORT_DIAGNOSTIC", "SST_CELL_BUDGET")
_MARKER_TOKEN = {
    marker: re.compile(rf"(?<![A-Za-z0-9_]){marker}(?![A-Za-z0-9_])")
    for marker in _MARKERS
}

_BEGIN_FIELDS = ("iteration", "phase", "budget", "target")
_END_FIELDS = (
    "iteration",
    "phase",
    "committed",
    "converged",
    "iterations",
    "k_residual",
    "omega_residual",
    "k_floor_events",
    "omega_floor_events",
)
_DIAGNOSTIC_FIELDS = (
    "iteration",
    "picard_damping",
    "linear_relaxation",
    "dk_inf",
    "domega_inf",
    "dk_relative_global",
    "domega_relative_global",
    "k_reference_scale",
    "omega_reference_scale",
    "k_raw",
    "omega_raw",
    "relative_criterion",
    "k_returned_nonlinear_raw",
    "omega_returned_nonlinear_raw",
    "k_returned_row_scaled",
    "omega_returned_row_scaled",
    "k_local_relative",
    "omega_local_relative",
    "compensated_gate",
    "k_local_compensated",
    "omega_local_compensated",
    "k_local_roundoff_gap",
    "omega_local_roundoff_gap",
    "k_local_worst_cell",
    "omega_local_worst_cell",
    "k_inner_converged",
    "k_linear_status",
    "omega_linear_status",
    "k_linear_relative_before_relaxation",
    "k_linear_relative_after_relaxation",
    "omega_linear_relative_before_relaxation",
    "omega_linear_relative_after_relaxation",
    "finite_events",
    "floor_k",
    "floor_omega",
)
_BUDGET_FIELDS = (
    "iteration",
    "field",
    "cell",
    "convection",
    "diffusion",
    "production",
    "destruction",
    "physical_production",
    "physical_destruction",
    "physical_cross",
    "source_identity_error",
    "local_relative",
    "sum",
    "residual",
    "decomposition_error",
    "div_phi",
    "wall_faces",
    "wall_orth_flux",
    "wall_owner_flux",
    "wall_molecular_flux",
    "qualified",
)
_LINEAR_STATUSES = frozenset(
    {"converged", "max_iter_reached", "diverged", "not_applicable", "unknown"}
)
_ROLES = {
    # role: (budget, iterations, budget cell or None)
    "picard800": (800, 800, None),
    "baseline40": (40, 40, None),
    "molecular40": (40, 40, None),
    "omega_first40": (40, 40, None),
    "k5939": (40, 40, 5939),
    "w6028": (40, 40, 6028),
}
_HOTSPOT_CELLS = (5939, 6028, 20143, 20407, 20507)
_MESH_CELLS = 20540


def _fail(message):
    raise ValueError(message)


def _number(token, field):
    if not isinstance(token, str) or len(token) > 64:
        _fail(f"invalid numeric evidence: {field}")
    if _NUMBER.fullmatch(token) is None:
        _fail(f"invalid numeric evidence: {field}")
    value = float(token)
    mantissa = token.lstrip("-").split("e", 1)[0]
    if not math.isfinite(value) or (
        value == 0.0 and any(char in "123456789" for char in mantissa)
    ):
        _fail(f"invalid numeric evidence: {field}")
    return value


def _count(token, field, maximum=_MAX_COUNT, minimum=0):
    if (
        not isinstance(token, str)
        or len(token) > 19
        or _INTEGER.fullmatch(token) is None
    ):
        _fail(f"invalid integer evidence: {field}")
    value = int(token)
    if value < minimum or value > maximum:
        _fail(f"integer evidence out of bounds: {field}")
    return value


def _flag(token, field):
    if token not in ("0", "1"):
        _fail(f"invalid flag evidence: {field}")
    return token == "1"


def parse_line(line):
    """Parse one strict ``MARKER key=value ...`` producer record."""
    if not isinstance(line, str) or not line or line != line.strip():
        _fail("malformed evidence record")
    tokens = line.split(" ")
    if _MARKER.fullmatch(tokens[0]) is None or len(tokens) < 2:
        _fail("malformed evidence record")
    values = {}
    for token in tokens[1:]:
        key, separator, value = token.partition("=")
        if separator != "=" or _KEY.fullmatch(key) is None or not value or "=" in value:
            _fail("malformed evidence record")
        if key in values:
            _fail("duplicate log field " + key)
        values[key] = value
    return values


def _fields(line, marker, names):
    tokens = line.split(" ")
    if tokens[0] != marker or len(tokens) != len(names) + 1:
        _fail(f"malformed {marker} evidence")
    row = {}
    for token, name in zip(tokens[1:], names, strict=True):
        key, separator, value = token.partition("=")
        if separator != "=" or key != name or not value or "=" in value:
            _fail(f"malformed {marker} evidence")
        row[name] = value
    return row


def get_number(row, name):
    if name not in row:
        _fail("missing native field " + name)
    return _number(row[name], name)


def _read_bounded(path):
    """Read a regular, non-symlink file with size/line caps; no FIFO block."""
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise ValueError(f"cannot open evidence log {path}: {exc}") from exc
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode):
            _fail(f"evidence log is not a regular file: {path}")
        if info.st_size > _MAX_LOG_BYTES:
            _fail(f"evidence log too large: {path}")
        chunks = []
        total = 0
        while True:
            chunk = os.read(fd, 1024 * 1024)
            if not chunk:
                break
            total += len(chunk)
            if total > _MAX_LOG_BYTES:
                _fail(f"evidence log too large: {path}")
            chunks.append(chunk)
    finally:
        os.close(fd)
    try:
        text = b"".join(chunks).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"evidence log is not UTF-8: {path}") from exc
    lines = text.splitlines()
    if len(lines) > _MAX_LINES:
        _fail(f"evidence log has too many lines: {path}")
    if any(len(line) > _MAX_LINE_CHARS for line in lines):
        _fail(f"evidence log line too long: {path}")
    return lines


def _cadence(iterations):
    rows = {1, iterations}
    rows.update(range(100, iterations + 1, 100))
    return sorted(rows)


def _validate_diagnostic(row):
    iteration = _count(row["iteration"], "iteration", _MAX_ITERATION, minimum=1)
    for field in ("picard_damping", "linear_relaxation"):
        if not 0 < _number(row[field], field) <= 1:
            _fail(f"SST {field} out of range")
    for field in (
        "dk_inf",
        "domega_inf",
        "dk_relative_global",
        "domega_relative_global",
        "k_raw",
        "omega_raw",
        "k_returned_nonlinear_raw",
        "omega_returned_nonlinear_raw",
        "k_returned_row_scaled",
        "omega_returned_row_scaled",
        "k_local_relative",
        "omega_local_relative",
        "k_local_compensated",
        "omega_local_compensated",
        "k_local_roundoff_gap",
        "omega_local_roundoff_gap",
        "k_linear_relative_before_relaxation",
        "k_linear_relative_after_relaxation",
        "omega_linear_relative_before_relaxation",
        "omega_linear_relative_after_relaxation",
    ):
        if _number(row[field], field) < 0:
            _fail(f"negative SST diagnostic field {field}")
    for field in ("k_reference_scale", "omega_reference_scale"):
        if _number(row[field], field) <= 0:
            _fail(f"SST {field} is not positive")
    for field in ("relative_criterion", "compensated_gate", "k_inner_converged"):
        _flag(row[field], field)
    for field in ("k_linear_status", "omega_linear_status"):
        if row[field] not in _LINEAR_STATUSES:
            _fail(f"unknown SST linear status in {field}")
    for field in ("k_local_worst_cell", "omega_local_worst_cell"):
        _count(row[field], field, 10**9)
    for field in ("finite_events", "floor_k", "floor_omega"):
        _count(row[field], field)
    # The producer prints the same inner residual twice at equal precision.
    if _number(row["k_raw"], "k_raw") != _number(
        row["k_returned_nonlinear_raw"], "k_returned_nonlinear_raw"
    ) or _number(row["omega_raw"], "omega_raw") != _number(
        row["omega_returned_nonlinear_raw"], "omega_returned_nonlinear_raw"
    ):
        _fail("SST raw and returned residuals disagree")
    return iteration


def _close(left, right, scale):
    return abs(left - right) <= max(1e-14, 1e-9 * scale)


def _validate_budget(row):
    iteration = _count(row["iteration"], "iteration", _MAX_ITERATION, minimum=1)
    if row["field"] not in ("k", "omega"):
        _fail("unknown SST budget field")
    cell = _count(row["cell"], "cell", 10**9)
    if row["qualified"] != "0":
        _fail("SST budget row cannot qualify BFS")
    _count(row["wall_faces"], "wall_faces", 10**6)
    values = {
        field: _number(row[field], field)
        for field in _BUDGET_FIELDS
        if field not in ("iteration", "field", "cell", "wall_faces", "qualified")
    }
    if values["local_relative"] < 0:
        _fail("negative SST budget local_relative")
    if row["field"] == "k" and values["physical_cross"] != 0:
        _fail("k budget carries a physical cross term the producer never emits")
    physical = (
        values["convection"]
        + values["diffusion"]
        + values["physical_production"]
        + values["physical_destruction"]
        + values["physical_cross"]
    )
    scale = sum(
        abs(values[field])
        for field in (
            "convection",
            "diffusion",
            "physical_production",
            "physical_destruction",
            "physical_cross",
            "production",
            "destruction",
            "residual",
            "sum",
        )
    )
    # Identities from sst_cell_discrete_budget / the physical split:
    # sum = conv+diff+production+destruction, decomposition_error =
    # residual-sum, source_identity_error = (production+destruction) -
    # (physical split), and the physical decomposition closes on residual.
    if not _close(physical, values["residual"], scale):
        _fail("SST physical-source decomposition inconsistent")
    recomposed = (
        values["convection"]
        + values["diffusion"]
        + values["production"]
        + values["destruction"]
    )
    if not _close(recomposed, values["sum"], scale):
        _fail("SST budget sum inconsistent")
    if not _close(
        values["residual"] - values["sum"], values["decomposition_error"], scale
    ):
        _fail("SST assembled-residual closure inconsistent")
    source_gap = (values["production"] + values["destruction"]) - (
        values["physical_production"]
        + values["physical_destruction"]
        + values["physical_cross"]
    )
    if not _close(source_gap, values["source_identity_error"], scale):
        _fail("SST budget source identity inconsistent")
    return iteration, cell


def read_native(path):
    lines = _read_bounded(path)
    if any(_CLAIM.search(line) for line in lines):
        _fail("log carries a qualification claim")
    begin = None
    diagnostics = []
    budgets = []
    ends = None
    for line in lines:
        marker = next((m for m in _MARKERS if line.startswith(m + " ")), None)
        if marker is None:
            if any(_MARKER_TOKEN[m].search(line) for m in _MARKERS):
                _fail("evidence marker cited outside a producer record")
            continue
        if marker == "BFS_PHASE_V10":
            tokens = line.split(" ")
            phase = None
            if len(tokens) >= 3 and tokens[2].startswith("phase="):
                phase = tokens[2].removeprefix("phase=")
            if phase == "SST_TRANSPORT_BEGIN":
                if begin is not None or diagnostics or budgets:
                    _fail("missing, repeated or misplaced SST transport begin")
                begin = _fields(line, marker, _BEGIN_FIELDS)
            elif phase == "SST_TRANSPORT_END":
                if begin is None:
                    _fail("SST transport end without begin")
                ends = _fields(line, marker, _END_FIELDS)
                break
            elif "SST_TRANSPORT" in line:
                _fail("malformed BFS_PHASE_V10 SST evidence")
            # Other BFS phases are not this diagnostic's evidence.
        elif marker == "SST_TRANSPORT_DIAGNOSTIC":
            if begin is None:
                _fail("SST diagnostic before transport begin")
            diagnostics.append(_fields(line, marker, _DIAGNOSTIC_FIELDS))
        else:
            if begin is None:
                _fail("SST budget before transport begin")
            budgets.append(_fields(line, marker, _BUDGET_FIELDS))
    if begin is None:
        _fail("missing SST transport begin in " + str(path))
    if ends is None:
        _fail("no complete native SST_TRANSPORT_END in " + str(path))
    if ends["committed"] != "0" or ends["converged"] != "0":
        _fail("this diagnostic plot requires a rejected, nonconverged candidate")
    outer = _count(begin["iteration"], "iteration", _MAX_ITERATION, minimum=1)
    if _count(ends["iteration"], "iteration", _MAX_ITERATION, minimum=1) != outer:
        _fail("SST transport begin/end outer iterations disagree")
    budget = _count(begin["budget"], "budget", _MAX_ITERATION, minimum=1)
    iterations = _count(ends["iterations"], "iterations", _MAX_ITERATION, minimum=1)
    if iterations > budget:
        _fail("SST iterations exceed the transport budget")
    target = _number(begin["target"], "target")
    if target != _TARGET:
        _fail("SST target is not the unchanged 1e-8")
    if not diagnostics:
        _fail("no physical SST diagnostics in native log")
    diag_iterations = [_validate_diagnostic(row) for row in diagnostics]
    if diag_iterations != _cadence(iterations):
        _fail("SST diagnostics are not the producer cadence for this transport")
    for field in ("finite_events", "floor_k", "floor_omega"):
        counts = [_count(row[field], field) for row in diagnostics]
        if counts != sorted(counts):
            _fail(f"SST {field} is not cumulative")
    for end_field, diag_field in (
        ("k_floor_events", "floor_k"),
        ("omega_floor_events", "floor_omega"),
    ):
        if _count(ends[end_field], end_field) != _count(
            diagnostics[-1][diag_field], diag_field
        ):
            _fail("SST floor events disagree between diagnostic and end")
    for end_field, diag_field in (
        ("k_residual", "k_raw"),
        ("omega_residual", "omega_raw"),
    ):
        end_value = _number(ends[end_field], end_field)
        diag_value = _number(diagnostics[-1][diag_field], diag_field)
        if end_value < 0 or abs(end_value - diag_value) > max(
            1e-15, 2e-5 * abs(diag_value)
        ):
            _fail("SST end residual disagrees with the last diagnostic")
    budget_keys = []
    budget_cell = None
    for row in budgets:
        iteration, cell = _validate_budget(row)
        if budget_cell is None:
            budget_cell = cell
        elif cell != budget_cell:
            _fail("SST budgets mix requested cells")
        if iteration not in _cadence(budget) or iteration > iterations:
            _fail("SST budget row is off the producer cadence")
        budget_keys.append((iteration, row["field"]))
    expected_pairs = []
    seen_iterations = sorted({it for it, _ in budget_keys})
    for it in seen_iterations:
        expected_pairs += [(it, "k"), (it, "omega")]
    if budget_keys != expected_pairs:
        _fail("SST budgets are not complete ordered k/omega pairs")
    return {
        "target": target,
        "budget": budget,
        "iterations": iterations,
        "outer_iteration": outer,
        "budget_cell": budget_cell,
        "diagnostics": diagnostics,
        "budgets": budgets,
        "end": ends,
        "log": str(path),
    }


def analyze_logs(logs):
    if set(logs) != set(_ROLES):
        _fail("exactly the six named native SST logs are required")
    inodes = set()
    for path in logs.values():
        try:
            info = os.stat(path, follow_symlinks=False)
        except OSError as exc:
            raise ValueError(f"cannot stat evidence log {path}: {exc}") from exc
        identity = (info.st_dev, info.st_ino)
        if identity in inodes:
            _fail("the same log file cannot stand in for two runs")
        inodes.add(identity)
    results = {key: read_native(path) for key, path in logs.items()}
    for role, (budget, iterations, cell) in _ROLES.items():
        result = results[role]
        if result["budget"] != budget or result["iterations"] != iterations:
            _fail(f"{role} log is not a {budget}-iteration transport")
        if cell is not None:
            keys = [(int(r["iteration"]), r["field"]) for r in result["budgets"]]
            if result["budget_cell"] != cell or keys != [
                (1, "k"),
                (1, "omega"),
                (40, "k"),
                (40, "omega"),
            ]:
                _fail(f"{role} log lacks the exact cell {cell} budget pairs")
    return results


def _atomic_write(path, payload):
    """Write bytes via a same-directory temp file; refuse symlink targets."""
    path = Path(path)
    if path.is_symlink():
        _fail(f"refusing to write through symlink {path}")
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=path.name + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(payload)
        os.replace(tmp, path)
    except BaseException:
        with contextlib.suppress(OSError):
            os.unlink(tmp)
        raise


def export_csv(path, data):
    if not data:
        _fail("empty CSV")
    keys = list(data[0].keys())
    if not keys or any(list(row.keys()) != keys for row in data):
        _fail("heterogeneous CSV rows")
    for row in data:
        for value in row.values():
            if isinstance(value, str) and value[:1] in ("=", "@", "\t", "\r"):
                _fail("CSV value would be read as a formula")
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=keys)
    writer.writeheader()
    writer.writerows(data)
    _atomic_write(path, buffer.getvalue().encode("utf-8"))


def _mesh_centers(mesh_path):
    """Vertex-average locations of the hotspot cells in the exact mesh."""
    import h5py
    import numpy as np

    path = Path(mesh_path)
    try:
        info = os.stat(path, follow_symlinks=False)
    except OSError as exc:
        raise ValueError(f"cannot stat mesh {path}: {exc}") from exc
    if not stat.S_ISREG(info.st_mode) or path.is_symlink():
        _fail("mesh is not a regular file")
    if info.st_size > 4 * 1024**3:
        _fail("mesh file too large")
    try:
        with h5py.File(path, "r") as handle:
            n_cells = handle.attrs.get("n_cells")
            if (
                isinstance(n_cells, bool)
                or not isinstance(n_cells, (int, np.integer))
                or int(n_cells) != _MESH_CELLS
            ):
                _fail("hotspot map requires actual 20,540-cell BFS mesh")
            datasets = {}
            for name in (
                "points",
                "cell_offsets",
                "cell_faces",
                "face_offsets",
                "face_vertices",
            ):
                if name not in handle:
                    _fail(f"mesh lacks dataset {name}")
                dataset = handle[name]
                if dataset.size > 50_000_000:
                    _fail(f"mesh dataset {name} too large")
                datasets[name] = dataset[:]
    except ValueError:
        raise
    except Exception as exc:  # h5py raises OSError/KeyError on forged files
        raise ValueError(f"unreadable mesh {path}: {exc}") from exc
    points = datasets["points"]
    cell_offsets = datasets["cell_offsets"]
    cell_faces = datasets["cell_faces"]
    face_offsets = datasets["face_offsets"]
    face_vertices = datasets["face_vertices"]
    for name, array in datasets.items():
        if not np.issubdtype(array.dtype, np.number) or np.issubdtype(
            array.dtype, np.complexfloating
        ):
            _fail(f"mesh dataset {name} is not real numeric")
    if points.ndim != 2 or points.shape[1] not in (2, 3) or points.shape[0] == 0:
        _fail("mesh points have an unexpected shape")
    if not np.all(np.isfinite(points)):
        _fail("mesh points are not finite")
    for name, offsets, values in (
        ("cell_offsets", cell_offsets, cell_faces),
        ("face_offsets", face_offsets, face_vertices),
    ):
        if offsets.ndim != 1 or values.ndim != 1 or len(offsets) == 0:
            _fail(f"mesh {name} has an unexpected shape")
        if not np.issubdtype(offsets.dtype, np.integer) or not np.issubdtype(
            values.dtype, np.integer
        ):
            _fail(f"mesh {name} is not integer connectivity")
        if offsets[0] != 0 or offsets[-1] != len(values):
            _fail(f"mesh {name} does not span its connectivity")
        if np.any(np.diff(offsets.astype(np.int64)) < 0):
            _fail(f"mesh {name} is not monotonic")
    if len(cell_offsets) != _MESH_CELLS + 1:
        _fail("mesh cell_offsets does not match 20,540 cells")
    if len(cell_faces) and (
        cell_faces.min() < 0 or cell_faces.max() >= len(face_offsets) - 1
    ):
        _fail("mesh cell_faces index out of range")
    if len(face_vertices) and (
        face_vertices.min() < 0 or face_vertices.max() >= points.shape[0]
    ):
        _fail("mesh face_vertices index out of range")
    centers = {}
    for cell in _HOTSPOT_CELLS:
        faces = cell_faces[cell_offsets[cell] : cell_offsets[cell + 1]]
        if len(faces) == 0:
            _fail(f"mesh hotspot cell {cell} has no faces")
        vertices = np.unique(
            np.concatenate(
                [face_vertices[face_offsets[f] : face_offsets[f + 1]] for f in faces]
            )
        )
        if len(vertices) == 0:
            _fail(f"mesh hotspot cell {cell} has no vertices")
        center = points[vertices].mean(axis=0) / 0.0127
        if not np.all(np.isfinite(center)):
            _fail(f"mesh hotspot cell {cell} location is not finite")
        centers[cell] = center
    return centers


def _render(fig):
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=165)
    return buffer.getvalue()


def _write_outputs(out, outputs, inputs):
    """Publish all outputs, or none; never overwrite an input via alias."""
    if out.is_symlink():
        _fail("output directory is a symlink")
    input_inodes = set()
    for path in inputs:
        info = os.stat(path, follow_symlinks=False)
        input_inodes.add((info.st_dev, info.st_ino))
    for name in outputs:
        target = out / name
        if target.is_symlink():
            _fail(f"refusing to write through symlink {target}")
        if target.exists():
            info = os.stat(target, follow_symlinks=False)
            if not stat.S_ISREG(info.st_mode):
                _fail(f"output {target} is not a regular file")
            if (info.st_dev, info.st_ino) in input_inodes:
                _fail(f"output {target} aliases an input log")
    out.mkdir(parents=True, exist_ok=True)
    if out.is_symlink() or not out.is_dir():
        _fail("output directory is not a directory")
    staged = {}
    backups = {}
    published = []
    try:
        for name, payload in outputs.items():
            fd, tmp = tempfile.mkstemp(dir=out, prefix=name + ".", suffix=".tmp")
            staged[name] = tmp
            with os.fdopen(fd, "wb") as handle:
                handle.write(payload)
        for name in outputs:
            target = out / name
            if target.exists():
                fd, backup = tempfile.mkstemp(dir=out, prefix=name + ".", suffix=".bak")
                os.close(fd)
                os.replace(target, backup)
                backups[name] = backup
            os.replace(staged[name], target)
            del staged[name]
            published.append(name)
    except BaseException:
        for name in published:
            with contextlib.suppress(OSError):
                os.unlink(out / name)
        for name, backup in backups.items():
            with contextlib.suppress(OSError):
                os.replace(backup, out / name)
        raise
    finally:
        for tmp in list(staged.values()) + list(backups.values()):
            with contextlib.suppress(OSError):
                os.unlink(tmp)


def _build_outputs(data, logs, centers):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    outputs = {}
    baseline = data["picard800"]
    d = baseline["diagnostics"]
    t = baseline["target"]
    x = [int(row["iteration"]) for row in d]
    fig, ax = plt.subplots(figsize=(10.6, 6.2))
    for field, label in [
        ("k_returned_row_scaled", "k: full reassembly"),
        ("omega_returned_row_scaled", "omega: full reassembly"),
        ("dk_inf", "delta k"),
        ("domega_inf", "delta omega"),
    ]:
        ax.semilogy(
            x,
            [get_number(row, field) / t for row in d],
            "-o",
            label=label,
            markersize=4,
        )
    ax.axhline(1, ls="--", color="black", lw=1, label="existing acceptance threshold")
    ax.set(
        xlabel="SST private subcycle (NOT committed)",
        ylabel="Defect / unchanged 1e-8 target",
        title="CFDX V81: distance to SST acceptance (first rejected transport)",
    )
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8)
    fig.tight_layout()
    outputs["01_distance_to_sst_acceptance.png"] = _render(fig)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(10, 5.7))
    for field, label in [
        ("k_local_relative", "k local FV residual"),
        ("omega_local_relative", "omega local FV residual"),
    ]:
        ax.semilogy(x, [get_number(row, field) for row in d], "-o", label=label)
    ax.axhline(
        t, color="black", ls="--", lw=1, label="unchanged tolerance (reference only)"
    )
    ax.set(
        xlabel="SST private subcycle",
        ylabel="Local normalized residual",
        title="Native reassembled residuals; no outer state accepted",
    )
    ax.grid(True, which="both", alpha=0.25)
    ax.legend()
    fig.tight_layout()
    outputs["02_local_residuals_v81.png"] = _render(fig)
    plt.close(fig)
    variants = ["baseline40", "molecular40", "omega_first40"]
    names = ["V81 base", "Molecular wall Gamma", "Omega first"]
    initial = data["baseline40"]["diagnostics"][-1]
    fields = ["k_returned_row_scaled", "omega_returned_row_scaled"]
    ratios = []
    for field in fields:
        denominator = get_number(initial, field)
        if denominator <= 0:
            _fail(f"baseline40 {field} is zero; sensitivity ratio undefined")
        ratios.append(
            [
                get_number(data[k]["diagnostics"][-1], field) / denominator
                for k in variants
            ]
        )
    fig, ax = plt.subplots(figsize=(10.4, 5.8))
    for j, field in enumerate(fields):
        for i, value in enumerate(ratios[j]):
            ax.bar(j * 4 + i, value, width=0.75, label=names[i] if j == 0 else None)
            ax.text(
                j * 4 + i,
                value + 0.009,
                f"{(value - 1) * 100:+.2f}%",
                ha="center",
                fontsize=9,
            )
    ax.set(
        xticks=[1, 5],
        xticklabels=["k physical row defect", "omega physical row defect"],
        ylabel="At 40 private iterations / V81 baseline",
        ylim=(0, max(1.12, 1.15 * max(max(row) for row in ratios))),
        title="Native controlled sensitivity at 40 subcycles",
    )
    ax.axhline(1, color="black", ls="--", lw=1)
    ax.legend()
    fig.tight_layout()
    outputs["03_sst_options_40_subcycles.png"] = _render(fig)
    plt.close(fig)
    labels = [
        "convection",
        "diffusion",
        "physical_production",
        "physical_destruction",
        "physical_cross",
    ]
    for ident, field, source, name in [
        ("k5939", "k", "k5939", "04_k_near_wall_budget.png"),
        ("w6028", "omega", "w6028", "05_omega_second_layer_budget.png"),
    ]:
        rows = [r for r in data[source]["budgets"] if r["field"] == field]
        # Scale each iteration independently: for omega at cell 6028, the
        # first-iteration destruction is >8e3 whereas iteration 40 is ~142.
        # A shared axis would visually erase the physically important +/-142
        # cancellation. This is a budget comparison, NOT a convergence plot.
        fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.8), sharey=False)
        for ax, row in zip(axes, rows, strict=True):
            vals = [get_number(row, label) for label in labels]
            ax.bar(range(5), vals, width=0.7)
            ax.set(
                xticks=range(5),
                xticklabels=[
                    "Convection",
                    "Diffusion",
                    "Production",
                    "Destruction",
                    "Cross",
                ],
            )
            ax.tick_params(axis="x", labelrotation=23, labelsize=9)
            ax.set_ylabel("Signed FV contribution [native units]")
            residual = get_number(row, "residual")
            rel = get_number(row, "local_relative")
            ax.set_title(
                f"Private iteration {row['iteration']}\n"
                f"Signed residual={residual:.3e}, local ratio={rel:.3e}",
                fontsize=10,
            )
            ax.axhline(0, color="black", lw=0.8)
            ax.grid(True, axis="y", alpha=0.2)
        fig.suptitle(
            f"CFDX {field} signed sources: cell {data[source]['budget_cell']}; "
            "independent vertical scales, no accepted state"
        )
        fig.tight_layout()
        outputs[name] = _render(fig)
        plt.close(fig)
    # A dimensionally grounded viscous-wall estimate from assumed reference
    # values (not read from the logs or mesh); the omega max is NOT a wall
    # value certificate and is NEVER interpreted as complete wall equivalence.
    nu = 1.56e-5
    distance = 5.808688154e-6
    omega_expected = 6 * nu / (0.075 * distance**2)
    omega_observed = get_number(d[0], "omega_reference_scale")
    fig, ax = plt.subplots(figsize=(8, 5.5))
    ax.bar(
        [
            "Viscous wall estimate (assumed nu/distance)",
            "CFDX omega field scale (iter 1)",
        ],
        [omega_expected, omega_observed],
    )
    ax.set(
        ylabel="omega [1/s]",
        title="Very high omega vs assumed fine wall spacing; not alone an instability",
    )
    ax.tick_params(axis="x", labelrotation=8)
    fig.tight_layout()
    outputs["06_viscous_wall_scale.png"] = _render(fig)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(10.2, 5.6))
    ax.semilogy(
        x,
        [get_number(r, "k_reference_scale") for r in d],
        "-o",
        label="k: reported field scale",
    )
    ax.axhline(
        0.00109,
        ls="--",
        color="black",
        label="assumed k inlet/initial = 0.00109 m2/s2 (reference)",
    )
    ax.set(
        xlabel="SST private subcycle (not a global steady solution)",
        ylabel="Reported field scale k [m2/s2]",
        title="Kinetic energy scale before SST can converge",
    )
    ax.grid(True, which="both", alpha=0.25)
    ax.legend()
    fig.tight_layout()
    outputs["07_k_field_scale.png"] = _render(fig)
    plt.close(fig)
    if centers is not None:
        fig, axes = plt.subplots(2, 1, figsize=(11.4, 7.7))
        for ax in axes:
            ax.grid(True, alpha=0.2)
            ax.set_xlabel("x / H")
        ax = axes[0]
        ax.axhline(9, ls="--", color="black", lw=1)
        for c in (20143, 20407, 20507):
            xy = centers[c]
            ax.scatter([xy[0]], [xy[1]], s=55)
            ax.annotate(
                f"cell {c}",
                (xy[0], xy[1]),
                xytext=(5, 10),
                textcoords="offset points",
                fontsize=9,
            )
        ax.set(
            xlim=(-5, 50),
            ylim=(8.96, 9.006),
            ylabel="y / H",
            title="Early/late hotspots along the upper wall",
        )
        ax = axes[1]
        ax.axhline(0, ls="--", color="black", lw=1)
        for c in (5939, 6028):
            xy = centers[c]
            ax.scatter([xy[0]], [xy[1]], s=55)
            ax.annotate(
                f"cell {c}",
                (xy[0], xy[1]),
                xytext=(8, 10),
                textcoords="offset points",
                fontsize=9,
            )
        ax.set(
            xlim=(4.5, 10),
            ylim=(-0.0004, 0.007),
            ylabel="y / H",
            title="Hotspots near the lower-wall reattachment region",
        )
        fig.suptitle(
            "CFDX BFS 20,540-cell HDF5 vertex-average locations "
            "(not centroids, not a converged field)"
        )
        fig.tight_layout()
        outputs["08_native_hotspot_locations.png"] = _render(fig)
        plt.close(fig)
    table = []
    for key, r in data.items():
        z = r["diagnostics"][-1]
        table.append(
            {
                "run": key,
                "iteration": z["iteration"],
                "k_row_scaled": z["k_returned_row_scaled"],
                "omega_row_scaled": z["omega_returned_row_scaled"],
                "k_local": z["k_local_relative"],
                "omega_local": z["omega_local_relative"],
                "dk": z["dk_inf"],
                "domega": z["domega_inf"],
                "transport_converged": r["end"]["converged"],
                "transport_committed": r["end"]["committed"],
            }
        )
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=list(table[0].keys()))
    writer.writeheader()
    writer.writerows(table)
    outputs["native_sst_comparison_v81.csv"] = buffer.getvalue().encode("utf-8")
    outputs["evidence_legend.json"] = json.dumps(
        {
            "source_kind": "CFDX native stderr, first private SST transport only",
            "first_transport_converged": False,
            "first_transport_committed": 0,
            "physical_comparison_valid": False,
            "target": t,
            "assumed_wall_distance_m": distance,
            "assumed_kinematic_viscosity_m2_s": nu,
            "assumptions_source": "hardcoded reference values, not read from "
            "the logs or the mesh",
            "runs": {
                k: {
                    "budget": r["budget"],
                    "iterations": r["iterations"],
                    "budget_cell": r["budget_cell"],
                }
                for k, r in data.items()
            },
            "logs": {k: str(v) for k, v in logs.items()},
        },
        indent=2,
    ).encode("utf-8")
    return outputs


def main(argv=None):
    ap = argparse.ArgumentParser(allow_abbrev=False)
    ap.add_argument("--picard800", required=True)
    ap.add_argument("--baseline40", required=True)
    ap.add_argument("--molecular40", required=True)
    ap.add_argument("--omega-first40", required=True)
    ap.add_argument("--budget-k40", required=True)
    ap.add_argument("--budget-omega40", required=True)
    ap.add_argument(
        "--mesh", default=None, help="Real BFS 20,540-cell native HDF5 mesh"
    )
    ap.add_argument("--output-dir", required=True)
    args = ap.parse_args(argv)
    logs = {
        "picard800": args.picard800,
        "baseline40": args.baseline40,
        "molecular40": args.molecular40,
        "omega_first40": args.omega_first40,
        "k5939": args.budget_k40,
        "w6028": args.budget_omega40,
    }
    try:
        # Validate everything before creating or touching the output dir.
        data = analyze_logs(logs)
        centers = _mesh_centers(args.mesh) if args.mesh else None
        outputs = _build_outputs(data, logs, centers)
        inputs = list(logs.values()) + ([args.mesh] if args.mesh else [])
        _write_outputs(Path(args.output_dir), outputs, inputs)
    except (ValueError, OSError) as exc:
        print(f"plot_bfs_sst_v81: {exc}", file=sys.stderr)
        return 1
    print(
        json.dumps(
            {
                "plots": 8 if args.mesh else 7,
                "rows": len(data),
                "target": data["picard800"]["target"],
                "native_rejected": True,
            }
        )
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
