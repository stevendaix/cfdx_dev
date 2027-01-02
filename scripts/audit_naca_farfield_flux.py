"""Inspect prescribed-velocity farfield face fluxes on a matched CFDX HDF5 mesh.

This is a diagnostic, NEVER a convergence/force/GCI certificate. A globally
zero signed mass defect does not mean that each prescribed-velocity boundary
face satisfies its kinematic flux condition.

Fail-closed input contract, aligned on the in-repo producers: a CFDX HDF5
mesh (``boundary_patches`` descriptors ``name:first:count:type`` whose CSR
datasets partition exactly the boundary faces, 16-hex integrity hashes,
integer owner/neighbour datasets) and the C++ face-flux CSV (exact header,
sequential faces, finite geometry and flux on every face, not only the
selected patch).  Inputs are read once from bounded regular files (never
symlink/FIFO), and outputs are published atomically without ever aliasing
an input.  The CSV geometry is not bound to the mesh geometry by this
audit; only connectivity, patch membership and provenance hashes are.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import stat
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import h5py
import numpy as np

__all__ = ["REQUIRED", "analyze", "main"]

REQUIRED = (
    "face",
    "owner",
    "neighbour",
    "cx",
    "cy",
    "cz",
    "sx",
    "sy",
    "sz",
    "mass_flux",
)

# Canonical producer spellings only: no leading zeroes, signs, padding,
# underscores or non-ASCII digits that int()/float() would silently coerce.
_DECIMAL = re.compile(r"(?:0|[1-9][0-9]{0,18})\Z")
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")
_HASH = re.compile(r"[0-9a-f]{16}\Z")
_MAX_FACES = 100_000_000
_MAX_MESH_BYTES = 2 * 1024**3
# A producer row is three short ids plus seven %.17g doubles: < 256 bytes.
_MAX_CSV_BYTES_PER_FACE = 256
_MAX_PATCH_METADATA = 1_000_000
_MAX_PATCH_NAME = 4096


def _as_path(value, label: str) -> Path:
    if not isinstance(value, (str, os.PathLike)):
        raise TypeError(f"{label} must be a path")
    return Path(value)


def _read_regular(path: Path, label: str, cap: int) -> bytes:
    """Read a bounded regular file exactly once; never symlink/FIFO/device.

    The returned bytes are the bytes parsed *and* hashed, so provenance
    cannot describe a different file swapped in after parsing.
    """
    try:
        before = path.lstat()
    except OSError as exc:
        raise ValueError(f"cannot inspect {label}: {path}") from exc
    if stat.S_ISLNK(before.st_mode) or not stat.S_ISREG(before.st_mode):
        raise ValueError(f"{label} must be a regular file, not a symlink: {path}")
    if before.st_size > cap:
        raise ValueError(f"{label} exceeds the {cap}-byte audit bound: {path}")
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise ValueError(f"cannot open {label}: {path}") from exc
    try:
        opened = os.fstat(fd)
        if (opened.st_dev, opened.st_ino) != (before.st_dev, before.st_ino) or not (
            stat.S_ISREG(opened.st_mode)
        ):
            raise ValueError(f"{label} changed while opening it: {path}")
        chunks = []
        remaining = cap + 1
        while remaining > 0:
            block = os.read(fd, min(1024 * 1024, remaining))
            if not block:
                break
            chunks.append(block)
            remaining -= len(block)
    finally:
        os.close(fd)
    payload = b"".join(chunks)
    if len(payload) > cap:
        raise ValueError(f"{label} exceeds the {cap}-byte audit bound: {path}")
    return payload


def _check_parent(path: Path) -> Path:
    parent = path.absolute().parent
    for ancestor in (parent, *parent.parents):
        if ancestor.is_symlink():
            raise ValueError(f"output directory must not be a symlink: {ancestor}")
    parent.mkdir(parents=True, exist_ok=True)
    if not stat.S_ISDIR(parent.stat().st_mode):
        raise ValueError(f"output directory is not a directory: {parent}")
    return parent


def _publish_all(outputs: list[tuple[Path, str]], sources: tuple[Path, ...]) -> None:
    """Atomically publish every output, refusing symlink/alias targets.

    All targets are validated and all temporaries written before any
    replace, so a bad second output cannot leave a fresh first output
    beside a stale second one.
    """
    seen: list[Path] = []
    for path, _ in outputs:
        if path.is_symlink() or (path.exists() and not path.is_file()):
            raise ValueError(f"output must not be a symlink or special file: {path}")
        for other in (*sources, *seen):
            if os.path.abspath(path) == os.path.abspath(other) or (
                path.exists() and other.exists() and os.path.samefile(path, other)
            ):
                raise ValueError("output must not alias an input or another output")
        seen.append(path)
    temporaries: list[tuple[str, Path]] = []
    try:
        for path, payload in outputs:
            parent = _check_parent(path)
            fd, temporary = tempfile.mkstemp(dir=parent, prefix=".farfield-flux-")
            temporaries.append((temporary, parent / path.name))
            with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
                handle.write(payload)
                handle.flush()
                os.fsync(handle.fileno())
        for temporary, destination in temporaries:
            os.replace(temporary, destination)
    except BaseException:
        for temporary, _ in temporaries:
            try:
                os.unlink(temporary)
            except OSError:
                pass
        raise


def _attr_text(value, label: str) -> str:
    if isinstance(value, bytes):
        try:
            value = value.decode("ascii")
        except UnicodeDecodeError as exc:
            raise ValueError(f"mesh {label} is not ASCII") from exc
    if type(value) is not str:
        raise ValueError(f"invalid mesh {label} attribute")
    return value


def _attr_count(value, label: str) -> int:
    # Producers write decimal strings; an exact integer attribute from
    # other CFDX tooling is also accepted, never a float/bool/coercion.
    if isinstance(value, (str, bytes)):
        text = _attr_text(value, label)
        if _DECIMAL.fullmatch(text):
            return int(text)
    elif isinstance(value, (int, np.integer)) and not isinstance(value, bool):
        return int(value)
    raise ValueError(f"invalid mesh {label} attribute")


def _int_dataset(mesh: h5py.File, name: str) -> np.ndarray:
    link = mesh.get(name, getlink=True)
    if type(link) is not h5py.HardLink:
        raise ValueError(f"invalid mesh {name} link")
    dataset = mesh[name]
    if (
        not isinstance(dataset, h5py.Dataset)
        or dataset.ndim != 1
        or dataset.dtype.kind not in "iu"
        or dataset.shape[0] > _MAX_FACES
    ):
        raise ValueError(f"mesh {name} must be a bounded 1-D integer dataset")
    values = dataset[:]
    # Range-check in the stored dtype: a uint64 above int64 max would
    # wrap to a plausible negative (e.g. neighbour -1) on astype.
    if values.size and (int(values.min()) < -(2**63) or int(values.max()) > 2**63 - 1):
        raise ValueError(f"mesh {name} values exceed int64")
    return values.astype(np.int64)


def _patch_name(value, label: str) -> str:
    if (
        type(value) is not str
        or not value
        or len(value) > _MAX_PATCH_NAME
        or any(char in value for char in ":;")
        or any(char.isspace() or ord(char) < 32 for char in value)
    ):
        raise ValueError(f"invalid {label}")
    return value


def _patch_faces(mesh_file: Path, patch: str):
    _patch_name(patch, "boundary patch name")
    payload = _read_regular(mesh_file, "mesh", _MAX_MESH_BYTES)
    try:
        mesh = h5py.File(io.BytesIO(payload), "r")
    except OSError as exc:
        raise ValueError("mesh is not a readable HDF5 file") from exc
    with mesh:
        required = ("owner", "neighbour", "patch_face_offsets", "patch_face_ids")
        attrs = ("n_cells", "n_faces", "mesh_hash", "topology_hash", "boundary_patches")
        if not all(key in mesh for key in required) or not all(
            key in mesh.attrs for key in attrs
        ):
            raise ValueError("mesh does not contain native FV face ownership")
        n_cells = _attr_count(mesh.attrs["n_cells"], "n_cells")
        n_faces = _attr_count(mesh.attrs["n_faces"], "n_faces")
        identity = {
            "n_cells": n_cells,
            "n_faces": n_faces,
            "mesh_hash": _attr_text(mesh.attrs["mesh_hash"], "mesh_hash"),
            "topology_hash": _attr_text(mesh.attrs["topology_hash"], "topology_hash"),
        }
        if not _HASH.fullmatch(identity["mesh_hash"]) or not _HASH.fullmatch(
            identity["topology_hash"]
        ):
            raise ValueError("mesh integrity hashes must be 16 lowercase hex digits")
        owners = _int_dataset(mesh, "owner")
        neighs = _int_dataset(mesh, "neighbour")
        offsets = _int_dataset(mesh, "patch_face_offsets")
        face_ids = _int_dataset(mesh, "patch_face_ids")
        metadata = _attr_text(mesh.attrs["boundary_patches"], "boundary_patches")
    if not 1 <= n_cells <= _MAX_FACES or not 1 <= n_faces <= _MAX_FACES:
        raise ValueError("mesh cell/face counts out of audit bounds")
    if len(owners) != n_faces or len(neighs) != n_faces:
        raise ValueError("mesh face count mismatch")
    if (
        np.any(owners < 0)
        or np.any(owners >= n_cells)
        or np.any(neighs < -1)
        or np.any(neighs >= n_cells)
        or np.any(neighs == owners)
    ):
        raise ValueError("invalid FV face ownership")
    if not metadata or len(metadata) > _MAX_PATCH_METADATA:
        raise ValueError("missing or ambiguous boundary patch metadata")
    # Producer descriptor: name:first_face_id:count:type (type 0..7),
    # with the CSR offsets/ids partitioning exactly the boundary faces.
    entries = []
    for item in metadata.split(";"):
        fields = item.split(":")
        if len(fields) != 4:
            raise ValueError("malformed boundary patch descriptor")
        name = _patch_name(fields[0], "boundary patch descriptor name")
        if not all(_DECIMAL.fullmatch(field) for field in fields[1:]):
            raise ValueError("malformed boundary patch descriptor")
        first, count, patch_type = (int(field) for field in fields[1:])
        if patch_type > 7 or count > n_faces or first > n_faces:
            raise ValueError("malformed boundary patch descriptor")
        entries.append((name, first, count))
    names = [entry[0] for entry in entries]
    if (
        len(set(names)) != len(names)
        or names.count(patch) != 1
        or len(offsets) != len(names) + 1
        or offsets[0] != 0
        or np.any(offsets[1:] < offsets[:-1])
        or offsets[-1] != len(face_ids)
        or np.any(face_ids < 0)
        or np.any(face_ids >= n_faces)
        or not np.array_equal(np.sort(face_ids), np.flatnonzero(neighs == -1))
    ):
        raise ValueError("boundary patch CSR does not partition the boundary faces")
    for index, (_, first, count) in enumerate(entries):
        start, end = int(offsets[index]), int(offsets[index + 1])
        if count != end - start or first != (int(face_ids[start]) if count else 0):
            raise ValueError("boundary patch descriptor disagrees with patch CSR")
    index = names.index(patch)
    selected = [int(f) for f in face_ids[offsets[index] : offsets[index + 1]]]
    if not selected:
        raise ValueError("selected boundary patch is empty")
    return selected, owners, neighs, identity, hashlib.sha256(payload).hexdigest()


def _finite_number(value, label: str) -> float:
    numeric = isinstance(value, (int, float, np.integer, np.floating)) and not (
        isinstance(value, bool)
    )
    if not numeric:
        raise ValueError(f"{label} must be a finite number")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"{label} must be a finite number")
    return result


def _csv_number(token: str, label: str, lineno: int) -> float:
    if len(token) > 32 or not _NUMBER.fullmatch(token):
        raise ValueError(f"invalid {label} on line {lineno}")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {label} on line {lineno}")
    return value


def _fraction_float(value: Fraction, label: str) -> float:
    try:
        result = float(value)
    except OverflowError as exc:
        raise ValueError(f"{label} overflows float64") from exc
    if not math.isfinite(result):
        raise ValueError(f"{label} overflows float64")
    return result


def analyze(
    mesh_file: Path,
    flux_csv: Path,
    *,
    patch: str = "farfield",
    velocity: tuple[float, float, float] = (1.0, 0.0, 0.0),
    density: float = 1.0,
) -> tuple[dict, list[dict]]:
    density = _finite_number(density, "density")
    if density <= 0:
        raise ValueError("density must be positive")
    if type(velocity) not in (tuple, list) or len(velocity) != 3:
        raise ValueError("prescribed velocity must have exactly three components")
    velocity = tuple(
        _finite_number(component, "prescribed velocity") for component in velocity
    )
    mesh_path = _as_path(mesh_file, "mesh")
    flux_path = _as_path(flux_csv, "flux CSV")
    selected, owners, neighs, identity, mesh_sha256 = _patch_faces(mesh_path, patch)
    selected_set = set(selected)
    n_faces = identity["n_faces"]
    payload = _read_regular(
        flux_path, "flux CSV", _MAX_CSV_BYTES_PER_FACE * (n_faces + 1)
    )
    try:
        text = payload.decode("ascii")
    except UnicodeDecodeError as exc:
        raise ValueError("face-flux CSV is not ASCII") from exc
    # The C++ consumer tolerates CRLF; a bare CR or a missing final
    # newline means a truncated or foreign file.
    if not text.endswith("\n"):
        raise ValueError("face-flux CSV is truncated (no final newline)")
    text = text.replace("\r\n", "\n")
    if "\r" in text:
        raise ValueError("malformed face-flux CSV line endings")
    lines = text[:-1].split("\n")
    if len(lines) != n_faces + 1 or lines[0] != ",".join(REQUIRED):
        raise ValueError("face-flux CSV schema or row count mismatch")
    samples = []
    speed = math.hypot(*velocity)
    if True:
        # Exact rational accumulation: float sums/products of huge
        # opposing mismatches used to overflow to inf/nan and still be
        # reported, and rounded Decimal arithmetic loses the mismatch
        # entirely at 1e308 scale.
        sum_error = Fraction(0)
        abs_error = Fraction(0)
        abs_reference = Fraction(0)
        largest = Fraction(-1)
        worst_face = -1
        for fid, line in enumerate(lines[1:]):
            lineno = fid + 2
            fields = line.split(",")
            if len(fields) != len(REQUIRED) or fields[0] != str(fid):
                raise ValueError(f"duplicated, missing, or reordered face id {fid}")
            if not _DECIMAL.fullmatch(fields[1]) or int(fields[1]) != int(owners[fid]):
                raise ValueError(f"face owner mismatch at {fid}")
            neighbour = fields[2]
            if neighbour != str(int(neighs[fid])):
                raise ValueError(f"face neighbour mismatch at {fid}")
            # Every face is parsed, not only the selected patch: garbage
            # or nonfinite geometry elsewhere means a foreign/corrupt CSV.
            values = [
                _csv_number(token, name, lineno)
                for token, name in zip(fields[3:], REQUIRED[3:], strict=True)
            ]
            x, y, z, sx, sy, sz, mass_flux = values
            area = math.hypot(sx, sy, sz)
            if not math.isfinite(area) or area <= 0:
                raise ValueError(f"degenerate area on face {fid}")
            if fid not in selected_set:
                continue
            expected_dec = Fraction(density) * sum(
                Fraction(u) * Fraction(s)
                for u, s in zip(velocity, (sx, sy, sz), strict=True)
            )
            delta_dec = Fraction(mass_flux) - expected_dec
            expected = _fraction_float(expected_dec, "prescribed flux")
            delta = _fraction_float(delta_dec, "flux mismatch")
            relative = (
                _fraction_float(
                    abs(delta_dec)
                    / (Fraction(density) * Fraction(area) * Fraction(speed)),
                    "relative flux mismatch",
                )
                if speed > 0
                else 0.0
            )
            sum_error += delta_dec
            abs_error += abs(delta_dec)
            abs_reference += abs(expected_dec)
            samples.append(
                {
                    "face": fid,
                    "owner": int(fields[1]),
                    "cx": x,
                    "cy": y,
                    "cz": z,
                    "area": area,
                    "mass_flux": mass_flux,
                    "prescribed_flux": expected,
                    "mismatch": delta,
                    "mismatch_rel_face": relative,
                }
            )
            if abs(delta_dec) > largest:
                largest = abs(delta_dec)
                worst_face = fid
        if len(samples) != len(selected):
            raise ValueError("selected patch not fully represented in face CSV")
        worst = next(s for s in samples if s["face"] == worst_face)
        result = {
            "status": "DIAGNOSTIC_ONLY_NOT_PHYSICAL_CERTIFICATE",
            "mesh": identity,
            "patch": patch,
            "selected_face_count": len(samples),
            "density": density,
            "prescribed_velocity": list(velocity),
            "mismatch_sum_signed": _fraction_float(sum_error, "signed mismatch sum"),
            "mismatch_l1": _fraction_float(abs_error, "mismatch L1"),
            "prescribed_flux_l1": _fraction_float(abs_reference, "prescribed flux L1"),
            "mismatch_l1_relative_to_prescribed_flux_l1": _fraction_float(
                abs_error / max(abs_reference, Fraction(1, 10**300)),
                "relative mismatch L1",
            ),
            "mismatch_linf": _fraction_float(largest, "mismatch Linf"),
            "mismatch_worst_face": worst_face,
            "mismatch_worst_relative_to_face_speed": worst["mismatch_rel_face"],
            "worst_face": worst,
            "compatible_to_absolute_1e-10": largest <= Fraction(1, 10**10),
            "provenance": {
                "mesh_sha256": mesh_sha256,
                "flux_sha256": hashlib.sha256(payload).hexdigest(),
            },
            "note": "Signed sum can cancel even when individual faces violate prescribed velocity mass flux",
        }
    return result, sorted(samples, key=lambda s: abs(s["mismatch"]), reverse=True)


def _number_arg(token: str) -> float:
    if len(token) > 32 or not _NUMBER.fullmatch(token):
        raise argparse.ArgumentTypeError(f"invalid number: {token!r}")
    value = float(token)
    if not math.isfinite(value):
        raise argparse.ArgumentTypeError(f"nonfinite number: {token!r}")
    return value


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--mesh", required=True, type=Path)
    parser.add_argument("--flux", required=True, type=Path)
    parser.add_argument("--patch", default="farfield")
    parser.add_argument("--density", type=_number_arg, default=1.0)
    parser.add_argument("--ux", type=_number_arg, default=1.0)
    parser.add_argument("--uy", type=_number_arg, default=0.0)
    parser.add_argument("--uz", type=_number_arg, default=0.0)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--worst-output", type=Path)
    args_list = list(sys.argv[1:] if argv is None else argv)
    if not all(isinstance(token, str) for token in args_list):
        parser.error("arguments must be strings")
    seen = set()
    for token in args_list:
        if token.startswith("--"):
            option = token.split("=", 1)[0]
            if option in seen:
                parser.error(f"duplicate option: {option}")
            seen.add(option)
    args = parser.parse_args(args_list)
    try:
        result, face_rows = analyze(
            args.mesh,
            args.flux,
            patch=args.patch,
            density=args.density,
            velocity=(args.ux, args.uy, args.uz),
        )
        content = json.dumps(result, indent=2, allow_nan=False) + "\n"
        outputs: list[tuple[Path, str]] = []
        if args.output:
            outputs.append((args.output, content))
        if args.worst_output:
            buffer = io.StringIO(newline="")
            writer = csv.DictWriter(
                buffer, fieldnames=list(face_rows[0]), lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(face_rows)
            outputs.append((args.worst_output, buffer.getvalue()))
        if outputs:
            _publish_all(outputs, (args.mesh, args.flux))
        if not args.output:
            print(content, end="")
    except (OSError, ValueError, ArithmeticError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
