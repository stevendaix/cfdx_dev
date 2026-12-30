"""Exact cell-volume overlap remapping on verified axis-aligned hexahedra.

This is an explicitly limited conservative method, not a general polyhedral
intersector. Only closed, 6-face, 8-corner Cartesian boxes are accepted.
Unknown, skewed, non-closed and incompatible grids fail rather than falling
back to nearest-neighbour interpolation. Intensive cell-average scalars only.
"""

from __future__ import annotations

import math
import os
import unicodedata
from dataclasses import asdict, dataclass
from pathlib import Path

import h5py
import numpy as np

from .progressive_fields import _field
from .simulation_compare import (
    IncompatibleSimulations,
    _validated_time,
    _validated_units,
)

_MAX_CELLS = 4096
_MAX_PAIRS = 2_000_000
_MAX_INPUT_BYTES = 64 * 1024 * 1024
_TOPOLOGY = ("points", "face_offsets", "face_vertices", "cell_offsets", "cell_faces")


@dataclass(frozen=True)
class ConservativeRemapReport:
    field: str
    units: str
    source_cells: int
    target_cells: int
    method: str
    physical_time: float | None
    source_integral: float
    target_integral: float
    mapped_integral: float
    relative_conservation_error: float
    l2_difference: float
    linf_difference: float
    certificate: bool = False

    def __post_init__(self) -> None:
        for label, value in (
            ("field", self.field),
            ("units", self.units),
            ("method", self.method),
        ):
            if not isinstance(value, str):
                raise ValueError(f"remap report {label} must be nonempty text")  # noqa: TRY004
            try:
                # Normalize through the C encoder so a hostile str subclass
                # cannot override encode/strip during validation or later.
                text = str.encode(value, "utf-8").decode("utf-8")
            except UnicodeEncodeError:
                raise ValueError(
                    f"remap report {label} must be valid UTF-8 text"
                ) from None
            if not text.strip() or any(
                unicodedata.category(char) in {"Cc", "Cf", "Cs"}
                or char in "\u2028\u2029"
                for char in text
            ):
                raise ValueError(f"remap report {label} must be nonempty clean text")
            object.__setattr__(self, label, text)
        for label, value in (
            ("source_cells", self.source_cells),
            ("target_cells", self.target_cells),
        ):
            if isinstance(value, bool) or not isinstance(value, int):
                raise ValueError(f"remap report {label} must be a positive integer")  # noqa: TRY004
            # Exact int via the C slot: a hostile subclass cannot override it.
            count = int.__int__(value)
            if count < 1 or count > 2**63 - 1:
                raise ValueError(f"remap report {label} must be a positive integer")
            object.__setattr__(self, label, count)
        if self.physical_time is not None:
            object.__setattr__(
                self,
                "physical_time",
                _finite_float(self.physical_time, "physical_time"),
            )
        for label in (
            "source_integral",
            "target_integral",
            "mapped_integral",
            "relative_conservation_error",
            "l2_difference",
            "linf_difference",
        ):
            object.__setattr__(self, label, _finite_float(getattr(self, label), label))
        for label in (
            "relative_conservation_error",
            "l2_difference",
            "linf_difference",
        ):
            if getattr(self, label) < 0:
                raise ValueError(f"remap report {label} must be nonnegative")
        if not isinstance(self.certificate, bool):
            raise ValueError("remap report certificate must be a bool")  # noqa: TRY004

    def to_dict(self) -> dict:
        return asdict(self)


def _finite_float(value: object, label: str) -> float:
    if isinstance(value, bool):
        raise ValueError(f"remap report {label} must be a finite number")  # noqa: TRY004
    try:
        if isinstance(value, float):
            # C slot: a hostile float subclass cannot override __float__.
            result = float.__float__(value)
        elif isinstance(value, int):
            result = float(int.__int__(value))
        else:
            # numpy scalars expose __float__ but are not int/float subclasses
            result = float(value.__float__())  # type: ignore[union-attr]
    except Exception:  # noqa: BLE001 - a hostile __float__ is invalid input
        raise ValueError(f"remap report {label} must be a finite number") from None
    if not math.isfinite(result):
        raise ValueError(f"remap report {label} must be a finite number")
    return result


def _volume_terms(sizes: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Cell volumes as mantissa * 2**exponent, immune to over/underflow."""
    mantissas = np.ones(len(sizes))
    exponents = np.zeros(len(sizes), dtype=np.int64)
    for axis in range(3):
        axis_mantissa, axis_exponent = np.frexp(sizes[:, axis])
        mantissas *= axis_mantissa
        exponents += axis_exponent
    mantissas, extra = np.frexp(mantissas)
    return mantissas, exponents + extra


def _scaled_integral(
    mantissas: np.ndarray,
    exponents: np.ndarray,
    values: np.ndarray,
    volume_exponent: int,
    value_exponent: int,
) -> tuple[float, float]:
    """Integral and absolute integral, both scaled by 2**-(vol+value exp)."""
    weights = np.ldexp(mantissas, exponents - volume_exponent)
    scaled_values = np.ldexp(values, -value_exponent)
    terms = weights * scaled_values
    return (
        math.fsum(float(term) for term in terms),
        math.fsum(float(abs(term)) for term in terms),
    )


def _unscale(scaled: float, exponent: int, label: str) -> float:
    try:
        result = math.ldexp(scaled, exponent)
    except OverflowError:
        raise IncompatibleSimulations(
            f"{label} is not representable as a finite float"
        ) from None
    if not math.isfinite(result):
        raise IncompatibleSimulations(f"{label} is not representable as a finite float")
    return result


def _safe_geometry(h5: h5py.File) -> tuple[np.ndarray, np.ndarray]:
    datasets: dict[str, h5py.Dataset] = {}
    byte_total = 0
    for key in _TOPOLOGY:
        if not isinstance(h5.get(key, getlink=True), h5py.HardLink):
            raise IncompatibleSimulations(f"untrusted geometry: {key}")
        dset = h5.get(key)
        if not isinstance(dset, h5py.Dataset) or dset.is_virtual or dset.external:
            raise IncompatibleSimulations(f"untrusted geometry dataset: {key}")
        if (
            dset.dtype.kind not in ("f" if key == "points" else "iu")
            or dset.dtype.itemsize > 8
        ):
            raise IncompatibleSimulations(f"unsupported geometry type: {key}")
        if dset.ndim != (2 if key == "points" else 1):
            raise IncompatibleSimulations(f"unsupported geometry rank: {key}")
        if (
            dset.chunks is not None
            and math.prod(dset.chunks) * dset.dtype.itemsize > 8 * 1024 * 1024
        ):
            raise IncompatibleSimulations("geometry HDF5 chunk exceeds memory budget")
        byte_total += dset.size * dset.dtype.itemsize
        datasets[key] = dset
    if byte_total > _MAX_INPUT_BYTES:
        raise IncompatibleSimulations(
            "geometry exceeds conservative remap memory budget"
        )
    points = np.asarray(datasets["points"][:], dtype=np.float64)
    if points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all():
        raise IncompatibleSimulations("invalid 3D mesh points")
    fo = np.asarray(datasets["face_offsets"][:], dtype=np.int64)
    fv = np.asarray(datasets["face_vertices"][:], dtype=np.int64)
    co = np.asarray(datasets["cell_offsets"][:], dtype=np.int64)
    cf = np.asarray(datasets["cell_faces"][:], dtype=np.int64)
    n_cells = len(co) - 1
    if n_cells < 1 or n_cells > _MAX_CELLS:
        raise IncompatibleSimulations(
            "conservative remapping limited to 4096 cells per mesh"
        )
    if (
        len(fo) < 2
        or fo[0] != 0
        or fo[-1] != len(fv)
        or co[0] != 0
        or co[-1] != len(cf)
        or (np.diff(fo) < 0).any()
        or (np.diff(co) < 0).any()
        or (fv < 0).any()
        or (fv >= len(points)).any()
        or (cf < 0).any()
        or (cf >= len(fo) - 1).any()
    ):
        raise IncompatibleSimulations("broken cell/face connectivity")
    low = np.empty((n_cells, 3))
    high = np.empty((n_cells, 3))
    for cell in range(n_cells):
        faces = cf[co[cell] : co[cell + 1]]
        if len(faces) != 6 or len(set(map(int, faces))) != 6:
            raise IncompatibleSimulations(
                "remapping requires six distinct quadrilateral faces"
            )
        verts = []
        for fid in faces:
            ids = fv[fo[fid] : fo[fid + 1]]
            if len(ids) != 4 or len(set(map(int, ids))) != 4:
                raise IncompatibleSimulations(
                    "cell face must have four distinct vertices"
                )
            verts.extend(map(int, ids))
        unique = sorted(set(verts))
        if len(unique) != 8:
            raise IncompatibleSimulations("cell must have exactly eight corners")
        coordinates = points[unique]
        lo, hi = coordinates.min(axis=0), coordinates.max(axis=0)
        if not np.all(hi > lo):
            raise IncompatibleSimulations("zero-volume or inverted Cartesian cell")
        size = hi - lo
        if not np.isfinite(size).all():
            raise IncompatibleSimulations("Cartesian cell extent is not representable")
        # Per-axis tolerance: a global epsilon rejects thin plates and
        # anisotropic cells whose small axis is below the large axis scale.
        eps = size * 1e-10
        corners = set()
        for point in coordinates:
            bits = []
            for axis in range(3):
                if abs(point[axis] - lo[axis]) <= eps[axis]:
                    bits.append(0)
                elif abs(point[axis] - hi[axis]) <= eps[axis]:
                    bits.append(1)
                else:
                    raise IncompatibleSimulations(
                        "non-Cartesian hexahedron; no conservative map"
                    )
            corners.add(tuple(bits))
        if len(corners) != 8:
            raise IncompatibleSimulations("duplicate hexahedron corner")
        checked_faces = set()
        for fid in faces:
            face_points = points[fv[fo[fid] : fo[fid + 1]]]
            axes = [
                (axis, side)
                for axis in range(3)
                for side, value in ((0, lo[axis]), (1, hi[axis]))
                if np.all(np.abs(face_points[:, axis] - value) <= eps[axis])
            ]
            if len(axes) != 1:
                raise IncompatibleSimulations("invalid Cartesian face plane")
            checked_faces.add(axes[0])
        if len(checked_faces) != 6:
            raise IncompatibleSimulations("missing or duplicate Cartesian face")
        low[cell], high[cell] = lo, hi
    return low, high


def _unit_and_time(a: h5py.File, b: h5py.File, da, db) -> tuple[str, float | None]:
    u1 = _validated_units(da.attrs.get("units"))
    u2 = _validated_units(db.attrs.get("units"))
    if u1 != u2:
        raise IncompatibleSimulations("field units missing or incompatible")
    times = [_validated_time(h.attrs.get("physical_time")) for h in (a, b)]
    if (times[0] is None) != (times[1] is None) or (
        times[0] is not None and times[0] != times[1]
    ):
        raise IncompatibleSimulations("physical times incompatible")
    return u1, times[0]


def _checked_path(value: object, label: str) -> Path:
    """Resolve a remap input path exactly once, as clean exact text.

    Calling ``os.fspath`` separately for validation and for ``Path(...)``
    let a flip-flopping PathLike validate one value and open another
    (bytes/NUL results then crashed with raw TypeError/ValueError), and a
    hostile ``__fspath__`` or ``str`` subclass escaped as RuntimeError.
    Blank text silently became ``"."`` and NUL/control text reported a
    misleading raw OSError/ValueError instead of the refusal contract.
    Mirrors the convex remap entry point.
    """
    if not isinstance(value, (str, os.PathLike)):
        raise IncompatibleSimulations(
            f"conservative remap {label} must be a string path"
        )
    try:
        raw = os.fspath(value)
    except Exception:  # noqa: BLE001 - a hostile __fspath__ is invalid input
        raise IncompatibleSimulations(
            f"conservative remap {label} must be a string path"
        ) from None
    if not isinstance(raw, str):
        raise IncompatibleSimulations(
            f"conservative remap {label} must be a string path"
        )
    try:
        text = str.encode(raw, "utf-8").decode("utf-8")
    except UnicodeEncodeError:
        raise IncompatibleSimulations(
            f"conservative remap {label} must be valid UTF-8 text"
        ) from None
    if (
        not text.strip()
        or len(text) > 4096
        or any(
            unicodedata.category(char) in {"Cc", "Cf", "Cs"} or char in "\u2028\u2029"
            for char in text
        )
    ):
        raise IncompatibleSimulations(
            f"conservative remap {label} must be a non-empty clean string path"
        )
    return Path(text)


def _checked_field(value: object) -> str:
    """Field name as exact text, under the same refusal contract."""
    if not isinstance(value, str):
        raise IncompatibleSimulations(
            "field must be an absolute /fields/... HDF5 dataset path"
        )
    try:
        text = str.encode(value, "utf-8").decode("utf-8")
    except UnicodeEncodeError:
        raise IncompatibleSimulations("field must be valid UTF-8 text") from None
    if not text.startswith("/fields/") or ".." in Path(text).parts:
        raise IncompatibleSimulations(
            "field must be an absolute /fields/... HDF5 dataset path"
        )
    return text


def conservative_box_remap(
    source: str | Path, target: str | Path, field: str
) -> tuple[np.ndarray, ConservativeRemapReport]:
    """Volume-weighted exact overlap; target is never overwritten.

    Returns target cell averages mapped from source, and comparison against
    the target's existing field (same name/units/time). Both meshes must cover
    the same domain and be non-overlapping Cartesian box partitions.
    """
    source = _checked_path(source, "source")
    target = _checked_path(target, "target")
    field = _checked_field(field)
    if source.is_symlink() or target.is_symlink():
        raise IncompatibleSimulations("conservative remap refuses symbolic-link files")

    def signature(path):
        stat = path.stat()
        if not path.is_file():
            raise IncompatibleSimulations(
                "conservative remap inputs must be regular files"
            )
        return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns

    before = signature(source), signature(target)
    with h5py.File(source, "r") as a, h5py.File(target, "r") as b:
        a_lo, a_hi = _safe_geometry(a)
        b_lo, b_hi = _safe_geometry(b)
        n, m = len(a_lo), len(b_lo)
        if n * m > _MAX_PAIRS:
            raise IncompatibleSimulations(
                "conservative remapping pair-count budget exceeded"
            )
        try:
            fa, fb = _field(a, field), _field(b, field)
        except ValueError as exc:
            # _field raises plain ValueError; this entry point refuses
            # incompatible inputs as IncompatibleSimulations (a subclass,
            # so ValueError callers are unaffected).
            raise IncompatibleSimulations(str(exc)) from None
        if fa.size != n or fb.size != m:
            raise IncompatibleSimulations("scalar size does not match mesh cells")
        units, time = _unit_and_time(a, b, fa, fb)
        va = np.asarray(fa[:], dtype=np.float64)
        vb = np.asarray(fb[:], dtype=np.float64)
        if not np.isfinite(va).all() or not np.isfinite(vb).all():
            raise IncompatibleSimulations(
                "nonfinite field cannot be conservatively remapped"
            )
        # Bounding-domain tolerance is relative to each axis extent, not an
        # absolute length: tiny and huge domains are judged at their scale.
        extent = np.maximum(a_hi.max(axis=0), b_hi.max(axis=0)) - np.minimum(
            a_lo.min(axis=0), b_lo.min(axis=0)
        )
        tolerance = np.where(np.isfinite(extent), extent * 1e-10, np.inf)
        if not (
            np.all(np.abs(a_lo.min(axis=0) - b_lo.min(axis=0)) <= tolerance)
            and np.all(np.abs(a_hi.max(axis=0) - b_hi.max(axis=0)) <= tolerance)
        ):
            raise IncompatibleSimulations("meshes have different bounding domains")
        # Volumes as mantissa * 2**exponent: plain products over/underflow
        # for huge or tiny cells although every ratio below is representable.
        mant_a, exp_a = _volume_terms(a_hi - a_lo)
        mant_b, exp_b = _volume_terms(b_hi - b_lo)
        volume_exponent = int(max(exp_a.max(), exp_b.max()))

        def scaled_volume(mantissas, exponents) -> float:
            return math.fsum(
                float(term) for term in np.ldexp(mantissas, exponents - volume_exponent)
            )

        if not math.isclose(
            scaled_volume(mant_a, exp_a),
            scaled_volume(mant_b, exp_b),
            rel_tol=1e-10,
            abs_tol=0,
        ):
            raise IncompatibleSimulations("source and target domain volumes differ")
        mapped = np.empty(m, dtype=np.float64)
        used_a = np.zeros(n, dtype=np.float64)
        for j in range(m):
            overlap_sizes = np.maximum(
                0.0, np.minimum(a_hi, b_hi[j]) - np.maximum(a_lo, b_lo[j])
            )
            touching = np.all(overlap_sizes > 0, axis=1)
            ratios = np.zeros(n, dtype=np.float64)
            if touching.any():
                mant_o, exp_o = _volume_terms(overlap_sizes[touching])
                try:
                    with np.errstate(over="ignore", invalid="ignore"):
                        ratios[touching] = np.ldexp(
                            mant_o / mant_b[j], exp_o - int(exp_b[j])
                        )
                        used_a[touching] += np.ldexp(
                            mant_o / mant_a[touching],
                            exp_o - exp_a[touching],
                        )
                except (OverflowError, FloatingPointError):
                    raise IncompatibleSimulations(
                        "target cell is not fully covered by source boxes"
                    ) from None
            if not math.isclose(
                math.fsum(float(ratio) for ratio in ratios),
                1.0,
                rel_tol=1e-10,
                abs_tol=0,
            ):
                raise IncompatibleSimulations(
                    "target cell is not fully covered by source boxes"
                )
            # Ratios sum to one, so the weighted average cannot overflow
            # beyond the largest source value.
            mapped[j] = math.fsum(
                float(ratio * value) for ratio, value in zip(ratios, va)
            )
        if not np.allclose(used_a, 1.0, rtol=1e-10, atol=0):
            raise IncompatibleSimulations(
                "source cells are not fully covered or overlap"
            )
        value_scale = max(
            float(np.max(np.abs(va))) if n else 0.0,
            float(np.max(np.abs(mapped))) if m else 0.0,
        )
        value_exponent = math.frexp(value_scale)[1] if value_scale > 0 else 0
        source_scaled, scale = _scaled_integral(
            mant_a, exp_a, va, volume_exponent, value_exponent
        )
        mapped_scaled, _ = _scaled_integral(
            mant_b, exp_b, mapped, volume_exponent, value_exponent
        )
        conservation = abs(source_scaled - mapped_scaled) / scale if scale > 0 else 0.0
        if not math.isfinite(conservation) or conservation > 1e-10:
            raise IncompatibleSimulations("volume integral not conserved by the remap")
        total_exponent = volume_exponent + value_exponent
        source_integral = _unscale(source_scaled, total_exponent, "source integral")
        mapped_integral = _unscale(mapped_scaled, total_exponent, "mapped integral")
        target_scale = float(np.max(np.abs(vb))) if m else 0.0
        target_exponent = math.frexp(target_scale)[1] if target_scale > 0 else 0
        target_scaled, _ = _scaled_integral(
            mant_b, exp_b, vb, volume_exponent, target_exponent
        )
        target_integral = _unscale(
            target_scaled, volume_exponent + target_exponent, "target integral"
        )
        difference_scale = max(
            float(np.max(np.abs(mapped))) if m else 0.0, target_scale
        )
        if difference_scale == 0:
            l2_difference = linf_difference = 0.0
        else:
            scaled_difference = mapped / difference_scale - vb / difference_scale
            linf_difference = _unscale(
                float(np.max(np.abs(scaled_difference)))
                * math.frexp(difference_scale)[0],
                math.frexp(difference_scale)[1],
                "Linf difference",
            )
            l2_difference = _unscale(
                math.hypot(*(float(v) for v in scaled_difference))
                * math.frexp(difference_scale)[0],
                math.frexp(difference_scale)[1],
                "L2 difference",
            )
        report = ConservativeRemapReport(
            field,
            units,
            n,
            m,
            "exact_axis_aligned_hexahedron_volume_overlap",
            time,
            source_integral,
            target_integral,
            mapped_integral,
            conservation,
            l2_difference,
            linf_difference,
        )
        if before != (signature(source), signature(target)):
            raise IncompatibleSimulations("input HDF5 file changed during remapping")
        return mapped, report


def main(argv: list[str] | None = None) -> int:
    """Headless, fail-closed conservative diagnostic for CI and batch users."""
    import argparse
    import json

    parser = argparse.ArgumentParser(
        description="Exact conservative Cartesian-box field remapping"
    )
    parser.add_argument("source", type=Path)
    parser.add_argument("target", type=Path)
    parser.add_argument("field", help="absolute /fields/... scalar path")
    args = parser.parse_args(argv)
    try:
        _, report = conservative_box_remap(args.source, args.target, args.field)
    except (
        IncompatibleSimulations,
        OSError,
        ValueError,
        KeyError,
        OverflowError,
    ) as exc:
        parser.exit(2, f"Remapping refused: {exc}\n")
    print(json.dumps(report.to_dict(), indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
