"""Fail-closed BFS Driver-Seegmiller postprocess of a *converged* CFDX run.

This extractor is not a physical oracle: first-order wall shear in current
benchmark_observables is diagnostic only, and the present CSV lacks the
Reynolds shear stresses required for a full NASA validation.  Refuse to
compute a reattachment length from transient/rejected/unfinished states.

Fail-closed input contract, aligned on the in-repo producer
``src/cfdx/physics/thermohydraulic_observables.h``: exact CSV headers,
sequential ids, quoted patch names, canonical finite numbers on *every*
row (not only the selected patch/station), wall-shear method/field
coherence, and SST field coherence.  Inputs are read once from bounded
regular files (never symlink/FIFO); the report is published atomically
without ever aliasing an input.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import itertools
import json
import math
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

from qualify_bfs_schur_evidence import validate_bfs_evidence

EXPERIMENTAL_XR_H = 6.26
EXPERIMENTAL_XR_UNCERTAINTY = 0.10
PROFILES_X_H = (1.0, 4.0, 6.0, 10.0)

_FACE_HEADER = (
    "face_id,owner,neighbour,patch,x_m,y_m,z_m,area_x_m2,area_y_m2,area_z_m2,"
    "area_m2,mass_flux_kg_s,wall_normal_distance_m,wall_shear_x_Pa,"
    "wall_shear_y_Pa,wall_shear_z_Pa,wall_shear_method,wall_y_plus_estimate,"
    "owner_nu_t_over_nu"
)
_CELL_HEADER = (
    "cell_id,x_m,y_m,z_m,volume_m3,u_x_m_s,u_y_m_s,u_z_m_s,p_solver_Pa,"
    "p_static_Pa,k_m2_s2,omega_1_s,nu_t_m2_s,temperature_K,wall_distance_m,"
    "cell_net_mass_flux_kg_s"
)
_METHOD_FIRST_ORDER = "first_order_one_sided_diagnostic"
_METHOD_NOT_AVAILABLE = "not_available_non_dirichlet_wall"
_METHOD_NOT_WALL = "not_a_no_slip_wall"

# Canonical producer spellings only: no leading zeroes, signs, padding,
# underscores or non-ASCII digits that int()/float() would silently coerce.
_INTEGER = re.compile(r"-?(?:0|[1-9][0-9]{0,18})\Z")
_NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-][0-9]+)?\Z")
_MAX_CSV_BYTES = 512 * 1024**2
_MAX_CASE_BYTES = 2 * 1024**3
_MAX_ROWS = 100_000_000


def _as_path(value, label: str) -> Path:
    if not isinstance(value, (str, os.PathLike)):
        raise TypeError(f"{label} must be a path")
    return Path(value)


def _open_regular(path: Path, label: str):
    try:
        before = path.lstat()
    except OSError as exc:
        raise ValueError(f"cannot inspect {label}: {path}") from exc
    if stat.S_ISLNK(before.st_mode) or not stat.S_ISREG(before.st_mode):
        raise ValueError(f"{label} must be a regular file, not a symlink: {path}")
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise ValueError(f"cannot open {label}: {path}") from exc
    opened = os.fstat(fd)
    if (opened.st_dev, opened.st_ino) != (before.st_dev, before.st_ino) or not (
        stat.S_ISREG(opened.st_mode)
    ):
        os.close(fd)
        raise ValueError(f"{label} changed while opening it: {path}")
    return fd, before.st_size


def _read_regular(path: Path, label: str, cap: int) -> bytes:
    """Read a bounded regular file exactly once; never symlink/FIFO/device."""
    fd, size = _open_regular(path, label)
    try:
        if size > cap:
            raise ValueError(f"{label} exceeds the {cap}-byte audit bound: {path}")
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


def _hash_regular(path: Path, label: str, cap: int) -> str:
    """Stream-hash a bounded regular file; never symlink/FIFO/device."""
    fd, size = _open_regular(path, label)
    try:
        if size > cap:
            raise ValueError(f"{label} exceeds the {cap}-byte audit bound: {path}")
        digest = hashlib.sha256()
        total = 0
        while True:
            block = os.read(fd, 1024 * 1024)
            if not block:
                break
            total += len(block)
            if total > cap:
                raise ValueError(f"{label} exceeds the {cap}-byte audit bound: {path}")
            digest.update(block)
    finally:
        os.close(fd)
    return digest.hexdigest()


def _positive(value, label: str) -> float:
    if type(value) not in (int, float) or not math.isfinite(value) or value <= 0:
        raise ValueError(f"invalid {label}: must be a finite positive number")
    return float(value)


def _integer(token: str, label: str) -> int:
    if not _INTEGER.fullmatch(token):
        raise ValueError(f"non-canonical integer {label}: {token!r}")
    return int(token)


def _number(token: str, label: str) -> float:
    if len(token) > 32 or not _NUMBER.fullmatch(token):
        raise ValueError(f"non-canonical number {label}: {token!r}")
    value = float(token)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {label}: {token!r}")
    if value == 0.0 and any(ch in "123456789" for ch in token):
        raise ValueError(f"underflowing number {label}: {token!r}")
    return value


def _optional_number(token: str, label: str) -> float | None:
    return None if token == "" else _number(token, label)


def _csv_rows(path: Path, label: str, header: str, fields: int) -> list[list[str]]:
    payload = _read_regular(path, label, _MAX_CSV_BYTES)
    try:
        text = payload.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{label} is not valid UTF-8: {path}") from exc
    if not text.endswith("\n"):
        raise ValueError(f"{label} lacks a final newline: {path}")
    lines = text.split("\n")[:-1]
    if not lines or lines[0].rstrip("\r") != header:
        raise ValueError(f"{label} header does not match the producer form: {path}")
    rows = []
    for line in lines[1:]:
        line = line.removesuffix("\r")
        if not line:
            raise ValueError(f"{label} contains a blank line: {path}")
        try:
            parsed = next(csv.reader(io.StringIO(line), strict=True))
        except csv.Error as exc:
            raise ValueError(f"{label} has a malformed CSV row: {line!r}") from exc
        if len(parsed) != fields:
            raise ValueError(f"{label} row has {len(parsed)} fields: {line!r}")
        rows.append((line, parsed))
        if len(rows) > _MAX_ROWS:
            raise ValueError(f"{label} exceeds the row audit bound: {path}")
    if not rows:
        raise ValueError(f"{label} has no data rows: {path}")
    return rows


def _finite(value: float, label: str) -> float:
    if not math.isfinite(value):
        raise ValueError(f"nonfinite derived {label}")
    return value


def cf_and_reattachment(
    faces_csv: Path, *, rho: float, u_ref: float, step_height: float
) -> dict:
    """Return strictly diagnostic Cf and zero-crossing; never a physical PASS."""
    rho = _positive(rho, "density")
    u_ref = _positive(u_ref, "reference velocity")
    step_height = _positive(step_height, "step height")
    faces_csv = _as_path(faces_csv, "face fluxes CSV")
    selected: dict[float, float] = {}
    for expected_id, (line, row) in enumerate(
        _csv_rows(faces_csv, "face fluxes CSV", _FACE_HEADER, 19)
    ):
        (
            face_id,
            owner,
            neighbour,
            patch,
            x_tok,
            y_tok,
            z_tok,
            ax_tok,
            ay_tok,
            az_tok,
            area_tok,
            mdot_tok,
            dist_tok,
            taux_tok,
            tauy_tok,
            tauz_tok,
            method,
            yplus_tok,
            nu_tok,
        ) = row
        # The producer quotes the patch name and nothing else; re-serializing
        # must reproduce the raw line exactly.
        quoted_patch = '"' + patch.replace('"', '""') + '"'
        if ",".join([*row[:3], quoted_patch, *row[4:]]) != line:
            raise ValueError(f"face row is not in producer form: {line!r}")
        if _integer(face_id, "face_id") != expected_id:
            raise ValueError("face_id sequence is not sequential from 0")
        if _integer(owner, "owner") < 0:
            raise ValueError("face owner must be nonnegative")
        neighbour_id = _integer(neighbour, "neighbour")
        if neighbour_id < -1:
            raise ValueError("face neighbour must be >= -1")
        if (neighbour_id < 0) != bool(patch):
            raise ValueError("patch name must be present exactly on boundary faces")
        x_m = _number(x_tok, "x_m")
        _number(y_tok, "y_m")
        _number(z_tok, "z_m")
        area_x = _number(ax_tok, "area_x_m2")
        area_y = _number(ay_tok, "area_y_m2")
        area_z = _number(az_tok, "area_z_m2")
        area = _number(area_tok, "area_m2")
        if area <= 0:
            raise ValueError("face area must be positive")
        if not math.isclose(
            area, math.hypot(area_x, area_y, area_z), rel_tol=1e-9, abs_tol=0.0
        ):
            raise ValueError("face area is inconsistent with its area vector")
        _number(mdot_tok, "mass_flux_kg_s")
        if method == _METHOD_FIRST_ORDER:
            if neighbour_id >= 0:
                raise ValueError("wall shear reported on an internal face")
            if _number(dist_tok, "wall_normal_distance_m") <= 0:
                raise ValueError("wall-normal distance must be positive")
            shear_x = _number(taux_tok, "wall_shear_x_Pa")
            _number(tauy_tok, "wall_shear_y_Pa")
            _number(tauz_tok, "wall_shear_z_Pa")
            if _number(yplus_tok, "wall_y_plus_estimate") < 0:
                raise ValueError("wall y+ estimate must be nonnegative")
            nu_ratio = _optional_number(nu_tok, "owner_nu_t_over_nu")
            if nu_ratio is not None and nu_ratio < 0:
                raise ValueError("owner nu_t/nu must be nonnegative")
        elif method in (_METHOD_NOT_AVAILABLE, _METHOD_NOT_WALL):
            if any(
                tok != ""
                for tok in (dist_tok, taux_tok, tauy_tok, tauz_tok, yplus_tok, nu_tok)
            ):
                raise ValueError(f"wall fields must be empty for method {method}")
            if method == _METHOD_NOT_AVAILABLE and neighbour_id >= 0:
                raise ValueError("non-Dirichlet wall reported on an internal face")
            shear_x = None
        else:
            raise ValueError(f"unknown wall_shear_method: {method!r}")
        if patch != "lowerWall":
            continue
        if method == _METHOD_NOT_AVAILABLE:
            raise ValueError("lower wall lacks a resolved shear boundary condition")
        if method != _METHOD_FIRST_ORDER:
            raise ValueError("lower wall faces carry no wall shear")
        x = _finite(x_m / step_height, "x_over_h")
        # The step's vertical wall belongs to lowerWall but its tau_x is
        # NOT streamwise bottom-wall skin friction.  Keep only horizontal
        # downstream wall faces with a predominantly vertical normal.
        if x < 0 or abs(area_y) < 0.95 * area:
            continue
        cf = _finite(shear_x / (0.5 * rho * u_ref * u_ref), "cf")
        # An extruded mesh repeats each station in z; identical repeats
        # dedupe, conflicting repeats are ambiguous and rejected.
        if x in selected and selected[x] != cf:
            raise ValueError("conflicting Cf at a repeated downstream station")
        selected[x] = cf
    rows = sorted(selected.items())
    if len(rows) < 4:
        raise ValueError("insufficient distinct downstream wall faces for Cf")
    zero_crossings = []
    for (x0, y0), (x1, y1) in itertools.pairwise(rows):
        if y0 < 0.0 <= y1:
            crossing = x1 if y1 == 0.0 else x0 - y0 * (x1 - x0) / (y1 - y0)
            zero_crossings.append(_finite(crossing, "reattachment crossing"))
    xr = zero_crossings[0] if zero_crossings else None
    return {
        "cf_series": [{"x_over_h": x, "cf_diagnostic": y} for x, y in rows],
        "wall_shear_methods": [_METHOD_FIRST_ORDER],
        "reattachment_x_over_h_diagnostic": xr,
        "zero_crossings_x_over_h": zero_crossings,
        "reattachment_error_vs_driver_seegmiller": (
            xr - EXPERIMENTAL_XR_H if xr is not None else None
        ),
        "experimental_xr_over_h": EXPERIMENTAL_XR_H,
        "experimental_uncertainty_x_over_h": EXPERIMENTAL_XR_UNCERTAINTY,
        "physical_certification": "NOT_QUALIFIED_FIRST_ORDER_SHEAR_AND_NO_GRID_GCI",
    }


def extract_velocity_profiles(
    cells_csv: Path, *, step_height: float, u_ref: float
) -> dict:
    step_height = _positive(step_height, "step height")
    u_ref = _positive(u_ref, "reference velocity")
    cells_csv = _as_path(cells_csv, "cell fields CSV")
    data: list[tuple[float, float, float, float]] = []
    centres = set()
    for expected_id, (line, row) in enumerate(
        _csv_rows(cells_csv, "cell fields CSV", _CELL_HEADER, 16)
    ):
        if '"' in line:
            raise ValueError(f"cell row is not in producer form: {line!r}")
        (
            cell_id,
            x_tok,
            y_tok,
            z_tok,
            vol_tok,
            ux_tok,
            uy_tok,
            uz_tok,
            p_tok,
            pstatic_tok,
            k_tok,
            omega_tok,
            nut_tok,
            temp_tok,
            wd_tok,
            net_tok,
        ) = row
        if _integer(cell_id, "cell_id") != expected_id:
            raise ValueError("cell_id sequence is not sequential from 0")
        x_m = _number(x_tok, "x_m")
        y_m = _number(y_tok, "y_m")
        z_m = _number(z_tok, "z_m")
        if (x_m, y_m, z_m) in centres:
            raise ValueError("duplicate cell centre in cell fields")
        centres.add((x_m, y_m, z_m))
        if _number(vol_tok, "volume_m3") <= 0:
            raise ValueError("cell volume must be positive")
        ux = _number(ux_tok, "u_x_m_s")
        uy = _number(uy_tok, "u_y_m_s")
        _number(uz_tok, "u_z_m_s")
        _number(p_tok, "p_solver_Pa")
        _number(pstatic_tok, "p_static_Pa")
        sst_tokens = (k_tok, omega_tok, nut_tok, wd_tok)
        if any(tok == "" for tok in sst_tokens) and any(
            tok != "" for tok in sst_tokens
        ):
            raise ValueError("SST cell fields must be all present or all empty")
        for tok, label in zip(
            sst_tokens, ("k_m2_s2", "omega_1_s", "nu_t_m2_s", "wall_distance_m")
        ):
            if tok != "" and _number(tok, label) < 0:
                raise ValueError(f"{label} must be nonnegative")
        temperature = _optional_number(temp_tok, "temperature_K")
        if temperature is not None and temperature <= 0:
            raise ValueError("temperature_K must be positive")
        _number(net_tok, "cell_net_mass_flux_kg_s")
        data.append(
            (
                _finite(x_m / step_height, "x_over_h"),
                _finite(y_m / step_height, "y_over_h"),
                _finite(ux / u_ref, "ux_over_uref"),
                _finite(uy / u_ref, "uy_over_uref"),
            )
        )
    stations = sorted({x for x, _, _, _ in data})
    result = {}
    used_stations = set()
    for station in PROFILES_X_H:
        # Select a unique computational x station, keeping all vertical cells;
        # the reported station offset is explicit, never masked as interpolation.
        distances = sorted((abs(x - station), x) for x in stations)
        if len(distances) > 1 and distances[0][0] == distances[1][0]:
            raise ValueError("ambiguous equidistant profile station")
        x_station = distances[0][1]
        if x_station in used_stations:
            raise ValueError("requested profile stations collapse to one station")
        used_stations.add(x_station)
        # An extruded mesh repeats each (x, y) in z; identical repeats
        # dedupe, conflicting repeats are ambiguous and rejected.
        samples: dict[float, tuple[float, float]] = {}
        for x, y, ux, uy in data:
            if x != x_station:
                continue
            if y in samples and samples[y] != (ux, uy):
                raise ValueError("conflicting velocity at a repeated profile point")
            samples[y] = (ux, uy)
        if len(samples) < 2:
            raise ValueError("insufficient cells in profile station")
        result[f"x_over_h_{station:g}"] = {
            "requested": station,
            "actual_x_over_h": x_station,
            "samples": [
                {"y_over_h": y, "ux_over_uref": ux, "uy_over_uref": uy}
                for y, (ux, uy) in sorted(samples.items())
            ],
            "reference_comparison": "NOT_EVALUATED_NO_NASA_PROFILE_FILE",
        }
    return result


def make_report(
    *,
    output_dir: Path,
    case_path: Path,
    algorithm: str,
    schur: str | None,
    preconditioner: str | None,
    process_exit_code: int | None,
    rho: float,
    u_ref: float,
    step_height: float,
) -> dict:
    # Validate the physical references before the evidence gate so invalid
    # parameters are never masked by an unrelated gate defect.
    rho = _positive(rho, "density")
    u_ref = _positive(u_ref, "reference velocity")
    step_height = _positive(step_height, "step height")
    output_dir = _as_path(output_dir, "run directory")
    case_path = _as_path(case_path, "case")
    if type(algorithm) is not str:
        raise TypeError("algorithm must be a string")
    for label, value in (("schur", schur), ("preconditioner", preconditioner)):
        if value is not None and type(value) is not str:
            raise TypeError(f"{label} must be a string or None")
    if process_exit_code is not None and type(process_exit_code) is not int:
        raise TypeError("process exit code must be an int or None")
    fingerprint = _hash_regular(case_path, "case", _MAX_CASE_BYTES)
    gate = validate_bfs_evidence(
        output_dir,
        process_exit_code,
        algorithm=algorithm,
        schur=schur,
        preconditioner=preconditioner,
        case_sha256=fingerprint,
        case_path=case_path,
    )
    result = {
        "schema": "CFDX-BFS-DRIVER-SEEGMILLER/v10",
        "case_sha256": fingerprint,
        "v8_nonlinear_certificate_passed": gate["nonlinear_v8_proven"],
        "gate_defects": gate["defects"],
        "experimental_source": "NASA TMR Driver-Seegmiller 2DBFS",
        "experimental_reattachment_x_over_h": EXPERIMENTAL_XR_H,
        "experimental_reattachment_uncertainty": EXPERIMENTAL_XR_UNCERTAINTY,
        "physical_validation": "NOT_QUALIFIED",
        "comparison": None,
        "reynolds_shear_stresses": "NOT_EXPORTED_FROM_PRODUCTION_SOLVER",
        "pressure_coefficient": "NOT_QUALIFIED_CELL_CENTRE_P_IS_NOT_WALL_FACE_PRESSURE",
        "grid_convergence": "NOT_EVALUATED_REQUIRES_3_NESTED_GRIDS",
    }
    if not gate["nonlinear_v8_proven"]:
        result["reason"] = "GLOBAL_U_P_K_OMEGA_NOT_CONVERGED_NO_QOI_COMPUTED"
        return result
    obs = output_dir / "benchmark_observables"
    result["comparison"] = {
        "cf_and_reattachment": cf_and_reattachment(
            obs / "face_fluxes.csv", rho=rho, u_ref=u_ref, step_height=step_height
        ),
        "velocity_profiles": extract_velocity_profiles(
            obs / "cell_fields.csv", step_height=step_height, u_ref=u_ref
        ),
    }
    result["reason"] = "DIAGNOSTIC_ONLY_NASA_PROFILES_AND_STRESSES_NOT_CHECKED"
    return result


def _check_parent(path: Path) -> Path:
    parent = path.absolute().parent
    for ancestor in (parent, *parent.parents):
        if ancestor.is_symlink():
            raise ValueError(f"output directory must not be a symlink: {ancestor}")
    parent.mkdir(parents=True, exist_ok=True)
    if not stat.S_ISDIR(parent.stat().st_mode):
        raise ValueError(f"output directory is not a directory: {parent}")
    return parent


def _publish(path: Path, payload: str, sources: tuple[Path, ...]) -> None:
    """Atomically publish the report, refusing symlink/alias targets."""
    if path.is_symlink() or (path.exists() and not path.is_file()):
        raise ValueError(f"output must not be a symlink or special file: {path}")
    for other in sources:
        if os.path.abspath(path) == os.path.abspath(other) or (
            path.exists() and other.exists() and os.path.samefile(path, other)
        ):
            raise ValueError("output must not alias an input")
    parent = _check_parent(path)
    fd, temporary = tempfile.mkstemp(dir=parent, prefix=".driver-seegmiller-")
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, parent / path.name)
    except BaseException:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise


class _UniqueStoreAction(argparse._StoreAction):
    """Reject repeated options instead of silently keeping the last one."""

    def __call__(self, parser, namespace, values, option_string=None):
        seen = getattr(namespace, "_seen_options", None)
        if seen is None:
            seen = set()
            namespace._seen_options = seen
        if self.dest in seen:
            parser.error(f"option {option_string} given more than once")
        seen.add(self.dest)
        super().__call__(parser, namespace, values, option_string)


def _canonical_positive(token: str) -> float:
    try:
        value = _number(token, "argument")
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc
    if value <= 0:
        raise argparse.ArgumentTypeError("argument must be positive")
    return value


def _canonical_exit_code(token: str) -> int:
    try:
        return _integer(token, "exit code")
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("--run", type=Path, required=True, action=_UniqueStoreAction)
    p.add_argument("--case", type=Path, required=True, action=_UniqueStoreAction)
    p.add_argument(
        "--algorithm",
        choices=("simple", "simplec", "coupled"),
        required=True,
        action=_UniqueStoreAction,
    )
    p.add_argument("--schur", default=None, action=_UniqueStoreAction)
    p.add_argument("--preconditioner", default=None, action=_UniqueStoreAction)
    p.add_argument(
        "--exit-code",
        type=_canonical_exit_code,
        required=True,
        action=_UniqueStoreAction,
    )
    p.add_argument(
        "--density", type=_canonical_positive, required=True, action=_UniqueStoreAction
    )
    p.add_argument(
        "--u-ref", type=_canonical_positive, required=True, action=_UniqueStoreAction
    )
    p.add_argument(
        "--step-height",
        type=_canonical_positive,
        default=0.0127,
        action=_UniqueStoreAction,
    )
    p.add_argument("--output", type=Path, required=True, action=_UniqueStoreAction)
    args = p.parse_args(argv)
    try:
        report = make_report(
            output_dir=args.run,
            case_path=args.case,
            algorithm=args.algorithm,
            schur=args.schur,
            preconditioner=args.preconditioner,
            process_exit_code=args.exit_code,
            rho=args.density,
            u_ref=args.u_ref,
            step_height=args.step_height,
        )
    except (
        ValueError,
        TypeError,
        KeyError,
        OSError,
        ZeroDivisionError,
        OverflowError,
    ) as e:
        report = {
            "schema": "CFDX-BFS-DRIVER-SEEGMILLER/v10",
            "physical_validation": "NOT_QUALIFIED",
            "reason": f"invalid_evidence:{e}",
        }
    sources = (
        args.case,
        args.run / "execution.json",
        args.run / "convergence.json",
        args.run / "benchmark_observables" / "face_fluxes.csv",
        args.run / "benchmark_observables" / "cell_fields.csv",
    )
    try:
        _publish(
            args.output,
            json.dumps(report, indent=2, allow_nan=False) + "\n",
            sources,
        )
    except (ValueError, OSError) as e:
        print(f"cannot publish report: {e}", file=sys.stderr)
        return 2
    print(report["reason"])
    return 0 if report["physical_validation"] == "QUALIFIED" else 2


if __name__ == "__main__":
    raise SystemExit(main())
