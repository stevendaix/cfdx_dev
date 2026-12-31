"""Prepare non-destructive 100-outer-iteration V85 six-block BFS case.

Never changes geometry, material, initial conditions, turbulent wall model,
solver equations, or final physical convergence tolerances.

The source case is validated exactly (no coerced attribute or setting types,
no non-canonical numbers, producer ranges for the pressure tolerance and the
SST transport budget, no other enabled experiment) and snapshotted to a
fresh temporary file next to the destination. The destination must not
already exist and is never overwritten, followed through a symlink, or
truncated through a hard link; it appears only once the modified snapshot
has been verified to differ from the source solely in the declared
settings.
"""

import argparse
import hashlib
import json
import math
import operator
import os
import re
import stat
import sys
import tempfile
from pathlib import Path

REQUIRED = {
    "v7_post_sst_momentum_gate": "true",
    "v8_global_nonlinear_residual": "true",
    "v13_joint_globalization": "true",
    "v14_monotone_global_merit": "true",
    "pressure_high_low_production": "true",
}

# Settings this preparation writes, in manifest order.
_CHANGES = {
    "sst_outer_provisional": "enabled",
    "v83_provisional_outer_merit_progress": "enabled",
    "v84_bounded_nonmonotone_outer_progress": "disabled",
    "v85_bounded_nonmonotone_outer_progress": "enabled",
}
_MAX_SETUP_JSON_CHARS = 1_000_000
_DECIMAL = re.compile(r"(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?\Z")
_INTEGER = re.compile(r"(?:0|[1-9][0-9]*)\Z")
_EXPERIMENTAL_KEY = re.compile(r"v[0-9]+_")
_QUALIFICATION_KEYS = {
    "certified",
    "convergence_claim",
    "physics_qualified",
    "physically_qualified",
    "qualified",
}


def _h5py():
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required for CFDX HDF5 cases") from exc
    return h5py


def _fail(message):
    raise ValueError(message)


def _strict_json(text):
    if type(text) is not str or len(text) > _MAX_SETUP_JSON_CHARS:
        _fail("case_setup_json must be a bounded JSON string")

    def no_duplicates(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                _fail(f"duplicate case_setup_json key: {key}")
            result[key] = value
        return result

    def finite_float(token):
        value = float(token)
        if not math.isfinite(value):
            _fail("nonfinite case_setup_json number")
        return value

    def bounded_int(token):
        if len(token.lstrip("-")) > 30:
            _fail("case_setup_json integer out of bounds")
        return int(token)

    try:
        return json.loads(
            text,
            object_pairs_hook=no_duplicates,
            parse_float=finite_float,
            parse_int=bounded_int,
            parse_constant=lambda token: _fail(
                f"nonfinite case_setup_json constant: {token}"
            ),
        )
    except ValueError:
        raise
    except Exception as exc:
        raise ValueError("case_setup_json is not valid JSON") from exc


def _reject_qualification_claims(value):
    if isinstance(value, dict):
        for key, item in value.items():
            if key in _QUALIFICATION_KEYS and item not in (False, 0, "false", None):
                _fail(f"case_setup_json carries a qualification claim: {key}")
            _reject_qualification_claims(item)
    elif isinstance(value, list):
        for item in value:
            _reject_qualification_claims(item)


def _validate_setup(setup):
    if not isinstance(setup, dict):
        _fail("case_setup_json must be a JSON object")
    _reject_qualification_claims(setup)
    if setup.get("transient") is not False:
        _fail("V85 supports steady cases only (transient must be false)")
    numerics = setup.get("numerics")
    if not isinstance(numerics, dict):
        _fail("case_setup_json carries no numerics object")
    if numerics.get("coupled_solver") != "SIMPLE":
        _fail("V85 supports steady SIMPLE only")
    if "max_iterations" in numerics:
        declared = numerics["max_iterations"]
        if type(declared) is not int or declared < 1:
            _fail("numerics.max_iterations must be a positive integer")
    raw = numerics.get("raw_settings")
    if not isinstance(raw, dict) or any(
        type(key) is not str or type(value) is not str for key, value in raw.items()
    ):
        _fail("numerics.raw_settings must map strings to strings")
    for key, value in REQUIRED.items():
        if raw.get(key) != value:
            _fail(f"V85 requires {key}={value}")
    pressure = raw.get("pressure_linear_tolerance", "")
    if not _DECIMAL.fullmatch(pressure):
        _fail("pressure_linear_tolerance must be a canonical decimal")
    pressure_value = float(pressure)
    if not math.isfinite(pressure_value) or not 0.0 < pressure_value <= 1e-11:
        _fail("V85 must not relax the 1e-11 pressure gate")
    budget = raw.get("sst_transport_max_iterations", "")
    if not _INTEGER.fullmatch(budget) or not 10 <= int(budget) <= 2000:
        _fail("sst_transport_max_iterations must be an integer in [10, 2000]")
    for key in _CHANGES:
        if key in raw and raw[key] not in ("enabled", "disabled"):
            _fail(f"{key} must be enabled or disabled")
    if raw.get("v85_bounded_nonmonotone_outer_progress") == "enabled":
        _fail("V85 progress is already enabled in the source case")
    for key, value in raw.items():
        if key not in _CHANGES and _EXPERIMENTAL_KEY.match(key) and value == "enabled":
            _fail(f"source case already enables another experiment: {key}")


def _attr_integer(value, name):
    if isinstance(value, bool) or type(value).__name__ == "bool_":
        _fail(f"{name} must be an integer")
    if getattr(value, "shape", ()) not in ((), None):
        _fail(f"{name} must be a scalar integer")
    try:
        return operator.index(value)
    except TypeError:
        _fail(f"{name} must be an integer")


def _validate_case(h5):
    attrs = h5.attrs
    if "n_cells" not in attrs or _attr_integer(attrs["n_cells"], "n_cells") != 20540:
        _fail("V85 requires the actual six-block BFS20540 reference geometry")
    if (
        attrs.get("source_case_name") != "backwardFacingStep2D"
        or type(attrs.get("source_case_name")) is not str
    ):
        _fail("V85 requires the actual six-block BFS20540 reference geometry")
    for name in ("mesh_hash", "topology_hash"):
        if type(attrs.get(name)) is not str or not attrs[name]:
            _fail(f"case is missing a valid {name} attribute")
    if "case_setup_json" not in attrs:
        _fail("case is missing case_setup_json")
    setup = _strict_json(attrs["case_setup_json"])
    _validate_setup(setup)
    return setup


def _hash_value(digest, value):
    digest.update(type(value).__name__.encode())
    digest.update(b"\0")
    if type(value) is str:
        digest.update(value.encode())
    elif isinstance(value, (bytes, bytearray)):
        digest.update(bytes(value))
    elif hasattr(value, "tobytes") and hasattr(value, "dtype"):
        digest.update(str(value.dtype).encode())
        digest.update(repr(getattr(value, "shape", ())).encode())
        if value.dtype.kind == "O":
            for item in value.flat:
                digest.update(repr(item).encode())
                digest.update(b"\0")
        else:
            digest.update(value.tobytes())
    else:
        digest.update(repr(value).encode())
    digest.update(b"\0")


def _fingerprint(h5py, h5):
    """Value fingerprint of every object/attribute except case_setup_json."""
    digest = hashlib.sha256()

    def hash_attrs(obj, skip=()):
        for name in sorted(obj.attrs):
            if name in skip:
                continue
            digest.update(name.encode())
            digest.update(b"\0")
            _hash_value(digest, obj.attrs[name])

    hash_attrs(h5, skip=("case_setup_json",))

    def visit(name, obj):
        digest.update(name.encode())
        digest.update(b"\0")
        hash_attrs(obj)
        if isinstance(obj, h5py.Dataset):
            digest.update(str(obj.dtype).encode())
            digest.update(repr(obj.shape).encode())
            if obj.dtype.kind == "O":
                for item in obj[()].flat if obj.shape else [obj[()]]:
                    digest.update(repr(item).encode())
                    digest.update(b"\0")
            elif obj.ndim == 0:
                _hash_value(digest, obj[()])
            else:
                row_elems = 1
                for dim in obj.shape[1:]:
                    row_elems *= max(dim, 1)
                rows = max(
                    1, (8 * 1024 * 1024) // max(1, row_elems * obj.dtype.itemsize)
                )
                for start in range(0, obj.shape[0], rows):
                    digest.update(obj[start : start + rows].tobytes())
        digest.update(b"\0")

    h5.visititems(visit)
    return digest.hexdigest()


def _stream_digest(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        while True:
            chunk = stream.read(1024 * 1024)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def prepare(source, destination, count=100):
    h5py = _h5py()
    if type(count) is not int or not 1 <= count <= 100:
        raise ValueError("Campaign cap must be an integer in 1..100")
    source, destination = Path(source), Path(destination)
    if os.path.abspath(source) == os.path.abspath(destination):
        raise ValueError("Refuse to overwrite reference case")
    try:
        source_stat = source.lstat()
    except FileNotFoundError:
        raise
    except OSError as exc:
        raise ValueError(f"cannot inspect source case: {source}") from exc
    if stat.S_ISLNK(source_stat.st_mode) or not stat.S_ISREG(source_stat.st_mode):
        raise ValueError("source case must be a regular file, not a symlink")
    if os.path.lexists(destination):
        raise FileExistsError(f"destination already exists: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    if os.path.lexists(destination):
        raise FileExistsError(f"destination already exists: {destination}")

    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    source_fd = os.open(source, flags)
    temp_path = None
    try:
        opened_stat = os.fstat(source_fd)
        if (opened_stat.st_dev, opened_stat.st_ino) != (
            source_stat.st_dev,
            source_stat.st_ino,
        ) or not stat.S_ISREG(opened_stat.st_mode):
            raise ValueError("source case changed while opening it")
        fd, temp_name = tempfile.mkstemp(
            prefix=".v85-case-", suffix=".tmp", dir=destination.parent
        )
        temp_path = Path(temp_name)
        digest = hashlib.sha256()
        with os.fdopen(fd, "wb") as temp:
            while True:
                chunk = os.read(source_fd, 1024 * 1024)
                if not chunk:
                    break
                digest.update(chunk)
                temp.write(chunk)
        os.chmod(temp_path, stat.S_IMODE(opened_stat.st_mode))
        os.utime(temp_path, ns=(opened_stat.st_atime_ns, opened_stat.st_mtime_ns))

        try:
            with h5py.File(temp_path, "r") as h5:
                setup = _validate_case(h5)
                before = _fingerprint(h5py, h5)
        except ValueError:
            raise
        except Exception as exc:
            raise ValueError("source is not a readable HDF5 case") from exc

        expected = json.loads(json.dumps(setup))
        expected["numerics"]["max_iterations"] = count
        expected["numerics"]["raw_settings"].update(_CHANGES)
        with h5py.File(temp_path, "r+") as h5:
            h5.attrs.modify(
                "case_setup_json",
                json.dumps(expected, separators=(",", ":"), allow_nan=False),
            )
        try:
            with h5py.File(temp_path, "r") as h5:
                if _strict_json(h5.attrs["case_setup_json"]) != expected:
                    raise RuntimeError("V85 changed more than the declared settings")
                if _fingerprint(h5py, h5) != before:
                    raise RuntimeError("V85 changed a mesh dataset or attribute")
        except (ValueError, RuntimeError):
            raise
        except Exception as exc:
            raise RuntimeError("cannot verify the V85 case") from exc

        os.link(temp_path, destination)
        temp_path.unlink()
        temp_path = None
    finally:
        os.close(source_fd)
        if temp_path is not None:
            temp_path.unlink(missing_ok=True)
    return {
        "source": str(source),
        "output": str(destination),
        "n_cells": 20540,
        "source_sha256": digest.hexdigest(),
        "output_sha256": _stream_digest(destination),
        "max_outer_iterations": count,
        "vtu_stride": 10,
        "final_qualified": False,
        "changes": ["numerics.max_iterations"]
        + [f"numerics.raw_settings.{key}" for key in _CHANGES],
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--max-outer", type=int, default=100)
    args = parser.parse_args(argv)
    try:
        result = prepare(args.source, args.destination, args.max_outer)
    except (OSError, RuntimeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
