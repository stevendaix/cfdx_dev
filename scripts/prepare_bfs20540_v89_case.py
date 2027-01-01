"""Enable the V89 pressure/transverse trust guard on a V88 BFS20540 HDF5.

Keep *every* mesh dataset, physical input, boundary patch, and final
convergence threshold byte-equivalent; change only the opt-in raw flag.
Never overwrite the user's original input.

The source case is validated exactly (no coerced attribute or setting
types, no duplicate JSON keys, no other enabled experiment beyond the
V83/V85/V86/V87/V88 chain that produced it, no qualification claim) and
snapshotted to a fresh temporary file next to the destination. The
destination must not already exist and is never overwritten, followed
through a symlink, or truncated through a hard link; it appears only
once the modified snapshot has been verified to differ from the source
solely in the declared setting.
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

_MAX_SETUP_JSON_CHARS = 1_000_000
_EXPERIMENTAL_KEY = re.compile(r"v[0-9]+_")
_QUALIFICATION_KEYS = {
    "certified",
    "convergence_claim",
    "physics_qualified",
    "physically_qualified",
    "qualified",
}
_PROVENANCE_ATTRS = (
    "topology_hash",
    "mesh_hash",
    "geometry_hash",
    "boundary_patches",
)


def _h5py():
    try:
        import h5py
    except ImportError as exc:
        raise RuntimeError("h5py is required for CFDX HDF5 cases") from exc
    return h5py


def _fail(message):
    raise ValueError(message)


def _strict_json(text):
    # Native case_write_attr_str writes a fixed-length H5T_C_S1 scalar.
    # h5py returns bytes (including numpy.bytes_); the generator uses str.
    if isinstance(text, bytes):
        if len(text) > _MAX_SETUP_JSON_CHARS:
            _fail("case_setup_json must be a bounded JSON string")
        try:
            text = text.decode("utf-8", errors="strict")
        except UnicodeDecodeError as exc:
            raise ValueError("case_setup_json is not valid UTF-8") from exc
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
        _fail("V89 supports steady cases only (transient must be false)")
    numerics = setup.get("numerics")
    if not isinstance(numerics, dict):
        _fail("case_setup_json carries no numerics object")
    if type(numerics.get("max_iterations")) is not int or (
        numerics["max_iterations"] != 100
    ):
        _fail("Requires same 100 outer iterations")
    raw = numerics.get("raw_settings")
    if not isinstance(raw, dict) or any(
        type(key) is not str or type(value) is not str for key, value in raw.items()
    ):
        _fail("numerics.raw_settings must map strings to strings")
    for requirement in (
        "v88_bfs_local_step_trust",
        "v87_bfs_early_velocity_screen",
        "v86_bfs_physical_trust_region",
        "v85_bounded_nonmonotone_outer_progress",
    ):
        if raw.get(requirement) != "enabled":
            _fail(f"V89 requires {requirement}=enabled")
    if "v89_bfs_pressure_transverse_trust" in raw:
        if raw["v89_bfs_pressure_transverse_trust"] not in ("enabled", "disabled"):
            _fail("v89_bfs_pressure_transverse_trust must be enabled or disabled")
        if raw["v89_bfs_pressure_transverse_trust"] == "enabled":
            _fail("V89 pressure/transverse trust is already enabled in the source")
    for key, value in raw.items():
        if (
            key
            not in (
                # Enabled by the V85 preparation that produced this case.
                "v83_provisional_outer_merit_progress",
                "v85_bounded_nonmonotone_outer_progress",
                "v86_bfs_physical_trust_region",
                "v87_bfs_early_velocity_screen",
                "v88_bfs_local_step_trust",
                "v89_bfs_pressure_transverse_trust",
            )
            and _EXPERIMENTAL_KEY.match(key)
            and value == "enabled"
        ):
            _fail(f"source case already enables another experiment: {key}")
    boundaries = setup.get("boundary_conditions")
    if not isinstance(boundaries, list) or any(
        not isinstance(bc, dict) for bc in boundaries
    ):
        _fail("case_setup_json carries no boundary_conditions list")
    inlet = [bc for bc in boundaries if bc.get("patch_name") == "inlet"]
    velocity = inlet[0].get("velocity_vector") if len(inlet) == 1 else None
    if (
        len(inlet) != 1
        or not isinstance(velocity, list)
        or len(velocity) != 3
        or any(type(component) not in (int, float) for component in velocity)
        or [float(component) for component in velocity] != [44.2, 0.0, 0.0]
    ):
        _fail("Case-specific pressure/transverse trust requires exact TH03 inlet")


def _attr_integer(value, name):
    if isinstance(value, bytes):
        try:
            value = value.decode("ascii", errors="strict")
        except UnicodeDecodeError as exc:
            raise ValueError(f"{name} must be a canonical decimal integer") from exc
    if type(value) is str:
        # std::to_string and the Python generator both emit canonical decimals.
        if not re.fullmatch(r"0|[1-9][0-9]{0,18}", value):
            _fail(f"{name} must be a canonical decimal integer")
        return int(value)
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
        _fail("BFS20540 required")
    for name in _PROVENANCE_ATTRS:
        value = attrs.get(name)
        if isinstance(value, bytes):
            try:
                value = value.decode("utf-8", errors="strict")
            except UnicodeDecodeError as exc:
                raise ValueError(f"case is missing a valid {name} attribute") from exc
        if type(value) is not str or not value:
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


def prepare(preimage, destination):
    h5py = _h5py()
    preimage, destination = Path(preimage), Path(destination)
    if os.path.abspath(preimage) == os.path.abspath(destination):
        raise ValueError("Output must be a new case")
    try:
        source_stat = preimage.lstat()
    except FileNotFoundError:
        raise
    except OSError as exc:
        raise ValueError(f"cannot inspect source case: {preimage}") from exc
    if stat.S_ISLNK(source_stat.st_mode) or not stat.S_ISREG(source_stat.st_mode):
        raise ValueError("source case must be a regular file, not a symlink")
    if os.path.lexists(destination):
        raise FileExistsError(f"destination already exists: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    if os.path.lexists(destination):
        raise FileExistsError(f"destination already exists: {destination}")

    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    source_fd = os.open(preimage, flags)
    temp_path = None
    try:
        opened_stat = os.fstat(source_fd)
        if (opened_stat.st_dev, opened_stat.st_ino) != (
            source_stat.st_dev,
            source_stat.st_ino,
        ) or not stat.S_ISREG(opened_stat.st_mode):
            raise ValueError("source case changed while opening it")
        fd, temp_name = tempfile.mkstemp(
            prefix=".v89-case-", suffix=".tmp", dir=destination.parent
        )
        temp_path = Path(temp_name)
        source_digest = hashlib.sha256()
        with os.fdopen(fd, "wb") as temp:
            while True:
                chunk = os.read(source_fd, 1024 * 1024)
                if not chunk:
                    break
                source_digest.update(chunk)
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
        expected["numerics"]["raw_settings"]["v89_bfs_pressure_transverse_trust"] = (
            "enabled"
        )
        with h5py.File(temp_path, "r+") as h5:
            serialized = json.dumps(expected, separators=(",", ":"), allow_nan=False)
            if isinstance(h5.attrs["case_setup_json"], bytes):
                # Modifying a fixed-width string cannot grow it and silently
                # truncates a newly enabled setting. Only replace this attribute.
                encoded = serialized.encode("utf-8")
                del h5.attrs["case_setup_json"]
                h5.attrs.create(
                    "case_setup_json", encoded, dtype=f"S{len(encoded) + 1}"
                )
            else:
                h5.attrs.modify("case_setup_json", serialized)
        try:
            with h5py.File(temp_path, "r") as h5:
                if _strict_json(h5.attrs["case_setup_json"]) != expected:
                    raise RuntimeError("V89 changed more than the declared setting")
                if _fingerprint(h5py, h5) != before:
                    raise RuntimeError("V89 changed a mesh dataset or attribute")
        except (ValueError, RuntimeError):
            raise
        except Exception as exc:
            raise RuntimeError("cannot verify the V89 case") from exc

        os.link(temp_path, destination)
        temp_path.unlink()
        temp_path = None
    finally:
        os.close(source_fd)
        if temp_path is not None:
            temp_path.unlink(missing_ok=True)
    return {
        "n_cells": 20540,
        "only_change": "v89_bfs_pressure_transverse_trust=enabled",
        "source_sha256": source_digest.hexdigest(),
        "output_sha256": _stream_digest(destination),
        "qualified": False,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("preimage", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args(argv)
    try:
        result = prepare(args.preimage, args.output)
    except (OSError, RuntimeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
