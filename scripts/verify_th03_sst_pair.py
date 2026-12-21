"""Bind a flat TH03 HDF5 control/experiment to exactly one SST setting.

This is configuration evidence, never a convergence or mesh certificate.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path

import h5py
import numpy as np

SETTING = "sst_consistent_inner_picard_experimental"
ATTR = "case_setup_json"
MAX_ARRAY_BYTES = 16 * 1024 * 1024


def _unique_pairs(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key: {key}")
        out[key] = value
    return out


def _invalid_constant(value):
    raise ValueError(f"nonfinite JSON value: {value}")


def _finite_float(value):
    parsed = float(value)
    if not math.isfinite(parsed):
        _invalid_constant(value)
    return parsed


def _json(value):
    return json.loads(
        value,
        object_pairs_hook=_unique_pairs,
        parse_constant=_invalid_constant,
        parse_float=_finite_float,
    )


def _raw_settings(case):
    if not isinstance(case, dict) or not isinstance(case.get("numerics"), dict):
        raise TypeError("case setup must contain a numerics object")
    raw = case["numerics"].get("raw_settings")
    if not isinstance(raw, dict) or not all(isinstance(v, str) for v in raw.values()):
        raise TypeError("raw settings must map strings to strings")
    return raw


def _sha(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _matching_attribute(left, right):
    a, b = np.asarray(left), np.asarray(right)
    if a.shape != b.shape or a.dtype != b.dtype:
        return False
    if a.dtype.hasobject:
        raise TypeError("object attribute not supported")
    return a.tobytes() == b.tobytes()


def _matching_mesh_array(x, y):
    """Compare every byte, using bounded row slabs even on refined meshes."""
    if x.shape != y.shape or x.dtype != y.dtype:
        return False
    if not x.shape:
        return x[()].tobytes() == y[()].tobytes()
    if x.nbytes == 0:
        return True
    row_bytes = math.prod(x.shape[1:]) * x.dtype.itemsize
    if row_bytes > MAX_ARRAY_BYTES:
        raise ValueError("TH03 mesh array row exceeds comparison block budget")
    rows = max(1, MAX_ARRAY_BYTES // row_bytes)
    return all(
        x[start : start + rows].tobytes() == y[start : start + rows].tobytes()
        for start in range(0, x.shape[0], rows)
    )


def verify(control, experiment):
    digests = [_sha(control), _sha(experiment)]
    with h5py.File(control, "r") as a, h5py.File(experiment, "r") as b:
        if set(a) != set(b) or set(a.attrs) != set(b.attrs):
            raise ValueError("different HDF5 inventory")
        if "points" not in a or ATTR not in a.attrs:
            raise ValueError("missing TH03 mesh or metadata")
        for key in a.attrs:
            if key != ATTR and not _matching_attribute(a.attrs[key], b.attrs[key]):
                raise ValueError(f"root attribute differs: {key}")
        left, right = _json(a.attrs[ATTR]), _json(b.attrs[ATTR])
        raw_left = _raw_settings(left)
        raw_right = _raw_settings(right)
        if SETTING in raw_left or raw_right.pop(SETTING, None) != "true":
            raise ValueError("expected only the experiment to request consistent SST")
        if json.dumps(left, sort_keys=True) != json.dumps(right, sort_keys=True):
            raise ValueError("physical or numerical metadata differs")
        for key in a:
            for file in (a, b):
                if not isinstance(file.get(key, getlink=True), h5py.HardLink):
                    raise TypeError(f"linked dataset not supported: {key}")
            x, y = a[key], b[key]
            if not all(
                isinstance(buf, h5py.Dataset)
                and not buf.is_virtual
                and not buf.external
                and buf.dtype.kind in "uif"
                and buf.shape is not None
                and not buf.attrs
                for buf in (x, y)
            ):
                raise ValueError(f"not a plain TH03 mesh array: {key}")
            if not _matching_mesh_array(x, y):
                raise ValueError(f"mesh array differs: {key}")
        count = len(a)
    if digests != [_sha(control), _sha(experiment)]:
        raise ValueError("input changed during verification")
    return {
        "scope": "CONFIGURATION_ONLY",
        "control_sha256": digests[0],
        "experiment_sha256": digests[1],
        "matched_arrays": count,
        "only_setting_changed": SETTING,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("control", type=Path)
    parser.add_argument("experiment", type=Path)
    args = parser.parse_args()
    try:
        proof = verify(args.control, args.experiment)
    except (OSError, ValueError, TypeError, KeyError) as error:
        parser.exit(2, f"pair rejected: {error}\n")
    print(json.dumps(proof, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
