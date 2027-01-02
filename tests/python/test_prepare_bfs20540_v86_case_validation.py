import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

try:
    import h5py
except ImportError:
    h5py = None

from scripts import prepare_bfs20540_v86_case as mod


def _setup(raw_overrides=None, **setup_overrides):
    # Producer form: the V85 preparation also enables v83 (and disables v84).
    raw = {
        "v83_provisional_outer_merit_progress": "enabled",
        "v84_bounded_nonmonotone_outer_progress": "disabled",
        "v85_bounded_nonmonotone_outer_progress": "enabled",
    }
    raw.update(raw_overrides or {})
    setup = {
        "transient": False,
        "numerics": {"max_iterations": 100, "raw_settings": raw},
        "boundary_conditions": [
            {"patch_name": "inlet", "velocity_vector": [44.2, 0.0, 0.0]}
        ],
    }
    setup.update(setup_overrides)
    return setup


def _write_case(path, setup=None, attrs=None, setup_json=None):
    with h5py.File(path, "w") as h:
        h.attrs["n_cells"] = 20540
        h.attrs["topology_hash"] = "topo"
        h.attrs["mesh_hash"] = "mesh"
        h.attrs["geometry_hash"] = "geom"
        h.attrs["boundary_patches"] = "patches"
        h.attrs["case_setup_json"] = (
            setup_json if setup_json is not None else json.dumps(setup or _setup())
        )
        for key, value in (attrs or {}).items():
            if key in h.attrs:
                del h.attrs[key]
            if value is not None:
                h.attrs[key] = value
        h.create_dataset("cells", data=np.array([1.5, np.nan], dtype="f8"))
    return path


@unittest.skipUnless(h5py is not None, "h5py required")
class PrepareBFS20540V86CaseTests(unittest.TestCase):
    def test_nominal_changes_only_v86_setting(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            source = _write_case(root / "source.h5")
            before = source.read_bytes()
            out = root / "v86.h5"
            result = mod.prepare(source, out)
            self.assertEqual(source.read_bytes(), before)
            self.assertEqual(result["n_cells"], 20540)
            self.assertEqual(result["max_outer"], 100)
            self.assertEqual(
                result["source_sha256"], hashlib.sha256(before).hexdigest()
            )
            with h5py.File(out) as h:
                setup = json.loads(h.attrs["case_setup_json"])
            self.assertEqual(
                setup["numerics"]["raw_settings"]["v86_bfs_physical_trust_region"],
                "enabled",
            )

    def test_rejects_coerced_or_forged_setup(self):
        bad_setups = [
            _setup(
                numerics={
                    "max_iterations": 100.0,
                    "raw_settings": {
                        "v85_bounded_nonmonotone_outer_progress": "enabled"
                    },
                }
            ),
            _setup({"v86_bfs_physical_trust_region": "enabled"}),
            _setup({"v87_future_experiment": "enabled"}),
            _setup(transient=True),
            _setup(qualified=True),
            _setup(
                boundary_conditions=[
                    {"patch_name": "inlet", "velocity_vector": [44.2, 0.0, 0.0]},
                    {"patch_name": "inlet", "velocity_vector": [44.2, 0.0, 0.0]},
                ]
            ),
            _setup(
                boundary_conditions=[
                    {"patch_name": "inlet", "velocity_vector": ["44.2", 0.0, 0.0]}
                ]
            ),
        ]
        for setup in bad_setups:
            with (
                self.subTest(setup=repr(setup)[:80]),
                tempfile.TemporaryDirectory() as d,
            ):
                root = Path(d)
                source = _write_case(root / "source.h5", setup=setup)
                with self.assertRaises((ValueError, RuntimeError)):
                    mod.prepare(source, root / "out.h5")
                self.assertFalse((root / "out.h5").exists())

    def test_rejects_duplicate_json_keys_and_coerced_n_cells(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            text = json.dumps(_setup())
            dup = text.replace(
                '"transient": false', '"transient": true, "transient": false'
            )
            source = _write_case(root / "source.h5", setup_json=dup)
            with self.assertRaises((ValueError, RuntimeError)):
                mod.prepare(source, root / "out.h5")
        for n_cells in ("020540", "20540 ", 20540.9, True):
            with self.subTest(n_cells=n_cells), tempfile.TemporaryDirectory() as d:
                root = Path(d)
                source = _write_case(root / "source.h5", attrs={"n_cells": n_cells})
                with self.assertRaises((ValueError, RuntimeError)):
                    mod.prepare(source, root / "out.h5")

    def test_rejects_symlink_source_and_dangling_symlink_destination(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            source = _write_case(root / "source.h5")
            link = root / "link.h5"
            link.symlink_to(source)
            with self.assertRaises((ValueError, RuntimeError, OSError)):
                mod.prepare(link, root / "out.h5")
            victim = root / "victim.h5"
            dangling = root / "dangling.h5"
            dangling.symlink_to(victim)
            with self.assertRaises((ValueError, RuntimeError, OSError)):
                mod.prepare(source, dangling)
            self.assertFalse(victim.exists())

    def test_main_clean_error(self):
        self.assertEqual(mod.main(["/nonexistent/source.h5", "/tmp/out-v86.h5"]), 2)


if __name__ == "__main__":
    unittest.main()
