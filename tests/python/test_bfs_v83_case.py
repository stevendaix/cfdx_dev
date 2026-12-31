import hashlib
import json
import os
import tempfile
import unittest
from pathlib import Path

import numpy as np

try:
    import h5py
except ImportError:
    h5py = None
from scripts.enable_bfs20540_v83_progress import REQUIRED, main, make_progress_case


def _setup(raw_overrides=None, **setup_overrides):
    raw = dict(
        REQUIRED,
        pressure_linear_tolerance="1e-11",
        sst_transport_max_iterations="10",
    )
    raw.update(raw_overrides or {})
    setup = {
        "transient": False,
        "numerics": {"coupled_solver": "SIMPLE", "raw_settings": raw},
    }
    setup.update(setup_overrides)
    return setup


def _write_case(path, setup=None, attrs=None, setup_json=None):
    with h5py.File(path, "w") as h:
        h.attrs["n_cells"] = 20540
        h.attrs["source_case_name"] = "backwardFacingStep2D"
        h.attrs["mesh_hash"] = "same_mesh"
        h.attrs["topology_hash"] = "same_topology"
        h.attrs["case_setup_json"] = (
            setup_json if setup_json is not None else json.dumps(setup or _setup())
        )
        for key, value in (attrs or {}).items():
            if key in h.attrs:
                del h.attrs[key]
            if value is not None:
                h.attrs[key] = value
        h.create_dataset("cells", data=np.array([11, 22, 33], dtype="i8"))
    return path


@unittest.skipUnless(h5py is not None, "h5py required")
class BFS20540V83CaseTests(unittest.TestCase):
    def test_case_preserves_mesh_and_thresholds(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            s = root / "original.h5"
            out = root / "progress.h5"
            setup = {
                "transient": False,
                "numerics": {
                    "coupled_solver": "SIMPLE",
                    "raw_settings": dict(
                        REQUIRED,
                        pressure_linear_tolerance="1e-11",
                        sst_transport_max_iterations="10",
                    ),
                },
            }
            with h5py.File(s, "w") as h:
                h.attrs["n_cells"] = 20540
                h.attrs["source_case_name"] = "backwardFacingStep2D"
                h.attrs["mesh_hash"] = "same_mesh"
                h.attrs["topology_hash"] = "same_topology"
                h.attrs["case_setup_json"] = json.dumps(setup)
                h.create_dataset("cells", data=np.array([11, 22, 33], dtype="i8"))
            result = make_progress_case(s, out)
            self.assertFalse(result["physics_qualified"])
            with h5py.File(out, "r") as f:
                changed = json.loads(f.attrs["case_setup_json"])
                raw = changed["numerics"]["raw_settings"]
                self.assertEqual(raw["sst_outer_provisional"], "enabled")
                self.assertEqual(raw["v83_provisional_outer_merit_progress"], "enabled")
                self.assertEqual(raw["pressure_linear_tolerance"], "1e-11")
                self.assertEqual(f["cells"][:].tolist(), [11, 22, 33])
            with self.assertRaises(ValueError):
                make_progress_case(s, s)
            with h5py.File(s, "r+") as f:
                f.attrs["n_cells"] = 152
            with self.assertRaises(ValueError):
                make_progress_case(s, root / "wrong_mesh.h5")
            with h5py.File(s, "r+") as f:
                f.attrs["n_cells"] = 20540
                setup["numerics"]["raw_settings"]["v8_global_nonlinear_residual"] = (
                    "false"
                )
                f.attrs["case_setup_json"] = json.dumps(setup)
            with self.assertRaises(ValueError):
                make_progress_case(s, root / "missing_v8.h5")

    def test_existing_or_linked_destination_is_never_overwritten(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            s = _write_case(root / "original.h5")
            existing = root / "existing.h5"
            existing.write_bytes(b"sentinel")
            with self.assertRaises(FileExistsError):
                make_progress_case(s, existing)
            self.assertEqual(existing.read_bytes(), b"sentinel")
            link = root / "link.h5"
            link.symlink_to(existing)
            with self.assertRaises(FileExistsError):
                make_progress_case(s, link)
            self.assertEqual(existing.read_bytes(), b"sentinel")
            hard = root / "hard.h5"
            os.link(s, hard)
            before = hashlib.sha256(s.read_bytes()).hexdigest()
            with self.assertRaises(FileExistsError):
                make_progress_case(s, hard)
            self.assertEqual(hashlib.sha256(s.read_bytes()).hexdigest(), before)

    def test_source_symlink_rejected_and_failure_leaves_no_destination(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            s = _write_case(root / "original.h5")
            link = root / "source_link.h5"
            link.symlink_to(s)
            with self.assertRaises(ValueError):
                make_progress_case(link, root / "out.h5")
            self.assertFalse((root / "out.h5").exists())
            bad = _write_case(
                root / "bad.h5",
                _setup({"pressure_linear_tolerance": "nan"}),
            )
            with self.assertRaises(ValueError):
                make_progress_case(bad, root / "bad_out.h5")
            self.assertFalse((root / "bad_out.h5").exists())

    def test_noncanonical_or_out_of_producer_range_settings_rejected(self):
        cases = (
            [
                {"pressure_linear_tolerance": value}
                for value in ("nan", "-1e-11", "0", " 1e-11", "+1e-11", "1e-10", 1e-11)
            ]
            + [
                {"sst_transport_max_iterations": value}
                for value in ("2001", "010", "+10", " 10", "9", 10)
            ]
            + [
                {"sst_outer_provisional": "yes"},
                {"v83_provisional_outer_merit_progress": "yes"},
                {
                    "sst_outer_provisional": "enabled",
                    "v83_provisional_outer_merit_progress": "enabled",
                },
                {"v84_bounded_nonmonotone_outer_progress": "enabled"},
            ]
        )
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            for index, overrides in enumerate(cases):
                with self.subTest(overrides=overrides):
                    s = _write_case(root / f"case{index}.h5", _setup(overrides))
                    out = root / f"out{index}.h5"
                    with self.assertRaises(ValueError):
                        make_progress_case(s, out)
                    self.assertFalse(out.exists())

    def test_attribute_and_setup_types_are_exact(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            variants = [
                {"attrs": {"n_cells": 20540.0}},
                {"attrs": {"n_cells": "20540"}},
                {"attrs": {"source_case_name": ["backwardFacingStep2D"]}},
                {"attrs": {"n_cells": [20540]}},
                {"attrs": {"mesh_hash": None}},
                {"attrs": {"topology_hash": None}},
                {"setup": _setup(transient="false")},
                {"setup": _setup(transient=0)},
                {"setup": _setup(physics_qualified=True)},
                {
                    "setup_json": (
                        '{"transient":false,"transient":false,"numerics":'
                        + json.dumps(_setup()["numerics"])
                        + "}"
                    )
                },
                {
                    "setup_json": json.dumps(_setup())[:-1] + ',"extra":NaN}',
                },
            ]
            for index, variant in enumerate(variants):
                with self.subTest(variant=index):
                    s = _write_case(root / f"case{index}.h5", **variant)
                    out = root / f"out{index}.h5"
                    with self.assertRaises(ValueError):
                        make_progress_case(s, out)
                    self.assertFalse(out.exists())

    def test_nested_and_nan_datasets_preserved(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            s = _write_case(root / "original.h5")
            with h5py.File(s, "r+") as h:
                group = h.create_group("mesh")
                group.create_dataset("values", data=np.array([1.0, np.nan], dtype="f8"))
            out = root / "progress.h5"
            result = make_progress_case(s, out)
            self.assertFalse(result["physics_qualified"])
            with h5py.File(out, "r") as h:
                values = h["mesh/values"][:]
            self.assertEqual(values[0], 1.0)
            self.assertTrue(np.isnan(values[1]))

    def test_main_returns_clean_status(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            s = _write_case(root / "original.h5")
            self.assertEqual(main([str(s), str(root / "out.h5")]), 0)
            self.assertEqual(main([str(s), str(root / "out.h5")]), 2)
            self.assertEqual(main([str(root / "missing.h5"), str(root / "x.h5")]), 2)


if __name__ == "__main__":
    unittest.main()
