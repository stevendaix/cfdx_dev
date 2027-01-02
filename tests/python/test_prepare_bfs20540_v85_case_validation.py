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

from scripts import prepare_bfs20540_v85_case as mod

REQUIRED = {
    "v7_post_sst_momentum_gate": "true",
    "v8_global_nonlinear_residual": "true",
    "v13_joint_globalization": "true",
    "v14_monotone_global_merit": "true",
    "pressure_high_low_production": "true",
}


def _setup(raw_overrides=None, drop_raw=(), **setup_overrides):
    raw = dict(
        REQUIRED,
        pressure_linear_tolerance="1e-11",
        sst_transport_max_iterations="100",
    )
    raw.update(raw_overrides or {})
    for key in drop_raw:
        raw.pop(key, None)
    setup = {
        "transient": False,
        "numerics": {
            "coupled_solver": "SIMPLE",
            "max_iterations": 500,
            "raw_settings": raw,
        },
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
class PrepareBFS20540V85CaseTests(unittest.TestCase):
    def test_nominal_case_changes_only_declared_settings(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            source = _write_case(root / "source.h5")
            out = root / "v85.h5"
            before = source.read_bytes()
            result = mod.prepare(source, out, 100)
            self.assertEqual(source.read_bytes(), before)
            self.assertEqual(result["n_cells"], 20540)
            self.assertEqual(result["max_outer_iterations"], 100)
            self.assertFalse(result["final_qualified"])
            self.assertEqual(
                result["source_sha256"], hashlib.sha256(before).hexdigest()
            )
            self.assertEqual(
                result["output_sha256"],
                hashlib.sha256(out.read_bytes()).hexdigest(),
            )
            with h5py.File(out, "r") as f:
                setup = json.loads(f.attrs["case_setup_json"])
                raw = setup["numerics"]["raw_settings"]
                self.assertEqual(setup["numerics"]["max_iterations"], 100)
                self.assertEqual(raw["sst_outer_provisional"], "enabled")
                self.assertEqual(raw["v83_provisional_outer_merit_progress"], "enabled")
                self.assertEqual(
                    raw["v84_bounded_nonmonotone_outer_progress"], "disabled"
                )
                self.assertEqual(
                    raw["v85_bounded_nonmonotone_outer_progress"], "enabled"
                )
                self.assertEqual(f["cells"][:].tolist(), [11, 22, 33])

    def test_destination_never_overwritten_or_followed(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            source = _write_case(root / "source.h5")
            existing = root / "existing.h5"
            existing.write_bytes(b"sentinel")
            with self.assertRaises((ValueError, FileExistsError, OSError)):
                mod.prepare(source, existing)
            self.assertEqual(existing.read_bytes(), b"sentinel")

            victim = root / "victim.h5"
            victim.write_bytes(b"victim")
            link = root / "link.h5"
            link.symlink_to(victim)
            with self.assertRaises((ValueError, FileExistsError, OSError)):
                mod.prepare(source, link)
            self.assertEqual(victim.read_bytes(), b"victim")

            hard = root / "hard.h5"
            os.link(source, hard)
            before = source.read_bytes()
            with self.assertRaises((ValueError, FileExistsError, OSError)):
                mod.prepare(source, hard)
            self.assertEqual(source.read_bytes(), before)

            source_link = root / "source_link.h5"
            source_link.symlink_to(source)
            with self.assertRaises((ValueError, OSError)):
                mod.prepare(source_link, root / "out.h5")
            self.assertFalse((root / "out.h5").exists())

    def test_count_must_be_plain_int_in_range(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            source = _write_case(root / "source.h5")
            for bad in (0, 101, True, 1.5, "10", None):
                with self.subTest(count=bad):
                    out = root / f"out_{bad}.h5"
                    with self.assertRaises((ValueError, TypeError)):
                        mod.prepare(source, out, bad)
                    self.assertFalse(out.exists())

    def test_case_attributes_not_coerced(self):
        cases = [
            {"attrs": {"n_cells": 20540.9}},
            {"attrs": {"n_cells": "20540"}},
            {"attrs": {"n_cells": [20540]}},
            {"attrs": {"n_cells": None}},
            {"attrs": {"source_case_name": None}},
            {"attrs": {"mesh_hash": None}},
            {"attrs": {"topology_hash": ""}},
            {"attrs": {"case_setup_json": None}},
        ]
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            for index, kwargs in enumerate(cases):
                with self.subTest(case=kwargs):
                    source = _write_case(root / f"s{index}.h5", **kwargs)
                    out = root / f"o{index}.h5"
                    with self.assertRaises(ValueError):
                        mod.prepare(source, out)
                    self.assertFalse(out.exists())

    def test_setup_contract_is_strict(self):
        setups = [
            _setup({"pressure_linear_tolerance": "nan"}),
            _setup({"pressure_linear_tolerance": "0"}),
            _setup({"pressure_linear_tolerance": "-1e-12"}),
            _setup({"pressure_linear_tolerance": " 1e-12 "}),
            _setup({"pressure_linear_tolerance": "1_0e-12"}),
            _setup({"pressure_linear_tolerance": 1e-12}),
            _setup(drop_raw=("pressure_linear_tolerance",)),
            _setup({"sst_transport_max_iterations": "2001"}),
            _setup({"sst_transport_max_iterations": "1_0"}),
            _setup({"sst_transport_max_iterations": "+10"}),
            _setup({"sst_transport_max_iterations": 100}),
            _setup(drop_raw=("sst_transport_max_iterations",)),
            _setup({"v86_bfs_physical_trust_region": "enabled"}),
            _setup({"v85_bounded_nonmonotone_outer_progress": "enabled"}),
            _setup({"sst_outer_provisional": "yes"}),
            _setup(transient=0),
            _setup(qualified=True),
        ]
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            for index, setup in enumerate(setups):
                with self.subTest(index=index):
                    source = _write_case(root / f"s{index}.h5", setup=setup)
                    out = root / f"o{index}.h5"
                    with self.assertRaises(ValueError):
                        mod.prepare(source, out)
                    self.assertFalse(out.exists())

    def test_setup_json_duplicates_and_constants_rejected(self):
        raw = dict(
            REQUIRED,
            pressure_linear_tolerance="1e-11",
            sst_transport_max_iterations="100",
        )
        numerics = json.dumps(
            {"coupled_solver": "SIMPLE", "max_iterations": 5, "raw_settings": raw}
        )
        texts = [
            '{"transient":true,"transient":false,"numerics":' + numerics + "}",
            '{"transient":false,"numerics":' + numerics + ',"x":NaN}',
            "[]",
            '"not an object"',
        ]
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            for index, text in enumerate(texts):
                with self.subTest(index=index):
                    source = _write_case(root / f"s{index}.h5", setup_json=text)
                    out = root / f"o{index}.h5"
                    with self.assertRaises(ValueError):
                        mod.prepare(source, out)
                    self.assertFalse(out.exists())

    def test_main_returns_clean_error_code(self):
        main = getattr(mod, "main", None)
        self.assertIsNotNone(main, "script must expose main()")
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            source = _write_case(root / "source.h5")
            out = root / "out.h5"
            self.assertEqual(main([str(source), str(out), "--max-outer", "10"]), 0)
            self.assertTrue(out.exists())
            self.assertEqual(main([str(source), str(out)]), 2)
            with self.assertRaises(SystemExit):
                main([str(source), str(root / "x.h5"), "--max", "10"])


if __name__ == "__main__":
    unittest.main()
