import hashlib
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

try:
    import h5py
except ImportError:
    h5py = None

from scripts import prepare_bfs20540_v89_case as mod

REPO_ROOT = Path(__file__).resolve().parents[2]


def _setup(raw_overrides=None, **setup_overrides):
    # Raw settings of a legitimate V88 case: V85 enables v83/sst_outer_
    # provisional and disables v84, then V86, V87 and V88 enable theirs.
    raw = {
        "sst_outer_provisional": "enabled",
        "v83_provisional_outer_merit_progress": "enabled",
        "v84_bounded_nonmonotone_outer_progress": "disabled",
        "v85_bounded_nonmonotone_outer_progress": "enabled",
        "v86_bfs_physical_trust_region": "enabled",
        "v87_bfs_early_velocity_screen": "enabled",
        "v88_bfs_local_step_trust": "enabled",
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


def _write_case(path, setup=None, attrs=None, setup_json=None, with_nan=False):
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
        group = h.create_group("mesh")
        group.attrs["note"] = "keep"
        dataset = group.create_dataset(
            "cells", data=np.array([1.5, np.nan if with_nan else 2.5], dtype="f8")
        )
        dataset.attrs["units"] = "m"
    return path


@unittest.skipUnless(h5py is not None, "h5py required")
class PrepareBFS20540V89CaseTests(unittest.TestCase):
    def _rejects(self, source, root):
        out = root / "out.h5"
        with self.assertRaises((ValueError, RuntimeError, OSError)):
            mod.prepare(source, out)
        self.assertFalse(os.path.lexists(out))

    def test_nominal_changes_only_v89_setting(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            source = _write_case(root / "source.h5", with_nan=True)
            before = source.read_bytes()
            out = root / "nested" / "v89.h5"
            result = mod.prepare(source, out)
            self.assertEqual(source.read_bytes(), before)
            self.assertEqual(
                set(result),
                {
                    "n_cells",
                    "only_change",
                    "source_sha256",
                    "output_sha256",
                    "qualified",
                },
            )
            self.assertEqual(result["n_cells"], 20540)
            self.assertEqual(
                result["only_change"], "v89_bfs_pressure_transverse_trust=enabled"
            )
            self.assertIs(result["qualified"], False)
            self.assertEqual(
                result["source_sha256"], hashlib.sha256(before).hexdigest()
            )
            self.assertEqual(
                result["output_sha256"], hashlib.sha256(out.read_bytes()).hexdigest()
            )
            with h5py.File(out) as h:
                setup = json.loads(h.attrs["case_setup_json"])
                self.assertTrue(np.isnan(h["mesh/cells"][1]))
                self.assertEqual(h["mesh"].attrs["note"], "keep")
                self.assertEqual(h["mesh/cells"].attrs["units"], "m")
            raw = setup["numerics"]["raw_settings"]
            self.assertEqual(raw["v89_bfs_pressure_transverse_trust"], "enabled")
            self.assertEqual(raw["v88_bfs_local_step_trust"], "enabled")
            self.assertEqual(raw["v87_bfs_early_velocity_screen"], "enabled")
            self.assertEqual(raw["v86_bfs_physical_trust_region"], "enabled")
            self.assertEqual(raw["v85_bounded_nonmonotone_outer_progress"], "enabled")

    def test_disabled_v89_is_enabled(self):
        # The solver accepts enabled/disabled for this flag and the V88
        # preparation passes a disabled v89 through, so enabling it is the
        # purpose of this script (same rule as v85-v88 for their own flag).
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            source = _write_case(
                root / "source.h5",
                setup=_setup({"v89_bfs_pressure_transverse_trust": "disabled"}),
            )
            out = root / "v89.h5"
            mod.prepare(source, out)
            with h5py.File(out) as h:
                setup = json.loads(h.attrs["case_setup_json"])
            self.assertEqual(
                setup["numerics"]["raw_settings"]["v89_bfs_pressure_transverse_trust"],
                "enabled",
            )

    def test_rejects_coerced_or_forged_setup(self):
        bad_setups = [
            _setup(
                numerics={
                    "max_iterations": 100.0,
                    "raw_settings": _setup()["numerics"]["raw_settings"],
                }
            ),
            _setup({"v89_bfs_pressure_transverse_trust": "enabled"}),
            _setup({"v89_bfs_pressure_transverse_trust": "yes"}),
            _setup({"v90_pseudo_provisional_momentum": "enabled"}),
            _setup({"v84_bounded_nonmonotone_outer_progress": "enabled"}),
            _setup({"v88_bfs_local_step_trust": "disabled"}),
            _setup({"v87_bfs_early_velocity_screen": "disabled"}),
            _setup({"v86_bfs_physical_trust_region": "disabled"}),
            _setup({"v85_bounded_nonmonotone_outer_progress": "disabled"}),
            _setup({"some_setting": 1}),
            _setup(transient=True),
            _setup(qualified=True),
            _setup(
                boundary_conditions=[
                    {"patch_name": "inlet", "velocity_vector": [10.0, 0.0, 0.0]}
                ]
            ),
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
            {"transient": False},
            ["not", "an", "object"],
        ]
        for setup in bad_setups:
            with (
                self.subTest(setup=repr(setup)[:80]),
                tempfile.TemporaryDirectory() as d,
            ):
                root = Path(d)
                source = _write_case(root / "source.h5", setup=setup)
                self._rejects(source, root)

    def test_rejects_duplicate_nonfinite_and_oversized_json(self):
        text = json.dumps(_setup())
        cases = [
            text.replace('"transient": false', '"transient": true, "transient": false'),
            text.replace('"max_iterations": 100', '"max_iterations": NaN'),
            text.replace('"max_iterations": 100', '"max_iterations": 1e999'),
            text.replace(
                '"transient": false',
                '"transient": false, "pad": "' + "x" * 1_000_001 + '"',
            ),
        ]
        for setup_json in cases:
            with (
                self.subTest(setup_json=setup_json[:60]),
                tempfile.TemporaryDirectory() as d,
            ):
                root = Path(d)
                source = _write_case(root / "source.h5", setup_json=setup_json)
                self._rejects(source, root)

    def test_rejects_coerced_n_cells_and_missing_provenance(self):
        for attrs in (
            {"n_cells": "020540"},
            {"n_cells": "20540 "},
            {"n_cells": 20540.9},
            {"n_cells": np.array([20540])},
            {"n_cells": None},
            {"topology_hash": None},
            {"mesh_hash": ""},
            {"geometry_hash": 7},
            {"boundary_patches": None},
            {"case_setup_json": None},
        ):
            with self.subTest(attrs=attrs), tempfile.TemporaryDirectory() as d:
                root = Path(d)
                source = _write_case(root / "source.h5", attrs=attrs)
                self._rejects(source, root)

    def test_rejects_symlink_source_and_dangling_symlink_destination(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            source = _write_case(root / "source.h5")
            link = root / "link.h5"
            link.symlink_to(source)
            self._rejects(link, root)
            victim = root / "victim.h5"
            dangling = root / "dangling.h5"
            dangling.symlink_to(victim)
            with self.assertRaises((ValueError, RuntimeError, OSError)):
                mod.prepare(source, dangling)
            self.assertFalse(victim.exists())
            self.assertTrue(dangling.is_symlink())

    def test_rejects_existing_destination_and_source_itself(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            source = _write_case(root / "source.h5", with_nan=True)
            before = source.read_bytes()
            with self.assertRaises((ValueError, RuntimeError, OSError)):
                mod.prepare(source, source)
            hard = root / "hard.h5"
            os.link(source, hard)
            with self.assertRaises((ValueError, RuntimeError, OSError)):
                mod.prepare(source, hard)
            self.assertEqual(source.read_bytes(), before)

    def test_fifo_source_rejected_without_blocking(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            fifo = root / "source.h5"
            os.mkfifo(fifo)
            probe = (
                "from scripts import prepare_bfs20540_v89_case as mod\n"
                "try:\n"
                f"    mod.prepare({str(fifo)!r}, {str(root / 'out.h5')!r})\n"
                "except (ValueError, RuntimeError, OSError):\n"
                "    raise SystemExit(3)\n"
            )
            completed = subprocess.run(
                [sys.executable, "-c", probe],
                cwd=REPO_ROOT,
                capture_output=True,
                text=True,
                timeout=5,
                check=False,
            )
            self.assertEqual(completed.returncode, 3, completed.stderr)
            self.assertFalse((root / "out.h5").exists())

    def test_main_clean_error(self):
        self.assertEqual(mod.main(["/nonexistent/source.h5", "/tmp/out-v89.h5"]), 2)
        with self.assertRaises(SystemExit) as caught:
            mod.main(["--hel"])
        self.assertEqual(caught.exception.code, 2)


if __name__ == "__main__":
    unittest.main()
