"""Fail-closed validation regressions for the V39 orientation diagnostic."""

from __future__ import annotations

import contextlib
import io
import json
import os
import struct
import sys
import tempfile
import threading
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
from scipy.io import mmwrite
from scipy.sparse import csr_matrix

SCRIPTS = Path(__file__).resolve().parents[2] / "scripts"
sys.path.insert(0, str(SCRIPTS))
import diagnose_pcd_orientations_v39 as v39
from diagnose_pcd_orientations_v39 import (
    analyze,
    certify_action,
    exact_schur,
    hotspot_coordinates,
    main,
    surrogate_schur,
)


def save_cfp(path: Path, array: np.ndarray) -> None:
    m = csr_matrix(array)
    n = m.shape[0]
    path.write_bytes(
        struct.pack("<8sQQ", b"CFDXFP01", n, m.nnz)
        + m.indptr.astype("<u4").tobytes()
        + m.indices.astype("<u4").tobytes()
        + m.data.astype("<f8").tobytes()
        + np.zeros(n * 2, dtype="<f8").tobytes()
    )


def save_mesh(path: Path, **overrides) -> None:
    import h5py

    datasets = {
        "points": np.array(
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
                [2.0, 0.0, 0.0],
                [3.0, 0.0, 0.0],
                [3.0, 1.0, 0.0],
                [2.0, 1.0, 0.0],
            ]
        ),
        "cell_offsets": np.array([0, 1, 2], dtype=np.uint64),
        "cell_faces": np.array([0, 1], dtype=np.uint64),
        "face_offsets": np.array([0, 4, 8], dtype=np.uint64),
        "face_vertices": np.arange(8, dtype=np.uint64),
    }
    datasets.update(overrides)
    with h5py.File(path, "w") as h5:
        for name, data in datasets.items():
            if data is not None:
                h5.create_dataset(name, data=data)


class V39Validation(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="cfdx_v39_val_")
        root = Path(self.tmp.name)
        n = 2
        u = np.diag(np.array([2.0, 4.0, 3.0, 5.0, 6.0, 7.0]))
        g = np.zeros((6, n))
        g[0, 0], g[3, 0], g[1, 1] = 0.5, 0.2, -0.3
        d = g.T
        c = -np.eye(n) + d @ np.linalg.solve(u, g)
        self.coupled = np.block([[u, g], [d, c]])
        self.A = root / "A.mtx"
        self.b = root / "b.mtx"
        self.mp = root / "mp.cfp"
        self.kp = root / "kp.cfp"
        self.fp = root / "fp.cfp"
        self.mesh = root / "mesh.cfdx.h5"
        self.out = root / "result.json"
        mmwrite(self.A, self.coupled)
        mmwrite(self.b, np.arange(1.0, 9.0).reshape((-1, 1)))
        save_cfp(self.mp, np.diag([2.0, 3.0]))
        save_cfp(self.kp, np.array([[4.0, 1.0], [-0.5, 3.0]]))
        save_cfp(self.fp, np.array([[2.0, 1.5], [-0.7, 1.0]]))
        save_mesh(self.mesh)

    def tearDown(self):
        self.tmp.cleanup()

    def audit(self, **kwargs):
        return analyze(self.A, self.b, self.mp, self.kp, self.fp, **kwargs)

    def args(self, output=None, mesh=False):
        argv = [
            "--coupled-A",
            str(self.A),
            "--coupled-b",
            str(self.b),
            "--mp",
            str(self.mp),
            "--kp",
            str(self.kp),
            "--fp",
            str(self.fp),
            "--output",
            str(output or self.out),
        ]
        if mesh:
            argv += ["--mesh", str(self.mesh)]
        return argv

    def run_main(self, argv):
        stderr = io.StringIO()
        with (
            contextlib.redirect_stderr(stderr),
            contextlib.redirect_stdout(io.StringIO()),
        ):
            code = main(argv)
        return code, stderr.getvalue()

    # -- single-read consistency -------------------------------------------
    def test_inputs_are_read_once_and_match_reported_sha(self):
        nominal = self.audit()
        original = v39.matrix_market
        mutated = self.coupled.copy()
        mutated[6, 6] -= 5.0

        def mutating_matrix_market(path):
            if Path(path) == self.A:
                mmwrite(self.A, mutated)
            return original(path)

        with mock.patch.object(v39, "matrix_market", mutating_matrix_market):
            report = self.audit()
        self.assertEqual(report, nominal)

    # -- CLI output handling ------------------------------------------------
    def test_cli_refuses_existing_output_and_preserves_it(self):
        self.out.write_text("keep me\n")
        code, _ = self.run_main(self.args())
        self.assertEqual(code, 2)
        self.assertEqual(self.out.read_text(), "keep me\n")

    def test_cli_refuses_output_equal_to_input_or_mesh(self):
        for target in (self.A, self.mesh):
            before = target.read_bytes()
            code, _ = self.run_main(self.args(output=target, mesh=True))
            self.assertEqual(code, 2)
            self.assertEqual(target.read_bytes(), before)

    def test_cli_output_symlink_and_temp_symlink_are_not_followed(self):
        victim = Path(self.tmp.name) / "victim.txt"
        victim.write_text("victim\n")
        link = Path(self.tmp.name) / "link.json"
        link.symlink_to(victim)
        code, _ = self.run_main(self.args(output=link))
        self.assertEqual(code, 2)
        self.assertEqual(victim.read_text(), "victim\n")
        # A pre-planted "<output>.tmp" symlink must not be written through.
        Path(str(self.out) + ".tmp").symlink_to(victim)
        code, _ = self.run_main(self.args())
        self.assertEqual(code, 0)
        self.assertEqual(victim.read_text(), "victim\n")
        json.loads(self.out.read_text())

    def test_cli_strict_numeric_tokens(self):
        for extra in (
            ["--max-cells", "1_0"],
            ["--max-cells", "+2"],
            ["--max-cells", "２"],
            ["--maximum-v39-action-defect", "nan"],
            ["--maximum-v39-action-defect", "inf"],
            ["--maximum-v39-action-defect", "1_0"],
            ["--maximum-v39-action-defect", "+1"],
            ["--maximum-v39-action-defect", "1e999"],
            ["--maximum-v39-action-defect", "0"],
            ["--maximum-v39-action-defect", "-1"],
        ):
            with self.subTest(extra=extra):
                code, _ = self.run_main(self.args() + extra)
                self.assertEqual(code, 2)
                self.assertFalse(self.out.exists())

    def test_cli_argv_validation_and_help(self):
        code, _ = self.run_main([123])
        self.assertEqual(code, 2)
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(main(["--help"]), 0)

    # -- dense helper validation --------------------------------------------
    def test_exact_and_surrogate_validation(self):
        a = np.eye(8)
        b = np.ones((8, 1))
        for bad_n in (True, 0, -1, 2.0, "2"):
            with self.subTest(n=bad_n):
                with self.assertRaises(ValueError):
                    exact_schur(a, b, bad_n)
                with self.assertRaises(ValueError):
                    surrogate_schur(a, bad_n, "scalar_velocity_diagonal")
        with self.assertRaises(ValueError):
            exact_schur([[1.0]], b, 2)
        with self.assertRaises(ValueError):
            exact_schur(a.astype(complex), b, 2)
        nan_a = a.copy()
        nan_a[0, 0] = np.nan
        with self.assertRaises(ValueError):
            exact_schur(nan_a, b, 2)
        with self.assertRaises(ValueError):
            surrogate_schur(nan_a, 2, "scalar_velocity_diagonal")
        with self.assertRaises(ValueError):
            surrogate_schur(np.eye(7), 2, "scalar_velocity_diagonal")

    def test_singular_blocks_raise_value_error_not_warning(self):
        singular_u = np.diag([0.0, 1.0, 1.0, 1.0, 1.0, 1.0, -1.0, -1.0])
        with self.assertRaises(ValueError):
            exact_schur(singular_u, np.ones((8, 1)), 2)
        # Zero cell-local 3x3 block (cells 0/1 ids are 0,2,4 and 1,3,5).
        a = np.eye(8)
        a[0, 0] = 0.0
        with self.assertRaises(ValueError):
            surrogate_schur(a, 2, "cell_local_3x3")

    def test_certify_action_validation(self):
        s = np.eye(2)
        rhs = np.ones(2)
        with self.assertRaises(ValueError):
            certify_action(s, rhs, np.eye(3))
        with self.assertRaises(ValueError):
            certify_action(np.array([[np.nan, 0.0], [0.0, 1.0]]), rhs, s)
        with self.assertRaises(ValueError):
            certify_action(np.zeros((0, 0)), np.zeros(0), np.zeros((0, 0)))
        with self.assertRaises(ValueError):
            certify_action(s, np.ones((2, 1)), s)

    def test_nonrepresentable_row_norms_and_mass_inverse(self):
        save_cfp(self.fp, np.diag([2.0e200, 1.0]))
        with self.assertRaisesRegex(ValueError, "row norm|action certificate"):
            self.audit()
        save_cfp(self.fp, np.array([[2.0, 1.5], [-0.7, 1.0]]))
        save_cfp(self.mp, np.diag([1.0e-320, 3.0]))
        with self.assertRaisesRegex(ValueError, "mass|commutator action"):
            self.audit()

    # -- HDF5 hotspot validation ---------------------------------------------
    def hotspots(self, mesh=None, rows=None, n=2):
        return hotspot_coordinates(
            mesh or self.mesh, rows if rows is not None else [{"cell": 0}], n
        )

    def test_hotspot_producer_form_accepted(self):
        rows = self.hotspots(rows=[{"cell": 0}, {"cell": 1}])
        self.assertEqual([row["center_m"][0] for row in rows], [0.5, 2.5])

    def test_hotspot_rejects_nonproducer_dtypes_and_negative_wrap(self):
        cases = {
            "int64 offsets": {"cell_offsets": np.array([0, 1, 2])},
            "negative face id": {
                "cell_faces": np.array([-1, 1], dtype=np.int64),
                "cell_offsets": np.array([0, 1, 2], dtype=np.int64),
                "face_offsets": np.array([0, 4, 8], dtype=np.int64),
                "face_vertices": np.arange(8, dtype=np.int64),
            },
            "float offsets": {
                "cell_offsets": np.array([0.0, 1.0, 2.0]),
            },
            "bool offsets": {"cell_offsets": np.array([False, True, True])},
            "float32 points": {
                "points": np.zeros((8, 3), dtype=np.float32),
            },
            "int points": {"points": np.zeros((8, 3), dtype=np.int64)},
        }
        for label, overrides in cases.items():
            with self.subTest(label=label):
                mesh = Path(self.tmp.name) / "bad.h5"
                save_mesh(mesh, **overrides)
                with self.assertRaises(ValueError):
                    self.hotspots(mesh=mesh)

    def test_hotspot_rejects_groups_scalars_and_external_links(self):
        import h5py

        mesh = Path(self.tmp.name) / "group.h5"
        save_mesh(mesh, points=None)
        with h5py.File(mesh, "a") as h5:
            h5.create_group("points")
        with self.assertRaises(ValueError):
            self.hotspots(mesh=mesh)

        mesh = Path(self.tmp.name) / "scalar.h5"
        save_mesh(mesh, cell_offsets=np.array(0, dtype=np.uint64))
        with self.assertRaises(ValueError):
            self.hotspots(mesh=mesh)

        other = Path(self.tmp.name) / "other.h5"
        save_mesh(other)
        mesh = Path(self.tmp.name) / "external.h5"
        save_mesh(mesh, points=None)
        with h5py.File(mesh, "a") as h5:
            h5["points"] = h5py.ExternalLink(str(other), "points")
        with self.assertRaises(ValueError):
            self.hotspots(mesh=mesh)

    def test_hotspot_rejects_duplicate_and_degenerate_topology(self):
        cases = {
            "duplicate face in cell": {
                "cell_offsets": np.array([0, 2, 3], dtype=np.uint64),
                "cell_faces": np.array([0, 0, 1], dtype=np.uint64),
            },
            "duplicate vertex in face": {
                "face_vertices": np.array([0, 1, 2, 2, 4, 5, 6, 7], dtype=np.uint64),
            },
            "two-vertex face": {
                "face_offsets": np.array([0, 2, 6], dtype=np.uint64),
                "face_vertices": np.array([0, 1, 4, 5, 6, 7], dtype=np.uint64),
            },
        }
        for label, overrides in cases.items():
            with self.subTest(label=label):
                mesh = Path(self.tmp.name) / "topo.h5"
                save_mesh(mesh, **overrides)
                with self.assertRaises(ValueError):
                    self.hotspots(mesh=mesh)

    def test_hotspot_rejects_huge_dataset_before_reading_it(self):
        import h5py

        mesh = Path(self.tmp.name) / "huge.h5"
        save_mesh(mesh, points=None)
        with h5py.File(mesh, "a") as h5:
            h5.create_dataset(
                "points",
                shape=(9_000_000, 3),
                dtype=np.float64,
                chunks=(1024, 3),
                compression="gzip",
            )
        with self.assertRaises(ValueError):
            self.hotspots(mesh=mesh)

    def test_hotspot_rejects_fifo_and_non_hdf5_and_missing_h5py(self):
        fifo = Path(self.tmp.name) / "mesh.fifo"
        os.mkfifo(fifo)
        outcome = {}

        def call():
            try:
                self.hotspots(mesh=fifo)
                outcome["result"] = "accepted"
            except BaseException as exc:  # noqa: BLE001 - recorded for assert
                outcome["result"] = type(exc).__name__

        worker = threading.Thread(target=call, daemon=True)
        worker.start()
        worker.join(timeout=5)
        self.assertFalse(worker.is_alive(), "FIFO mesh blocked the diagnostic")
        self.assertEqual(outcome.get("result"), "ValueError")

        plain = Path(self.tmp.name) / "plain.h5"
        plain.write_bytes(b"not hdf5")
        with self.assertRaises(ValueError):
            self.hotspots(mesh=plain)

        with (
            mock.patch.dict(sys.modules, {"h5py": None}),
            self.assertRaises(ValueError),
        ):
            self.hotspots()

    def test_hotspot_top_rows_and_center_validation(self):
        for rows in ([{"cell": True}], [{"cell": 2}], [{"cell": -1}], [{}], "x"):
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                self.hotspots(rows=rows)
        mesh = Path(self.tmp.name) / "huge_coords.h5"
        save_mesh(mesh, points=np.full((8, 3), 1.0e308))
        with self.assertRaises(ValueError):
            self.hotspots(mesh=mesh)

    def test_mesh_must_be_distinct_from_inputs(self):
        with self.assertRaises(ValueError):
            self.audit(mesh_file=self.mp)
        report = self.audit(mesh_file=self.mesh)
        self.assertTrue(report["mesh_geometry_used"])


if __name__ == "__main__":
    unittest.main()
