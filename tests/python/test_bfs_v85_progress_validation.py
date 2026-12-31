"""Fail-closed validation tests for plot_bfs_v85_progress."""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

SCRIPT = Path(__file__).resolve().parents[2] / "scripts/plot_bfs_v85_progress.py"
SPEC = importlib.util.spec_from_file_location("cfdx_v85_progress_val", SCRIPT)
M = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(M)
N = 20540
POINTS = [(0.0, 0.0, 0.0), (0.254, 0.0, 0.0), (0.0, 0.0381, 0.0)]
COMMIT = (
    "GLOBAL_PROGRESS_COMMITTED_V85 iteration={it} committed={it} k_debt=0 "
    "omega_debt=0 merit=0.9 U=0.9 U_global=0.4 k=0.8 omega=0.01 "
    "p_continuity=1e-16 converged=0 qualified=0\n"
)
TRIAL = (
    "GLOBAL_PROGRESS_TRIAL_V85 iteration=2 accepted=0 baseline=0 nonmonotone=1 "
    "reason=merit_window_guard U=0.9 U_global=0.4 p_continuity=1e-16 k=0.8 "
    "omega=0.01 merit=0.9 k_debt=1 omega_debt=0 qualified=0\n"
)


def write_vtu(path, n=N, points=POINTS, iteration=None, ux0=-1.0):
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk

    pts = vtk.vtkPoints()
    for c in points:
        pts.InsertNextPoint(*c)
    grid = vtk.vtkUnstructuredGrid()
    grid.SetPoints(pts)
    for _ in range(n):
        tri = vtk.vtkTriangle()
        for j, pid in enumerate((0, 1, 2)):
            tri.GetPointIds().SetId(j, pid)
        grid.InsertNextCell(tri.GetCellType(), tri.GetPointIds())
    fields = {
        "u_x": [ux0] + [40.0] * (n - 1),
        "u_y": [0.0] * n,
        "p": [-1000.0] * n,
        "k": [0.001] * n,
        "omega": [100.0] * n,
    }
    for name, vals in fields.items():
        a = numpy_to_vtk(np.asarray(vals, dtype=np.float64), deep=True)
        a.SetName(name)
        grid.GetCellData().AddArray(a)
    if iteration is not None:
        a = numpy_to_vtk(np.asarray([iteration], dtype=np.uint64), deep=True)
        a.SetName("iteration")
        grid.GetFieldData().AddArray(a)
    writer = vtk.vtkXMLUnstructuredGridWriter()
    writer.SetFileName(str(path))
    writer.SetInputData(grid)
    writer.SetDataModeToAscii()
    writer.Write()
    return path


def h5_arrays(points=POINTS):
    return {
        "points": np.asarray(points, dtype=np.float64),
        "cell_offsets": np.arange(0, 4 * N + 1, 4, dtype=np.uint64),
        "cell_faces": np.arange(4 * N, dtype=np.uint64),
        "face_offsets": np.arange(0, 3 * (4 * N) + 1, 3, dtype=np.uint64),
        "face_vertices": np.tile(np.asarray([0, 1, 2], dtype=np.uint64), 4 * N),
    }


def write_h5(path, arrays=None, soft_link=False):
    arrays = h5_arrays() if arrays is None else arrays
    with h5py.File(path, "w") as f:
        for name, data in arrays.items():
            if soft_link and name == "points":
                f.create_dataset("real_points", data=data)
                f["points"] = h5py.SoftLink("/real_points")
            else:
                f.create_dataset(name, data=data)
    return path


class Fixture(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.log = self.root / "native.stderr"
        self.log.write_text(COMMIT.format(it=2) + COMMIT.format(it=3))
        self.cases = self.root / "cases"
        self.cases.mkdir()
        self.h5 = write_h5(self.root / "case.h5")
        orig = M.base.render_vtk

        def fake_render(surface, field, limits, cmap, bounds, out_path, window=(0, 0)):
            from PIL import Image

            Image.new("RGB", (60, 20), (10, 20, 30)).save(out_path)
            return M.base._frame(bounds, 1600, 370)[:4]

        M.base.render_vtk = fake_render
        self.addCleanup(setattr, M.base, "render_vtk", orig)

    def make(self, out=None, backend="vtk", log=None, cases=None, h5=None):
        return M.make_figures(
            log or self.log,
            cases or self.cases,
            h5 or self.h5,
            out or self.root / "out",
            backend,
        )


class TestLedger(Fixture):
    def scan(self, text):
        p = self.root / "ledger.log"
        p.write_text(text)
        return M.scan_ledger(p)

    def test_nominal_producer_lines(self):
        trials, rows = self.scan(TRIAL + COMMIT.format(it=2))
        self.assertEqual(len(trials), 1)
        self.assertEqual(rows[0]["iteration"], 2)

    def test_rejects_nonproducer_committed(self):
        good = COMMIT.format(it=2)
        variants = [
            good.replace("qualified=0", "qualified=1 qualified=0"),  # dup key
            good.replace(" merit=0.9", ""),  # missing field: no KeyError
            good.replace("iteration=2", "iteration=-2"),
            good.replace("iteration=2", "iteration=0"),
            good.replace("iteration=2", "iteration=1_0"),
            good.replace("iteration=2", "iteration=9999999999"),
            good.replace("committed=2", "committed=0"),
            good.replace("committed=2", "committed=3"),  # > iteration
            good.replace("k_debt=0", "k_debt=-1"),
            good.replace("k_debt=0", "k_debt=x"),
            good.replace("merit=0.9", "merit=0.9 merit=0.1"),
            good.replace("merit=0.9", "merit=1_0"),
            good.replace("converged=0", "converged=00"),
            good.rstrip("\n") + " garbage\n",
            good.rstrip("\n") + " extra=1\n",
            " " + good,
        ]
        for text in variants:
            with self.subTest(text=text.strip()[-60:]), self.assertRaises(ValueError):
                self.scan(text)

    def test_rejects_nonproducer_trial(self):
        for text in (
            TRIAL.replace("accepted=0", "accepted=2"),
            TRIAL.replace("accepted=0", "accepted=0 accepted=1"),
            TRIAL.replace(" reason=merit_window_guard", ""),
            TRIAL.replace("qualified=0", "qualified=1"),
        ):
            with self.subTest(text=text.strip()[-60:]), self.assertRaises(ValueError):
                self.scan(text)

    def test_symlink_and_fifo_log(self):
        link = self.root / "link.log"
        link.symlink_to(self.log)
        with self.assertRaises(ValueError):
            M.scan_ledger(link)
        fifo = self.root / "fifo.log"
        os.mkfifo(fifo)
        code = (
            "import importlib.util;"
            f"s=importlib.util.spec_from_file_location('m',{str(SCRIPT)!r});"
            "m=importlib.util.module_from_spec(s);s.loader.exec_module(m);"
            f"\ntry:\n m.scan_ledger({str(fifo)!r})\nexcept ValueError:\n print('clean')\n"
        )
        # scan_ledger takes a Path in the nominal API; pass via pathlib in code
        code = code.replace(
            f"m.scan_ledger({str(fifo)!r})",
            f"from pathlib import Path; m.scan_ledger(Path({str(fifo)!r}))",
        )
        proc = subprocess.run(
            [sys.executable, "-c", code],
            check=False,
            capture_output=True,
            text=True,
            timeout=15,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("clean", proc.stdout)


class TestMeshCentres(Fixture):
    def test_nominal(self):
        c = M.mesh_centres(self.h5)
        self.assertEqual(c.shape, (N, 3))
        self.assertTrue(np.all(np.isfinite(c)))

    def test_rejects_bad_hdf5(self):
        variants = []
        a = h5_arrays()
        a["points"] = a["points"].copy()
        a["points"][0, 0] = np.nan
        variants.append(a)
        a = h5_arrays()
        a["points"] = np.zeros((3, 2))
        variants.append(a)
        a = h5_arrays()
        a["cell_offsets"] = a["cell_offsets"].astype(np.float64)
        variants.append(a)
        a = h5_arrays()
        a["cell_offsets"] = a["cell_offsets"].copy()
        a["cell_offsets"][1] = 99  # non-monotonic / inconsistent
        variants.append(a)
        a = h5_arrays()
        a["cell_faces"] = a["cell_faces"].copy()
        a["cell_faces"][0] = 4 * N + 5  # face id out of range
        variants.append(a)
        a = h5_arrays()
        a["face_vertices"] = a["face_vertices"].astype(np.int64)
        a["face_vertices"][0] = -1  # wraps to last point today
        variants.append(a)
        a = h5_arrays()
        a["face_vertices"] = a["face_vertices"].copy()
        a["face_vertices"][0] = 99  # vertex out of range
        variants.append(a)
        a = h5_arrays()
        del a["face_offsets"]
        variants.append(a)
        for i, arrays in enumerate(variants):
            with self.subTest(i=i), self.assertRaises(ValueError):
                M.mesh_centres(write_h5(self.root / f"bad{i}.h5", arrays))
        with self.subTest(soft=True), self.assertRaises(ValueError):
            M.mesh_centres(write_h5(self.root / "soft.h5", soft_link=True))
        link = self.root / "link.h5"
        link.symlink_to(self.h5)
        with self.assertRaises(ValueError):
            M.mesh_centres(link)
        garbage = self.root / "garbage.h5"
        garbage.write_bytes(b"not hdf5")
        with self.assertRaises(ValueError):
            M.mesh_centres(garbage)


class TestMakeFigures(Fixture):
    def seed_states(self):
        write_vtu(self.cases / "result_2.vtu", iteration=2)
        write_vtu(self.cases / "result_3.vtu", iteration=3, ux0=1.0)

    def test_native_cell_type_api_compares_per_cell_topology(self):
        import vtk

        def grid(cell_type):
            pts = vtk.vtkPoints()
            for point in POINTS:
                pts.InsertNextPoint(*point)
            mesh = vtk.vtkUnstructuredGrid()
            mesh.SetPoints(pts)
            cell = (
                vtk.vtkTriangle() if cell_type == vtk.VTK_TRIANGLE else vtk.vtkPolygon()
            )
            cell.GetPointIds().SetNumberOfIds(3)
            for i in range(3):
                cell.GetPointIds().SetId(i, i)
            mesh.InsertNextCell(cell.GetCellType(), cell.GetPointIds())
            return mesh

        a = grid(vtk.VTK_TRIANGLE)
        self.assertTrue(M._same_geometry(a, grid(vtk.VTK_TRIANGLE)))
        self.assertFalse(M._same_geometry(a, grid(vtk.VTK_POLYGON)))

    def test_native_sparse_snapshot_schedule(self):
        accepted = set(range(1, 21))
        for it in (*range(1, 11), 20):
            (self.cases / f"result_{it}.vtu").touch()
        expected = [*range(1, 11), 20]
        files = M._discover_vtu(self.cases, accepted)
        self.assertEqual([int(f.stem.split("_")[-1]) for f in files], expected)
        files = M._discover_vtu(self.cases, accepted, iteration_limit=20)
        self.assertEqual([int(f.stem.split("_")[-1]) for f in files], expected)
        (self.cases / "result_20.vtu").unlink()
        with self.assertRaises(RuntimeError):
            M._discover_vtu(self.cases, accepted, iteration_limit=20)

    def test_off_cadence_limit_and_interrupted_history(self):
        accepted = set(range(1, 14))
        for it in range(1, 11):
            (self.cases / f"result_{it}.vtu").touch()
        with self.assertRaises(RuntimeError):
            M._discover_vtu(self.cases, accepted, iteration_limit=13)
        self.assertEqual(
            len(M._discover_vtu(self.cases, accepted, iteration_limit=20)), 10
        )
        (self.cases / "result_13.vtu").touch()
        self.assertEqual(
            len(M._discover_vtu(self.cases, accepted, iteration_limit=13)), 11
        )
        self.assertEqual(len(M._discover_vtu(self.cases, accepted)), 11)
        (self.cases / "result_12.vtu").touch()
        with self.assertRaises(ValueError):
            M._discover_vtu(self.cases, accepted, iteration_limit=13)

    def test_sparse_plot_preserves_full_committed_residual_history(self):
        self.log.write_text("".join(COMMIT.format(it=it) for it in range(1, 21)))
        expected = [*range(1, 11), 20]
        for it in expected:
            write_vtu(self.cases / f"result_{it}.vtu", iteration=it)
        manifest = self.make()
        self.assertEqual(manifest["accepted_iterations"], list(range(1, 21)))
        self.assertEqual(manifest["plotted_iterations"], expected)
        self.assertIsNone(manifest["requested_iteration_limit"])

    def test_nominal_and_no_overwrite(self):
        self.seed_states()
        manifest = self.make()
        out = self.root / "out"
        self.assertEqual(manifest["accepted_iterations"], [2, 3])
        self.assertEqual(manifest["plotted_iterations"], [2, 3])
        self.assertEqual(manifest["states"][0]["negative_ux_cells"], 1)
        self.assertTrue((out / "manifest.json").is_file())
        json.loads((out / "manifest.json").read_text())
        before = (out / "manifest.json").read_bytes()
        with self.assertRaises(ValueError):
            self.make()
        self.assertEqual((out / "manifest.json").read_bytes(), before)

    def test_rejects_bad_backend_and_names_without_outdir(self):
        self.seed_states()
        with self.assertRaises(ValueError):
            self.make(backend="garbage")
        self.assertFalse((self.root / "out").exists())
        (self.cases / "result_abc.vtu").write_text("x")
        with self.assertRaises(ValueError):
            self.make()
        self.assertFalse((self.root / "out").exists())

    def test_rejects_duplicate_iteration_files(self):
        self.seed_states()
        write_vtu(self.cases / "result_02.vtu", iteration=2)
        with self.assertRaises(ValueError):
            self.make()
        self.assertFalse((self.root / "out").exists())

    def test_rejects_iteration_metadata_mismatch(self):
        write_vtu(self.cases / "result_2.vtu", iteration=7)
        write_vtu(self.cases / "result_3.vtu", iteration=3)
        with self.assertRaises(ValueError):
            self.make()
        self.assertFalse((self.root / "out").exists())

    def test_rejects_h5_geometry_mismatch_with_vtu(self):
        # Same 20540 cells and centres still in the near-step window, but the
        # HDF5 points are shifted by one step height: the backflow mask would
        # silently apply to another mesh than the VTU states.
        self.seed_states()
        shifted = [(x + 0.0127, y, z) for x, y, z in POINTS]
        bad_h5 = write_h5(self.root / "shifted.h5", h5_arrays(shifted))
        with self.assertRaises(ValueError):
            self.make(h5=bad_h5)
        self.assertFalse((self.root / "out").exists())

    def test_rejects_geometry_mismatch_between_states_and_h5(self):
        write_vtu(self.cases / "result_2.vtu", iteration=2)
        shifted = [(x + 0.0127, y, z) for x, y, z in POINTS]
        write_vtu(self.cases / "result_3.vtu", iteration=3, points=shifted)
        with self.assertRaises(ValueError):
            self.make()
        self.assertFalse((self.root / "out").exists())

    def test_rejects_symlink_log_and_existing_out(self):
        self.seed_states()
        link = self.root / "link.log"
        link.symlink_to(self.log)
        with self.assertRaises(ValueError):
            self.make(log=link)
        self.assertFalse((self.root / "out").exists())
        existing = self.root / "existing"
        existing.mkdir()
        with self.assertRaises(ValueError):
            self.make(out=existing)

    def test_rejects_partial_history(self):
        # Committed iterations 2 and 3 but only result_2.vtu present: the
        # partial history must not be plotted as if complete.
        write_vtu(self.cases / "result_2.vtu", iteration=2)
        with self.assertRaises(RuntimeError):
            self.make()
        self.assertFalse((self.root / "out").exists())

    def test_main_rejects_abbreviated_option(self):
        with self.assertRaises(SystemExit) as ctx:
            M.main(
                [
                    "--nat",
                    str(self.log),
                    "--states",
                    str(self.cases),
                    "--h5",
                    str(self.h5),
                    "--output",
                    str(self.root / "out"),
                ]
            )
        self.assertEqual(ctx.exception.code, 2)
        self.assertFalse((self.root / "out").exists())

    def test_main_clean_error_and_success(self):
        out = self.root / "out"
        rc = M.main(
            [
                "--native-log",
                str(self.root / "missing.log"),
                "--states",
                str(self.cases),
                "--h5",
                str(self.h5),
                "--output",
                str(out),
                "--backend",
                "vtk",
            ]
        )
        self.assertEqual(rc, 2)
        self.assertFalse(out.exists())
        self.seed_states()
        rc = M.main(
            [
                "--native-log",
                str(self.log),
                "--states",
                str(self.cases),
                "--h5",
                str(self.h5),
                "--output",
                str(out),
                "--backend",
                "vtk",
            ]
        )
        self.assertEqual(rc, 0)
        self.assertTrue((out / "manifest.json").is_file())


if __name__ == "__main__":
    unittest.main()
