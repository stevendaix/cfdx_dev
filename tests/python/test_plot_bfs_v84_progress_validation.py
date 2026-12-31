"""Fail-closed validation tests for plot_bfs_v84_progress."""

from __future__ import annotations

import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "plot_bfs_v84_progress.py"
SPEC = importlib.util.spec_from_file_location("plot_bfs_v84_progress_val", SCRIPT)
M = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(M)
HAS_VTK = importlib.util.find_spec("vtk") is not None
HAS_H5PY = importlib.util.find_spec("h5py") is not None

TRIAL = (
    "GLOBAL_PROGRESS_TRIAL_V84 iteration={it} accepted={acc} baseline=0 "
    "nonmonotone=0 reason=ok U=0.5 U_global=0.4 p_continuity=1e-16 "
    "k=0.8 omega=0.01 merit=0.5 k_debt=0 omega_debt=0 qualified=0\n"
)
COMMIT = (
    "GLOBAL_PROGRESS_COMMITTED_V84 iteration={it} committed={it} k_debt=0 "
    "omega_debt=0 merit=0.5 U=0.5 U_global=0.4 k=0.8 omega=0.01 "
    "p_continuity=1e-16 converged=0 qualified=0\n"
)


def ledger(iters=(1,)):
    out = []
    for it in iters:
        out.append(TRIAL.format(it=it, acc=1))
        out.append(COMMIT.format(it=it))
    return "".join(out)


def write_h5(path, mutate=None):
    import h5py

    n = 20540
    data = {
        "points": np.array([[0.0, 0.0, 0.0], [0.0127, 0.0, 0.0], [0.0, 0.0127, 0.0]]),
        "cell_offsets": np.arange(n + 1, dtype=np.int64),
        "cell_faces": np.zeros(n, dtype=np.int64),
        "face_offsets": np.array([0, 3], dtype=np.int64),
        "face_vertices": np.array([0, 1, 2], dtype=np.int64),
    }
    if mutate:
        mutate(data)
    with h5py.File(path, "w") as f:
        for name, value in data.items():
            if value is not None:
                f.create_dataset(name, data=value)
    return path


def write_vtu(path, n=20540, ux=40.0, shift=0.0):
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk

    pts = vtk.vtkPoints()
    for c in [(shift, 0, 0), (0.0127 + shift, 0, 0), (shift, 0.0127, 0)]:
        pts.InsertNextPoint(*c)
    grid = vtk.vtkUnstructuredGrid()
    grid.SetPoints(pts)
    for _ in range(n):
        tri = vtk.vtkTriangle()
        for j in range(3):
            tri.GetPointIds().SetId(j, j)
        grid.InsertNextCell(tri.GetCellType(), tri.GetPointIds())
    for name, val in {
        "u_x": ux,
        "u_y": 0.0,
        "p": -1000.0,
        "k": 0.001,
        "omega": 100.0,
    }.items():
        a = numpy_to_vtk(np.full(n, val, dtype=np.float64), deep=True)
        a.SetName(name)
        grid.GetCellData().AddArray(a)
    writer = vtk.vtkXMLUnstructuredGridWriter()
    writer.SetFileName(str(path))
    writer.SetInputData(grid)
    writer.SetDataModeToAscii()
    writer.Write()
    return path


class Ledger(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)

    def scan(self, text):
        p = self.dir / "log.txt"
        if isinstance(text, bytes):
            p.write_bytes(text)
        else:
            p.write_text(text)
        return M.scan_ledger(p)

    def test_nominal(self):
        trials, rows = self.scan(ledger((1, 2)))
        self.assertEqual([r["iteration"] for r in rows], [1, 2])
        self.assertEqual(len(trials), 2)

    def test_rejects_non_producer_records(self):
        good = ledger()
        cases = [
            good.replace("merit=0.5", "merit=0.5 merit=0.6", 1),  # duplicate
            good.replace(" qualified=0\n", "\n", 1),  # missing key
            good.replace("reason=ok", "reason=ok extra=1"),
            good.replace("iteration=1", "iteration=0", 1),
            good.replace("iteration=1", "iteration=-1", 1),
            good.replace("iteration=1", "iteration=1.0", 1),
            good.replace("accepted=1", "accepted=2"),
            good.replace("accepted=1", "accepted=true"),
            good.replace("U=0.5", "U=nan", 1),
            good.replace("U=0.5", "U=-0.5", 1),
            good.replace("U=0.5", "U=1_0", 1),
            good.replace("k_debt=0", "k_debt=-1", 1),
            good.replace("committed=1", "committed=0"),
            good.replace("committed=1", "committed=2"),
            " " + good,
            good.replace("converged=0", "converged=1"),
            good.replace("qualified=0", "qualified=1", 1),
            good.replace("reason=ok", "reason="),
            "GLOBAL_PROGRESS_COMMITTED_V84 iteration=1\n",  # KeyError before
            ledger((2, 2)),
            ledger((2, 1)),
        ]
        for text in cases:
            with self.subTest(text=text[:80]), self.assertRaises(ValueError):
                self.scan(text)

    def test_rejects_bad_bytes_and_symlink(self):
        with self.assertRaises(ValueError):
            self.scan(b"\xff\xfe" + ledger().encode())
        real = self.dir / "real.txt"
        real.write_text(ledger())
        link = self.dir / "link.txt"
        link.symlink_to(real)
        with self.assertRaises(ValueError):
            M.scan_ledger(link)
        with self.assertRaises(ValueError):
            M.scan_ledger(self.dir)  # directory


@unittest.skipUnless(HAS_H5PY, "h5py required")
class MeshCentres(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)

    def test_nominal(self):
        c = M.mesh_centres(write_h5(self.dir / "m.h5"))
        self.assertEqual(c.shape, (20540, 3))
        self.assertTrue(np.all(np.isfinite(c)))

    def test_rejects_bad_topology(self):
        mutators = [
            lambda d: d.update(points=np.array([[np.nan, 0, 0]] * 3)),
            lambda d: d.update(points=np.zeros((3, 2))),
            lambda d: d.update(face_vertices=np.array([0, 1, -1])),
            lambda d: d.update(face_vertices=np.array([0, 1, 99])),
            lambda d: d.update(cell_faces=np.full(20540, -1)),
            lambda d: d.update(cell_offsets=np.zeros(20541, dtype=np.int64)),
            lambda d: d.update(face_offsets=np.array([1, 3])),
            lambda d: d.update(points=np.array([[b"a", b"b", b"c"]] * 3)),
            lambda d: d.update(cell_offsets=np.arange(20541, dtype=np.float64)),
            lambda d: d.update(face_vertices=None),
        ]
        for i, mutate in enumerate(mutators):
            with self.subTest(i=i), self.assertRaises(ValueError):
                M.mesh_centres(write_h5(self.dir / f"m{i}.h5", mutate))

    def test_rejects_symlink(self):
        real = write_h5(self.dir / "real.h5")
        link = self.dir / "link.h5"
        link.symlink_to(real)
        with self.assertRaises(ValueError):
            M.mesh_centres(link)


@unittest.skipUnless(HAS_VTK and HAS_H5PY, "vtk+h5py required")
class MakeFigures(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)
        self.cases = self.dir / "cases"
        self.cases.mkdir()
        self.log = self.dir / "log.txt"
        self.h5 = write_h5(self.dir / "mesh.h5")
        # Renderer itself is covered by the V83 tests and segfaults headless
        # here; fake it with a real PNG at the requested (absent) path.
        self._orig = (M.base.render_vtk, M.base.render_pyvista)

        def fake_render(surface, field, limits, cmap, bounds, out_path, window):
            from PIL import Image

            if Path(out_path).exists():
                raise ValueError("render output already exists")
            Image.new("RGB", (60, 20), (10, 20, 30)).save(out_path)
            return M.base._frame(bounds, window[0], window[1])[:4]

        M.base.render_vtk = fake_render
        M.base.render_pyvista = fake_render
        self.addCleanup(self._restore)

    def _restore(self):
        M.base.render_vtk, M.base.render_pyvista = self._orig

    def run_fig(self, out=None, backend="vtk"):
        return M.make_figures(
            self.log, self.cases, self.h5, out or self.dir / "out", backend
        )

    def test_nominal_one_state(self):
        self.log.write_text(ledger())
        write_vtu(self.cases / "result_1.vtu")
        manifest = self.run_fig()
        self.assertEqual(manifest["accepted_iterations"], [1])
        self.assertEqual(manifest["plotted_iterations"], [1])
        out = self.dir / "out"
        self.assertTrue((out / "manifest.json").is_file())
        json.loads((out / "manifest.json").read_text())
        self.assertEqual(len(manifest["maps"]), 2)

    def test_missing_accepted_vtu_fails_without_output(self):
        self.log.write_text(ledger((1, 2)))
        write_vtu(self.cases / "result_1.vtu")
        with self.assertRaises((ValueError, RuntimeError)):
            self.run_fig()
        self.assertFalse((self.dir / "out").exists())

    def test_duplicate_iteration_file_rejected(self):
        self.log.write_text(ledger())
        write_vtu(self.cases / "result_1.vtu")
        write_vtu(self.cases / "result_01.vtu")
        with self.assertRaises(ValueError):
            self.run_fig()
        self.assertFalse((self.dir / "out").exists())

    def test_existing_output_refused_and_preserved(self):
        self.log.write_text(ledger())
        write_vtu(self.cases / "result_1.vtu")
        out = self.dir / "out"
        out.mkdir()
        keep = out / "manifest.json"
        keep.write_text("keep")
        with self.assertRaises(ValueError):
            self.run_fig()
        self.assertEqual(keep.read_text(), "keep")

    def test_bad_backend_and_symlink_cases_rejected(self):
        self.log.write_text(ledger())
        write_vtu(self.cases / "result_1.vtu")
        with self.assertRaises(ValueError):
            self.run_fig(backend="bogus")
        link = self.dir / "cases_link"
        link.symlink_to(self.cases, target_is_directory=True)
        with self.assertRaises(ValueError):
            M.make_figures(self.log, link, self.h5, self.dir / "out2", "vtk")

    def test_delta_requires_same_geometry(self):
        self.log.write_text(ledger((1, 2)))
        write_vtu(self.cases / "result_1.vtu")
        write_vtu(self.cases / "result_2.vtu", shift=0.0127)
        with self.assertRaises(ValueError):
            self.run_fig()
        self.assertFalse((self.dir / "out").exists())


class Cli(unittest.TestCase):
    def test_main_returns_2_on_error(self):
        self.assertTrue(hasattr(M, "main"))
        with tempfile.TemporaryDirectory() as d:
            rc = M.main(
                [
                    "--native-log",
                    f"{d}/nope",
                    "--states",
                    d,
                    "--h5",
                    f"{d}/nope.h5",
                    "--output",
                    f"{d}/out",
                ]
            )
        self.assertEqual(rc, 2)


if __name__ == "__main__":
    unittest.main()
