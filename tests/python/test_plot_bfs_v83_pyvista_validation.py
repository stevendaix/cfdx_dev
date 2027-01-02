"""Fail-closed validation tests for plot_bfs_v83_pyvista."""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "plot_bfs_v83_pyvista.py"
SPEC = importlib.util.spec_from_file_location("plot_bfs_v83_pyvista_val", SCRIPT)
M = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(M)
HAS_VTK = importlib.util.find_spec("vtk") is not None


def write_vtu(path, n=2, fields=None, points=None, iteration=None):
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk

    pts = vtk.vtkPoints()
    coords = points if points is not None else [(i % 3, i // 3, 0) for i in range(6)]
    for c in coords:
        pts.InsertNextPoint(*c)
    grid = vtk.vtkUnstructuredGrid()
    grid.SetPoints(pts)
    for i in range(n):
        tri = vtk.vtkTriangle()
        for j, pid in enumerate((0, 1, 2)):
            tri.GetPointIds().SetId(j, pid)
        grid.InsertNextCell(tri.GetCellType(), tri.GetPointIds())
    base = {
        "u_x": [40.0] * n,
        "u_y": [0.0] * n,
        "p": [-1000.0] * n,
        "k": [0.001] * n,
        "omega": [100.0] * n,
    }
    if fields:
        base.update(fields)
    for name, vals in base.items():
        if vals is None:
            continue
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


def good_arrays():
    base = {k: np.asarray([0.0, 0.5]) for k in M.FIELDS}
    base["u_x"][:] = [36.0, 50.0]
    base["u_mag"][:] = [40.0, 51.0]
    base["p_kpa"][:] = [-25.0, -0.1]
    base["omega_log"][:] = [2.3, 7.0]
    base["k"][:] = [1e-4, 2e-3]
    return base


def good_manifest():
    return {
        "source_vtu": "result_1.vtu",
        "sha256": "a" * 64,
        "case": "BFS20540 V83",
        "iteration": 1,
        "status": "provisional_not_converged",
        "engine": "vtk",
        "actual_pyvista_execution": False,
        "cells": 20540,
        "points": 21000,
        "step_height_m": M.H_DEFAULT,
        "inlet_speed_m_per_s": M.U_IN_DEFAULT,
        "data_association": "cell_data, no vtkCellCenters",
        "negative_ux_cells": 0,
        "ranges": {},
        "color_scales": {
            "u_x": [-10.0, 55.0],
            "u_y": [-13.0, 13.0],
            "u_mag": [0.0, 55.0],
            "p_kpa": [-30.0, 0.0],
            "ux_deviation": [-10.0, 10.0],
            "k": [0.0, 0.005],
            "omega_log": [2.0, 8.0],
        },
        "warnings": [],
        "maps": [],
    }


class TestColorLimitsAndFrame(unittest.TestCase):
    def test_color_limits_rejects_bad_inputs(self):
        cases = []
        cases.append([])
        bad = good_arrays()
        bad["u_x"] = np.asarray([np.nan, 1.0])
        cases.append([bad])
        bad = good_arrays()
        bad["k"] = np.asarray([np.inf, 1.0])
        cases.append([bad])
        bad = good_arrays()
        del bad["k"]
        cases.append([bad])
        bad = good_arrays()
        bad["u_y"] = np.asarray([])
        cases.append([bad])
        bad = good_arrays()
        bad["u_y"] = np.asarray([[1.0, 2.0]])
        cases.append([bad])
        for i, case in enumerate(cases):
            with self.subTest(i=i), self.assertRaises(ValueError):
                M.color_limits(case)

    def test_frame_rejects_bad_geometry(self):
        for bounds, w, h in [
            ((5, -5, 0, 4), 100, 100),
            ((-5, 25, 4, 0), 100, 100),
            ((-5, np.inf, 0, 4), 100, 100),
            ((-5, 25, 0, 4), 0, 100),
            ((-5, 25, 0, 4), 100, -1),
            ((-5, 25, 0, 4), True, 100),
        ]:
            with self.subTest(bounds=bounds, w=w, h=h), self.assertRaises(ValueError):
                M._frame(bounds, w, h)


@unittest.skipUnless(HAS_VTK, "vtk required")
class TestLoadVtu(unittest.TestCase):
    def test_rejects_bad_scalars_and_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            vtu = write_vtu(Path(tmp) / "a.vtu")
            for h, u in [(True, 44.2), (0.0127, -1.0), (0.0127, True), ("x", 44.2)]:
                with self.subTest(h=h, u=u), self.assertRaises(ValueError):
                    M.load_vtu(vtu, h, u)
            link = Path(tmp) / "link.vtu"
            link.symlink_to(vtu)
            with self.assertRaises(ValueError):
                M.load_vtu(link)
            with self.assertRaises(ValueError):
                M.load_vtu(Path(tmp) / "missing.vtu")
            with self.assertRaises(ValueError):
                M.checksum(link)
            with self.assertRaises(ValueError):
                M.checksum(Path(tmp))

    def test_fifo_does_not_block(self):
        with tempfile.TemporaryDirectory() as tmp:
            fifo = Path(tmp) / "fifo.vtu"
            os.mkfifo(fifo)
            code = (
                "import importlib.util,sys;"
                f"s=importlib.util.spec_from_file_location('m',{str(SCRIPT)!r});"
                "m=importlib.util.module_from_spec(s);s.loader.exec_module(m);"
                f"print(m.main(['--vtu',{str(fifo)!r},'--out-dir',{str(Path(tmp) / 'out')!r}]))"
            )
            proc = subprocess.run(
                [sys.executable, "-c", code],
                check=False,
                capture_output=True,
                text=True,
                timeout=15,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("2", proc.stdout)
            self.assertNotIn("Traceback", proc.stderr)

    def test_rejects_unphysical_and_nonfinite_derived(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            cases = [
                {"k": [-1.0, 0.001]},
                {"nu_t": [-1.0, 0.0]},
                {"u_x": [1.5e308, 40.0], "u_y": [1.5e308, 0.0]},
                {"u_x": [40.0, 40.0], "omega": [0.0, 100.0]},
            ]
            for i, fields in enumerate(cases):
                with self.subTest(i=i), self.assertRaises(ValueError):
                    M.load_vtu(write_vtu(tmp / f"c{i}.vtu", fields=fields))
            pts = [
                (0, 0, 0),
                (1, 0, 0),
                (0, float("nan"), 0),
                (1, 1, 0),
                (2, 0, 0),
                (2, 1, 0),
            ]
            with self.assertRaises(ValueError):
                M.load_vtu(write_vtu(tmp / "nanpts.vtu", points=pts))


class TestOutputs(unittest.TestCase):
    def _png(self, path):
        from PIL import Image

        Image.new("RGB", (20, 10), (1, 2, 3)).save(path)
        return path

    def test_write_sheet_requires_exactly_four_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            imgs = [self._png(tmp / f"{i}.png") for i in range(5)]
            for sel in (imgs[:3], imgs, []):
                with self.subTest(n=len(sel)), self.assertRaises(ValueError):
                    M.write_sheet(sel, tmp / "sheet.png")
            out = self._png(tmp / "existing.png")
            before = out.read_bytes()
            with self.assertRaises(ValueError):
                M.write_sheet(imgs[:4], out)
            self.assertEqual(out.read_bytes(), before)
            victim = tmp / "victim.png"
            victim.write_bytes(b"keep")
            link = tmp / "link.png"
            link.symlink_to(victim)
            with self.assertRaises(ValueError):
                M.write_sheet(imgs[:4], link)
            self.assertEqual(victim.read_bytes(), b"keep")
            link2 = tmp / "inlink.png"
            link2.symlink_to(imgs[0])
            with self.assertRaises(ValueError):
                M.write_sheet([link2] + imgs[1:4], tmp / "sheet2.png")

    def test_compose_rejects_bad_args_and_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            raw = self._png(tmp / "raw.png")
            extent = (-5, 25, -0.2, 4.0)
            for kwargs in [
                {"field": "nope"},
                {"limits": (10.0, -10.0)},
                {"limits": (0.0, float("inf"))},
                {"nneg": -1},
                {"nneg": 20541},
                {"label": "a\nb"},
            ]:
                args = {
                    "raw": raw,
                    "extent": extent,
                    "field": "u_x",
                    "limits": (-10.0, 55.0),
                    "label": "x",
                    "out": tmp / "o.png",
                    "h": M.H_DEFAULT,
                    "u_in": M.U_IN_DEFAULT,
                    "nneg": 0,
                    "kind": "zoom",
                    "backend": "vtk",
                }
                args.update(kwargs)
                with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                    M.compose(**args)
            out = self._png(tmp / "existing.png")
            before = out.read_bytes()
            with self.assertRaises(ValueError):
                M.compose(
                    raw,
                    extent,
                    "u_x",
                    (-10, 55),
                    "x",
                    out,
                    M.H_DEFAULT,
                    M.U_IN_DEFAULT,
                    0,
                    "zoom",
                    "vtk",
                )
            self.assertEqual(out.read_bytes(), before)


@unittest.skipUnless(HAS_VTK, "vtk required")
class TestMain(unittest.TestCase):
    def test_main_clean_errors_no_outdir_created(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            out = tmp / "out"
            self.assertEqual(
                M.main(["--vtu", str(tmp / "missing.vtu"), "--out-dir", str(out)]), 2
            )
            self.assertFalse(out.exists())
            vtu = write_vtu(tmp / "small.vtu")  # not 20540 cells
            self.assertEqual(M.main(["--vtu", str(vtu), "--out-dir", str(out)]), 2)
            self.assertFalse(out.exists())
            self.assertEqual(
                M.main(["--vtu", str(vtu), "--out-dir", str(out), "--height", "nan"]), 2
            )
            self.assertFalse(out.exists())

    def test_fixed_scale_manifest_strict(self):
        # Exercised through the loader helper main() must use.
        self.assertTrue(hasattr(M, "load_fixed_scales"))
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            good = tmp / "good.json"
            good.write_text(json.dumps(good_manifest()))
            scales = M.load_fixed_scales(good, M.H_DEFAULT, M.U_IN_DEFAULT)
            self.assertEqual(scales["u_x"], (-10.0, 55.0))
            variants = []
            m = good_manifest()
            m["color_scales"]["u_x"] = [True, 55.0]
            variants.append(m)
            m = good_manifest()
            m["color_scales"]["u_x"] = ["-10", "55"]
            variants.append(m)
            m = good_manifest()
            m["color_scales"]["u_x"] = [55.0, -10.0]
            variants.append(m)
            m = good_manifest()
            m["color_scales"]["u_x"] = [5.0, 5.0]
            variants.append(m)
            m = good_manifest()
            del m["color_scales"]["k"]
            variants.append(m)
            m = good_manifest()
            m["color_scales"]["extra"] = [0, 1]
            variants.append(m)
            m = good_manifest()
            m["case"] = "other"
            variants.append(m)
            m = good_manifest()
            m["inlet_speed_m_per_s"] = 1.0
            variants.append(m)
            m = good_manifest()
            m["cells"] = 2
            variants.append(m)
            for i, var in enumerate(variants):
                p = tmp / f"v{i}.json"
                p.write_text(json.dumps(var))
                with self.subTest(i=i), self.assertRaises(ValueError):
                    M.load_fixed_scales(p, M.H_DEFAULT, M.U_IN_DEFAULT)
            dup = tmp / "dup.json"
            dup.write_text('{"color_scales": {}, "color_scales": {}}')
            with self.assertRaises(ValueError):
                M.load_fixed_scales(dup, M.H_DEFAULT, M.U_IN_DEFAULT)
            nan = tmp / "nan.json"
            text = json.dumps(good_manifest()).replace("-10.0", "NaN", 1)
            nan.write_text(text)
            with self.assertRaises(ValueError):
                M.load_fixed_scales(nan, M.H_DEFAULT, M.U_IN_DEFAULT)
            link = tmp / "link.json"
            link.symlink_to(good)
            with self.assertRaises(ValueError):
                M.load_fixed_scales(link, M.H_DEFAULT, M.U_IN_DEFAULT)

    def test_main_success_manifest_honest_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            n = 20540
            fields = {"u_x": [-1.0] + [40.0] * (n - 1)}
            vtu = write_vtu(tmp / "result_1.vtu", n=n, fields=fields)
            out = tmp / "out"
            orig_render = M.render_vtk
            orig_render_pv = M.render_pyvista

            def fake_render(
                surface, field, limits, cmap, bounds, out_path, window=(1900, 380)
            ):
                from PIL import Image

                Image.new("RGB", (60, 20), (10, 20, 30)).save(out_path)
                return M._frame(bounds, window[0], window[1])[:4]

            M.render_vtk = fake_render
            M.render_pyvista = fake_render
            try:
                rc = M.main(
                    ["--vtu", str(vtu), "--out-dir", str(out), "--backend", "vtk"]
                )
            finally:
                M.render_vtk = orig_render
                M.render_pyvista = orig_render_pv
            self.assertEqual(rc, 0)
            manifest = json.loads((out / "cartography_manifest.json").read_text())
            self.assertEqual(manifest["negative_ux_cells"], 1)
            self.assertNotIn(
                "No backflow (Ux < 0) in this accepted state", manifest["warnings"]
            )
            # Rerun into the same directory must refuse, not overwrite.
            before = (out / "cartography_manifest.json").read_bytes()
            self.assertEqual(
                M.main(["--vtu", str(vtu), "--out-dir", str(out), "--backend", "vtk"]),
                2,
            )
            self.assertEqual((out / "cartography_manifest.json").read_bytes(), before)


if __name__ == "__main__":
    unittest.main()
