"""V78 mesh-comparison plots: hostile inputs fail closed, nominal passes."""

import contextlib
import io
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from bfs_mesh_comparison_plots_v78 import (
    main,
    mesh_label,
    profile_title,
    read_mesh_polygons,
    read_profile_csv,
    render_mesh_comparison,
    render_profile_comparison,
    validate_profile_pair,
)

H = 0.0127
HEADER = (
    "x_over_h,y_over_h,exp_u_u_ref,cfdx_u_interp,exp_uv_times1000,cfdx_uv_wls_proxy"
)


def box_datasets(boxes):
    points, faces, cells = [], [], []
    for x0, x1, y0, y1 in boxes:
        base = len(points)
        for z in (0.0, H):
            points.extend(
                [
                    [x0 * H, y0 * H, z],
                    [x1 * H, y0 * H, z],
                    [x1 * H, y1 * H, z],
                    [x0 * H, y1 * H, z],
                ]
            )
        cell = []
        for face in (
            [0, 1, 2, 3],
            [4, 5, 6, 7],
            [0, 1, 5, 4],
            [1, 2, 6, 5],
            [2, 3, 7, 6],
            [3, 0, 4, 7],
        ):
            cell.append(len(faces))
            faces.append([base + v for v in face])
        cells.append(cell)
    face_offsets = [0]
    for face in faces:
        face_offsets.append(face_offsets[-1] + len(face))
    cell_offsets = [0]
    for cell in cells:
        cell_offsets.append(cell_offsets[-1] + len(cell))
    return {
        "points": np.array(points, dtype=np.float64),
        "face_offsets": np.array(face_offsets, dtype=np.uint64),
        "face_vertices": np.array([v for face in faces for v in face], dtype=np.uint64),
        "cell_faces": np.array([v for cell in cells for v in cell], dtype=np.uint64),
        "cell_offsets": np.array(cell_offsets, dtype=np.uint64),
    }


def nominal_boxes():
    return [(-2.0, 0.0, 1.0, 3.0), (0.0, 2.0, 0.0, 1.0)]


def write_mesh(path, datasets=None, soft_link=False):
    datasets = box_datasets(nominal_boxes()) if datasets is None else datasets
    with h5py.File(path, "w") as f:
        for name, data in datasets.items():
            if data is not None:
                f.create_dataset(name, data=data)
        if soft_link:
            f["points_link"] = h5py.SoftLink("/points")
            del f["points"]
            f["points"] = h5py.SoftLink("/points_link")
    return path


def profile_text(mutate=None):
    lines = [HEADER]
    for station in (1, 4, 6, 10):
        for i in range(13):
            y = 0.1 + 0.1 * i
            lines.append(f"{station}.0,{y:.1f},0.5,0.4,-1.0,-0.9")
    if mutate:
        lines = mutate(lines)
    return "\r\n".join(lines) + "\r\n"


class Fixture(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)

    def mesh(self, datasets=None, name="case.h5", **kw):
        return write_mesh(self.dir / name, datasets, **kw)

    def csv(self, text=None, name="profiles.csv"):
        path = self.dir / name
        path.write_bytes((profile_text() if text is None else text).encode())
        return path


class TestMesh(Fixture):
    def test_nominal_and_honest_labels(self):
        mesh = read_mesh_polygons(self.mesh())
        self.assertEqual(mesh["n_cells"], 2)
        self.assertEqual(len(mesh["polygons"]), 2)
        self.assertIn("2 cellules", mesh_label("pilot", 2))
        self.assertNotIn("BFS152", mesh_label("pilot", 2))
        self.assertIn("BFS152", mesh_label("pilot", 152))
        self.assertNotIn("20 540", mesh_label("reference", 2))
        self.assertIn("20 540", mesh_label("reference", 20540))
        self.assertNotIn("BFS152", profile_title(2))
        self.assertIn("BFS152", profile_title(152))
        png = render_mesh_comparison(mesh, mesh)
        self.assertTrue(png.startswith(b"\x89PNG"))

    def test_hostile_datasets(self):
        cases = []

        def add(label, fn):
            ds = box_datasets(nominal_boxes())
            fn(ds)
            cases.append((label, ds))

        add("missing", lambda d: d.update(points=None))
        add("int points", lambda d: d.update(points=d["points"].astype(np.int64)))
        add("float32", lambda d: d.update(points=d["points"].astype(np.float32)))
        add(
            "signed ids",
            lambda d: d.update(face_vertices=d["face_vertices"].astype(np.int64)),
        )
        add("nan point", lambda d: d["points"].__setitem__((0, 0), np.nan))
        add("inf point", lambda d: d["points"].__setitem__((0, 1), np.inf))
        add("2d points", lambda d: d.update(points=d["points"][:, :2]))
        add("id oob", lambda d: d["face_vertices"].__setitem__(0, 9999))
        add("face id oob", lambda d: d["cell_faces"].__setitem__(0, 9999))
        add(
            "duplicate vertex",
            lambda d: d["face_vertices"].__setitem__(1, d["face_vertices"][0]),
        )
        add(
            "duplicate face in cell",
            lambda d: d["cell_faces"].__setitem__(1, d["cell_faces"][0]),
        )
        add(
            "offsets not zero",
            lambda d: d["face_offsets"].__setitem__(0, 1),
        )
        add(
            "offsets end",
            lambda d: d["cell_offsets"].__setitem__(-1, 9999),
        )
        add(
            "face too short",
            lambda d: d.update(
                face_offsets=np.array(
                    [0, 2] + [int(v) - 2 for v in d["face_offsets"][2:]],
                    dtype=np.uint64,
                ),
                face_vertices=d["face_vertices"][2:],
            ),
        )
        for label, ds in cases:
            with self.subTest(label=label), self.assertRaises(ValueError):
                read_mesh_polygons(self.mesh(ds, name=f"{label}.h5"))

    def test_degenerate_and_shifted_geometry(self):
        bad_boxes = [
            [(-2.0, 0.0, 1.0, 3.0), (0.0, 0.0, 0.0, 1.0)],  # zero width
            [(-2.0, 0.0, 1.0, 3.0), (0.0, 2.0, 0.5, 1.5)],  # y_min != 0
            [(1.0, 2.0, 0.0, 1.0), (2.0, 3.0, 0.0, 1.0)],  # no upstream
            [(-100.0, -90.0, 1.0, 3.0), (90.0, 100.0, 0.0, 1.0)],  # none visible
        ]
        for i, boxes in enumerate(bad_boxes):
            with self.subTest(i=i), self.assertRaises(ValueError):
                read_mesh_polygons(self.mesh(box_datasets(boxes), name=f"bad{i}.h5"))
        # Non-extruded: shift one upper vertex in x.
        ds = box_datasets(nominal_boxes())
        ds["points"][4, 0] += H
        with self.assertRaises(ValueError):
            read_mesh_polygons(self.mesh(ds, name="shifted.h5"))
        # Flat in z.
        ds = box_datasets(nominal_boxes())
        ds["points"][:, 2] = 0.0
        with self.assertRaises(ValueError):
            read_mesh_polygons(self.mesh(ds, name="flat.h5"))

    def test_symlink_softlink_and_types(self):
        target = self.mesh()
        link = self.dir / "link.h5"
        link.symlink_to(target)
        with self.assertRaises(ValueError):
            read_mesh_polygons(link)
        with self.assertRaises(ValueError):
            read_mesh_polygons(self.mesh(name="soft.h5", soft_link=True))
        for bad in (None, 1, True, b"x"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                read_mesh_polygons(bad)


class TestProfiles(Fixture):
    def test_nominal_pair_and_render(self):
        before = read_profile_csv(self.csv(name="before.csv"))
        after = read_profile_csv(self.csv(name="after.csv"))
        validate_profile_pair(before, after)
        png = render_profile_comparison(before, after, 152)
        self.assertTrue(png.startswith(b"\x89PNG"))

    def test_hostile_csv(self):
        def swap(lines):
            lines[1], lines[2] = lines[2], lines[1]
            return lines

        texts = {
            "header extra": profile_text(lambda l: [l[0] + ",extra"] + l[1:]),
            "header order": profile_text(
                lambda l: [",".join(reversed(l[0].split(",")))] + l[1:]
            ),
            "51 rows": profile_text(lambda l: l[:-1]),
            "53 rows": profile_text(lambda l: l + [l[-1]]),
            "station order": profile_text(swap),
            "y duplicate": profile_text(
                lambda l: l[:2] + [l[2].replace(",0.2,", ",0.1,")] + l[3:]
            ),
            "nan exp": profile_text(
                lambda l: l[:1] + [l[1].replace(",0.5,", ",nan,")] + l[2:]
            ),
            "inf cfdx": profile_text(
                lambda l: l[:1] + [l[1].replace(",0.4,", ",inf,")] + l[2:]
            ),
            "underscore": profile_text(
                lambda l: l[:1] + [l[1].replace(",0.5,", ",1_0,")] + l[2:]
            ),
            "space": profile_text(
                lambda l: l[:1] + [l[1].replace(",0.5,", ", 0.5,")] + l[2:]
            ),
            "plus": profile_text(
                lambda l: l[:1] + [l[1].replace(",0.5,", ",+0.5,")] + l[2:]
            ),
            "empty exp": profile_text(
                lambda l: l[:1] + [l[1].replace(",0.5,", ",,")] + l[2:]
            ),
            "space cfdx": profile_text(
                lambda l: l[:1] + [l[1].replace(",0.4,", ", ,")] + l[2:]
            ),
            "short row": profile_text(lambda l: l[:1] + ["1.0,0.1,0.5"] + l[2:]),
            "extra field": profile_text(lambda l: l[:1] + [l[1] + ",9"] + l[2:]),
            "y clipped": profile_text(
                lambda l: l[:13] + [l[13].replace(",1.3,", ",1.4,")] + l[14:]
            ),
            "nul": profile_text() + "\x00",
            "bom": "\ufeff" + profile_text(),
        }
        for label, text in texts.items():
            with self.subTest(label=label), self.assertRaises(ValueError):
                read_profile_csv(self.csv(text, name=f"{label}.csv"))

    def test_pair_mismatch_and_empty_station(self):
        before = read_profile_csv(self.csv(name="before.csv"))
        other = profile_text(lambda l: l[:1] + [l[1].replace(",0.5,", ",0.6,")] + l[2:])
        after = read_profile_csv(self.csv(other, name="after.csv"))
        with self.assertRaises(ValueError):
            validate_profile_pair(before, after)

        # All cfdx empty at station 4 in after.
        def blank(lines):
            out = []
            for line in lines:
                fields = line.split(",")
                if fields[0] == "4.0":
                    fields[3] = ""
                out.append(",".join(fields))
            return out

        after = read_profile_csv(self.csv(profile_text(blank), name="blank.csv"))
        with self.assertRaises(ValueError):
            validate_profile_pair(before, after)
        with self.assertRaises(ValueError):
            validate_profile_pair(before, [{"x": 1}])
        with self.assertRaises(ValueError):
            render_profile_comparison(before, after, True)


class TestMain(Fixture):
    def args(self, out=None):
        return [
            "--pilot-case",
            str(self.mesh(name="pilot.h5")),
            "--reference-case",
            str(self.mesh(name="ref.h5")),
            "--before-csv",
            str(self.csv(name="before.csv")),
            "--after-csv",
            str(self.csv(name="after.csv")),
            "--out-dir",
            str(out or self.dir / "out"),
        ]

    def test_main_nominal(self):
        out = self.dir / "out"
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(main(self.args(out)), 0)
        for name in (
            "15_densite_maillage_pres_marche.png",
            "16_v77_vs_v78_profils_vitesse.png",
        ):
            self.assertTrue((out / name).read_bytes().startswith(b"\x89PNG"))

    def test_failure_creates_no_output(self):
        out = self.dir / "out"
        args = self.args(out)
        bad = self.csv("junk\n", name="bad.csv")
        args[args.index("--after-csv") + 1] = str(bad)
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(main(args), 1)
        self.assertFalse(out.exists())

    def test_cli_strict_and_duplicates(self):
        args = self.args()
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(main(args + ["--out-dir", str(self.dir / "x")]), 2)
            self.assertEqual(main(["--pilot", "x"]), 2)
            self.assertEqual(main(args + ["--unknown"]), 2)
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(main(["--help"]), 0)

    def test_output_symlink_and_alias_refused(self):
        out = self.dir / "out"
        out.mkdir()
        victim = self.dir / "victim.png"
        victim.write_bytes(b"keep")
        (out / "15_densite_maillage_pres_marche.png").symlink_to(victim)
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(main(self.args(out)), 1)
        self.assertEqual(victim.read_bytes(), b"keep")
        self.assertFalse((out / "16_v77_vs_v78_profils_vitesse.png").exists())
        # Same file for before/after.
        args = self.args(self.dir / "out2")
        args[args.index("--after-csv") + 1] = args[args.index("--before-csv") + 1]
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(main(args), 1)
        self.assertFalse((self.dir / "out2").exists())

    def test_import_is_safe(self):
        env = dict(os.environ, PYTHONPATH=str(ROOT / "scripts"))
        result = subprocess.run(
            [sys.executable, "-c", "import bfs_mesh_comparison_plots_v78"],
            check=False,
            capture_output=True,
            text=True,
            env=env,
            timeout=30,
        )
        self.assertEqual(result.returncode, 0, result.stderr)


if __name__ == "__main__":
    unittest.main()
