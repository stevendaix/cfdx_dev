"""V77 wall-family preflight validation: hostile inputs must fail closed.

Producer contract: ``BFS_WALL_REGIME_V74`` is emitted once, at iteration 23,
in fixed field order with ``scientific<<setprecision(12)`` floats and
``openfoam_equivalent=0 qualified=0`` (steady_incompressible_solver.h,
bfs_wall_regime_v74.h); the rejected form carries no counts.  The HDF5 case
is producer form (float64 points, uint64 CSR, ``name:first:count:type``
patch metadata).  Anything else is refused, never coerced or reinterpreted.
"""

import contextlib
import io
import json
import os
import signal
import sys
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from bfs_wall_family_preflight_v77 import main, read_yplus_counts, wall_distances

H = 0.0127
LOG = (
    "BFS_WALL_REGIME_V74 iteration=23 faces=5 wall_resolved=0 buffer=1 "
    "log_layer=2 out_of_range=2 corner_owners=2 "
    "min_yplus_spalding=3.643572700000e+00 max_yplus_spalding=7.322900000000e+02 "
    "omega_step_gap=1.000000000000e-01 omega_blended_gap=2.000000000000e-01 "
    "wall_nut_gap=3.000000000000e-01 active_openfoam_triplet=0 "
    "openfoam_equivalent=0 qualified=0\n"
)


def nominal():
    pts = (
        np.array(
            [
                [-130, 1, 0],
                [0, 1, 0],
                [0, 1, 1],
                [-130, 1, 1],
                [-130, 9, 0],
                [0, 9, 0],
                [0, 9, 1],
                [-130, 9, 1],
                [0, 0, 0],
                [50, 0, 0],
                [50, 0, 1],
                [0, 0, 1],
                [50, 9, 0],
                [50, 9, 1],
            ],
            dtype=np.float64,
        )
        * H
    )
    faces = [
        [0, 1, 2, 3],
        [8, 9, 10, 11],
        [0, 4, 7, 3],
        [9, 12, 13, 10],
        [4, 5, 6, 7],
        [5, 12, 13, 6],
        [8, 1, 2, 11],
        [0, 1, 5, 4],
        [8, 9, 12, 5],
        [3, 2, 6, 7],
        [11, 10, 13, 6],
        [1, 5, 6, 2],
    ]
    fo = [0]
    for face in faces:
        fo.append(fo[-1] + len(face))
    cells = [[0, 2, 4, 7, 9, 11], [1, 3, 5, 6, 8, 10, 11]]
    co = [0]
    for cell in cells:
        co.append(co[-1] + len(cell))
    datasets = {
        "points": pts,
        "face_offsets": np.array(fo, dtype=np.uint64),
        "face_vertices": np.array([v for face in faces for v in face], dtype=np.uint64),
        "cell_faces": np.array([v for cell in cells for v in cell], dtype=np.uint64),
        "cell_offsets": np.array(co, dtype=np.uint64),
        "owner": np.array([0, 1, 0, 1, 0, 1, 1, 0, 1, 0, 1, 0], dtype=np.uint64),
        "patch_face_offsets": np.array([0, 1, 2, 3, 4, 5, 7], dtype=np.uint64),
        "patch_face_ids": np.array([2, 0, 1, 6, 3, 4, 5], dtype=np.uint64),
    }
    attrs = {
        "boundary_patches": "inlet:2:1:1;upstream_wall:0:1:0;"
        "downstream_wall:1:1:0;step_wall:6:1:0;outlet:3:1:2;top:4:2:0",
    }
    return datasets, attrs


def write_case(path, mutate=None):
    datasets, attrs = nominal()
    if mutate:
        mutate(datasets, attrs)
    with h5py.File(path, "w") as handle:
        for name, data in datasets.items():
            if data is not None:
                handle.create_dataset(name, data=data)
        for name, value in attrs.items():
            if value is not None:
                handle.attrs[name] = value
    return path


def refused_fast(callable_):
    """ValueError within 5 s; a blocking FIFO read fails instead of hanging."""

    def handler(signum, frame):
        raise TimeoutError("blocked reading a non-regular file")

    previous = signal.signal(signal.SIGALRM, handler)
    signal.setitimer(signal.ITIMER_REAL, 5)
    try:
        callable_()
    except ValueError:
        return True
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)
    return False


class Mixin:
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def log_path(self, text=LOG, name="log.txt"):
        path = self.root / name
        if isinstance(text, bytes):
            path.write_bytes(text)
        else:
            path.write_text(text)
        return path

    def case_path(self, mutate=None, name="case.h5"):
        return write_case(self.root / name, mutate)


class TestLog(Mixin, unittest.TestCase):
    def test_nominal(self):
        result = read_yplus_counts(self.log_path("noise line\n" + LOG))
        self.assertEqual(result["faces"], 5)
        self.assertEqual(result["corner_owners"], 2)
        self.assertAlmostEqual(result["max_yplus"], 732.29)

    def test_mutations_refused(self):
        mutations = {
            "old_truncated_fixture": (
                "BFS_WALL_REGIME_V74 iteration=23 faces=5 wall_resolved=0 "
                "buffer=1 log_layer=2 out_of_range=2 "
                "min_yplus_spalding=3.64 max_yplus_spalding=732.29 qualified=0\n"
            ),
            "qualified": LOG.replace("qualified=0", "qualified=1"),
            "openfoam_equivalent": LOG.replace(
                "openfoam_equivalent=0", "openfoam_equivalent=1"
            ),
            "iteration_24": LOG.replace("iteration=23", "iteration=24"),
            "unknown_field": LOG.replace("qualified=0", "extra=1 qualified=0"),
            "junk_token": LOG.replace("qualified=0", "junk qualified=0"),
            "duplicate_field": LOG.replace("faces=5", "faces=5 faces=5"),
            "reordered": LOG.replace("buffer=1 log_layer=2", "log_layer=2 buffer=1"),
            "double_space": LOG.replace("faces=5", "faces=5 "),
            "leading_space": " " + LOG,
            "quoted_marker": "note: " + LOG,
            "second_regime": LOG + LOG,
            "rejected_form": (
                "BFS_WALL_REGIME_V74 iteration=23 comparable=0 qualified=0 "
                "reason=V74 invalid wall reference sample\n"
            ),
            "faces_zero": LOG.replace("faces=5", "faces=0"),
            "faces_plus": LOG.replace("faces=5", "faces=+5"),
            "faces_leading_zero": LOG.replace("faces=5", "faces=05"),
            "faces_underscore": LOG.replace("faces=5", "faces=5_0"),
            "count_negative": LOG.replace("buffer=1", "buffer=-1"),
            "sum_mismatch": LOG.replace("buffer=1", "buffer=2"),
            "corner_too_many": LOG.replace("corner_owners=2", "corner_owners=3"),
            "min_above_max": LOG.replace(
                "min_yplus_spalding=3.643572700000e+00",
                "min_yplus_spalding=8.000000000000e+02",
            ),
            "min_negative": LOG.replace(
                "min_yplus_spalding=3.643572700000e+00",
                "min_yplus_spalding=-3.643572700000e+00",
            ),
            "float_not_scientific": LOG.replace(
                "max_yplus_spalding=7.322900000000e+02", "max_yplus_spalding=732.29"
            ),
            "float_nan": LOG.replace(
                "max_yplus_spalding=7.322900000000e+02", "max_yplus_spalding=nan"
            ),
            "float_underflow": LOG.replace(
                "omega_step_gap=1.000000000000e-01",
                "omega_step_gap=1.000000000000e-999",
            ),
            "gap_above_one": LOG.replace(
                "wall_nut_gap=3.000000000000e-01", "wall_nut_gap=1.500000000000e+00"
            ),
            "active_flag_2": LOG.replace(
                "active_openfoam_triplet=0", "active_openfoam_triplet=2"
            ),
            "all_resolved_but_max_high": LOG.replace(
                "wall_resolved=0 buffer=1 log_layer=2 out_of_range=2",
                "wall_resolved=5 buffer=0 log_layer=0 out_of_range=0",
            ),
            "none_out_of_range_but_max_high": LOG.replace(
                "log_layer=2 out_of_range=2", "log_layer=4 out_of_range=0"
            ),
            "resolved_but_min_high": LOG.replace(
                "wall_resolved=0 buffer=1", "wall_resolved=1 buffer=0"
            ),
            "crlf": LOG.replace("\n", "\r\n"),
            "no_final_newline": LOG.rstrip("\n"),
            "invalid_utf8": LOG.encode() + b"\xff\n",
        }
        for name, text in mutations.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                read_yplus_counts(self.log_path(text, f"{name}.log"))

    def test_symlink_fifo_directory_and_bad_type_refused(self):
        target = self.log_path()
        link = self.root / "link.log"
        link.symlink_to(target)
        fifo = self.root / "fifo.log"
        os.mkfifo(fifo)
        for path in (link, fifo, self.root, 123, None):
            with self.subTest(path=str(path)):
                self.assertTrue(refused_fast(lambda path=path: read_yplus_counts(path)))


class TestCase(Mixin, unittest.TestCase):
    def test_nominal(self):
        height, samples, n_cells = wall_distances(self.case_path())
        self.assertAlmostEqual(height, H)
        self.assertEqual(n_cells, 2)
        self.assertEqual(len(samples), 5)
        self.assertEqual(
            sorted(name for name, *_ in samples),
            ["downstream_wall", "step_wall", "top", "top", "upstream_wall"],
        )

    def test_mutations_refused(self):
        def set_dataset(name, value):
            return lambda d, a: d.update({name: value})

        mutations = {
            "missing_dataset": set_dataset("owner", None),
            "points_float32": lambda d, a: d.update(
                points=d["points"].astype(np.float32)
            ),
            "points_nan": lambda d, a: d["points"].__setitem__((0, 0), np.nan),
            "points_2d_coords": lambda d, a: d.update(points=d["points"][:, :2]),
            "owner_int64": lambda d, a: d.update(owner=d["owner"].astype(np.int64)),
            "owner_out_of_range": lambda d, a: d["owner"].__setitem__(0, 99),
            "owner_not_in_cell": lambda d, a: d["owner"].__setitem__(0, 1),
            "face_vertex_out_of_range": lambda d, a: d["face_vertices"].__setitem__(
                0, 999
            ),
            "patch_id_out_of_range": lambda d, a: d["patch_face_ids"].__setitem__(
                1, 999
            ),
            "patch_id_duplicate": lambda d, a: d["patch_face_ids"].__setitem__(2, 0),
            "patch_internal_face": lambda d, a: d["patch_face_ids"].__setitem__(1, 11),
            "patch_offsets_nonmonotonic": lambda d, a: d.update(
                patch_face_offsets=np.array([0, 1, 2, 3, 4, 7, 5], dtype=np.uint64)
            ),
            "missing_step_patch": lambda d, a: a.update(
                boundary_patches=a["boundary_patches"].replace(
                    "step_wall:6:1:0", "step:6:1:0"
                )
            ),
            "duplicate_patch_name": lambda d, a: a.update(
                boundary_patches=a["boundary_patches"].replace(
                    "inlet:2:1:1", "top:2:1:1"
                )
            ),
            "patch_metadata_junk": lambda d, a: a.update(
                boundary_patches=a["boundary_patches"].replace("top:4:2:0", "top:junk")
            ),
            "patch_count_mismatch": lambda d, a: a.update(
                boundary_patches=a["boundary_patches"].replace("top:4:2:0", "top:4:1:0")
            ),
            "top_not_wall_type": lambda d, a: a.update(
                boundary_patches=a["boundary_patches"].replace("top:4:2:0", "top:4:2:1")
            ),
            "boundary_patches_bytes": lambda d, a: a.update(
                boundary_patches=np.bytes_(a["boundary_patches"])
            ),
            "upstream_not_horizontal": lambda d, a: d["points"].__setitem__(
                (1, 1), 2 * H
            ),
            "step_not_vertical": lambda d, a: d["points"].__setitem__((8, 0), H),
            "top_below_upstream": lambda d, a: d["points"].__setitem__(
                (slice(4, 8), 1), 0.5 * H
            ),
            "degenerate_upstream": lambda d, a: d["points"].__setitem__(
                (slice(0, 4), 2), 0.0
            ),
        }
        for name, mutate in mutations.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                wall_distances(self.case_path(mutate, f"{name}.h5"))

    def test_symlink_fifo_and_soft_link_refused(self):
        target = self.case_path()
        link = self.root / "link.h5"
        link.symlink_to(target)
        fifo = self.root / "fifo.h5"
        os.mkfifo(fifo)
        for path in (link, fifo, self.root):
            with self.subTest(path=str(path)):
                self.assertTrue(refused_fast(lambda path=path: wall_distances(path)))
        soft = self.root / "soft.h5"
        datasets, attrs = nominal()
        with h5py.File(soft, "w") as handle:
            for name, data in datasets.items():
                if name != "owner":
                    handle.create_dataset(name, data=data)
            handle.create_dataset("real_owner", data=datasets["owner"])
            handle["owner"] = h5py.SoftLink("/real_owner")
            for name, value in attrs.items():
                handle.attrs[name] = value
        with self.assertRaises(ValueError):
            wall_distances(soft)


class TestMain(Mixin, unittest.TestCase):
    def run_main(self, argv):
        with (
            contextlib.redirect_stdout(io.StringIO()) as out,
            contextlib.redirect_stderr(io.StringIO()) as err,
        ):
            code = main(argv)
        return code, out.getvalue(), err.getvalue()

    def argv(self, out_dir, log=None, case=None):
        return [
            "--case-h5",
            str(case or self.case_path()),
            "--log",
            str(log or self.log_path()),
            "--output-dir",
            str(out_dir),
        ]

    def test_nominal_report_is_derived_not_hardcoded(self):
        out_dir = self.root / "out"
        code, stdout, _ = self.run_main(self.argv(out_dir))
        self.assertEqual(code, 0)
        report = json.loads((out_dir / "wall_family_preflight_v77.json").read_text())
        self.assertEqual(report["mesh"], "2-cell case")
        self.assertIn("2/5", report["reason"])
        self.assertNotIn("22/34", report["reason"])
        self.assertFalse(report["wall_resolved_qualified"])
        self.assertTrue((out_dir / "08_cfdx_wall_family_preflight.png").is_file())
        self.assertEqual(json.loads(stdout), report)

    def test_log_mesh_mismatch_refused_without_output(self):
        for name, text in {
            "faces": LOG.replace("faces=5", "faces=6").replace(
                "out_of_range=2", "out_of_range=3"
            ),
            "corner": LOG.replace("corner_owners=2", "corner_owners=1"),
        }.items():
            out_dir = self.root / f"out-{name}"
            code, _, _ = self.run_main(
                self.argv(out_dir, log=self.log_path(text, f"{name}.log"))
            )
            with self.subTest(name=name):
                self.assertEqual(code, 1)
                self.assertFalse(out_dir.exists())

    def test_output_symlink_and_alias_refused(self):
        out_dir = self.root / "out"
        out_dir.mkdir()
        victim = self.root / "victim.json"
        victim.write_text("keep")
        (out_dir / "wall_family_preflight_v77.json").symlink_to(victim)
        code, _, _ = self.run_main(self.argv(out_dir))
        self.assertEqual(code, 1)
        self.assertEqual(victim.read_text(), "keep")

        out2 = self.root / "out2"
        out2.mkdir()
        log = self.log_path()
        os.link(log, out2 / "wall_family_preflight_v77.json")
        code, _, _ = self.run_main(self.argv(out2, log=log))
        self.assertEqual(code, 1)
        self.assertEqual(log.read_text(), LOG)

    def test_cli_strict(self):
        out_dir = self.root / "out"
        good = self.argv(out_dir)
        for name, argv in {
            "abbreviation": [
                "--case",
                good[1],
                "--log",
                good[3],
                "--output-dir",
                good[5],
            ],
            "duplicate_log": good + ["--log", good[3]],
            "missing_log": ["--case-h5", good[1], "--output-dir", good[5]],
            "unknown": good + ["--bogus"],
        }.items():
            with self.subTest(name=name):
                code, _, _ = self.run_main(argv)
                self.assertEqual(code, 2)
        code, _, _ = self.run_main(
            self.argv(self.root / "nope", log=self.root / "absent.log")
        )
        self.assertEqual(code, 1)
        self.assertFalse((self.root / "nope").exists())


if __name__ == "__main__":
    unittest.main()
