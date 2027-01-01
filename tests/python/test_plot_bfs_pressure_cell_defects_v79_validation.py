import json
import sys
import tempfile
import types
import unittest
from pathlib import Path
from typing import ClassVar

import numpy as np

from scripts.plot_bfs_pressure_cell_defects_v79 import load_defect, main, run

DEFECT = "CFDX_PRESSURE_FACE_DEFECT_V79\n2 4\n1\n-0.5\n"


class _Dataset:
    def __init__(self, array):
        self._array = np.asarray(array)
        self.shape = self._array.shape
        self.dtype = self._array.dtype

    def __getitem__(self, key):
        return self._array[key]


class _HardLink:
    pass


class _FakeFile:
    datasets: ClassVar[dict] = {}

    def __init__(self, _source):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def __getitem__(self, name):
        return _Dataset(self.datasets[name])

    def get(self, name, getlink=False):
        if name not in self.datasets:
            return None
        return _HardLink() if getlink else _Dataset(self.datasets[name])


def install_fake_h5py(datasets):
    module = types.ModuleType("h5py")
    module.File = _FakeFile
    module.HardLink = _HardLink
    _FakeFile.datasets = datasets
    sys.modules["h5py"] = module
    return module


def nominal_datasets():
    # Two cells, one quad face each, inside the plotted x/H, y/H window.
    return {
        "points": np.array(
            [
                [0.0, 0.0, 0.0],
                [0.0127, 0.0, 0.0],
                [0.0127, 0.0127, 0.0],
                [0.0, 0.0127, 0.0],
                [0.0254, 0.0, 0.0],
                [0.0254, 0.0127, 0.0],
            ]
        ),
        "cell_faces": np.array([0, 1], dtype=np.uint64),
        "cell_offsets": np.array([0, 1, 2], dtype=np.uint64),
        "face_offsets": np.array([0, 4, 8], dtype=np.uint64),
        "face_vertices": np.array([0, 1, 2, 3, 1, 4, 5, 2], dtype=np.uint64),
    }


class CellDefectsValidation(unittest.TestCase):
    def setUp(self):
        self._saved_h5py = sys.modules.get("h5py")
        install_fake_h5py(nominal_datasets())

    def tearDown(self):
        if self._saved_h5py is None:
            sys.modules.pop("h5py", None)
        else:
            sys.modules["h5py"] = self._saved_h5py

    def make_case(self, root, before=DEFECT, after=DEFECT, datasets=None):
        if datasets is not None:
            install_fake_h5py(datasets)
        case = Path(root) / "case.h5"
        case.write_bytes(b"fake-hdf5")
        before_path = Path(root) / "before.vec"
        after_path = Path(root) / "after.vec"
        before_path.write_text(before)
        after_path.write_text(after)
        return case, before_path, after_path, Path(root) / "out"

    def test_nominal_run_reports_plotted_cells(self):
        with tempfile.TemporaryDirectory() as t:
            case, before, after, out = self.make_case(t)
            rep = run(case, before, after, out)
            self.assertEqual(rep["cell_count"], 2)
            self.assertEqual(rep["plotted_cell_count"], 2)
            payload = json.loads((out / "cell_defect_evidence_v79.json").read_text())
            self.assertEqual(payload["before_linf"], 1.0)
            self.assertTrue((out / "signed_pressure_face_defects_v79.csv").is_file())
            self.assertTrue((out / "03_native_cell_face_defect_map_v79.png").is_file())

    def test_load_defect_rejects_nonproducer_forms(self):
        cases = {
            "padded_magic": " " + DEFECT,
            "double_space_header": DEFECT.replace("2 4", "2  4"),
            "leading_zero_n": DEFECT.replace("2 4", "02 4"),
            "plus_nnz": DEFECT.replace("2 4", "2 +4"),
            "underscore_nnz": DEFECT.replace("2 4", "2 4_0"),
            "two_values_one_line": DEFECT.replace("1\n-0.5\n", "1 -0.5\n"),
            "plus_value": DEFECT.replace("\n1\n", "\n+1\n"),
            "underscore_value": DEFECT.replace("\n1\n", "\n1_0\n"),
            "comment": DEFECT.replace("\n1\n", "\n# comment\n1\n"),
            "underflow": DEFECT.replace("\n1\n", "\n1e-999\n"),
            "overflow": DEFECT.replace("\n1\n", "\n1e999\n"),
            "nan": DEFECT.replace("\n1\n", "\nnan\n"),
            "extra_value": DEFECT + "0\n",
            "missing_final_newline": DEFECT.rstrip("\n"),
            "crlf": DEFECT.replace("\n", "\r\n"),
            "blank_line": DEFECT.replace("\n1\n", "\n\n1\n"),
        }
        for name, text in cases.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as t:
                path = Path(t) / "d.vec"
                path.write_text(text)
                with self.assertRaises(ValueError):
                    load_defect(path, 2)

    def test_load_defect_rejects_bool_and_symlink(self):
        with tempfile.TemporaryDirectory() as t:
            path = Path(t) / "d.vec"
            path.write_text(DEFECT)
            with self.assertRaises(ValueError):
                load_defect(path, True)
            link = Path(t) / "link.vec"
            link.symlink_to(path)
            with self.assertRaises(ValueError):
                load_defect(link, 2)

    def test_before_after_nnz_mismatch_rejected_without_outputs(self):
        with tempfile.TemporaryDirectory() as t:
            case, before, after, out = self.make_case(
                t, after=DEFECT.replace("2 4", "2 5")
            )
            with self.assertRaises(ValueError):
                run(case, before, after, out)
            self.assertFalse(out.exists())

    def test_invalid_mesh_topology_rejected(self):
        variants = {}
        bad = nominal_datasets()
        bad["face_vertices"] = np.array([0, 1, 2, -1, 1, 4, 5, 2])
        variants["negative_vertex_wraps"] = bad
        bad = nominal_datasets()
        bad["cell_offsets"] = np.array([0, 2, 1], dtype=np.uint64)
        variants["nonmonotonic_offsets"] = bad
        bad = nominal_datasets()
        bad["cell_offsets"] = np.array([0, 0, 2], dtype=np.uint64)
        variants["empty_cell"] = bad
        bad = nominal_datasets()
        bad["points"] = bad["points"].copy()
        bad["points"][0, 0] = np.nan
        variants["nan_point"] = bad
        bad = nominal_datasets()
        bad["points"] = bad["points"][:, :2].copy()
        variants["two_column_points"] = bad
        bad = nominal_datasets()
        bad["cell_faces"] = np.array([0, 7], dtype=np.uint64)
        variants["face_out_of_range"] = bad
        bad = nominal_datasets()
        bad["face_offsets"] = np.array([0.0, 4.0, 8.0])
        variants["float_offsets"] = bad
        for name, datasets in variants.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as t:
                case, before, after, out = self.make_case(t, datasets=datasets)
                with self.assertRaises(ValueError):
                    run(case, before, after, out)
                self.assertFalse(out.exists())

    def test_invalid_h_and_empty_plot_window_rejected(self):
        for h in (0.0, -0.0127, True, float("nan"), float("inf")):
            with self.subTest(h=h), tempfile.TemporaryDirectory() as t:
                case, before, after, out = self.make_case(t)
                with self.assertRaises(ValueError):
                    run(case, before, after, out, h=h)
        datasets = nominal_datasets()
        datasets["points"] = datasets["points"] + np.array([10.0, 0.0, 0.0])
        with tempfile.TemporaryDirectory() as t:
            case, before, after, out = self.make_case(t, datasets=datasets)
            with self.assertRaises(ValueError):
                run(case, before, after, out)

    def test_unrepresentable_report_rejected_without_outputs(self):
        huge = "CFDX_PRESSURE_FACE_DEFECT_V79\n2 4\n1.7e308\n1.7e308\n"
        with tempfile.TemporaryDirectory() as t:
            case, before, after, out = self.make_case(t, before=huge)
            with self.assertRaises(ValueError):
                run(case, before, after, out)
            self.assertFalse(out.exists())

    def test_output_symlink_and_input_overwrite_rejected(self):
        with tempfile.TemporaryDirectory() as t:
            case, before, after, out = self.make_case(t)
            out.mkdir()
            victim = Path(t) / "victim.json"
            victim.write_text("keep\n")
            (out / "cell_defect_evidence_v79.json").symlink_to(victim)
            with self.assertRaises(ValueError):
                run(case, before, after, out)
            self.assertEqual(victim.read_text(), "keep\n")
        with tempfile.TemporaryDirectory() as t:
            case, before, after, _out = self.make_case(t)
            # Output directory is the input directory and the before file
            # carries an output name: it must not be overwritten.
            named = Path(t) / "cell_defect_evidence_v79.json"
            named.write_text(DEFECT)
            with self.assertRaises(ValueError):
                run(case, named, after, Path(t))
            self.assertEqual(named.read_text(), DEFECT)

    def test_cli_rejects_abbreviation_duplicate_and_bad_input(self):
        with tempfile.TemporaryDirectory() as t:
            case, before, after, out = self.make_case(t)
            base = [
                "--case",
                str(case),
                "--before",
                str(before),
                "--after",
                str(after),
                "--output-dir",
                str(out),
            ]
            self.assertEqual(main(base), 0)
            self.assertEqual(main(["--cas", str(case)] + base[2:]), 2)
            self.assertEqual(main(base + ["--case", str(case)]), 2)
            bad = Path(t) / "bad.vec"
            bad.write_text("nope\n")
            argv = list(base)
            argv[3] = str(bad)
            self.assertEqual(main(argv), 2)


if __name__ == "__main__":
    unittest.main()
