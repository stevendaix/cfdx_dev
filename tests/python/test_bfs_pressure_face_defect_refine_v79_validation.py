import json
import os
import tempfile
import unittest
from pathlib import Path

from scripts.bfs_pressure_face_defect_refine_v79 import (
    main,
    read_defect,
    read_split,
    refine,
)

MATRIX = (
    "%%MatrixMarket matrix coordinate real general\n"
    "2 2 4\n1 1 2\n1 2 -1\n2 1 -1\n2 2 2\n"
)
RHS = "1\n0\n"
SPLIT = "CFDX_PRESSURE_SPLIT_V79\n2 4\n0 0\n0 0\n"
DEFECT = "CFDX_PRESSURE_FACE_DEFECT_V79\n2 4\n1\n0\n"


class FaceDefectValidationTests(unittest.TestCase):
    def fixture(self, d, matrix=MATRIX, rhs=RHS, split=SPLIT, defect=DEFECT):
        (d / "a.mtx").write_text(matrix)
        (d / "b.rhs").write_text(rhs)
        (d / "start.split").write_text(split)
        (d / "defect.vec").write_text(defect)
        return d / "a.mtx", d / "b.rhs", d / "start.split", d / "defect.vec"

    def test_nominal_and_cli(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t)
            paths = self.fixture(d)
            rep = refine(*paths, d / "out")
            self.assertLess(rep["csr_after"], 1e-14)
            self.assertEqual(
                json.loads((d / "out/face_defect_refinement_v79.json").read_text()),
                rep,
            )
            self.assertTrue(
                (d / "out/oracle_face_corrected_v79.split")
                .read_text()
                .startswith("CFDX_PRESSURE_SPLIT_V79\n2 4\n")
            )
            code = main(
                [
                    "--matrix",
                    str(paths[0]),
                    "--rhs",
                    str(paths[1]),
                    "--split",
                    str(paths[2]),
                    "--face-defect",
                    str(paths[3]),
                    "--output-dir",
                    str(d / "out2"),
                ]
            )
            self.assertEqual(code, 0)

    def test_strict_split_and_defect_forms(self):
        bad_splits = [
            " CFDX_PRESSURE_SPLIT_V79\n2 4\n0 0\n0 0\n",
            "CFDX_PRESSURE_SPLIT_V79\n2  4\n0 0\n0 0\n",
            "CFDX_PRESSURE_SPLIT_V79\n02 4\n0 0\n0 0\n",
            "CFDX_PRESSURE_SPLIT_V79\n2 4\n0 0 0 0\n",
            "CFDX_PRESSURE_SPLIT_V79\n2 4\n+0 0\n0 0\n",
            "CFDX_PRESSURE_SPLIT_V79\n2 4\n0_0 0\n0 0\n",
            "CFDX_PRESSURE_SPLIT_V79\n2 4\n# comment\n0 0\n0 0\n",
            "CFDX_PRESSURE_SPLIT_V79\n2 4\n0 0\n0 0",
            "CFDX_PRESSURE_SPLIT_V79\n2 4\n0 0\r\n0 0\r\n",
            "CFDX_PRESSURE_SPLIT_V79\n2 4\n1e-999 0\n0 0\n",
            "CFDX_PRESSURE_SPLIT_V79\n2 4\nnan 0\n0 0\n",
            "CFDX_PRESSURE_SPLIT_V79\n2 4\n0 0\n0 0\n0 0\n",
        ]
        bad_defects = [
            "CFDX_PRESSURE_FACE_DEFECT_V79\n2 4\n1 0\n",
            "CFDX_PRESSURE_FACE_DEFECT_V79\n2 4\n+1\n0\n",
            "CFDX_PRESSURE_FACE_DEFECT_V79\n2 4\n1_0\n0\n",
            "CFDX_PRESSURE_FACE_DEFECT_V79\n2 4\n1\n0\n0\n",
            "CFDX_PRESSURE_FACE_DEFECT_V79\n2 4\n1e999\n0\n",
        ]
        with tempfile.TemporaryDirectory() as t:
            d = Path(t)
            for text in bad_splits:
                with self.subTest(split=text):
                    (d / "s").write_text(text)
                    with self.assertRaises(ValueError):
                        read_split(d / "s", 2, 4)
            for text in bad_defects:
                with self.subTest(defect=text):
                    (d / "v").write_text(text)
                    with self.assertRaises(ValueError):
                        read_defect(d / "v", 2, 4)
            for n, nnz in [(True, 4), (2.0, 4), (0, 4), (2, 0), (2, -1)]:
                with self.subTest(n=n, nnz=nnz):
                    (d / "v").write_text(DEFECT)
                    with self.assertRaises(ValueError):
                        read_defect(d / "v", n, nnz)

    def test_strict_matrix_rhs_and_dimensions(self):
        cases = [
            # duplicate entries summed by mmread before
            {"matrix": MATRIX.replace("2 2 4", "2 2 5") + "2 2 0\n"},
            {"matrix": MATRIX.replace("real general", "pattern general")},
            {"rhs": "1 0\n"},
            {"rhs": "# comment\n1\n0\n"},
            {"rhs": "+1\n0\n"},
            {"rhs": "0\n0\n"},
            # rhs shorter than the matrix: split/defect match the rhs, not A
            {
                "matrix": (
                    "%%MatrixMarket matrix coordinate real general\n"
                    "3 3 3\n1 1 1\n2 2 1\n3 3 1\n"
                ),
                "split": "CFDX_PRESSURE_SPLIT_V79\n2 3\n0 0\n0 0\n",
                "defect": "CFDX_PRESSURE_FACE_DEFECT_V79\n2 3\n1\n0\n",
            },
        ]
        with tempfile.TemporaryDirectory() as t:
            d = Path(t)
            for i, kwargs in enumerate(cases):
                with self.subTest(case=i):
                    paths = self.fixture(d, **kwargs)
                    with self.assertRaises(ValueError):
                        refine(*paths, d / f"out{i}")
                    self.assertFalse((d / f"out{i}").exists())

    def test_symlink_inputs_rejected(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t)
            paths = list(self.fixture(d))
            for i, path in enumerate(paths):
                link = d / f"link{i}"
                link.symlink_to(path)
                trial = list(paths)
                trial[i] = link
                with self.subTest(input=i), self.assertRaises(ValueError):
                    refine(*trial, d / f"out{i}")

    def test_extreme_scales_stay_finite_or_fail_cleanly(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t)
            # defect/rhs ratio representable only in extended precision
            paths = self.fixture(
                d,
                matrix=(
                    "%%MatrixMarket matrix coordinate real general\n"
                    "2 2 2\n1 1 1\n2 2 1\n"
                ),
                rhs="1e-300\n0\n",
                split="CFDX_PRESSURE_SPLIT_V79\n2 2\n0 0\n0 0\n",
                defect="CFDX_PRESSURE_FACE_DEFECT_V79\n2 2\n1e300\n0\n",
            )
            with self.assertRaises(ValueError):
                refine(*paths, d / "out")
            self.assertFalse((d / "out").exists())

    def test_outputs_never_follow_symlink_or_overwrite_input(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t)
            paths = self.fixture(d)
            out = d / "out"
            out.mkdir()
            (out / "oracle_face_corrected_v79.split").symlink_to(paths[2])
            before = paths[2].read_text()
            with self.assertRaises(ValueError):
                refine(*paths, out)
            self.assertEqual(paths[2].read_text(), before)
            self.assertFalse((out / "face_defect_refinement_v79.json").exists())

            out2 = d / "out2"
            out2.mkdir()
            os.link(paths[3], out2 / "face_defect_refinement_v79.json")
            before = paths[3].read_text()
            with self.assertRaises(ValueError):
                refine(*paths, out2)
            self.assertEqual(paths[3].read_text(), before)
            self.assertFalse((out2 / "oracle_face_corrected_v79.split").exists())

            link_dir = d / "linkdir"
            link_dir.symlink_to(d / "realdir", target_is_directory=True)
            with self.assertRaises(ValueError):
                refine(*paths, link_dir)

    def test_cli_rejects_abbreviations_duplicates_and_missing_cleanly(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t)
            paths = self.fixture(d)
            base = [
                "--matrix",
                str(paths[0]),
                "--rhs",
                str(paths[1]),
                "--split",
                str(paths[2]),
                "--face-defect",
                str(paths[3]),
                "--output-dir",
                str(d / "out"),
            ]
            self.assertEqual(main(["--mat", str(paths[0])] + base[2:]), 2)
            self.assertEqual(main(base + ["--matrix", str(paths[0])]), 2)
            missing = list(base)
            missing[1] = str(d / "absent.mtx")
            self.assertEqual(main(missing), 2)
            self.assertFalse((d / "out").exists())


if __name__ == "__main__":
    unittest.main()
