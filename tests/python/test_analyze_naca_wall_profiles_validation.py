"""Fail-closed producer-exact validation for analyze_naca_wall_profiles."""

import contextlib
import importlib.util
import io
import json
import os
import tempfile
import unittest
from pathlib import Path

PATH = Path(__file__).resolve().parents[2] / "scripts/analyze_naca_wall_profiles.py"
SPEC = importlib.util.spec_from_file_location("wall_profile_audit_validation", PATH)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)

HEADER = ",".join(MODULE.FIELDS)


def fmt(value):
    return format(value, ".17g")


def base_rows(centreline=1):
    rows = []
    for i in range(16):
        for side in (-1, 1):
            rows.append(
                [
                    str(2 * i + (side + 1) // 2),
                    fmt(i / 15),
                    fmt(side * 0.04),
                    fmt(-0.1 + i * 0.01),
                    fmt(0.03 + i * 0.001),
                    fmt(0.005),
                    fmt(0.003),
                ]
            )
    for k in range(centreline):
        rows.append(
            [str(32 + k), fmt(1.0), fmt(0.0), fmt(-0.1), fmt(0.03), fmt(0.0), fmt(0.0)]
        )
    return rows


def render(rows=None, header=HEADER, centreline=1):
    rows = base_rows(centreline) if rows is None else rows
    return header + "\n" + "\n".join(",".join(row) for row in rows) + "\n"


class ValidationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)
        self.path = self.dir / "wall.csv"

    def write(self, text):
        self.path.write_text(text, encoding="utf-8")
        return self.path

    def assert_rejected(self, text, **kwargs):
        self.write(text)
        with self.assertRaises(ValueError):
            MODULE.analyze(self.path, **kwargs)

    def mutated(self, mutate, centreline=1):
        rows = base_rows(centreline)
        mutate(rows)
        return render(rows, centreline=centreline)

    def test_producer_form_accepted_and_centreline_counted(self):
        rows = base_rows()
        rows[-1][5] = fmt(0.01)
        self.write(render(rows))
        report = MODULE.analyze(
            str(self.path), expected_pressure=0.17, expected_viscous=0.096
        )
        self.assertEqual(report["faces"], 33)
        self.assertEqual(report["paired_faces_per_side"], 16)
        self.assertAlmostEqual(report["cd_pressure_face_integrated"], 0.17)

    def test_header_must_be_exact(self):
        cases = {
            "duplicate last-wins": render(
                [row + ["999"] for row in base_rows()], header=HEADER + ",Cp"
            ),
            "extra column": render(
                [row + ["1"] for row in base_rows()], header=HEADER + ",extra"
            ),
            "reordered": render(
                [[r[0], r[1], r[2], r[4], r[3], r[5], r[6]] for r in base_rows()],
                header="face,x_over_c,y_over_c,Cf_tangent,Cp,"
                "Cd_pressure_face,Cd_viscous_face",
            ),
            "bom": "\ufeff" + render(),
            "crlf": render().replace("\n", "\r\n"),
            "blank line": render().replace("\n", "\n\n", 1),
            "no final newline": render().rstrip("\n"),
            "empty": "",
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(text)

    def test_row_shape_and_tokens_must_be_producer_exact(self):
        cases = {
            "extra value": self.mutated(lambda rows: rows[0].append("9")),
            "missing value": self.mutated(lambda rows: rows[0].pop()),
            "quoted": self.mutated(
                lambda rows: rows[0].__setitem__(3, '"' + rows[0][3] + '"')
            ),
            "face plus": self.mutated(lambda rows: rows[0].__setitem__(0, "+0")),
            "face leading zero": self.mutated(
                lambda rows: rows[0].__setitem__(0, "00")
            ),
            "face underscore": self.mutated(
                lambda rows: rows[20].__setitem__(0, "1_0")
            ),
            "face negative": self.mutated(lambda rows: rows[0].__setitem__(0, "-1")),
            "face space": self.mutated(lambda rows: rows[0].__setitem__(0, " 0")),
            "face huge": self.mutated(
                lambda rows: rows[0].__setitem__(0, "1" + "0" * 30)
            ),
            "float short": self.mutated(lambda rows: rows[0].__setitem__(2, "-0.04")),
            "float space": self.mutated(
                lambda rows: rows[0].__setitem__(3, " " + rows[0][3])
            ),
            "float underscore": self.mutated(
                lambda rows: rows[0].__setitem__(3, "-0.1_0")
            ),
            "float underflow": self.mutated(
                lambda rows: rows[0].__setitem__(5, "1e-999")
            ),
            "float nan": self.mutated(lambda rows: rows[0].__setitem__(3, "nan")),
            "float inf": self.mutated(lambda rows: rows[0].__setitem__(3, "inf")),
            "float plus": self.mutated(
                lambda rows: rows[0].__setitem__(5, "+" + rows[0][5])
            ),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(text)

    def test_topology_and_geometry(self):
        def duplicate_geometry(rows):
            for j in (2, 3):
                for k in (1, 2, 3, 4):
                    rows[j][k] = rows[j - 2][k]

        cases = {
            "no centreline": render(centreline=0),
            "two centrelines": self.mutated(
                lambda rows: (
                    rows[33].__setitem__(1, fmt(0.5)),
                    rows[33].__setitem__(5, fmt(7.0)),
                ),
                centreline=2,
            ),
            "x above chord": self.mutated(
                lambda rows: [rows[j].__setitem__(1, fmt(2.0)) for j in (0, 1)]
            ),
            "x below chord": self.mutated(
                lambda rows: [rows[j].__setitem__(1, fmt(-0.5)) for j in (0, 1)]
            ),
            "duplicate geometry": self.mutated(duplicate_geometry),
            "cd pressure asymmetric": self.mutated(
                lambda rows: rows[1].__setitem__(5, fmt(0.006))
            ),
            "cd viscous asymmetric": self.mutated(
                lambda rows: rows[1].__setitem__(6, fmt(0.004))
            ),
            "sum overflow": self.mutated(
                lambda rows: [row.__setitem__(5, fmt(1e308)) for row in rows]
            ),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(text)

    def test_api_parameters_are_strict(self):
        self.write(render())
        for kwargs in (
            {"symmetry_tolerance": True},
            {"symmetry_tolerance": "1e-5"},
            {"symmetry_tolerance": float("nan")},
            {"symmetry_tolerance": float("inf")},
            {"symmetry_tolerance": 0},
            {"symmetry_tolerance": 1e9},
            {"expected_pressure": True},
            {"expected_pressure": "0.16"},
            {"expected_pressure": float("nan")},
            {"expected_viscous": float("inf")},
        ):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                MODULE.analyze(self.path, **kwargs)
        # The loosest accepted tolerance still gates a gross asymmetry.
        self.assert_rejected(
            self.mutated(lambda rows: rows[0].__setitem__(3, fmt(-0.9))),
            symmetry_tolerance=1e-2,
        )

    def test_input_must_be_bounded_regular_non_symlink(self):
        self.write(render())
        link = self.dir / "link.csv"
        link.symlink_to(self.path)
        for bad in (link, self.dir / "missing.csv", self.dir, b"wall.csv", None):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                MODULE.analyze(bad)
        self.path.write_bytes(b"\xff\xfe" + render().encode("utf-8"))
        with self.assertRaises(ValueError):
            MODULE.analyze(self.path)
        self.write(render())
        original = MODULE._MAX_FILE_BYTES
        MODULE._MAX_FILE_BYTES = 64
        try:
            with self.assertRaises(ValueError):
                MODULE.analyze(self.path)
        finally:
            MODULE._MAX_FILE_BYTES = original
        if hasattr(os, "mkfifo"):
            fifo = self.dir / "fifo"
            os.mkfifo(fifo)
            with self.assertRaises(ValueError):
                MODULE.analyze(fifo)

    def run_cli(self, argv):
        stdout = io.StringIO()
        stderr = io.StringIO()
        with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
            code = MODULE.main(argv)
        return code, stdout.getvalue(), stderr.getvalue()

    def test_cli_contract(self):
        self.write(render())
        code, out, _ = self.run_cli([str(self.path), "--cd-pressure", "0.16"])
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(out)["faces"], 33)
        for argv in (
            [str(self.path), "--cd-p", "0.16"],
            [str(self.path), "--cd-pressure", "0.16", "--cd-pressure", "0.16"],
            [str(self.path), "--output"],
            [],
        ):
            with self.subTest(argv=argv):
                code, _out, _err = self.run_cli(argv)
                self.assertEqual(code, 2)
        code, out, _ = self.run_cli([str(self.dir / "missing.csv")])
        self.assertEqual(code, 1)
        self.assertIn("NACA_WALL_PROFILE_CONTRACT: FAIL:", out)
        self.assertNotIn("Traceback", out)

    def test_output_is_atomic_and_never_overwrites_input(self):
        self.write(render())
        original = self.path.read_text(encoding="utf-8")
        code, _out, _err = self.run_cli([str(self.path), "--output", str(self.path)])
        self.assertEqual(code, 1)
        self.assertEqual(self.path.read_text(encoding="utf-8"), original)

        victim = self.dir / "victim"
        victim.write_text("victim\n", encoding="utf-8")
        link = self.dir / "outlink"
        link.symlink_to(victim)
        code, _out, _err = self.run_cli([str(self.path), "--output", str(link)])
        self.assertEqual(code, 1)
        self.assertEqual(victim.read_text(encoding="utf-8"), "victim\n")

        hardlink = self.dir / "hardlink.csv"
        os.link(self.path, hardlink)
        code, _out, _err = self.run_cli([str(self.path), "--output", str(hardlink)])
        self.assertEqual(code, 1)
        self.assertEqual(self.path.read_text(encoding="utf-8"), original)

        code, _out, _err = self.run_cli([str(self.path), "--output", str(self.dir)])
        self.assertEqual(code, 1)

        output = self.dir / "report.json"
        code, out, _err = self.run_cli([str(self.path), "--output", str(output)])
        self.assertEqual(code, 0)
        self.assertEqual(output.read_text(encoding="utf-8"), out)
        self.assertEqual(json.loads(out)["status"], "SYMMETRY_AND_FORCE_CONSISTENT")
        self.assertEqual(list(self.dir.glob("*.partial")), [])


if __name__ == "__main__":
    unittest.main()
