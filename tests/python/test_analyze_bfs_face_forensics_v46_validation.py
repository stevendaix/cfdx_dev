"""Fail-closed validation for the V46 post-SST face forensics audit.

Fixture is producer-coherent: for every iteration in the bounded window the
solver emits, for component 0 then component 1, every selected cell in
selection order, each POST_SST_FACE_CELL_V46 record immediately followed by
its POST_SST_FACE_V46 records. Doubles are printed scientific with 17 digits
after the decimal point; committed=0 qualified=0 always.
"""

from __future__ import annotations

import contextlib
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from analyze_bfs_face_forensics_v46 import certify, main

SCRIPT = (
    Path(__file__).resolve().parents[2]
    / "scripts"
    / "analyze_bfs_face_forensics_v46.py"
)


def sci(value: float) -> str:
    return f"{value:.17e}"


def face(
    face_id,
    owner,
    neighbour,
    sign,
    patch,
    mass=0.0,
    conv=0.0,
    visc=0.0,
    transpose=0.0,
    collocated=0.0,
):
    return {
        "face": face_id,
        "owner": owner,
        "neighbour": neighbour,
        "sign": sign,
        "patch": patch,
        "mass": mass,
        "conv": conv,
        "visc": visc,
        "transpose": transpose,
        "collocated_delta": collocated,
    }


def default_faces(cell: int, conv: float = 4.0):
    return [
        face(
            cell * 10,
            cell,
            cell + 100,
            1,
            "internal",
            mass=2.0,
            conv=conv,
            visc=1.0,
            transpose=0.5,
            collocated=2.0,
        ),
        face(cell * 10 + 1, cell, -1, 1, "wall"),
        face(cell * 10 + 2, cell + 200, cell, -1, "internal"),
        face(cell * 10 + 3, cell, -1, 1, "inlet"),
    ]


def record(
    iteration,
    component,
    cell,
    faces,
    u=2.0,
    bounded_mode=1,
    pressure=1.0,
    body=-0.25,
    nu_t=0.005,
    k=3.0,
    omega=500.0,
    csr_delta=0.0,
    closure_scale=None,
):
    conv = sum(f["conv"] for f in faces)
    visc = sum(f["visc"] for f in faces)
    transpose = sum(f["transpose"] for f in faces)
    mass_div = sum(f["mass"] for f in faces)
    collocated = sum(f["collocated_delta"] for f in faces)
    bounded = -bounded_mode * u * mass_div
    physical = conv + visc + transpose + pressure + body
    face_operator = physical + bounded
    csr = face_operator + csr_delta
    if closure_scale is None:
        closure_scale = (
            abs(conv)
            + abs(visc)
            + abs(transpose)
            + abs(pressure)
            + abs(body)
            + abs(bounded)
            + 10.0
        )
    lines = [
        (
            "POST_SST_FACE_CELL_V46 "
            f"iteration={iteration} component={component} cell={cell} "
            f"faces={len(faces)} u={sci(u)} bounded_mode={bounded_mode} "
            f"conv={sci(conv)} visc={sci(visc)} transpose={sci(transpose)} "
            f"pressure={sci(pressure)} body={sci(body)} "
            f"mass_div={sci(mass_div)} bounded={sci(bounded)} "
            f"collocated_delta={sci(collocated)} physical={sci(physical)} "
            f"face_operator={sci(face_operator)} csr={sci(csr)} "
            f"closure={sci(csr_delta)} closure_scale={sci(closure_scale)} "
            "face_ok=1 csr_ok=1 all_csr_ok=1 "
            f"nu_t={sci(nu_t)} k={sci(k)} omega={sci(omega)} "
            "committed=0 qualified=0"
        )
    ]
    for f in faces:
        lines.append(
            "POST_SST_FACE_V46 "
            f"iteration={iteration} component={component} cell={cell} "
            f"face={f['face']} owner={f['owner']} "
            f"neighbour={f['neighbour']} sign={f['sign']} patch={f['patch']} "
            f"mass={sci(f['mass'])} conv={sci(f['conv'])} "
            f"visc={sci(f['visc'])} transpose={sci(f['transpose'])} "
            f"collocated_delta={sci(f['collocated_delta'])} "
            "committed=0 qualified=0"
        )
    return lines


def make_log(iterations=(59,), cells=(2,), conv_by_iteration=None):
    lines = []
    for iteration in iterations:
        conv = 4.0 if conv_by_iteration is None else conv_by_iteration[iteration]
        for component in (0, 1):
            for cell in cells:
                lines += record(iteration, component, cell, default_faces(cell, conv))
    return "\n".join(lines) + "\n"


BASE = make_log()
CELLS = (2,)


class TestProducerCoherent(unittest.TestCase):
    def test_coherent_log_accepted(self):
        out = certify(make_log((59, 60), (2, 12), {59: 4.0, 60: 5.0}), (2, 12))
        self.assertEqual(out["status"], "DIAGNOSTIC_ONLY_UNQUALIFIED")
        self.assertFalse(out["physically_converged"])
        self.assertEqual(out["cells"], 8)
        self.assertEqual(out["faces"], 32)
        self.assertEqual(out["iterations"], [59, 60])
        self.assertEqual(out["components"], [0, 1])
        self.assertEqual(out["selected_cells"], [2, 12])
        self.assertEqual(len(out["consecutive_phase_deltas"]), 4)

    def test_expected_cells_inferred_when_omitted(self):
        self.assertEqual(certify(BASE)["selected_cells"], [2])

    def test_shared_face_exact_negation_accepted(self):
        shared_a = face(
            99,
            2,
            3,
            1,
            "internal",
            mass=2.0,
            conv=4.0,
            visc=1.0,
            transpose=0.5,
            collocated=2.0,
        )
        shared_b = face(
            99,
            2,
            3,
            -1,
            "internal",
            mass=-2.0,
            conv=-4.0,
            visc=-1.0,
            transpose=-0.5,
            collocated=-2.0,
        )
        lines = []
        for component in (0, 1):
            lines += record(59, component, 2, [shared_a])
            lines += record(59, component, 3, [shared_b])
        out = certify("\n".join(lines) + "\n", (2, 3))
        self.assertEqual(out["faces"], 4)


class TestStructure(unittest.TestCase):
    def reject(self, text, cells=CELLS):
        with self.assertRaises(ValueError):
            certify(text, cells)

    def test_missing_component_rejected(self):
        lines = [ln for ln in BASE.splitlines() if "component=0" not in ln]
        self.reject("\n".join(lines) + "\n")

    def test_component_two_rejected(self):
        self.reject(BASE.replace("component=1", "component=2"))

    def test_missing_selected_cell_rejected(self):
        self.reject(BASE, (2, 12))

    def test_cell_order_must_match_selection(self):
        self.reject(make_log(cells=(12, 2)), (2, 12))

    def test_descending_iterations_rejected(self):
        lines = make_log((60,)).splitlines() + make_log((59,)).splitlines()
        self.reject("\n".join(lines) + "\n")

    def test_iteration_span_beyond_window_rejected(self):
        self.reject(make_log((59, 400)))

    def test_face_before_cell_rejected(self):
        lines = BASE.splitlines()
        lines[0], lines[1] = lines[1], lines[0]
        self.reject("\n".join(lines) + "\n")

    def test_duplicate_cell_record_rejected(self):
        self.reject(BASE + BASE.splitlines()[0] + "\n")

    def test_near_miss_and_error_markers_rejected(self):
        for bad in (
            "POST_SST_FACE_CELL_V46X iteration=59",
            "POST_SST_FACE_CELL_V46",
            " POST_SST_FACE_CELL_V46 iteration=59",
            "POST_SST_FACE_ERROR_V46",
            "POST_SST_FACE_ERROR_V46 iteration=59 reason=bad thing qualified=0",
            "prefix POST_SST_FACE_V46 iteration=59",
        ):
            with self.subTest(bad=bad):
                self.reject(BASE + bad + "\n")

    def test_extra_missing_reordered_fields_rejected(self):
        first, rest = BASE.split("\n", 1)
        variants = (
            first + " extra=1",
            first.replace(f" nu_t={sci(0.005)}", ""),
            first.replace(
                f"u={sci(2.0)} bounded_mode=1",
                f"bounded_mode=1 u={sci(2.0)}",
            ),
            first.replace("iteration=59", "iteration=59 iteration=59"),
            first.replace(" component=", "  component="),
            first + " ",
        )
        for variant in variants:
            with self.subTest(variant=variant[:60]):
                self.reject(variant + "\n" + rest)

    def test_noncanonical_integers_rejected(self):
        for old, new in (
            ("iteration=59", "iteration=059"),
            ("cell=2", "cell=+2"),
            ("faces=4", "faces=04"),
            ("sign=1", "sign=+1"),
            ("neighbour=-1", "neighbour=-01"),
            ("iteration=59", "iteration=99999999999"),
        ):
            with self.subTest(new=new):
                self.reject(BASE.replace(old, new, 1))

    def test_noncanonical_floats_rejected(self):
        for token in (
            "2",
            "2.0",
            "+2.00000000000000000e+00",
            "2.0000000000000000e+00",
            "20.00000000000000000e-01",
            "2_0",
            "nan",
            "inf",
            "2.00000000000000000e+999",
            "1.00000000000000001e+00",
        ):
            with self.subTest(token=token):
                self.reject(BASE.replace(f"u={sci(2.0)}", f"u={token}", 1))

    def test_sst_signs_rejected(self):
        for old, new in (
            (f"k={sci(3.0)}", f"k={sci(-3.0)}"),
            (f"omega={sci(500.0)}", f"omega={sci(0.0)}"),
            (f"nu_t={sci(0.005)}", f"nu_t={sci(-0.005)}"),
        ):
            with self.subTest(new=new):
                self.reject(BASE.replace(old, new, 1))

    def test_topology_forgeries_rejected(self):
        lines = []
        for component in (0, 1):
            lines += record(
                59,
                component,
                2,
                [
                    face(
                        20,
                        2,
                        2,
                        1,
                        "internal",
                        mass=2.0,
                        conv=4.0,
                        visc=1.0,
                        transpose=0.5,
                        collocated=2.0,
                    )
                ],
            )
        self.reject("\n".join(lines) + "\n")
        self.reject(BASE.replace("patch=wall", "patch=wall/x", 1))
        self.reject(BASE.replace("patch=wall", "patch=internal", 1))
        self.reject(BASE.replace("patch=internal", "patch=wall", 1))

    def test_topology_change_across_gap_rejected(self):
        later = make_log((61,)).replace("owner=20", "owner=21")
        self.reject(BASE + later)

    def test_bounded_mode_flip_rejected(self):
        lines = []
        for component in (0, 1):
            lines += record(60, component, 2, default_faces(2), bounded_mode=0)
        self.reject(BASE + "\n".join(lines) + "\n")

    def test_shared_face_not_negated_rejected(self):
        shared_a = face(
            99,
            2,
            3,
            1,
            "internal",
            mass=2.0,
            conv=4.0,
            visc=1.0,
            transpose=0.5,
            collocated=2.0,
        )
        forged_b = face(
            99,
            2,
            3,
            -1,
            "internal",
            mass=-2.0,
            conv=-3.0,
            visc=-1.0,
            transpose=-0.5,
            collocated=-2.0,
        )
        lines = []
        for component in (0, 1):
            lines += record(59, component, 2, [shared_a])
            lines += record(59, component, 3, [forged_b])
        self.reject("\n".join(lines) + "\n", (2, 3))

    def test_numeric_incoherence_rejected(self):
        # closure_scale below the producer lower bound (printed |terms| sum).
        lines = []
        for component in (0, 1):
            lines += record(59, component, 2, default_faces(2), closure_scale=1.0)
        self.reject("\n".join(lines) + "\n")
        # csr-face gap hidden inside the 2e-10 closure tolerance while the
        # printed closure claims exactly zero.
        self.reject(BASE.replace(f"csr={sci(2.25)}", f"csr={sci(2.25 + 1e-9)}", 1))
        # physical decomposition off by more than print rounding.
        self.reject(
            BASE.replace(f"physical={sci(6.25)}", f"physical={sci(6.25 + 1e-9)}", 1)
        )

    def test_expected_cells_argument_validated(self):
        for cells in ((2, 2), (), tuple(range(33)), (True,), (-1,), ("2",)):
            with self.subTest(cells=cells):
                self.reject(BASE, cells)
        with self.assertRaises(ValueError):
            certify(BASE.encode(), CELLS)


class TestCli(unittest.TestCase):
    def run_main(self, argv):
        stdout, stderr = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
            code = main(argv)
        return code, stdout.getvalue(), stderr.getvalue()

    def test_cli_valid_and_strict(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            log = root / "run.log"
            log.write_text(make_log(cells=(2, 12)), encoding="utf-8")
            output = root / "nested" / "out.json"
            code, stdout, _ = self.run_main(
                ["--log", str(log), "--output", str(output), "--cells", "2,12"]
            )
            self.assertEqual(code, 0)
            self.assertIn("physical qualification=NO", stdout)
            payload = json.loads(output.read_text(encoding="utf-8"))
            self.assertFalse(payload["physically_converged"])
            # Existing output is never overwritten.
            code, _, stderr = self.run_main(
                ["--log", str(log), "--output", str(output), "--cells", "2,12"]
            )
            self.assertEqual(code, 2)
            self.assertNotIn("Traceback", stderr)
            # Abbreviations, duplicates and bad cell lists are refused.
            for argv in (
                ["--lo", str(log), "--output", str(root / "a.json")],
                [
                    "--log",
                    str(log),
                    "--log",
                    str(log),
                    "--output",
                    str(root / "a.json"),
                ],
                ["--log", str(log), "--output", str(root / "a.json"), "--cells", "2,2"],
                ["--log", str(log), "--output", str(root / "a.json"), "--cells", "02"],
                ["--log", str(log), "--output", str(root / "a.json"), "--cells", ""],
                ["--log", str(root / "missing.log"), "--output", str(root / "a.json")],
            ):
                with self.subTest(argv=argv):
                    code, _, stderr = self.run_main(argv)
                    self.assertEqual(code, 2)
                    self.assertNotIn("Traceback", stderr)
            self.assertFalse((root / "a.json").exists())

    def test_cli_symlinks_and_alias_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            log = root / "run.log"
            log.write_text(BASE, encoding="utf-8")
            link = root / "link.log"
            link.symlink_to(log)
            code, _, _ = self.run_main(
                ["--log", str(link), "--output", str(root / "o.json"), "--cells", "2"]
            )
            self.assertEqual(code, 2)
            out_link = root / "out.json"
            out_link.symlink_to(log)
            before = log.read_text(encoding="utf-8")
            code, _, _ = self.run_main(
                ["--log", str(log), "--output", str(out_link), "--cells", "2"]
            )
            self.assertEqual(code, 2)
            self.assertEqual(log.read_text(encoding="utf-8"), before)
            code, _, _ = self.run_main(
                ["--log", str(log), "--output", str(log), "--cells", "2"]
            )
            self.assertEqual(code, 2)
            self.assertEqual(log.read_text(encoding="utf-8"), before)

    def test_cli_fifo_bounded(self):
        with tempfile.TemporaryDirectory() as tmp:
            fifo = Path(tmp) / "run.fifo"
            os.mkfifo(fifo)
            proc = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--log",
                    str(fifo),
                    "--output",
                    str(Path(tmp) / "o.json"),
                    "--cells",
                    "2",
                ],
                check=False,
                capture_output=True,
                text=True,
                timeout=10,
            )
            self.assertEqual(proc.returncode, 2)

    def test_help(self):
        code, stdout, _ = self.run_main(["--help"])
        self.assertEqual(code, 0)
        self.assertIn("--log", stdout)


if __name__ == "__main__":
    unittest.main()
