"""Fail-closed validation for the V80 native pressure evidence plot.

Fixtures use the exact producer records from
``steady_incompressible_solver.h`` (field order included).
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import plot_bfs_native_v80 as v80
from plot_bfs_native_v80 import main, parse, plot

CSR = (
    "PRESSURE_NATIVE_CSR_V80 iteration=1 corrector=0 initial_relative=2e-10 "
    "final_relative=1e-18 fp64_relative=2e-10 attempts=1 accepted=1 "
    "csr_converged=1 production_commit_authorized=0"
)
FACE = (
    "PRESSURE_NATIVE_FACE_V80 iteration=1 corrector=0 initial_relative=3e-10 "
    "final_relative=3e-14 csr_at_final_face_relative=1e-18 accepted=1 "
    "true_face_converged=1 requested_tolerance=1e-11 "
    "production_commit_authorized=0"
)
FLUX = (
    "PRESSURE_HILO_PHYSICAL_FLUX iteration=1 corrector=0 exact_relative=5e-14 "
    "stored_fp64_relative=7e-14 alpha_p=0.3 physical_pressure_low_max=1e-16 "
    "accepted_iteration=0"
)
BEGIN = "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_BEGIN budget=40 target=1e-08"
END = (
    "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_END committed=1 converged=1 "
    "iterations=10 k_residual=1e-09 omega_residual=2e-09 k_floor_events=0 "
    "omega_floor_events=0"
)
GLOBAL = (
    "GLOBAL_NONLINEAR_V8 iteration=1 schur=block_local method=0 U=1 "
    "p_continuity=0.01 k=0.1 omega=0.1 nut_closure=0 merit=1 accepted=0 "
    "qualified=0"
)
COMMITTED = (
    "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1 U=1 p_continuity=0.01 k=0.1 "
    "omega=0.1 nut_closure=0 merit=1 converged=0 qualified=0"
)
PRESSURE = f"{CSR}\n{FACE}\n{FLUX}"
FULL = f"{PRESSURE}\n{BEGIN}\n{END}\n{GLOBAL}\n{COMMITTED}"


def triplet(iteration, corrector=0, **overrides):
    rows = []
    for row in (CSR, FACE, FLUX):
        row = row.replace("iteration=1", f"iteration={iteration}")
        row = row.replace("corrector=0", f"corrector={corrector}")
        rows.append(row)
    text = "\n".join(rows)
    for old, new in overrides.items():
        text = text.replace(old, new)
    return text


class ParseValidationTests(unittest.TestCase):
    def test_nominal_pressure_only_and_accepted(self):
        x = parse(PRESSURE)
        self.assertTrue(x["pressure_native_verified"])
        self.assertEqual(x["pressure_iteration"], 1)
        self.assertEqual(x["pressure_corrector"], 0)
        self.assertEqual(x["final_status"], "pressure_only_no_global_commit")
        y = parse(FULL)
        self.assertEqual(y["accepted_outer_iterations"], [1])
        self.assertTrue(y["sst_transport_complete"])
        self.assertEqual(y["final_status"], "accepted_nonconverged_state")
        self.assertFalse(y["converged_cfd"])

    def test_converged_commit_is_not_labelled_nonconverged(self):
        text = FULL.replace("accepted=0 qualified=0", "accepted=1 qualified=0")
        text = text.replace("converged=0 qualified=0", "converged=1 qualified=0")
        y = parse(text)
        self.assertTrue(y["converged_cfd"])
        self.assertEqual(y["final_status"], "accepted_converged_state")
        self.assertFalse(y["physical_comparison_qualified"])

    def test_later_failing_triplet_unverifies(self):
        later = triplet(
            2, **{"stored_fp64_relative=7e-14": "stored_fp64_relative=1e-08"}
        )
        self.assertFalse(parse(PRESSURE + "\n" + later)["pressure_native_verified"])

    def test_malformed_pressure_records_fail_closed(self):
        cases = {
            "duplicate key last-wins": PRESSURE.replace(
                "final_relative=1e-18", "final_relative=1 final_relative=1e-18"
            ),
            "junk token": PRESSURE.replace("attempts=1", "attempts=1 junk"),
            "unknown field": PRESSURE.replace("attempts=1", "attempts=1 extra=1"),
            "missing producer field": PRESSURE.replace(" fp64_relative=2e-10", ""),
            "cited marker": "note " + PRESSURE,
            "leading space": " " + PRESSURE,
            "double space": PRESSURE.replace("iteration=1", "iteration=1 ", 1),
            "tab separator": PRESSURE.replace("iteration=1", "iteration=1\t", 1),
            "qualification claim": PRESSURE + "\nqualified=1",
            "underflow to zero": PRESSURE.replace(
                "final_relative=1e-18", "final_relative=1e-999"
            ),
            "underscore number": PRESSURE.replace(
                "initial_relative=2e-10", "initial_relative=2_0e-11"
            ),
            "signed number": PRESSURE.replace(
                "initial_relative=2e-10", "initial_relative=+2e-10"
            ),
            "leading zero iteration": PRESSURE.replace(
                "iteration=1", "iteration=01", 1
            ),
            "negative residual": PRESSURE.replace(
                "final_relative=3e-14", "final_relative=-3e-14"
            ),
            "infinite residual": PRESSURE.replace(
                "final_relative=3e-14", "final_relative=inf"
            ),
            "weak tolerance": PRESSURE.replace(
                "requested_tolerance=1e-11", "requested_tolerance=1e-09"
            ),
            "csr flag inconsistent": PRESSURE.replace(
                "csr_converged=1", "csr_converged=0"
            ),
            "face flag inconsistent": PRESSURE.replace(
                "true_face_converged=1", "true_face_converged=0"
            ),
            "attempts beyond producer cap": PRESSURE.replace(
                "attempts=1", "attempts=9"
            ),
            "accepted beyond attempts": PRESSURE.replace(
                "attempts=1 accepted=1", "attempts=1 accepted=2"
            ),
            "flux claims acceptance": PRESSURE.replace(
                "accepted_iteration=0", "accepted_iteration=1"
            ),
            "face before csr": f"{FACE}\n{CSR}\n{FLUX}",
            "mixed corrector": "\n".join(
                [CSR, FACE.replace("corrector=0", "corrector=1"), FLUX]
            ),
            "mixed iteration": "\n".join(
                [CSR, FACE, FLUX.replace("iteration=1", "iteration=2")]
            ),
            "second triplet authorizes commit": PRESSURE
            + "\n"
            + triplet(
                2,
                **{"production_commit_authorized=0": "production_commit_authorized=1"},
            ),
            "nul byte": PRESSURE + "\x00",
        }
        for name, text in cases.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                parse(text)

    def test_malformed_acceptance_records_fail_closed(self):
        cases = {
            "sst end before begin": f"{PRESSURE}\n{END}\n{BEGIN}\n{GLOBAL}\n{COMMITTED}",
            "sst wrong iteration": FULL.replace(
                "iteration=1 phase=SST_TRANSPORT_END",
                "iteration=2 phase=SST_TRANSPORT_END",
            ),
            "begin missing budget": FULL.replace(" budget=40", ""),
            "end missing floor events": FULL.replace(" k_floor_events=0", ""),
            "global wrong iteration": FULL.replace(
                "GLOBAL_NONLINEAR_V8 iteration=1", "GLOBAL_NONLINEAR_V8 iteration=2"
            ),
            "global mismatch with commit": FULL.replace(
                "nut_closure=0 merit=1 accepted=0", "nut_closure=0 merit=2 accepted=0"
            ),
            "duplicate commit": FULL + "\n" + COMMITTED,
            "commit qualified": FULL.replace(
                "converged=0 qualified=0", "converged=0 qualified=1"
            ),
            "merit hides component": FULL.replace(
                "U=1 p_continuity=0.01 k=0.1 omega=0.1 nut_closure=0 merit=1",
                "U=1 p_continuity=0.01 k=0.1 omega=0.1 nut_closure=0 merit=0.5",
            ),
            "converged with floored sst": FULL.replace(
                "accepted=0 qualified=0", "accepted=1 qualified=0"
            )
            .replace("converged=0 qualified=0", "converged=1 qualified=0")
            .replace("k_floor_events=0", "k_floor_events=1"),
            "commit without pressure iteration": "\n".join(
                [
                    PRESSURE,
                    BEGIN.replace("iteration=1", "iteration=2"),
                    END.replace("iteration=1", "iteration=2"),
                    GLOBAL.replace("iteration=1", "iteration=2"),
                    COMMITTED.replace("iteration=1", "iteration=2"),
                ]
            ),
        }
        for name, text in cases.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                parse(text)

    def test_parse_rejects_non_text(self):
        with self.assertRaises((TypeError, ValueError)):
            parse(None)


class CliValidationTests(unittest.TestCase):
    def test_missing_log_clean_rc_and_no_output_dir(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            rc = main(
                ["--log", str(Path(tmp) / "absent.log"), "--output-dir", str(out)]
            )
            self.assertEqual(rc, 1)
            self.assertFalse(out.exists())

    def test_help_abbreviation_and_duplicate_option(self):
        self.assertEqual(main(["--help"]), 0)
        self.assertEqual(main(["--lo", "x", "--output-dir", "y"]), 2)
        self.assertEqual(main(["--log", "a", "--log", "b", "--output-dir", "y"]), 2)

    def test_symlink_log_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            real = Path(tmp) / "real.log"
            real.write_text(PRESSURE + "\n")
            link = Path(tmp) / "link.log"
            link.symlink_to(real)
            out = Path(tmp) / "out"
            self.assertEqual(main(["--log", str(link), "--output-dir", str(out)]), 1)
            self.assertFalse(out.exists())

    def test_fifo_log_refused_without_blocking(self):
        with tempfile.TemporaryDirectory() as tmp:
            fifo = Path(tmp) / "log.fifo"
            os.mkfifo(fifo)
            script = Path(v80.__file__)
            proc = subprocess.run(
                [
                    sys.executable,
                    str(script),
                    "--log",
                    str(fifo),
                    "--output-dir",
                    str(Path(tmp) / "out"),
                ],
                check=False,
                capture_output=True,
                text=True,
                timeout=10,
            )
            self.assertEqual(proc.returncode, 1)
            self.assertFalse((Path(tmp) / "out").exists())

    def test_nominal_cli_writes_json_and_png(self):
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "run.log"
            log.write_text(FULL + "\n")
            out = Path(tmp) / "out"
            self.assertEqual(main(["--log", str(log), "--output-dir", str(out)]), 0)
            data = json.loads((out / "evidence_v80.json").read_text())
            self.assertEqual(data["accepted_outer_iterations"], [1])
            self.assertTrue((out / "01_v80_native_csr_vs_face.png").is_file())

    def test_output_symlink_and_input_alias_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "run.log"
            log.write_text(PRESSURE + "\n")
            out = Path(tmp) / "out"
            out.mkdir()
            victim = Path(tmp) / "victim.png"
            victim.write_bytes(b"keep")
            (out / "01_v80_native_csr_vs_face.png").symlink_to(victim)
            self.assertEqual(main(["--log", str(log), "--output-dir", str(out)]), 1)
            self.assertEqual(victim.read_bytes(), b"keep")
            self.assertFalse((out / "evidence_v80.json").exists())
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            out.mkdir()
            log = out / "evidence_v80.json"
            log.write_text(PRESSURE + "\n")
            self.assertEqual(main(["--log", str(log), "--output-dir", str(out)]), 1)
            self.assertEqual(log.read_text(), PRESSURE + "\n")

    def test_invalid_plot_data_creates_no_dir(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            with self.assertRaises(ValueError):
                plot({"bogus": 1}, out)
            self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main()
