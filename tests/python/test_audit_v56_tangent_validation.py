"""Fail-closed validation for the V56 tangent audit.

The nominal fixture follows the exact producer form in
``tests/unit/test_bfs152_face_tangent_v56.cpp``: one
``V56_BFS152_FACE_AUDIT:`` line, fields in emission order, counts as
plain ``std::size_t`` decimals and error maxima in default float format
with ``std::setprecision(12)`` (``0`` or scientific, trailing zeros
stripped). The producer checks ``verified > 1000`` and the strict error
limits before printing, and every maximum is a max of absolute values.
"""

import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import audit_v56_tangent as tangent
from audit_v56_tangent import audit

VALID = (
    "V56_BFS152_FACE_AUDIT: schemes=6 faces=634 verified=3804 nonsmooth=0 "
    "max_primal_error=0 max_tangent_error=3.7e-13 max_cell_parity=7.4e-16 "
    "max_cell_tangent_error=6.9e-10 max_additivity=8.2e-20 "
    "kink_face_id=3 kink_detected=1\n"
)


def mutate(old, new):
    assert old in VALID, old
    return VALID.replace(old, new, 1)


class TestV56TangentValidation(unittest.TestCase):
    def assertRejected(self, log):
        with self.assertRaises(ValueError):
            audit(log)

    def test_nominal_producer_form(self):
        result = audit(VALID)
        self.assertEqual(result["status"], "LOCAL_CONVECTION_TANGENT_VERIFIED")
        self.assertEqual(result["metrics"]["verified"], 3804.0)
        # Other log lines around the single record are fine.
        self.assertEqual(audit("setup\n" + VALID + "done\n"), result)
        # A producer-consistent split of smooth/nonsmooth faces is fine.
        audit(mutate("verified=3804 nonsmooth=0", "verified=1001 nonsmooth=2803"))

    def test_marker_cited_or_malformed(self):
        cases = [
            "note: " + VALID,
            VALID + "note: " + VALID,
            " " + VALID,
            VALID + " " + VALID,
            mutate("V56_BFS152_FACE_AUDIT: schemes", "V56_BFS152_FACE_AUDIT:  schemes"),
            mutate("schemes=6 faces", "schemes=6\tfaces"),
            mutate("kink_detected=1\n", "kink_detected=1 \n"),
            mutate("kink_detected=1", "kink_detected=1 junk"),
            mutate("kink_detected=1", "kink_detected=1 unknown=1"),
            mutate("schemes=6", "schemes=5 schemes=6"),
            mutate("kink_detected=1", "kink_detected=0 kink_detected=1"),
            mutate("faces=634 verified", "verified"),
            mutate("schemes=6 faces=634", "faces=634 schemes=6"),
            mutate("kink_face_id=3 kink_detected=1", "kink_detected=1 kink_face_id=3"),
        ]
        for log in cases:
            with self.subTest(log=log[:70]):
                self.assertRejected(log)

    def test_noncanonical_numbers(self):
        cases = [
            ("schemes=6", "schemes=06"),
            ("schemes=6", "schemes=+6"),
            ("schemes=6", "schemes=6.0"),
            ("schemes=6", "schemes=6e0"),
            ("verified=3804", "verified=3_804"),
            ("faces=634", "faces=٦٣٤"),
            ("kink_face_id=3", "kink_face_id=3.0"),
            ("kink_detected=1", "kink_detected=01"),
            ("max_primal_error=0", "max_primal_error=0.0"),
            ("max_primal_error=0", "max_primal_error=-0"),
            ("max_primal_error=0", "max_primal_error=0e0"),
            ("max_tangent_error=3.7e-13", "max_tangent_error=+3.7e-13"),
            ("max_tangent_error=3.7e-13", "max_tangent_error=3.70e-13"),
            ("max_tangent_error=3.7e-13", "max_tangent_error=37e-14"),
            ("max_tangent_error=3.7e-13", "max_tangent_error=3.7e-013"),
            ("max_tangent_error=3.7e-13", "max_tangent_error=0.00000000000037"),
            ("max_tangent_error=3.7e-13", "max_tangent_error=3.700000000001e-13"),
            ("max_additivity=8.2e-20", "max_additivity=1e-999"),
            ("max_cell_parity=7.4e-16", "max_cell_parity=nan"),
            ("max_cell_parity=7.4e-16", "max_cell_parity=inf"),
        ]
        for old, new in cases:
            with self.subTest(new=new):
                self.assertRejected(mutate(old, new))

    def test_count_and_limit_relations(self):
        cases = [
            # The producer prints only after check(verified > 1000).
            ("verified=3804 nonsmooth=0", "verified=1000 nonsmooth=2804"),
            ("verified=3804 nonsmooth=0", "verified=3803 nonsmooth=0"),
            ("verified=3804 nonsmooth=0", "verified=3804 nonsmooth=1"),
            ("schemes=6", "schemes=5"),
            ("faces=634", "faces=635"),
            ("kink_face_id=3", "kink_face_id=634"),
            ("kink_detected=1", "kink_detected=2"),
            # Maxima of absolute values cannot be negative.
            ("max_tangent_error=3.7e-13", "max_tangent_error=-1e-13"),
            ("max_primal_error=0", "max_primal_error=-1e-13"),
            # Producer limits are strict.
            ("max_primal_error=0", "max_primal_error=5e-12"),
            ("max_cell_parity=7.4e-16", "max_cell_parity=1e-10"),
            ("max_cell_tangent_error=6.9e-10", "max_cell_tangent_error=2e-06"),
            ("max_additivity=8.2e-20", "max_additivity=1e-11"),
            ("max_tangent_error=3.7e-13", "max_tangent_error=2e-07"),
        ]
        for old, new in cases:
            with self.subTest(new=new):
                self.assertRejected(mutate(old, new))

    def test_global_qualification_claims(self):
        claims = [
            "six_schur_qualified=true\n",
            "six_schur_qualified: true\n",
            '"six_schur_qualified": true\n',
            "qualified_global_jv = 01\n",
            "bfs_physically_converged=yes\n",
            "global_six_field_jv_qualified=true\n",
            "six_schur_global_newton_qualified = True\n",
        ]
        for claim in claims:
            with self.subTest(claim=claim.strip()):
                self.assertRejected(VALID + claim)
        # Explicit non-qualification stays accepted.
        audit(VALID + "six_schur_qualified=false\n")

    def test_input_types_and_line_cap(self):
        for bad in (None, b"log", 123, VALID + "\x00", "x" * 70000 + "\n" + VALID):
            with (
                self.subTest(bad=type(bad).__name__),
                self.assertRaises((TypeError, ValueError)),
            ):
                audit(bad)

    def test_main_nominal_and_output_protection(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            log = root / "evidence.log"
            log.write_text(VALID)
            output = root / "report.json"
            stdout = io.StringIO()
            with redirect_stdout(stdout):
                self.assertEqual(
                    tangent.main(["--log", str(log), "--output", str(output)]), 0
                )
            self.assertEqual(
                json.loads(output.read_text())["status"],
                "LOCAL_CONVECTION_TANGENT_VERIFIED",
            )
            before = log.read_text()
            with redirect_stderr(io.StringIO()):
                self.assertNotEqual(
                    tangent.main(["--log", str(log), "--output", str(log)]), 0
                )
                hardlink = root / "hardlink.json"
                os.link(log, hardlink)
                self.assertNotEqual(
                    tangent.main(["--log", str(log), "--output", str(hardlink)]), 0
                )
                link = root / "link.log"
                os.symlink(log, link)
                self.assertNotEqual(
                    tangent.main(["--log", str(link), "--output", str(output)]), 0
                )
                out_link = root / "out.json"
                os.symlink(output, out_link)
                self.assertNotEqual(
                    tangent.main(["--log", str(log), "--output", str(out_link)]), 0
                )
                self.assertNotEqual(
                    tangent.main(
                        ["--log", str(root / "absent.log"), "--output", str(output)]
                    ),
                    0,
                )
                bad = root / "bad.log"
                bad.write_bytes(b"\xff\xfe\n" + log.read_bytes())
                self.assertNotEqual(
                    tangent.main(["--log", str(bad), "--output", str(output)]), 0
                )
            self.assertEqual(log.read_text(), before)

    def test_main_fifo_log_rejected_without_blocking(self):
        with tempfile.TemporaryDirectory() as folder:
            fifo = Path(folder) / "evidence.fifo"
            os.mkfifo(fifo)
            completed = subprocess.run(
                [
                    sys.executable,
                    tangent.__file__,
                    "--log",
                    str(fifo),
                    "--output",
                    str(Path(folder) / "report.json"),
                ],
                capture_output=True,
                text=True,
                timeout=10,
                check=False,
            )
            self.assertEqual(completed.returncode, 3)
            self.assertNotIn("Traceback", completed.stderr)

    def test_main_atomic_write_failure_preserves_output(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            log = root / "evidence.log"
            log.write_text(VALID)
            output = root / "report.json"
            output.write_text("previous\n")
            with (
                mock.patch.object(tangent.os, "replace", side_effect=OSError("boom")),
                redirect_stderr(io.StringIO()),
            ):
                self.assertNotEqual(
                    tangent.main(["--log", str(log), "--output", str(output)]), 0
                )
            self.assertEqual(output.read_text(), "previous\n")
            self.assertEqual(list(root.glob("*.partial")), [])


if __name__ == "__main__":
    unittest.main()
