"""Fail-closed validation for the V64 BFS committed audit.

The nominal fixture follows the exact producer forms in
``steady_incompressible_solver.h``: per committed iteration, one
``BFS_PHASE_V10 ... COUPLED_LINEAR_END`` record (status, iterations,
true_relative, actual Krylov/preconditioner/Schur), one
``SST_TRANSPORT_END`` record (committed/converged, iterations, residuals,
floor events), one ``POST_SST_MOMENTUM`` record (old/refreshed operator,
relative nut change, ``qualified=0``) and one
``GLOBAL_NONLINEAR_COMMITTED_V13`` record (U, p_continuity, k, omega,
nut_closure, merit, converged, ``qualified=0``). The merit is the max of
the printed components (and an unprinted global term), a coupled step
that did not converge or an uncommitted SST step throws before any
commit, and the relative nut change is a ratio bounded by 1.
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

from scripts import audit_bfs_committed_v64 as committed
from scripts.audit_bfs_committed_v64 import audit


def stream():
    rows = []
    for i, u in ((1, "1"), (2, "0.5"), (3, "0.6")):
        rows.extend(
            [
                (
                    f"BFS_PHASE_V10 iteration={i} phase=COUPLED_LINEAR_END status=0 "
                    "iterations=40 true_relative=1e-12 actual_krylov=fgmres "
                    "actual_preconditioner=coupled_block_schur "
                    "resolved_schur=block_local"
                ),
                (
                    f"BFS_PHASE_V10 iteration={i} phase=SST_TRANSPORT_END committed=1 "
                    "converged=1 iterations=196 k_residual=1e-11 "
                    "omega_residual=2e-11 k_floor_events=0 omega_floor_events=0"
                ),
                (
                    f"POST_SST_MOMENTUM iteration={i} old_nut_operator=0.2 "
                    "refreshed_nut_operator=0.25 relative_nut_change=0.02 qualified=0"
                ),
                (
                    f"GLOBAL_NONLINEAR_COMMITTED_V13 iteration={i} U={u} "
                    f"p_continuity=0.1 k=1e-11 omega=1e-11 nut_closure=0 merit={u} "
                    "converged=0 qualified=0"
                ),
            ]
        )
    return "\n".join(rows) + "\n"


VALID = stream()


def mutate(old, new, count=1):
    assert old in VALID, old
    return VALID.replace(old, new, count)


class TestBfsCommittedV64Validation(unittest.TestCase):
    def assertRejected(self, log):
        with self.assertRaises(ValueError):
            audit(log)

    def test_nominal_producer_form(self):
        result = audit(VALID)
        self.assertEqual(result["count"], 3)
        self.assertEqual(result["momentum_increase_iterations"], [3])
        self.assertFalse(result["solver_qualified_last"])
        # Other log lines and the other exact phase records are fine.
        surrounded = (
            "setup\n"
            "BFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_BEGIN\n"
            "BFS_PHASE_V10 iteration=1 phase=SST_TRANSPORT_BEGIN budget=100 "
            "target=1e-06\n" + VALID + "done\n"
        )
        self.assertEqual(audit(surrounded), result)
        # Scientific producer formatting (persistent stream state) is fine.
        audit(mutate("U=1 ", "U=1.000000000000e+00 "))
        # A converged final state with converged SST is fine.
        audit(mutate("merit=0.6 converged=0", "merit=0.6 converged=1"))

    def test_marker_cited_or_malformed(self):
        cases = [
            "note: " + VALID,
            VALID + "echo GLOBAL_NONLINEAR_COMMITTED_V13 iteration=4 U=0.1\n",
            " " + VALID,
            mutate(
                "GLOBAL_NONLINEAR_COMMITTED_V13 iteration=1",
                "GLOBAL_NONLINEAR_COMMITTED_V13  iteration=1",
            ),
            mutate("U=1 p_continuity", "U=1\tp_continuity"),
            mutate("converged=0 qualified=0\n", "converged=0 qualified=0 \n"),
            mutate("converged=0 qualified=0", "converged=0 qualified=0 junk"),
            mutate("converged=0 qualified=0", "converged=0 qualified=0 extra=1"),
            # Duplicate fields must not resolve last-wins.
            mutate("U=1 ", "U=9 U=1 "),
            mutate("qualified=0", "qualified=1 qualified=0"),
            mutate("status=0 ", "status=1 status=0 "),
            # Field order is the producer order.
            mutate("U=1 p_continuity=0.1", "p_continuity=0.1 U=1"),
            mutate(
                "old_nut_operator=0.2 refreshed_nut_operator=0.25 "
                "relative_nut_change=0.02",
                "relative_nut_change=0.02 old_nut_operator=0.2 "
                "refreshed_nut_operator=0.25",
            ),
            # Truncated records (the pre-hardening fixture forms).
            mutate(" nut_closure=0", ""),
            mutate(
                " iterations=40 true_relative=1e-12 actual_krylov=fgmres "
                "actual_preconditioner=coupled_block_schur "
                "resolved_schur=block_local",
                " true_relative=1e-12",
            ),
            mutate(" committed=1 converged=1 iterations=196", " converged=1"),
            mutate(" k_floor_events=0 omega_floor_events=0", ""),
            mutate(" qualified=0", "", count=1),
            # Unknown / malformed phase records are not ignored.
            VALID + "BFS_PHASE_V10 iteration=1 phase=WHATEVER_BEGIN\n",
            VALID + "BFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_BEGIN junk=1\n",
            VALID + "note BFS_PHASE_V10 iteration=1 phase=COUPLED_LINEAR_BEGIN\n",
            VALID + "note POST_SST_MOMENTUM iteration=1\n",
        ]
        for log in cases:
            with self.subTest(log=log[:70]):
                self.assertRejected(log)

    def test_noncanonical_numbers(self):
        cases = [
            ("iteration=1 phase=COUPLED", "iteration=01 phase=COUPLED"),
            ("iteration=1 phase=COUPLED", "iteration=+1 phase=COUPLED"),
            ("iteration=1 phase=COUPLED", "iteration=1_0 phase=COUPLED"),
            ("iteration=1 phase=COUPLED", "iteration=1.0 phase=COUPLED"),
            ("iteration=1 phase=COUPLED", "iteration=0 phase=COUPLED"),
            ("iteration=1 phase=COUPLED", "iteration=99999999 phase=COUPLED"),
            ("U=1 ", "U=+1 "),
            ("U=1 ", "U=01 "),
            ("U=1 ", "U=1_0 "),
            ("U=1 ", "U=.5 "),
            ("U=1 ", "U=5. "),
            ("U=1 ", "U=1e5 "),
            ("U=1 ", "U=1E-05 "),
            ("U=1 ", "U=nan "),
            ("U=1 ", "U=inf "),
            ("U=1 ", "U=-0 "),
            ("U=1 ", "U=-1 "),
            ("U=1 ", "U=1e-999 "),
            ("U=1 ", "U=1e+999 "),
            ("true_relative=1e-12", "true_relative=-1e-12"),
            ("true_relative=1e-12", "true_relative=nan"),
            ("k_residual=1e-11", "k_residual=1e-999"),
            ("iterations=40", "iterations=040"),
            ("iterations=196", "iterations=-1"),
            ("k_floor_events=0", "k_floor_events=0.0"),
            ("relative_nut_change=0.02", "relative_nut_change=-0.02"),
            ("old_nut_operator=0.2", "old_nut_operator=-0.2"),
            ("converged=0 qualified=0", "converged=00 qualified=0"),
            ("actual_krylov=fgmres", "actual_krylov=unknown_krylov"),
            ("resolved_schur=block_local", "resolved_schur=whatever"),
        ]
        for old, new in cases:
            with self.subTest(new=new):
                self.assertRejected(mutate(old, new))

    def test_producer_relations(self):
        cases = [
            # Merit is a max: it cannot hide a printed component.
            ("merit=0.5", "merit=0.4"),
            ("nut_closure=0 merit=1", "nut_closure=0.9 merit=0.5"),
            (
                "p_continuity=0.1 k=1e-11 omega=1e-11 nut_closure=0 merit=0.5",
                "p_continuity=0.9 k=1e-11 omega=1e-11 nut_closure=0 merit=0.5",
            ),
            # A non-converged coupled step throws before any commit.
            ("status=0", "status=1"),
            ("status=0", "status=4"),
            # An uncommitted SST step throws before any commit.
            ("committed=1", "committed=0"),
            # Relative nut change is a ratio bounded by 1.
            ("relative_nut_change=0.02", "relative_nut_change=1.5"),
            # Global convergence requires converged, unfloored SST.
            ("converged=1 iterations=196", "converged=0 iterations=196"),
        ]
        for old, new in cases[:-1]:
            with self.subTest(new=new):
                self.assertRejected(mutate(old, new))
        # SST not converged alone is observed, not rejected...
        audit(mutate(*cases[-1]))
        # ...but not together with a converged committed row.
        log = mutate(*cases[-1]).replace(
            "merit=1 converged=0", "merit=1 converged=1", 1
        )
        self.assertRejected(log)
        log = mutate("k_floor_events=0", "k_floor_events=1").replace(
            "merit=1 converged=0", "merit=1 converged=1", 1
        )
        self.assertRejected(log)

    def test_sequence_and_matching(self):
        lines = VALID.splitlines()
        # POST_SST_MOMENTUM precedes the committed row it feeds.
        swapped = lines[:]
        swapped[2], swapped[3] = swapped[3], swapped[2]
        self.assertRejected("\n".join(swapped) + "\n")
        # Duplicate committed iteration.
        self.assertRejected(VALID + lines[3] + "\n")
        # Missing supporting record.
        self.assertRejected("\n".join(lines[:2] + lines[3:]) + "\n")
        # Extra supporting record.
        self.assertRejected(VALID + lines[0] + "\n")
        # Iteration mismatch across record kinds.
        self.assertRejected(
            mutate("POST_SST_MOMENTUM iteration=2", "POST_SST_MOMENTUM iteration=3")
        )
        # Committed rows out of order.
        reordered = lines[:]
        reordered[3], reordered[7] = reordered[7], reordered[3]
        self.assertRejected("\n".join(reordered) + "\n")

    def test_qualification_claims(self):
        claims = [
            "qualified=1\n",
            "qualified: true\n",
            '"qualified": true\n',
            "qualified_bfs=yes\n",
            "physical_qualified=01\n",
            "bfs_physically_converged=true\n",
            "solver_qualified_last = True\n",
        ]
        for claim in claims:
            with self.subTest(claim=claim.strip()):
                self.assertRejected(VALID + claim)
        self.assertRejected(
            mutate("converged=0 qualified=0", "converged=1 qualified=1")
        )
        # Explicit non-qualification stays accepted.
        audit(VALID + "qualified=false\n")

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
                    committed.main(["--log", str(log), "--output", str(output)]), 0
                )
            self.assertEqual(
                stdout.getvalue(),
                "V64_COMMITTED_DIAG count=3 rises=1 last_qualified=0\n",
            )
            self.assertEqual(json.loads(output.read_text())["count"], 3)
            before = log.read_text()
            with redirect_stderr(io.StringIO()):
                self.assertNotEqual(
                    committed.main(["--log", str(log), "--output", str(log)]), 0
                )
                hardlink = root / "hardlink.json"
                os.link(log, hardlink)
                self.assertNotEqual(
                    committed.main(["--log", str(log), "--output", str(hardlink)]),
                    0,
                )
                link = root / "link.log"
                os.symlink(log, link)
                self.assertNotEqual(
                    committed.main(["--log", str(link), "--output", str(output)]),
                    0,
                )
                out_link = root / "out.json"
                os.symlink(output, out_link)
                self.assertNotEqual(
                    committed.main(["--log", str(log), "--output", str(out_link)]),
                    0,
                )
                self.assertNotEqual(
                    committed.main(
                        ["--log", str(root / "absent.log"), "--output", str(output)]
                    ),
                    0,
                )
                bad = root / "bad.log"
                bad.write_bytes(b"\xff\xfe\n" + log.read_bytes())
                self.assertNotEqual(
                    committed.main(["--log", str(bad), "--output", str(output)]),
                    0,
                )
            self.assertEqual(log.read_text(), before)

    def test_main_fifo_log_rejected_without_blocking(self):
        with tempfile.TemporaryDirectory() as folder:
            fifo = Path(folder) / "evidence.fifo"
            os.mkfifo(fifo)
            completed = subprocess.run(
                [
                    sys.executable,
                    committed.__file__,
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
                mock.patch.object(committed.os, "replace", side_effect=OSError("boom")),
                redirect_stderr(io.StringIO()),
            ):
                self.assertNotEqual(
                    committed.main(["--log", str(log), "--output", str(output)]),
                    0,
                )
            self.assertEqual(output.read_text(), "previous\n")
            self.assertEqual(list(root.glob("*.partial")), [])


if __name__ == "__main__":
    unittest.main()
