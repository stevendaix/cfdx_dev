"""Fail-closed validation for the V58 branch audit.

The nominal fixture follows the exact producer form in
``steady_incompressible_solver.h``: per iteration, components 0, 1, 2 in
order, each group line (``roundoff_limited`` before ``flux_crossings``,
doubles in scientific notation with 12 decimals) immediately followed by
its top face lines sorted by |right-left| descending.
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
import audit_v58_branches as audit
from audit_v58_branches import parse_lines

GROUP = (
    "FPHYS_BRANCH_V58 iteration={iteration} component={component} faces=634 "
    "ambiguous=1 effective_kinks=1 unresolved=0 inert=0 roundoff_limited=0 "
    "flux_crossings=1 sided=4.000000000000e-01 halving=1.000000000000e-07 "
    "certifiable=0 native_rc_reclosure_at_offsets=0 physical_qualified=0 "
    "committed=0"
)
FACE = (
    "FPHYS_BRANCH_FACE_V58 iteration={iteration} component={component} "
    "face={face} owner={owner} neighbour={neighbour} "
    "phi=0.000000000000e+00 dphi=1.000000000000e+00 "
    "right={right} left={left} sided={sided} halving=0.000000000000e+00 "
    "kink={kink} unresolved=0 native_rc_reclosure_at_offsets=0 "
    "physical_qualified=0 committed=0"
)


def block(iteration=1, component=0):
    lines = [GROUP.format(iteration=iteration, component=component)]
    faces = (
        (0, "2.000000000000e+00", "5.000000000000e+00", "6.000000000000e-01", 1),
        (1, "1.000000000000e+00", "1.000000000000e+00", "0.000000000000e+00", 0),
        (2, "1.000000000000e+00", "1.000000000000e+00", "0.000000000000e+00", 0),
    )
    for face, right, left, sided, kink in faces:
        lines.append(
            FACE.format(
                iteration=iteration,
                component=component,
                face=face,
                owner=face,
                neighbour=face + 1,
                right=right,
                left=left,
                sided=sided,
                kink=kink,
            )
        )
    return lines


def sample(iterations=(1,)):
    lines = []
    for iteration in iterations:
        for component in range(3):
            lines += block(iteration, component)
    return lines


def mutate(lines, index, old, new):
    lines = list(lines)
    assert old in lines[index], lines[index]
    lines[index] = lines[index].replace(old, new, 1)
    return lines


class TestV58BranchesValidation(unittest.TestCase):
    def assertRejected(self, lines):
        with self.assertRaises(ValueError):
            parse_lines(lines)

    def test_nominal_producer_form(self):
        self.assertEqual(
            parse_lines(sample()),
            {
                "status": "BLOCKED_GLOBAL_JV_NOT_AUDITED",
                "iterations": [1],
                "audited_components": 3,
                "effective_kinks": 3,
                "unresolved": 0,
                "global_newton_qualified": False,
                "native_rc_reclosure_at_offsets": False,
            },
        )
        result = parse_lines(sample((2, 5)))
        self.assertEqual(result["iterations"], [2, 5])
        self.assertEqual(result["audited_components"], 6)

    def test_marker_cited_or_malformed(self):
        cases = [
            ["quoted: " + sample()[0]] + sample()[1:],
            mutate(sample(), 0, "FPHYS_BRANCH_V58 ", "FPHYS_BRANCH_V58  "),
            mutate(sample(), 0, " committed=0", " committed=0 junk"),
            mutate(sample(), 0, " committed=0", " committed=0 unknown=1"),
            mutate(
                sample(),
                0,
                "sided=4.000000000000e-01",
                "sided=9.000000000000e+00 sided=4.000000000000e-01",
            ),
            mutate(
                sample(),
                0,
                "roundoff_limited=0 flux_crossings=1",
                "flux_crossings=1 roundoff_limited=0",
            ),
            mutate(sample(), 0, " flux_crossings=1", ""),
            mutate(sample(), 1, " kink=1", " kink=1 kink=0"),
        ]
        for lines in cases:
            with self.subTest(line=lines[0][:60]):
                self.assertRejected(lines)

    def test_sequence(self):
        shuffled_components = block(1, 1) + block(1, 0) + block(1, 2)
        face_before_group = sample()
        face_before_group.insert(0, face_before_group.pop(1))
        orphan_detail = sample() + [block(99, 0)[1]]
        decreasing = sample((5,)) + sample((2,))
        interleaved = block(1, 0)[:1] + block(1, 1) + block(1, 0)[1:] + block(1, 2)
        for lines in (
            shuffled_components,
            face_before_group,
            orphan_detail,
            decreasing,
            interleaved,
            sample()[:-1],
            sample() + block(1, 0),
        ):
            with self.subTest(first=lines[0][:60]):
                self.assertRejected(lines)

    def test_identity_and_topology(self):
        cases = [
            mutate(sample(), 0, "iteration=1", "iteration=0"),
            mutate(sample(), 4, "faces=634", "faces=635"),
            mutate(sample(), 1, "face=0", "face=634"),
            mutate(sample(), 2, "face=1", "face=0"),
            mutate(sample(), 1, "neighbour=1", "neighbour=-2"),
            mutate(sample(), 1, "neighbour=1", "neighbour=0"),
            mutate(sample(), 1, "owner=0", "owner=-1"),
        ]
        for lines in cases:
            with self.subTest(line=lines[0][:60]):
                self.assertRejected(lines)

    def test_noncanonical_numbers(self):
        cases = [
            (0, "faces=634", "faces=0634"),
            (0, "faces=634", "faces=+634"),
            (0, "faces=634", "faces=6_34"),
            (0, "faces=634", "faces=٦٣٤"),
            (0, "component=0", "component=00"),
            (0, "sided=4.000000000000e-01", "sided=0.4"),
            (0, "sided=4.000000000000e-01", "sided=+4.000000000000e-01"),
            (0, "sided=4.000000000000e-01", "sided=4.00000000000e-01"),
            (0, "sided=4.000000000000e-01", "sided=4.000000000000e-1"),
            (0, "sided=4.000000000000e-01", "sided=1.000000000000e-999"),
            (0, "sided=4.000000000000e-01", "sided=-4.000000000000e-01"),
            (0, "halving=1.000000000000e-07", "halving=1_0.000000000000e-08"),
            (0, "certifiable=0", "certifiable=00"),
            (1, "phi=0.000000000000e+00", "phi=0"),
            (1, "right=2.000000000000e+00", "right=2.000000000000e+000"),
            (0, "sided=4.000000000000e-01", "sided=-0.000000000000e+00"),
            (0, "sided=4.000000000000e-01", "sided=0.400000000000e+00"),
            (0, "halving=1.000000000000e-07", "halving=1.000000000000e-00"),
            (1, "sided=6.000000000000e-01", "sided=nan"),
            (1, "sided=6.000000000000e-01", "sided=inf"),
        ]
        for index, old, new in cases:
            with self.subTest(new=new):
                self.assertRejected(mutate(sample(), index, old, new))

    def test_count_relations(self):
        cases = [
            # ambiguous faces are inert plus ambiguous kink/unresolved ones.
            (0, "ambiguous=1", "ambiguous=3"),
            (0, "inert=0", "inert=2"),
            # kink and unresolved are disjoint per face.
            (0, "effective_kinks=1 unresolved=0", "effective_kinks=400 unresolved=400"),
            # roundoff-limited faces are neither kink nor unresolved.
            (0, "roundoff_limited=0", "roundoff_limited=634"),
            (0, "flux_crossings=1", "flux_crossings=635"),
            (0, "ambiguous=1", "ambiguous=635"),
        ]
        for index, old, new in cases:
            with self.subTest(new=new):
                self.assertRejected(mutate(sample(), index, old, new))

    def test_certifiable_is_an_equivalence(self):
        # All producer conditions hold but the flag denies certification.
        lines = sample()
        for index in (0, 4, 8):
            lines = mutate(lines, index, "effective_kinks=1", "effective_kinks=0")
            lines = mutate(
                lines, index, "sided=4.000000000000e-01", "sided=1.000000000000e-03"
            )
        for index in (1, 5, 9):
            lines = mutate(lines, index, "kink=1", "kink=0")
        self.assertRejected(lines)
        # And the converse direction stays rejected.
        self.assertRejected(mutate(sample(), 0, "certifiable=0", "certifiable=1"))

    def test_global_sided_bound(self):
        # sqrt(sum (r-l)^2) / sqrt(sum r^2+l^2) <= sqrt(2) by construction.
        self.assertRejected(
            mutate(
                sample(),
                0,
                "sided=4.000000000000e-01",
                "sided=2.000000000000e+00",
            )
        )

    def test_face_evidence_relations(self):
        cases = [
            # sided must equal |right-left| / max(|right|, |left|, 1e-12).
            (1, "sided=6.000000000000e-01", "sided=1.000000000000e-01"),
            (1, "halving=0.000000000000e+00", "halving=-1.000000000000e-03"),
            (1, "kink=1", "kink=2"),
            (1, "unresolved=0", "unresolved=-1"),
            # A kink needs sided above the 1e-2 producer threshold.
            (2, "kink=0", "kink=1"),
            # An unresolved face needs halving above the threshold.
            (2, "unresolved=0", "unresolved=1"),
            # Kink and unresolved are disjoint.
            (
                1,
                "halving=0.000000000000e+00 kink=1 unresolved=0",
                "halving=6.000000000000e-01 kink=1 unresolved=1",
            ),
        ]
        for index, old, new in cases:
            with self.subTest(new=new):
                self.assertRejected(mutate(sample(), index, old, new))
        # Detail kink flags cannot exceed the group counter: two
        # kink-consistent detail faces against effective_kinks=1.
        lines = mutate(
            sample(),
            2,
            "right=1.000000000000e+00 left=1.000000000000e+00 "
            "sided=0.000000000000e+00 halving=0.000000000000e+00 kink=0",
            "right=2.000000000000e+00 left=5.000000000000e+00 "
            "sided=6.000000000000e-01 halving=0.000000000000e+00 kink=1",
        )
        self.assertRejected(lines)
        # Top faces are sorted by |right-left| descending.
        lines = sample()
        lines[1], lines[2] = lines[2], lines[1]
        self.assertRejected(lines)

    def test_small_mesh_detail_is_exhaustive(self):
        # With faces <= 3 the detail lists every face, so the flag sums
        # must reproduce the group counters exactly.
        lines = []
        for component in range(3):
            group = GROUP.format(iteration=1, component=component)
            group = group.replace("faces=634", "faces=2")
            group = group.replace("effective_kinks=1", "effective_kinks=2")
            lines.append(group)
            lines += block(1, component)[1:3]
        self.assertRejected(lines)

    def test_input_types_and_line_cap(self):
        for bad in (None, b"lines", [123], "FPHYS_BRANCH_V58 x", ["x" * 70000]):
            with (
                self.subTest(bad=type(bad).__name__),
                self.assertRaises((TypeError, ValueError)),
            ):
                parse_lines(bad)

    def test_main_nominal_and_output_protection(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            log = root / "evidence.log"
            log.write_text("\n".join(sample()) + "\n")
            output = root / "report.json"
            stdout = io.StringIO()
            with redirect_stdout(stdout):
                self.assertEqual(
                    audit.main(["--log", str(log), "--json", str(output)]), 0
                )
            self.assertEqual(stdout.getvalue(), output.read_text())
            self.assertEqual(
                json.loads(output.read_text())["status"],
                "BLOCKED_GLOBAL_JV_NOT_AUDITED",
            )
            before = log.read_text()
            with redirect_stderr(io.StringIO()):
                self.assertNotEqual(
                    audit.main(["--log", str(log), "--json", str(log)]), 0
                )
                hardlink = root / "hardlink.json"
                os.link(log, hardlink)
                self.assertNotEqual(
                    audit.main(["--log", str(log), "--json", str(hardlink)]), 0
                )
                link = root / "link.log"
                os.symlink(log, link)
                self.assertNotEqual(audit.main(["--log", str(link)]), 0)
                out_link = root / "out.json"
                os.symlink(output, out_link)
                self.assertNotEqual(
                    audit.main(["--log", str(log), "--json", str(out_link)]), 0
                )
                self.assertNotEqual(audit.main(["--log", str(root / "absent.log")]), 0)
                bad = root / "bad.log"
                bad.write_bytes(b"\xff\xfe\n" + log.read_bytes())
                self.assertNotEqual(audit.main(["--log", str(bad)]), 0)
            self.assertEqual(log.read_text(), before)

    def test_main_fifo_log_rejected_without_blocking(self):
        with tempfile.TemporaryDirectory() as folder:
            fifo = Path(folder) / "evidence.fifo"
            os.mkfifo(fifo)
            completed = subprocess.run(
                [sys.executable, audit.__file__, "--log", str(fifo)],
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
            log.write_text("\n".join(sample()) + "\n")
            output = root / "report.json"
            output.write_text("previous\n")
            with (
                mock.patch.object(audit.os, "replace", side_effect=OSError("boom")),
                redirect_stderr(io.StringIO()),
            ):
                self.assertNotEqual(
                    audit.main(["--log", str(log), "--json", str(output)]), 0
                )
            self.assertEqual(output.read_text(), "previous\n")
            self.assertEqual(list(root.glob("*.partial")), [])


if __name__ == "__main__":
    unittest.main()
