import json
import os
import signal
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import bfs_outer_fields_v43 as v43

FIELDS = [
    "Ux_four",
    "Uy_four",
    "Uz_four",
    "p_gauge_four",
    "phi_four",
    "k_four",
    "omega_four",
    "nut_four",
]


def specimen(cycle=True, start=1, last=16):
    """Producer-shaped log: V43 line precedes the V13 line of its iteration."""
    lines = []
    for k in range(start, last + 1):
        if k >= start + 4:
            four = "1e-06" if cycle else "0.1"
            count = k - start - 3 if cycle else 0
            row = [f"OUTER_FIELD_PERIOD_V43 iteration={k}"]
            row += [f"{name}={four}" for name in FIELDS]
            row += [
                f"max_four={four}",
                "max_previous=0.5",
                "worst_channel=0",
                "worst_index=2",
                f"same_phase_count={count}",
                f"period_four_candidate={int(count >= 8)}",
                "physical_qualified=0",
            ]
            lines.append(" ".join(row))
        merit = 1.0 / k
        lines.append(
            f"GLOBAL_NONLINEAR_COMMITTED_V13 iteration={k} "
            f"U={merit / 2:.9e} p_continuity={merit / 3:.9e} k={merit / 4:.9e} "
            f"omega={merit / 5:.9e} nut_closure={merit / 6:.9e} "
            f"merit={merit:.9e} converged=0 qualified=0"
        )
    return "\n".join(lines) + "\n"


def mutate(text, old, new, count=1):
    assert old in text, old
    return text.replace(old, new, count)


class TestProducerForm(unittest.TestCase):
    def test_nominal_producer_order(self):
        result = v43.audit(specimen(), True)
        self.assertTrue(result["field_period_four_candidate"])
        self.assertEqual(result["committed_states"], 16)
        self.assertEqual(result["first_iteration"], 1)

    def test_borderline_printed_threshold_accepts_producer_count(self):
        # True max_four may sit just above 1e-3 while printing as 0.001;
        # the producer then resets the counter. That log is genuine.
        text = specimen(cycle=False)
        text = text.replace("=0.1", "=0.001").replace(
            "max_four=0.001", "max_four=0.001"
        )
        result = v43.audit(text)
        self.assertFalse(result["field_period_four_candidate"])

    def test_rejected_mutations(self):
        base = specimen()
        noncycle = specimen(cycle=False)
        cases = {
            # V13 record form
            "v13 missing component": mutate(base, " nut_closure=", " nut_closur="),
            "v13 extra key": mutate(base, " qualified=0", " extra=1 qualified=0"),
            "v13 reordered": mutate(base, "iteration=1 U=", "U=1e-09 iteration=1 U="),
            "v13 junk token": mutate(base, " qualified=0", " junk qualified=0"),
            "v13 duplicate": mutate(base, " qualified=0", " merit=1 qualified=0"),
            "v13 converged two": mutate(base, "converged=0", "converged=2"),
            "v13 converged word": mutate(base, "converged=0", "converged=true"),
            "v13 qualified": mutate(base, "qualified=0", "qualified=1"),
            "v13 merit hides component": mutate(
                base, "U=5.000000000e-01", "U=2.000000000e+00"
            ),
            "v13 merit underflow": mutate(
                base, "merit=1.000000000e+00", "merit=1e-999"
            ),
            "v13 merit negative zero": mutate(
                base, "merit=1.000000000e+00", "merit=-0.0"
            ),
            "v13 merit underscore": mutate(base, "merit=1.000000000e+00", "merit=1_0"),
            "v13 iteration padded": mutate(base, "iteration=1 ", "iteration=01 "),
            "v13 iteration signed": mutate(base, "iteration=1 ", "iteration=+1 "),
            "v13 iteration underscore": mutate(base, "iteration=10 ", "iteration=1_0 "),
            "head truncated": specimen(start=2, last=17),
            # V43 record form
            "v43 extra key": mutate(
                base, " physical_qualified=0", " extra=1 physical_qualified=0"
            ),
            "v43 junk token": mutate(
                base, " physical_qualified=0", " junk physical_qualified=0"
            ),
            "v43 duplicate": mutate(
                base, " physical_qualified=0", " max_four=1e-06 physical_qualified=0"
            ),
            "v43 missing field": mutate(base, " nut_four=1e-06", ""),
            "v43 reordered": mutate(
                base, "Ux_four=1e-06 Uy_four=1e-06", "Uy_four=1e-06 Ux_four=1e-06"
            ),
            "v43 candidate two": noncycle.replace(
                "period_four_candidate=0", "period_four_candidate=2"
            ),
            "v43 candidate word": noncycle.replace(
                "period_four_candidate=0", "period_four_candidate=true"
            ),
            "v43 physical qualified padded": mutate(
                base, "physical_qualified=0", "physical_qualified=00"
            ),
            "v43 worst channel high": mutate(
                base, "worst_channel=0", "worst_channel=8"
            ),
            "v43 worst channel negative": mutate(
                base, "worst_channel=0", "worst_channel=-1"
            ),
            "v43 worst index negative": mutate(base, "worst_index=2", "worst_index=-1"),
            "v43 worst index beyond cells": mutate(
                base, "worst_index=2", "worst_index=500000"
            ),
            "v43 worst not at max": mutate(
                mutate(base, "Ux_four=1e-06", "Ux_four=1e-07"),
                "worst_channel=0",
                "worst_channel=0",
            ),
            "v43 zero max nonzero worst index": base.replace("=1e-06", "=0").replace(
                "worst_index=2", "worst_index=2"
            ),
            "v43 previous above two": mutate(
                base, "max_previous=0.5", "max_previous=2.5"
            ),
            "v43 channel above two": base.replace("=1e-06", "=2.5"),
            "v43 underflow credited": base.replace("1e-06", "1e-999"),
            "v43 negative zero": mutate(base, "Ux_four=1e-06", "Ux_four=-0.0"),
            "v43 underscore float": mutate(base, "Ux_four=1e-06", "Ux_four=1_0e-06"),
            "v43 count padded": mutate(
                base, "same_phase_count=1", "same_phase_count=01"
            ),
            "v43 iteration padded": mutate(
                base,
                "OUTER_FIELD_PERIOD_V43 iteration=5",
                "OUTER_FIELD_PERIOD_V43 iteration=05",
            ),
            "indented duplicate v43": base + " " + base.splitlines()[8] + "\n",
            "prose marker": base + "note OUTER_FIELD_PERIOD_V43 iteration=99\n",
            "crlf": base.replace("\n", "\r\n"),
            "nul": base + "\x00\n",
            "double space": mutate(base, "iteration=5 Ux_four", "iteration=5  Ux_four"),
        }
        for name, text in cases.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                v43.audit(text)

    def test_worst_index_face_channel_bound(self):
        # Channel 4 is face-sized (up to 3,000,000 faces); 500,000 is legal.
        text = mutate(specimen(), "worst_channel=0", "worst_channel=4")
        text = mutate(text, "worst_index=2", "worst_index=2999999")
        self.assertTrue(v43.audit(text, True)["field_period_four_candidate"])
        text = mutate(text, "worst_index=2999999", "worst_index=3000000")
        with self.assertRaises(ValueError):
            v43.audit(text)

    def test_argument_types(self):
        for bad in (None, b"text", 3.5):
            with self.subTest(bad=type(bad).__name__), self.assertRaises(ValueError):
                v43.audit(bad)
        for bad_flag in ("yes", 1, None):
            with self.subTest(flag=repr(bad_flag)), self.assertRaises(ValueError):
                v43.audit(specimen(), bad_flag)


class TestCli(unittest.TestCase):
    def run_main(self, argv):
        return v43.main(argv)

    def test_cli_nominal_and_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            log = root / "run.log"
            log.write_text(specimen())
            out = root / "out.json"
            self.assertEqual(
                self.run_main(
                    ["--log", str(log), "--output", str(out), "--require-field-cycle"]
                ),
                0,
            )
            data = json.loads(out.read_text())
            self.assertTrue(data["field_period_four_candidate"])
            before = log.read_text()
            for argv in (
                ["--log", str(log), "--log", str(log), "--output", str(out)],
                ["--lo", str(log), "--output", str(out)],
                ["--log", str(log), "--output", str(log)],
                ["--log", str(root / "missing.log"), "--output", str(out)],
                ["--log", str(log), "--output", str(out), "--require-field-cycle=x"],
            ):
                with self.subTest(argv=argv):
                    self.assertEqual(self.run_main(argv), 2)
            self.assertEqual(log.read_text(), before)
            # Output symlink and log symlink are refused, target untouched.
            target = root / "target.json"
            target.write_text("keep")
            link = root / "link.json"
            link.symlink_to(target)
            self.assertEqual(
                self.run_main(["--log", str(log), "--output", str(link)]), 2
            )
            self.assertEqual(target.read_text(), "keep")
            log_link = root / "log-link.log"
            log_link.symlink_to(log)
            self.assertEqual(
                self.run_main(["--log", str(log_link), "--output", str(out)]), 2
            )
            # Hardlink alias of the log as output is refused.
            alias = root / "alias.log"
            os.link(log, alias)
            self.assertEqual(
                self.run_main(["--log", str(log), "--output", str(alias)]), 2
            )
            self.assertEqual(log.read_text(), before)

    def test_cli_fifo_and_huge_log_bounded(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fifo = root / "run.fifo"
            os.mkfifo(fifo)
            out = root / "out.json"

            def handler(signum, frame):
                raise TimeoutError("FIFO probe blocked")

            previous = signal.signal(signal.SIGALRM, handler)
            signal.setitimer(signal.ITIMER_REAL, 5)
            try:
                self.assertEqual(
                    self.run_main(["--log", str(fifo), "--output", str(out)]), 2
                )
            finally:
                signal.setitimer(signal.ITIMER_REAL, 0)
                signal.signal(signal.SIGALRM, previous)
            huge = root / "huge.log"
            with huge.open("wb") as stream:
                stream.seek(64 * 1024 * 1024)
                stream.write(b"x")
            self.assertEqual(
                self.run_main(["--log", str(huge), "--output", str(out)]), 2
            )


if __name__ == "__main__":
    unittest.main()
