"""Fail-closed validation for the V68 BFS flux-swap auditor.

Producer contract (``steady_incompressible_solver.h`` +
``bfs_sst_flux_swap_v68.h``): at iteration 23, retries 0/8/10 emit one
``BFS_SST_FLUX_SWAP_V68`` row, ``scientific<<setprecision(12)``, in a
fixed field order including ``beta`` (the same token as the retry's
``GLOBAL_SAME_OPERATOR_TRIAL_V65`` row, emitted after the probe),
``omega_worst_phys_signed`` / ``omega_worst_carrier_signed`` and
``worst_k_delta``. The linf/delta/worst/cell values obey the triangle
and worst-cell relations of the C++ oracle, the face identity gap is
at most 1e-9 and the source/diffusion gap at most 1e-8. ``audit``
additionally replays the full V65 campaign: 149 strictly parsed
trials, 22 accepted, identical decision lines in the baseline, and
the terminal state-only failure as the last line. Anything else --
truncated or reordered records, coerced numbers (``23.9``, ``1_0``,
underflow ``1e-999``), junk decision lines identical in both logs, a
qualification claim, symlinked or aliased evidence -- must fail
closed instead of being reinterpreted.
"""

import contextlib
import io
import json
import os
import signal
import tempfile
import unittest
from pathlib import Path

from scripts.audit_bfs_v68_flux_swap import audit, main, read_records


def sci(value):
    return f"{value:.12e}"


def probe_line(retry, beta):
    return (
        f"BFS_SST_FLUX_SWAP_V68 iteration=23 retry={retry:d} "
        f"beta={sci(beta)} face=3 "
        f"phi_carrier={sci(0.01)} phi_physical={sci(0.011)} "
        f"face_omega_owner={sci(0.001)} face_omega_neighbour={sci(-0.001)} "
        f"omega_phys_linf={sci(0.4)} omega_carrier_linf={sci(0.5)} "
        f"omega_effect_fraction={sci(-0.25)} omega_delta_linf={sci(0.1)} "
        "omega_worst_phys=5 omega_worst_carrier=6 omega_worst_delta=12 "
        f"omega_worst_phys_signed={sci(-0.4)} "
        f"omega_worst_carrier_signed={sci(0.3)} "
        f"omega_phys_cell0={sci(0.2)} omega_carrier_cell0={sci(0.25)} "
        f"omega_phys_cell12={sci(0.2)} omega_carrier_cell12={sci(0.1)} "
        f"k_phys_linf={sci(0.6)} k_carrier_linf={sci(0.65)} "
        f"k_delta_linf={sci(0.05)} worst_k_delta=7 "
        f"face_identity_gap={sci(1e-13)} source_diffusion_gap={sci(2e-14)} "
        "same_six_state=1 sole_phi_changed=1 committed=0 qualified=0"
    )


def trial_line(iteration, retry, beta, accepted):
    ratio = 0.99
    growth = 1.1 if accepted else 2.0
    joint = growth <= 1.2
    monotone = ratio <= 0.995
    return (
        f"GLOBAL_SAME_OPERATOR_TRIAL_V65 iteration={iteration:d} "
        f"retry={retry:d} beta={sci(beta)} "
        f"baseline={int(iteration == 1):d} "
        f"old_merit={sci(2.0)} trial_merit={sci(2.0 * ratio)} "
        f"ratio={sci(ratio)} largest_growth={sci(growth)} worst_block=5 "
        f"joint_ok={int(joint):d} monotone_ok={int(monotone):d} "
        f"accepted={int(accepted):d} "
        f"old_rc_gap={sci(1e-14)} trial_rc_gap={sci(1e-14)} "
        f"old_div_gap={sci(1e-15)} trial_div_gap={sci(1e-15)} "
        f"old_authoritative_phi_gap={sci(1e-3)} "
        f"trial_authoritative_phi_gap={sci(2e-3)} "
        "same_state_operator=1 qualified=0 committed=0"
    )


def nonlinear_line(retry):
    return (
        f"CFDX nonlinear iteration 23 rejected; retry={retry:d} "
        f"alpha_u={sci(0.5)} alpha_p={sci(0.5)} "
        "reason=V65 same-state physical merit rejected candidate"
    )


TERMINAL = (
    "CFDX production solver error: V65 state-only physical "
    "evaluation failed: candidate evaluation diverged"
)


def nominal_logs():
    """Producer-form campaign: 149 trials, 22 accepted, then failure."""
    experimental = []
    baseline = []
    for iteration in range(1, 23):
        line = trial_line(iteration, 0, 1.0, True)
        experimental.append(line)
        baseline.append(line)
    for retry in range(127):
        beta = 2.0 ** (-retry)
        if retry in (0, 8, 10):
            experimental.append(probe_line(retry, beta))
        line = trial_line(23, retry, beta, False)
        experimental.append(line)
        baseline.append(line)
        if retry < 126:
            experimental.append(nonlinear_line(retry + 1))
            baseline.append(nonlinear_line(retry + 1))
    experimental.append(TERMINAL)
    baseline.append(TERMINAL)
    return "\n".join(experimental) + "\n", "\n".join(baseline) + "\n"


def probes_text():
    return "\n".join(probe_line(r, 2.0 ** (-r)) for r in (0, 8, 10)) + "\n"


def mutate(text, old, new, count=1):
    assert old in text, old
    return text.replace(old, new, count)


class NominalTests(unittest.TestCase):
    def test_nominal_output(self):
        experimental, baseline = nominal_logs()
        report = audit(experimental, baseline)
        self.assertEqual(report["v65_trials"], 149)
        self.assertEqual(report["v65_accepted"], 22)
        self.assertFalse(report["physical_qualification"])
        self.assertEqual(
            [row["retry"] for row in report["flux_swap_probes"]], [0.0, 8.0, 10.0]
        )
        self.assertEqual(len(read_records(probes_text())), 3)

    def test_crlf_and_other_lines_tolerated(self):
        experimental, baseline = nominal_logs()
        text = "solver banner\n" + experimental.replace("\n", "\r\n")
        self.assertEqual(audit(text, baseline)["v65_trials"], 149)


class ParsingTests(unittest.TestCase):
    def reject_records(self, text):
        with self.assertRaises(ValueError):
            read_records(text)

    def test_malformed_records(self):
        text = probes_text()
        first = text.splitlines()[0]
        cases = {
            "missing beta": mutate(text, " beta=1.000000000000e+00", ""),
            "missing worst signed": mutate(
                text, " omega_worst_phys_signed=-4.000000000000e-01", ""
            ),
            "missing worst k": mutate(text, " worst_k_delta=7", ""),
            "unknown field": mutate(text, first, first + " extra=1"),
            "junk token": mutate(text, first, first + " junk"),
            "field order swapped": mutate(
                text,
                "phi_carrier=1.000000000000e-02 phi_physical=1.100000000000e-02",
                "phi_physical=1.100000000000e-02 phi_carrier=1.000000000000e-02",
            ),
            "marker cited": mutate(text, first, "note: " + first),
            "marker indented": mutate(text, first, " " + first),
            "trailing space": mutate(text, first, first + " "),
            "double space": mutate(
                text, "iteration=23 retry=0", "iteration=23  retry=0"
            ),
            "tab separator": mutate(
                text, "iteration=23 retry=0", "iteration=23\tretry=0"
            ),
            "marker suffix": mutate(text, first, first.replace("_V68 ", "_V68X ", 1)),
            "probes out of order": "\n".join(
                [probe_line(8, 2.0**-8), probe_line(0, 1.0), probe_line(10, 2.0**-10)]
            )
            + "\n",
        }
        for name, bad in cases.items():
            with self.subTest(name=name):
                self.reject_records(bad)

    def test_coercions(self):
        text = probes_text()
        cases = {
            "iteration fraction truncated": ("iteration=23", "iteration=23.9"),
            "retry fraction truncated": ("retry=8 beta", "retry=8.9 beta"),
            "face fraction truncated": ("face=3", "face=3.9"),
            "iteration leading zero": ("iteration=23", "iteration=023"),
            "iteration signed": ("iteration=23", "iteration=+23"),
            "retry unicode digit": ("retry=0 beta", "retry=٠ beta"),
            "beta flat": ("beta=1.000000000000e+00", "beta=1.0"),
            "beta signed": ("beta=1.000000000000e+00", "beta=+1.000000000000e+00"),
            "beta short mantissa": ("beta=1.000000000000e+00", "beta=1.0e+00"),
            "beta short exponent": ("beta=1.000000000000e+00", "beta=1.000000000000e0"),
            "beta non-normalized": (
                "beta=1.000000000000e+00",
                "beta=10.000000000000e-01",
            ),
            "beta underscore": ("beta=1.000000000000e+00", "beta=1_0"),
            "phi flat": ("phi_carrier=1.000000000000e-02", "phi_carrier=0.01"),
            "gap underflow": (
                "face_identity_gap=1.000000000000e-13",
                "face_identity_gap=1.000000000000e-999",
            ),
            "gap overflow": (
                "face_identity_gap=1.000000000000e-13",
                "face_identity_gap=1.000000000000e+999",
            ),
            "linf inf": ("omega_phys_linf=4.000000000000e-01", "omega_phys_linf=inf"),
            "linf negative zero": (
                "omega_phys_linf=4.000000000000e-01",
                "omega_phys_linf=-0.000000000000e+00",
            ),
            "worst leading zero": ("omega_worst_phys=5", "omega_worst_phys=05"),
            "worst signed": ("omega_worst_phys=5", "omega_worst_phys=+5"),
            "worst fraction": ("omega_worst_phys=5", "omega_worst_phys=5.0"),
            "flag leading zero": ("same_six_state=1", "same_six_state=01"),
            "flag float": ("same_six_state=1", "same_six_state=1.0"),
            "flag word": ("same_six_state=1", "same_six_state=true"),
            "flag two": ("same_six_state=1", "same_six_state=2"),
        }
        for name, (old, new) in cases.items():
            with self.subTest(name=name):
                self.reject_records(mutate(text, old, new))

    def test_text_type_and_nul(self):
        for bad in (None, b"log", 42):
            with (
                self.subTest(bad=type(bad).__name__),
                self.assertRaises((TypeError, ValueError)),
            ):
                read_records(bad)
        self.reject_records(probes_text() + "\x00\n")


class RelationTests(unittest.TestCase):
    def reject_records(self, text):
        with self.assertRaises(ValueError):
            read_records(text)

    def test_probe_relations(self):
        text = probes_text()
        cases = {
            "beta above one": (
                "beta=1.000000000000e+00 face",
                "beta=1.100000000000e+00 face",
            ),
            "beta zero": (
                "beta=1.000000000000e+00 face",
                "beta=0.000000000000e+00 face",
            ),
            "sole phi cleared": ("sole_phi_changed=1", "sole_phi_changed=0"),
            "same state cleared": ("same_six_state=1", "same_six_state=0"),
            "effect fraction forged within old tolerance": (
                "omega_effect_fraction=-2.500000000000e-01",
                "omega_effect_fraction=-2.499999000000e-01",
            ),
            "worst phys signed magnitude": (
                "omega_worst_phys_signed=-4.000000000000e-01",
                "omega_worst_phys_signed=-3.000000000000e-01",
            ),
            "worst carrier signed above linf": (
                "omega_worst_carrier_signed=3.000000000000e-01",
                "omega_worst_carrier_signed=6.000000000000e-01",
            ),
            "cell0 above linf": (
                "omega_phys_cell0=2.000000000000e-01",
                "omega_phys_cell0=9.000000000000e-01",
            ),
            "carrier cell12 above linf": (
                "omega_carrier_cell12=1.000000000000e-01",
                "omega_carrier_cell12=9.000000000000e-01",
            ),
            "worst delta cell mismatch": (
                "omega_phys_cell12=2.000000000000e-01",
                "omega_phys_cell12=1.500000000000e-01",
            ),
            "omega delta below triangle": (
                "omega_delta_linf=1.000000000000e-01",
                "omega_delta_linf=5.000000000000e-02",
            ),
            "omega delta above triangle": (
                "omega_delta_linf=1.000000000000e-01",
                "omega_delta_linf=2.000000000000e+00",
            ),
            "k delta negative": (
                "k_delta_linf=5.000000000000e-02",
                "k_delta_linf=-5.000000000000e-02",
            ),
            "k delta below triangle": (
                "k_delta_linf=5.000000000000e-02",
                "k_delta_linf=1.000000000000e-02",
            ),
            "k delta above triangle": (
                "k_delta_linf=5.000000000000e-02",
                "k_delta_linf=2.000000000000e+00",
            ),
            "face gap above producer bound": (
                "face_identity_gap=1.000000000000e-13",
                "face_identity_gap=2.000000000000e-09",
            ),
            "source gap above producer bound": (
                "source_diffusion_gap=2.000000000000e-14",
                "source_diffusion_gap=2.000000000000e-08",
            ),
        }
        for name, (old, new) in cases.items():
            with self.subTest(name=name):
                self.reject_records(mutate(text, old, new))


class AuditTests(unittest.TestCase):
    def reject(self, experimental, baseline):
        with self.assertRaises(ValueError):
            audit(experimental, baseline)

    def test_decision_lines_are_parsed_not_counted_by_substring(self):
        experimental, baseline = nominal_logs()
        # Junk trial lines, identical in both logs, with the accepted
        # count forged through the substring the old code counted.
        junk = []
        for index in range(149):
            junk.append(
                "GLOBAL_SAME_OPERATOR_TRIAL_V65 junk "
                + ("accepted=10" if index < 22 else "accepted=0")
            )
        forged = probes_text() + "\n".join(junk) + "\n" + TERMINAL + "\n"
        self.reject(forged, "\n".join(junk) + "\n")
        # A qualified trial identical in both logs is still fabricated.
        bad = mutate(
            experimental,
            "same_state_operator=1 qualified=0 committed=0",
            "same_state_operator=1 qualified=1 committed=0",
        )
        bad_base = mutate(
            baseline,
            "same_state_operator=1 qualified=0 committed=0",
            "same_state_operator=1 qualified=1 committed=0",
        )
        self.reject(bad, bad_base)
        # Trial relations: accepted contradicting the gates.
        flipped = mutate(experimental, "accepted=1", "accepted=0")
        flipped_base = mutate(baseline, "accepted=1", "accepted=0")
        self.reject(flipped, flipped_base)

    def test_sequence_and_beta_tie(self):
        experimental, baseline = nominal_logs()
        lines = experimental.splitlines()
        probe_index = next(
            i for i, line in enumerate(lines) if line.startswith("BFS_SST_FLUX")
        )
        probe_after_trial = lines[:]
        probe_after_trial[probe_index], probe_after_trial[probe_index + 1] = (
            probe_after_trial[probe_index + 1],
            probe_after_trial[probe_index],
        )
        self.reject("\n".join(probe_after_trial) + "\n", baseline)
        # Probe beta must be the trial beta token of the same retry.
        bad_beta = mutate(
            experimental,
            "retry=8 beta=3.906250000000e-03 face",
            "retry=8 beta=3.906250000001e-03 face",
        )
        self.reject(bad_beta, baseline)
        # A skipped retry in the trial sequence.
        trial_index = next(
            i
            for i, line in enumerate(lines)
            if "iteration=23 retry=1 " in line
            and line.startswith("GLOBAL_SAME_OPERATOR")
        )
        skipped = lines[:trial_index] + lines[trial_index + 1 :]
        skipped_base = [
            line
            for line in baseline.splitlines()
            if not (
                "iteration=23 retry=1 " in line
                and line.startswith("GLOBAL_SAME_OPERATOR")
            )
        ]
        self.reject("\n".join(skipped) + "\n", "\n".join(skipped_base) + "\n")

    def test_nonlinear_lines_and_terminal(self):
        experimental, baseline = nominal_logs()
        cases = {
            "nonlinear junk identical": (
                mutate(
                    experimental,
                    nonlinear_line(1),
                    "CFDX nonlinear iteration junk",
                ),
                mutate(baseline, nonlinear_line(1), "CFDX nonlinear iteration junk"),
            ),
            "terminal quoted": (
                mutate(experimental, TERMINAL, "note: " + TERMINAL),
                baseline,
            ),
            "terminal not last": (experimental + "trailing note\n", baseline),
            "terminal duplicated": (experimental + TERMINAL + "\n", baseline),
            "terminal without inner error": (
                mutate(
                    experimental,
                    TERMINAL,
                    "CFDX production solver error: V65 state-only "
                    "physical evaluation failed",
                ),
                baseline,
            ),
            "baseline carries probes": (experimental, probes_text() + baseline),
        }
        for name, (exp, base) in cases.items():
            with self.subTest(name=name):
                self.reject(exp, base)

    def test_claims(self):
        experimental, baseline = nominal_logs()
        for claim in (
            "qualified=1",
            "physical_qualification: true",
            "solver_qualified=yes",
            "qualified = 1.0",
            '"qualified": true',
        ):
            with self.subTest(claim=claim):
                self.reject(experimental + claim + "\n", baseline)
        # A genuine unrelated commit row elsewhere is not a V68 claim,
        # but it may not follow the terminal line.
        text = mutate(
            experimental, TERMINAL, "OTHER_ROW committed=1 qualified=0\n" + TERMINAL
        )
        self.assertEqual(audit(text, baseline)["v65_trials"], 149)

    def test_audit_text_types(self):
        experimental, baseline = nominal_logs()
        for bad in (None, b"log", 42):
            with (
                self.subTest(bad=type(bad).__name__),
                self.assertRaises((TypeError, ValueError)),
            ):
                audit(bad, baseline)
            with self.assertRaises((TypeError, ValueError)):
                audit(experimental, bad)


class MainTests(unittest.TestCase):
    def run_main(self, argv):
        stdout = io.StringIO()
        stderr = io.StringIO()
        with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
            code = main(argv)
        return code, stdout.getvalue(), stderr.getvalue()

    def test_main_nominal_and_errors(self):
        experimental, baseline = nominal_logs()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            log = root / "v68.log"
            base = root / "v67.log"
            log.write_text(experimental, encoding="utf-8")
            base.write_text(baseline, encoding="utf-8")
            out = root / "nested" / "report.json"
            code, stdout, _ = self.run_main(
                ["--log", str(log), "--baseline", str(base), "--output", str(out)]
            )
            self.assertEqual(code, 0)
            self.assertIn("V68_SST_FLUX_SWAP_EVIDENCE_PASS", stdout)
            report = json.loads(out.read_text(encoding="utf-8"))
            self.assertEqual(report["v65_trials"], 149)

            for alias in (log, base):
                before = alias.read_bytes()
                code, _, stderr = self.run_main(
                    [
                        "--log",
                        str(log),
                        "--baseline",
                        str(base),
                        "--output",
                        str(alias),
                    ]
                )
                self.assertEqual(code, 3)
                self.assertNotIn("Traceback", stderr)
                self.assertEqual(alias.read_bytes(), before)

            link = root / "link.log"
            link.symlink_to(log)
            code, _, _ = self.run_main(
                ["--log", str(link), "--baseline", str(base), "--output", str(out)]
            )
            self.assertEqual(code, 3)

            out_link = root / "out-link.json"
            out_link.symlink_to(out)
            code, _, _ = self.run_main(
                [
                    "--log",
                    str(log),
                    "--baseline",
                    str(base),
                    "--output",
                    str(out_link),
                ]
            )
            self.assertEqual(code, 3)

            hard = root / "hard.json"
            os.link(log, hard)
            code, _, _ = self.run_main(
                ["--log", str(log), "--baseline", str(base), "--output", str(hard)]
            )
            self.assertEqual(code, 3)

            code, _, stderr = self.run_main(
                [
                    "--log",
                    str(root / "absent.log"),
                    "--baseline",
                    str(base),
                    "--output",
                    str(out),
                ]
            )
            self.assertEqual(code, 3)
            self.assertNotIn("Traceback", stderr)

            bad = root / "bad.log"
            bad.write_bytes(b"\xff\xfe not utf-8")
            code, _, stderr = self.run_main(
                ["--log", str(bad), "--baseline", str(base), "--output", str(out)]
            )
            self.assertEqual(code, 3)
            self.assertNotIn("Traceback", stderr)

            code, _, _ = self.run_main(
                ["--log", str(root), "--baseline", str(base), "--output", str(out)]
            )
            self.assertEqual(code, 3)

    def test_main_fifo_does_not_block(self):
        _, baseline = nominal_logs()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fifo = root / "run.fifo"
            os.mkfifo(fifo)
            base = root / "v67.log"
            base.write_text(baseline, encoding="utf-8")

            def handler(signum, frame):
                raise TimeoutError("main blocked on FIFO")

            previous = signal.signal(signal.SIGALRM, handler)
            signal.alarm(5)
            try:
                code, _, _ = self.run_main(
                    [
                        "--log",
                        str(fifo),
                        "--baseline",
                        str(base),
                        "--output",
                        str(root / "out.json"),
                    ]
                )
            finally:
                signal.alarm(0)
                signal.signal(signal.SIGALRM, previous)
            self.assertEqual(code, 3)


if __name__ == "__main__":
    unittest.main()
