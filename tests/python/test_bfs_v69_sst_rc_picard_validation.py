"""Fail-closed validation for the V69 BFS SST/RC Picard auditor.

Producer contract (``steady_incompressible_solver.h`` +
``bfs_sst_flux_picard_v69.h``): at iteration 23, retries 0/8/10 emit
one ``BFS_SST_FLUX_SWAP_V68`` row then two ``BFS_SST_RC_PICARD_V69``
cycle rows (or one ``closed=0 reason=...`` rejection), all before the
retry's ``GLOBAL_SAME_OPERATOR_TRIAL_V65`` row and sharing its
``beta`` token; cycle 2 starts exactly where cycle 1 ended, ratios
and the V65 counterfactual flags obey the producer gates. ``audit``
replays the full V65 campaign (149 trials, 22 accepted) against the
V68 baseline log, which must carry no V69 row. Anything else --
duplicated/extra/reordered fields, coerced numbers, incoherent
ratios/flags, a rejection claiming a commit, junk decision lines
identical in both logs, a qualification claim, symlinked or aliased
evidence -- must fail closed instead of being reinterpreted.
"""

import contextlib
import io
import json
import os
import tempfile
import unittest
from pathlib import Path

from scripts.audit_bfs_v69_sst_rc_picard import audit, main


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


def cycle_line(retry, beta, cycle):
    if cycle == 1:
        omega, merit, cont = (0.5, 0.1), (2.0, 1.0), (0.2, 0.18)
    else:
        omega, merit, cont = (0.1, 0.05), (1.0, 0.8), (0.18, 0.17)
    return (
        f"BFS_SST_RC_PICARD_V69 iteration=23 retry={retry:d} "
        f"beta={sci(beta)} cycle={cycle:d} "
        f"omega_phys_before={sci(omega[0])} omega_phys_after={sci(omega[1])} "
        f"omega_ratio={sci(omega[1] / omega[0])} k_phys_after={sci(0.01)} "
        f"merit_before={sci(merit[0])} merit_after={sci(merit[1])} "
        f"merit_ratio={sci(merit[1] / merit[0])} "
        f"continuity_before={sci(cont[0])} continuity_after={sci(cont[1])} "
        f"rc_phi_change_linf={sci(0.03)} nut_change_linf={sci(0.01)} "
        f"rc_closed=1 v65_merit_ratio={sci(0.5)} v65_worst_growth={sci(0.6)} "
        "v65_worst_block=5 v65_joint_ok=1 v65_monotone_ok=1 v65_would_pass=1 "
        "private_transport=1 committed=0 qualified=0"
    )


def rejected_line(retry):
    return (
        f"BFS_SST_RC_PICARD_V69 iteration=23 retry={retry:d} closed=0 "
        "reason=V69 private SST transport failed convergence or bounds "
        "private_transport=1 committed=0 qualified=0"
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


def nominal_logs(rejected_retry=None):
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
            probe = probe_line(retry, beta)
            experimental.append(probe)
            baseline.append(probe)
            if retry == rejected_retry:
                experimental.append(rejected_line(retry))
            else:
                experimental.append(cycle_line(retry, beta, 1))
                experimental.append(cycle_line(retry, beta, 2))
        line = trial_line(23, retry, beta, False)
        experimental.append(line)
        baseline.append(line)
        if retry < 126:
            experimental.append(nonlinear_line(retry + 1))
            baseline.append(nonlinear_line(retry + 1))
    experimental.append(TERMINAL)
    baseline.append(TERMINAL)
    return "\n".join(experimental) + "\n", "\n".join(baseline) + "\n"


def mutate(text, old, new, count=1):
    assert old in text, old
    return text.replace(old, new, count)


class NominalTests(unittest.TestCase):
    def test_nominal_output(self):
        experimental, baseline = nominal_logs()
        report = audit(experimental, baseline, require_complete=True)
        self.assertTrue(report["private_cycle_evidence_complete"])
        self.assertEqual(len(report["probe_records"]), 6)
        counts = report["historical_counts"]
        self.assertEqual(counts["GLOBAL_SAME_OPERATOR_TRIAL_V65"], 149)
        self.assertEqual(report["historical_counts"]["BFS_SST_FLUX_SWAP_V68"], 3)
        self.assertFalse(report["qualified"])
        self.assertFalse(report["physical_bfs_converged"])

    def test_rejected_probe_is_incomplete_not_credited(self):
        experimental, baseline = nominal_logs(rejected_retry=8)
        report = audit(experimental, baseline)
        self.assertFalse(report["private_cycle_evidence_complete"])
        self.assertEqual(len(report["probe_records"]), 4)
        self.assertEqual(len(report["rejected_probes"]), 1)
        with self.assertRaises(ValueError):
            audit(experimental, baseline, require_complete=True)

    def test_crlf_and_other_lines_tolerated(self):
        experimental, baseline = nominal_logs()
        text = "solver banner\n" + experimental.replace("\n", "\r\n")
        self.assertTrue(audit(text, baseline)["private_cycle_evidence_complete"])


class ForgeryTests(unittest.TestCase):
    def assert_forged(self, experimental, baseline=None):
        if baseline is None:
            _, baseline = nominal_logs()
        with self.assertRaises(ValueError):
            audit(experimental, baseline, require_complete=True)

    def test_cycle_forgeries(self):
        experimental, baseline = nominal_logs()
        first = cycle_line(0, 1.0, 1)
        cases = {
            "duplicate committed last-wins": mutate(
                experimental,
                "private_transport=1 committed=0",
                "private_transport=1 committed=1 committed=0",
            ),
            "extra field": mutate(experimental, first, first + " extra=1"),
            "junk token": mutate(experimental, first, first + " junk"),
            "beta inf": mutate(
                experimental, f"beta={sci(1.0)} cycle=1", "beta=inf cycle=1"
            ),
            "beta negative": mutate(
                experimental, f"beta={sci(1.0)} cycle=1", f"beta={sci(-0.5)} cycle=1"
            ),
            "beta mismatch": mutate(
                experimental, f"beta={sci(1.0)} cycle=1", f"beta={sci(0.5)} cycle=1"
            ),
            "underflow": mutate(
                experimental,
                f"omega_phys_after={sci(0.1)}",
                "omega_phys_after=1.000000000000e-999",
            ),
            "coerced decimal": mutate(
                experimental, f"omega_phys_after={sci(0.1)}", "omega_phys_after=.1"
            ),
            "ratio incoherent": mutate(
                experimental, f"omega_ratio={sci(0.2)}", f"omega_ratio={sci(99.0)}"
            ),
            "merit ratio incoherent": mutate(
                experimental, f"merit_ratio={sci(0.5)}", f"merit_ratio={sci(0.9)}"
            ),
            "flags vs thresholds": mutate(
                experimental,
                f"v65_worst_growth={sci(0.6)}",
                f"v65_worst_growth={sci(99.0)}",
            ),
            "would_pass incoherent": mutate(
                experimental, "v65_would_pass=1", "v65_would_pass=0"
            ),
            "rc not closed": mutate(experimental, "rc_closed=1", "rc_closed=0"),
            "retry out of scope": mutate(
                experimental, first, first.replace("retry=0", "retry=999")
            ),
            "iteration substring": mutate(
                experimental, first, first.replace("iteration=23", "iteration=230")
            ),
            "cycle coercion": mutate(
                experimental, first, first.replace("cycle=1", "cycle=01")
            ),
            "worst block out of range": mutate(
                experimental, "v65_worst_block=5", "v65_worst_block=6"
            ),
            "chain break": mutate(
                experimental,
                cycle_line(0, 1.0, 2),
                cycle_line(0, 1.0, 2)
                .replace(
                    f"omega_phys_before={sci(0.1)}", f"omega_phys_before={sci(0.2)}"
                )
                .replace(f"omega_ratio={sci(0.5)}", f"omega_ratio={sci(0.25)}"),
            ),
            "quoted marker": mutate(experimental, first, '"' + first + '"'),
            "missing cycle": mutate(experimental, first + "\n", ""),
            "duplicated cycle": mutate(experimental, first, first + "\n" + first),
            "cycles swapped": mutate(
                experimental,
                first + "\n" + cycle_line(0, 1.0, 2),
                cycle_line(0, 1.0, 2) + "\n" + first,
            ),
            "cycle before v68 probe": mutate(
                experimental,
                probe_line(0, 1.0) + "\n" + first,
                first + "\n" + probe_line(0, 1.0),
            ),
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.assert_forged(forged, baseline)

    def test_rejected_forgeries(self):
        experimental, baseline = nominal_logs(rejected_retry=8)
        line = rejected_line(8)
        cases = {
            "rejection claiming commit": mutate(
                experimental, line, line.replace("committed=0", "committed=1")
            ),
            "rejection claiming qualification": mutate(
                experimental, line, line.replace("qualified=0", "qualified=1")
            ),
            "rejection empty reason": mutate(
                experimental,
                line,
                "BFS_SST_RC_PICARD_V69 iteration=23 retry=8 closed=0 "
                "reason= private_transport=1 committed=0 qualified=0",
            ),
            "rejection plus cycles": mutate(
                experimental, line, line + "\n" + cycle_line(8, 2.0**-8, 1)
            ),
        }
        for name, forged in cases.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                audit(forged, baseline)

    def test_campaign_forgeries(self):
        experimental, baseline = nominal_logs()
        cases = {
            "baseline carries v69": (
                experimental,
                baseline + cycle_line(0, 1.0, 1) + "\n",
            ),
            "v68 altered vs baseline": (
                mutate(
                    experimental, f"phi_carrier={sci(0.01)}", f"phi_carrier={sci(0.02)}"
                ),
                baseline,
            ),
            "v65 decision altered": (
                mutate(
                    experimental,
                    f"largest_growth={sci(2.0)}",
                    f"largest_growth={sci(1.1)}",
                ),
                baseline,
            ),
            "junk trial identical in both": (
                mutate(
                    experimental,
                    TERMINAL,
                    "GLOBAL_SAME_OPERATOR_TRIAL_V65 iteration=23 retry=0\n" + TERMINAL,
                ),
                mutate(
                    baseline,
                    TERMINAL,
                    "GLOBAL_SAME_OPERATOR_TRIAL_V65 iteration=23 retry=0\n" + TERMINAL,
                ),
            ),
            "terminal missing": (experimental.replace(TERMINAL + "\n", ""), baseline),
            "terminal not last": (experimental + "solver banner\n", baseline),
            "qualification claim": (
                experimental.replace(TERMINAL, "qualified=1\n" + TERMINAL),
                baseline,
            ),
            "claim in baseline": (
                experimental,
                baseline.replace(TERMINAL, "qualified: yes\n" + TERMINAL),
            ),
        }
        for name, (exp, base) in cases.items():
            with self.subTest(name=name):
                self.assert_forged(exp, base)


class CliTests(unittest.TestCase):
    def test_main_roundtrip_and_failures(self):
        experimental, baseline = nominal_logs()
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            log = root / "v69.log"
            base = root / "v68.log"
            out = root / "audit.json"
            log.write_text(experimental)
            base.write_text(baseline)
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(
                    main(
                        [
                            "--log",
                            str(log),
                            "--baseline",
                            str(base),
                            "--output",
                            str(out),
                        ]
                    ),
                    0,
                )
            recorded = json.loads(out.read_text())
            self.assertTrue(recorded["private_cycle_evidence_complete"])
            # Output aliasing the evidence is refused, nothing overwritten.
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(
                    main(
                        [
                            "--log",
                            str(log),
                            "--baseline",
                            str(base),
                            "--output",
                            str(log),
                        ]
                    ),
                    3,
                )
            self.assertEqual(log.read_text(), experimental)
            # Symlinked log and symlinked output are refused.
            link = root / "link.log"
            link.symlink_to(log)
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(
                    main(
                        [
                            "--log",
                            str(link),
                            "--baseline",
                            str(base),
                            "--output",
                            str(out),
                        ]
                    ),
                    3,
                )
            out_link = root / "out-link.json"
            out_link.symlink_to(out)
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(
                    main(
                        [
                            "--log",
                            str(log),
                            "--baseline",
                            str(base),
                            "--output",
                            str(out_link),
                        ]
                    ),
                    3,
                )
            # Hardlink alias of the baseline is refused.
            hard = root / "hard.json"
            os.link(base, hard)
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(
                    main(
                        [
                            "--log",
                            str(log),
                            "--baseline",
                            str(base),
                            "--output",
                            str(hard),
                        ]
                    ),
                    3,
                )
            self.assertEqual(base.read_text(), baseline)
            # Missing log: return 3, no traceback, no output written.
            missing_out = root / "missing.json"
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(
                    main(
                        [
                            "--log",
                            str(root / "absent.log"),
                            "--baseline",
                            str(base),
                            "--output",
                            str(missing_out),
                        ]
                    ),
                    3,
                )
            self.assertFalse(missing_out.exists())


if __name__ == "__main__":
    unittest.main()
