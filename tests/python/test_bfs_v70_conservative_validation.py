"""Fail-closed validation for the V70 BFS conservative-projection auditor.

Producer contract (``steady_incompressible_solver.h`` +
``bfs_sst_rc_conservative_v70.h``): V70 requires V69; at iteration 23,
retry 8, after the two V69 cycle rows and before that retry's V65
trial row, it runs at most three projection cycles. Each cycle tries
fractions 1, 1/2, ..., 1/128: a failed attempt emits one
``BFS_SST_RC_PRESSURE_REJECT_V70`` row, a projected attempt emits a
``BFS_SST_RC_PRESSURE_PROBE_V70`` row then a
``BFS_SST_RC_CONSERVATIVE_V70`` cycle row sharing the V69/V65
``beta`` token. A cycle is selected only when the true post-SST mass
strictly improves, the next cycle starts exactly there, and the run
terminates by a ``certified_private=1`` row (only after a
candidate-eligible cycle), an exhausted cycle, three selected cycles,
or one ``closed=0 reason=...`` row. Exactly one transaction row then
proves the live state unchanged. The baseline is the V69 log:
identical V65/V68/V69/committed/incompressible/nonlinear/terminal
evidence and no V70 row. Anything else -- duplicated/extra/reordered
fields, coerced numbers, incoherent mass/gate/eligibility values,
junk historical lines identical in both logs, a qualification claim,
symlinked or aliased evidence -- must fail closed.
"""

import contextlib
import io
import json
import os
import tempfile
import unittest
from pathlib import Path

from scripts.audit_bfs_v70_conservative import check_v70_evidence, main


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


def picard_line(retry, beta, cycle):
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


def trial_line(iteration, retry, beta, accepted):
    ratio = 0.99
    growth = 1.1 if accepted else 2.0
    return (
        f"GLOBAL_SAME_OPERATOR_TRIAL_V65 iteration={iteration:d} "
        f"retry={retry:d} beta={sci(beta)} "
        f"baseline={int(iteration == 1):d} "
        f"old_merit={sci(2.0)} trial_merit={sci(2.0 * ratio)} "
        f"ratio={sci(ratio)} largest_growth={sci(growth)} worst_block=5 "
        f"joint_ok={int(growth <= 1.2):d} monotone_ok=1 "
        f"accepted={int(accepted):d} "
        f"old_rc_gap={sci(1e-14)} trial_rc_gap={sci(1e-14)} "
        f"old_div_gap={sci(1e-15)} trial_div_gap={sci(1e-15)} "
        f"old_authoritative_phi_gap={sci(1e-3)} "
        f"trial_authoritative_phi_gap={sci(2e-3)} "
        "same_state_operator=1 qualified=0 committed=0"
    )


def committed_line(iteration):
    return (
        f"GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration={iteration:d} "
        f"merit={sci(1.98)} ratio={sci(0.99)} "
        f"baseline={int(iteration == 1):d} physical_converged=0 qualified=0"
    )


def incompressible_line(iteration):
    return (
        f"INCOMPRESSIBLE_ITER iter={iteration:d} "
        "momentum_residual_rhs_relative=0.5 "
        "momentum_residual_reference_relative=0.5 momentum_residual_raw=0.25 "
        "momentum_rhs_scale=2 momentum_residual_reference=0.5 "
        "momentum_active_component_residual_max=0.25 "
        "momentum_rhs_scale_components=(2,2,2) "
        "momentum_rhs_relative_components=(0.125,0.125,0.125) "
        "continuity_normalized=0.01 velocity_change_inf=0.001 "
        "pressure_change_inf=0.002 alpha_u=0.7 alpha_p=0.3 "
        "pressure_linear_iterations=10 pressure_relative_residual=1e-06 "
        "momentum_linear_iterations=0 flux_velocity_mismatch_linf=1e-09 "
        "worst_momentum_cell=5 worst_momentum_patch=-1 high_order_fraction=0 "
        "full_order_eligible=0"
    )


def nonlinear_line(retry):
    return (
        f"CFDX nonlinear iteration 23 rejected; retry={retry:d} "
        f"alpha_u={sci(0.5)} alpha_p={sci(0.5)} "
        "reason=V65 same-state physical merit rejected candidate"
    )


BETA8 = 2.0**-8


def pressure_probe_line(cycle=1, fraction=1.0, before=0.01, frozen=1e-13):
    return (
        f"BFS_SST_RC_PRESSURE_PROBE_V70 iteration=23 retry=8 cycle={cycle:d} "
        f"fraction={sci(fraction)} frozen_mass_before={sci(before)} "
        f"frozen_mass_after={sci(frozen)} pressure_delta={sci(1.0)} "
        f"frozen_full={int(fraction == 1.0):d} committed=0 qualified=0"
    )


def conservative_line(
    cycle=1,
    fraction=1.0,
    before=0.01,
    frozen=1e-13,
    true=0.005,
    merit=0.9,
    growth=1.0,
):
    joint = growth <= 1.2
    monotone = merit <= 0.995
    eligible = joint and monotone and true <= 1e-10
    return (
        f"BFS_SST_RC_CONSERVATIVE_V70 iteration=23 retry=8 beta={sci(BETA8)} "
        f"cycle={cycle:d} fraction={sci(fraction)} mass_before={sci(before)} "
        f"mass_frozen_after={sci(frozen)} mass_true_after_sst={sci(true)} "
        f"mass_boundary_net={sci(0.0)} pressure_delta={sci(1.0)} "
        f"face_delta={sci(0.1)} merit_ratio={sci(merit)} "
        f"worst_growth={sci(growth)} worst_block=3 "
        f"joint_ok={int(joint):d} monotone_ok={int(monotone):d} "
        f"candidate_eligible={int(eligible):d} "
        "private_trial=1 committed=0 qualified=0"
    )


CERTIFIED = (
    "BFS_SST_RC_CONSERVATIVE_V70 iteration=23 certified_private=1 "
    "native_full_reassembly_required=1 private_trial=1 committed=0 qualified=0"
)
TRANSACTION = (
    "BFS_SST_RC_TRANSACTION_V70 iteration=23 retry=8 "
    "U_p_phi_k_omega_nut_unchanged=1 full_outer_rollback_available=1 "
    "committed=0 qualified=0"
)
TERMINAL = (
    "CFDX production solver error: V65 state-only physical "
    "evaluation failed: candidate evaluation diverged"
)


def v70_rows():
    return [
        pressure_probe_line(1, 1.0, 0.01, 1e-13),
        conservative_line(1, 1.0, 0.01, 1e-13, 0.005),
        pressure_probe_line(2, 1.0, 0.005, 1e-13),
        conservative_line(2, 1.0, 0.005, 1e-13, 5e-11),
        CERTIFIED,
        TRANSACTION,
    ]


def nominal_logs(rows=None):
    """Producer-form campaign; baseline is the V69 log (no V70 rows)."""
    if rows is None:
        rows = v70_rows()
    experimental, baseline = [], []
    for iteration in range(1, 23):
        for line in (
            trial_line(iteration, 0, 1.0, True),
            committed_line(iteration),
            incompressible_line(iteration),
        ):
            experimental.append(line)
            baseline.append(line)
    for retry in range(127):
        beta = 2.0 ** (-retry)
        if retry in (0, 8, 10):
            for line in (
                probe_line(retry, beta),
                picard_line(retry, beta, 1),
                picard_line(retry, beta, 2),
            ):
                experimental.append(line)
                baseline.append(line)
            if retry == 8:
                experimental.extend(rows)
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
        result = check_v70_evidence(experimental, baseline)
        self.assertEqual(result["status"], "forensic_only_not_qualified")
        self.assertEqual(result["v70_projection_cycles"], 2)
        self.assertEqual(result["v70_rejection_rows"], 0)
        self.assertEqual(len(result["v70_projection_rows"]), 2)
        self.assertEqual(
            result["historical_counts"],
            {
                "GLOBAL_SAME_OPERATOR_TRIAL_V65": 149,
                "GLOBAL_SAME_OPERATOR_COMMITTED_V65": 22,
                "BFS_SST_RC_PICARD_V69": 6,
                "INCOMPRESSIBLE_ITER": 22,
            },
        )
        self.assertFalse(result["real_v70_commit"])
        self.assertFalse(result["physical_bfs_converged"])

    def test_partial_then_certified_and_reject_rows(self):
        rows = [
            (
                "BFS_SST_RC_PRESSURE_REJECT_V70 iteration=23 retry=8 cycle=1 "
                f"fraction={sci(1.0)} reason=V70 singular pressure projection "
                "committed=0 qualified=0"
            ),
            pressure_probe_line(1, 0.5, 0.01, 0.005),
            conservative_line(1, 0.5, 0.01, 0.005, 0.005),
            pressure_probe_line(2, 1.0, 0.005, 1e-13),
            conservative_line(2, 1.0, 0.005, 1e-13, 5e-11),
            CERTIFIED,
            TRANSACTION,
        ]
        experimental, baseline = nominal_logs(rows)
        result = check_v70_evidence(experimental, baseline)
        self.assertEqual(result["v70_projection_cycles"], 2)
        self.assertEqual(result["v70_rejection_rows"], 1)

    def test_closed_row_termination(self):
        rows = [
            (
                "BFS_SST_RC_CONSERVATIVE_V70 iteration=23 retry=8 closed=0 "
                "reason=V70 private candidate unavailable "
                "private_trial=1 committed=0 qualified=0"
            ),
            TRANSACTION,
        ]
        experimental, baseline = nominal_logs(rows)
        result = check_v70_evidence(experimental, baseline)
        self.assertEqual(result["v70_projection_cycles"], 0)
        self.assertEqual(result["v70_rejection_rows"], 1)

    def test_exhausted_and_three_cycle_terminations(self):
        rows = [
            "BFS_SST_RC_PRESSURE_REJECT_V70 iteration=23 retry=8 cycle=1 "
            f"fraction={sci(2.0**-halve)} reason=V70 projection failed "
            "committed=0 qualified=0"
            for halve in range(8)
        ] + [TRANSACTION]
        experimental, baseline = nominal_logs(rows)
        result = check_v70_evidence(experimental, baseline)
        self.assertEqual(result["v70_projection_cycles"], 0)
        self.assertEqual(result["v70_rejection_rows"], 8)
        rows = []
        before = 0.01
        for cycle in (1, 2, 3):
            true = before / 2
            rows += [
                pressure_probe_line(cycle, 1.0, before, 1e-13),
                conservative_line(cycle, 1.0, before, 1e-13, true),
            ]
            before = true
        experimental, baseline = nominal_logs(rows + [TRANSACTION])
        result = check_v70_evidence(experimental, baseline)
        self.assertEqual(result["v70_projection_cycles"], 3)

    def test_crlf_and_other_lines_tolerated(self):
        experimental, baseline = nominal_logs()
        text = "solver banner\n" + experimental.replace("\n", "\r\n")
        self.assertEqual(check_v70_evidence(text, baseline)["v70_projection_cycles"], 2)


class ForgeryTests(unittest.TestCase):
    def assert_forged(self, experimental, baseline=None):
        if baseline is None:
            _, baseline = nominal_logs()
        with self.assertRaises(ValueError):
            check_v70_evidence(experimental, baseline)

    def test_cycle_forgeries(self):
        experimental, baseline = nominal_logs()
        first = conservative_line(1, 1.0, 0.01, 1e-13, 0.005)
        cases = {
            "duplicate committed last-wins": mutate(
                experimental,
                "private_trial=1 committed=0",
                "private_trial=1 committed=1 committed=0",
            ),
            "extra field": mutate(experimental, first, first + " extra=1"),
            "junk token": mutate(experimental, first, first + " junk"),
            "beta mismatch": mutate(
                experimental, f"beta={sci(BETA8)} cycle=1", f"beta={sci(0.5)} cycle=1"
            ),
            "beta coerced": mutate(
                experimental, f"beta={sci(BETA8)} cycle=1", "beta=0.00390625 cycle=1"
            ),
            "fraction not dyadic": mutate(
                experimental, first, conservative_line(1, 0.3, 0.01, 0.005, 0.005)
            ),
            "fraction underflow": mutate(
                experimental,
                f"fraction={sci(1.0)} mass_before",
                "fraction=1.000000000000e-999 mass_before",
            ),
            "negative mass": mutate(
                experimental,
                f"mass_true_after_sst={sci(0.005)}",
                f"mass_true_after_sst={sci(-0.005)}",
            ),
            "boundary above cell bound": mutate(
                experimental,
                f"mass_boundary_net={sci(0.0)}",
                f"mass_boundary_net={sci(10.0)}",
            ),
            "eligible without mass closure": mutate(
                experimental,
                first,
                first.replace("candidate_eligible=0", "candidate_eligible=1"),
            ),
            "eligible despite gate failure": mutate(
                experimental,
                conservative_line(2, 1.0, 0.005, 1e-13, 5e-11),
                conservative_line(2, 1.0, 0.005, 1e-13, 5e-11, merit=2.0).replace(
                    "candidate_eligible=0", "candidate_eligible=1"
                ),
            ),
            "joint flag incoherent": mutate(
                experimental, first, first.replace("joint_ok=1", "joint_ok=0")
            ),
            "worst block out of range": mutate(
                experimental, "worst_block=3", "worst_block=6"
            ),
            "chain break": mutate(
                experimental,
                pressure_probe_line(2, 1.0, 0.005, 1e-13)
                + "\n"
                + conservative_line(2, 1.0, 0.005, 1e-13, 5e-11),
                pressure_probe_line(2, 1.0, 0.004, 1e-13)
                + "\n"
                + conservative_line(2, 1.0, 0.004, 1e-13, 5e-11),
            ),
            "probe mismatch": mutate(
                experimental,
                pressure_probe_line(1, 1.0, 0.01, 1e-13),
                pressure_probe_line(1, 1.0, 0.01, 2e-13),
            ),
            "probe missing": mutate(
                experimental, pressure_probe_line(1, 1.0, 0.01, 1e-13) + "\n", ""
            ),
            "certified missing": mutate(experimental, CERTIFIED + "\n", ""),
            "certified duplicated": mutate(
                experimental, CERTIFIED, CERTIFIED + "\n" + CERTIFIED
            ),
            "transaction missing": mutate(experimental, TRANSACTION + "\n", ""),
            "transaction duplicated": mutate(
                experimental, TRANSACTION, TRANSACTION + "\n" + TRANSACTION
            ),
            "transaction claiming commit": mutate(
                experimental,
                TRANSACTION,
                TRANSACTION.replace("committed=0", "committed=1"),
            ),
            "quoted marker": mutate(experimental, first, '"' + first + '"'),
            "v70 after trial": mutate(
                experimental,
                "\n".join(v70_rows()) + "\n" + trial_line(23, 8, BETA8, False),
                trial_line(23, 8, BETA8, False) + "\n" + "\n".join(v70_rows()),
            ),
        }
        for name, forged in cases.items():
            with self.subTest(name=name):
                self.assert_forged(forged, baseline)

    def test_campaign_forgeries(self):
        experimental, baseline = nominal_logs()
        cases = {
            "baseline carries v70": (experimental, baseline + TRANSACTION + "\n"),
            "v69 altered vs baseline": (
                mutate(
                    experimental,
                    f"omega_phys_after={sci(0.1)}",
                    f"omega_phys_after={sci(0.2)}",
                ),
                baseline,
            ),
            "committed junk identical in both": (
                mutate(
                    experimental,
                    TERMINAL,
                    "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=23\n" + TERMINAL,
                ),
                mutate(
                    baseline,
                    TERMINAL,
                    "GLOBAL_SAME_OPERATOR_COMMITTED_V65 iteration=23\n" + TERMINAL,
                ),
            ),
            "incompressible junk identical in both": (
                mutate(
                    experimental,
                    TERMINAL,
                    "INCOMPRESSIBLE_ITER iter=3 junk=1\n" + TERMINAL,
                ),
                mutate(
                    baseline, TERMINAL, "INCOMPRESSIBLE_ITER iter=3 junk=1\n" + TERMINAL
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
            log, base, out = root / "v70.log", root / "v69.log", root / "audit.json"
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
            self.assertEqual(json.loads(out.read_text())["v70_projection_cycles"], 2)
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
