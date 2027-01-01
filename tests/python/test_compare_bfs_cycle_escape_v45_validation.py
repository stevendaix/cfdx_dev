"""Fail-closed validation for the V45 cycle-escape comparison.

Fixture is producer-coherent: exact V40 fingerprint, V43 field samples from
iteration 5 before the same-iteration V13 commit, candidate only at
iteration 12, then at iteration 13 the V44 trigger + predictor, the V45
escape event, the field sample and the commit, in producer order. The V13
merit may exceed every printed component (it also maxes the unprinted
momentum global relative residual).
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from compare_bfs_cycle_escape_v45 import compare, main

FP = (
    "COUPLED_MATRIX_FINGERPRINT_V40 A=0123456789abcdef b=fedcba9876543210 "
    "x0=0011223344556677 rows=608 nnz=7080 fnv64_not_sha256=1 "
    "physical_converged=0\n"
)
TRIGGER = (
    "COUPLED_PERIOD4_FULL_V44 iteration=13 retry=0 k_omega_averaged=1 "
    "nut_recomputed=1 strain_recomputed=1 pressure_gauge_preserved=1 "
    "committed=0 physical_qualified=0\n"
    "COUPLED_PERIOD4_PREDICTOR_V43 iteration=13 retry=0 mean_phases=4 "
    "predicted_accepted=0 true_residual_must_be_reassembled=1 "
    "final_flux_rederived_by_coupled=1\n"
)
EVENT = (
    "COUPLED_PHASE_ESCAPE_V45 iteration=13 retry=0 triggered=1 "
    "remaining=2 beta=0.5 linear_candidate_certified=1 "
    "updated_linear_solution_certified=0 physical_qualified=0\n"
)
EVENT2 = (
    "COUPLED_PHASE_ESCAPE_V45 iteration=14 retry=0 triggered=0 remaining=1 "
    "beta=0.5 linear_candidate_certified=1 updated_linear_solution_certified=0 "
    "physical_qualified=0\n"
)
LAST = 16


def commit(i: int, merit: float) -> str:
    return (
        f"GLOBAL_NONLINEAR_COMMITTED_V13 iteration={i} U={merit} "
        f"p_continuity=0.00001 k=1e-12 omega=1e-13 nut_closure=0 "
        f"merit={merit} converged=0 qualified=0\n"
    )


def sample(n: int) -> str:
    if n <= 12:
        count, candidate, four, previous = n - 4, int(n == 12), "0.0005", "0.01"
    else:
        count, candidate, four, previous = 0, 0, "0.01", "0.02"
    return (
        f"OUTER_FIELD_PERIOD_V43 iteration={n} Ux_four={four} Uy_four=0.0001 "
        f"Uz_four=0 p_gauge_four=0.0001 phi_four=0.0001 k_four=0.0001 "
        f"omega_four=0.0001 nut_four=0.0001 max_four={four} "
        f"max_previous={previous} worst_channel=0 worst_index=3 "
        f"same_phase_count={count} period_four_candidate={candidate} "
        f"physical_qualified=0\n"
    )


def log(changed: bool = False) -> str:
    text = FP
    for i in range(1, LAST + 1):
        if changed and i == 13:
            text += TRIGGER + EVENT
        if changed and i == 14:
            text += EVENT2
        if i >= 5:
            text += sample(i)
        merit = round(0.20 - 0.01 * i + (0.002 if changed and i >= 13 else 0.0), 3)
        text += commit(i, merit)
    return text + f"Converged NO Iterations {LAST}\n"


BASE = log()
TRIAL = log(True)


def run(baseline=BASE, trial=TRIAL, beta=0.5, steps=2, **kwargs):
    return compare(baseline, trial, requested_beta=beta, steps=steps, **kwargs)


class TestProducerCoherent(unittest.TestCase):
    def test_coherent_logs_accepted(self):
        out = run()
        self.assertEqual(out["first_trigger"], 13)
        self.assertEqual(out["window_events"], 2)
        self.assertFalse(out["physical_converged"])

    def test_merit_above_printed_components_accepted(self):
        # Producer merit also maxes unprinted momentum.global_relative.
        base = BASE.replace("merit=0.18", "merit=0.19")
        trial = TRIAL.replace("merit=0.18", "merit=0.19")
        self.assertEqual(run(base, trial)["first_trigger"], 13)

    def test_printed_beta_rounding_accepted(self):
        trial = TRIAL.replace("beta=0.5", "beta=0.123457")
        self.assertEqual(run(trial=trial, beta=0.1234567)["first_trigger"], 13)

    def test_retry_attempt_accepted(self):
        retry = TRIGGER.replace("retry=0", "retry=1") + EVENT.replace(
            "retry=0", "retry=1"
        ).replace("beta=0.5", "beta=0.25")
        trial = TRIAL.replace(EVENT, EVENT + retry)
        self.assertEqual(run(trial=trial)["window_events"], 3)

    def test_baseline_v44_control_at_trigger_accepted(self):
        base = BASE.replace(sample(13), TRIGGER + sample(13))
        self.assertEqual(run(baseline=base)["first_trigger"], 13)


class TestForgedEvidence(unittest.TestCase):
    def assert_rejected(self, **kwargs):
        with self.assertRaises(ValueError):
            run(**kwargs)

    def test_event_form_forgeries(self):
        cases = [
            TRIAL.replace(
                "physical_qualified=0\n", "physical_qualified=0 extra=1\n", 1
            ),
            TRIAL.replace(" retry=0", "", 1),
            TRIAL.replace("iteration=13 retry=0", "retry=0 iteration=13", 1),
            TRIAL.replace("triggered=0", "triggered=2"),
            TRIAL.replace("triggered=1", "triggered=01"),
            TRIAL.replace("beta=0.5", "beta=+0.5", 1),
            TRIAL.replace("beta=0.5", "beta=0.5_0", 1),
            TRIAL.replace("beta=0.5", "beta=nan", 1),
            TRIAL.replace("remaining=2", "remaining=02"),
            TRIAL.replace(
                "iteration=13 retry=0 triggered", "iteration=013 retry=0 triggered"
            ),
            TRIAL.replace("COUPLED_PHASE_ESCAPE_V45 ", "COUPLED_PHASE_ESCAPE_V45  ", 1),
            TRIAL.replace(EVENT, "note " + EVENT),
            TRIAL.replace(EVENT, EVENT.replace("beta=0.5", "beta=0.6")),
            TRIAL.replace(EVENT2, EVENT2.replace("beta=0.5", "beta=0.6")),
        ]
        for text in cases:
            with self.subTest(text=text[:80]):
                self.assert_rejected(trial=text)

    def test_event_position_and_coverage_forgeries(self):
        late = EVENT2.replace("iteration=14", "iteration=17")
        cases = [
            TRIAL.replace(EVENT, "") + EVENT,  # after summary
            EVENT + TRIAL,  # before fingerprint
            TRIAL.replace(EVENT, EVENT + EVENT),  # duplicate attempt
            TRIAL.replace(EVENT2, ""),  # missing window iteration
            TRIAL.replace(EVENT, EVENT.replace("retry=0", "retry=1")),  # no retry 0
            TRIAL.replace(sample(13), sample(13) + EVENT).replace(
                TRIGGER + EVENT, TRIGGER
            ),  # event after its field sample
            TRIAL.replace(TRIGGER + EVENT, EVENT + TRIGGER),  # before predictor
        ]
        for text in cases:
            with self.subTest(text=text[:80]):
                self.assert_rejected(trial=text)
        with self.assertRaises(ValueError):
            run(trial=TRIAL + late, steps=5)

    def test_baseline_and_retrigger_forgeries(self):
        # V45 damping already in the baseline.
        self.assert_rejected(baseline=BASE.replace(sample(13), EVENT + sample(13)))
        # Second candidate during the window: V44 trigger at 14 while the
        # V45 event claims triggered=0 (producer would re-trigger).
        sample13 = (
            sample(12)
            .replace("iteration=12", "iteration=13")
            .replace("same_phase_count=8", "same_phase_count=9")
        )
        trigger14 = TRIGGER.replace("iteration=13", "iteration=14")
        trial = TRIAL.replace(sample(13), sample13).replace(EVENT2, trigger14 + EVENT2)
        self.assert_rejected(trial=trial)

    def test_argument_type_forgeries(self):
        for kwargs in (
            {"beta": True},
            {"beta": "0.5"},
            {"beta": float("nan")},
            {"beta": 0.0},
            {"steps": True},
            {"steps": 2.0},
            {"steps": "2"},
            {"steps": 0},
            {"steps": 129},
            {"require_window": 1},
        ):
            with self.subTest(kwargs=kwargs):
                self.assert_rejected(**kwargs)


class TestCli(unittest.TestCase):
    def write_logs(self, directory: Path):
        base = directory / "base.log"
        trial = directory / "trial.log"
        base.write_text(BASE)
        trial.write_text(TRIAL)
        return base, trial, directory / "out.json"

    def argv(self, base, trial, output, beta="0.5", steps="2"):
        return [
            "--baseline",
            str(base),
            "--trial",
            str(trial),
            "--beta",
            beta,
            "--steps",
            steps,
            "--output",
            str(output),
        ]

    def test_cli_round_trip_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            base, trial, output = self.write_logs(Path(tmp))
            self.assertEqual(main(self.argv(base, trial, output)), 0)
            data = json.loads(output.read_text())
            self.assertEqual(data["first_trigger"], 13)
            before = output.read_text()
            self.assertEqual(main(self.argv(base, trial, output)), 2)
            self.assertEqual(output.read_text(), before)

    def test_cli_strict_arguments(self):
        with tempfile.TemporaryDirectory() as tmp:
            base, trial, output = self.write_logs(Path(tmp))
            good = self.argv(base, trial, output)
            cases = [
                ["--bas", str(base)] + good[2:],
                good + ["--beta", "0.5"],
                self.argv(base, trial, output, beta="nan"),
                self.argv(base, trial, output, beta="0.5_0"),
                self.argv(base, trial, output, steps="02"),
                self.argv(base, base, output),
                self.argv(base, trial, base),
                "not-a-list",
            ]
            for argv in cases:
                with self.subTest(argv=argv):
                    self.assertEqual(main(argv), 2)

    def test_cli_symlinks_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            base, trial, output = self.write_logs(directory)
            victim = directory / "victim.txt"
            victim.write_text("keep\n")
            link = directory / "link.json"
            link.symlink_to(victim)
            self.assertEqual(main(self.argv(base, trial, link)), 2)
            self.assertEqual(victim.read_text(), "keep\n")
            log_link = directory / "base-link.log"
            log_link.symlink_to(base)
            self.assertEqual(main(self.argv(log_link, trial, output)), 2)

    def test_cli_fifo_input_does_not_block(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            fifo = directory / "base.fifo"
            os.mkfifo(fifo)
            trial = directory / "trial.log"
            trial.write_text(TRIAL)
            script = (
                Path(__file__).resolve().parents[2]
                / "scripts"
                / "compare_bfs_cycle_escape_v45.py"
            )
            try:
                result = subprocess.run(
                    [
                        sys.executable,
                        str(script),
                        "--baseline",
                        str(fifo),
                        "--trial",
                        str(trial),
                        "--beta",
                        "0.5",
                        "--steps",
                        "2",
                        "--output",
                        str(directory / "out.json"),
                    ],
                    check=False,
                    capture_output=True,
                    text=True,
                    timeout=10,
                )
            except subprocess.TimeoutExpired:
                self.fail("CLI blocked on FIFO input")
            self.assertEqual(result.returncode, 2)


if __name__ == "__main__":
    unittest.main()
