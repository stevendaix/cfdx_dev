"""Fail-closed validation for the V44 period-four comparison.

Fixture is producer-coherent: exact V40 fingerprint (16-hex FNV digests),
V43 field samples from iteration 5 printed before the same-iteration V13
commit, same_phase_count reaching 8 only at iteration 12, the V44 trigger
(plus its V43 predictor line) at iteration 13 before that commit, and the
execution summary last. Only Converged NO is an unqualified experiment.
"""

from __future__ import annotations

import json
import os
import signal
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from compare_bfs_period4_v44 import compare, extract, main

FP = (
    "COUPLED_MATRIX_FINGERPRINT_V40 A=0123456789abcdef b=fedcba9876543210 "
    "x0=0011223344556677 rows=608 nnz=7000 fnv64_not_sha256=1 "
    "physical_converged=0\n"
)
TRIGGER = (
    "COUPLED_PERIOD4_FULL_V44 iteration=13 retry=0 k_omega_averaged=1 "
    "nut_recomputed=1 strain_recomputed=1 pressure_gauge_preserved=1 "
    "committed=0 physical_qualified=0\n"
)
PREDICTOR = (
    "COUPLED_PERIOD4_PREDICTOR_V43 iteration=13 retry=0 mean_phases=4 "
    "predicted_accepted=0 true_residual_must_be_reassembled=1 "
    "final_flux_rederived_by_coupled=1\n"
)
LAST = 16


def commit(n: int, merit: float) -> str:
    return (
        f"GLOBAL_NONLINEAR_COMMITTED_V13 iteration={n} U={merit} "
        f"p_continuity=0.001 k=1e-11 omega=1e-13 nut_closure=0 "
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


def log(changed: bool = False, with_samples: bool = True) -> str:
    text = FP
    for i in range(1, LAST + 1):
        if changed and i == 13:
            text += TRIGGER + PREDICTOR
        if with_samples and i >= 5:
            text += sample(i)
        merit = round(0.20 - 0.01 * i + (0.002 if changed and i >= 13 else 0.0), 3)
        text += commit(i, merit)
    return text + f"Converged NO Iterations {LAST}\n"


BASE = log()
TRIAL = log(True)


class TestProducerCoherent(unittest.TestCase):
    def test_coherent_logs_accepted(self):
        data = compare(BASE, TRIAL, True)
        self.assertEqual(data["first_full_sst_predictor"], 13)
        self.assertEqual(data["common_committed_states"], LAST)
        self.assertEqual(data["v44_predictor_attempts"], 1)
        self.assertFalse(data["physical_converged"])
        self.assertGreater(data["merit_ratio_at_first_trial"], 1)

    def test_baseline_without_field_probe_accepted(self):
        data = compare(log(with_samples=False), TRIAL, True)
        self.assertEqual(data["first_full_sst_predictor"], 13)

    def test_retry_trigger_same_iteration_accepted(self):
        retry = TRIGGER.replace("retry=0", "retry=1") + PREDICTOR.replace(
            "retry=0", "retry=1"
        )
        data = compare(BASE, TRIAL.replace(sample(13), retry + sample(13)), True)
        self.assertEqual(data["v44_predictor_attempts"], 2)


class TestForgedEvidence(unittest.TestCase):
    def assert_rejected(self, baseline=BASE, trial=TRIAL, require=True):
        with self.assertRaises(ValueError):
            compare(baseline, trial, require)

    def test_fingerprint_forgeries(self):
        cases = [
            TRIAL.replace("A=0123456789abcdef", "A=aaa"),
            TRIAL.replace("A=0123456789abcdef", "A=0123456789ABCDEF"),
            TRIAL.replace("rows=608", "rows=0"),
            TRIAL.replace("rows=608", "rows=0608"),
            TRIAL.replace("physical_converged=0", "physical_converged=1"),
            TRIAL.replace(" fnv64_not_sha256=1", ""),
            TRIAL.replace("nnz=7000", "nnz=7000 extra=1"),
            TRIAL.replace(FP, "").replace(commit(1, 0.19), commit(1, 0.19) + FP),
            TRIAL.replace(FP, FP + FP),
        ]
        for text in cases:
            with self.subTest(text=text[:80]):
                self.assert_rejected(trial=text)

    def test_commit_forgeries(self):
        cases = [
            TRIAL.replace("qualified=0", "qualified=0 extra=1", 1),
            TRIAL.replace(" nut_closure=0", "", 1),
            TRIAL.replace("iteration=1 U=0.19", "iteration=1 U=0.5"),
            TRIAL.replace("merit=0.19", "merit=nan"),
            TRIAL.replace("merit=0.19", "merit=+0.19"),
            TRIAL.replace("iteration=1 ", "iteration=01 ", 1),
            TRIAL.replace("iteration=1 ", "iteration=1_0 ", 1),
            TRIAL.replace("converged=0", "converged=1", 1),
            # commits out of producer order
            TRIAL.replace(
                commit(2, 0.18) + commit(3, 0.17), commit(3, 0.17) + commit(2, 0.18)
            ),
            TRIAL.replace(commit(16, 0.042), commit(16, 0.042) + commit(16, 0.042)),
        ]
        for text in cases:
            with self.subTest(text=text[:80]):
                self.assert_rejected(trial=text)

    def test_field_sample_forgeries(self):
        cases = [
            TRIAL.replace(sample(7), ""),  # missing sample in the sequence
            TRIAL.replace(sample(7), sample(7) + sample(7)),  # duplicate
            TRIAL.replace(sample(5), sample(4) + sample(5)),  # before iteration 5
            # sample printed after its commit instead of before it
            TRIAL.replace(sample(6) + commit(6, 0.14), commit(6, 0.14) + sample(6)),
            TRIAL.replace("same_phase_count=8", "same_phase_count=7"),
            TRIAL.replace("period_four_candidate=1", "period_four_candidate=0"),
            TRIAL.replace("max_four=0.0005", "max_four=0.0004", 1),
            TRIAL.replace("worst_channel=0", "worst_channel=1", 1),
            TRIAL.replace("Ux_four=0.0005", "Ux_four=2.5", 1),
            TRIAL.replace("physical_qualified=0", "physical_qualified=1", 1),
            TRIAL.replace("same_phase_count=1", "same_phase_count=8").replace(
                "period_four_candidate=0", "period_four_candidate=1", 1
            ),
        ]
        for text in cases:
            with self.subTest(text=text[:80]):
                self.assert_rejected(trial=text)

    def test_trigger_forgeries(self):
        early = BASE.replace(
            sample(5),
            sample(5).replace(
                "same_phase_count=1 period_four_candidate=0",
                "same_phase_count=8 period_four_candidate=1",
            ),
        ).replace(
            sample(6),
            TRIGGER.replace("iteration=13", "iteration=6")
            + PREDICTOR.replace("iteration=13", "iteration=6")
            + sample(6),
        )
        cases = [
            early,  # candidate impossible before eight consecutive returns
            TRIAL.replace(" pressure_gauge_preserved=1", ""),
            TRIAL.replace("pressure_gauge_preserved=1", "pressure_gauge_preserved=0"),
            TRIAL.replace("retry=0", "retry=-1", 1),
            TRIAL.replace("retry=0", "retry=00", 1),
            TRIAL.replace("committed=0", "committed=0 extra=1"),
            TRIAL.replace(TRIGGER + PREDICTOR, PREDICTOR),  # predictor alone
            TRIAL.replace(TRIGGER + PREDICTOR, TRIGGER),  # predictor missing
            TRIAL.replace(
                "iteration=13 retry=0 mean_phases", "iteration=13 retry=1 mean_phases"
            ),
            # trigger after its commit
            TRIAL.replace(
                TRIGGER + PREDICTOR + sample(13) + commit(13, 0.072),
                sample(13) + commit(13, 0.072) + TRIGGER + PREDICTOR,
            ),
            # second trigger without a preceding candidate
            TRIAL.replace(
                sample(14),
                TRIGGER.replace("iteration=13", "iteration=14")
                + PREDICTOR.replace("iteration=13", "iteration=14")
                + sample(14),
            ),
            # duplicate trigger, same iteration and retry
            TRIAL.replace(TRIGGER + PREDICTOR, (TRIGGER + PREDICTOR) * 2),
        ]
        for text in cases:
            with self.subTest(text=text[:80]):
                self.assert_rejected(trial=text)

    def test_baseline_intervention_rejected(self):
        self.assert_rejected(baseline=TRIAL)
        predictor_only = BASE.replace(sample(13), PREDICTOR + sample(13))
        self.assert_rejected(baseline=predictor_only)

    def test_summary_and_anchoring_forgeries(self):
        cases = [
            TRIAL.replace("Converged NO", "Converged YES"),
            TRIAL + commit(17, 0.06),
            TRIAL.replace(f"Converged NO Iterations {LAST}\n", ""),
            TRIAL + f"Converged NO Iterations {LAST}\n",
            TRIAL.replace("GLOBAL_NONLINEAR", " GLOBAL_NONLINEAR", 1),
            TRIAL.replace(commit(1, 0.19), "note " + commit(1, 0.19)),
            TRIAL.replace(f"Iterations {LAST}", f"Iterations {LAST} extra"),
            TRIAL.replace("\n", "\r\n", 1),
        ]
        for text in cases:
            with self.subTest(text=text[:80]):
                self.assert_rejected(trial=text)

    def test_argument_types_and_bounds(self):
        for bad in (None, b"log", 3):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                compare(bad, TRIAL, True)
        with self.assertRaises(ValueError):
            compare(BASE, TRIAL, "yes")
        with self.assertRaises(ValueError):
            extract(BASE + "x" * (65 * 1024 * 1024))

    def test_huge_iteration_rejected_without_huge_range(self):
        text = FP + commit(100_000_000, 0.1) + "Converged NO Iterations 100000000\n"

        def handler(signum, frame):
            raise TimeoutError("unbounded iteration handling")

        previous = signal.signal(signal.SIGALRM, handler)
        signal.setitimer(signal.ITIMER_REAL, 5)
        try:
            with self.assertRaises(ValueError):
                extract(text)
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
            signal.signal(signal.SIGALRM, previous)

    def test_nonfinite_merit_ratio_rejected(self):
        baseline = BASE.replace(commit(13, 0.07), commit(13, 1e-300))
        trial = TRIAL.replace(commit(13, 0.072), commit(13, 1e308))
        self.assert_rejected(baseline=baseline, trial=trial)


class TestCli(unittest.TestCase):
    def run_cli(self, directory: Path, baseline=BASE, trial=TRIAL, extra=()):
        base_path = directory / "baseline.log"
        trial_path = directory / "trial.log"
        output = directory / "out.json"
        base_path.write_text(baseline)
        trial_path.write_text(trial)
        code = main(
            [
                "--baseline",
                str(base_path),
                "--trial",
                str(trial_path),
                "--output",
                str(output),
                "--require-trigger",
                *extra,
            ]
        )
        return code, base_path, trial_path, output

    def test_cli_success_and_json(self):
        with tempfile.TemporaryDirectory() as tmp:
            code, _, _, output = self.run_cli(Path(tmp))
            self.assertEqual(code, 0)
            data = json.loads(output.read_text())
            self.assertEqual(data["first_full_sst_predictor"], 13)

    def test_cli_rejections_return_2(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            code, base_path, trial_path, output = self.run_cli(
                directory, trial=TRIAL.replace("qualified=0", "qualified=1", 1)
            )
            self.assertEqual(code, 2)
            self.assertFalse(output.exists())
            for argv in (
                [
                    "--base",
                    str(base_path),
                    "--trial",
                    str(trial_path),
                    "--output",
                    str(output),
                ],
                [
                    "--baseline",
                    str(base_path),
                    "--baseline",
                    str(base_path),
                    "--trial",
                    str(trial_path),
                    "--output",
                    str(output),
                ],
                [
                    "--baseline",
                    str(directory / "missing.log"),
                    "--trial",
                    str(trial_path),
                    "--output",
                    str(output),
                ],
                [
                    "--baseline",
                    str(base_path),
                    "--trial",
                    str(trial_path),
                    "--output",
                    str(base_path),
                ],
                [
                    "--baseline",
                    str(base_path),
                    "--trial",
                    str(base_path),
                    "--output",
                    str(output),
                ],
                "not-a-list",
            ):
                with self.subTest(argv=argv):
                    self.assertEqual(main(argv), 2)

    def test_cli_no_overwrite_or_symlink(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            code, base_path, trial_path, output = self.run_cli(directory)
            self.assertEqual(code, 0)
            before = output.read_text()
            code, *_ = self.run_cli(directory)
            self.assertEqual(code, 2)
            self.assertEqual(output.read_text(), before)
            victim = directory / "victim.txt"
            victim.write_text("keep\n")
            link = directory / "link.json"
            link.symlink_to(victim)
            self.assertEqual(
                main(
                    [
                        "--baseline",
                        str(base_path),
                        "--trial",
                        str(trial_path),
                        "--output",
                        str(link),
                    ]
                ),
                2,
            )
            self.assertEqual(victim.read_text(), "keep\n")
            log_link = directory / "baseline-link.log"
            log_link.symlink_to(base_path)
            self.assertEqual(
                main(
                    [
                        "--baseline",
                        str(log_link),
                        "--trial",
                        str(trial_path),
                        "--output",
                        str(directory / "other.json"),
                    ]
                ),
                2,
            )

    def test_cli_fifo_input_does_not_block(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            fifo = directory / "baseline.fifo"
            os.mkfifo(fifo)
            trial_path = directory / "trial.log"
            trial_path.write_text(TRIAL)
            script = (
                Path(__file__).resolve().parents[2]
                / "scripts"
                / ("compare_bfs_period4_v44.py")
            )
            try:
                result = subprocess.run(
                    [
                        sys.executable,
                        str(script),
                        "--baseline",
                        str(fifo),
                        "--trial",
                        str(trial_path),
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
