"""Fail-closed validation regressions for scripts/analyze_bfs_causal_v64.py.

Fixtures use the exact producer form from
src/cfdx/physics/steady_incompressible_solver.h: summary first (qualified /
committed / four_corners_reassembled last), then blocks 0..5, doubles in
C++ std::scientific setprecision(12) form.
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from scripts.analyze_bfs_causal_v64 import parse

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "analyze_bfs_causal_v64.py"


def sci(value):
    return f"{value:.12e}"


def summary(iteration=1, **overrides):
    fields = [
        ("iteration", str(iteration)),
        ("retry", "0"),
        ("cells", "152"),
        ("flow_changed", "1"),
        ("sst_changed", "1"),
        ("relative_flow_delta", sci(1e-2)),
        ("relative_sst_delta", sci(2e-2)),
        ("recomposition_error", sci(1e-12)),
        ("rc00", sci(1e-15)),
        ("rc10", sci(2e-15)),
        ("rc01", sci(3e-15)),
        ("rc11", sci(4e-15)),
        ("phi_flow", sci(0.1)),
        ("phi_sst", sci(0.01)),
        ("phi_interaction", sci(0.02)),
        ("phi_interaction_face", "5"),
        ("nut_flow", sci(0.001)),
        ("nut_sst", sci(0.003)),
        ("nut_interaction", sci(0.002)),
        ("nut_interaction_cell", "1"),
        ("qualified", "0"),
        ("committed", "0"),
        ("four_corners_reassembled", "1"),
    ]
    fields = [(k, overrides.get(k, v)) for k, v in fields]
    return "BFS_CAUSAL_V64 " + " ".join(f"{k}={v}" for k, v in fields)


def block(index, iteration=1, **overrides):
    fields = [
        ("iteration", str(iteration)),
        ("block", str(index)),
        ("raw00", sci(1.0)),
        ("raw10", sci(0.8)),
        ("raw01", sci(1.1)),
        ("raw11", sci(0.9)),
        ("flow_only_delta", sci(0.2)),
        ("sst_only_delta", sci(0.1)),
        ("interaction", sci(0.05)),
        ("interaction_relative", sci(0.05 / 1.1)),
        ("worst_after_cell", str(index)),
        ("worst_interaction_cell", str(index)),
        ("qualified", "0"),
        ("committed", "0"),
    ]
    fields = [(k, overrides.get(k, v)) for k, v in fields]
    return "BFS_CAUSAL_BLOCK_V64 " + " ".join(f"{k}={v}" for k, v in fields)


def group(iteration=1, summary_overrides=None, block_overrides=None):
    block_overrides = block_overrides or {}
    return "\n".join(
        [summary(iteration, **(summary_overrides or {}))]
        + [block(i, iteration, **block_overrides.get(i, {})) for i in range(6)]
    )


VALID = group()


def unchanged_flow_group():
    blocks = {
        i: {
            "raw10": sci(1.0),
            "raw11": sci(1.1),
            "flow_only_delta": sci(0.0),
            "interaction": sci(0.0),
            "interaction_relative": sci(0.0),
            "worst_interaction_cell": "0",
        }
        for i in range(6)
    }
    return group(
        summary_overrides={
            "flow_changed": "0",
            "relative_flow_delta": sci(0.0),
            "rc10": sci(1e-15),
            "rc11": sci(3e-15),
            "phi_flow": sci(0.0),
            "phi_interaction": sci(0.0),
            "phi_interaction_face": "0",
            "nut_flow": sci(0.0),
            "nut_interaction": sci(0.0),
            "nut_interaction_cell": "0",
        },
        block_overrides=blocks,
    )


class TestParseValidation(unittest.TestCase):
    def assert_rejected(self, text):
        with self.assertRaises(ValueError):
            parse(text)

    def test_producer_exact_valid(self):
        result = parse("solver banner\n" + VALID + "\nother line\n")
        self.assertEqual(result["status"], "DIAGNOSTIC_ONLY_NOT_A_FROZEN_SOLVE")
        self.assertFalse(result["physical_qualification"])
        self.assertEqual(len(result["iterations"][0]["blocks"]), 6)

    def test_unchanged_flow_valid(self):
        result = parse(unchanged_flow_group())
        self.assertFalse(result["iterations"][0]["flow_changed"])

    def test_two_iterations_valid(self):
        result = parse(group(1) + "\n" + group(2))
        self.assertEqual([r["iteration"] for r in result["iterations"]], [1, 2])

    def test_record_shape(self):
        lines = VALID.splitlines()
        cases = {
            "extra_token": VALID.replace("qualified=0", "qualified=0 extra=1", 1),
            "duplicate_key_last_wins": VALID.replace(
                "qualified=0", "qualified=1 qualified=0", 1
            ),
            "junk_token": VALID.replace("qualified=0", "junk qualified=0", 1),
            "missing_key": VALID.replace(" phi_flow=" + sci(0.1), "", 1),
            "reordered_summary": "\n".join(
                [
                    "BFS_CAUSAL_V64 " + " ".join(reversed(lines[0].split(" ")[1:])),
                    *lines[1:],
                ]
            ),
            "double_space": VALID.replace("iteration=1", "iteration=1 ", 1),
            "trailing_space": VALID + " ",
            "tab_separator": VALID.replace(" retry=0", "\tretry=0", 1),
            "unanchored_extra": VALID + "\n " + lines[0],
            "embedded_marker": VALID + "\nnote BFS_CAUSAL_V64 iteration=9",
            "crlf": VALID.replace("\n", "\r\n"),
            "nul": VALID + "\x00",
            "empty": "",
            "non_text": None,
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(text)

    def test_token_forms(self):
        cases = {
            "plain_decimal": ("phi_flow=" + sci(0.1), "phi_flow=0.1"),
            "short_exponent": ("phi_flow=" + sci(0.1), "phi_flow=1e-1"),
            "plus_sign": ("phi_flow=" + sci(0.1), "phi_flow=+1.000000000000e-01"),
            "leading_zero_int": ("iteration=1", "iteration=01"),
            "plus_int": ("iteration=1", "iteration=+1"),
            "underscore_int": ("cells=152", "cells=15_2"),
            "underscore_float": (
                "phi_flow=" + sci(0.1),
                "phi_flow=1.00000000000_0e-01",
            ),
            "negative_zero": ("phi_flow=" + sci(0.1), "phi_flow=-0.000000000000e+00"),
            "unnormalized_mantissa": (
                "phi_flow=" + sci(0.1),
                "phi_flow=0.100000000000e+00",
            ),
            "padded_exponent": (
                "phi_flow=" + sci(0.1),
                "phi_flow=1.000000000000e-001",
            ),
            "nan": ("phi_flow=" + sci(0.1), "phi_flow=nan"),
            "inf": ("phi_flow=" + sci(0.1), "phi_flow=inf"),
            "overflow": ("phi_flow=" + sci(0.1), "phi_flow=9.999999999999e+999"),
            "underflow_rc": ("rc11=" + sci(4e-15), "rc11=1.000000000000e-999"),
            "huge_iteration": ("iteration=1", "iteration=" + "9" * 30),
            "zero_iteration": ("iteration=1", "iteration=0"),
            "negative_iteration": ("iteration=1", "iteration=-1"),
            "retry_nonzero": ("retry=0", "retry=1"),
            "cells_too_many": ("cells=152", "cells=153"),
            "forged_qualified": ("qualified=0", "qualified=1"),
            "forged_committed": ("committed=0", "committed=1"),
            "not_reassembled": (
                "four_corners_reassembled=1",
                "four_corners_reassembled=0",
            ),
            "rc_unclosed": ("rc11=" + sci(4e-15), "rc11=" + sci(1e-5)),
            "relative_delta_over_two": (
                "relative_flow_delta=" + sci(1e-2),
                "relative_flow_delta=" + sci(3.0),
            ),
            "hotspot_outside": ("worst_after_cell=0", "worst_after_cell=152"),
            "nut_cell_outside": ("nut_interaction_cell=1", "nut_interaction_cell=152"),
        }
        for name, (old, new) in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(VALID.replace(old, new, 1))

    def test_group_order(self):
        lines = VALID.splitlines()
        cases = {
            "blocks_before_summary": "\n".join([*lines[1:], lines[0]]),
            "blocks_reordered": "\n".join([lines[0], lines[2], lines[1], *lines[3:]]),
            "duplicate_block": VALID + "\n" + lines[-1],
            "missing_block": "\n".join(lines[:-1]),
            "orphan_block_iteration": VALID + "\n" + block(0, iteration=7),
            "iteration_decreasing": group(2) + "\n" + group(1),
            "duplicate_summary": group(1) + "\n" + group(1),
            "cells_change": group(1)
            + "\n"
            + group(2, summary_overrides={"cells": "151"}),
            "summary_inside_group": "\n".join([*lines[:4], summary(2), *lines[4:]]),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(text)

    def test_block_coherence(self):
        cases = {
            "relative_forged_zero": {"interaction_relative": sci(0.0)},
            "relative_forged_high": {"interaction_relative": sci(0.9)},
            "flow_delta_above_triangle": {"flow_only_delta": sci(1.9)},
            "flow_delta_below_corner_gap": {"flow_only_delta": sci(0.1)},
            "sst_delta_above_triangle": {"sst_only_delta": sci(2.2)},
            "sst_delta_below_corner_gap": {"sst_only_delta": sci(0.05)},
            "interaction_above_triangle": {
                "interaction": sci(4.0),
                "interaction_relative": sci(4.0 / 1.1),
            },
            "interaction_below_corner_gap": {
                "raw11": sci(10.0),
                "interaction": sci(0.05),
                "interaction_relative": sci(0.005),
            },
            "zero_interaction_hotspot": {
                "interaction": sci(0.0),
                "interaction_relative": sci(0.0),
                "worst_interaction_cell": "3",
            },
            "zero_raw11_hotspot": {
                "raw11": sci(0.0),
                "flow_only_delta": sci(0.2),
                "sst_only_delta": sci(0.1),
                "interaction": sci(0.0),
                "interaction_relative": sci(0.0),
                "worst_after_cell": "3",
                "worst_interaction_cell": "0",
            },
        }
        for name, overrides in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(group(block_overrides={0: overrides}))

    def test_summary_coherence(self):
        cases = {
            "zero_phi_interaction_face": {
                "phi_interaction": sci(0.0),
                "phi_interaction_face": "5",
            },
            "zero_nut_interaction_cell": {
                "nut_interaction": sci(0.0),
                "nut_interaction_cell": "7",
            },
            "recomposition_forged": {"recomposition_error": sci(0.5)},
        }
        for name, overrides in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(group(summary_overrides=overrides))

    def test_unchanged_flow_contradictions(self):
        base = unchanged_flow_group()
        cases = {
            "phi_flow": base.replace("phi_flow=" + sci(0.0), "phi_flow=" + sci(0.1)),
            "nut_flow": base.replace("nut_flow=" + sci(0.0), "nut_flow=" + sci(0.001)),
            "phi_interaction": base.replace(
                "phi_interaction=" + sci(0.0), "phi_interaction=" + sci(0.02)
            ),
            "rc10": base.replace("rc10=" + sci(1e-15), "rc10=" + sci(9e-15)),
            "rc11": base.replace("rc11=" + sci(3e-15), "rc11=" + sci(9e-15)),
            "raw10": base.replace("raw10=" + sci(1.0), "raw10=" + sci(0.8), 1),
            "raw11": base.replace("raw11=" + sci(1.1), "raw11=" + sci(0.9), 1),
            "flow_delta": base.replace(
                "flow_only_delta=" + sci(0.0), "flow_only_delta=" + sci(0.2), 1
            ),
            "interaction": base.replace(
                "interaction=" + sci(0.0) + " interaction_relative=" + sci(0.0),
                "interaction=" + sci(0.05) + " interaction_relative=" + sci(0.05 / 1.1),
                1,
            ),
        }
        for name, text in cases.items():
            with self.subTest(name=name):
                self.assert_rejected(text)

    def test_unchanged_sst_contradiction(self):
        blocks = {
            i: {
                "raw01": sci(1.0),
                "raw11": sci(0.8),
                "sst_only_delta": sci(0.0),
                "interaction": sci(0.0),
                "interaction_relative": sci(0.0),
                "worst_interaction_cell": "0",
            }
            for i in range(6)
        }
        text = group(
            summary_overrides={
                "sst_changed": "0",
                "relative_sst_delta": sci(0.0),
                "rc01": sci(1e-15),
                "rc11": sci(2e-15),
                "phi_sst": sci(0.0),
                "phi_interaction": sci(0.0),
                "phi_interaction_face": "0",
                "nut_sst": sci(0.0),
                "nut_interaction": sci(0.0),
                "nut_interaction_cell": "0",
            },
            block_overrides=blocks,
        )
        parse(text)  # producer-consistent unchanged SST must pass
        self.assert_rejected(
            text.replace("phi_sst=" + sci(0.0), "phi_sst=" + sci(0.01))
        )
        self.assert_rejected(text.replace("raw01=" + sci(1.0), "raw01=" + sci(1.1), 1))


class TestCliValidation(unittest.TestCase):
    def run_cli(self, args):
        return subprocess.run(
            [sys.executable, str(SCRIPT), *args],
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )

    def test_cli_valid_and_refusals(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            log = folder / "solver.log"
            log.write_text(VALID + "\n", encoding="utf-8")
            output = folder / "out.json"
            done = self.run_cli(["--log", str(log), "--output", str(output)])
            self.assertEqual(done.returncode, 0, done.stderr)
            self.assertIn("V64_CAUSAL_EVIDENCE_COMPLETE_DIAGNOSTIC_ONLY", done.stdout)
            payload = json.loads(output.read_text(encoding="utf-8"))
            self.assertFalse(payload["physical_qualification"])

            refusals = {
                "existing_output": ["--log", str(log), "--output", str(output)],
                "output_overwrites_log": [
                    "--log",
                    str(log),
                    "--output",
                    str(log),
                ],
                "abbreviated_option": [
                    "--lo",
                    str(log),
                    "--output",
                    str(folder / "a.json"),
                ],
                "duplicate_option": [
                    "--log",
                    str(log),
                    "--log",
                    str(log),
                    "--output",
                    str(folder / "b.json"),
                ],
                "missing_log": [
                    "--log",
                    str(folder / "absent.log"),
                    "--output",
                    str(folder / "c.json"),
                ],
                "unknown_option": [
                    "--log",
                    str(log),
                    "--output",
                    str(folder / "d.json"),
                    "--bogus",
                ],
            }
            for name, args in refusals.items():
                with self.subTest(name=name):
                    done = self.run_cli(args)
                    self.assertEqual(done.returncode, 2, done.stdout + done.stderr)
                    self.assertNotIn("Traceback", done.stderr)
            self.assertEqual(log.read_text(encoding="utf-8"), VALID + "\n")

    def test_cli_symlink_and_alias_refusals(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            log = folder / "solver.log"
            log.write_text(VALID + "\n", encoding="utf-8")
            link = folder / "link.log"
            link.symlink_to(log)
            done = self.run_cli(
                ["--log", str(link), "--output", str(folder / "o.json")]
            )
            self.assertEqual(done.returncode, 2, done.stdout + done.stderr)
            self.assertNotIn("Traceback", done.stderr)

            out_link = folder / "out-link.json"
            target = folder / "target.json"
            out_link.symlink_to(target)
            done = self.run_cli(["--log", str(log), "--output", str(out_link)])
            self.assertEqual(done.returncode, 2, done.stdout + done.stderr)
            self.assertFalse(target.exists())

            alias = folder / "alias.log"
            os.link(log, alias)
            done = self.run_cli(["--log", str(log), "--output", str(alias)])
            self.assertEqual(done.returncode, 2, done.stdout + done.stderr)
            self.assertEqual(log.read_text(encoding="utf-8"), VALID + "\n")

    @unittest.skipUnless(hasattr(os, "mkfifo"), "requires FIFO support")
    def test_cli_fifo_log_refused_without_blocking(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            fifo = folder / "solver.fifo"
            os.mkfifo(fifo)
            done = self.run_cli(
                ["--log", str(fifo), "--output", str(folder / "o.json")]
            )
            self.assertEqual(done.returncode, 2, done.stdout + done.stderr)
            self.assertNotIn("Traceback", done.stderr)


if __name__ == "__main__":
    unittest.main()
