"""Parsing of solver progress metrics from CFDX runner output."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass


@dataclass(frozen=True)
class SolverMetrics:
    """Latest metrics extracted from one solver output line."""

    iteration: int | None = None
    time: float | None = None
    cfl: float | None = None
    residuals: tuple[tuple[str, float], ...] = ()

    def residual(self, name: str) -> float | None:
        """Return a named residual, or None when it was not reported."""
        for key, value in self.residuals:
            if key == name:
                return value
        return None


class SolverMetricsParser:
    """Extract iteration, physical time, CFL and residuals from text lines.

    The parser is deliberately format-tolerant: labels may use '=' or ':'
    and numeric values may use either decimal or scientific notation. Unknown
    lines are ignored.
    """

    # Fortran-style D exponents occur in solver output; without them
    # "1.0D-03" would be truncated to 1.0. The trailing guard rejects a
    # number immediately followed by more token characters instead of
    # silently parsing a prefix of it.
    _NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][-+]?\d+)?"
    _NUMBER_END = r"(?![0-9A-Za-z]|\.\d)"
    # Bounded so an absurd digit run cannot crash int() conversion
    # (Python's 4300-digit limit) inside the runner's output loop.
    _ITERATION_VALUE = r"(\d{1,18})" + _NUMBER_END
    # Production solver completion reports "Iterations N" (plural), while
    # progress lines use "Iteration N". Accept both forms so the final
    # authoritative solver iteration is not lost by the monitor parser.
    _ITERATION = re.compile(
        r"\b(?:iterations?|iter)\s*(?:=|:)?\s*" + _ITERATION_VALUE, re.IGNORECASE
    )
    _TIME = re.compile(
        rf"\b(?:time|physical\s+time)\s*(?:=|:)\s*({_NUMBER}){_NUMBER_END}",
        re.IGNORECASE,
    )
    _CFL = re.compile(rf"\bCFL\s*(?:=|:)\s*({_NUMBER}){_NUMBER_END}", re.IGNORECASE)
    _RESIDUAL = re.compile(
        rf"\b(?:residual|res)\b\s*[(:]?\s*([A-Za-z0-9_.-]{{1,128}})\s*[)]?\s*(?:=|:)\s*({_NUMBER}){_NUMBER_END}",
        re.IGNORECASE,
    )
    # Production solver trace: every named quantity is a ``key=value`` token on
    # one line. The convergence-relevant vocabulary is the set the solver
    # reports as iteration evidence (see the trace_pattern in
    # tests/python/test_n10_fixture_production_solver.py); capturing only the
    # ``<name>_residual_<direction>`` tokens would drop continuity_normalized,
    # velocity_change_inf and the other convergence indicators, leaving the
    # monitor series without the evidence it is supposed to carry.
    _PROD_TRACE = re.compile(
        r"\biter(?:ation)?\s*=\s*(?P<iteration>\d{1,18})"
        + _NUMBER_END
        + r"|\b(?P<key>momentum_residual_relative|momentum_residual_reference_relative|"
        r"momentum_residual_raw|momentum_residual_reference|"
        r"continuity_normalized|velocity_change_inf|pressure_change_inf|"
        r"pressure_relative_residual|flux_velocity_mismatch_linf)"
        r"\s*=\s*(?P<value>" + _NUMBER + r")" + _NUMBER_END,
        re.IGNORECASE,
    )

    # "wall time", "cpu time" and "elapsed time" report run duration,
    # not the physical time the session/monitor state tracks.
    _NON_PHYSICAL_TIME_PREFIXES = ("wall", "cpu", "elapsed")

    def parse(self, line: str) -> SolverMetrics | None:
        """Parse one line and return metrics when at least one is present."""
        if not isinstance(line, str):
            raise TypeError("line must be a string")
        iteration = self._match_int(self._ITERATION, line)
        time = self._match_time(line)
        cfl = self._match_float(self._CFL, line)

        # Last value wins for a repeated name, matching the dict the
        # runner builds from these residuals; residual() must not
        # return a stale first occurrence.
        residuals_by_name: dict[str, float] = {}
        for match in self._RESIDUAL.finditer(line):
            value = self._to_float(match.group(2))
            if math.isfinite(value):
                residuals_by_name[match.group(1)] = value

        # The production solver's structured trace carries its own convergence
        # vocabulary (momentum_residual_relative, continuity_normalized, ...).
        # Capture it so the monitor series records the same quantities the
        # solver reports, rather than silently dropping them.
        for match in self._PROD_TRACE.finditer(line):
            if match.group("iteration") is not None:
                iteration = int(match.group("iteration"))
            elif match.group("key") is not None:
                value = self._to_float(match.group("value"))
                if math.isfinite(value):
                    residuals_by_name[match.group("key").lower()] = value

        residuals = tuple(residuals_by_name.items())
        if iteration is None and time is None and cfl is None and not residuals:
            return None
        return SolverMetrics(iteration, time, cfl, residuals)

    @staticmethod
    def _match_int(pattern: re.Pattern[str], line: str) -> int | None:
        match = pattern.search(line)
        return int(match.group(1)) if match else None

    @staticmethod
    def _to_float(token: str) -> float:
        return float(token.replace("D", "E").replace("d", "E"))

    def _match_time(self, line: str) -> float | None:
        for match in self._TIME.finditer(line):
            prefix = line[: match.start()].rstrip().lower()
            if any(
                prefix.endswith(word)
                and (len(prefix) == len(word) or not prefix[-len(word) - 1].isalnum())
                for word in self._NON_PHYSICAL_TIME_PREFIXES
            ):
                continue
            value = self._to_float(match.group(1))
            return value if math.isfinite(value) else None
        return None

    @classmethod
    def _match_float(cls, pattern: re.Pattern[str], line: str) -> float | None:
        match = pattern.search(line)
        if not match:
            return None
        value = cls._to_float(match.group(1))
        # Overflow such as 1e999 parses to inf; never propagate it as a
        # physical time or CFL into the session/monitor state.
        return value if math.isfinite(value) else None
