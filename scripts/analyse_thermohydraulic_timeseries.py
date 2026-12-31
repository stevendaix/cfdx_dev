"""Auditable time statistics for TH-01 / TH-07 / TH-08 probe samples.

Input is *time-resolved* CFDX probe data, not iteration history: time_s,
station,u_x_m_s,u_y_m_s,u_z_m_s[,temperature_k]. Samples must be uniformly
spaced, with every probe present at each physical time. Reports means,
unbiased Reynolds covariances, velocity/temperature RMS, turbulent heat flux,
normalized one-sided PSD (squared signal per Hz), block-mean drift and a
conservative effective-sample estimate from positive-lag autocorrelation.
The tool is an independent diagnostic, never a DNS/LES qualification oracle.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import re
import stat
import sys
import unicodedata
from pathlib import Path

import numpy as np

MAX_CSV_BYTES = 256 << 20
MAX_CSV_ROWS = 4_194_304
MAX_CSV_COLUMNS = 256
MAX_FIELD_CHARS = 8192
MAX_STATION_CHARS = 256
_NUMBER_RE = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
_COLUMNS = ("time_s", "station", "u_x_m_s", "u_y_m_s", "u_z_m_s")


class TimeseriesError(ValueError):
    pass


def require(ok: bool, error: str) -> None:
    if not ok:
        raise TimeseriesError(error)


def _is_clean_text(value: object, max_chars: int) -> bool:
    return (
        type(value) is str
        and bool(value)
        and len(value) <= max_chars
        and value == value.strip()
        and not any(
            unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
            for char in value
        )
    )


def _checked_float(value: str) -> float:
    """Strict decimal CSV field: no padding, underscores or unicode digits."""
    require(
        type(value) is str and _NUMBER_RE.fullmatch(value) is not None,
        "malformed numerical sample",
    )
    result = float(value)
    require(math.isfinite(result), "non-finite sample")
    return result


def _snapshot_csv(path: object) -> tuple[list[list[str]], str]:
    """Bounded regular-file snapshot via descriptor; never blocks on a FIFO.

    Returns the parsed rows and the SHA-256 of the exact bytes parsed, so
    the reported provenance hash always covers the analysed samples.
    """
    try:
        resolved = os.fspath(path)  # type: ignore[arg-type]
    except TypeError as exc:
        raise TimeseriesError("samples: invalid path") from exc
    require(
        type(resolved) is str and 0 < len(resolved) <= 4096 and "\x00" not in resolved,
        "samples: invalid path",
    )
    try:
        descriptor = os.open(resolved, os.O_RDONLY | os.O_NONBLOCK)
    except OSError as exc:
        raise TimeseriesError("samples: missing or unreadable file") from exc
    try:
        before = os.fstat(descriptor)
        require(
            stat.S_ISREG(before.st_mode) and before.st_size <= MAX_CSV_BYTES,
            "samples: not a bounded regular file",
        )
        chunks: list[bytes] = []
        total = 0
        while True:
            chunk = os.read(descriptor, 1 << 20)
            if not chunk:
                break
            total += len(chunk)
            require(total <= MAX_CSV_BYTES, "samples: file exceeds size bound")
            chunks.append(chunk)
        after = os.fstat(descriptor)
    except OSError as exc:
        raise TimeseriesError("samples: unreadable file") from exc
    finally:
        os.close(descriptor)
    require(
        (before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns)
        == (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns)
        and total == before.st_size,
        "samples: file changed while being read",
    )
    payload = b"".join(chunks)
    try:
        text = payload.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise TimeseriesError("samples: not valid UTF-8") from exc
    try:
        rows = list(csv.reader(io.StringIO(text, newline="")))
    except csv.Error as exc:
        raise TimeseriesError("samples: malformed CSV") from exc
    require(len(rows) <= MAX_CSV_ROWS + 1, "samples: too many rows")
    return rows, hashlib.sha256(payload).hexdigest()


def _read(
    path: object,
) -> tuple[np.ndarray, dict[str, np.ndarray], bool, str]:
    rows, source_sha256 = _snapshot_csv(path)
    require(bool(rows), "missing physical sample columns")
    header, data = rows[0], rows[1:]
    require(
        0 < len(header) <= MAX_CSV_COLUMNS
        and all(_is_clean_text(name, 128) for name in header)
        and len(set(header)) == len(header),
        "invalid or duplicate header fields",
    )
    require(set(_COLUMNS).issubset(header), "missing physical sample columns")
    index = {name: position for position, name in enumerate(header)}
    thermal = "temperature_k" in index
    series: dict[str, list[tuple[float, list[float]]]] = {}
    for row in data:
        require(
            len(row) == len(header)
            and all(len(field) <= MAX_FIELD_CHARS for field in row),
            "row width or field size mismatch",
        )
        name = row[index["station"]]
        require(
            _is_clean_text(name, MAX_STATION_CHARS)
            and "/" not in name
            and "\\" not in name,
            "invalid station identifier",
        )
        t = _checked_float(row[index["time_s"]])
        values = [
            _checked_float(row[index[key]]) for key in ("u_x_m_s", "u_y_m_s", "u_z_m_s")
        ]
        if thermal:
            values.append(_checked_float(row[index["temperature_k"]]))
            require(values[3] > 0, "temperature must be in absolute kelvin")
        previous = series.setdefault(name, [])
        require(
            not previous or t > previous[-1][0],
            "time must increase strictly for each station",
        )
        previous.append((t, values))
    require(bool(series), "empty timeseries")
    times = np.asarray([v[0] for v in next(iter(series.values()))], dtype=float)
    require(times.size >= 3, "at least three physical-time samples required")
    interval = np.diff(times)
    require(
        bool(np.all(interval > 0))
        and float(np.max(np.abs(interval - interval[0]))) <= 1e-8 * interval[0],
        "nonuniform physical time step: use explicit resampling with error estimates",
    )
    arrays: dict[str, np.ndarray] = {}
    for station, samples in sorted(series.items()):
        other = np.asarray([v[0] for v in samples])
        require(
            np.array_equal(times, other),
            "all stations must have exactly the same physical timestamps",
        )
        arrays[station] = np.asarray([v[1] for v in samples], dtype=float)
    return times, arrays, thermal, source_sha256


def _independent_count(y: np.ndarray) -> float:
    """Positive-sequence integrated autocorrelation (no fake independent frames)."""
    n = y.size
    if float(np.ptp(y)) == 0.0:
        return float(n)
    z = y - np.mean(y)
    # Remove the rounding-level constant offset left by the mean so a tiny
    # fluctuation on a large mean keeps its true autocorrelation shape
    # instead of being declared fully independent.
    z = z - np.mean(z)
    peak = float(np.max(np.abs(z)))
    if peak == 0.0:
        return float(n)
    # Exact power-of-two rescaling: correlations are scale invariant, and
    # the FFT products can neither overflow nor underflow.
    z = np.ldexp(z, -math.frexp(peak)[1])
    # Avoid O(n^2) autocorrelation, zero pad to an FFT power of two.
    size = 1 << (2 * n - 1).bit_length()
    spectrum = np.fft.rfft(z, n=size)
    covariance = np.fft.irfft(spectrum * np.conjugate(spectrum), n=size)[:n]
    covariance /= np.arange(n, 0, -1)
    require(
        bool(np.all(np.isfinite(covariance))) and covariance[0] > 0,
        "statistics out of representable range",
    )
    correlations = covariance / covariance[0]
    summed = 0.0
    for lag in range(1, min(n // 2, n - 1)):
        if correlations[lag] <= 0:
            break
        summed += float(correlations[lag])
    return float(np.clip(n / (1 + 2 * summed), 1, n))


def _psd(signal: np.ndarray, step: float) -> tuple[np.ndarray, np.ndarray]:
    """One-sided PSD of an already power-of-two-scaled signal.

    The step is split into mantissa/exponent so a huge or tiny step cannot
    overflow the density normalisation before the caller rescales.
    """
    n = len(signal)
    demeaned = signal - np.mean(signal)
    window = np.hanning(n)
    fft = np.fft.rfft(demeaned * window)
    mantissa, exponent = math.frexp(step)
    density = (np.abs(fft) ** 2) * (mantissa / np.sum(window**2))
    if n % 2 == 0:
        density[1:-1] *= 2
    else:
        density[1:] *= 2
    density = np.ldexp(density, exponent)
    frequency = np.fft.rfftfreq(n, d=step)
    return frequency, density


def _rescale(value: float, exponent: int) -> float:
    # Chunked so a representable result never overflows an intermediate
    # ldexp (e.g. 0.5 * 2**1024, or a subnormal covariance rescaled by
    # 2**1074); intermediates move monotonically toward the final value.
    result = value
    remaining = exponent
    try:
        while remaining and result != 0.0:
            step = max(-512, min(512, remaining))
            result = math.ldexp(result, step)
            remaining -= step
    except OverflowError as exc:
        raise TimeseriesError("statistics out of representable range") from exc
    require(math.isfinite(result), "statistics out of representable range")
    return result


def _require_finite_report(node: object) -> None:
    if type(node) is float:
        require(math.isfinite(node), "statistics out of representable range")
    elif type(node) is dict:
        for value in node.values():
            _require_finite_report(value)
    elif type(node) is list:
        for value in node:
            _require_finite_report(value)


def compute(
    path: Path,
    *,
    discard: int = 0,
    min_samples: int = 64,
    min_effective: int = 20,
    blocks: int = 4,
    max_relative_drift: float = 0.15,
) -> dict:
    require(
        type(discard) is int
        and type(min_samples) is int
        and type(min_effective) is int
        and type(blocks) is int
        and discard >= 0
        and min_samples >= 4
        and min_effective > 1
        and blocks >= 2,
        "invalid sampling prerequisites",
    )
    require(
        type(max_relative_drift) in (int, float)
        and math.isfinite(max_relative_drift)
        and max_relative_drift > 0,
        "invalid drift tolerance",
    )
    times, stations, thermal, source_sha256 = _read(path)
    require(
        times.size - discard >= min_samples and times.size - discard >= blocks * 8,
        "not enough post-spinup physical time samples",
    )
    t = times[discard:]
    step = float(t[1] - t[0])
    n = int(t.size)
    axes = ["u_x_m_s", "u_y_m_s", "u_z_m_s"] + (["temperature_k"] if thermal else [])
    with np.errstate(over="ignore", invalid="ignore"):
        report: dict = {
            "schema_version": 1,
            "source_sha256": source_sha256,
            "time_step_s": step,
            "physical_duration_s": float(t[-1] - t[0]),
            "first_sample_time_s": float(t[0]),
            "samples": n,
            "spinup_discarded_samples": discard,
            "number_of_blocks": blocks,
            "stations": {},
            "physical_qualification": "NOT_QUALIFIED",
            "status": "DIAGNOSTIC_ONLY",
        }
        stationarity_all = True
        for name, values in stations.items():
            data = values[discard:]
            # Exact per-axis power-of-two scaling: means, covariances and
            # spectra of huge-but-representable series stay finite, and a
            # truly unrepresentable statistic is rejected, never promoted
            # to inf/NaN in the report.
            exponents = np.array(
                [
                    math.frexp(float(np.max(np.abs(data[:, j]))))[1]
                    if np.any(data[:, j])
                    else 0
                    for j in range(data.shape[1])
                ]
            )
            scaled = np.ldexp(data, -exponents)
            mean_scaled = np.mean(scaled, axis=0)
            centered = scaled - mean_scaled
            # A constant axis has exactly zero fluctuation: the rounding
            # residue of its scaled mean must not be amplified by the
            # rescale into a fictitious variance.
            constant = np.ptp(data, axis=0) == 0
            if np.any(constant):
                centered[:, constant] = 0.0
                mean_scaled[constant] = scaled[0, constant]
            covariance_scaled = centered.T @ centered / (n - 1)
            rms_scaled = np.sqrt(np.maximum(0, np.diag(covariance_scaled)))
            mean = [
                float(data[0, j])
                if constant[j]
                else _rescale(float(mean_scaled[j]), int(exponents[j]))
                for j in range(len(axes))
            ]
            rms = [
                0.0
                if constant[j]
                else _rescale(float(rms_scaled[j]), int(exponents[j]))
                for j in range(len(axes))
            ]

            covariance = [
                [
                    0.0
                    if constant[i] or constant[j]
                    else _rescale(
                        float(covariance_scaled[i, j]),
                        int(exponents[i]) + int(exponents[j]),
                    )
                    for j in range(len(axes))
                ]
                for i in range(len(axes))
            ]

            drift = {}
            neff = {}
            for j, axis in enumerate(axes):
                block_means = np.array(
                    [
                        np.mean(section[:, j])
                        for section in np.array_split(scaled, blocks)
                    ]
                )
                # Dimensionally consistent: normalize by mean magnitude when
                # present, otherwise fluctuation RMS at a near-zero mean
                # station. No absolute floor: it would crush the relative
                # drift of a genuinely tiny signal.
                scale = max(abs(float(mean_scaled[j])), float(rms_scaled[j]))
                drift[axis] = (
                    float((np.max(block_means) - np.min(block_means)) / scale)
                    if scale > 0 and not constant[j]
                    else 0.0
                )
                neff[axis] = _independent_count(scaled[:, j])
            stationary = all(v <= max_relative_drift for v in drift.values()) and all(
                v >= min_effective for v in neff.values()
            )
            stationarity_all &= stationary
            frequencies, power_scaled = _psd(scaled[:, 0], step)
            power = (
                np.zeros_like(power_scaled)
                if constant[0]
                else np.ldexp(power_scaled, 2 * int(exponents[0]))
            )
            item = {
                "mean": dict(zip(axes, mean)),
                "rms": dict(zip(axes, rms)),
                "reynolds_uv_m2_s2": covariance[0][1],
                "reynolds_uu_m2_s2": covariance[0][0],
                "reynolds_vv_m2_s2": covariance[1][1],
                "reynolds_ww_m2_s2": covariance[2][2],
                "maximum_block_mean_drift": drift,
                "effective_samples_estimate": neff,
                "stationary_at_declared_gates": bool(stationary),
                "spectrum_u_x": {
                    "frequencies_hz": [float(x) for x in frequencies],
                    "psd_m2_s": [float(x) for x in power],
                    "window": "Hann",
                    "estimator": "single_periodogram",
                    "spectral_uncertainty": "NOT_ESTIMATED_SINGLE_RECORD",
                },
            }
            if thermal:
                item["turbulent_heat_flux_uT_mK_s"] = covariance[0][3]
                item["turbulent_heat_flux_vT_mK_s"] = covariance[1][3]
                item["temperature_variance_K2"] = covariance[3][3]
            report["stations"][name] = item
        report["all_stations_stationary_at_declared_gates"] = bool(stationarity_all)
        report["status"] = (
            "STATISTICS_READY_NOT_PHYSICALLY_QUALIFIED"
            if stationarity_all
            else "INCOMPLETE_TIME_STATISTICS"
        )
    _require_finite_report(report)
    return report


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--samples", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--discard-first", type=int, default=0)
    p.add_argument("--minimum-samples", type=int, default=64)
    p.add_argument("--minimum-independent-samples", type=int, default=20)
    p.add_argument("--max-block-mean-drift", type=float, default=0.15)
    p.add_argument("--require-stationary", action="store_true")
    args = p.parse_args()
    try:
        result = compute(
            args.samples,
            discard=args.discard_first,
            min_samples=args.minimum_samples,
            min_effective=args.minimum_independent_samples,
            max_relative_drift=args.max_block_mean_drift,
        )
    except (TimeseriesError, OSError, OverflowError, ValueError) as exc:
        result = {
            "status": "INCOMPLETE_TIME_STATISTICS",
            "physical_qualification": "NOT_QUALIFIED",
            "error": str(exc),
        }
    payload = json.dumps(result, allow_nan=False, indent=2) + "\n"
    created = False
    try:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        # Never overwrite: an existing output (including the input samples
        # or a symlink target) is evidence, not a scratch file.
        descriptor = os.open(
            args.output,
            os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NONBLOCK,
            0o644,
        )
        created = True
        with os.fdopen(descriptor, "w", encoding="utf-8", newline="") as stream:
            stream.write(payload)
    except OSError as exc:
        if created:
            try:
                args.output.unlink()
            except OSError:
                pass
        print(f"TH timeseries diagnostics FAIL: {exc}", file=sys.stderr)
        return 2
    print(f"{result['status']} (physical qualification: NOT_QUALIFIED)")
    if "error" in result:
        print(result["error"])
        return 2
    return (
        0
        if not args.require_stationary
        or result["all_stations_stationary_at_declared_gates"]
        else 2
    )


if __name__ == "__main__":
    raise SystemExit(main())
