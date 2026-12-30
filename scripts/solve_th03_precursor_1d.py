#!/usr/bin/env python3
"""Experimental 1-D *fully developed channel* SST-2003 precursor for TH-03.

Solves finite-volume balances for U, k and omega at fixed bulk flow.
This is deliberately NOT a measured Driver--Seegmiller inflow profile, nor
an x-marching growing boundary layer. Its discrete equations, corrections,
iteration changes, and bulk flow must all pass before exporting the state.

Smooth-wall FV boundary conditions use U=k=0 and the original CFDX omega
face Dirichlet convention 6 nu/(beta1*d_1**2). It never silently substitutes
the unrelated NASA first-centre factor 60 prescription.

Controls, SST coefficients, FV geometry/coefficients and state arrays are
validated fail-closed (exact types, finite values, bounded ranges); hostile
or corrupt inputs raise ``ValueError`` instead of being coerced, truncated
or silently floored. The CLI exports the profile only when the discrete
equations converged on a wall-resolved grid, creates the output exclusively
(an existing file, symlink, hardlink or FIFO is never truncated) and
returns exit code 2 with a clean message on any refusal.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
import unicodedata
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from scipy.linalg import solve_banded

from scripts.generate_th03_openfoam_blockmesh import NU, VELOCITY, H


@dataclass(frozen=True)
class PrecursorControls:
    n_cells: int = 192
    stretch: float = 4.0
    max_iterations: int = 2500
    tolerance: float = 2e-7
    damping: float = 0.25
    bulk_velocity: float = VELOCITY
    height: float = 8.0 * H
    beta_star: float = 0.09
    beta1: float = 0.075
    beta2: float = 0.0828
    gamma1: float = 5.0 / 9.0
    gamma2: float = 0.44
    a1: float = 0.31
    sigma_k1: float = 0.85
    sigma_k2: float = 1.0
    sigma_w1: float = 0.5
    sigma_w2: float = 0.856
    production_limiter: float = 10.0
    k_floor: float = 1.0e-10
    omega_floor: float = 1.0e-10


def _is_finite_number(value: object) -> bool:
    if type(value) not in (int, float):
        return False
    try:
        return math.isfinite(value)
    except OverflowError:
        return False


# (attribute, lower bound, upper bound, lower bound inclusive). Upper bounds
# are generous physical caps: they only exclude scales/coefficients whose
# products overflow float64 or that no SST channel precursor can use.
_CONTROL_RANGES = (
    ("stretch", 0.0, 10.0, True),
    ("tolerance", 0.0, 1e-3, False),
    ("damping", 0.0, 1.0, False),
    ("bulk_velocity", 1e-6, 1000.0, True),
    ("height", 1e-9, 100.0, True),
    ("beta_star", 0.0, 1.0, False),
    ("beta1", 0.0, 1.0, False),
    ("beta2", 0.0, 1.0, False),
    ("gamma1", 0.0, 10.0, False),
    ("gamma2", 0.0, 10.0, False),
    ("a1", 0.0, 1.0, False),
    ("sigma_k1", 0.0, 10.0, False),
    ("sigma_k2", 0.0, 10.0, False),
    ("sigma_w1", 0.0, 10.0, False),
    ("sigma_w2", 0.0, 10.0, False),
    ("production_limiter", 0.0, 1000.0, False),
    ("k_floor", 1e-30, 100.0, True),
    ("omega_floor", 1e-30, 1e6, True),
)


def _validate_controls(c: object) -> PrecursorControls:
    if type(c) is not PrecursorControls:
        raise ValueError("invalid 1D precursor controls: exact type required")
    if type(c.n_cells) is not int or not 8 <= c.n_cells <= 4096:
        raise ValueError("invalid 1D precursor controls: n_cells")
    if type(c.max_iterations) is not int or not 1 <= c.max_iterations <= 100_000:
        raise ValueError("invalid 1D precursor controls: max_iterations")
    for name, low, high, low_inclusive in _CONTROL_RANGES:
        value = getattr(c, name)
        if not _is_finite_number(value):
            raise ValueError(f"invalid 1D precursor controls: {name}")
        above_low = value >= low if low_inclusive else value > low
        # stretch keeps its historical strict upper bound.
        below_high = value < high if name == "stretch" else value <= high
        if not (above_low and below_high):
            raise ValueError(f"invalid 1D precursor controls: {name}")
    return c


def _float_array(value: object) -> np.ndarray | None:
    """Exact numeric 1-D array as finite float64, or None if not clean.

    Plain ``numpy.ndarray`` of float/int kind and list/tuple of exact
    int/float are accepted (the forms existing callers use); strings,
    bools, complex values, objects and subclasses are not coerced.
    """
    if type(value) is np.ndarray:
        if value.ndim != 1 or value.dtype.kind not in "fiu":
            return None
        with np.errstate(over="ignore", invalid="ignore"):
            array = value.astype(np.float64)
    elif type(value) in (list, tuple):
        if not all(_is_finite_number(item) for item in value):
            return None
        array = np.array(value, dtype=np.float64)
    else:
        return None
    if not np.isfinite(array).all():
        return None
    return array


def _scalar(value: object) -> float | None:
    return float(value) if _is_finite_number(value) else None


def grid(c: PrecursorControls):
    _validate_controls(c)
    xi = np.linspace(0.0, 1.0, c.n_cells + 1)
    if c.stretch > 1.0e-12:
        edges = c.height * (
            0.5 + 0.5 * np.tanh(c.stretch * (2.0 * xi - 1.0)) / np.tanh(c.stretch)
        )
    else:
        edges = c.height * xi
    y = 0.5 * (edges[:-1] + edges[1:])
    if not (
        np.isfinite(edges).all()
        and np.all(np.diff(edges) > 0.0)
        and np.all((y > edges[:-1]) & (y < edges[1:]))
    ):
        raise ValueError("invalid 1D precursor controls: degenerate grid")
    return edges, y


def fv_diffusion(edges, y, gamma, sink, source, bc0, bc1, *, wall_gamma=None):
    """Return SPD M-matrix solution for -div(G grad f)+S_p*f=S_u.

    Coefficients are integrated over each finite volume; the residual uses
    the SAME physical FV operator including the exact boundary source.
    """
    edges = _float_array(edges)
    y = _float_array(y)
    gamma = _float_array(gamma)
    sink = _float_array(sink)
    source = _float_array(source)
    bc0 = _scalar(bc0)
    bc1 = _scalar(bc1)
    if wall_gamma is not None:
        wall_gamma = _scalar(wall_gamma)
        if wall_gamma is None:
            raise ValueError("non-physical FV coefficients: wall_gamma")
    if (
        edges is None
        or y is None
        or gamma is None
        or sink is None
        or source is None
        or bc0 is None
        or bc1 is None
        or (wall_gamma is not None and wall_gamma <= 0.0)
        or len(y) < 1
        or edges.shape != (len(y) + 1,)
        or not gamma.shape == sink.shape == source.shape == y.shape
        or not np.all(np.diff(edges) > 0.0)
        or not np.all((y > edges[:-1]) & (y < edges[1:]))
        or not np.all(gamma > 0)
        or not np.all(sink >= 0)
    ):
        raise ValueError("non-physical FV coefficients")
    n = len(y)
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        face = 1.0 / (
            (edges[1:-1] - y[:-1]) / gamma[:-1] + (y[1:] - edges[1:-1]) / gamma[1:]
        )
        # Face conductance is Gamma_f / centre-centre distance and equals
        # 1/(d_owner/Gamma_owner + d_neighbor/Gamma_neighbor).
        wall = gamma[0] if wall_gamma is None else wall_gamma
        walltop = gamma[-1] if wall_gamma is None else wall_gamma
        lcoef = wall / (y[0] - edges[0])
        rcoef = walltop / (edges[-1] - y[-1])
        volumes = np.diff(edges)
        diagonal = np.zeros(n, float)
        diagonal[0] += lcoef
        diagonal[-1] += rcoef
        diagonal[:-1] += face
        diagonal[1:] += face
        diagonal += sink * volumes
        rhs = source * volumes
        rhs[0] += lcoef * bc0
        rhs[-1] += rcoef * bc1
    if not (
        np.isfinite(face).all()
        and np.all(face > 0.0)
        and math.isfinite(lcoef)
        and lcoef > 0.0
        and math.isfinite(rcoef)
        and rcoef > 0.0
        and np.isfinite(diagonal).all()
        and np.isfinite(rhs).all()
    ):
        raise ValueError("non-physical FV coefficients: overflow")
    band = np.zeros((3, n))
    band[1] = diagonal
    band[0, 1:] = -face
    band[2, :-1] = -face
    try:
        sol = solve_banded(
            (1, 1),
            band,
            rhs,
            overwrite_ab=False,
            overwrite_b=False,
            check_finite=True,
        )
    except (ValueError, np.linalg.LinAlgError) as exc:
        raise ValueError("non-physical FV coefficients: singular system") from exc
    if not np.isfinite(sol).all():
        raise ValueError("non-physical FV coefficients: non-finite solution")
    return sol, (diagonal, face, rhs)


def residual(f, operator):
    f = _float_array(f)
    if f is None or len(f) < 1 or type(operator) not in (tuple, list):
        raise ValueError("non-physical FV residual")
    if len(operator) != 3:
        raise ValueError("non-physical FV residual")
    diag, off, rhs = (_float_array(part) for part in operator)
    if (
        diag is None
        or off is None
        or rhs is None
        or diag.shape != f.shape
        or rhs.shape != f.shape
        or off.shape != (len(f) - 1,)
    ):
        raise ValueError("non-physical FV residual")
    with np.errstate(over="ignore", invalid="ignore"):
        r = diag * f - rhs
        r[:-1] -= off * f[1:]
        r[1:] -= off * f[:-1]
    if not np.isfinite(r).all():
        raise ValueError("non-physical FV residual: overflow")
    return r


def state_terms(y, U, k, omega, c):
    _validate_controls(c)
    y = _float_array(y)
    U = _float_array(U)
    k = _float_array(k)
    omega = _float_array(omega)
    if (
        y is None
        or U is None
        or k is None
        or omega is None
        or len(y) < 3
        or not U.shape == k.shape == omega.shape == y.shape
        or not np.all(np.diff(y) > 0.0)
        or not np.all((y > 0.0) & (y < c.height))
        or not np.all(k >= 0.0)
        or not np.all(omega >= 0.0)
    ):
        raise ValueError("non-physical 1D SST state")
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        d = np.minimum(y, c.height - y)
        Ugrad = np.gradient(U, y, edge_order=2)
        kg = np.gradient(k, y, edge_order=2)
        wg = np.gradient(omega, y, edge_order=2)
        cross_grad = kg * wg
        wi = np.maximum(omega, c.omega_floor)
        ki = np.maximum(k, c.k_floor)
        cd = np.maximum(2.0 * c.sigma_w2 / wi * cross_grad, 1e-10)
        arg1 = np.minimum(
            np.maximum(np.sqrt(ki) / (c.beta_star * wi * d), 500.0 * NU / (d * d * wi)),
            4.0 * c.sigma_w2 * ki / (cd * d * d),
        )
        arg2 = np.maximum(
            2.0 * np.sqrt(ki) / (c.beta_star * wi * d), 500.0 * NU / (d * d * wi)
        )
        f1 = np.tanh(np.minimum(arg1, 30.0) ** 4)
        f2 = np.tanh(np.minimum(arg2, 30.0) ** 2)
        nut = c.a1 * ki / np.maximum(c.a1 * wi, np.abs(Ugrad) * f2)
        production = np.minimum(
            nut * Ugrad * Ugrad, c.production_limiter * c.beta_star * ki * wi
        )
        sigk = f1 * c.sigma_k1 + (1.0 - f1) * c.sigma_k2
        sigw = f1 * c.sigma_w1 + (1.0 - f1) * c.sigma_w2
        beta = f1 * c.beta1 + (1.0 - f1) * c.beta2
        gamma = f1 * c.gamma1 + (1.0 - f1) * c.gamma2
        cross = 2.0 * (1.0 - f1) * c.sigma_w2 / wi * cross_grad
    terms = {
        "d": d,
        "grad": Ugrad,
        "f1": f1,
        "f2": f2,
        "nut": nut,
        "production": production,
        "sigk": sigk,
        "sigw": sigw,
        "beta": beta,
        "gamma": gamma,
        "cross": cross,
    }
    if not all(np.isfinite(value).all() for value in terms.values()):
        raise ValueError("non-physical 1D SST state: non-finite terms")
    return terms


_DEFAULT_PRECURSOR_CONTROLS = PrecursorControls()


def solve_precursor(c: PrecursorControls = _DEFAULT_PRECURSOR_CONTROLS):
    edges, y = grid(c)
    eta = y / c.height
    U = 6.0 * c.bulk_velocity * eta * (1.0 - eta)
    k = np.maximum(
        c.k_floor, 1.5 * (0.06 * c.bulk_velocity) ** 2 * np.sin(np.pi * eta) ** 2
    )
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        omega = np.maximum(
            c.omega_floor,
            np.maximum(200.0, 6.0 * NU / (c.beta1 * np.minimum(y, c.height - y) ** 2)),
        )
        omega_wall_l = float(6.0 * NU / (c.beta1 * y[0] ** 2))
        omega_wall_r = float(6.0 * NU / (c.beta1 * (c.height - y[-1]) ** 2))
    if not (
        np.isfinite(U).all()
        and np.isfinite(k).all()
        and np.isfinite(omega).all()
        and np.all(k > 0.0)
        and np.all(omega > 0.0)
        and math.isfinite(omega_wall_l)
        and omega_wall_l > 0.0
        and math.isfinite(omega_wall_r)
        and omega_wall_r > 0.0
    ):
        raise ArithmeticError("nonphysical 1D SST initial state")
    pressure_gradient = 0.0
    passed = False
    diagnostics = {}
    for it in range(1, c.max_iterations + 1):
        terms = state_terms(y, U, k, omega, c)
        # Solve omega, then k, then U. Use local implicit destruction, not
        # explicit negative destruction that can violate the M-matrix.
        omega_prod = terms["gamma"] * np.where(
            terms["nut"] > 0, terms["production"] / np.maximum(terms["nut"], 1e-40), 0.0
        )
        source_w = omega_prod + np.maximum(terms["cross"], 0.0)
        sink_w = terms["beta"] * omega + np.maximum(-terms["cross"], 0.0) / np.maximum(
            omega, c.omega_floor
        )
        omega_solve, _opw = fv_diffusion(
            edges,
            y,
            NU + terms["sigw"] * terms["nut"],
            sink_w,
            source_w,
            omega_wall_l,
            omega_wall_r,
            wall_gamma=NU,
        )
        omega_solve = np.maximum(omega_solve, c.omega_floor)
        new_w = (1.0 - c.damping) * omega + c.damping * omega_solve
        # Updated omega and blending before reassembling k.
        updated = state_terms(y, U, k, new_w, c)
        k_solve, _opk = fv_diffusion(
            edges,
            y,
            NU + updated["sigk"] * updated["nut"],
            c.beta_star * new_w,
            updated["production"],
            0.0,
            0.0,
            wall_gamma=NU,
        )
        k_solve = np.maximum(k_solve, c.k_floor)
        new_k = (1.0 - c.damping) * k + c.damping * k_solve
        ku = state_terms(y, U, new_k, new_w, c)
        Ubase, _opU = fv_diffusion(
            edges,
            y,
            NU + ku["nut"],
            np.zeros_like(y),
            np.ones_like(y),
            0.0,
            0.0,
            wall_gamma=NU,
        )
        avg = np.sum(Ubase * np.diff(edges)) / c.height
        if not np.isfinite(avg) or avg <= 0.0:
            raise ArithmeticError("1D U solve has invalid bulk response")
        pressure_gradient = c.bulk_velocity / avg
        if not math.isfinite(pressure_gradient) or pressure_gradient <= 0.0:
            raise ArithmeticError("1D U solve has invalid bulk response")
        new_U = (1.0 - c.damping) * U + c.damping * pressure_gradient * Ubase
        change = max(
            float(np.max(np.abs(new_U - U)) / c.bulk_velocity),
            float(np.max(np.abs(new_k - k) / np.maximum(1.0, new_k))),
            float(np.max(np.abs(new_w - omega) / np.maximum(1.0, new_w))),
        )
        if not math.isfinite(change):
            raise ArithmeticError("nonphysical 1D SST iterate")
        U, k, omega = new_U, new_k, new_w
        if not (
            np.isfinite(U).all()
            and np.isfinite(k).all()
            and np.isfinite(omega).all()
            and np.all(k > 0.0)
            and np.all(omega > 0.0)
        ):
            raise ArithmeticError("nonphysical 1D SST iterate")
        if it == 1 or it % 25 == 0 or change < 1e-6:
            # Nonlinear reassembled FV residual: frozen-source linear residual
            # alone would be invalid here. Include actual k*omega and cross.
            tt = state_terms(y, U, k, omega, c)
            _, oU = fv_diffusion(
                edges,
                y,
                NU + tt["nut"],
                np.zeros_like(y),
                np.full_like(y, pressure_gradient),
                0.0,
                0.0,
                wall_gamma=NU,
            )
            _, ok = fv_diffusion(
                edges,
                y,
                NU + tt["sigk"] * tt["nut"],
                c.beta_star * omega,
                tt["production"],
                0.0,
                0.0,
                wall_gamma=NU,
            )
            sw = (
                tt["gamma"]
                * np.where(
                    tt["nut"] > 0, tt["production"] / np.maximum(tt["nut"], 1e-40), 0.0
                )
                + tt["cross"]
            )
            _, ow = fv_diffusion(
                edges,
                y,
                NU + tt["sigw"] * tt["nut"],
                tt["beta"] * omega,
                sw,
                omega_wall_l,
                omega_wall_r,
                wall_gamma=NU,
            )

            def scaled_defect(f, op):
                r = residual(f, op)
                diag, off, rhs = op
                # Discrete rowwise residual normalized by maximum row action.
                with np.errstate(over="ignore", invalid="ignore"):
                    scale = np.abs(diag * f) + np.abs(rhs)
                    scale[:-1] += np.abs(off * f[1:])
                    scale[1:] += np.abs(off * f[:-1])
                if not np.isfinite(scale).all():
                    # An overflowed row action must never read as defect 0.
                    return math.inf
                return float(np.max(np.abs(r) / np.maximum(scale, 1e-30)))

            diagnostics = {
                "iteration": it,
                "update_relative": change,
                "U_equation_defect": scaled_defect(U, oU),
                "k_equation_defect": scaled_defect(k, ok),
                "omega_equation_defect": scaled_defect(omega, ow),
                "bulk_velocity_m_s": float(np.dot(U, np.diff(edges)) / c.height),
                "mean_velocity_error": float(
                    abs(np.dot(U, np.diff(edges)) / c.height - c.bulk_velocity)
                    / c.bulk_velocity
                ),
                "momentum_pressure_source_m_s2": float(pressure_gradient),
                "minimum_k": float(k.min()),
                "minimum_omega": float(omega.min()),
                "maximum_nut_over_nu": float(tt["nut"].max() / NU),
                "omega_face_left": float(omega_wall_l),
                "omega_face_right": float(omega_wall_r),
            }
            if change <= c.tolerance and all(
                diagnostics[x] <= c.tolerance
                for x in (
                    "U_equation_defect",
                    "k_equation_defect",
                    "omega_equation_defect",
                    "mean_velocity_error",
                )
            ):
                passed = True
                break
    # Independent resolved-wall gate: smooth-wall low-Re SST should not
    # claim a verified precursor when the first cell is in the log layer.
    utau0 = math.sqrt(NU * max(U[0], 0.0) / y[0])
    utau1 = math.sqrt(NU * max(U[-1], 0.0) / (c.height - y[-1]))
    yplus0 = utau0 * y[0] / NU
    yplus1 = utau1 * (c.height - y[-1]) / NU
    diagnostics["first_cell_yplus_left"] = float(yplus0)
    diagnostics["first_cell_yplus_right"] = float(yplus1)
    diagnostics["cf_left"] = float(2.0 * utau0**2 / c.bulk_velocity**2)
    diagnostics["cf_right"] = float(2.0 * utau1**2 / c.bulk_velocity**2)
    diagnostics["discrete_equations_converged"] = bool(passed)
    diagnostics["wall_resolved"] = bool(max(yplus0, yplus1) <= 1.0)
    diagnostics["converged"] = bool(passed and diagnostics["wall_resolved"])
    diagnostics["configuration"] = asdict(c)
    return {
        "edges": edges,
        "y": y,
        "U": U,
        "k": k,
        "omega": omega,
        "diagnostics": diagnostics,
    }


_COUNT_PATTERN = re.compile(r"(?:0|[1-9][0-9]{0,9})")
_MAX_PATH_CHARS = 4096


def _checked_count(text: object, label: str, low: int, high: int) -> int:
    if type(text) is not str or _COUNT_PATTERN.fullmatch(text) is None:
        raise ValueError(f"invalid --{label}: canonical decimal count required")
    value = int(text)
    if not low <= value <= high:
        raise ValueError(f"invalid --{label}: must be within [{low}, {high}]")
    return value


def _output_path_text(value: object) -> str:
    if type(value) is str:
        text = value
    elif type(value) is Path:
        text = str(value)
    else:
        raise ValueError("invalid --output path")
    if (
        not text
        or len(text) > _MAX_PATH_CHARS
        or text != text.strip()
        or text in (".", "..", "/")
        or text.startswith("//")
        or text.endswith("/")
        or any(
            unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
            for char in text
        )
        or any(len(part.encode("utf-8")) > 255 for part in text.split("/"))
    ):
        raise ValueError("invalid --output path")
    return text


def _write_profile(path: str, payload: str) -> None:
    """Create the profile exclusively; existing evidence is never truncated."""
    parent = os.path.dirname(path)
    if parent:
        try:
            os.makedirs(parent, exist_ok=True)
        except OSError as exc:
            raise ValueError("output directory cannot be created") from exc
    try:
        descriptor = os.open(
            path, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NONBLOCK, 0o644
        )
    except FileExistsError as exc:
        raise ValueError(
            "output already exists; refusing to overwrite precursor profile"
        ) from exc
    except OSError as exc:
        raise ValueError("output cannot be created") from exc
    created = os.fstat(descriptor)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
    except BaseException:
        # Remove only the partial profile we just created, if still ours.
        try:
            current = os.stat(path)
            if (created.st_dev, created.st_ino) == (current.st_dev, current.st_ino):
                os.unlink(path)
        except OSError:
            pass
        raise


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", default="192")
    parser.add_argument("--iterations", default="2500")
    parser.add_argument("--output", required=True)
    args = parser.parse_args(argv)
    try:
        controls = PrecursorControls(
            n_cells=_checked_count(args.cells, "cells", 8, 4096),
            max_iterations=_checked_count(args.iterations, "iterations", 1, 100_000),
        )
        output = _output_path_text(args.output)
        if os.path.lexists(output):
            raise ValueError(
                "output already exists; refusing to overwrite precursor profile"
            )
        result = solve_precursor(controls)
    except (ArithmeticError, OSError, ValueError) as exc:
        print(f"TH-03 1D precursor ERROR: {exc}", file=sys.stderr)
        return 2
    diagnostics = result["diagnostics"]
    try:
        diagnostics_text = json.dumps(diagnostics, indent=2, allow_nan=False)
    except ValueError:
        diagnostics_text = None
    if not diagnostics["converged"]:
        # Refuse the physical profile export: nothing is written, not even
        # the parent directories.
        if diagnostics_text is not None:
            print(diagnostics_text)
        print(
            "PRECURSOR_1D_NOT_CONVERGED: refuse physical profile export",
            file=sys.stderr,
        )
        return 2
    try:
        if diagnostics_text is None:
            raise ValueError("diagnostics are not strict JSON")
        payload = (
            json.dumps(
                {
                    "y": result["y"].tolist(),
                    "U": result["U"].tolist(),
                    "k": result["k"].tolist(),
                    "omega": result["omega"].tolist(),
                    "diagnostics": diagnostics,
                },
                indent=2,
                allow_nan=False,
            )
            + "\n"
        )
        _write_profile(output, payload)
    except (OSError, ValueError) as exc:
        print(f"TH-03 1D precursor ERROR: {exc}", file=sys.stderr)
        return 2
    print(diagnostics_text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
