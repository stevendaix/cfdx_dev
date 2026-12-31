"""Fail-closed validation for the TH-03 1-D SST precursor script.

Regression coverage for hostile controls/coefficients, FV geometry and
coercions, non-finite state terms, and the CLI export contract: a
non-converged profile must never be written, and an existing output must
never be truncated (directly, through a symlink, or through a hardlink).
"""

import json
import os
from dataclasses import replace

import numpy as np
import pytest

from scripts import solve_th03_precursor_1d as precursor
from scripts.solve_th03_precursor_1d import (
    PrecursorControls,
    fv_diffusion,
    grid,
    main,
    residual,
    solve_precursor,
    state_terms,
)

NAN = float("nan")
INF = float("inf")


class _FloatSubclass(float):
    pass


class _IntSubclass(int):
    pass


class _ControlsSubclass(PrecursorControls):
    pass


@pytest.mark.parametrize(
    "kwargs",
    [
        {"n_cells": 192.0},
        {"n_cells": "192"},
        {"n_cells": True},
        {"n_cells": _IntSubclass(192)},
        {"n_cells": np.int64(192)},
        {"n_cells": 7},
        {"n_cells": 4097},
        {"stretch": True},
        {"stretch": "4"},
        {"stretch": _FloatSubclass(4.0)},
        {"stretch": np.float64(4.0)},
        {"stretch": NAN},
        {"stretch": -0.1},
        {"stretch": 10.0},
        {"max_iterations": 2.5},
        {"max_iterations": True},
        {"max_iterations": 0},
        {"max_iterations": 100_001},
        {"max_iterations": 10**18},
        {"tolerance": 0.0},
        {"tolerance": 1e-2},
        {"tolerance": NAN},
        {"damping": 0.0},
        {"damping": 1.5},
        {"damping": NAN},
        {"bulk_velocity": 0.0},
        {"bulk_velocity": -44.2},
        {"bulk_velocity": INF},
        {"bulk_velocity": 1e308},
        {"bulk_velocity": "44.2"},
        {"height": 0.0},
        {"height": -0.1},
        {"height": INF},
        {"height": 1e308},
        {"beta_star": 0.0},
        {"beta_star": -0.09},
        {"beta_star": NAN},
        {"beta_star": 2.0},
        {"beta1": 0.0},
        {"beta1": NAN},
        {"beta2": -0.0828},
        {"gamma1": 0.0},
        {"gamma1": INF},
        {"gamma2": -0.44},
        {"a1": 0.0},
        {"a1": -0.31},
        {"a1": 2.0},
        {"sigma_k1": 0.0},
        {"sigma_k2": -1.0},
        {"sigma_w1": -100.0},
        {"sigma_w2": NAN},
        {"production_limiter": 0.0},
        {"production_limiter": -1.0},
        {"production_limiter": NAN},
        {"k_floor": 0.0},
        {"k_floor": -1.0},
        {"k_floor": NAN},
        {"omega_floor": 0.0},
        {"omega_floor": -1.0},
        {"omega_floor": INF},
    ],
)
def test_invalid_controls_rejected(kwargs):
    with pytest.raises(ValueError, match="invalid 1D precursor controls"):
        grid(PrecursorControls(**kwargs))


@pytest.mark.parametrize("bad", [None, {}, "controls", 192, []])
def test_non_controls_rejected(bad):
    with pytest.raises(ValueError, match="invalid 1D precursor controls"):
        grid(bad)
    with pytest.raises(ValueError, match="invalid 1D precursor controls"):
        solve_precursor(bad)


def test_controls_subclass_rejected():
    with pytest.raises(ValueError, match="invalid 1D precursor controls"):
        grid(_ControlsSubclass())


def test_valid_control_edges_accepted():
    edges, y = grid(
        PrecursorControls(
            n_cells=8,
            stretch=0,
            max_iterations=100_000,
            tolerance=1e-3,
            damping=1,
        )
    )
    assert len(y) == 8
    assert np.all(np.diff(edges) > 0)
    edges, y = grid(PrecursorControls(n_cells=4096, stretch=9.99))
    assert len(y) == 4096
    assert np.all(np.diff(edges) > 0)
    assert np.all((y > edges[:-1]) & (y < edges[1:]))


def test_solve_rejects_extreme_scales_cleanly():
    with pytest.raises(ValueError, match="invalid 1D precursor controls"):
        solve_precursor(PrecursorControls(n_cells=16, bulk_velocity=1e308))
    with pytest.raises(ValueError):
        solve_precursor(PrecursorControls(n_cells=16, height=1e-300))


def _fv_args(n=16):
    edges, y = grid(PrecursorControls(n_cells=n))
    return edges, y, np.ones(n), np.zeros(n), np.ones(n)


@pytest.mark.parametrize(
    "wall_gamma", [-1.0, 0.0, NAN, INF, "1", True, [1.0], np.float64(1.0)]
)
def test_fv_diffusion_rejects_invalid_wall_gamma(wall_gamma):
    edges, y, gamma, sink, source = _fv_args()
    with pytest.raises(ValueError, match="non-physical FV"):
        fv_diffusion(edges, y, gamma, sink, source, 0.0, 0.0, wall_gamma=wall_gamma)


@pytest.mark.parametrize(
    "gamma",
    [
        ["1"] * 16,
        [True] * 16,
        np.full(16, 1 + 2j),
        np.zeros(16),
        -np.ones(16),
        np.full(16, NAN),
        np.full(16, INF),
        np.ones((16, 1)),
        np.ones(15),
        "gamma",
        None,
    ],
)
def test_fv_diffusion_rejects_invalid_gamma(gamma):
    edges, y, _, sink, source = _fv_args()
    with pytest.raises(ValueError, match="non-physical FV"):
        fv_diffusion(edges, y, gamma, sink, source, 0.0, 0.0)


@pytest.mark.parametrize("bc", ["1", True, NAN, INF, [1.0], np.array([1.0]), None])
def test_fv_diffusion_rejects_invalid_boundary_value(bc):
    edges, y, gamma, sink, source = _fv_args()
    with pytest.raises(ValueError, match="non-physical FV"):
        fv_diffusion(edges, y, gamma, sink, source, bc, 0.0)


def test_fv_diffusion_rejects_invalid_geometry():
    edges, y, gamma, sink, source = _fv_args()
    bad_edges = [
        edges[::-1].copy(),
        np.where(np.arange(17) == 3, NAN, edges),
        np.where(np.arange(17) == 3, edges[2], edges),
        [str(value) for value in edges],
        edges[:-1],
        "edges",
    ]
    for candidate in bad_edges:
        with pytest.raises(ValueError, match="non-physical FV"):
            fv_diffusion(candidate, y, gamma, sink, source, 0.0, 0.0)
    bad_y = [y + 10.0, np.full(16, y[0]), edges[:-1].copy(), y[::-1].copy(), "y"]
    for candidate in bad_y:
        with pytest.raises(ValueError, match="non-physical FV"):
            fv_diffusion(edges, candidate, gamma, sink, source, 0.0, 0.0)
    with pytest.raises(ValueError, match="non-physical FV"):
        fv_diffusion(np.array([0.0]), np.array([]), [], [], [], 0.0, 0.0)


def test_fv_diffusion_rejects_overflow_solution():
    edges, y, _, sink, _ = _fv_args()
    with pytest.raises(ValueError, match="non-physical FV"):
        fv_diffusion(edges, y, np.full(16, 1e-300), sink, np.full(16, 1e308), 0.0, 0.0)


def test_fv_diffusion_accepts_plain_numeric_forms():
    edges, y, gamma, sink, source = _fv_args()
    reference, _ = fv_diffusion(edges, y, gamma, sink, source, 0, 0, wall_gamma=1)
    for candidate in (
        np.ones(16, dtype=int),
        np.ones(16, dtype=np.float32),
        [1.0] * 16,
        (1,) * 16,
    ):
        sol, _ = fv_diffusion(edges, y, candidate, sink, source, 0.0, 0.0)
        assert np.allclose(sol, reference)
    sol, _ = fv_diffusion(
        np.array([0.0, 1.0]), np.array([0.5]), [1.0], [0.0], [1.0], 0.0, 0.0
    )
    assert sol == pytest.approx([0.25])


def _state_args(n=16):
    _, y = grid(PrecursorControls(n_cells=n))
    return y, np.linspace(0.0, 40.0, n), np.ones(n), np.full(n, 100.0)


def test_state_terms_rejects_nonphysical_state():
    y, u, k, omega = _state_args()
    controls = PrecursorControls()
    cases = [
        (y, u, -k, omega),
        (y, u, k, -omega),
        (y, np.where(np.arange(16) == 2, NAN, u), k, omega),
        (y, u, np.full(16, NAN), omega),
        (y, u, k, np.full(16, INF)),
        (np.full(16, y[0]), u, k, omega),
        (y[::-1].copy(), u, k, omega),
        (y - y[0], u, k, omega),
        (y + controls.height, u, k, omega),
        (y, u[:-1], k, omega),
        (y[:2], u[:2], k[:2], omega[:2]),
        (["y"] * 16, u, k, omega),
    ]
    for args in cases:
        with pytest.raises(ValueError, match="non-physical 1D SST state"):
            state_terms(*args, controls)
    with pytest.raises(ValueError, match="invalid 1D precursor controls"):
        state_terms(y, u, k, omega, None)


def test_state_terms_rejects_overflow_terms():
    y, u, _, _ = _state_args()
    with pytest.raises(ValueError, match="non-physical 1D SST state"):
        state_terms(y, u, np.full(16, 1e308), np.full(16, 1e-300), PrecursorControls())


def test_state_terms_nominal_finite():
    y, u, k, omega = _state_args()
    terms = state_terms(y, u, k, omega, PrecursorControls())
    for value in terms.values():
        assert np.isfinite(value).all()


def test_residual_validation():
    diag = np.ones(4)
    off = np.ones(3)
    rhs = np.zeros(4)
    assert residual(np.ones(4), (diag, off, rhs)) == pytest.approx(
        [0.0, -1.0, -1.0, 0.0]
    )
    bad = [
        (np.full(4, NAN), (diag, off, rhs)),
        (np.ones(3), (diag, off, rhs)),
        (["1"] * 4, (diag, off, rhs)),
        (np.ones(4), (diag, np.ones(4), rhs)),
        (np.ones(4), (diag, off)),
        (np.ones(4), None),
        (np.full(4, 1e308), (np.full(4, 1e308), off, rhs)),
    ]
    for f, operator in bad:
        with pytest.raises(ValueError, match="non-physical FV residual"):
            residual(f, operator)


def test_solve_is_deterministic_and_converged_nominal():
    controls = PrecursorControls(n_cells=96)
    first = solve_precursor(controls)
    second = solve_precursor(controls)
    assert first["diagnostics"]["converged"]
    assert np.array_equal(first["U"], second["U"])
    assert np.array_equal(first["k"], second["k"])
    assert np.array_equal(first["omega"], second["omega"])


def test_cli_nonconverged_writes_no_profile(tmp_path, capsys):
    output = tmp_path / "profile.json"
    code = main(["--cells", "16", "--iterations", "3", "--output", str(output)])
    captured = capsys.readouterr()
    assert code == 2
    assert not output.exists()
    assert "PRECURSOR_1D_NOT_CONVERGED" in captured.err
    diagnostics = json.loads(captured.out)
    assert diagnostics["converged"] is False


def test_cli_refuses_existing_output_before_solving(tmp_path, capsys, monkeypatch):
    output = tmp_path / "profile.json"
    output.write_text("SENTINEL\n", encoding="utf-8")

    def forbidden_solve(controls):  # pragma: no cover - must not run
        raise AssertionError("solve must not run when output exists")

    monkeypatch.setattr(precursor, "solve_precursor", forbidden_solve)
    code = main(["--output", str(output)])
    captured = capsys.readouterr()
    assert code == 2
    assert output.read_text(encoding="utf-8") == "SENTINEL\n"
    assert "already exists" in captured.err


def test_cli_refuses_symlink_hardlink_fifo_and_directory(tmp_path, capsys):
    target = tmp_path / "target.json"
    target.write_text("KEEP\n", encoding="utf-8")
    link = tmp_path / "link.json"
    link.symlink_to(target)
    dangling = tmp_path / "dangling.json"
    dangling.symlink_to(tmp_path / "missing.json")
    hard = tmp_path / "hard.json"
    os.link(target, hard)
    fifo = tmp_path / "fifo.json"
    os.mkfifo(fifo)
    for output in (link, dangling, hard, fifo, tmp_path):
        code = main(["--cells", "16", "--iterations", "3", "--output", str(output)])
        assert code == 2
    capsys.readouterr()
    assert target.read_text(encoding="utf-8") == "KEEP\n"
    assert not (tmp_path / "missing.json").exists()


def test_cli_converged_writes_strict_json_exclusively(tmp_path, capsys):
    output = tmp_path / "nested" / "profile.json"
    code = main(["--cells", "96", "--output", str(output)])
    captured = capsys.readouterr()
    assert code == 0
    payload = json.loads(output.read_text(encoding="utf-8"))
    assert payload["diagnostics"]["converged"] is True
    assert len(payload["y"]) == len(payload["U"]) == 96
    assert json.loads(captured.out)["converged"] is True
    # A second run refuses instead of truncating the certified profile.
    before = output.read_bytes()
    assert main(["--cells", "96", "--output", str(output)]) == 2
    capsys.readouterr()
    assert output.read_bytes() == before


def test_cli_nonconverged_creates_no_parent_directories(tmp_path, capsys):
    output = tmp_path / "new" / "sub" / "profile.json"
    code = main(["--cells", "16", "--iterations", "3", "--output", str(output)])
    capsys.readouterr()
    assert code == 2
    assert not (tmp_path / "new").exists()


@pytest.mark.parametrize(
    "argv",
    [
        ["--cells", "7"],
        ["--cells", "4097"],
        ["--cells", "1_92"],
        ["--cells", "+192"],
        ["--cells", "0192"],
        ["--cells", " 192"],
        ["--cells", "١٩٢"],
        ["--cells", "9" * 30],
        ["--cells", "abc"],
        ["--iterations", "0"],
        ["--iterations", "100001"],
        ["--iterations", "10**18"],
        ["--iterations", "-5"],
    ],
)
def test_cli_rejects_invalid_counts(tmp_path, capsys, argv):
    output = tmp_path / "profile.json"
    code = main([*argv, "--output", str(output)])
    captured = capsys.readouterr()
    assert code == 2
    assert not output.exists()
    assert "Traceback" not in captured.err


@pytest.mark.parametrize(
    "output",
    ["", ".", "..", "/", " profile.json", "profile.json ", "a\tb.json", "x" * 300],
)
def test_cli_rejects_invalid_output_path(tmp_path, capsys, monkeypatch, output):
    monkeypatch.chdir(tmp_path)
    code = main(["--cells", "16", "--iterations", "3", "--output", output])
    captured = capsys.readouterr()
    assert code == 2
    assert "Traceback" not in captured.err


def test_cli_output_parent_is_file(tmp_path, capsys):
    blocker = tmp_path / "blocker"
    blocker.write_text("file\n", encoding="utf-8")
    code = main(["--cells", "96", "--output", str(blocker / "profile.json")])
    captured = capsys.readouterr()
    assert code == 2
    assert "Traceback" not in captured.err


def test_replace_still_supported():
    controls = replace(PrecursorControls(), n_cells=160, stretch=0.0)
    _, y = grid(controls)
    assert len(y) == 160
