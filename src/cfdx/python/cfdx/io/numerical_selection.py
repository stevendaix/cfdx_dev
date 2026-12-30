"""Canonical N1 numerical selections for the Python adapter boundary.

The adapter layer owns translation from source-specific numerical names to the
stable CFDX registry configuration keys.  The solver must consume the canonical
selection, not these source-specific strings.
"""

from __future__ import annotations

from cfdx.io.schema import (
    NumericalScheme,
    NumericalSelection,
    NumericalSelectionConfig,
)

_GRADIENT_KEYS = {
    "green_gauss_cell": "numerics.gradient.gauss",
    "green_gauss": "numerics.gradient.gauss",
    "green_gauss_cell_based": "numerics.gradient.gauss",
    "green_gauss_vertex": "numerics.gradient.gauss_vertex",
    "green_gauss_node": "numerics.gradient.gauss_vertex",
    "least_squares": "numerics.gradient.least_squares",
    "weighted_least_squares": "numerics.gradient.weighted_least_squares",
}

_CONVECTION_KEYS = {
    "first_order": "numerics.convection.upwind",
    "upwind": "numerics.convection.upwind",
    "second_order_upwind": "numerics.convection.second_order_upwind",
    "central": "numerics.convection.central",
    "tvd_minmod": "numerics.convection.tvd.minmod",
    "tvd_vanleer": "numerics.convection.tvd.vanleer",
    "tvd_superbee": "numerics.convection.tvd.superbee",
    "tvd_vanalbada": "numerics.convection.tvd.vanalbada",
    "tvd_mc": "numerics.convection.tvd.mc",
}

_INTERPOLATION_KEYS = {
    "linear": "numerics.interpolation.linear",
    "upwind": "numerics.interpolation.upwind",
}

_TEMPORAL_KEYS = {
    "euler_explicit": "numerics.temporal.euler_explicit",
    "explicit_euler": "numerics.temporal.euler_explicit",
    "euler_implicit": "numerics.temporal.euler_implicit",
    "implicit_euler": "numerics.temporal.euler_implicit",
    "crank_nicolson": "numerics.temporal.crank_nicolson",
    "bdf2": "numerics.temporal.bdf2",
    "rk2": "numerics.temporal.rk2",
    "rk3": "numerics.temporal.rk3",
}

_PRESSURE_VELOCITY_KEYS = {
    "simple": "pressure_velocity.simple",
    "simplec": "pressure_velocity.simplec",
    "piso": "pressure_velocity.piso",
    "pimple": "pressure_velocity.pimple",
    "fractional_step": "pressure_velocity.fractional_step",
    "fractional step": "pressure_velocity.fractional_step",
    "coupled": "pressure_velocity.coupled",
}

_LINEAR_SOLVER_KEYS = {
    "cg": "linear.cg",
    "bicgstab": "linear.bicgstab",
    "gmres": "linear.gmres",
    "fgmres": "linear.fgmres",
}

_SCHUR_KEYS = {
    "block_local": "schur.block_local",
    "pcd": "schur.pcd",
    "lsc": "schur.lsc",
    "bfbt": "schur.bfbt",
    "simple": "schur.simple",
    "simplec": "schur.simplec",
}

_PRECONDITIONER_KEYS = {
    "native_amg": "preconditioner.native_amg",
    "amg": "preconditioner.native_amg",
    "smoothed_aggregation_amg": "preconditioner.smoothed_aggregation_amg",
    "native_fieldsplit": "preconditioner.native_fieldsplit",
    "coupled_block_schur": "preconditioner.coupled_block_schur",
    "pcd": "preconditioner.pcd",
    "mgr": "preconditioner.mgr",
    "braess_sarazin": "preconditioner.braess_sarazin",
}


def _normalise(value: object) -> str:
    # A non-string setting (only reachable by bypassing schema validation)
    # normalises to empty so build emits nothing and validate reports it,
    # instead of stringifying 123/None into a plausible-looking scheme.
    if not isinstance(value, str):
        return ""
    return " ".join(value.strip().lower().replace("-", "_").split())


def _add(
    cfg: NumericalSelectionConfig,
    family: str,
    value: str,
    mapping: dict[str, str],
) -> None:
    key = mapping.get(_normalise(value))
    if key is not None:
        cfg.entries.append(NumericalSelection(family=family, configuration_key=key))
        cfg.required_families.append(family)


def build_numerical_selection(numerics: NumericalScheme) -> NumericalSelectionConfig:
    """Translate normalized adapter numerics into canonical registry keys.

    Only values with a defined one-to-one mapping are emitted.  An unmapped
    source value is therefore never silently converted into a different
    numerical method.
    """
    cfg = NumericalSelectionConfig()

    _add(cfg, "gradient", numerics.gradient_operator, _GRADIENT_KEYS)
    _add(cfg, "convection", numerics.momentum_scheme, _CONVECTION_KEYS)
    _add(cfg, "interpolation", numerics.momentum_interpolation, _INTERPOLATION_KEYS)
    if _normalise(numerics.transient_scheme) not in ("", "steady"):
        _add(cfg, "temporal", numerics.transient_scheme, _TEMPORAL_KEYS)

    _add(cfg, "pressure_velocity", numerics.coupled_solver, _PRESSURE_VELOCITY_KEYS)
    if numerics.linear_solver:
        _add(cfg, "linear_solver", numerics.linear_solver, _LINEAR_SOLVER_KEYS)

    if numerics.coupled_schur:
        _add(cfg, "schur", numerics.coupled_schur, _SCHUR_KEYS)

    if numerics.preconditioner:
        _add(cfg, "preconditioner", numerics.preconditioner, _PRECONDITIONER_KEYS)

    # De-duplicate required families while preserving deterministic order.
    cfg.required_families = list(dict.fromkeys(cfg.required_families))
    return cfg


def validate_numerical_selection(numerics: NumericalScheme) -> list[str]:
    """Return source-setting values that could not be mapped canonically.

    A normalized source setting is either represented by an explicit CFDX
    registry key or reported as a blocking conversion gap. This prevents an
    adapter-specific scheme name from disappearing into a default.
    """
    errors: list[str] = []
    recorded_unmapped = [
        entry.strip()
        for entry in numerics.unmapped_settings
        if isinstance(entry, str) and entry.strip()
    ]
    # Families every converted case must select explicitly. An empty
    # canonical field used to pass validation while build emitted no
    # entry, so the solver silently fell back to its own default. The
    # one legitimate empty case is convection left blank by an adapter
    # that recorded the unmappable source value instead (SU2/JST).
    required = (
        ("gradient", numerics.gradient_operator, _GRADIENT_KEYS),
        ("convection", numerics.momentum_scheme, _CONVECTION_KEYS),
        ("interpolation", numerics.momentum_interpolation, _INTERPOLATION_KEYS),
        ("pressure_velocity", numerics.coupled_solver, _PRESSURE_VELOCITY_KEYS),
    )
    for family, value, mapping in required:
        if not isinstance(value, str):
            errors.append(f"invalid numerical setting for {family}: {value!r}")
        elif not value.strip():
            if family == "convection" and any(
                entry.lower().startswith("convection") for entry in recorded_unmapped
            ):
                continue
            errors.append(f"missing numerical setting for {family}")
        elif _normalise(value) not in mapping:
            errors.append(f"unmapped numerical setting for {family}: {value!r}")
    schur = numerics.coupled_schur
    if not isinstance(schur, str):
        errors.append(f"invalid numerical setting for schur: {schur!r}")
    elif schur.strip() and _normalise(schur) not in _SCHUR_KEYS:
        errors.append(f"unmapped numerical setting for schur: {schur!r}")

    # A coupled production solve is incomplete without an explicit Schur
    # selection. The C++ production boundary already enforces this invariant;
    # keep the Python selection contract equally strict so a case cannot pass
    # adapter validation while remaining ambiguous at the solver boundary.
    if _normalise(numerics.coupled_solver) == "coupled" and not (
        isinstance(numerics.coupled_schur, str) and numerics.coupled_schur.strip()
    ):
        errors.append(
            "coupled production solver requires an explicit Schur numerical selection"
        )

    if not isinstance(numerics.transient_scheme, str):
        errors.append(
            f"invalid numerical setting for temporal: {numerics.transient_scheme!r}"
        )
    else:
        transient = _normalise(numerics.transient_scheme)
        if transient not in ("", "steady") and transient not in _TEMPORAL_KEYS:
            errors.append(
                f"unmapped numerical setting for temporal: {numerics.transient_scheme!r}"
            )

    for family, value, mapping in (
        ("linear_solver", numerics.linear_solver, _LINEAR_SOLVER_KEYS),
        ("preconditioner", numerics.preconditioner, _PRECONDITIONER_KEYS),
    ):
        if not isinstance(value, str):
            errors.append(f"invalid numerical setting for {family}: {value!r}")
        elif value.strip() and _normalise(value) not in mapping:
            errors.append(f"unmapped numerical setting for {family}: {value!r}")
    # Blank recorded entries carry no source value to report; duplicates
    # would otherwise repeat the same blocking gap.
    for entry in dict.fromkeys(recorded_unmapped):
        errors.append(f"unmapped numerical setting for {entry}")
    return errors
