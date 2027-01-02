"""Canonical N1 numerical selections for the Python adapter boundary.

The adapter layer owns translation from source-specific numerical names to the
stable CFDX registry configuration keys.  The solver must consume the canonical
selection, not these source-specific strings.
"""

from __future__ import annotations

import unicodedata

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


# Bounds aligned with the io schema (text 4096, collections 100_000): the
# schema enforces them at construction, but a mutated scheme must still
# fail closed here instead of echoing unbounded text into a gap report or
# letting a recorded unmapped setting vanish.
_MAX_TEXT_CHARS = 4096
_MAX_ITEMS = 100_000

_FIELDS = (
    "gradient_operator",
    "momentum_scheme",
    "momentum_interpolation",
    "transient_scheme",
    "coupled_solver",
    "coupled_schur",
    "linear_solver",
    "preconditioner",
    "unmapped_settings",
)

_MISSING = object()


def _type_name(value: object) -> str:
    name = type(value).__name__
    if type(name) is str and len(name) <= 64 and name.isprintable():
        return name
    return "object"


def _snapshot(numerics: NumericalScheme) -> dict[str, object]:
    """Exact scheme only, each field read once.

    A duck-typed or subclassed argument can hook attribute access, and a
    field deleted after construction must report as invalid instead of
    leaking a raw AttributeError.
    """
    if type(numerics) is not NumericalScheme:
        raise TypeError(
            f"numerics must be a NumericalScheme, got {_type_name(numerics)}"
        )
    return {name: getattr(numerics, name, _MISSING) for name in _FIELDS}


def _text_problem(value: object) -> str | None:
    """Why ``value`` is not usable setting text, or None when it is.

    Exact ``str`` only: a subclass can hook ``strip``/``lower``.  The
    length and cleanliness bounds mirror the io schema, so a value the
    schema would have rejected is never echoed into an error message.
    """
    if value is _MISSING:
        return "missing"
    if type(value) is not str:
        return _type_name(value)
    if len(value) > _MAX_TEXT_CHARS:
        return f"text exceeds {_MAX_TEXT_CHARS} characters"
    try:
        value.encode("utf-8")
    except UnicodeEncodeError:
        return "text must be encodable as UTF-8"
    if any(unicodedata.category(char) in ("Cc", "Cf", "Zl", "Zp") for char in value):
        return "text contains control or format characters"
    return None


def _normalise(value: object) -> str:
    # A non-string or otherwise invalid setting (only reachable by
    # bypassing schema validation) normalises to empty so build emits
    # nothing and validate reports it, instead of stringifying 123/None
    # into a plausible-looking scheme.
    if _text_problem(value) is not None:
        return ""
    assert type(value) is str
    return " ".join(value.strip().lower().replace("-", "_").split())


def _add(
    cfg: NumericalSelectionConfig,
    family: str,
    value: object,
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
    fields = _snapshot(numerics)
    cfg = NumericalSelectionConfig()

    _add(cfg, "gradient", fields["gradient_operator"], _GRADIENT_KEYS)
    _add(cfg, "convection", fields["momentum_scheme"], _CONVECTION_KEYS)
    _add(cfg, "interpolation", fields["momentum_interpolation"], _INTERPOLATION_KEYS)
    if _normalise(fields["transient_scheme"]) not in ("", "steady"):
        _add(cfg, "temporal", fields["transient_scheme"], _TEMPORAL_KEYS)

    _add(cfg, "pressure_velocity", fields["coupled_solver"], _PRESSURE_VELOCITY_KEYS)
    _add(cfg, "linear_solver", fields["linear_solver"], _LINEAR_SOLVER_KEYS)
    _add(cfg, "schur", fields["coupled_schur"], _SCHUR_KEYS)
    _add(cfg, "preconditioner", fields["preconditioner"], _PRECONDITIONER_KEYS)

    # De-duplicate required families while preserving deterministic order.
    cfg.required_families = list(dict.fromkeys(cfg.required_families))
    return cfg


def _recorded_unmapped(value: object) -> tuple[list[str], list[str]]:
    """Split recorded unmapped settings into usable entries and errors.

    Anything that is not an exact bounded list of exact clean text is
    reported, never iterated character by character, silently dropped,
    or echoed raw into the report.
    """
    if value is _MISSING or type(value) is not list:
        got = "missing" if value is _MISSING else _type_name(value)
        return [], [f"invalid unmapped numerical settings: must be a list, got {got}"]
    entries: list[str] = []
    invalid = 0
    for entry in value[:_MAX_ITEMS]:
        if _text_problem(entry) is not None:
            invalid += 1
        elif entry.strip():
            entries.append(entry.strip())
    errors: list[str] = []
    if invalid:
        errors.append(f"invalid unmapped numerical setting entries: {invalid}")
    # Blank recorded entries carry no source value to report; duplicates
    # would otherwise repeat the same blocking gap.
    errors.extend(
        f"unmapped numerical setting for {entry}" for entry in dict.fromkeys(entries)
    )
    excess = len(value) - _MAX_ITEMS
    if excess > 0:
        errors.append(
            f"unmapped numerical settings exceed {_MAX_ITEMS} entries: "
            f"{excess} additional entries not reported"
        )
    return entries, errors


def _check_setting(
    errors: list[str],
    family: str,
    value: object,
    mapping: dict[str, str],
    *,
    required: bool = False,
    recorded_convection: bool = False,
) -> None:
    problem = _text_problem(value)
    if problem is not None:
        errors.append(f"invalid numerical setting for {family}: {problem}")
        return
    assert type(value) is str
    if not value.strip():
        if required and not recorded_convection:
            errors.append(f"missing numerical setting for {family}")
    elif _normalise(value) not in mapping:
        errors.append(f"unmapped numerical setting for {family}: {value!r}")


def validate_numerical_selection(numerics: NumericalScheme) -> list[str]:
    """Return source-setting values that could not be mapped canonically.

    A normalized source setting is either represented by an explicit CFDX
    registry key or reported as a blocking conversion gap. This prevents an
    adapter-specific scheme name from disappearing into a default.
    """
    fields = _snapshot(numerics)
    recorded_unmapped, recorded_errors = _recorded_unmapped(fields["unmapped_settings"])
    errors: list[str] = []
    # Families every converted case must select explicitly. An empty
    # canonical field used to pass validation while build emitted no
    # entry, so the solver silently fell back to its own default. The
    # one legitimate empty case is convection left blank by an adapter
    # that recorded the unmappable source value instead (SU2/JST).
    required = (
        ("gradient", fields["gradient_operator"], _GRADIENT_KEYS),
        ("convection", fields["momentum_scheme"], _CONVECTION_KEYS),
        ("interpolation", fields["momentum_interpolation"], _INTERPOLATION_KEYS),
        ("pressure_velocity", fields["coupled_solver"], _PRESSURE_VELOCITY_KEYS),
    )
    for family, value, mapping in required:
        _check_setting(
            errors,
            family,
            value,
            mapping,
            required=True,
            recorded_convection=family == "convection"
            and any(
                entry.lower().startswith("convection") for entry in recorded_unmapped
            ),
        )
    _check_setting(errors, "schur", fields["coupled_schur"], _SCHUR_KEYS)

    # A coupled production solve is incomplete without an explicit Schur
    # selection. The C++ production boundary already enforces this invariant;
    # keep the Python selection contract equally strict so a case cannot pass
    # adapter validation while remaining ambiguous at the solver boundary.
    schur = fields["coupled_schur"]
    if _normalise(fields["coupled_solver"]) == "coupled" and not (
        _text_problem(schur) is None and schur.strip()  # type: ignore[union-attr]
    ):
        errors.append(
            "coupled production solver requires an explicit Schur numerical selection"
        )

    transient = fields["transient_scheme"]
    if _text_problem(transient) is not None or _normalise(transient) not in (
        "",
        "steady",
    ):
        _check_setting(errors, "temporal", transient, _TEMPORAL_KEYS)

    for family, value, mapping in (
        ("linear_solver", fields["linear_solver"], _LINEAR_SOLVER_KEYS),
        ("preconditioner", fields["preconditioner"], _PRECONDITIONER_KEYS),
    ):
        _check_setting(errors, family, value, mapping)
    errors.extend(recorded_errors)
    return errors
