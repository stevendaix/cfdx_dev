"""Structured setup schemas for supported CFDX physics controls.

This is an application/UI schema, not a second solver implementation. The
turbulence catalogue deliberately distinguishes solver-ready transport models
from algebraic/kernel-only models so the GUI never presents an unvalidated
kernel as a production solver option.
"""

from __future__ import annotations

import unicodedata
from dataclasses import dataclass
from enum import Enum
from math import isfinite

from .setup_model import Parameter, ParameterType

_MAX_NAME_CHARS = 256
_MAX_TEXT_CHARS = 4096


def _is_clean_text(value: object, max_chars: int) -> bool:
    # Exact str only: a subclass may carry a hostile __hash__/__eq__ into
    # the catalogue, duplicate and mode lookups below.
    return (
        type(value) is str
        and bool(value)
        and len(value) <= max_chars
        and not any(
            unicodedata.category(char) in {"Cc", "Cf", "Cs"}
            or char in {"\u2028", "\u2029"}
            for char in value
        )
    )


def _is_clean_key(value: object) -> bool:
    return _is_clean_text(value, _MAX_NAME_CHARS) and not any(
        char.isspace()
        for char in value  # type: ignore[union-attr]
    )


def _is_finite_number(value: object) -> bool:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return False
    try:
        # C slots: a hostile subclass __float__ must not leak a raw error.
        number = (
            float.__float__(value) if isinstance(value, float) else int.__float__(value)
        )
    except (OverflowError, ValueError):
        return False
    return isfinite(number)


def _default_matches_kind(default: object, kind: ParameterType) -> bool:
    if kind is ParameterType.BOOL:
        return isinstance(default, bool)
    if kind is ParameterType.INTEGER:
        return (
            isinstance(default, int)
            and not isinstance(default, bool)
            and abs(default) <= 2**63 - 1
        )
    if kind is ParameterType.REAL:
        return _is_finite_number(default)
    # STRING and CHOICE
    return _is_clean_text(default, _MAX_TEXT_CHARS)


def _snapshot_mapping(value: object) -> dict | None:
    """Exact dict copy of a dict, read through the C slots.

    A dict subclass with lying get/items/iter overrides is read on its
    stored contents; any failure (hostile key hash/eq) is a clean
    rejection instead of a raw exception.
    """
    if not isinstance(value, dict):
        return None
    try:
        return {key: dict.__getitem__(value, key) for key in dict.__iter__(value)}
    except Exception:  # noqa: BLE001 - hostile key hash/eq
        return None


def _clean_text_tuple(value: object, field: str) -> None:
    if type(value) is not tuple or any(
        not _is_clean_text(item, _MAX_TEXT_CHARS) for item in value
    ):
        raise ValueError(f"{field} must be a tuple of clean text")


@dataclass(frozen=True)
class FieldSpec:
    name: str
    kind: ParameterType
    unit: str | None = None
    default: object = None

    def __post_init__(self) -> None:
        if not _is_clean_key(self.name):
            raise ValueError("physics field name must be clean text without spaces")
        if not isinstance(self.kind, ParameterType):
            raise ValueError(f"{self.name}: kind must be a ParameterType")  # noqa: TRY004
        if self.unit is not None and not _is_clean_text(self.unit, _MAX_NAME_CHARS):
            raise ValueError(f"{self.name}: unit must be clean text")
        if self.default is not None and not _default_matches_kind(
            self.default, self.kind
        ):
            raise ValueError(f"{self.name}: default does not match {self.kind.value}")


@dataclass(frozen=True)
class PhysicsSpec:
    key: str
    label: str
    fields: tuple[FieldSpec, ...] = ()
    requires: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if not _is_clean_key(self.key):
            raise ValueError("physics spec key must be clean text without spaces")
        if not _is_clean_text(self.label, _MAX_TEXT_CHARS):
            raise ValueError(f"{self.key}: label must be clean text")
        if type(self.fields) is not tuple or any(
            not isinstance(field, FieldSpec) for field in self.fields
        ):
            raise ValueError(f"{self.key}: fields must be a tuple of FieldSpec")
        for field in self.fields:
            field.__post_init__()
        names = [field.name for field in self.fields]
        if len(set(names)) != len(names):
            raise ValueError(f"{self.key}: duplicate physics field names")
        if type(self.requires) is not tuple or any(
            not _is_clean_key(item) for item in self.requires
        ):
            raise ValueError(f"{self.key}: requires must be a tuple of clean keys")
        if len(set(self.requires)) != len(self.requires):
            raise ValueError(f"{self.key}: duplicate physics requirements")


class TurbulenceFamily(str, Enum):
    LAMINAR = "laminar"
    RANS = "rans"
    LES = "les"
    HYBRID = "hybrid"


class TurbulenceStatus(str, Enum):
    SOLVER_READY = "solver_ready"
    COMPONENT_READY = "component_ready"
    KERNEL_ONLY = "kernel_only"
    PLANNED = "planned"


@dataclass(frozen=True)
class TurbulenceModelSpec:
    key: str
    label: str
    family: TurbulenceFamily
    status: TurbulenceStatus
    equations: int | None
    wall_bounded: bool
    steady: bool
    transient: bool
    dimensions: tuple[int, ...]
    description: str
    caveats: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if not _is_clean_key(self.key):
            raise ValueError("turbulence model key must be clean text without spaces")
        if not _is_clean_text(self.label, _MAX_TEXT_CHARS):
            raise ValueError(f"{self.key}: label must be clean text")
        if not isinstance(self.family, TurbulenceFamily):
            raise ValueError(f"{self.key}: family must be a TurbulenceFamily")  # noqa: TRY004
        if not isinstance(self.status, TurbulenceStatus):
            raise ValueError(f"{self.key}: status must be a TurbulenceStatus")  # noqa: TRY004
        if self.equations is not None and (
            type(self.equations) is not int or not 0 <= self.equations <= 1024
        ):
            raise ValueError(f"{self.key}: equations must be a non-negative integer")
        for flag in ("wall_bounded", "steady", "transient"):
            if type(getattr(self, flag)) is not bool:
                raise ValueError(f"{self.key}: {flag} must be bool")
        if (
            type(self.dimensions) is not tuple
            or not self.dimensions
            or any(type(dim) is not int or dim not in (2, 3) for dim in self.dimensions)
            or len(set(self.dimensions)) != len(self.dimensions)
        ):
            raise ValueError(f"{self.key}: dimensions must be a tuple of 2 and/or 3")
        if not _is_clean_text(self.description, _MAX_TEXT_CHARS):
            raise ValueError(f"{self.key}: description must be clean text")
        _clean_text_tuple(self.caveats, f"{self.key}: caveats")


# This catalogue is intentionally richer than the current dropdown. It is the
# contract used by the GUI to explain why an option is shown, hidden, or marked
# experimental. Numerical evaluation remains in C++.
TURBULENCE_CATALOG: tuple[TurbulenceModelSpec, ...] = (
    TurbulenceModelSpec(
        "LAMINAR",
        "Laminar",
        TurbulenceFamily.LAMINAR,
        TurbulenceStatus.SOLVER_READY,
        0,
        False,
        True,
        True,
        (2, 3),
        "No turbulence closure.",
    ),
    TurbulenceModelSpec(
        "KEPSILON",
        "k-epsilon (standard)",
        TurbulenceFamily.RANS,
        TurbulenceStatus.COMPONENT_READY,
        2,
        True,
        True,
        True,
        (2, 3),
        "Classical two-equation eddy-viscosity RANS closure.",
    ),
    TurbulenceModelSpec(
        "RNG_KEPSILON",
        "RNG k-epsilon",
        TurbulenceFamily.RANS,
        TurbulenceStatus.COMPONENT_READY,
        2,
        True,
        True,
        True,
        (2, 3),
        "RNG k-epsilon transport model with its dedicated production correction.",
    ),
    TurbulenceModelSpec(
        "REALIZABLE_KEPSILON",
        "Realizable k-epsilon",
        TurbulenceFamily.RANS,
        TurbulenceStatus.COMPONENT_READY,
        2,
        True,
        True,
        True,
        (2, 3),
        "Variable-Cmu realizable k-epsilon transport model.",
    ),
    TurbulenceModelSpec(
        "KOMEGA",
        "k-omega",
        TurbulenceFamily.RANS,
        TurbulenceStatus.COMPONENT_READY,
        2,
        True,
        True,
        True,
        (2, 3),
        "Two-equation k-omega transport model.",
    ),
    TurbulenceModelSpec(
        "SST",
        "k-omega SST",
        TurbulenceFamily.RANS,
        TurbulenceStatus.COMPONENT_READY,
        2,
        True,
        True,
        True,
        (2, 3),
        "Menter SST transport model with blending, cross-diffusion and production limiting.",
    ),
    TurbulenceModelSpec(
        "SPALART_ALLMARAS",
        "Spalart-Allmaras",
        TurbulenceFamily.RANS,
        TurbulenceStatus.COMPONENT_READY,
        1,
        True,
        True,
        True,
        (2, 3),
        "One-equation eddy-viscosity transport model.",
        (
            "SA-negative, rotation, compressibility and QCR variants are not yet exposed.",
        ),
    ),
    TurbulenceModelSpec(
        "SMAGORINSKY",
        "Smagorinsky LES",
        TurbulenceFamily.LES,
        TurbulenceStatus.KERNEL_ONLY,
        0,
        True,
        False,
        True,
        (3,),
        "Algebraic subgrid-scale eddy-viscosity kernel.",
        ("Not yet a complete transported LES solver.",),
    ),
    TurbulenceModelSpec(
        "WALE",
        "WALE LES",
        TurbulenceFamily.LES,
        TurbulenceStatus.KERNEL_ONLY,
        0,
        True,
        False,
        True,
        (3,),
        "WALE algebraic subgrid-scale kernel.",
        ("Not yet a complete transported LES solver.",),
    ),
    TurbulenceModelSpec(
        "DYNAMIC_KEQN",
        "Dynamic one-equation LES",
        TurbulenceFamily.LES,
        TurbulenceStatus.PLANNED,
        1,
        True,
        False,
        True,
        (3,),
        "Dynamic one-equation subgrid-scale model.",
        (
            "The enum exists, but a complete transport implementation is not currently exposed.",
        ),
    ),
    TurbulenceModelSpec(
        "DES",
        "DES",
        TurbulenceFamily.HYBRID,
        TurbulenceStatus.KERNEL_ONLY,
        0,
        True,
        False,
        True,
        (3,),
        "Algebraic DES length-scale/eddy-viscosity kernel.",
        ("Not yet a complete hybrid RANS-LES transport implementation.",),
    ),
    TurbulenceModelSpec(
        "DDES",
        "DDES",
        TurbulenceFamily.HYBRID,
        TurbulenceStatus.KERNEL_ONLY,
        0,
        True,
        False,
        True,
        (3,),
        "DDES shielding and length-scale kernel.",
        ("Transport, shielding and wall-treatment integration are not complete.",),
    ),
    TurbulenceModelSpec(
        "IDDES",
        "IDDES",
        TurbulenceFamily.HYBRID,
        TurbulenceStatus.KERNEL_ONLY,
        0,
        True,
        False,
        True,
        (3,),
        "IDDES shielding/blending length-scale kernel.",
        ("Transport, shielding and wall-treatment integration are not complete.",),
    ),
)

# Explicit implementation-gap contract. This is intentionally separate from
# the model catalogue so adding a new model cannot silently imply completeness.
TURBULENCE_MODEL_GAPS: dict[str, tuple[tuple[str, ...], tuple[str, ...]]] = {
    "LAMINAR": (("U",), ()),
    "KEPSILON": (
        ("k", "epsilon"),
        (
            "wall treatment",
            "turbulence inlet specification",
            "quantitative benchmark campaign",
        ),
    ),
    "RNG_KEPSILON": (
        ("k", "epsilon"),
        ("wall treatment contract", "dedicated quantitative RNG benchmark campaign"),
    ),
    "REALIZABLE_KEPSILON": (
        ("k", "epsilon"),
        ("mesh/y+ sensitivity", "quantitative benchmark qualification"),
    ),
    "KOMEGA": (
        ("k", "omega"),
        ("wall treatment contract", "quantitative benchmark qualification"),
    ),
    "SST": (
        ("k", "omega"),
        (
            "transition/corrections",
            "complete wall-treatment qualification",
            "quantitative benchmark qualification",
        ),
    ),
    "SPALART_ALLMARAS": (
        ("nu_tilde",),
        (
            "negative/rotation/compressibility/QCR variants",
            "quantitative benchmark qualification",
        ),
    ),
    "SMAGORINSKY": (
        ("velocity gradient", "Delta"),
        ("LES transient driver", "SGS BC contract", "wall treatment", "V&V"),
    ),
    "WALE": (
        ("velocity-gradient tensor", "Delta"),
        (
            "full tensor WALE integration",
            "LES transient driver",
            "wall treatment",
            "V&V",
        ),
    ),
    "DYNAMIC_KEQN": (
        ("k_sgs", "velocity gradient", "Delta"),
        ("dynamic SGS transport", "test filtering", "clipping", "LES driver", "V&V"),
    ),
    "DES": (
        ("base RANS fields", "Delta", "wall distance"),
        (
            "RANS coupling",
            "shielding/length-scale integration",
            "transient 3-D driver",
            "V&V",
        ),
    ),
    "DDES": (
        ("base RANS fields", "Delta", "wall distance", "shielding"),
        (
            "base-model coupling",
            "complete shielding integration",
            "wall treatment",
            "transient 3-D driver",
            "V&V",
        ),
    ),
    "IDDES": (
        ("base RANS fields", "Delta", "wall distance", "shielding"),
        (
            "stress/wake shielding and blending integration",
            "wall treatment",
            "transient 3-D driver",
            "V&V",
        ),
    ),
}


def _normalized_model_key(key: object) -> str:
    # Exact bounded str only: a subclass may raise from strip/upper/hash/eq,
    # and an unbounded key would be copied and echoed in the KeyError.
    if type(key) is not str or len(key) > _MAX_NAME_CHARS:
        raise KeyError("unknown turbulence model")
    return key.strip().upper()


def turbulence_model_requirements(
    key: str,
) -> tuple[tuple[str, ...], tuple[str, ...]]:
    normalized = _normalized_model_key(key)
    try:
        return TURBULENCE_MODEL_GAPS[normalized]
    except KeyError as exc:
        raise KeyError(key) from exc


TURBULENCE_MODELS = tuple(
    model.key
    for model in TURBULENCE_CATALOG
    if model.status is TurbulenceStatus.SOLVER_READY
)


@dataclass(frozen=True)
class TurbulenceCorrectionSpec:
    key: str
    label: str
    models: tuple[str, ...]
    description: str

    def __post_init__(self) -> None:
        if not _is_clean_key(self.key):
            raise ValueError("turbulence correction key must be clean text")
        if not _is_clean_text(self.label, _MAX_TEXT_CHARS):
            raise ValueError(f"{self.key}: label must be clean text")
        if type(self.models) is not tuple or any(
            not _is_clean_key(model) for model in self.models
        ):
            raise ValueError(f"{self.key}: models must be a tuple of clean keys")
        if len(set(self.models)) != len(self.models):
            raise ValueError(f"{self.key}: duplicate turbulence models")
        if not _is_clean_text(self.description, _MAX_TEXT_CHARS):
            raise ValueError(f"{self.key}: description must be clean text")


TURBULENCE_CORRECTIONS: tuple[TurbulenceCorrectionSpec, ...] = (
    TurbulenceCorrectionSpec(
        "rotation_curvature",
        "Rotation / curvature",
        (
            "KEPSILON",
            "RNG_KEPSILON",
            "REALIZABLE_KEPSILON",
            "KOMEGA",
            "SST",
            "SPALART_ALLMARAS",
            "DES",
            "DDES",
            "IDDES",
        ),
        "Sensitizes the closure to system rotation and streamline curvature.",
    ),
    TurbulenceCorrectionSpec(
        "compressibility",
        "Compressibility",
        (
            "KEPSILON",
            "RNG_KEPSILON",
            "REALIZABLE_KEPSILON",
            "KOMEGA",
            "SST",
            "SPALART_ALLMARAS",
            "DES",
            "DDES",
            "IDDES",
        ),
        "Compressibility correction applied through the model production/closure contract.",
    ),
    TurbulenceCorrectionSpec(
        "roughness",
        "Wall roughness",
        (
            "KEPSILON",
            "RNG_KEPSILON",
            "REALIZABLE_KEPSILON",
            "KOMEGA",
            "SST",
            "SPALART_ALLMARAS",
            "DES",
            "DDES",
            "IDDES",
        ),
        "Wall-roughness modifier kept independent from the base model.",
    ),
    TurbulenceCorrectionSpec(
        "production_limiter",
        "Production limiter",
        (
            "KEPSILON",
            "RNG_KEPSILON",
            "REALIZABLE_KEPSILON",
            "KOMEGA",
            "SST",
            "SPALART_ALLMARAS",
            "DES",
            "DDES",
            "IDDES",
        ),
        "Bounds excessive turbulent production.",
    ),
    TurbulenceCorrectionSpec(
        "kato_launder",
        "Kato-Launder",
        ("KEPSILON", "RNG_KEPSILON", "REALIZABLE_KEPSILON", "KOMEGA", "SST"),
        "Rotation-aware production correction.",
    ),
    TurbulenceCorrectionSpec(
        "qcr",
        "QCR",
        ("SPALART_ALLMARAS",),
        "Quadratic constitutive relation correction for the SA stress.",
    ),
)


def turbulence_corrections_for_model(
    key: str,
) -> tuple[TurbulenceCorrectionSpec, ...]:
    normalized = _normalized_model_key(key)
    return tuple(
        correction
        for correction in TURBULENCE_CORRECTIONS
        if normalized in correction.models
    )


@dataclass(frozen=True)
class TurbulenceSelectionContext:
    """User-facing context used to produce transparent model suggestions.

    Suggestions are advisory only: the caller must explicitly select the
    resulting model. No numerical model is silently changed.
    """

    application: str = "general"
    dimensions: int = 3
    steady: bool = True
    wall_bounded: bool = True
    target_y_plus: float | None = None
    strong_separation: bool = False
    strong_rotation: bool = False
    transition_expected: bool = False
    high_fidelity: bool = False


@dataclass(frozen=True)
class TurbulenceRecommendation:
    model: str
    reasons: tuple[str, ...]
    warnings: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if not _is_clean_key(self.model):
            raise ValueError("recommended model must be clean text without spaces")
        _clean_text_tuple(self.reasons, f"{self.model}: reasons")
        _clean_text_tuple(self.warnings, f"{self.model}: warnings")


def turbulence_model(key: str) -> TurbulenceModelSpec:
    normalized = _normalized_model_key(key)
    for model in TURBULENCE_CATALOG:
        if model.key == normalized:
            return model
    raise KeyError(key)


def recommend_turbulence_models(
    context: TurbulenceSelectionContext,
) -> tuple[TurbulenceRecommendation, ...]:
    """Return transparent, rule-based suggestions from the supported set.

    The rules intentionally prefer documented applicability over an opaque
    automatic selector. Future models can be added to the catalogue without
    changing the case-file format.
    """
    if not isinstance(context, TurbulenceSelectionContext):
        raise ValueError("context must be a TurbulenceSelectionContext")  # noqa: TRY004
    if not _is_clean_text(context.application, _MAX_NAME_CHARS):
        raise ValueError("application must be clean text")
    if type(context.dimensions) is not int or context.dimensions not in (2, 3):
        raise ValueError("dimensions must be 2 or 3")
    for flag in (
        "steady",
        "wall_bounded",
        "strong_separation",
        "strong_rotation",
        "transition_expected",
        "high_fidelity",
    ):
        if type(getattr(context, flag)) is not bool:
            raise ValueError(f"{flag} must be bool")
    if context.target_y_plus is not None and (
        not _is_finite_number(context.target_y_plus) or context.target_y_plus < 0
    ):
        raise ValueError("target_y_plus must be a finite non-negative number")

    candidates = [
        "SST",
        "REALIZABLE_KEPSILON",
        "KOMEGA",
        "KEPSILON",
        "RNG_KEPSILON",
        "SPALART_ALLMARAS",
    ]
    recommendations: list[TurbulenceRecommendation] = []

    for key in candidates:
        reasons: list[str] = []
        warnings: list[str] = []

        model_status = turbulence_model(key).status
        if model_status is not TurbulenceStatus.SOLVER_READY:
            warnings.append(
                f"{model_status.value}: this model is not selectable in the production solver yet"
            )

        if key == "SST":
            reasons.append(
                "general wall-bounded RANS choice with near-wall and adverse-pressure-gradient coverage"
            )
            if context.strong_separation:
                reasons.append(
                    "SST is explicitly retained as a separation-oriented RANS candidate"
                )
            if context.strong_rotation:
                warnings.append(
                    "a dedicated rotation/curvature correction is not yet exposed in CFDX"
                )
        elif key == "SPALART_ALLMARAS":
            reasons.append(
                "compact one-equation RANS model suited to attached external aerodynamic boundary layers"
            )
            if context.application == "external":
                reasons.append("external-aerodynamics use is a natural target for SA")
            if context.strong_separation:
                warnings.append(
                    "separation behaviour should be qualified on the actual target geometry"
                )
        elif key == "REALIZABLE_KEPSILON":
            reasons.append(
                "two-equation RANS option for general industrial/internal-flow use"
            )
        elif key == "RNG_KEPSILON":
            reasons.append(
                "two-equation RANS variant with an RNG production correction"
            )
        elif key == "KEPSILON":
            reasons.append("classical, economical two-equation RANS baseline")
        elif key == "KOMEGA":
            reasons.append("two-equation near-wall-oriented RANS alternative")

        if context.transition_expected:
            warnings.append(
                "transition transport is not yet implemented; these are fully turbulent RANS models"
            )
        if context.target_y_plus is not None and context.target_y_plus > 30:
            warnings.append(
                "wall-function treatment is not yet a complete CFDX turbulence feature; "
                "do not infer wall-function readiness from y+ alone"
            )
        if context.high_fidelity and context.dimensions == 3 and context.steady:
            warnings.append(
                "high-fidelity scale-resolving models require transient 3-D solver support "
                "not yet complete in CFDX"
            )
        if context.dimensions == 2 and key in {
            "SST",
            "SPALART_ALLMARAS",
            "REALIZABLE_KEPSILON",
            "KOMEGA",
            "KEPSILON",
            "RNG_KEPSILON",
        }:
            reasons.append("available in the current 2-D transport architecture")

        recommendations.append(
            TurbulenceRecommendation(key, tuple(reasons), tuple(warnings))
        )

    return tuple(recommendations)


INCOMPRESSIBLE = PhysicsSpec(
    "incompressible",
    "Incompressible flow",
    (
        FieldSpec("density", ParameterType.REAL, "kg/m^3", 1.0),
        FieldSpec("kinematic_viscosity", ParameterType.REAL, "m^2/s", 1.0e-3),
        FieldSpec("algorithm", ParameterType.CHOICE, None, "SIMPLE"),
    ),
)
ENERGY = PhysicsSpec(
    "energy",
    "Energy",
    (
        FieldSpec("density", ParameterType.REAL, "kg/m^3", 1.0),
        FieldSpec("cp", ParameterType.REAL, "J/(kg K)", 1000.0),
        FieldSpec("conductivity", ParameterType.REAL, "W/(m K)", 1.0),
        FieldSpec("dt", ParameterType.REAL, "s", 0.0),
    ),
    ("incompressible",),
)
TURBULENCE = PhysicsSpec(
    "turbulence",
    "Turbulence",
    (
        FieldSpec("model", ParameterType.CHOICE, None, "LAMINAR"),
        FieldSpec("density", ParameterType.REAL, "kg/m^3", 1.0),
        FieldSpec("molecular_viscosity", ParameterType.REAL, "Pa s", 1.0e-3),
        FieldSpec("turbulent_prandtl", ParameterType.REAL, None, 0.9),
        FieldSpec("k_min", ParameterType.REAL, "m^2/s^2", 1.0e-12),
        FieldSpec("epsilon_min", ParameterType.REAL, "m^2/s^3", 1.0e-12),
        FieldSpec("omega_min", ParameterType.REAL, "1/s", 1.0e-12),
    ),
    ("incompressible",),
)
PHYSICS_SPECS = (INCOMPRESSIBLE, ENERGY, TURBULENCE)


def default_parameters(spec: PhysicsSpec) -> tuple[Parameter, ...]:
    if not isinstance(spec, PhysicsSpec):
        raise ValueError("spec must be a PhysicsSpec")  # noqa: TRY004
    # Re-check: fields may have been assigned after construction through
    # object.__setattr__ or unpickling.
    spec.__post_init__()
    return tuple(
        Parameter(
            field.name,
            field.default,
            field.kind,
            field.unit,
            TURBULENCE_MODELS
            if spec.key == "turbulence"
            and field.name == "model"
            and field.kind is ParameterType.CHOICE
            else (),
        )
        for field in spec.fields
    )


def physics_spec(key: str) -> PhysicsSpec:
    if type(key) is not str or len(key) > _MAX_NAME_CHARS:
        raise KeyError("unknown physics model")
    for spec in PHYSICS_SPECS:
        if spec.key == key:
            return spec
    raise KeyError(key)


def turbulence_model_from_case(values: dict[str, object]) -> dict[str, object]:
    """Normalize legacy flat turbulence settings to the structured contract."""
    snapshot = _snapshot_mapping(values)
    if snapshot is None:
        raise ValueError("turbulence settings must be a mapping")
    model = _normalized_model_key(snapshot.get("model", "LAMINAR"))
    spec = turbulence_model(model)
    corrections = _snapshot_mapping(snapshot.get("corrections", {}))
    if corrections is None:
        raise ValueError("turbulence corrections must be a mapping")
    transition = snapshot.get("transition", {"model": "none"})
    transition_snapshot = _snapshot_mapping(transition)
    if transition_snapshot is not None:
        transition = transition_snapshot
    family = spec.family.value.upper()
    return {
        **snapshot,
        "family": family,
        "model": model,
        "wall_treatment": snapshot.get(
            "wall_treatment", "resolved" if spec.wall_bounded else "none"
        ),
        "transition": transition,
        "corrections": corrections,
    }


def validate_turbulence_selection(values: dict[str, object]) -> dict[str, object]:
    normalized = turbulence_model_from_case(values)
    model = turbulence_model(str(normalized["model"]))

    # Scale-resolving LES/hybrid closures require the transient 3-D driver.
    # Keep this guard explicit because manually authored case files bypass the
    # GUI filtering and must not be able to force a steady DES/DDES/IDDES case.
    # Read from the snapshot, never the caller's possibly lying mapping.
    raw_solver_type = normalized.get(
        "solver_type", normalized.get("time_integration", "steady")
    )
    if type(raw_solver_type) is not str or len(raw_solver_type) > _MAX_NAME_CHARS:
        raise ValueError("solver_type must be clean text")
    solver_type = raw_solver_type.strip().lower()
    if solver_type in {"steady", "stationary"} and model.family in {
        TurbulenceFamily.LES,
        TurbulenceFamily.HYBRID,
    }:
        raise ValueError(
            f"{model.label} requires a transient 3-D scale-resolving solver; "
            "steady/stationary turbulence selection is invalid"
        )
    if model.status is not TurbulenceStatus.SOLVER_READY:
        raise ValueError(
            f"{model.label} is {model.status.value}; it is not available in the production solver. "
            "No fallback to laminar is performed."
        )
    if type(normalized["wall_treatment"]) is not str or normalized[
        "wall_treatment"
    ] not in {"resolved", "wall_function", "all_y_plus", "none"}:
        raise ValueError("unsupported turbulence wall treatment")
    if type(normalized["transition"]) is not dict:
        raise ValueError("turbulence transition must be a mapping")
    return normalized
