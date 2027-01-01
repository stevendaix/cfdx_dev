"""Minimal Fluent-like BC choices lowered to the native CFDX CaseSetup schema.

These are *physical* boundary choices, not a replacement for the FVM operators.
Unsupported Fluent BCs fail closed, rather than masquerading as velocity-inlet
or zero-gradient. This module is GUI-independent and can be used from a CLI.
"""

from __future__ import annotations

import unicodedata
from collections.abc import Mapping, Sequence
from math import isfinite
from numbers import Real

# Same patch-name bound as boundary_setup / boundary_matrix.
_MAX_PATCH_NAME_CHARS = 256
# Longest legitimate kind is well under this; cap before strip/lower so an
# unbounded kind is rejected without scanning or echoing it.
_MAX_KIND_CHARS = 256

from .io.schema import BCType, BCValueType, BoundarySpec

# Display label -> canonical physical choice. Only BCs already understood by
# the incompressible production adapter are offered as runnable presets.
SIMPLE_BOUNDARY_CHOICES = (
    ("velocity-inlet", "Velocity Inlet", "Vitesse et direction imposees"),
    ("pressure-outlet", "Pressure Outlet", "Pression statique de sortie"),
    ("no-slip-wall", "Wall / No Slip", "Paroi fixe"),
    ("moving-wall", "Wall / Moving", "Vitesse de paroi imposee"),
    ("symmetry", "Symmetry", "Flux normal nul (patch SYMMETRY requis)"),
    ("outflow", "Outflow", "Sortie en gradient nul, sans pression imposee"),
    ("empty", "Empty (2D)", "Face extrudee sans transport normal"),
)

UNSUPPORTED_CHOICE_REASONS = {
    "pressure-inlet": (
        "pression totale / relation de Bernoulli non integree au solveur incompressible"
    ),
    "mass-flow-inlet": "conversion de debit en flux de face non integree et non qualifiee",
    "pressure-far-field": (
        "condition caracteristique Fluent pour l'ecoulement compressible, "
        "non equivalente au farfield incompressible CFDX"
    ),
    "slip-wall": "operateur de non-penetration et contraintes tangentielles non raccorde",
    "periodic": "appariement des faces periodiques non raccorde a ce solveur de production",
    "interface": (
        "couplage conservatif des faces d'interface non raccorde "
        "a ce solveur de production"
    ),
}


def _finite_real(value: object) -> float | None:
    """Return ``float(value)`` for a finite real, else ``None``.

    Booleans, text, complex values and integers too large for a float are
    rejected instead of being coerced or raising a raw ``OverflowError``.
    """
    if isinstance(value, bool) or not isinstance(value, Real):
        return None
    try:
        # C slots for int/float so a hostile subclass __float__ cannot leak
        # a raw RuntimeError; other Reals (Fraction, ...) go through float()
        # with any failure treated as a clean rejection.
        if isinstance(value, float):
            number = float.__float__(value)
        elif isinstance(value, int):
            number = int.__float__(value)
        else:
            number = float(value)
    except Exception:  # noqa: BLE001 - hostile Real __float__
        return None
    return number if isfinite(number) else None


def make_simple_boundary(
    patch_name: str,
    kind: str,
    *,
    velocity: Sequence[float] | None = None,
    pressure_pa: float | None = None,
    wall_temperature_k: float | None = None,
) -> BoundarySpec:
    """Build a physical BC and validate the *exact* fields used by runtime.

    Returns a native `BoundarySpec`, serializable with `.model_dump(mode='json')`.
    For SST, CH/T and radiation use advanced native scalar BC contracts; do not
    silently populate their required fields with fictional default values.
    """
    # Exact str only (perimeter convention): a subclass may override
    # strip()/__iter__ and smuggle a non-str or forged name past the checks.
    if type(patch_name) is not str or len(patch_name) > 4096:
        raise ValueError("un nom de patch non vide est requis")
    patch_name = patch_name.strip()
    if not patch_name or len(patch_name) > _MAX_PATCH_NAME_CHARS:
        raise ValueError("un nom de patch non vide est requis")
    if any(
        unicodedata.category(char) in {"Cc", "Cf", "Cs"} or char in {"\u2028", "\u2029"}
        for char in patch_name
    ):
        raise ValueError("le nom de patch contient des caracteres de controle")
    try:
        patch_name.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError("le nom de patch n'est pas encodable en UTF-8") from exc
    if type(kind) is not str or len(kind) > _MAX_KIND_CHARS:
        raise ValueError("condition limite inconnue")
    kind = kind.strip().lower()
    if kind in UNSUPPORTED_CHOICE_REASONS:
        raise ValueError(f"{kind} non disponible : {UNSUPPORTED_CHOICE_REASONS[kind]}")
    available = {name for name, _, _ in SIMPLE_BOUNDARY_CHOICES}
    if kind not in available:
        # Do not echo the raw kind: it may carry control characters.
        raise ValueError("condition limite inconnue")

    if velocity is None:
        vector = None
    else:
        # Bytes would iterate as integer codes, a mapping as its keys and a
        # set in arbitrary order: none of them is a velocity vector. A
        # bytes-like memoryview iterates as integer codes too, so it must
        # not bypass the bytes rejection (a numeric memoryview stays valid).
        if isinstance(velocity, (str, bytes, bytearray, Mapping, set, frozenset)) or (
            isinstance(velocity, memoryview)
            and velocity.format in (None, "B", "b", "c")
        ):
            raise ValueError(
                "la vitesse doit contenir 3 composantes reelles finies (m/s)"
            )
        # Bounded manual iteration: list() on an endless or hostile
        # iterator would hang/OOM or leak a raw exception instead of
        # failing closed. Four items already prove the vector is wrong.
        components = []
        try:
            iterator = iter(velocity)
            for _ in range(4):
                try:
                    components.append(next(iterator))
                except StopIteration:
                    break
        except Exception as exc:
            raise ValueError(
                "la vitesse doit contenir 3 composantes reelles finies (m/s)"
            ) from exc
        vector = [_finite_real(component) for component in components]
        if len(vector) != 3 or any(component is None for component in vector):
            raise ValueError(
                "la vitesse doit contenir 3 composantes reelles finies (m/s)"
            )

    pressure = None if pressure_pa is None else _finite_real(pressure_pa)
    if pressure_pa is not None and pressure is None:
        raise ValueError("la pression de sortie doit etre finie (Pa)")
    wall_temperature = (
        None if wall_temperature_k is None else _finite_real(wall_temperature_k)
    )
    if wall_temperature_k is not None and (
        wall_temperature is None or wall_temperature <= 0
    ):
        raise ValueError(
            "la temperature de paroi doit etre en kelvins et strictement positive"
        )

    needs_velocity = kind in ("velocity-inlet", "moving-wall")
    if needs_velocity != (vector is not None):
        raise ValueError(
            "une vitesse de 3 composantes est requise uniquement "
            "pour Velocity Inlet et Moving Wall"
        )
    if (pressure_pa is not None) != (kind == "pressure-outlet"):
        raise ValueError(
            "la pression relative est requise uniquement pour Pressure Outlet"
        )
    if wall_temperature_k is not None and kind != "no-slip-wall":
        raise ValueError(
            "la temperature de paroi ne s'applique qu'a Wall / No Slip dans ce preset"
        )

    spec = BoundarySpec(patch_name=patch_name)
    if kind == "velocity-inlet":
        spec.type = BCType.INLET
        spec.value_type = BCValueType.FIXED
        spec.velocity_vector = vector
        spec.source_type_name = "velocity-inlet"
    elif kind == "pressure-outlet":
        spec.type = BCType.PRESSURE_OUTLET
        spec.value_type = BCValueType.OUTLET_PRESSURE
        spec.pressure = pressure
        spec.back_pressure = pressure
        spec.source_type_name = "pressure-outlet"
    elif kind == "no-slip-wall":
        spec.type = BCType.WALL
        spec.value_type = BCValueType.WALL_NO_SLIP
        if wall_temperature_k is not None:
            spec.value_type = BCValueType.WALL_THERMAL
            spec.wall_temperature = wall_temperature
        spec.source_type_name = "wall"
    elif kind == "moving-wall":
        spec.type = BCType.WALL
        spec.value_type = BCValueType.FIXED
        spec.velocity_vector = vector
        spec.source_type_name = "wall"
    elif kind == "symmetry":
        spec.type = BCType.SYMMETRY
        spec.value_type = BCValueType.ZERO_GRADIENT
        spec.source_type_name = "symmetry"
    elif kind == "outflow":
        spec.type = BCType.OUTLET
        spec.value_type = BCValueType.ZERO_GRADIENT
        spec.source_type_name = "outflow"
    elif kind == "empty":
        spec.type = BCType.EMPTY
        spec.value_type = BCValueType.ZERO_GRADIENT
        spec.source_type_name = "empty"
    return spec
