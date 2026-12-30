"""Mapping rules loader and lookup for solver I/O converters.

Maps vendor-specific strings (Fluent zone types, OpenFOAM patch types,
SU2 markers, STAR-CCM+ region types) to CFDX internal taxonomies.

Rules are externalised in mapping_rules.yaml for easy updates without
recompilation.

Corresponds to the C++ header:
  src/cfdx/io/cfdx_io/mapping_rules.h
"""

from __future__ import annotations

import os
import re
from collections.abc import Mapping
from pathlib import Path
from types import MappingProxyType
from typing import ClassVar

from cfdx.io.schema import BCType, BCValueType

# PatchType (core/mesh/boundary.h): WALL=0 .. UNKNOWN=7. -1 is the
# "no mapping" sentinel of map_patch_type(), never a stored value.
_MAX_PATCH_TYPE = 7
_PATCH_VALUE_RE = re.compile(r"(?:0|[1-9][0-9]*)\Z")


def _validate_vendor(vendor: str) -> str:
    """Vendor strings are lookup keys: exact text, never blank.

    Leading/trailing spaces stay significant (SU2 ``" inlet"``), but an
    empty or whitespace-only key can only be a malformed rule, and
    control/surrogate characters cannot round-trip through the YAML
    file or a UTF-8 report.
    """
    if not isinstance(vendor, str):
        raise TypeError(f"vendor must be str, got {type(vendor).__name__}")
    if not vendor.strip():
        raise ValueError("vendor must not be empty or blank")
    if any(ord(ch) < 0x20 or ord(ch) == 0x7F for ch in vendor):
        raise ValueError(f"vendor contains control characters: {vendor!r}")
    try:
        vendor.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"vendor is not UTF-8 encodable: {vendor!r}") from exc
    return vendor


def _validate_mapped_name(name: str, what: str) -> str:
    """Canonical turbulence/scheme names: exact, unpadded text.

    ``""`` is the "no mapping" sentinel of map_turbulence()/map_scheme(),
    so storing it (or a padded variant no consumer recognises) would
    silently erase the mapping.
    """
    if not isinstance(name, str):
        raise TypeError(f"{what} must be str, got {type(name).__name__}")
    if not name or name != name.strip():
        raise ValueError(f"{what} must not be empty or padded: {name!r}")
    if any(ord(ch) < 0x20 or ord(ch) == 0x7F for ch in name):
        raise ValueError(f"{what} contains control characters: {name!r}")
    try:
        name.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"{what} is not UTF-8 encodable: {name!r}") from exc
    return name


_SECTIONS = frozenset({"bc", "bcvt", "turbulence", "schemes", "patches"})


def _try_add(add, vendor, value) -> None:
    """Apply one file entry, skipping it if it is malformed."""
    try:
        add(vendor, value)
    except (TypeError, ValueError):
        pass


def _strip_yaml_comment(line: str) -> str:
    """Drop a ``#`` comment outside quotes (YAML: ``#`` needs a space before)."""
    quote = ""
    for i, ch in enumerate(line):
        if quote:
            if ch == quote:
                quote = ""
        elif ch in "\"'":
            quote = ch
        elif ch == "#" and (i == 0 or line[i - 1] in " \t"):
            return line[:i]
    return line


def _unquote(text: str) -> str:
    if len(text) >= 2 and text[0] in "\"'" and text[-1] == text[0]:
        inner = text[1:-1]
        if text[0] == "'":
            return inner.replace("''", "'")
        return inner.replace('\\"', '"').replace("\\\\", "\\")
    return text


def _split_yaml_entry(text: str) -> tuple[str | None, str, bool]:
    """Split ``key: value`` honouring a quoted key (``"a:b": WALL``)."""
    if text[0] in "\"'":
        quote = text[0]
        i = 1
        while i < len(text):
            if text[i] == quote:
                if quote == "'" and text[i + 1 : i + 2] == "'":
                    i += 2
                    continue
                break
            if quote == '"' and text[i] == "\\":
                i += 1
            i += 1
        else:
            return None, "", True
        rest = text[i + 1 :].lstrip()
        if not rest.startswith(":"):
            return None, "", True
        return _unquote(text[: i + 1]), _unquote(rest[1:].strip()), True
    colon = text.find(":")
    if colon == -1:
        return None, "", False
    return text[:colon].strip(), _unquote(text[colon + 1 :].strip()), False


class MappingRules:
    """Maps vendor-specific strings to CFDX internal types.

    Load from a YAML file or use built-in defaults for Fluent, OpenFOAM,
    SU2, STAR-CCM+, and Code_Saturne.
    """

    # Default mappings (same as the C++ load_default)
    _DEFAULT_BC: ClassVar[Mapping[str, str]] = MappingProxyType(
        {
            # Fluent
            "velocity-inlet": "INLET",
            "mass-flow-inlet": "INLET",
            "pressure-inlet": "INLET",
            "pressure-outlet": "PRESSURE_OUTLET",
            "outflow": "OUTLET",
            "wall": "WALL",
            "symmetry": "SYMMETRY",
            "periodic": "PERIODIC",
            "interface": "INTERFACE",
            "degenerate": "EMPTY",
            "internal": "INTERNAL",
            "slip-wall": "WALL",
            "porous-jump": "WALL",
            "radial-inlet": "INLET",
            "vacuum-pressure": "PRESSURE_OUTLET",
            # OpenFOAM
            "fixedValue": "INLET",
            "fixedValueOutlet": "OUTLET",
            "zeroGradient": "INLET",
            "inlet": "INLET",
            "outlet": "OUTLET",
            "mappedWall": "WALL",
            "symmetryPlane": "SYMMETRY",
            "empty": "EMPTY",
            "processor": "INTERFACE",
            "overset": "INTERFACE",
            # SU2 ("outlet"/"wall"/"symmetry"/"periodic"/"interface" already
            # mapped above; the C++ load_default final value for "outlet" is
            # OUTLET, coherent with its ZERO_GRADIENT value type and patch 2)
            " inlet": "INLET",
            "far": "OUTLET",
            "neumann": "OUTLET",
            # STAR-CCM+
            "Inlet": "INLET",
            "Pressure Outlet": "PRESSURE_OUTLET",
            "Outlet": "OUTLET",
            "Wall": "WALL",
            "Symmetry": "SYMMETRY",
            "Periodic": "PERIODIC",
            "Interface": "INTERFACE",
            "Free Stream": "INLET",
            "Opening": "PRESSURE_OUTLET",
            # Code_Saturne
            "far_field": "OUTLET",
            "opening": "PRESSURE_OUTLET",
        }
    )

    _DEFAULT_BCVT: ClassVar[Mapping[str, str]] = MappingProxyType(
        {
            "velocity-inlet": "FIXED",
            "mass-flow-inlet": "FIXED",
            "pressure-inlet": "FIXED",
            "pressure-outlet": "OUTLET_PRESSURE",
            "outflow": "ZERO_GRADIENT",
            "wall": "WALL_NO_SLIP",
            "symmetry": "ZERO_GRADIENT",
            "periodic": "MIXED",
            "interface": "MIXED",
            "fixedValue": "FIXED",
            "zeroGradient": "ZERO_GRADIENT",
            "mixed": "MIXED",
            "outletInlet": "OUTLET_PRESSURE",
            "inletOutlet": "FIXED",
            "inlet": "FIXED",
            "outlet": "ZERO_GRADIENT",
            "Inlet": "FIXED",
            "Pressure Outlet": "OUTLET_PRESSURE",
            "Outlet": "ZERO_GRADIENT",
            "Wall": "WALL_NO_SLIP",
            "Symmetry": "ZERO_GRADIENT",
            "Periodic": "MIXED",
            "Interface": "MIXED",
            "far_field": "FIXED",
            "opening": "OUTLET_PRESSURE",
            # Value types for BC-mapped vendor strings that had none: the
            # adapters read type and value_type from the same vendor string,
            # so a missing entry silently produced UNKNOWN (a Fluent
            # slip-wall lost its slip condition entirely).
            "slip-wall": "WALL_SLIP",
            "radial-inlet": "FIXED",
            "vacuum-pressure": "OUTLET_PRESSURE",
            "mappedWall": "WALL_NO_SLIP",
            "symmetryPlane": "ZERO_GRADIENT",
            "processor": "MIXED",
            "overset": "MIXED",
            "internal": "MIXED",
            " inlet": "FIXED",
            "far": "ZERO_GRADIENT",
            "neumann": "ZERO_GRADIENT",
            "Free Stream": "FIXED",
            "Opening": "OUTLET_PRESSURE",
        }
    )

    _DEFAULT_TURBULENCE: ClassVar[Mapping[str, str]] = MappingProxyType(
        {
            # Fluent
            "ke-realizable-viscous": "realizable_ke",
            "ke-standard-viscous": "k_epsilon",
            "ke-pseudo-viscous": "k_epsilon",
            "kw-viscous": "k_omega_sst",
            "mixing-length": "mixing_length",
            "transition-to-turbulence": "transition",
            "sst-ko-transport": "k_omega_sst",
            "sst-ko-Transport": "k_omega_sst",
            "sST-ko-Transport": "k_omega_sst",
            # OpenFOAM
            "kEpsilon": "k_epsilon",
            "kOmegaSST": "k_omega_sst",
            "kOmega": "k_omega",
            "realizableKE": "realizable_ke",
            "LRR": "reynolds_stress",
            "Boussinesq": "buoyant",
            # SU2
            "NONE": "laminar",
            "SA": "spalart_allmaras",
            "SST_SUTHERLAND": "k_omega_sst",
            "SA_NTS": "spalart_allmaras_nts",
            # STAR-CCM+
            "k-Epsilon": "k_epsilon",
            "k-Omega SST": "k_omega_sst",
            "Spalart-Allmaras": "spalart_allmaras",
            "Laminar": "laminar",
            "Realizable k-Epsilon": "realizable_ke",
            # Code_Saturne
            "KEPSILON": "k_epsilon",
            "KEPSIL": "k_epsilon",
            "KOMEGA": "k_omega",
            "K-OMEGA-SST": "k_omega_sst",
            "SPALART-ALLMARAS": "spalart_allmaras",
            "LES": "LES",
            "RANS": "RANS",
            "laminar": "laminar",
        }
    )

    _DEFAULT_SCHEMES: ClassVar[Mapping[str, str]] = MappingProxyType(
        {
            # Fluent
            "first-order": "first_order",
            "second-order-upwind": "second_order_upwind",
            "third-order-muscle": "third_order_muscle",
            "MUSCL": "MUSCL",
            "PRESTO!": "PRESTO",
            "STANDARD": "standard",
            "body-force-weighted": "body_force_weighted",
            "phase-coupled SIMPLE": "coupled",
            # OpenFOAM
            "Gauss linear": "linear",
            "Gauss linearUpwind": "linear_upwind",
            "Gauss upwind": "upwind",
            "Gauss limited": "limited",
            "Gauss LUST": "LUST",
            # SU2
            "GREEN_GAUSS_CELL_VOLUME": "green_gauss_cell",
            "LEAST_CONSERVATIVE": "least_squares",
        }
    )

    _DEFAULT_PATCHES: ClassVar[Mapping[str, int]] = MappingProxyType(
        {
            # WALL=0, INLET=1, OUTLET=2, SYMMETRY=3,
            # PERIODIC=4, INTERFACE=5, EMPTY=6, UNKNOWN=7
            "wall": 0,
            "mappedWall": 0,
            "velocity-inlet": 1,
            "pressure-inlet": 1,
            "mass-flow-inlet": 1,
            "inlet": 1,
            "pressure-outlet": 2,
            "outflow": 2,
            "outlet": 2,
            "open": 2,
            "symmetry": 3,
            "symmetryPlane": 3,
            "periodic": 4,
            "interface": 5,
            "processor": 5,
            "overset": 5,
            "internal": 5,
            "degenerate": 6,
            "empty": 6,
            "Wall": 0,
            "Inlet": 1,
            "Pressure Outlet": 2,
            "Outlet": 2,
            "Symmetry": 3,
            "Periodic": 4,
            "Interface": 5,
            "Far Field": 2,
            "far_field": 7,
            "opening": 2,
            # Same coherence fill as the value types above.
            "slip-wall": 0,
            "porous-jump": 0,
            "radial-inlet": 1,
            "vacuum-pressure": 2,
            "fixedValueOutlet": 2,
            " inlet": 1,
            "far": 2,
            "neumann": 2,
            "Free Stream": 1,
            "Opening": 2,
        }
    )

    def __init__(self) -> None:
        self._bc_map: dict[str, BCType] = {}
        self._bcvt_map: dict[str, BCValueType] = {}
        self._turbulence_map: dict[str, str] = {}
        self._scheme_map: dict[str, str] = {}
        self._patch_map: dict[str, int] = {}

    @classmethod
    def load_default(cls) -> MappingRules:
        rules = cls()
        for vendor, cfdx_name in cls._DEFAULT_BC.items():
            rules.add_bc_mapping(vendor, BCType[cfdx_name])
        for vendor, cfdx_name in cls._DEFAULT_BCVT.items():
            rules.add_bcvt_mapping(vendor, BCValueType[cfdx_name])
        for vendor, cfdx_name in cls._DEFAULT_TURBULENCE.items():
            rules.add_turbulence_mapping(vendor, cfdx_name)
        for vendor, cfdx_name in cls._DEFAULT_SCHEMES.items():
            rules.add_scheme_mapping(vendor, cfdx_name)
        for vendor, cfdx_type in cls._DEFAULT_PATCHES.items():
            rules.add_patch_mapping(vendor, cfdx_type)
        return rules

    @classmethod
    def load_from_file(cls, path: str | os.PathLike[str]) -> MappingRules:
        """Load defaults, then apply overrides from a YAML rules file.

        Same policy as the C++ loader: a missing, unreadable or
        malformed file, section or entry is ignored, never fatal; the
        defaults (plus any valid entries) are returned. An empty file
        loads as the defaults.
        """
        if not isinstance(path, (str, os.PathLike)):
            raise TypeError(f"path must be str or PathLike, got {type(path).__name__}")
        rules = cls.load_default()
        file_path = Path(path)
        if not file_path.is_file():
            return rules

        try:
            import yaml  # type: ignore[import-untyped]
        except ImportError:
            # Fallback: parse YAML manually (simplified)
            try:
                return cls._load_from_simple_yaml(file_path, rules)
            except (OSError, UnicodeDecodeError):
                return cls.load_default()

        try:
            with open(file_path, encoding="utf-8") as f:
                data = yaml.safe_load(f)
        except (OSError, UnicodeDecodeError, RecursionError, yaml.YAMLError):
            return rules

        if not isinstance(data, dict):
            return rules

        def section(name: str) -> dict:
            value = data.get(name)
            return value if isinstance(value, dict) else {}

        # Each add_* validates its entry; a malformed one is skipped
        # without discarding the valid overrides around it.
        for vendor, cfdx_name in section("bc").items():
            if isinstance(cfdx_name, str) and cfdx_name in BCType.__members__:
                _try_add(rules.add_bc_mapping, vendor, BCType[cfdx_name])
        for vendor, cfdx_name in section("bcvt").items():
            if isinstance(cfdx_name, str) and cfdx_name in BCValueType.__members__:
                _try_add(rules.add_bcvt_mapping, vendor, BCValueType[cfdx_name])
        for vendor, cfdx_name in section("turbulence").items():
            _try_add(rules.add_turbulence_mapping, vendor, cfdx_name)
        for vendor, cfdx_name in section("schemes").items():
            _try_add(rules.add_scheme_mapping, vendor, cfdx_name)
        for vendor, cfdx_type in section("patches").items():
            _try_add(rules.add_patch_mapping, vendor, cfdx_type)

        return rules

    @classmethod
    def _load_from_simple_yaml(
        cls, path: str | os.PathLike[str], rules: MappingRules
    ) -> MappingRules:
        """Minimal YAML parser for the simple key:value format in mapping_rules.yaml.

        Only used when PyYAML is unavailable. Handles quoted keys
        (including ``:`` inside the quotes), inline comments and
        section headers with a trailing comment; anything else
        malformed is skipped, never fatal.
        """
        section = ""
        with open(path, encoding="utf-8") as f:
            for line in f:
                stripped = _strip_yaml_comment(line).strip()
                if not stripped:
                    continue
                key, val, quoted = _split_yaml_entry(stripped)
                if key is None:
                    continue
                if not quoted and key in _SECTIONS:
                    # Section header, possibly with a flow value we do
                    # not parse ("bc: {}"): following entries belong to
                    # this section, never to the previous one.
                    section = key
                    continue
                if section == "bc" and val in BCType.__members__:
                    _try_add(rules.add_bc_mapping, key, BCType[val])
                elif section == "bcvt" and val in BCValueType.__members__:
                    _try_add(rules.add_bcvt_mapping, key, BCValueType[val])
                elif section == "turbulence":
                    _try_add(rules.add_turbulence_mapping, key, val)
                elif section == "schemes":
                    _try_add(rules.add_scheme_mapping, key, val)
                elif section == "patches" and _PATCH_VALUE_RE.match(val):
                    _try_add(rules.add_patch_mapping, key, int(val))
        return rules

    # Lookups never raise on a non-text vendor string (a malformed
    # source file can hand the adapters any JSON-ish value): it is
    # simply unmapped.
    def map_boundary_type(self, vendor_type: str) -> BCType:
        if isinstance(vendor_type, str):
            return self._bc_map.get(vendor_type, BCType.UNKNOWN)
        return BCType.UNKNOWN

    def map_bc_value_type(self, vendor_type: str) -> BCValueType:
        if isinstance(vendor_type, str):
            return self._bcvt_map.get(vendor_type, BCValueType.UNKNOWN)
        return BCValueType.UNKNOWN

    def map_turbulence(self, vendor_turbulence: str) -> str:
        if isinstance(vendor_turbulence, str):
            return self._turbulence_map.get(vendor_turbulence, "")
        return ""

    def map_scheme(self, vendor_scheme: str) -> str:
        if isinstance(vendor_scheme, str):
            return self._scheme_map.get(vendor_scheme, "")
        return ""

    def map_patch_type(self, vendor_patch_type: str) -> int:
        if isinstance(vendor_patch_type, str):
            return self._patch_map.get(vendor_patch_type, -1)
        return -1

    def has_bc_mapping(self, vendor: str) -> bool:
        return isinstance(vendor, str) and vendor in self._bc_map

    def n_bc_mappings(self) -> int:
        return len(self._bc_map)

    def n_turbulence_mappings(self) -> int:
        return len(self._turbulence_map)

    def n_scheme_mappings(self) -> int:
        return len(self._scheme_map)

    # --- Modifiers ---
    def add_bc_mapping(self, vendor: str, cfdx_type: BCType) -> None:
        if not isinstance(cfdx_type, BCType):
            raise TypeError(f"cfdx_type must be BCType, got {type(cfdx_type).__name__}")
        self._bc_map[_validate_vendor(vendor)] = cfdx_type

    def add_bcvt_mapping(self, vendor: str, vtype: BCValueType) -> None:
        if not isinstance(vtype, BCValueType):
            raise TypeError(f"vtype must be BCValueType, got {type(vtype).__name__}")
        self._bcvt_map[_validate_vendor(vendor)] = vtype

    def add_turbulence_mapping(self, vendor: str, cfdx_name: str) -> None:
        self._turbulence_map[_validate_vendor(vendor)] = _validate_mapped_name(
            cfdx_name, "turbulence model"
        )

    def add_scheme_mapping(self, vendor: str, cfdx_name: str) -> None:
        self._scheme_map[_validate_vendor(vendor)] = _validate_mapped_name(
            cfdx_name, "scheme"
        )

    def add_patch_mapping(self, vendor: str, cfdx_patch_type: int) -> None:
        # bool is an int subclass; -1 is the UNKNOWN sentinel of
        # map_patch_type() and PatchType ends at UNKNOWN=7, so only an
        # exact int in [0, 7] is a real patch type.
        if isinstance(cfdx_patch_type, bool) or not isinstance(cfdx_patch_type, int):
            raise TypeError(
                f"cfdx_patch_type must be int, got {type(cfdx_patch_type).__name__}"
            )
        if not 0 <= cfdx_patch_type <= _MAX_PATCH_TYPE:
            raise ValueError(
                f"cfdx_patch_type must be in [0, {_MAX_PATCH_TYPE}], "
                f"got {cfdx_patch_type}"
            )
        self._patch_map[_validate_vendor(vendor)] = cfdx_patch_type
