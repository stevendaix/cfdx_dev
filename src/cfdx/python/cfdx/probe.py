"""Point-probe model and CSV export contracts for the CFDX application layer.

The native solver already samples point probes and emits their time history to a
probe CSV (see ``cfdx::io::write_probe_csv`` and ``cfdx.probe_validation``). This
module owns the *definition* side of that contract — the probe catalogue the
Workbench editor populates and the solver argv it serializes to
(``--probe <name>:<x>,<y>,<z>:<field>`` / ``--probe-csv PATH``) — so the GUI and
the application layer never duplicate the probe schema that lives in C++.

It is a deliberately leaf module: only the standard library is imported, so it
can be used by :mod:`cfdx.case` and :mod:`cfdx.application.commands` without
introducing import cycles.
"""

from __future__ import annotations

import math
import unicodedata
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Any

# Mirrors the live-stream name bound in cfdx.probe_stream: a longer name
# would be rejected when its first sample arrives, losing the whole run's
# live history for that probe.
_MAX_NAME_BYTES = 4096


def _exact_text(value: object) -> str | None:
    """Return the stored text of a ``str`` (subclass) without dispatching
    to overridden methods, or ``None`` for non-text values."""
    if not isinstance(value, str):
        return None
    return str.__str__(value)


def _finite_number(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite real number")  # noqa: TRY004
    try:
        # Exact slots: a hostile int/float subclass must be judged on its
        # stored value, never leak its own __float__ exception.
        number = (
            float.__float__(value) if isinstance(value, float) else int.__float__(value)
        )
    except OverflowError as exc:
        raise ValueError(f"{name} must be a finite real number") from exc
    if not math.isfinite(number):
        raise ValueError(f"{name} must be a finite real number")
    return number


def _sequence(value: object, name: str) -> tuple[object, ...]:
    if isinstance(value, (str, bytes, bytearray, Mapping)) or not isinstance(
        value, Sequence
    ):
        raise ValueError(f"{name} must be a sequence")  # noqa: TRY004
    if isinstance(value, list):
        return tuple(list.__iter__(value))
    if isinstance(value, tuple):
        return tuple(tuple.__iter__(value))
    try:
        return tuple(value)
    except Exception as exc:
        raise ValueError(f"{name} must be a sequence") from exc


def nearest_probe(
    coordinates: Sequence[Sequence[float]],
    values: Sequence[float],
    point: Sequence[float],
) -> float:
    """Return the value at the nearest sample point."""
    raw_coordinates = _sequence(coordinates, "coordinates")
    raw_values = _sequence(values, "values")
    raw_point = _sequence(point, "probe point")
    if len(raw_coordinates) != len(raw_values) or not raw_coordinates:
        raise ValueError("coordinates and values must be non-empty and aligned")
    if not raw_point:
        raise ValueError("probe point must not be empty")
    target = tuple(
        _finite_number(component, "probe point component") for component in raw_point
    )
    samples = []
    for coord in raw_coordinates:
        row = _sequence(coord, "coordinate")
        if len(row) != len(target):
            raise ValueError("coordinate dimensions must match the probe")
        samples.append(
            tuple(_finite_number(component, "coordinate") for component in row)
        )
    checked_values = tuple(_finite_number(value, "probe value") for value in raw_values)

    # Halve before subtracting and scale every sample by one global factor
    # so extreme-but-finite coordinates cannot overflow the squared
    # distance; a per-sample scale would make all 1-D distances equal.
    all_differences = [
        [sample[j] / 2.0 - target[j] / 2.0 for j in range(len(target))]
        for sample in samples
    ]
    scale = max(
        (abs(difference) for row in all_differences for difference in row),
        default=0.0,
    )
    if scale == 0.0:
        return checked_values[0]
    index = min(
        range(len(samples)),
        key=lambda i: math.fsum(
            (difference / scale) ** 2 for difference in all_differences[i]
        ),
    )
    return checked_values[index]


class ProbeField(Enum):
    """A scalar field that may be sampled at a point probe.

    ``cli`` is the token accepted by the solver ``--probe`` option; ``unit`` is
    the SI unit reported in the probe CSV metadata. Members mirror
    ``cfdx::physics::IncompressibleProbeField`` so the Python and C++ schemas stay
    in lock-step.
    """

    PRESSURE = ("p", "Pa")
    U_X = ("u_x", "m/s")
    U_Y = ("u_y", "m/s")
    U_Z = ("u_z", "m/s")
    U_MAGNITUDE = ("u_mag", "m/s")

    def __init__(self, cli: str, unit: str) -> None:
        self.cli = cli
        self.unit = unit

    @classmethod
    def from_cli(cls, token: str) -> ProbeField:
        exact = _exact_text(token)
        if exact is None:
            raise ValueError("--probe field must be text")
        token = exact.strip()
        for member in cls:
            if member.cli == token:
                return member
        raise ValueError(
            "--probe field must be one of " + ", ".join(member.cli for member in cls)
        )


@dataclass(frozen=True)
class Probe:
    """A single point probe: a labelled location and the field to sample."""

    name: str
    x: float
    y: float
    z: float
    field: ProbeField = ProbeField.PRESSURE

    def __post_init__(self) -> None:
        # Normalize to exact stored values first: a hostile str/float
        # subclass must neither leak its own exceptions here nor break
        # spec()/to_dict() later through an overridden __format__.
        name = _exact_text(self.name)
        if (
            name is None
            or not name.strip()
            or name != name.strip()
            or name.startswith("#")
            or any(
                character in ",:"
                or unicodedata.category(character) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
                or 127 <= ord(character) <= 159
                for character in name
            )
        ):
            # ':' and ',' are the --probe spec separators, a leading '#'
            # would turn the CSV data row into a comment, and control,
            # format (bidi/ZWSP) or line-separator characters would break
            # or spoof the CSV/stream framing (the stream contract
            # rejects the C1 range too).
            raise ValueError(
                "probe name must be non-blank, unpadded, not start with "
                "'#', and be free of commas, colons and control "
                f"characters: {name!r}"
            )
        try:
            encoded_name = name.encode("utf-8")
        except UnicodeEncodeError as exc:
            raise ValueError(f"probe name must be UTF-8 encodable: {name!r}") from exc
        if len(encoded_name) > _MAX_NAME_BYTES:
            raise ValueError(
                f"probe name must be at most {_MAX_NAME_BYTES} UTF-8 bytes: {name!r}"
            )
        if not isinstance(self.field, ProbeField):
            raise ValueError(f"probe {name!r} field must be a ProbeField")  # noqa: TRY004
        object.__setattr__(self, "name", name)
        for axis_name in ("x", "y", "z"):
            try:
                coordinate = _finite_number(
                    getattr(self, axis_name), f"{axis_name} coordinate"
                )
            except ValueError as exc:
                raise ValueError(
                    f"probe {name!r} has a non-finite {axis_name} coordinate"
                ) from exc
            object.__setattr__(self, axis_name, coordinate)

    def spec(self) -> str:
        """Serialize to the token accepted by the solver ``--probe`` option."""
        self.__post_init__()
        return f"{self.name}:{self.x},{self.y},{self.z}:{self.field.cli}"

    def to_dict(self) -> dict[str, Any]:
        """Serialize to the case-file representation."""
        self.__post_init__()
        return {
            "name": self.name,
            "x": self.x,
            "y": self.y,
            "z": self.z,
            "field": self.field.cli,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> Probe:
        """Rebuild a probe from its case-file representation."""
        if not isinstance(data, Mapping):
            raise ValueError("probe definition must be a mapping")  # noqa: TRY004
        # Snapshot once, judging stored contents: dict subclasses via
        # exact slots, other mappings fail-closed on any hostile access.
        if isinstance(data, dict):
            raw_items = [
                (key, dict.__getitem__(data, key)) for key in dict.__iter__(data)
            ]
        else:
            try:
                raw_items = list(data.items())
            except Exception as exc:
                raise ValueError("probe definition must be a mapping") from exc
        snapshot: dict[str, Any] = {}
        for key, value in raw_items:
            exact_key = _exact_text(key)
            if exact_key is None:
                raise ValueError("unknown probe definition field")
            snapshot[exact_key] = value
        unknown = [
            key for key in snapshot if key not in {"name", "x", "y", "z", "field"}
        ]
        if unknown:
            raise ValueError(f"unknown probe definition field: {unknown[0]!r}")
        missing = [key for key in ("name", "x", "y", "z") if key not in snapshot]
        if missing:
            raise ValueError(f"probe definition is missing {missing[0]!r}")
        return cls(
            name=snapshot["name"],
            x=_finite_number(snapshot["x"], "x coordinate"),
            y=_finite_number(snapshot["y"], "y coordinate"),
            z=_finite_number(snapshot["z"], "z coordinate"),
            field=ProbeField.from_cli(snapshot.get("field", ProbeField.PRESSURE.cli)),
        )


@dataclass
class ProbeCatalog:
    """The mutable catalogue of probes attached to a case.

    The catalogue is the bridge between the Workbench probe editor and the
    solver argv: :meth:`specs` yields the ``--probe`` payloads and
    :meth:`csv_path` resolves the ``--probe-csv`` target. Probes are validated on
    insertion (finite location, non-empty name, no comma in the name) and their
    names must be unique, matching the constraints enforced by the native
    ``parse_probe``.
    """

    probes: list[Probe] = field(default_factory=list)

    def __post_init__(self) -> None:
        if not isinstance(self.probes, (list, tuple)):
            raise ValueError("probe catalogue must contain a list of probes")  # noqa: TRY004
        # Copy so catalogue edits never alias the caller's list (e.g. the
        # case probe list handed in by the application layer), judging a
        # hostile list/tuple subclass on its stored items.
        self.probes = list(_sequence(self.probes, "probe catalogue"))
        self.validate()

    def add(self, probe: Probe) -> None:
        self._validate_insertion(probe)
        self.probes.append(probe)

    def remove(self, name: str) -> bool:
        exact = _exact_text(name)
        if exact is None:
            return False
        self.validate()
        before = len(self.probes)
        self.probes = [probe for probe in self.probes if probe.name != exact]
        return len(self.probes) != before

    def specs(self) -> list[str]:
        """Return the ``--probe`` payloads, one per probe, in declaration order."""
        # Revalidate: the list is public, so a catalogue mutated behind
        # add() must not serialize duplicates or non-probes to argv.
        self.validate()
        return [probe.spec() for probe in self.probes]

    def names(self) -> list[str]:
        self.validate()
        return [probe.name for probe in self.probes]

    def has(self, name: str) -> bool:
        exact = _exact_text(name)
        if exact is None:
            return False
        self.validate()
        return any(probe.name == exact for probe in self.probes)

    def csv_path(self, project_path: str | Path) -> Path:
        """Resolve the ``--probe-csv`` target next to a saved case file."""
        exact_path = _exact_text(project_path)
        if exact_path is not None:
            if not exact_path.strip() or "\x00" in exact_path:
                raise ValueError("probe CSV project path must be a non-empty path")
            project_path = exact_path
        try:
            case_path = Path(project_path)
        except Exception as exc:
            raise ValueError("probe CSV project path must be a path") from exc
        if not case_path.name or case_path.stem in {"", ".", ".."}:
            raise ValueError("probe CSV project path must name a case file")
        destination = case_path.parent / f"{case_path.stem}.probes.csv"
        destination.parent.mkdir(parents=True, exist_ok=True)
        return destination

    def _validate_insertion(self, probe: Probe) -> None:
        if not isinstance(probe, Probe):
            raise ValueError("probe catalogue entries must be Probe values")  # noqa: TRY004
        probe.__post_init__()
        if self.has(probe.name):
            raise ValueError(f"probe name must be unique: {probe.name!r}")

    def validate(self) -> None:
        if not isinstance(self.probes, (list, tuple)):
            raise ValueError("probe catalogue must contain a list of probes")  # noqa: TRY004
        # Snapshot through exact slots so a hostile list assigned after
        # construction is judged on its stored items, and later reads
        # never dispatch to its overridden methods.
        self.probes = list(_sequence(self.probes, "probe catalogue"))
        seen: set[str] = set()
        for probe in self.probes:
            if not isinstance(probe, Probe):
                raise ValueError("probe catalogue entries must be Probe values")  # noqa: TRY004
            probe.__post_init__()
            if probe.name in seen:
                raise ValueError(f"probe name must be unique: {probe.name!r}")
            seen.add(probe.name)
