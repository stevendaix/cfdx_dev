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
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Any

# Mirrors the live-stream name bound in cfdx.probe_stream: a longer name
# would be rejected when its first sample arrives, losing the whole run's
# live history for that probe.
_MAX_NAME_BYTES = 4096


def _finite_number(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite real number")  # noqa: TRY004
    try:
        number = float(value)
    except OverflowError as exc:
        raise ValueError(f"{name} must be a finite real number") from exc
    if not math.isfinite(number):
        raise ValueError(f"{name} must be a finite real number")
    return number


def _sequence(value: object, name: str) -> Sequence[object]:
    if isinstance(value, (str, bytes, bytearray, Mapping)) or not isinstance(
        value, Sequence
    ):
        raise ValueError(f"{name} must be a sequence")  # noqa: TRY004
    return value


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
        if not isinstance(token, str):
            raise ValueError("--probe field must be text")  # noqa: TRY004
        token = token.strip()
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
        if (
            not isinstance(self.name, str)
            or not self.name.strip()
            or self.name != self.name.strip()
            or self.name.startswith("#")
            or any(
                character in ",:\u2028\u2029"
                or ord(character) < 32
                or 127 <= ord(character) <= 159
                for character in self.name
            )
        ):
            # ':' and ',' are the --probe spec separators, a leading '#'
            # would turn the CSV data row into a comment, and control or
            # line-separator characters would break the CSV/stream
            # framing (the stream contract rejects the C1 range too).
            raise ValueError(
                "probe name must be non-blank, unpadded, not start with "
                "'#', and be free of commas, colons and control "
                f"characters: {self.name!r}"
            )
        try:
            encoded_name = self.name.encode("utf-8")
        except UnicodeEncodeError as exc:
            raise ValueError(
                f"probe name must be UTF-8 encodable: {self.name!r}"
            ) from exc
        if len(encoded_name) > _MAX_NAME_BYTES:
            raise ValueError(
                f"probe name must be at most {_MAX_NAME_BYTES} UTF-8 bytes: "
                f"{self.name!r}"
            )
        if not isinstance(self.field, ProbeField):
            raise ValueError(f"probe {self.name!r} field must be a ProbeField")  # noqa: TRY004
        for axis_name, coordinate in (("x", self.x), ("y", self.y), ("z", self.z)):
            try:
                _finite_number(coordinate, f"{axis_name} coordinate")
            except ValueError as exc:
                raise ValueError(
                    f"probe {self.name!r} has a non-finite {axis_name} coordinate"
                ) from exc

    def spec(self) -> str:
        """Serialize to the token accepted by the solver ``--probe`` option."""
        return f"{self.name}:{self.x},{self.y},{self.z}:{self.field.cli}"

    def to_dict(self) -> dict[str, Any]:
        """Serialize to the case-file representation."""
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
        unknown = [key for key in data if key not in {"name", "x", "y", "z", "field"}]
        if unknown:
            raise ValueError(f"unknown probe definition field: {unknown[0]!r}")
        missing = [key for key in ("name", "x", "y", "z") if key not in data]
        if missing:
            raise ValueError(f"probe definition is missing {missing[0]!r}")
        return cls(
            name=data["name"],
            x=_finite_number(data["x"], "x coordinate"),
            y=_finite_number(data["y"], "y coordinate"),
            z=_finite_number(data["z"], "z coordinate"),
            field=ProbeField.from_cli(data.get("field", ProbeField.PRESSURE.cli)),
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
        # case probe list handed in by the application layer).
        self.probes = list(self.probes)
        self.validate()

    def add(self, probe: Probe) -> None:
        self._validate_insertion(probe)
        self.probes.append(probe)

    def remove(self, name: str) -> bool:
        if not isinstance(name, str):
            return False
        before = len(self.probes)
        self.probes = [probe for probe in self.probes if probe.name != name]
        return len(self.probes) != before

    def specs(self) -> list[str]:
        """Return the ``--probe`` payloads, one per probe, in declaration order."""
        return [probe.spec() for probe in self.probes]

    def names(self) -> list[str]:
        return [probe.name for probe in self.probes]

    def has(self, name: str) -> bool:
        return isinstance(name, str) and any(
            probe.name == name for probe in self.probes
        )

    def csv_path(self, project_path: str | Path) -> Path:
        """Resolve the ``--probe-csv`` target next to a saved case file."""
        if isinstance(project_path, str) and (
            not project_path.strip() or "\x00" in project_path
        ):
            raise ValueError("probe CSV project path must be a non-empty path")
        try:
            case_path = Path(project_path)
        except (TypeError, ValueError) as exc:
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
        if not isinstance(self.probes, list):
            raise ValueError("probe catalogue must contain a list of probes")  # noqa: TRY004
        seen: set[str] = set()
        for probe in self.probes:
            if not isinstance(probe, Probe):
                raise ValueError("probe catalogue entries must be Probe values")  # noqa: TRY004
            probe.__post_init__()
            if probe.name in seen:
                raise ValueError(f"probe name must be unique: {probe.name!r}")
            seen.add(probe.name)
