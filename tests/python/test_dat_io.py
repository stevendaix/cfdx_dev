from pathlib import Path

import h5py
import pytest
from cfdx.dat_io import (
    DatField,
    DatRestart,
    read_dat_restart,
    remap_dat_restart,
    write_dat_hdf5,
)

from cfdx import CFDXSession, save_case_with_dat


def test_read_dat_discovers_all_fields(tmp_path: Path) -> None:
    path = tmp_path / "state.dat"
    path.write_text(
        "CFDX-DAT 2\n"
        "cells 2\n"
        "iteration 42\n"
        "time 3.5\n"
        "field U 3\n"
        "1 2 3\n"
        "4 5 6\n"
        "field p 1\n"
        "10\n"
        "20\n"
        "field T 1\n"
        "300\n"
        "301\n"
        "field k 1\n"
        "0.1\n"
        "0.2\n"
        "field epsilon 1\n"
        "0.01\n"
        "0.02\n"
        "field omega 1\n"
        "1.0\n"
        "2.0\n",
        encoding="utf-8",
    )

    restart = read_dat_restart(path)

    assert restart.version == 2
    assert restart.cells == 2
    assert restart.iteration == 42
    assert restart.time == pytest.approx(3.5)
    assert set(restart.fields) == {"U", "p", "T", "k", "epsilon", "omega"}
    assert restart.fields["U"].dimension == 3
    assert restart.fields["U"].component(1) == [2.0, 5.0]
    assert restart.fields["T"].values == [300.0, 301.0]


def test_read_dat_accepts_current_v1_format(tmp_path: Path) -> None:
    path = tmp_path / "state.dat"
    path.write_text(
        "CFDX-DAT 1\n"
        "cells 1\n"
        "iteration 7\n"
        "time 1.25\n"
        "field U 3\n"
        "0.1 0.2 0.3\n"
        "field p 1\n"
        "12.0\n",
        encoding="utf-8",
    )

    restart = read_dat_restart(path)

    assert restart.version == 1
    assert set(restart.fields) == {"U", "p"}


def test_read_dat_accepts_native_v3_checkpoint_with_identity(tmp_path: Path) -> None:
    """A checkpoint in the layout the native C++ writer now emits."""
    path = tmp_path / "state.dat"
    path.write_text(
        "CFDX-DAT 3\n"
        "cells 1\n"
        "iteration 17\n"
        "time 2.5\n"
        "identity 8 6 1 12345678901234567890\n"
        "field U 3\n"
        "0.25 -0.15 0.05\n"
        "field p 1\n"
        "37.5\n"
        "optional_fields\n"
        "field T 1\n"
        "350.0\n",
        encoding="utf-8",
    )

    restart = read_dat_restart(path)

    assert restart.version == 3
    assert restart.iteration == 17
    assert restart.time == pytest.approx(2.5)
    assert restart.mesh_identity == (8, 6, 1, 12345678901234567890)
    assert set(restart.fields) == {"U", "p", "T"}
    assert restart.fields["U"].values == [0.25, -0.15, 0.05]
    assert restart.fields["p"].values == [37.5]
    assert restart.fields["T"].values == [350.0]


def test_read_dat_accepts_native_v4_sst_checkpoint_with_explicit_omega(
    tmp_path: Path,
) -> None:
    path = tmp_path / "sst-v4.dat"
    path.write_text(
        "CFDX-DAT 4\n"
        "cells 2\n"
        "iteration 23\n"
        "time 4.5\n"
        "identity 8 6 2 12345678901234567890\n"
        "field U 3\n"
        "0.25 -0.15 0.05 0.5 -0.3 0.1\n"
        "field p 1\n"
        "37.5 38.5\n"
        "optional_fields\n"
        "field k 1\n"
        "0.42 0.43\n"
        "field omega 1\n"
        "125.0 126.0\n",
        encoding="utf-8",
    )

    restart = read_dat_restart(path)

    assert restart.version == 4
    assert restart.iteration == 23
    assert restart.time == pytest.approx(4.5)
    assert restart.mesh_identity == (8, 6, 2, 12345678901234567890)
    assert restart.fields["k"].values == [0.42, 0.43]
    assert restart.fields["omega"].values == [125.0, 126.0]


def test_read_dat_accepts_native_v5_checkpoint_with_face_mass_flux(
    tmp_path: Path,
) -> None:
    path = tmp_path / "face-flux-v5.dat"
    path.write_text(
        "CFDX-DAT 5\n"
        "cells 2\n"
        "iteration 24\n"
        "time 4.75\n"
        "identity 8 6 2 12345678901234567890\n"
        "field U 3\n"
        "0.25 -0.15 0.05 0.5 -0.3 0.1\n"
        "field p 1\n"
        "37.5 38.5\n"
        "optional_fields\n"
        "field k 1\n"
        "0.42 0.43\n"
        "field omega 1\n"
        "125.0 126.0\n"
        "face_fields 6\n"
        "field mdot 1\n"
        "0.1 0.2 0.3 0.4 0.5 0.6\n",
        encoding="utf-8",
    )

    restart = read_dat_restart(path)

    assert restart.version == 5
    assert restart.mesh_identity == (8, 6, 2, 12345678901234567890)
    assert restart.fields["omega"].values == [125.0, 126.0]
    assert restart.face_fields is not None
    assert restart.face_fields["mdot"].values == pytest.approx(
        [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
    )


def test_read_dat_rejects_face_fields_in_v4_checkpoint(tmp_path: Path) -> None:
    path = tmp_path / "invalid-v4-face-fields.dat"
    path.write_text(
        "CFDX-DAT 4\n"
        "cells 1\n"
        "iteration 1\n"
        "time 0\n"
        "identity 8 6 1 42\n"
        "field U 3\n"
        "1 2 3\n"
        "field p 1\n"
        "4\n"
        "optional_fields\n"
        "face_fields 6\n"
        "field mdot 1\n"
        "0 0 0 0 0 0\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="require version 5"):
        read_dat_restart(path)


def test_read_dat_accepts_v3_checkpoint_without_optional_fields(tmp_path: Path) -> None:
    path = tmp_path / "state.dat"
    path.write_text(
        "CFDX-DAT 3\n"
        "cells 1\n"
        "iteration 1\n"
        "time 0\n"
        "identity 8 6 1 42\n"
        "field U 3\n"
        "1 2 3\n"
        "field p 1\n"
        "4\n"
        "optional_fields\n",
        encoding="utf-8",
    )

    restart = read_dat_restart(path)

    assert restart.mesh_identity == (8, 6, 1, 42)
    assert set(restart.fields) == {"U", "p"}


def test_read_dat_accepts_v2_optional_fields_marker(tmp_path: Path) -> None:
    """The native v2 writer emitted this marker; the reader skipped past it."""
    path = tmp_path / "state.dat"
    path.write_text(
        "CFDX-DAT 2\n"
        "cells 1\n"
        "iteration 3\n"
        "time 0.5\n"
        "field U 3\n"
        "1 2 3\n"
        "field p 1\n"
        "4\n"
        "optional_fields\n"
        "field k 1\n"
        "0.25\n",
        encoding="utf-8",
    )

    restart = read_dat_restart(path)

    assert set(restart.fields) == {"U", "p", "k"}
    assert restart.fields["k"].values == [0.25]
    assert restart.mesh_identity is None


@pytest.mark.parametrize(
    "payload",
    [
        # Identity cell count disagreeing with the declared cell count.
        (
            "CFDX-DAT 3\ncells 1\niteration 0\ntime 0\nidentity 8 6 7 42\n"
            "field U 3\n1 2 3\nfield p 1\n4\noptional_fields\n"
        ),
        # Missing identity section on a version that requires one.
        (
            "CFDX-DAT 3\ncells 1\niteration 0\ntime 0\n"
            "field U 3\n1 2 3\nfield p 1\n4\noptional_fields\n"
        ),
        # Non-integer identity component.
        (
            "CFDX-DAT 3\ncells 1\niteration 0\ntime 0\nidentity 8 6 1 notanumber\n"
            "field U 3\n1 2 3\nfield p 1\n4\noptional_fields\n"
        ),
        # Truncated identity.
        (
            "CFDX-DAT 3\ncells 1\niteration 0\ntime 0\nidentity 8 6 1\n"
            "field U 3\n1 2 3\nfield p 1\n4\noptional_fields\n"
        ),
    ],
)
def test_read_dat_rejects_invalid_v3_identity(tmp_path: Path, payload: str) -> None:
    path = tmp_path / "invalid.dat"
    path.write_text(payload, encoding="utf-8")
    with pytest.raises(ValueError):
        read_dat_restart(path)


@pytest.mark.parametrize(
    "payload",
    [
        "CFDX-DAT 2\ncells 1\niteration 0\ntime 0\n",
        "CFDX-DAT 2\ncells 1\niteration 0\ntime nan\nfield T 1\n1\n",
        "CFDX-DAT 2\ncells 1\niteration 0\ntime 0\nfield T 0\n1\n",
        "CFDX-DAT 2\ncells 1\niteration 0\ntime 0\nfield T 1\n1\nfield T 1\n2\n",
    ],
)
def test_read_dat_rejects_invalid_checkpoints(tmp_path: Path, payload: str) -> None:
    path = tmp_path / "invalid.dat"
    path.write_text(payload, encoding="utf-8")
    with pytest.raises(ValueError):
        read_dat_restart(path)


def test_hdf5_dat_roundtrip_all_fields(tmp_path: Path) -> None:
    restart = DatRestart(
        version=2,
        cells=2,
        iteration=12,
        time=4.5,
        fields={
            "U": DatField("U", 3, [1, 2, 3, 4, 5, 6]),
            "p": DatField("p", 1, [10, 11]),
            "T": DatField("T", 1, [300, 301]),
            "k": DatField("k", 1, [0.1, 0.2]),
            "omega": DatField("omega", 1, [2.0, 3.0]),
        },
    )
    path = tmp_path / "checkpoint.dat"
    write_dat_hdf5(path, restart)

    loaded = read_dat_restart(path)
    assert loaded == restart


def test_hdf5_checkpoint_persists_global_cell_ids_and_remaps(tmp_path: Path) -> None:
    restart = DatRestart(
        version=2,
        cells=4,
        iteration=9,
        time=1.5,
        fields={
            "p": DatField("p", 1, [10.0, 20.0, 30.0, 40.0]),
            "U": DatField("U", 3, [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]),
        },
        cell_ids=(100, 7, 42, 900),
    )
    path = tmp_path / "checkpoint-ids.h5"
    write_dat_hdf5(path, restart)
    loaded = read_dat_restart(path)
    assert loaded.cell_ids == (100, 7, 42, 900)

    remapped = remap_dat_restart(loaded, (42, 100, 900))
    assert remapped.cells == 3
    assert remapped.cell_ids == (42, 100, 900)
    assert remapped.fields["p"].values == [30.0, 10.0, 40.0]
    assert remapped.fields["U"].values == [7, 8, 9, 1, 2, 3, 10, 11, 12]
    path.unlink()


def test_dat_checkpoint_rejects_duplicate_global_cell_ids(tmp_path: Path) -> None:
    restart = DatRestart(
        version=2,
        cells=2,
        iteration=0,
        time=0.0,
        fields={"p": DatField("p", 1, [1.0, 2.0])},
        cell_ids=(5, 5),
    )
    with pytest.raises(ValueError, match="duplicate cell ids"):
        write_dat_hdf5(tmp_path / "bad.h5", restart)


def test_hdf5_dat_rejects_face_fields_with_wrong_face_count(tmp_path: Path) -> None:
    path = tmp_path / "checkpoint.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs.update(format="CFDX-DAT", version=5, cells=1, iteration=0, time=0.0)
        h5.create_group("fields")["p"] = [1.0]
        h5.create_dataset("mesh_identity", data=(8, 6, 1, 42), dtype="uint64")
        h5.create_group("face_fields")["mdot"] = [1.0] * 5

    with pytest.raises(ValueError, match="mdot.*invalid value count"):
        read_dat_restart(path)


def test_hdf5_dat_legacy_v5_without_optional_metadata_remains_readable(
    tmp_path: Path,
) -> None:
    path = tmp_path / "legacy-v5.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs.update(format="CFDX-DAT", version=5, cells=1, iteration=0, time=0.0)
        h5.create_group("fields")["p"] = [1.0]

    restart = read_dat_restart(path)
    assert restart.mesh_identity is None
    assert restart.face_fields is None
    assert restart.fields["p"].values == [1.0]


def test_save_case_with_native_v5_preserves_identity_and_face_mass_flux(
    tmp_path: Path,
) -> None:
    source = tmp_path / "solver.dat"
    source.write_text(
        "CFDX-DAT 5\n"
        "cells 2\n"
        "iteration 24\n"
        "time 4.75\n"
        "identity 8 6 2 12345678901234567890\n"
        "field U 3\n"
        "0.25 -0.15 0.05 0.5 -0.3 0.1\n"
        "field p 1\n"
        "37.5 38.5\n"
        "optional_fields\n"
        "face_fields 6\n"
        "field mdot 1\n"
        "0.1 -0.2 0.3 -0.4 0.5 -0.6\n",
        encoding="utf-8",
    )
    _, canonical = save_case_with_dat(
        CFDXSession(), tmp_path / "channel.cfdx.h5", source
    )

    assert read_dat_restart(canonical) == read_dat_restart(source)


@pytest.mark.parametrize(
    "values",
    [
        [1.0 + 9.0j, 2.0 + 10.0j],
        [1.0 + 0.0j, 2.0 + 0.0j],
        [True, False],
        [b"0.5", b"-0.25"],
    ],
)
def test_hdf5_dat_rejects_nonreal_face_datasets(tmp_path: Path, values) -> None:
    path = tmp_path / "checkpoint.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs.update(format="CFDX-DAT", version=5, cells=1, iteration=0, time=0.0)
        h5.create_group("fields")["p"] = [1.0]
        h5.create_dataset("mesh_identity", data=(4, 2, 1, 42), dtype="uint64")
        h5.create_group("face_fields")["mdot"] = values

    with pytest.raises(ValueError, match="mdot.*real numeric dtype"):
        read_dat_restart(path)


def test_hdf5_dat_preserves_binary64_face_precision(tmp_path: Path) -> None:
    path = tmp_path / "checkpoint.h5"
    values = [float.fromhex("0x1.0000000000001p+0"), -0.0]
    with h5py.File(path, "w") as h5:
        h5.attrs.update(format="CFDX-DAT", version=5, cells=1, iteration=0, time=0.0)
        h5.create_group("fields")["p"] = [1.0]
        h5.create_dataset("mesh_identity", data=(4, 2, 1, 2**64 - 1), dtype="uint64")
        h5.create_group("face_fields").create_dataset(
            "mdot", data=values, dtype="float64"
        )

    result = read_dat_restart(path)
    assert result.mesh_identity == (4, 2, 1, 2**64 - 1)
    assert [v.hex() for v in result.face_fields["mdot"].values] == [
        v.hex() for v in values
    ]


@pytest.mark.parametrize(
    "dtype, invalid",
    [
        ("int8", -1),
        (">i8", -2),
        ("float32", 1.5),
        ("float64", 1.0),
        ("float64", -0.75),
        ("S3", b"4"),
        ("bool", True),
        ("complex128", 5 + 2j),
    ],
)
def test_hdf5_cell_ids_reject_lossy_cast(tmp_path, dtype, invalid):
    import numpy as np

    path = tmp_path / "cell-ids.dat.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs.update(format="CFDX-DAT", version=2, cells=1, iteration=0, time=0.0)
        h5.create_group("fields").create_dataset("p", data=[4.0])
        h5.create_dataset("cell_ids", data=np.array([invalid], dtype=dtype))
    with pytest.raises(ValueError, match="non-negative integers"):
        read_dat_restart(path)


@pytest.mark.parametrize(
    "dtype, high", [("int16", 32767), (">i8", 2**63 - 1), (">u8", 2**64 - 1)]
)
def test_hdf5_cell_ids_keep_exact_integer_bits_across_byte_orders(
    tmp_path, dtype, high
):
    import numpy as np

    path = tmp_path / "cell-ids.dat.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs.update(format="CFDX-DAT", version=2, cells=2, iteration=0, time=0.0)
        h5.create_group("fields").create_dataset("p", data=[4.0, 7.0])
        h5.create_dataset("cell_ids", data=np.array([0, high], dtype=dtype))
    data = read_dat_restart(path)
    assert data.cell_ids == (0, high)
    assert remap_dat_restart(data, [high, 0]).fields["p"].values == [7.0, 4.0]


@pytest.mark.parametrize(
    "payload",
    [
        # Negative physical time.
        "CFDX-DAT 2\ncells 1\niteration 0\ntime -5\nfield p 1\n1\n",
        # Python-only numeric spellings the native reader rejects.
        "CFDX-DAT 2\ncells 1_0\niteration 0\ntime 0\nfield p 1\n" + "1 " * 10 + "\n",
        "CFDX-DAT +2\ncells 1\niteration 0\ntime 0\nfield p 1\n1\n",
        "CFDX-DAT 2\ncells 1\niteration 0\ntime 1_0\nfield p 1\n1\n",
        "CFDX-DAT 2\ncells 1\niteration 0\ntime 0\nfield p 1\n1_0\n",
        "CFDX-DAT 2\ncells ١\niteration 0\ntime 0\nfield p 1\n1\n",
        # The optional-fields marker is a single section marker.
        (
            "CFDX-DAT 2\ncells 1\niteration 0\ntime 0\noptional_fields\n"
            "optional_fields\nfield p 1\n1\n"
        ),
        # A '/' in a field name cannot round-trip through HDF5 groups.
        "CFDX-DAT 2\ncells 1\niteration 0\ntime 0\nfield a/b 1\n1\n",
    ],
)
def test_read_dat_rejects_non_native_tokens(tmp_path: Path, payload: str) -> None:
    path = tmp_path / "invalid.dat"
    path.write_text(payload, encoding="utf-8")
    with pytest.raises(ValueError):
        read_dat_restart(path)


def _restart(**overrides) -> DatRestart:
    values = {
        "version": 2,
        "cells": 1,
        "iteration": 0,
        "time": 0.0,
        "fields": {"p": DatField("p", 1, [1.0])},
    }
    values.update(overrides)
    return DatRestart(**values)


@pytest.mark.parametrize(
    "restart",
    [
        _restart(version=True),
        _restart(time=-1.0),
        _restart(time="1"),
        _restart(fields={"p": DatField("q", 1, [1.0])}),
        _restart(fields={"a/b": DatField("a/b", 1, [1.0])}),
        _restart(fields={"p": DatField("p", 1, [True])}),
        _restart(fields={"p": DatField("p", 1, ["1.0"])}),
        _restart(cell_ids=(2**64,)),
        _restart(cell_ids=(True,)),
        _restart(mesh_identity=(8, 6, 1, 42)),
    ],
)
def test_write_dat_rejects_invalid_restart(tmp_path: Path, restart) -> None:
    with pytest.raises(ValueError):
        write_dat_hdf5(tmp_path / "bad.h5", restart)


def test_write_dat_attributes_cannot_overwrite_or_destroy(tmp_path: Path) -> None:
    path = tmp_path / "checkpoint.h5"
    write_dat_hdf5(path, _restart())
    with pytest.raises(ValueError, match="reserved"):
        write_dat_hdf5(path, _restart(), {"cells": 99})
    with pytest.raises(ValueError):
        write_dat_hdf5(path, _restart(), {"revision": object()})
    # The pre-existing checkpoint survived both rejected writes.
    assert read_dat_restart(path).cells == 1


@pytest.mark.parametrize(
    "attrs, fields",
    [
        ({"version": 2.9}, {"p": [1.0]}),
        ({"cells": 1.9}, {"p": [1.0]}),
        ({"version": "2"}, {"p": [1.0]}),
        ({"time": -3.0}, {"p": [1.0]}),
        ({}, {"p": [1.0 + 9.0j]}),
        ({}, {"p": [True]}),
        ({}, {"p": [b"0.5"]}),
    ],
)
def test_hdf5_dat_rejects_lossy_metadata_and_fields(tmp_path, attrs, fields) -> None:
    path = tmp_path / "checkpoint.h5"
    base = {"format": "CFDX-DAT", "version": 2, "cells": 1, "iteration": 0, "time": 0.0}
    base.update(attrs)
    with h5py.File(path, "w") as h5:
        h5.attrs.update(base)
        group = h5.create_group("fields")
        for name, values in fields.items():
            group[name] = values
    with pytest.raises(ValueError):
        read_dat_restart(path)


def test_hdf5_dat_missing_attribute_is_value_error(tmp_path: Path) -> None:
    path = tmp_path / "checkpoint.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs.update(format="CFDX-DAT", version=2, iteration=0, time=0.0)
        h5.create_group("fields")["p"] = [1.0]
    with pytest.raises(ValueError, match="missing attribute"):
        read_dat_restart(path)


def test_remap_rejects_coerced_target_ids() -> None:
    restart = _restart(
        cells=2,
        fields={"p": DatField("p", 1, [10.0, 20.0])},
        cell_ids=(1, 2),
    )
    for target in ("12", [True, 2.0], [], [1, 2**64]):
        with pytest.raises(ValueError):
            remap_dat_restart(restart, target)


def test_component_rejects_coerced_index() -> None:
    field = DatField("U", 3, [1.0, 2.0, 3.0])
    for index in (True, 0.5, "1"):
        with pytest.raises(ValueError):
            field.component(index)


def test_dat_rejects_numpy_bool_and_complex64_scalars(tmp_path: Path) -> None:
    import numpy as np

    # np.bool_ is not a Python bool and np.complex64 is not a Python complex,
    # so both used to slip past _finite_real: booleans became 1.0/0.0 and the
    # imaginary part of a complex64 value/time was silently discarded.
    for restart in (
        _restart(time=np.bool_(True)),
        _restart(time=np.complex64(0.5 + 9.0j)),
        _restart(fields={"p": DatField("p", 1, [np.bool_(True)])}),
        _restart(fields={"p": DatField("p", 1, np.array([True]))}),
        _restart(fields={"p": DatField("p", 1, [np.complex64(1.0 + 2.0j)])}),
        _restart(
            fields={"p": DatField("p", 1, np.array([1.0 + 2.0j], dtype="complex64"))}
        ),
    ):
        with pytest.raises(ValueError, match="finite"):
            write_dat_hdf5(tmp_path / "bad.h5", restart)

    # The same applies to a boolean time attribute read back from HDF5.
    path = tmp_path / "bool-time.h5"
    with h5py.File(path, "w") as h5:
        h5.attrs.update(
            format="CFDX-DAT", version=2, cells=1, iteration=0, time=np.bool_(True)
        )
        h5.create_group("fields")["p"] = [1.0]
    with pytest.raises(ValueError, match="finite"):
        read_dat_restart(path)


def test_dat_pathlike_returning_non_text_uses_value_error_contract(
    tmp_path: Path,
) -> None:
    # isinstance(..., os.PathLike) passes, then Path() leaked a raw TypeError
    # for a __fspath__ returning bytes/int, unlike the ValueError a direct
    # int/bytes argument gets from the same boundary.
    class BadPath:
        def __init__(self, value: object) -> None:
            self.value = value

        def __fspath__(self) -> object:
            return self.value

    for bad in (BadPath(b"state.dat"), BadPath(123)):
        with pytest.raises(ValueError, match="string or path"):
            read_dat_restart(bad)
        with pytest.raises(ValueError, match="string or path"):
            write_dat_hdf5(bad, _restart())
