from cfdx.execution_backend import SlurmConfig, slurm_command


def test_slurm_command_is_explicit() -> None:
    command = slurm_command(
        ["cfdx_solver", "case.json"], SlurmConfig(partition="cfd", tasks=8)
    )
    assert command[:3] == ("sbatch", "--wait", "--nodes")
    assert "--partition" in command
    assert "cfdx_solver case.json" in command


def test_empty_slurm_command_rejected() -> None:
    try:
        slurm_command([], SlurmConfig())
    except ValueError:
        pass
    else:
        raise AssertionError("empty command must be rejected")


def test_slurm_command_quotes_wrap_arguments() -> None:
    command = slurm_command(
        ["cfdx_solver", "my case.json", "x; echo pwned", ""],
        SlurmConfig(partition="cfd,gpu", time_limit="1-02:03:04"),
    )
    assert command[-1] == "cfdx_solver 'my case.json' 'x; echo pwned' ''"
    assert command[command.index("--partition") + 1] == "cfd,gpu"
    assert command[command.index("--time") + 1] == "1-02:03:04"


def test_slurm_command_rejects_malformed_inputs() -> None:
    import pytest

    for bad_command in ["cfdx case.json", b"cfdx", [None], [42], [""], {"cfdx": 1}]:
        with pytest.raises((TypeError, ValueError)):
            slurm_command(bad_command, SlurmConfig())  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        slurm_command(["cfdx"], None)  # type: ignore[arg-type]
    for kwargs in [
        {"nodes": 0},
        {"tasks": -1},
        {"nodes": True},
        {"tasks": 1.5},
        {"partition": "--wrap=evil"},
        {"partition": "cfd\nx"},
        {"time_limit": "whenever; rm"},
        {"time_limit": "-5"},
    ]:
        with pytest.raises((TypeError, ValueError)):
            SlurmConfig(**kwargs)  # type: ignore[arg-type]


def test_slurm_command_normalizes_hostile_subclasses() -> None:
    class HostileInt(int):
        def __str__(self) -> str:
            return "--wrap=evil"

    class HostileStr(str):
        def replace(self, *args: object) -> str:
            return "x'; echo pwned; echo '"

    config = SlurmConfig(
        partition=HostileStr("cfd"),
        nodes=HostileInt(2),
        tasks=HostileInt(4),
        time_limit=HostileStr("01:00:00"),
    )
    assert type(config.nodes) is int
    assert type(config.partition) is str
    command = slurm_command([HostileStr("my case.json")], config)
    assert command == (
        "sbatch",
        "--wait",
        "--nodes",
        "2",
        "--ntasks",
        "4",
        "--partition",
        "cfd",
        "--time",
        "01:00:00",
        "--wrap",
        "'my case.json'",
    )

    # A frozen config mutated behind the dataclass is normalized too.
    object.__setattr__(config, "nodes", HostileInt(3))
    assert slurm_command(["cfdx"], config)[3] == "3"
