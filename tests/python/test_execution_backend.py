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


def test_slurm_config_normalizes_before_validating() -> None:
    import pytest

    class LyingLen(str):
        def __len__(self) -> int:
            return 3

    class HostileHash(str):
        def __hash__(self) -> int:
            raise RuntimeError("boom")

    class HostileLen(str):
        def __len__(self) -> int:
            raise RuntimeError("boom")

    class LyingSplit(str):
        def partition(self, sep: str) -> tuple[str, str, str]:
            return ("1", "", "")

        def split(self, *args: object) -> list[str]:
            return ["5"]

    # The stored value is what sbatch receives, so validation must judge
    # the exact text, not what a subclass claims about itself.
    with pytest.raises(ValueError):
        SlurmConfig(partition=LyingLen("a" * 300))
    with pytest.raises(ValueError):
        SlurmConfig(time_limit=LyingSplit("0"))
    with pytest.raises(ValueError):
        SlurmConfig(time_limit=LyingSplit("1:99"))
    assert SlurmConfig(partition=HostileHash("cfd")).partition == "cfd"
    assert SlurmConfig(partition=HostileLen("cfd")).partition == "cfd"
    assert SlurmConfig(time_limit=HostileHash("01:00:00")).time_limit == "01:00:00"


def test_slurm_days_hours_without_minutes_bounded_like_with_minutes() -> None:
    import pytest

    assert SlurmConfig(time_limit="1-23").time_limit == "1-23"
    for bad in ["1-60", "1-99"]:
        with pytest.raises(ValueError):
            SlurmConfig(time_limit=bad)


def test_command_and_timeout_judged_on_stored_value() -> None:
    import pytest
    from cfdx.runner import validate_command, validate_timeout

    class LyingContains(str):
        def __contains__(self, item: object) -> bool:
            return False

    class LyingBool(str):
        def __bool__(self) -> bool:
            return True

        def __len__(self) -> int:
            return 5

    class HostileFloat(float):
        def __float__(self) -> float:
            raise RuntimeError("boom")

    class LyingFloat(float):
        def __float__(self) -> float:
            return 1.0

    with pytest.raises(ValueError):
        validate_command([LyingContains("a\x00b")])
    with pytest.raises(ValueError):
        validate_command([LyingBool("")])
    assert validate_command([LyingContains("cfdx")]) == ("cfdx",)
    assert type(validate_command([LyingContains("cfdx")])[0]) is str
    assert validate_timeout(HostileFloat(5.0)) == 5.0
    with pytest.raises(ValueError):
        validate_timeout(LyingFloat(-5.0))
    with pytest.raises(ValueError):
        validate_timeout(LyingFloat(float("nan")))
