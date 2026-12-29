from cfdx.output import OutputThrottle


def test_throttle_batches_and_preserves_stream() -> None:
    emitted = []
    throttle = OutputThrottle(
        lambda line, is_stderr: emitted.append((line, is_stderr)),
        interval=0.05,
        max_lines=2,
    )
    throttle.push("a", False)
    throttle.push("b", True)
    assert throttle.flush(now=1.0) == 2
    assert emitted == [("a", False), ("b", True)]
    throttle.push("c", False)
    assert throttle.flush(now=1.01) == 0
    assert throttle.pending() == 1
    assert throttle.flush(now=1.06) == 1
    assert emitted[-1] == ("c", False)


def test_throttle_validates_limits() -> None:
    emitted = []
    for interval, max_lines in ((0, 10), (0.1, 0)):
        try:
            OutputThrottle(emitted.append, interval=interval, max_lines=max_lines)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid limits must raise ValueError")


def test_throttle_rejects_non_finite_or_mistyped_limits() -> None:
    import pytest

    for interval in (float("nan"), float("inf"), 10**400):
        with pytest.raises(ValueError):
            OutputThrottle(lambda line, is_stderr: None, interval=interval)
    for interval in (True, "0.1"):
        with pytest.raises(TypeError):
            OutputThrottle(lambda line, is_stderr: None, interval=interval)
    for max_lines in (True, 2.5, "10"):
        with pytest.raises(TypeError):
            OutputThrottle(lambda line, is_stderr: None, max_lines=max_lines)
    with pytest.raises(TypeError):
        OutputThrottle(None)  # type: ignore[arg-type]


def test_throttle_first_flush_is_not_throttled() -> None:
    emitted = []
    throttle = OutputThrottle(
        lambda line, is_stderr: emitted.append(line), interval=0.05
    )
    throttle.push("a")
    assert throttle.flush(now=0.01) == 1
    assert emitted == ["a"]


def test_throttle_rejects_mistyped_push_and_flush_time() -> None:
    import pytest

    throttle = OutputThrottle(lambda line, is_stderr: None)
    with pytest.raises(TypeError):
        throttle.push(123)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        throttle.push("a", "yes")  # type: ignore[arg-type]
    throttle.push("a")
    with pytest.raises(ValueError):
        throttle.flush(now=float("nan"))
    assert throttle.pending() == 1
    assert throttle.flush(now=1.0) == 1


def test_throttle_keeps_undelivered_lines_when_emit_raises() -> None:
    import pytest

    seen = []

    def emit(line, is_stderr):
        seen.append(line)
        if line == "b":
            raise RuntimeError("ui gone")

    throttle = OutputThrottle(emit, interval=0.05, max_lines=10)
    for line in "abcd":
        throttle.push(line)
    with pytest.raises(RuntimeError):
        throttle.flush(now=1.0)
    assert seen == ["a", "b"]
    assert throttle.pending() == 2
    seen.clear()
    assert throttle.flush(now=2.0) == 2
    assert seen == ["c", "d"]
