"""Checkpoint paths/reads and TUI rendering must fail cleanly, not raw."""

import json
import os

import pytest
from cfdx.case import Case
from cfdx.checkpoint import MAX_CHECKPOINT_BYTES, load_checkpoint, save_checkpoint
from cfdx.checkpoint_durable import save_checkpoint_durable

from cfdx import CFDXSession, Checkpoint, TuiRenderer

CHECKPOINT = Checkpoint(1, 2, 3, 4, 5, 1.5)


@pytest.mark.parametrize("path", [None, 123, b"cp.json", ["cp.json"]])
def test_checkpoint_path_must_be_text_or_pathlike(path):
    with pytest.raises(TypeError, match="checkpoint path"):
        save_checkpoint(CHECKPOINT, path)
    with pytest.raises(TypeError, match="checkpoint path"):
        load_checkpoint(path)


@pytest.mark.parametrize("path", ["", "   ", ".", "..", "a\x00b"])
def test_checkpoint_path_must_name_a_file(path):
    with pytest.raises(ValueError, match="checkpoint path"):
        save_checkpoint(CHECKPOINT, path)
    with pytest.raises(ValueError, match="checkpoint path"):
        load_checkpoint(path)


def test_checkpoint_path_directory_is_rejected_before_any_write(tmp_path):
    with pytest.raises(ValueError, match="directory"):
        save_checkpoint(CHECKPOINT, tmp_path)
    with pytest.raises(ValueError, match="directory"):
        load_checkpoint(tmp_path)
    assert not list(tmp_path.iterdir())


def test_load_checkpoint_read_is_bounded(tmp_path):
    path = tmp_path / "big.json"
    path.write_bytes(b" " * (MAX_CHECKPOINT_BYTES + 1))
    with pytest.raises(ValueError, match="bounded read"):
        load_checkpoint(path)


def test_load_checkpoint_rejects_non_utf8_and_huge_integers(tmp_path):
    path = tmp_path / "bad.json"
    path.write_bytes(b"\xff\xfe{}")
    with pytest.raises(ValueError, match="UTF-8"):
        load_checkpoint(path)
    payload = {
        "schema_version": 1,
        "case_revision": 10**30,
        "mesh_revision": 0,
        "physics_revision": 0,
        "numerics_revision": 0,
        "iteration": 0,
        "time": 0.0,
    }
    path.write_text(json.dumps(payload))
    with pytest.raises(ValueError, match="int64"):
        load_checkpoint(path)


def test_save_checkpoint_rejects_huge_integers_without_writing(tmp_path):
    path = tmp_path / "cp.json"
    with pytest.raises(ValueError, match="int64"):
        save_checkpoint(Checkpoint(10**30, 0, 0, 0, 0, 0.0), path)
    assert not path.exists()
    assert not list(tmp_path.iterdir())


@pytest.mark.skipif(
    os.name != "posix" or not hasattr(os, "O_DIRECTORY"),
    reason="directory durability protocol is POSIX-only",
)
def test_durable_validates_before_opening_the_directory(tmp_path):
    with pytest.raises(TypeError, match="Checkpoint"):
        save_checkpoint_durable(None, tmp_path / "cp.json")
    with pytest.raises(ValueError, match="directory"):
        save_checkpoint_durable(CHECKPOINT, tmp_path)
    assert not list(tmp_path.iterdir())


def test_tui_name_cannot_inject_terminal_controls():
    session = CFDXSession(case=Case(name="evil\x1b[2J\na\udcff"))
    rendered = TuiRenderer.render(session)
    assert "\x1b" not in rendered
    assert len(rendered.splitlines()) == 5
    rendered.encode("utf-8")


def test_tui_name_is_bounded_and_blank_falls_back():
    session = CFDXSession(case=Case(name="x" * 5000))
    assert len(TuiRenderer.render(session).splitlines()[0]) < 230
    session = CFDXSession(case=Case(name="   "))
    assert "Case: untitled" in TuiRenderer.render(session)


@pytest.mark.parametrize("session", [None, object(), "session"])
def test_tui_requires_a_session(session):
    with pytest.raises(TypeError, match="CFDXSession"):
        TuiRenderer.render(session)


def test_tui_rejects_mutated_invalid_state():
    session = CFDXSession()
    session.time = float("inf")
    with pytest.raises(ValueError, match="time"):
        TuiRenderer.render(session)
    session = CFDXSession()
    session.iteration = -1
    with pytest.raises(ValueError, match="iteration"):
        TuiRenderer.render(session)
    session = CFDXSession()
    session.state = "READY"
    with pytest.raises(ValueError, match="state"):
        TuiRenderer.render(session)


def test_tui_name_cannot_inject_format_or_separator_characters():
    # Bidi overrides, zero-width/BOM, soft hyphen and line/paragraph
    # separators must not reach the terminal either: they can reorder
    # the displayed name or forge extra status lines (splitlines).
    for char in ("\u202e", "\u200b", "\ufeff", "\u00ad", "\u2028", "\u2029"):
        session = CFDXSession(case=Case(name=f"evil{char}name"))
        rendered = TuiRenderer.render(session)
        assert char not in rendered
        assert len(rendered.splitlines()) == 5
        assert "Case: evil?name" in rendered


def test_tui_judges_hostile_subclasses_on_the_stored_value():
    class EvilStr(str):
        def __iter__(self):
            raise RuntimeError("iter boom")

        def strip(self, *args, **kwargs):
            raise RuntimeError("strip boom")

    class LyingInt(int):
        def __new__(cls, value):
            return super().__new__(cls, value)

        def __lt__(self, other):
            return False

        def __gt__(self, other):
            return False

        def __format__(self, spec=""):
            return "999"

    class LyingFloat(float):
        def __new__(cls, value):
            return super().__new__(cls, value)

        def __float__(self):
            return 1.0

    session = CFDXSession()
    session.case.name = EvilStr("hello")
    assert "Case: hello" in TuiRenderer.render(session)
    for value in (-5, 2**70):
        session = CFDXSession()
        session.iteration = LyingInt(value)
        with pytest.raises(ValueError, match="iteration"):
            TuiRenderer.render(session)
    for value in (float("inf"), -3.0, float("nan")):
        session = CFDXSession()
        session.time = LyingFloat(value)
        with pytest.raises(ValueError, match="time"):
            TuiRenderer.render(session)


def test_tui_mutated_case_fails_cleanly():
    for case in (None, object()):
        session = CFDXSession()
        session.case = case
        with pytest.raises(ValueError, match="case"):
            TuiRenderer.render(session)

    class HostileCase:
        @property
        def name(self):
            raise RuntimeError("name boom")

    session = CFDXSession()
    session.case = HostileCase()
    with pytest.raises(ValueError, match="case"):
        TuiRenderer.render(session)


def test_tui_negative_zero_time_and_long_name_bounds():
    session = CFDXSession()
    session.time = -0.0
    assert "Time: 0" in TuiRenderer.render(session)
    assert "Time: -0" not in TuiRenderer.render(session)
    # Leading blanks do not eat the display budget, and a name that
    # fits after trimming trailing blanks is not truncated.
    session = CFDXSession(case=Case(name=" " * 100_000 + "x" * 5_000))
    first = TuiRenderer.render(session).splitlines()[0]
    assert first.endswith("…") and len(first) < 230
    session = CFDXSession(case=Case(name="x" * 200 + " " * 100_000))
    first = TuiRenderer.render(session).splitlines()[0]
    assert first == "CFDX | Case: " + "x" * 200
