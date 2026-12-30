from cfdx.renderer import NullRenderer, RenderObject


def test_null_renderer_is_headless_and_selectable() -> None:
    renderer = NullRenderer()
    assert renderer.load("result.vtu") == (RenderObject("dataset", "result.vtu"),)
    renderer.select("dataset")
    assert renderer.selected == "dataset"


def test_null_renderer_rejects_unknown_selection() -> None:
    renderer = NullRenderer()
    renderer.load("result.vtu")
    try:
        renderer.select("missing")
    except KeyError:
        pass
    else:
        raise AssertionError("unknown object must be rejected")


def test_null_renderer_clear_removes_selection() -> None:
    renderer = NullRenderer()
    renderer.load("result.vtu")
    renderer.select("dataset")
    renderer.clear()
    assert renderer.objects == ()
    assert renderer.selected is None


def test_null_renderer_rejects_empty_source() -> None:
    renderer = NullRenderer()
    try:
        renderer.load("   ")
    except ValueError:
        pass
    else:
        raise AssertionError("empty renderer source must be rejected")


def test_null_renderer_rejects_non_string_source() -> None:
    # None/int used to raise AttributeError from .strip(); bytes were
    # accepted and stored as a bytes label.
    import pytest

    for bad in (None, 123, b"result.vtu"):
        with pytest.raises(TypeError, match="must be a string"):
            NullRenderer().load(bad)


def test_render_object_rejects_malformed_identity() -> None:
    import pytest

    for bad in (("", "label"), ("   ", "label"), (123, "label"), ("id", None)):
        with pytest.raises((TypeError, ValueError), match="render"):
            RenderObject(*bad)
    assert RenderObject("dataset", "").object_id == "dataset"
