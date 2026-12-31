from __future__ import annotations

import pytest
from cfdx.visualization_pipeline import (
    VisualizationOperation,
    VisualizationPipeline,
)


class FakeDataset:
    def __init__(self, history=(), fields=("p", "U")):
        self.history = tuple(history)
        vector = type("Vector", (), {"ndim": 2, "shape": (4, 3)})()
        self.point_data = {"p": object(), "U": vector}
        self.cell_data = {}
        self.fields = fields

    def contour(self, *, isosurfaces, scalars):
        return FakeDataset((*self.history, ("contour", isosurfaces, scalars)))

    def slice(self, *, normal):
        return FakeDataset((*self.history, ("slice", normal)))

    def glyph(self, **kwargs):
        return FakeDataset((*self.history, ("glyph", kwargs)))

    def clip(self, **kwargs):
        return FakeDataset((*self.history, ("clip", kwargs)))

    def threshold(self, **kwargs):
        return FakeDataset((*self.history, ("threshold", kwargs)))


def test_pipeline_replays_ordered_operations_without_mutating_source():
    source = FakeDataset()
    pipeline = (
        VisualizationPipeline()
        .append(VisualizationOperation.contour("p", 7))
        .append(VisualizationOperation.slice((0.0, 1.0, 0.0)))
    )

    result = pipeline.evaluate(source)

    assert source.history == ()
    assert result.history == (
        ("contour", 7, "p"),
        ("slice", (0.0, 1.0, 0.0)),
    )
    assert len(pipeline.operations) == 2


def test_pipeline_remove_and_clear_return_new_pipelines():
    first = VisualizationOperation.contour("p")
    second = VisualizationOperation.slice()
    pipeline = VisualizationPipeline((first, second))

    shortened = pipeline.remove(0)

    assert pipeline.operations == (first, second)
    assert shortened.operations == (second,)
    assert pipeline.clear().operations == ()
    with pytest.raises(IndexError):
        pipeline.remove(2)


def test_pipeline_replace_returns_new_pipeline_and_replays():
    source = FakeDataset()
    first = VisualizationOperation.contour("p", 7)
    second = VisualizationOperation.slice((0.0, 1.0, 0.0))
    pipeline = VisualizationPipeline((first, second))

    updated = pipeline.replace(1, VisualizationOperation.contour("p", 3))

    assert pipeline.operations == (first, second)
    assert updated.operations == (first, VisualizationOperation.contour("p", 3))
    assert updated.evaluate(source).history == (
        ("contour", 7, "p"),
        ("contour", 3, "p"),
    )


def test_pipeline_replace_rejects_invalid_index_and_type():
    pipeline = VisualizationPipeline((VisualizationOperation.slice(),))
    with pytest.raises(IndexError):
        pipeline.replace(1, VisualizationOperation.slice())
    with pytest.raises(TypeError, match="contour"):
        pipeline.replace(0, "contour")


def test_pipeline_move_reorders_operations_immutably():
    first = VisualizationOperation.contour("p")
    second = VisualizationOperation.slice()
    third = VisualizationOperation.glyph("U")
    pipeline = VisualizationPipeline((first, second, third))

    moved = pipeline.move(0, 2)

    assert pipeline.operations == (first, second, third)
    assert moved.operations == (second, third, first)


def test_pipeline_move_rejects_out_of_range_indices():
    pipeline = VisualizationPipeline(
        (VisualizationOperation.contour("p"), VisualizationOperation.slice())
    )
    with pytest.raises(IndexError):
        pipeline.move(-1, 0)
    with pytest.raises(IndexError):
        pipeline.move(0, 2)
    with pytest.raises(IndexError):
        pipeline.move(2, 0)
    with pytest.raises(IndexError):
        pipeline.move(0, -1)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"kind": "warp"},
        {"kind": "contour"},
        {"kind": "contour", "scalars": "p", "isosurfaces": 0},
        {"kind": "glyph", "scalars": "U", "factor": 0.0},
        {"kind": "slice", "normal": (0.0, 0.0, 0.0)},
    ],
)
def test_invalid_operations_are_rejected(kwargs):
    with pytest.raises(ValueError):
        VisualizationOperation(**kwargs)


def test_operation_checks_field_availability_and_supports_vector_glyphs():
    source = FakeDataset()

    with pytest.raises(KeyError, match="temperature"):
        VisualizationOperation.contour("temperature").apply(source)

    result = VisualizationOperation.glyph("U", factor=2.0).apply(source)
    assert result.history == (("glyph", {"scale": "U", "factor": 2.0, "orient": "U"}),)


def test_clip_and_threshold_are_replayable_and_source_safe():
    source = FakeDataset()
    pipeline = (
        VisualizationPipeline()
        .append(VisualizationOperation.clip((0, 1, 0), (0.5, 0, 0), invert=True))
        .append(VisualizationOperation.threshold("p", -2.0, 2.0))
    )
    result = pipeline.evaluate(source)
    assert source.history == ()
    assert result.history == (
        (
            "clip",
            {
                "normal": (0, 1, 0),
                "origin": (0.5, 0, 0),
                "invert": True,
                "inplace": False,
            },
        ),
        (
            "threshold",
            {
                "value": (-2.0, 2.0),
                "scalars": "p",
                "invert": False,
                "preference": "cell",
            },
        ),
    )
    assert pipeline.operations[0].kind == "clip"


@pytest.mark.parametrize(
    "operation",
    [
        lambda: VisualizationOperation.threshold("p", 2, 1),
        lambda: VisualizationOperation.threshold("p", float("nan"), 1),
        lambda: VisualizationOperation.threshold("p", 0, float("inf")),
        lambda: VisualizationOperation.threshold("", 0, 1),
        lambda: VisualizationOperation.clip((float("nan"), 0, 1)),
        lambda: VisualizationOperation.clip((0, 0, 0)),
        lambda: VisualizationOperation.clip(origin=(0, float("inf"), 0)),
        lambda: VisualizationOperation.clip(invert="yes"),
        lambda: VisualizationOperation.glyph("U", float("inf")),
        lambda: VisualizationOperation.slice((0, 0, float("nan"))),
    ],
)
def test_new_filters_fail_closed_on_invalid_physics(operation):
    with pytest.raises(ValueError):
        operation()


def test_contour_accepts_integer_like_isosurfaces_and_normalises_them():
    class IntegerLike:
        def __index__(self):
            return 5

    operation = VisualizationOperation.contour("p", IntegerLike())

    assert operation.isosurfaces == 5
    assert type(operation.isosurfaces) is int
    assert operation == VisualizationOperation.contour("p", 5)
    with pytest.raises(ValueError, match="isosurfaces"):
        VisualizationOperation.contour("p", 5.0)
    with pytest.raises(ValueError, match="isosurfaces"):
        VisualizationOperation.contour("p", True)


@pytest.mark.parametrize(
    "operation",
    [
        lambda: VisualizationOperation.contour(" p "),
        lambda: VisualizationOperation.glyph("U "),
        lambda: VisualizationOperation.threshold(" p", 0, 1),
    ],
)
def test_field_names_must_be_unpadded(operation):
    with pytest.raises(ValueError, match="field name"):
        operation()


def test_visualization_pipeline_does_not_accept_unknown_operation_types():
    with pytest.raises(TypeError, match="VisualizationOperation"):
        VisualizationPipeline().append("nonexistent")


def test_invalid_filter_cannot_mutate_original_pipeline_or_source():
    source = FakeDataset()
    good = VisualizationPipeline().append(VisualizationOperation.clip())
    bad = good.append(VisualizationOperation.threshold("missing", 0, 1))
    with pytest.raises(KeyError, match="missing"):
        bad.evaluate(source)
    assert source.history == ()
    assert good.evaluate(source).history[0][0] == "clip"


def test_visualization_pipeline_fails_closed_on_hostile_or_tampered_values():
    class HostileText(str):
        def strip(self, *args):
            raise RuntimeError("hostile strip")

        def __hash__(self):
            raise RuntimeError("hostile hash")

    class LyingText(str):
        def __eq__(self, other):
            return True

        def __hash__(self):
            return hash("contour")

    class HostileFloat(float):
        def __float__(self):
            raise RuntimeError("hostile float")

    class HostileIndex:
        def __index__(self):
            raise RuntimeError("hostile index")

    class HostileRepr:
        def __repr__(self):
            raise RuntimeError("hostile repr")

    class LyingVector(list):
        def __len__(self):
            return 3

        def __iter__(self):
            return iter((1.0, 0.0, 0.0, 999.0))

    class HostileOperations(tuple):
        def __iter__(self):
            raise RuntimeError("hostile operations")

    class SubOperation(VisualizationOperation):
        pass

    # Field names follow the clean-text contract of the rest of the app:
    # no format/bidi/separator characters, and bounded length.
    for name in ("p\u202e", "p\u200b", "a\u2028b", "x" * 4097):
        with pytest.raises(ValueError, match="field name"):
            VisualizationOperation.contour(name)
    # Hostile subclasses with a valid exact value are judged and stored
    # as exact text, so their behaviour can never run later.
    assert type(VisualizationOperation.contour(HostileText("p")).scalars) is str
    assert type(VisualizationOperation(kind=HostileText("slice")).kind) is str
    with pytest.raises(ValueError, match="unsupported"):
        VisualizationOperation(kind=LyingText("warp"), scalars="p")
    with pytest.raises(ValueError, match="unsupported"):
        VisualizationOperation(kind=HostileRepr())

    # Valid subclasses are stored as exact text, never as the subclass.
    operation = VisualizationOperation(
        kind=LyingText("contour"), scalars=LyingText("p")
    )
    assert type(operation.kind) is str
    assert type(operation.scalars) is str

    with pytest.raises(ValueError, match="finite"):
        VisualizationOperation.glyph("U", HostileFloat(1.0))
    with pytest.raises(ValueError, match="isosurfaces"):
        VisualizationOperation.contour("p", HostileIndex())
    with pytest.raises(ValueError, match="three finite"):
        VisualizationOperation.slice(LyingVector((1.0, 0.0)))
    with pytest.raises(TypeError, match="index"):
        VisualizationPipeline((VisualizationOperation.slice(),)).remove(HostileIndex())
    with pytest.raises(TypeError, match="operation must"):
        VisualizationPipeline((VisualizationOperation.slice(),)).replace(
            0, HostileRepr()
        )
    with pytest.raises(TypeError, match="operations must"):
        VisualizationPipeline(HostileOperations((VisualizationOperation.slice(),)))
    with pytest.raises(TypeError, match="operations must"):
        VisualizationPipeline((VisualizationOperation.slice(),) * 4097)

    # A frozen operation tampered after construction is revalidated before
    # it can enter a pipeline or reach the dataset: an unknown kind must
    # not fall through to the glyph branch.
    source = FakeDataset()
    tampered = VisualizationOperation.contour("p")
    object.__setattr__(tampered, "kind", "warp")
    with pytest.raises(ValueError, match="unsupported"):
        tampered.apply(source)
    with pytest.raises(ValueError, match="unsupported"):
        VisualizationPipeline().append(tampered)
    assert source.history == ()

    zero_normal = VisualizationOperation.slice()
    object.__setattr__(zero_normal, "normal", (0.0, 0.0, 0.0))
    with pytest.raises(ValueError, match="non-zero"):
        VisualizationPipeline().append(zero_normal)

    with pytest.raises(TypeError, match="operation must"):
        VisualizationPipeline().append(SubOperation.slice())

    pipeline = VisualizationPipeline((VisualizationOperation.slice(),))
    object.__setattr__(pipeline, "operations", "abc")
    with pytest.raises(TypeError, match="operations must"):
        pipeline.evaluate(source)
    with pytest.raises(TypeError, match="operations must"):
        pipeline.append(VisualizationOperation.slice())
