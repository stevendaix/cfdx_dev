"""Regression tests for the Qt top-level teardown fixture in conftest.

GUI tests create Workbench windows and panels that Qt signal cycles
retain past the end of the test; destroying the accumulated widgets at
interpreter shutdown intermittently crashed the process after a green
summary. The autouse fixture destroys each test's leftovers instead.
"""

import importlib.util

import pytest

pytestmark = pytest.mark.skipif(
    importlib.util.find_spec("PySide6") is None, reason="PySide6 optional"
)


def _app():
    from cfdx.gui import create_application

    return create_application(["cfdx-gui-teardown-test"])


def test_teardown_destroys_retained_workbench_window():
    from cfdx.workbench import CFDXWorkbenchWindow
    from conftest import _destroy_retained_top_level_widgets

    from cfdx import CFDXSession

    app = _app()
    window = CFDXWorkbenchWindow(CFDXSession())
    # Deliberately neither close nor delete: this is the retained state
    # the fixture exists to clean up.
    assert window in app.topLevelWidgets()

    _destroy_retained_top_level_widgets(app)

    assert window not in app.topLevelWidgets()
    assert not [
        widget
        for widget in app.topLevelWidgets()
        if type(widget).__name__ == "CFDXWorkbenchWindow"
    ]


def test_teardown_closes_dirty_window_without_modal_prompt():
    from cfdx.workbench import CFDXWorkbenchWindow
    from conftest import _destroy_retained_top_level_widgets

    from cfdx import CFDXSession

    app = _app()
    window = CFDXWorkbenchWindow(CFDXSession())
    # A dirty window prompts Save/Discard/Cancel on close; teardown must
    # answer it instead of hanging on a modal dialog.
    window.application.dirty = True

    _destroy_retained_top_level_widgets(app)

    assert window not in app.topLevelWidgets()


def test_teardown_leaves_plain_widgets_and_menus_alone():
    from conftest import _destroy_retained_top_level_widgets
    from PySide6.QtWidgets import QMenu, QWidget

    app = _app()
    plain = QWidget()
    menu = QMenu()
    assert plain in app.topLevelWidgets()
    assert menu in app.topLevelWidgets()

    _destroy_retained_top_level_widgets(app)

    # Owned by their parents / the VTK-pyqtgraph stack; deleting them
    # directly is what segfaulted in earlier teardown prototypes.
    assert plain in app.topLevelWidgets()
    assert menu in app.topLevelWidgets()
    plain.deleteLater()
    menu.deleteLater()
    app.processEvents()
