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


def test_teardown_survives_close_event_deleting_another_widget():
    from conftest import _destroy_retained_top_level_widgets
    from PySide6.QtWidgets import QMessageBox, QWidget
    from shiboken6 import delete, isValid

    app = _app()

    class Window(QWidget):
        victim = None

        def closeEvent(self, event):
            if self.victim is not None:
                delete(self.victim)
            super().closeEvent(event)

    first, victim, last = Window(), Window(), Window()
    first.victim = victim

    class OrderedSnapshot:
        """Use real Qt widgets and event processing with a deterministic order."""

        def topLevelWidgets(self):
            return [first, victim, last]

        def processEvents(self):
            app.processEvents()

        def sendPostedEvents(self, *args):
            app.sendPostedEvents(*args)

    original_question = QMessageBox.question
    _destroy_retained_top_level_widgets(OrderedSnapshot())

    assert not any(isValid(widget) for widget in (first, victim, last))
    assert QMessageBox.question is original_question


def test_teardown_skips_core_application_in_isolated_process():
    import os
    import subprocess
    import sys
    from pathlib import Path

    # QCoreApplication and QApplication cannot coexist in one process.
    code = """
from PySide6.QtCore import QCoreApplication
from PySide6.QtWidgets import QApplication
from conftest import _qt_top_level_cleanup
app = QCoreApplication([])
assert QApplication.instance() is app
fixture = _qt_top_level_cleanup.__wrapped__()
next(fixture)
try:
    next(fixture)
except StopIteration:
    pass
else:
    raise AssertionError("cleanup fixture did not finish")
"""
    process = subprocess.run(
        [sys.executable, "-c", code],
        cwd=Path(__file__).parent,
        env=os.environ.copy(),
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert process.returncode == 0, process.stderr
