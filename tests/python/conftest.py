"""Pytest configuration: add the CFDX Python package to sys.path."""

import gc
import os
import sys

import pytest

_pkg_root = os.path.join(os.path.dirname(__file__), "..", "..", "src", "cfdx", "python")
_pkg_root = os.path.abspath(_pkg_root)
if _pkg_root not in sys.path:
    sys.path.insert(0, _pkg_root)

DATA_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data"))

pytest.DATA_DIR = DATA_DIR


def _destroy_retained_top_level_widgets(app) -> None:
    """Close and destroy top-level widgets a test left behind.

    Workbench windows and panels connect Qt signals to bound methods and
    subscribe bound callbacks on the application event bus. Those cycles
    pass through C++ objects the Python garbage collector cannot see, so
    a window a test merely drops is never collected: a full GUI run
    retained 26 Workbench windows (27 QtInteractor/VTK views, 54
    pyqtgraph PlotWidgets, 55 active timers, ~1600 top-level widgets).
    Everything then destructed at once, in arbitrary order, when the
    QApplication died at interpreter shutdown, which intermittently
    segfaulted/aborted the test process after a green summary.

    Destroying each test's leftovers while the application is still
    alive keeps destruction ordered and bounded. Only parentless
    widgets of a concrete window/panel/dialog type are destroyed:
    menus and combo-box popup frames are owned by their parents, and
    the plain ``QWidget`` orphans created inside the VTK/pyqtgraph
    stack must not be deleted directly (doing so segfaults); they are
    released when their owning window is destroyed.
    """
    from PySide6.QtCore import QEvent, QTimer
    from PySide6.QtWidgets import QFrame, QMenu, QMessageBox, QWidget
    from shiboken6 import isValid

    targets = [
        widget
        for widget in app.topLevelWidgets()
        if isValid(widget)
        and widget.parent() is None
        and type(widget) not in (QWidget, QMenu, QFrame)
        and type(widget).__name__ != "ViewBoxMenu"
    ]
    if not targets:
        return

    # Closing must run the real closeEvent cleanup (event-bus
    # unsubscription, renderer close) without a modal prompt hanging
    # the suite: a leftover window may be dirty or have a solver
    # marked running. Answer Discard/Yes for the teardown close only.
    original_question = QMessageBox.question

    def _teardown_answer(*args, **kwargs):
        buttons = args[3] if len(args) > 3 else kwargs.get("buttons", 0)
        if buttons & QMessageBox.StandardButton.Discard:
            return QMessageBox.StandardButton.Discard
        return QMessageBox.StandardButton.Yes

    QMessageBox.question = staticmethod(_teardown_answer)
    try:
        for widget in targets:
            # A previous closeEvent or timer callback can destroy other Qt
            # objects retained in the snapshot; never invoke dead wrappers.
            if not isValid(widget):
                continue
            try:
                timers = widget.findChildren(QTimer)
            except RuntimeError:
                if isValid(widget):
                    raise
                continue
            for timer in timers:
                if not isValid(timer):
                    continue
                try:
                    timer.stop()
                except RuntimeError:
                    if isValid(timer):
                        raise
            if not isValid(widget):
                continue
            try:
                widget.close()
            except Exception:  # noqa: BLE001, S110 - teardown must not mask the test
                pass
    finally:
        QMessageBox.question = original_question
    app.processEvents()
    for widget in targets:
        try:
            widget.deleteLater()
        except Exception:  # noqa: BLE001, S110 - already destroyed is fine
            pass
    app.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    app.processEvents()
    gc.collect()


@pytest.fixture(autouse=True)
def _qt_top_level_cleanup():
    yield
    # Only touch Qt when the test itself loaded it: non-GUI runs must
    # not import PySide6 (or fail where its system libraries are absent).
    widgets = sys.modules.get("PySide6.QtWidgets")
    application = getattr(widgets, "QApplication", None)
    if application is None:
        return

    app = application.instance()
    if isinstance(app, application):
        _destroy_retained_top_level_widgets(app)
