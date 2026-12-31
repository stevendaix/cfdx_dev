"""Connected, read-only CFDX Mission Control panel.

Only the application/event layer owns scientific state. The panel never
synthesizes solver data, launches arbitrary files or certifies a CFD result.
"""

from __future__ import annotations

import json
import os
import tempfile
import unicodedata
from pathlib import Path

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QBrush, QColor
from PySide6.QtWidgets import (
    QAbstractItemView,
    QFileDialog,
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .application.state import ApplicationState
from .operations_overview import (
    OperationsOverview,
    OverviewFinding,
    build_operations_overview,
)
from .theme import DEFAULT_THEME, theme_tokens

# Mirror the OverviewFinding contract: no producer may route a finding to
# a workspace the overview model itself rejects.
_WORKSPACES = frozenset(("setup", "mesh", "run"))
_MAX_FINDINGS = 32


def _validated_snapshot(snapshot: object) -> OperationsOverview:
    """Rebuild an exact, validated snapshot or raise a labelled error.

    The snapshot is a public attribute of a frozen dataclass: a tampered
    instance (``object.__setattr__``) must not be rendered or exported as
    if it were solver evidence -- e.g. ``converged`` without the two
    SHA-256 signatures the model requires. Rebuilding every finding and
    the overview re-runs the model's own validation and stores only the
    exact normalised values. Any failure (hostile ``__repr__``/``__hash__``
    included) becomes one labelled ``ValueError`` that echoes nothing.
    """
    if type(snapshot) is not OperationsOverview:
        raise ValueError("invalid operations overview snapshot")
    try:
        findings = snapshot.findings
        if type(findings) is not tuple or len(findings) > _MAX_FINDINGS:
            raise ValueError("invalid operations overview snapshot")
        rebuilt_list: list[OverviewFinding] = []
        for finding in findings:
            if type(finding) is not OverviewFinding:
                raise ValueError("invalid operations overview snapshot")
            rebuilt_list.append(
                OverviewFinding(
                    finding.key,
                    finding.title,
                    finding.detail,
                    finding.level,
                    finding.workspace,
                )
            )
        rebuilt = tuple(rebuilt_list)
        return OperationsOverview(
            project=snapshot.project,
            project_path=snapshot.project_path,
            unsaved_changes=snapshot.unsaved_changes,
            execution_state=snapshot.execution_state,
            iteration=snapshot.iteration,
            physical_time=snapshot.physical_time,
            configured_sections=snapshot.configured_sections,
            section_count=snapshot.section_count,
            check_state=snapshot.check_state,
            check_scope=snapshot.check_scope,
            solver_evidence=snapshot.solver_evidence,
            solver_evidence_sha256=snapshot.solver_evidence_sha256,
            mesh_catalog_loaded=snapshot.mesh_catalog_loaded,
            results_frames=snapshot.results_frames,
            findings=rebuilt,
        )
    except Exception:  # noqa: BLE001 - hostile snapshot is invalid input
        raise ValueError("invalid operations overview snapshot") from None


def _display_text(text: str) -> str:
    """Bounded, spoof-proof text for a user-chosen path or OS error.

    A filename may legally contain newlines or bidi controls; echoing it
    raw into the info label would let it forge a second status line.
    """
    # Bound before scanning: cleaning is one-to-one, so only the first
    # 512 characters can ever be shown.
    cleaned = "".join(
        "�"
        if unicodedata.category(char) in {"Cc", "Cf", "Cs"} or char in "\u2028\u2029"
        else char
        for char in text[:512]
    )
    return cleaned if len(text) <= 512 else cleaned[:511] + "…"


class OperationsOverviewPanel(QWidget):
    """Project snapshot, check provenance and verified native-solver evidence."""

    workspace_requested = Signal(str)
    check_requested = Signal()
    open_mesh_requested = Signal()

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("workbench.operations_overview")
        self.snapshot: OperationsOverview | None = None
        self._theme = DEFAULT_THEME

        heading = QLabel("MISSION CONTROL", self)
        heading.setObjectName("workbench.overview.heading")
        heading.setProperty("role", "eyebrow")
        subtitle = QLabel("State from CFDX • configuration is not convergence", self)
        subtitle.setProperty("role", "secondary")
        subtitle.setWordWrap(True)
        self.project_label = QLabel("No project snapshot", self)
        self.project_label.setObjectName("workbench.overview.project")
        self.project_label.setWordWrap(True)
        self.project_label.setTextInteractionFlags(
            Qt.TextInteractionFlag.TextSelectableByMouse
        )

        cards = QWidget(self)
        card_layout = QGridLayout(cards)
        card_layout.setSpacing(8)
        self.configuration_card, self.configuration_value = self._create_card(
            "Configuration", "—", "workbench.overview.configuration"
        )
        self.checks_card, self.checks_value = self._create_card(
            "Setup checks", "Unverified", "workbench.overview.checks"
        )
        self.evidence_card, self.evidence_value = self._create_card(
            "Solver evidence", "No certificate", "workbench.overview.evidence"
        )
        for index, card in enumerate(
            (self.configuration_card, self.checks_card, self.evidence_card)
        ):
            card_layout.addWidget(card, 0, index)
        self.detail = QLabel("No case evidence loaded", self)
        self.detail.setObjectName("workbench.overview.detail")
        self.detail.setProperty("role", "secondary")
        self.detail.setWordWrap(True)
        self.finding_title = QLabel("Next actions and diagnostics", self)
        self.findings = QListWidget(self)
        self.findings.setObjectName("workbench.overview.findings")
        self.findings.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.findings.itemDoubleClicked.connect(self._navigate_item)
        self.findings.setMinimumHeight(145)
        self.info_label = QLabel(
            "Workflow COMPLETE means configuration recorded, not a scientifically "
            "qualified simulation. Physical validation remains independent.",
            self,
        )
        self.info_label.setWordWrap(True)
        self.info_label.setProperty("role", "secondary")

        self.check_button = QPushButton("Check case", self)
        self.check_button.setObjectName("workbench.overview.check")
        self.check_button.setToolTip(
            "Run the current CFDX setup validator; this does not execute the solver"
        )
        self.check_button.clicked.connect(
            lambda _checked=False: self.check_requested.emit()
        )
        self.mesh_button = QPushButton("Inspect mesh", self)
        self.mesh_button.setObjectName("workbench.overview.mesh")
        self.mesh_button.clicked.connect(
            lambda _checked=False: self.open_mesh_requested.emit()
        )
        self.navigate_button = QPushButton("Open selected", self)
        self.navigate_button.setEnabled(False)
        self.navigate_button.setObjectName("workbench.overview.navigate")
        self.navigate_button.clicked.connect(self._navigate_selected)
        self.export_button = QPushButton("Export snapshot", self)
        self.export_button.setObjectName("workbench.overview.export")
        self.export_button.clicked.connect(self._export_snapshot)
        self.export_button.setEnabled(False)
        actions = QHBoxLayout()
        for button in (
            self.check_button,
            self.mesh_button,
            self.navigate_button,
            self.export_button,
        ):
            actions.addWidget(button)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(12, 12, 12, 12)
        layout.setSpacing(9)
        layout.addWidget(heading)
        layout.addWidget(subtitle)
        layout.addWidget(self.project_label)
        layout.addWidget(cards)
        layout.addWidget(self.detail)
        layout.addWidget(self.finding_title)
        layout.addWidget(self.findings, 1)
        layout.addLayout(actions)
        layout.addWidget(self.info_label)
        self.apply_theme(DEFAULT_THEME)

    def _create_card(
        self, title: str, initial: str, object_name: str
    ) -> tuple[QFrame, QLabel]:
        frame = QFrame(self)
        frame.setObjectName(object_name)
        frame.setProperty("role", "dashboardCard")
        frame_layout = QVBoxLayout(frame)
        label = QLabel(title, frame)
        label.setProperty("role", "secondary")
        value = QLabel(initial, frame)
        value.setObjectName(f"{object_name}.value")
        value.setProperty("role", "dashboardValue")
        value.setWordWrap(True)
        frame_layout.addWidget(label)
        frame_layout.addWidget(value)
        return frame, value

    def apply_theme(self, theme: str) -> None:
        """Refresh diagnostic text highlights for a theme switch."""
        # Validate theme and snapshot, and precompute every row, before
        # storing anything: a bogus theme or a tampered snapshot must
        # leave the previous theme and findings exactly as they were.
        theme_tokens(theme)
        if self.snapshot is None:
            self._theme = theme
            return
        snapshot = _validated_snapshot(self.snapshot)
        rows = self._finding_rows(snapshot, theme)
        self._theme = theme
        self.snapshot = snapshot
        self._apply_finding_rows(rows)

    def update_state(
        self, state: ApplicationState, *, run=None, mesh_catalog_loaded: bool = False
    ) -> None:
        snapshot = _validated_snapshot(
            build_operations_overview(
                state, run=run, mesh_catalog_loaded=mesh_catalog_loaded
            )
        )
        # Precompute every label and finding row before mutating any
        # widget, so a validation or theme problem cannot leave a
        # half-updated panel (new snapshot, stale findings) behind.
        rows = self._finding_rows(snapshot, self._theme)
        # A project name may carry newlines (case_io); the one-line
        # label must not let it forge a second status/verdict line.
        # The snapshot itself keeps the exact name for export.
        project_text = _display_text(snapshot.project) + (
            "  •  modified" if snapshot.unsaved_changes else ""
        )
        project_tooltip = snapshot.project_path or "Unsaved in-memory case"
        configuration_text = (
            f"{snapshot.configured_sections}/{snapshot.section_count} recorded"
        )
        checks_text = {
            "passed": "Passed (setup)",
            "warnings": "Warnings",
            "errors": "Errors",
            "stale": "Check outdated",
            "not_checked": "Not checked",
        }[snapshot.check_state]
        evidence_text = {
            "converged": "Converged (solver)",
            "not_converged": "Not converged",
            "missing_or_unverified": "Not verified",
        }[snapshot.solver_evidence]
        detail_text = (
            f"{snapshot.execution_state}  •  iteration {snapshot.iteration:,}  •  "
            f"time {snapshot.physical_time!r}  •  {snapshot.results_frames} result frame(s)  •  "
            f"check scope: {snapshot.check_scope.replace('_', ' ')}"
        )
        self.snapshot = snapshot
        self.project_label.setText(project_text)
        self.project_label.setToolTip(project_tooltip)
        self.configuration_value.setText(configuration_text)
        self.checks_value.setText(checks_text)
        self.evidence_value.setText(evidence_text)
        self.detail.setText(detail_text)
        self._apply_finding_rows(rows)
        self.export_button.setEnabled(True)

    @staticmethod
    def _finding_rows(
        snapshot: OperationsOverview, theme: str
    ) -> list[tuple[str, str, str, str, str]]:
        tokens = theme_tokens(theme)
        palette = {
            "error": tokens["status.error"],
            "warning": tokens["status.warning"],
            "action": tokens["accent.primary"],
            "information": tokens["text.secondary"],
        }
        return [
            (
                f"{finding.title}  •  {finding.workspace.title()}",
                finding.detail,
                finding.workspace,
                finding.key,
                palette[finding.level],
            )
            for finding in snapshot.findings
        ]

    def _fill_findings(self, snapshot: OperationsOverview) -> None:
        validated = _validated_snapshot(snapshot)
        rows = self._finding_rows(validated, self._theme)
        self.snapshot = validated
        self._apply_finding_rows(rows)

    def _apply_finding_rows(self, rows: list[tuple[str, str, str, str, str]]) -> None:
        previous = self.findings.currentItem()
        previous_key = previous.data(Qt.ItemDataRole.UserRole + 1) if previous else None
        if type(previous_key) is not str:
            previous_key = None
        self.findings.clear()
        for text, detail, workspace, key, color in rows:
            item = QListWidgetItem(text)
            item.setToolTip(detail)
            item.setData(Qt.ItemDataRole.UserRole, workspace)
            item.setData(Qt.ItemDataRole.UserRole + 1, key)
            item.setForeground(QBrush(QColor(color)))
            self.findings.addItem(item)
            if key == previous_key:
                self.findings.setCurrentItem(item)
        if not rows:
            item = QListWidgetItem(
                "No pending overview actions. Consult independent V&V before qualification."
            )
            item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsSelectable)
            self.findings.addItem(item)
        elif self.findings.currentRow() < 0:
            self.findings.setCurrentRow(0)
        self.navigate_button.setEnabled(bool(rows))

    def _navigate_item(self, item: QListWidgetItem) -> None:
        if item is None:
            return
        workspace = item.data(Qt.ItemDataRole.UserRole)
        # Exact str only: unhashable or hostile-hash item data must be
        # ignored, never crash the navigation slot.
        if type(workspace) is str and workspace in _WORKSPACES:
            self.workspace_requested.emit(workspace)

    def _navigate_selected(self) -> None:
        if self.findings.currentItem() is not None:
            self._navigate_item(self.findings.currentItem())

    def _export_snapshot(self) -> None:
        if self.snapshot is None:
            return
        try:
            snapshot = _validated_snapshot(self.snapshot)
        except ValueError:
            self.info_label.setText(
                "Could not export snapshot: invalid operations overview snapshot"
            )
            return
        self.snapshot = snapshot
        filename, _ = QFileDialog.getSaveFileName(
            self, "Export CFDX Mission Control", "cfdx_overview.json", "JSON (*.json)"
        )
        if type(filename) is not str:
            self.info_label.setText("Could not export snapshot: invalid destination")
            return
        if not filename:
            return
        temporary: Path | None = None
        try:
            dest = Path(filename)
            if dest.is_dir():
                self.info_label.setText(
                    "Could not export snapshot: "
                    f"{_display_text(dest.name or str(dest))} is a directory"
                )
                return
            if not dest.parent.is_dir():
                self.info_label.setText(
                    "Could not export snapshot: folder does not exist: "
                    f"{_display_text(str(dest.parent))}"
                )
                return
            payload = (
                json.dumps(
                    snapshot.to_dict(),
                    ensure_ascii=False,
                    sort_keys=True,
                    indent=2,
                    allow_nan=False,
                )
                + "\n"
            )
            # Use a sibling temporary file + atomic rename: partial reports
            # must never be mistaken for a valid evidence bundle.
            with tempfile.NamedTemporaryFile(
                mode="w",
                encoding="utf-8",
                prefix=".cfdx-overview-",
                suffix=".tmp",
                dir=dest.parent,
                delete=False,
            ) as handle:
                temporary = Path(handle.name)
                handle.write(payload)
                handle.flush()
                os.fsync(handle.fileno())
            os.replace(temporary, dest)
            temporary = None
            self.info_label.setText(
                f"Snapshot exported: {_display_text(dest.name)} "
                "(not a physics qualification)"
            )
        except (OSError, ValueError) as exc:
            self.info_label.setText(
                f"Could not export snapshot: {_display_text(str(exc))}"
            )
        finally:
            if temporary is not None:
                try:
                    temporary.unlink(missing_ok=True)
                except OSError:
                    pass
