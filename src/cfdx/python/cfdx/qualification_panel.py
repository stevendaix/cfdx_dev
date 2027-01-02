"""Qt view of the read-only, commit-unverified CFDX qualification register."""

from __future__ import annotations

import json
import os
import re
import unicodedata
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .qualification_center import (
    STATUSES,
    QualificationCase,
    QualificationRegistry,
    discover_qualification_registry,
    read_qualification_registry,
)

_MAX_EVIDENCE_BYTES = 2 * 1024 * 1024
_MAX_PATH_CHARS = 4096
_PROOF_STATUSES = ("PASS_EVIDENCED", "UNVERIFIED")
# Exact schema emitted by qualification_evidence_manifest; anything else is
# not a manifest this panel may present as CI proof.
_EVIDENCE_KEYS = frozenset(
    {
        "format",
        "schema_version",
        "commit_sha",
        "cases",
        "physically_evidenced",
        "total",
    }
)
_EVIDENCE_CASE_KEYS = frozenset(
    {"case_id", "declared_status", "proof_status", "reason", "evidence_sha256"}
)
_COMMIT_RE = re.compile(r"[0-9a-f]{40}")
_SHA256_RE = re.compile(r"[0-9a-f]{64}")


def _clean_text(text: str, *, keep_newlines: bool = False) -> str:
    """Display text that cannot forge lines or reorder itself (bidi)."""
    kept = {"\t", "\n"} if keep_newlines else set()
    return "".join(
        "�"
        if (
            unicodedata.category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"}
            and char not in kept
        )
        else char
        for char in text
    )


def _display_text(text: str) -> str:
    """Bounded, spoof-proof label text (bound applied before scanning)."""
    cleaned = _clean_text(text[:512])
    return cleaned if len(text) <= 512 else cleaned[:511] + "…"


def _exact_text(value: object) -> object:
    return str.__str__(value) if isinstance(value, str) else value


def _validated_registry(registry: object) -> QualificationRegistry:
    """Rebuild an exact, validated registry or raise a labelled error.

    ``self.registry`` is a public attribute: a tampered instance must not
    be rendered as qualification evidence, and hostile fields must fail
    closed instead of leaking raw errors into Qt slots.
    """
    if type(registry) is not QualificationRegistry:
        raise ValueError("invalid qualification registry state")
    try:
        cases = registry.cases
        if type(cases) is not tuple:
            raise ValueError("invalid qualification registry state")
        rebuilt_cases = []
        for case in cases:
            if type(case) is not QualificationCase:
                raise ValueError("invalid qualification registry state")
            details = case.details
            if type(details) is not tuple or any(
                type(pair) is not tuple or len(pair) != 2 for pair in details
            ):
                raise ValueError("invalid qualification registry state")
            rebuilt_cases.append(
                QualificationCase(
                    _exact_text(case.id),  # type: ignore[arg-type]
                    _exact_text(case.domain),  # type: ignore[arg-type]
                    _exact_text(case.name),  # type: ignore[arg-type]
                    _exact_text(case.status),  # type: ignore[arg-type]
                    tuple(
                        (_exact_text(key), _exact_text(value)) for key, value in details
                    ),  # type: ignore[arg-type]
                )
            )
        policy = registry.policy
        if type(policy) is not tuple or any(
            type(pair) is not tuple or len(pair) != 2 for pair in policy
        ):
            raise ValueError("invalid qualification registry state")
        signature = registry.source_signature
        if type(signature) is not tuple:
            raise ValueError("invalid qualification registry state")
        return QualificationRegistry(
            registry.source,
            _exact_text(registry.campaign),  # type: ignore[arg-type]
            tuple(rebuilt_cases),
            tuple((_exact_text(status), _exact_text(text)) for status, text in policy),  # type: ignore[arg-type]
            tuple(
                int.__int__(value)
                if isinstance(value, int) and not isinstance(value, bool)
                else value
                for value in signature
            ),  # type: ignore[arg-type]
        )
    except Exception:  # noqa: BLE001 - hostile registry is invalid input
        raise ValueError("invalid qualification registry state") from None


def _validated_proofs(
    proofs: object, commit: object, registry: QualificationRegistry
) -> tuple[dict[str, str], str | None]:
    """Exact proof state bound to known cases and one commit SHA."""
    if type(proofs) is not dict or len(proofs) > len(registry.cases):
        raise ValueError("invalid CI evidence state")
    if commit is not None and (
        type(commit) is not str or not _COMMIT_RE.fullmatch(commit)
    ):
        raise ValueError("invalid CI evidence state")
    allowed = {case.id for case in registry.cases}
    validated: dict[str, str] = {}
    for key, value in proofs.items():
        if type(key) is not str or key not in allowed:
            raise ValueError("invalid CI evidence state")
        if type(value) is not str or value not in _PROOF_STATUSES:
            raise ValueError("invalid CI evidence state")
        validated[key] = value
    if validated and commit is None:
        raise ValueError("invalid CI evidence state")
    return validated, commit  # type: ignore[return-value]


class QualificationCenterPanel(QWidget):
    """View many qualification cases without claiming new HEAD evidence."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("workbench.qualification.panel")
        self.registry: QualificationRegistry | None = None
        self._visible_cases: dict[str, QualificationCase] = {}
        self._proofs: dict[str, str] = {}
        self._proof_commit: str | None = None

        layout = QVBoxLayout(self)
        self.caution = QLabel(
            "Registry declarations only — PASS does not certify this checkout. "
            "Current-commit evidence must be checked independently."
        )
        self.caution.setObjectName("workbench.qualification.provenance")
        self.caution.setWordWrap(True)
        layout.addWidget(self.caution)
        self.path_label = QLabel("No qualification registry loaded")
        self.path_label.setObjectName("workbench.qualification.path")
        self.path_label.setWordWrap(True)
        layout.addWidget(self.path_label)

        actions = QHBoxLayout()
        self.open_button = QPushButton("Open registry…")
        self.open_button.setObjectName("workbench.qualification.open")
        self.open_button.clicked.connect(self.open_registry_dialog)
        actions.addWidget(self.open_button)
        self.reload_button = QPushButton("Reload")
        self.reload_button.setObjectName("workbench.qualification.reload")
        self.reload_button.setEnabled(False)
        self.reload_button.clicked.connect(self.reload)
        actions.addWidget(self.reload_button)
        self.proof_button = QPushButton("Open CI evidence manifest…")
        self.proof_button.setObjectName("workbench.qualification.evidence")
        self.proof_button.clicked.connect(self.open_evidence_dialog)
        actions.addWidget(self.proof_button)
        layout.addLayout(actions)

        search_row = QHBoxLayout()
        self.search = QLineEdit()
        self.search.setObjectName("workbench.qualification.search")
        self.search.setPlaceholderText("Find case, domain or ID…")
        self.search.textChanged.connect(self.refresh)
        search_row.addWidget(self.search)
        self.status_filter = QComboBox()
        self.status_filter.setObjectName("workbench.qualification.status_filter")
        self.status_filter.addItem("All statuses", "")
        for status in STATUSES:
            self.status_filter.addItem(status, status)
        self.status_filter.currentIndexChanged.connect(self.refresh)
        search_row.addWidget(self.status_filter)
        self.domain_filter = QComboBox()
        self.domain_filter.setObjectName("workbench.qualification.domain_filter")
        self.domain_filter.addItem("All domains", "")
        self.domain_filter.currentIndexChanged.connect(self.refresh)
        search_row.addWidget(self.domain_filter)
        layout.addLayout(search_row)

        self.summary = QLabel("0 cases — no registry loaded")
        self.summary.setObjectName("workbench.qualification.summary")
        layout.addWidget(self.summary)
        self.table = QTableWidget(0, 5, self)
        self.table.setObjectName("workbench.qualification.table")
        self.table.setHorizontalHeaderLabels(
            ("Case ID", "Case", "Domain", "Declared status", "CI proof")
        )
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.setSortingEnabled(True)
        self.table.itemSelectionChanged.connect(self._show_details)
        layout.addWidget(self.table, 3)
        self.details = QPlainTextEdit()
        self.details.setObjectName("workbench.qualification.details")
        self.details.setReadOnly(True)
        self.details.setPlaceholderText(
            "Select a case to inspect its recorded criteria."
        )
        layout.addWidget(self.details, 2)
        self.message = QLabel("")
        self.message.setObjectName("workbench.qualification.message")
        self.message.setWordWrap(True)
        layout.addWidget(self.message)

        candidate = discover_qualification_registry()
        if candidate is not None:
            try:
                self.load_registry(candidate)
            except (OSError, TypeError, UnicodeError, ValueError, RuntimeError) as exc:
                self._set_message(f"Registry could not be loaded: {exc}")

    def _set_message(self, text: str) -> None:
        self.message.setText(_display_text(text))

    def load_registry(self, path: str | Path) -> None:
        """Parse before replacing displayed state; failure is transactional."""
        new_registry = _validated_registry(read_qualification_registry(path))
        previous_domain = self.domain_filter.currentData()
        if isinstance(previous_domain, str):
            previous_domain = str.__str__(previous_domain)
        # CI proofs are bound to the registry snapshot they were checked
        # against; they must not carry over to another registry (or to a
        # changed file) that happens to reuse the same case IDs. Tampered
        # previous state is discarded rather than trusted or crashed on.
        had_proofs = not (type(self._proofs) is dict and len(self._proofs) == 0)
        proofs: dict[str, str] = {}
        proof_commit: str | None = None
        proofs_cleared = had_proofs
        if self.registry is not None:
            try:
                previous = _validated_registry(self.registry)
                proofs, proof_commit = _validated_proofs(
                    self._proofs, self._proof_commit, previous
                )
            except ValueError:
                proofs, proof_commit = {}, None
            else:
                proofs_cleared = bool(proofs or proof_commit) and (
                    previous.source != new_registry.source
                    or previous.source_signature != new_registry.source_signature
                )
                if proofs_cleared:
                    proofs, proof_commit = {}, None
        self.registry = new_registry
        self._proofs = proofs
        self._proof_commit = proof_commit
        self.path_label.setText(_display_text(f"Source: {new_registry.source}"))
        self.reload_button.setEnabled(True)
        domains = sorted({case.domain for case in new_registry.cases})
        was_blocked = self.domain_filter.blockSignals(True)
        try:
            self.domain_filter.clear()
            self.domain_filter.addItem("All domains", "")
            for domain in domains:
                self.domain_filter.addItem(_clean_text(domain), domain)
            if previous_domain in domains:
                self.domain_filter.setCurrentIndex(
                    self.domain_filter.findData(previous_domain)
                )
        finally:
            self.domain_filter.blockSignals(was_blocked)
        if proofs_cleared:
            self.message.setText(
                "CI evidence cleared: it belonged to the previous registry "
                "snapshot and does not apply to this one."
            )
        else:
            self.message.clear()
        self.refresh()

    def open_evidence_dialog(self) -> None:
        filename, _ = QFileDialog.getOpenFileName(
            self, "Open commit-bound CFDX evidence manifest", "", "JSON (*.json)"
        )
        if filename:
            try:
                self.load_evidence_manifest(filename)
            except (OSError, ValueError, TypeError, RuntimeError) as exc:
                self._set_message(f"CI evidence rejected: {exc}")

    def load_evidence_manifest(self, source: str | Path) -> None:
        if self.registry is None:
            raise ValueError("load the case registry before evidence")
        registry = _validated_registry(self.registry)
        # Judge a path by its exact text, resolved once: a hostile str or
        # PathLike subclass must not crash the slot with its own methods.
        if isinstance(source, str):
            text = str.__str__(source)
        elif isinstance(source, os.PathLike):
            try:
                raw = os.fspath(source)
            except Exception:  # noqa: BLE001 - hostile path is invalid input
                raise TypeError(
                    "CI evidence manifest must be a string or path"
                ) from None
            if not isinstance(raw, str):
                raise TypeError("CI evidence manifest must be a string or path")
            text = str.__str__(raw)
        else:
            raise TypeError("CI evidence manifest must be a string or path")
        if not text.strip() or "\x00" in text or len(text) > _MAX_PATH_CHARS:
            raise ValueError("CI evidence manifest must be a non-empty text path")
        path = Path(text)
        if path.is_symlink() or not path.is_file():
            raise ValueError("unsafe or oversized CI manifest")

        def _signature() -> tuple[int, int, int, int]:
            stat = path.stat()
            return (
                int(stat.st_dev),
                int(stat.st_ino),
                int(stat.st_size),
                int(stat.st_mtime_ns),
            )

        before = _signature()
        if before[2] > _MAX_EVIDENCE_BYTES:
            raise ValueError("unsafe or oversized CI manifest")
        with path.open("rb") as handle:
            payload = handle.read(_MAX_EVIDENCE_BYTES + 1)
        if len(payload) != before[2] or _signature() != before:
            raise ValueError("CI manifest changed during reading")
        try:
            decoded = payload.decode("utf-8")
        except UnicodeDecodeError:
            raise ValueError("CI manifest must be UTF-8 JSON") from None

        def unique_keys(pairs):
            result = {}
            for key, value in pairs:
                if key in result:
                    raise ValueError(f"duplicate JSON key: {key!r}")
                result[key] = value
            return result

        def reject_constant(value):
            raise ValueError(f"non-finite JSON constant: {value}")

        try:
            data = json.loads(
                decoded,
                object_pairs_hook=unique_keys,
                parse_constant=reject_constant,
            )
        except RecursionError:
            raise ValueError("CI manifest JSON is nested too deeply") from None
        if not isinstance(data, dict) or set(data) != _EVIDENCE_KEYS:
            raise ValueError("invalid CI manifest schema or commit")
        sha = data.get("commit_sha")
        if (
            data.get("format") != "CFDX-CI-QUALIFICATION-EVIDENCE"
            or type(data.get("schema_version")) is not int
            or data.get("schema_version") != 1
            or type(sha) is not str
            or not _COMMIT_RE.fullmatch(sha)
        ):
            raise ValueError("invalid CI manifest schema or commit")
        entries = data.get("cases")
        if not isinstance(entries, list) or len(entries) > len(registry.cases):
            raise ValueError("missing case evidence list")
        proofs: dict[str, str] = {}
        cases_by_id = {case.id: case for case in registry.cases}
        for item in entries:
            if not isinstance(item, dict) or not set(item) <= _EVIDENCE_CASE_KEYS:
                raise ValueError("case evidence must be an object")
            key = item.get("case_id")
            if type(key) is not str or key not in cases_by_id:
                raise ValueError("unknown qualification case")
            if key in proofs or item.get("proof_status") not in _PROOF_STATUSES:
                raise ValueError("duplicate or invalid case proof")
            declared = item.get("declared_status")
            if declared is not None and declared != cases_by_id[key].status:
                raise ValueError("case evidence declared status mismatch")
            reason = item.get("reason")
            if reason is not None and (
                type(reason) is not str
                or len(reason) > 8192
                or _clean_text(reason) != reason
            ):
                raise ValueError("invalid case evidence reason")
            evidence_hash = item.get("evidence_sha256")
            if evidence_hash is not None and (
                type(evidence_hash) is not str
                or not _SHA256_RE.fullmatch(evidence_hash)
            ):
                raise ValueError("invalid case evidence hash")
            proofs[key] = item["proof_status"]
        # Counters are part of the producer schema: a manifest that lies
        # about its own totals is not presented as proof at all.
        if (
            type(data.get("total")) is not int
            or data.get("total") != len(entries)
            or type(data.get("physically_evidenced")) is not int
            or data.get("physically_evidenced")
            != sum(status == "PASS_EVIDENCED" for status in proofs.values())
        ):
            raise ValueError("CI manifest counters do not match its cases")
        self.registry = registry
        self._proofs = proofs
        self._proof_commit = sha
        self.message.setText(
            f"External CI manifest: {sha[:12]} — not proof for this checkout unless the HEAD matches and original artifacts are trusted"
        )
        self.refresh()

    def open_registry_dialog(self) -> None:
        filename, _ = QFileDialog.getOpenFileName(
            self, "Open CFDX Qualification Registry", "", "JSON files (*.json)"
        )
        if filename:
            self._try_load(filename)

    def reload(self) -> None:
        if self.registry is None:
            return
        try:
            source = _validated_registry(self.registry).source
        except ValueError as exc:
            self._set_message(f"Reload rejected; previous snapshot retained: {exc}")
            return
        self._try_load(source)

    def _try_load(self, path: str | Path) -> None:
        try:
            self.load_registry(path)
        except (OSError, TypeError, UnicodeError, ValueError, RuntimeError) as exc:
            if self.registry is None:
                self._set_message(f"Registry could not be loaded: {exc}")
            else:
                self._set_message(f"Reload rejected; previous snapshot retained: {exc}")

    def selected_case_id(self) -> str | None:
        row = self.table.currentRow()
        if row < 0:
            return None
        item = self.table.item(row, 0)
        value = item.data(Qt.ItemDataRole.UserRole) if item is not None else None
        return str.__str__(value) if isinstance(value, str) else None

    def refresh(self, *_args) -> None:
        previous = self.selected_case_id()
        if self.registry is None:
            self._visible_cases = {}
            self._proofs = {}
            self._proof_commit = None
            self.table.setRowCount(0)
            self.table.setSortingEnabled(True)
            self.summary.setText("0 cases — no registry loaded")
            self.details.clear()
            return
        domain = self.domain_filter.currentData() or ""
        status = self.status_filter.currentData() or ""
        try:
            if not isinstance(domain, str) or not isinstance(status, str):
                raise TypeError("qualification filters must be strings")
            registry = _validated_registry(self.registry)
            proofs, proof_commit = _validated_proofs(
                self._proofs, self._proof_commit, registry
            )
            query = self.search.text()
            if not isinstance(query, str):
                raise TypeError("qualification filters must be strings")
            cases = registry.filter(
                str.__str__(query),
                domain=str.__str__(domain),
                status=str.__str__(status),
            )
        except (TypeError, ValueError, RuntimeError) as exc:
            # Keep the previously displayed rows instead of clearing the
            # table and leaving sorting disabled.
            self.table.setSortingEnabled(True)
            self._set_message(f"Filter rejected; previous cases retained: {exc}")
            return
        self.registry = registry
        self._proofs = proofs
        self._proof_commit = proof_commit
        rows = [(case, proofs.get(case.id, "UNVERIFIED")) for case in cases]
        self._visible_cases = {case.id: case for case in cases}
        self.table.setSortingEnabled(False)
        try:
            self.table.setRowCount(len(rows))
            for row, (case, proof) in enumerate(rows):
                for col, value in enumerate(
                    (case.id, case.name, case.domain, case.status, proof)
                ):
                    item = QTableWidgetItem(_clean_text(value))
                    if col == 0:
                        item.setData(Qt.ItemDataRole.UserRole, case.id)
                    if col == 3:
                        item.setToolTip(
                            "Status from registry only; never a current-HEAD certificate"
                        )
                    if col == 4:
                        item.setToolTip(
                            f"Claimed external CI proof at {proof_commit or 'unknown SHA'}; reverify artifacts on exact HEAD"
                        )
                    self.table.setItem(row, col, item)
        finally:
            self.table.setSortingEnabled(True)
        counts = registry.counts()
        count_text = " · ".join(
            f"{key}: {count}" for key, count in counts.items() if count
        )
        self.summary.setText(
            f"Showing {len(cases)} / {len(registry.cases)} cases · "
            f"Registry declarations: {count_text}"
        )
        target_row = next(
            (
                row
                for row in range(self.table.rowCount())
                if self.table.item(row, 0) is not None
                and self.table.item(row, 0).data(Qt.ItemDataRole.UserRole) == previous
            ),
            0 if cases else -1,
        )
        if target_row >= 0:
            self.table.setCurrentCell(target_row, 0)
            self.table.selectRow(target_row)
            # Replacing the content of an already selected row need not emit
            # itemSelectionChanged. Render details from the final case ID.
            self._show_details()
        else:
            self.details.clear()

    def _show_details(self) -> None:
        case_id = self.selected_case_id()
        if case_id is None or self.registry is None:
            self.details.clear()
            return
        try:
            registry = _validated_registry(self.registry)
        except ValueError as exc:
            self.details.clear()
            self._set_message(f"Qualification state rejected: {exc}")
            return
        # Details come from the validated registry, never from the
        # visible-case cache, which may have been tampered with.
        case = next((c for c in registry.cases if c.id == case_id), None)
        if case is None:
            self.details.clear()
            return
        lines = [
            _clean_text(f"{case.id} — {case.name}"),
            _clean_text(f"Domain: {case.domain}"),
            f"Registry status: {case.status} (DECLARED, NOT CURRENT-HEAD CERTIFIED)",
            _clean_text(
                f"Definition: {registry.policy_for(case.status)}",
                keep_newlines=True,
            ),
            "",
        ]
        lines.extend(
            _clean_text(
                f"{key.replace('_', ' ').capitalize()}: {value}",
                keep_newlines=True,
            )
            for key, value in case.details
        )
        self.details.setPlainText("\n".join(lines))
