"""Optional Qt mesh browser backed by the real MeshCatalog model.

The panel is a regions -> patches -> faces tree.  Selections travel as
:class:`~cfdx.setup_model.MeshSelection` objects carrying the canonical
stable ids shared with the 3D view, so both widgets highlight the same
mesh object for one click.
"""

from __future__ import annotations

import operator

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QLabel,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .mesh_model import MeshCatalog, MeshPatch, MeshRegion
from .selection import face_selection_id
from .setup_model import MeshSelection

_FACE_PAGE_SIZE = 250


def _count(value: object, what: str) -> int:
    if isinstance(value, bool):
        raise TypeError(f"mesh {what} must be an integer, not bool")
    try:
        result = operator.index(value)  # type: ignore[arg-type]
    except TypeError as exc:
        raise TypeError(f"mesh {what} must be an integer") from exc
    if result < 0:
        raise ValueError(f"mesh {what} must not be negative")
    return result


def _name(value: object, what: str) -> str:
    # Mirror mesh_model._clean_name: names become stable-id segments, so a
    # separator or control character would make the emitted selection
    # unparseable or spoof another row.
    if (
        not isinstance(value, str)
        or not value
        or value != value.strip()
        or any(char in value for char in "/:;")
        or any(ord(char) < 0x20 or ord(char) == 0x7F for char in value)
    ):
        raise ValueError(f"invalid mesh {what} name: {value!r}")
    try:
        value.encode("utf-8")
    except UnicodeEncodeError as exc:
        raise ValueError(f"invalid mesh {what} name: {value!r}") from exc
    return value


def _validate_patch(patch: object) -> MeshPatch:
    if not isinstance(patch, MeshPatch):
        raise TypeError("mesh catalog patches must be MeshPatch values")
    _count(patch.index, "patch index")
    _name(patch.name, "patch")
    _name(patch.type, "patch type")
    _count(patch.face_count, "patch face count")
    _name(patch.region, "patch region")
    # Constructing the selection now proves the stable id is well-formed
    # before any widget is touched.
    _ = patch.selection
    return patch


def _validate_catalog(catalog: object) -> MeshCatalog:
    """Reject a malformed catalog before the tree or status is mutated."""
    if not isinstance(catalog, MeshCatalog):
        raise TypeError("mesh catalog must be a MeshCatalog")
    _count(catalog.n_points, "point count")
    _count(catalog.n_faces, "face count")
    _count(catalog.n_cells, "cell count")
    if not isinstance(catalog.patches, tuple):
        raise TypeError("mesh catalog patches must be a tuple")
    if not isinstance(catalog.regions, tuple):
        raise TypeError("mesh catalog regions must be a tuple")
    for patch in catalog.patches:
        _validate_patch(patch)
    seen: set[str] = set()
    flat = not catalog.regions or (
        len(catalog.regions) == 1
        and isinstance(catalog.regions[0], MeshRegion)
        and catalog.regions[0].name == "default"
    )
    if flat:
        indexes: set[int] = set()
        for patch in catalog.patches:
            if patch.stable_id in seen:
                raise ValueError(f"ambiguous mesh patch id: {patch.stable_id}")
            seen.add(patch.stable_id)
            if patch.index in indexes:
                raise ValueError(f"duplicate mesh patch index: {patch.index}")
            indexes.add(patch.index)
    for region in catalog.regions:
        if not isinstance(region, MeshRegion):
            raise TypeError("mesh catalog regions must be MeshRegion values")
        _name(region.name, "region")
        _count(region.n_points, "region point count")
        _count(region.n_faces, "region face count")
        _count(region.n_cells, "region cell count")
        if not isinstance(region.patches, tuple):
            raise TypeError("mesh region patches must be a tuple")
        if not isinstance(region.cell_ids, tuple) or any(
            not isinstance(cell_id, str) or not cell_id for cell_id in region.cell_ids
        ):
            raise TypeError("mesh region cell ids must be non-empty strings")
        if flat:
            if catalog.patches != region.patches:
                raise ValueError(
                    "mesh catalog patches must match the default region patches"
                )
            continue
        if region.stable_id in seen:
            raise ValueError(f"ambiguous mesh region id: {region.stable_id}")
        seen.add(region.stable_id)
        indexes = set()
        face_total = 0
        for patch in region.patches:
            _validate_patch(patch)
            if patch.index in indexes:
                raise ValueError(f"duplicate mesh patch index: {patch.index}")
            indexes.add(patch.index)
            face_total += patch.face_count
            if patch.region != region.name:
                raise ValueError(
                    f"mesh patch {patch.name!r} belongs to region "
                    f"{patch.region!r}, not {region.name!r}"
                )
            if patch.stable_id in seen:
                raise ValueError(f"ambiguous mesh patch id: {patch.stable_id}")
            seen.add(patch.stable_id)
        if face_total > region.n_faces:
            raise ValueError(
                f"mesh region {region.name!r} patch faces exceed its face count"
            )
    if not flat and catalog.regions:
        displayed = tuple(
            patch for region in catalog.regions for patch in region.patches
        )
        if catalog.patches != displayed:
            raise ValueError(
                "mesh catalog patches must match the region patches it displays"
            )
    return catalog


class MeshBrowserPanel(QWidget):
    """Tree browser over mesh regions, patches and faces."""

    selection_changed = Signal(object)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.catalog: MeshCatalog | None = None
        self.status = QLabel("No mesh loaded")
        self.patches = QTreeWidget()
        self.patches.setObjectName("workbench.mesh_browser.patches")
        self.patches.setHeaderLabel("Mesh")
        self.patches.itemSelectionChanged.connect(self._select)
        self.patches.itemExpanded.connect(self._populate_item_children)
        layout = QVBoxLayout(self)
        layout.addWidget(self.status)
        layout.addWidget(self.patches)

    def set_catalog(self, catalog: MeshCatalog) -> None:
        catalog = _validate_catalog(catalog)
        self.catalog = catalog
        self.patches.clear()
        regions = catalog.regions
        if not regions or (len(regions) == 1 and regions[0].name == "default"):
            for patch in catalog.patches:
                self._add_patch_item(self.patches, patch)
        else:
            for index, region in enumerate(regions):
                self._add_region_item(region, index)
        self.status.setText(
            f"{catalog.n_cells} cells / {catalog.n_faces} faces / "
            f"{catalog.n_points} points"
        )

    def clear(self) -> None:
        self.catalog = None
        self.patches.clear()
        self.status.setText("No mesh loaded")

    def _add_region_item(self, region: MeshRegion, index: int) -> None:
        """Add one region node with its patches as children."""
        label = f"{region.name}  [{region.n_cells} cells]"
        item = QTreeWidgetItem(self.patches, [label])
        item.setData(
            0,
            Qt.ItemDataRole.UserRole,
            MeshSelection("region", index, region.name, region.stable_id),
        )
        for patch in region.patches:
            self._add_patch_item(item, patch)

    def _add_patch_item(
        self, parent: QTreeWidget | QTreeWidgetItem, patch: MeshPatch
    ) -> None:
        """Add one patch node whose face children load lazily."""
        item = QTreeWidgetItem(
            parent, [f"{patch.name}  [{patch.type}]  faces={patch.face_count}"]
        )
        item.setData(0, Qt.ItemDataRole.UserRole, patch.selection)
        item.setData(0, Qt.ItemDataRole.UserRole + 1, patch)
        if patch.face_count:
            item.setChildIndicatorPolicy(
                QTreeWidgetItem.ChildIndicatorPolicy.ShowIndicator
            )

    def _populate_item_children(self, item: QTreeWidgetItem) -> None:
        """Create one bounded page of face children on demand."""
        page_end = item.data(0, Qt.ItemDataRole.UserRole + 2)
        if page_end is not None:
            parent = item.parent()
            patch = item.data(0, Qt.ItemDataRole.UserRole + 1)
            if parent is None or not isinstance(patch, MeshPatch):
                return
            # Validate the paging cursor before removing the placeholder:
            # a tampered bool/negative/out-of-range value must not delete
            # the row or fabricate faces.
            if (
                isinstance(page_end, bool)
                or not isinstance(page_end, int)
                or not 0 < page_end <= patch.face_count
            ):
                return
            was_current = self.patches.currentItem() is item
            parent.removeChild(item)
            self._append_face_page(parent, patch, page_end)
            if was_current:
                # Removing the selected placeholder would otherwise leave
                # the tree with no selection while the parent still shows
                # the previous one; park on the patch without emitting.
                blocked = self.patches.blockSignals(True)
                try:
                    self.patches.setCurrentItem(parent)
                finally:
                    self.patches.blockSignals(blocked)
            return
        patch = item.data(0, Qt.ItemDataRole.UserRole + 1)
        if not isinstance(patch, MeshPatch) or item.childCount():
            return
        self._append_face_page(item, patch, 0)

    def _append_face_page(
        self, item: QTreeWidgetItem, patch: MeshPatch, start: int
    ) -> None:
        end = min(start + _FACE_PAGE_SIZE, patch.face_count)
        for face_index in range(start, end):
            face_id = face_selection_id(patch.stable_id, face_index)
            child = QTreeWidgetItem(item, [f"Face {face_index}"])
            child.setData(
                0,
                Qt.ItemDataRole.UserRole,
                MeshSelection("face", face_index, patch.name, face_id),
            )
        item.setData(0, Qt.ItemDataRole.UserRole + 3, end)
        if end < patch.face_count:
            more = QTreeWidgetItem(
                item,
                [
                    f"Load faces {end}–{min(end + _FACE_PAGE_SIZE, patch.face_count) - 1}…"
                ],
            )
            more.setData(0, Qt.ItemDataRole.UserRole + 1, patch)
            more.setData(0, Qt.ItemDataRole.UserRole + 2, end)
            more.setChildIndicatorPolicy(
                QTreeWidgetItem.ChildIndicatorPolicy.ShowIndicator
            )

    def select_stable_id(self, stable_id: str) -> MeshSelection | None:
        """Select a currently represented browser node by its canonical ID."""

        def find(item: QTreeWidgetItem) -> QTreeWidgetItem | None:
            selection = item.data(0, Qt.ItemDataRole.UserRole)
            if (
                isinstance(selection, MeshSelection)
                and selection.stable_id == stable_id
            ):
                return item
            for index in range(item.childCount()):
                match = find(item.child(index))
                if match is not None:
                    return match
            return None

        for index in range(self.patches.topLevelItemCount()):
            item = find(self.patches.topLevelItem(index))
            if item is not None:
                selection = item.data(0, Qt.ItemDataRole.UserRole)
                ancestor = item.parent()
                while ancestor is not None:
                    ancestor.setExpanded(True)
                    ancestor = ancestor.parent()
                signals_were_blocked = self.patches.blockSignals(True)
                try:
                    self.patches.setCurrentItem(item)
                    self.patches.scrollToItem(item)
                finally:
                    self.patches.blockSignals(signals_were_blocked)
                return selection
        return None

    def _select(self) -> None:
        items = self.patches.selectedItems()
        if not items:
            return
        selection = items[0].data(0, Qt.ItemDataRole.UserRole)
        if selection is not None:
            self.selection_changed.emit(selection)
