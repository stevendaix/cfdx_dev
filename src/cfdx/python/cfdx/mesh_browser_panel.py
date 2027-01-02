"""Optional Qt mesh browser backed by the real MeshCatalog model.

The panel is a regions -> patches -> faces tree.  Selections travel as
:class:`~cfdx.setup_model.MeshSelection` objects carrying the canonical
stable ids shared with the 3D view, so both widgets highlight the same
mesh object for one click.
"""

from __future__ import annotations

import operator
import unicodedata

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
# Counts are formatted into labels and face indices cross into the native
# layer; an unbounded count (10**5000) crashes int->str formatting after
# the tree has already been cleared.
_MAX_COUNT = 2**63 - 1
_MAX_NAME_CHARS = 4096
_MAX_PATCHES = 100_000
_MAX_REGIONS = 100_000
_UNCLEAN_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})
_SELECTION_KINDS = frozenset({"region", "patch", "face"})


def _count(value: object, what: str) -> int:
    if isinstance(value, bool):
        raise TypeError(f"mesh {what} must be an integer, not bool")
    try:
        result = operator.index(value)  # type: ignore[arg-type]
    except Exception as exc:  # a hostile __index__ must not leak raw
        raise TypeError(f"mesh {what} must be an integer") from exc
    if isinstance(result, bool):
        raise TypeError(f"mesh {what} must be an integer, not bool")
    # Snapshot through the C slot: an int subclass may lie when formatted
    # or compared, and a flip-flop __index__ must be read exactly once.
    exact = int.__int__(result)
    if not 0 <= exact <= _MAX_COUNT:
        raise ValueError(f"mesh {what} is out of range")
    return exact


def _name(value: object, what: str) -> str:
    # Names become stable-id segments or row labels, so a separator,
    # whitespace or bidi/control character would make the emitted
    # selection unparseable or spoof another row.  Judge the exact stored
    # text (a str subclass may lie about strip/eq/repr) and never put the
    # rejected value in the message.
    if not isinstance(value, str):
        raise ValueError(f"invalid mesh {what} name")  # noqa: TRY004
    exact = str.__str__(value)
    if (
        not exact
        or len(exact) > _MAX_NAME_CHARS
        or exact != exact.strip()
        or any(char.isspace() or char in "/:;" for char in exact)
        or any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in exact)
    ):
        raise ValueError(f"invalid mesh {what} name")
    return exact


def _cell_id(value: object) -> str:
    if not isinstance(value, str):
        raise TypeError("mesh region cell ids must be non-empty strings")
    exact = str.__str__(value)
    if (
        not exact
        or len(exact) > _MAX_NAME_CHARS
        or any(char.isspace() for char in exact)
        or any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in exact)
    ):
        raise ValueError("invalid mesh region cell id")
    return exact


def _snapshot_tuple(value: object, what: str, max_length: int | None = None) -> tuple:
    if not isinstance(value, tuple):
        raise TypeError(f"mesh {what} must be a tuple")
    if max_length is not None and tuple.__len__(value) > max_length:
        raise ValueError(f"mesh {what} has too many entries")
    if type(value) is tuple:
        return value
    # A tuple subclass may lie about length or iteration; snapshot once
    # through the C slots.
    return tuple(
        tuple.__getitem__(value, index) for index in range(tuple.__len__(value))
    )


def _validate_patch(patch: object) -> MeshPatch:
    """Exact snapshot of one patch; the original when already exact."""
    if not isinstance(patch, MeshPatch):
        raise TypeError("mesh catalog patches must be MeshPatch values")
    raw_index, raw_name = patch.index, patch.name
    raw_type, raw_face_count, raw_region = patch.type, patch.face_count, patch.region
    normalized = MeshPatch(
        _count(raw_index, "patch index"),
        _name(raw_name, "patch"),
        _name(raw_type, "patch type"),
        _count(raw_face_count, "patch face count"),
        _name(raw_region, "patch region"),
    )
    # Constructing the selection now proves the stable id is well-formed
    # before any widget is touched.
    _ = normalized.selection
    if (
        type(patch) is MeshPatch
        and type(raw_index) is int
        and type(raw_name) is str
        and type(raw_type) is str
        and type(raw_face_count) is int
        and type(raw_region) is str
    ):
        return patch
    return normalized


def _validate_region(region: object, index: int) -> MeshRegion:
    """Exact snapshot of one region; the original when already exact."""
    if not isinstance(region, MeshRegion):
        raise TypeError("mesh catalog regions must be MeshRegion values")
    raw_name = region.name
    raw_counts = (region.n_points, region.n_faces, region.n_cells)
    raw_patches, raw_cell_ids = region.patches, region.cell_ids
    name = _name(raw_name, "region")
    counts = (
        _count(raw_counts[0], "region point count"),
        _count(raw_counts[1], "region face count"),
        _count(raw_counts[2], "region cell count"),
    )
    patches = tuple(
        _validate_patch(patch)
        for patch in _snapshot_tuple(raw_patches, "region patches", _MAX_PATCHES)
    )
    cell_ids = tuple(
        _cell_id(cell_id)
        for cell_id in _snapshot_tuple(raw_cell_ids, "region cell ids")
    )
    if len(set(cell_ids)) != len(cell_ids):
        raise ValueError("mesh region cell ids must be unique")
    normalized = MeshRegion(name, counts[0], counts[1], counts[2], patches, cell_ids)
    # Prove the region selection too: a region without patches still
    # builds one when its row is added, after the tree is cleared.
    _ = MeshSelection("region", index, name, normalized.stable_id)
    if (
        type(region) is MeshRegion
        and type(raw_name) is str
        and all(type(count) is int for count in raw_counts)
        and type(raw_patches) is tuple
        and type(raw_cell_ids) is tuple
        and patches == raw_patches
        and cell_ids == raw_cell_ids
        and all(stored is raw for stored, raw in zip(patches, raw_patches, strict=True))
    ):
        return region
    return normalized


def _validate_catalog(catalog: object) -> MeshCatalog:
    """Reject a malformed catalog before the tree or status is mutated.

    Returns an exact snapshot: hostile subclass/flip-flop values are read
    exactly once and replaced by plain values, so what was validated is
    what gets displayed and stored.  An already-exact catalog is returned
    unchanged.
    """
    if not isinstance(catalog, MeshCatalog):
        raise TypeError("mesh catalog must be a MeshCatalog")
    raw_counts = (catalog.n_points, catalog.n_faces, catalog.n_cells)
    raw_patches, raw_regions = catalog.patches, catalog.regions
    counts = (
        _count(raw_counts[0], "point count"),
        _count(raw_counts[1], "face count"),
        _count(raw_counts[2], "cell count"),
    )
    patches = tuple(
        _validate_patch(patch)
        for patch in _snapshot_tuple(raw_patches, "catalog patches", _MAX_PATCHES)
    )
    regions = tuple(
        _validate_region(region, index)
        for index, region in enumerate(
            _snapshot_tuple(raw_regions, "catalog regions", _MAX_REGIONS)
        )
    )
    seen: set[str] = set()
    flat = not regions or (len(regions) == 1 and regions[0].name == "default")
    if flat:
        indexes: set[int] = set()
        for patch in patches:
            if patch.stable_id in seen:
                raise ValueError(f"ambiguous mesh patch id: {patch.stable_id}")
            seen.add(patch.stable_id)
            if patch.index in indexes:
                raise ValueError(f"duplicate mesh patch index: {patch.index}")
            indexes.add(patch.index)
        if regions and patches != regions[0].patches:
            raise ValueError(
                "mesh catalog patches must match the default region patches"
            )
    else:
        for region in regions:
            if region.stable_id in seen:
                raise ValueError(f"ambiguous mesh region id: {region.stable_id}")
            seen.add(region.stable_id)
            indexes = set()
            face_total = 0
            for patch in region.patches:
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
        displayed = tuple(patch for region in regions for patch in region.patches)
        if patches != displayed:
            raise ValueError(
                "mesh catalog patches must match the region patches it displays"
            )
    if (
        type(catalog) is MeshCatalog
        and all(type(count) is int for count in raw_counts)
        and type(raw_patches) is tuple
        and type(raw_regions) is tuple
        and all(stored is raw for stored, raw in zip(patches, raw_patches, strict=True))
        and all(stored is raw for stored, raw in zip(regions, raw_regions, strict=True))
    ):
        return catalog
    return MeshCatalog(counts[0], counts[1], counts[2], patches, regions)


def _snapshot_selection(value: object) -> MeshSelection | None:
    """Exact browser selection from row data, or None when tampered."""
    if not isinstance(value, MeshSelection):
        return None
    try:
        selection = MeshSelection(value.kind, value.index, value.name, value.stable_id)
    except Exception:  # noqa: BLE001 -- hostile row data must not leak
        return None
    if selection.kind not in _SELECTION_KINDS:
        return None
    return selection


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

    @staticmethod
    def _row_patch(item: QTreeWidgetItem) -> MeshPatch | None:
        """Revalidated patch behind a row, or None when tampered."""
        try:
            return _validate_patch(item.data(0, Qt.ItemDataRole.UserRole + 1))
        except Exception:  # noqa: BLE001 -- a slot must not leak row data
            return None

    def _populate_item_children(self, item: QTreeWidgetItem) -> None:
        """Create one bounded page of face children on demand."""
        if not isinstance(item, QTreeWidgetItem):
            return
        page_end = item.data(0, Qt.ItemDataRole.UserRole + 2)
        if page_end is not None:
            parent = item.parent()
            patch = self._row_patch(item)
            if parent is None or patch is None:
                return
            # Validate the paging cursor before removing the placeholder:
            # a tampered bool/negative/out-of-range value must not delete
            # the row or fabricate faces.
            if isinstance(page_end, bool) or not isinstance(page_end, int):
                return
            page_end = int.__int__(page_end)
            if not 0 < page_end <= patch.face_count:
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
        patch = self._row_patch(item)
        if patch is None or item.childCount():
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
        if not isinstance(stable_id, str):
            return None
        # Judge the exact stored text: a hostile __eq__ must not match
        # the first row, and an unclean/oversized id matches nothing.
        wanted = str.__str__(stable_id)
        if (
            not wanted
            or len(wanted) > _MAX_NAME_CHARS
            or any(char.isspace() for char in wanted)
            or any(unicodedata.category(char) in _UNCLEAN_CATEGORIES for char in wanted)
        ):
            return None

        def find(
            item: QTreeWidgetItem,
        ) -> tuple[QTreeWidgetItem, MeshSelection] | None:
            selection = _snapshot_selection(item.data(0, Qt.ItemDataRole.UserRole))
            if selection is not None and selection.stable_id == wanted:
                return item, selection
            for index in range(item.childCount()):
                match = find(item.child(index))
                if match is not None:
                    return match
            return None

        for index in range(self.patches.topLevelItemCount()):
            found = find(self.patches.topLevelItem(index))
            if found is not None:
                item, selection = found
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
        # Only a revalidated browser selection may reach consumers; a
        # tampered row payload is dropped instead of emitted.
        selection = _snapshot_selection(items[0].data(0, Qt.ItemDataRole.UserRole))
        if selection is not None:
            self.selection_changed.emit(selection)
