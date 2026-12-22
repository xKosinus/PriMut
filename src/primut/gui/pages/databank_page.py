"""Variant Databank page: browse, search, edit, and manage saved variants (Qt)."""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from primut.gui.widgets import ScrollableFrame, StatusBadge

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class DatabankPage(ScrollableFrame):
    """List, search, filter, and manage the variant databank."""

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """
        Create the databank page.

        :param parent: the parent container (unused; kept for API symmetry).
        :param app: the main application.
        """
        super().__init__(parent)
        del parent
        self._app = app
        self._rows: list[QWidget] = []
        self._selection: dict[str, bool] = {}
        self._build()
        self._refresh()

    def _build(self) -> None:
        """Build the databank widgets."""
        layout = self.layout()
        palette = self._app.active_palette

        heading = QLabel("Variant Databank")
        heading.setProperty("role", "heading")
        heading.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(heading, alignment=Qt.AlignmentFlag.AlignLeft)

        # Search row
        search = QWidget()
        search_layout = QHBoxLayout(search)
        search_layout.setContentsMargins(0, 0, 0, 0)
        self._search_edit = QLineEdit()
        self._search_edit.setPlaceholderText("Search label…")
        self._search_edit.returnPressed.connect(self._refresh)
        search_button = QPushButton("Search")
        search_button.clicked.connect(self._refresh)
        self._count_combo = QComboBox()
        self._count_combo.addItems(["all", "1", "2", "3+"])
        self._count_combo.currentIndexChanged.connect(self._refresh)
        search_layout.addWidget(self._search_edit, 1)
        search_layout.addWidget(search_button)
        search_layout.addWidget(self._count_combo)
        layout.addWidget(search)

        # Actions
        actions = QWidget()
        actions_layout = QHBoxLayout(actions)
        actions_layout.setContentsMargins(0, 0, 0, 0)
        for text, command in [
            ("Select All", self._select_all),
            ("Deselect All", self._deselect_all),
            ("Delete Selection", self._delete_selection),
            ("Undo Delete", self._undo_delete),
            ("Print Labels", self._print_labels),
            ("Add Variants", self._add_variants),
            ("Edit Variants", self._edit_variants),
            ("Add Note", self._add_note),
        ]:
            button = QPushButton(text)
            button.setCursor(Qt.CursorShape.PointingHandCursor)
            button.clicked.connect(command)
            if text == "Add Note":
                self._add_note_button = button
            actions_layout.addWidget(button)
        actions_layout.addStretch(1)
        layout.addWidget(actions)

        # Variant list container
        self._list_frame = QFrame()
        self._list_layout = QVBoxLayout(self._list_frame)
        self._list_layout.setContentsMargins(0, 0, 0, 0)
        self._list_layout.setSpacing(2)
        layout.addWidget(self._list_frame)

    def _refresh(self) -> None:
        """Re-query the databank and rebuild the list."""
        for row in self._rows:
            row.setParent(None)
        self._rows = []
        self._selection = {}
        query = self._search_edit.text().strip()
        from primut.io import databank_io

        variants = databank_io.search_variants(self._app.engine, query)
        for variant in variants:
            row = QWidget()
            row_layout = QHBoxLayout(row)
            row_layout.setContentsMargins(4, 2, 4, 2)
            check = QCheckBox()
            check.toggled.connect(lambda _c, v=variant.label: self._toggle(v, _c))
            label_widget = QLabel(variant.label)
            label_widget.setStyleSheet(f"color: {self._app.active_palette.fg};")
            mut_label = QLabel(variant.mutations or "(none)")
            mut_label.setStyleSheet(f"color: {self._app.active_palette.fg_secondary};")
            badge = StatusBadge(self._app.active_palette)
            if self._app.is_variant_repair(variant.label):
                badge.set_kind("repair")
            elif self._app.is_variant_modified(variant.label):
                badge.set_kind("modified")
            row_layout.addWidget(check)
            from primut.io import note_io

            variant_notes = note_io.list_notes(self._app.engine, "variant", str(variant.id)) if variant.id else []
            notes_text = variant_notes[0].body if variant_notes else ""
            notes_label = QLabel(f"Notes: {notes_text}" if notes_text else "Notes: —")
            notes_label.setStyleSheet(f"color: {self._app.active_palette.fg_secondary};")
            row_layout.addWidget(label_widget, 1)
            row_layout.addWidget(mut_label)
            row_layout.addWidget(notes_label)
            row_layout.addWidget(badge)
            self._list_layout.addWidget(row)
            self._rows.append(row)
        self.update()

    def _toggle(self, label: str, checked: bool) -> None:
        """Update the selection state for a variant."""
        self._selection[label] = checked

    def _selected_labels(self) -> list[str]:
        """Return the currently selected variant labels."""
        return [label for label, selected in self._selection.items() if selected]

    def _select_all(self) -> None:
        """Select all listed variants."""
        from primut.io import databank_io

        for variant in databank_io.search_variants(self._app.engine, self._search_edit.text().strip()):
            self._selection[variant.label] = True
        self._refresh()

    def _deselect_all(self) -> None:
        """Deselect all listed variants."""
        self._selection = {}
        self._refresh()

    def _delete_selection(self) -> None:
        """Delete the selected variants (with an undo snapshot)."""
        labels = self._selected_labels()
        if not labels:
            return
        from primut.io import databank_io

        self._app.undo_stack.append(databank_io.load_databank(self._app.engine))
        databank_io.delete_variants(self._app.engine, labels)
        self._refresh()

    def _undo_delete(self) -> None:
        """Restore the last deleted databank snapshot."""
        if self._app.undo_stack:
            from primut.io import databank_io

            state = self._app.undo_stack.pop()
            databank_io.apply_undo(self._app.engine)
            for label, mutations in state.items():
                if not databank_io.get_variant(self._app.engine, label):
                    databank_io.add_variant(self._app.engine, label, mutations)
            self._refresh()

    def _print_labels(self) -> None:
        """Generate a Herma 10900 barcode-label PDF for the selection."""
        from primut.labels import LabelPrintingSystem

        labels = self._selected_labels()
        if not labels:
            return
        LabelPrintingSystem().generate_labels_pdf(labels, 1, 1, "labels.pdf")

    def _add_variants(self) -> None:
        """Open the add-variants dialog."""
        from primut.gui.dialogs import AddVariantsDialog

        AddVariantsDialog(self, self._app, self._refresh)

    def _add_note(self) -> None:
        """Add a note to the first selected variant."""
        from PySide6.QtWidgets import QInputDialog

        labels = self._selected_labels()
        if not labels:
            return
        from primut.core import config as config_module
        from primut.io import note_io, variant_io

        variant = variant_io.get_variant(self._app.engine, labels[0])
        if variant is None or variant.id is None:
            return
        body, ok = QInputDialog.getText(self, "Add note", f"Note for {variant.label}:")
        if not ok or not body.strip():
            return
        note_io.add_note(
            self._app.engine,
            subject_type="variant",
            subject_id=str(variant.id),
            body=body.strip(),
            author=config_module.default_author(self._app.config_manager),
        )
        self._refresh()

    def _edit_variants(self) -> None:
        """Open the variant editor dialog for the first selected variant."""
        labels = self._selected_labels()
        if not labels:
            return
        from primut.gui.dialogs import VariantEditorDialog

        VariantEditorDialog(self, self._app, labels[0], self._refresh)
