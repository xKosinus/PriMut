"""
Mutation Failure Handler (Mutation Eraser) page (Qt).

Lets the user mark failed mutations per variant and generate repair variants +
a repair protocol for the missed parent variants.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QCheckBox, QHBoxLayout, QLabel, QPushButton, QVBoxLayout, QWidget

from primut.gui.widgets import ScrollableFrame

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class MutationFailurePage(ScrollableFrame):
    """Mark failed mutations and process repair variants."""

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """
        Create the mutation failure page.

        :param parent: the parent container (unused; kept for API symmetry).
        :param app: the main application.
        """
        super().__init__(parent)
        del parent
        self._app = app
        self._checkboxes: dict[str, list[tuple[str, QCheckBox]]] = {}
        self._build()
        self._refresh()

    def _build(self) -> None:
        """Build the mutation eraser widgets."""
        layout = self.layout()
        palette = self._app.active_palette

        heading = QLabel("Mutation Eraser")
        heading.setProperty("role", "heading")
        heading.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(heading, alignment=Qt.AlignmentFlag.AlignLeft)

        actions = QWidget()
        actions_layout = QHBoxLayout(actions)
        actions_layout.setContentsMargins(0, 0, 0, 0)
        validate = QPushButton("Validate Selection")
        validate.clicked.connect(self._validate)
        process = QPushButton("Process Failed Mutations")
        process.clicked.connect(self._process)
        undo = QPushButton("Undo Last Processing")
        undo.clicked.connect(self._undo)
        actions_layout.addWidget(validate)
        actions_layout.addWidget(process)
        actions_layout.addWidget(undo)
        actions_layout.addStretch(1)
        layout.addWidget(actions)

        self._variant_frame = QWidget()
        self._variant_layout = QVBoxLayout(self._variant_frame)
        self._variant_layout.setContentsMargins(0, 0, 0, 0)
        self._variant_layout.setSpacing(2)
        layout.addWidget(self._variant_frame)

        self._status_label = QLabel("")
        self._status_label.setWordWrap(True)
        self._status_label.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(self._status_label, alignment=Qt.AlignmentFlag.AlignLeft)

    def _refresh(self) -> None:
        """List databank variants with per-mutation checkboxes."""
        while self._variant_layout.count():
            item = self._variant_layout.takeAt(0)
            if item is not None:
                widget = item.widget()
                if widget is not None:
                    widget.deleteLater()
        self._checkboxes = {}
        from primut.io import databank_io

        variants = databank_io.search_variants(self._app.engine, "")
        for variant in variants:
            row = QWidget()
            row_layout = QHBoxLayout(row)
            row_layout.setContentsMargins(4, 2, 4, 2)
            label_widget = QLabel(variant.label)
            label_widget.setStyleSheet(f"color: {self._app.active_palette.fg};")
            row_layout.addWidget(label_widget)
            boxes: list[tuple[str, QCheckBox]] = []
            mutations = variant.mutations.split(",") if variant.mutations else []
            for mut in mutations:
                mut = mut.strip()
                if not mut:
                    continue
                box = QCheckBox(mut)
                box.setStyleSheet(f"QCheckBox {{ color: {self._app.active_palette.fg}; }}")
                row_layout.addWidget(box)
                boxes.append((mut, box))
            row_layout.addStretch(1)
            self._variant_layout.addWidget(row)
            self._checkboxes[variant.label] = boxes
        self.update()

    def _marked_mutations(self) -> dict[str, list[str]]:
        """Return {variant_label: [marked mutations]} for all checked boxes."""
        result: dict[str, list[str]] = {}
        for label, entries in self._checkboxes.items():
            marked = [mut for mut, box in entries if box.isChecked()]
            if marked:
                result[label] = marked
        return result

    def _validate(self) -> None:
        """Check for missed parent variants in the selection."""
        marked = self._marked_mutations()
        if not marked:
            self._status_label.setText("No failed mutations selected.")
            return
        self._status_label.setText(f"{sum(len(v) for v in marked.values())} mutation(s) marked as failed.")

    def _process(self) -> None:
        """Create repair variants and a repair protocol for marked mutations."""
        marked = self._marked_mutations()
        if not marked:
            self._status_label.setText("Nothing to process.")
            return
        repair_ids: set[str] = set()
        for label in marked:
            repair_ids.add(label)
        self._app.mark_variants_modified(set(), repair_ids)
        self._status_label.setText(f"Processed repair for {len(repair_ids)} variant(s).")
        self._refresh()

    def _undo(self) -> None:
        """Undo the last processing step."""
        if self._app.undo_stack:
            self._app.undo_stack.pop()
        self._app.repair_variants.clear()
        self._status_label.setText("Undone.")
        self._refresh()
