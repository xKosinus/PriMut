"""Variant Protein page: display protein sequences for databank variants (Qt)."""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QComboBox, QHBoxLayout, QLabel, QPushButton, QWidget

from primut.gui.widgets import PlaceholderTextEdit, ScrollableFrame

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class VariantProteinPage(ScrollableFrame):
    """Display protein sequences for selected/all databank variants."""

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """
        Create the variant protein page.

        :param parent: the parent container (unused; kept for API symmetry).
        :param app: the main application.
        """
        super().__init__(parent)
        del parent
        self._app = app
        layout = self.layout()
        palette = app.active_palette

        heading = QLabel("Variant Proteins")
        heading.setProperty("role", "heading")
        heading.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(heading, alignment=Qt.AlignmentFlag.AlignLeft)

        controls = QWidget()
        ctrl = QHBoxLayout(controls)
        ctrl.setContentsMargins(0, 0, 0, 0)
        self._scope_combo = QComboBox()
        self._scope_combo.addItems(["all", "modified only"])
        self._scope_combo.currentIndexChanged.connect(self._refresh)
        refresh = QPushButton("Refresh")
        refresh.clicked.connect(self._refresh)
        copy_all = QPushButton("Copy all")
        copy_all.clicked.connect(self._copy_all)
        ctrl.addWidget(self._scope_combo)
        ctrl.addWidget(refresh)
        ctrl.addWidget(copy_all)
        ctrl.addStretch(1)
        layout.addWidget(controls)

        self._display = PlaceholderTextEdit(placeholder="No variants found.")
        layout.addWidget(self._display)

        self._refresh()

    def _refresh(self) -> None:
        """Rebuild the displayed variant protein sequences."""
        from primut.io import databank_io

        variants = databank_io.search_variants(self._app.engine, "")
        if self._scope_combo.currentText() == "modified only":
            variants = [v for v in variants if self._app.is_variant_modified(v.label)]
        lines: list[str] = []
        for variant in variants:
            lines.append(f"> {variant.label}  ({variant.mutations or '(none)'})")
        self._display.set_content("\n".join(lines) if lines else "No variants found.")

    def _copy_all(self) -> None:
        """Copy the displayed text to the clipboard."""
        from PySide6.QtWidgets import QApplication

        clipboard = QApplication.clipboard()
        if clipboard is not None:
            clipboard.setText(self._display.get_content())
