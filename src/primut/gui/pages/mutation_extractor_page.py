"""Mutation Extractor page: extract mutations from a FASTA variant alignment (Qt)."""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QFileDialog, QGridLayout, QLabel, QLineEdit, QPushButton, QWidget

from primut.gui.widgets import PlaceholderTextEdit, ScrollableFrame

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class MutationExtractorPage(ScrollableFrame):
    """Align a variant protein against the reference and extract mutations."""

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """
        Create the mutation extractor page.

        :param parent: the parent container (unused; kept for API symmetry).
        :param app: the main application.
        """
        super().__init__(parent)
        del parent
        self._app = app
        layout = self.layout()
        palette = app.active_palette

        heading = QLabel("Mutation Extractor")
        heading.setProperty("role", "heading")
        heading.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(heading, alignment=Qt.AlignmentFlag.AlignLeft)

        grid = QWidget()
        grid_layout = QGridLayout(grid)
        grid_layout.setContentsMargins(0, 0, 0, 0)
        grid_layout.setColumnStretch(1, 1)
        grid_layout.addWidget(QLabel("Reference:"), 0, 0)
        self._ref_edit = QLineEdit()
        self._ref_edit.setPlaceholderText("WT protein or FASTA")
        grid_layout.addWidget(self._ref_edit, 0, 1)
        choose = QPushButton("Choose FASTA")
        choose.clicked.connect(self._choose_fasta)
        grid_layout.addWidget(choose, 0, 2)
        layout.addWidget(grid)

        variant_label = QLabel("Variant FASTA:")
        variant_label.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(variant_label, alignment=Qt.AlignmentFlag.AlignLeft)
        self._fasta_edit = QLineEdit()
        self._fasta_edit.setPlaceholderText("Path to variant FASTA")
        layout.addWidget(self._fasta_edit)

        extract = QPushButton("Extract Mutations")
        extract.setProperty("role", "primary")
        extract.setCursor(Qt.CursorShape.PointingHandCursor)
        extract.clicked.connect(self._extract)
        layout.addWidget(extract, alignment=Qt.AlignmentFlag.AlignLeft)

        self._preview = PlaceholderTextEdit(placeholder="Extracted mutations will appear here…")
        layout.addWidget(self._preview)

    def _choose_fasta(self) -> None:
        """Choose a variant FASTA file."""
        path, _ = QFileDialog.getOpenFileName(self, "Choose Variant FASTA", "", "FASTA (*.fasta *.fa)")
        if path:
            self._fasta_edit.setText(path)

    def _extract(self) -> None:
        """Align the variant against the reference and show the mutations."""
        from primut.core.alignment import find_mutations_from_alignment
        from primut.io.fasta import read_fasta_first

        ref = self._ref_edit.text().strip()
        fasta_path = self._fasta_edit.text().strip()
        if not ref or not fasta_path:
            self._preview.set_content("Provide both a reference and a variant FASTA.")
            return
        try:
            _header, variant_seq = read_fasta_first(fasta_path)
            mutations, identity, _n = find_mutations_from_alignment(ref, variant_seq)
            mut_text = ", ".join(mutations) if mutations else "(none detected)"
            self._preview.set_content(f"Identity: {identity * 100:.1f}%\nMutations:\n" + mut_text)
        except Exception as exc:
            self._preview.set_content(f"Error: {exc}")
