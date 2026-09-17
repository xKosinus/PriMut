"""Wildtype Protein page: display the WT protein sequence (Qt)."""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QComboBox, QHBoxLayout, QLabel, QPushButton, QWidget

from primut.gui.widgets import PlaceholderTextEdit, ScrollableFrame

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class WtProteinPage(ScrollableFrame):
    """Display the wild-type protein sequence with format controls."""

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """
        Create the WT protein page.

        :param parent: the parent container (unused; kept for API symmetry).
        :param app: the main application.
        """
        super().__init__(parent)
        del parent
        self._app = app
        layout = self.layout()
        palette = app.active_palette

        heading = QLabel("Wildtype Protein")
        heading.setProperty("role", "heading")
        heading.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(heading, alignment=Qt.AlignmentFlag.AlignLeft)

        controls = QWidget()
        ctrl = QHBoxLayout(controls)
        ctrl.setContentsMargins(0, 0, 0, 0)
        self._format_combo = QComboBox()
        self._format_combo.addItems(["1-letter", "3-letter", "Both", "FASTA"])
        self._format_combo.currentIndexChanged.connect(self._refresh)
        copy = QPushButton("Copy to clipboard")
        copy.clicked.connect(self._copy)
        refresh = QPushButton("Refresh")
        refresh.clicked.connect(self._refresh)
        ctrl.addWidget(self._format_combo)
        ctrl.addWidget(copy)
        ctrl.addWidget(refresh)
        ctrl.addStretch(1)
        layout.addWidget(controls)

        self._info_label = QLabel("")
        self._info_label.setStyleSheet(f"color: {palette.fg_secondary};")
        layout.addWidget(self._info_label, alignment=Qt.AlignmentFlag.AlignLeft)

        self._display = PlaceholderTextEdit(placeholder="No WT DNA sequence loaded.")
        layout.addWidget(self._display)

        self._refresh()

    def _get_wt_dna(self) -> str:
        """Return the WT DNA sequence (from the input page if available)."""
        input_page = self._app._page("InputPage")
        dna_box = getattr(input_page, "_dna_box", None)
        if dna_box is not None:
            return dna_box.get_content()
        return ""

    def _refresh(self) -> None:
        """Translate the WT DNA and display the protein."""
        from primut.core.sequence import AMINO_ACID_MAP, translate_dna_to_protein

        dna = self._get_wt_dna()
        if not dna:
            self._display.set_content("No WT DNA sequence loaded (set it on the User Input page).")
            self._info_label.setText("")
            return
        protein = translate_dna_to_protein(dna)
        fmt = self._format_combo.currentText()
        if fmt == "3-letter":
            display = " ".join(AMINO_ACID_MAP.get(aa, "X") for aa in protein)
        elif fmt == "Both":
            display = " ".join(f"{aa} ({AMINO_ACID_MAP.get(aa, 'X')})" for aa in protein)
        elif fmt == "FASTA":
            display = ">wt_protein\n" + _wrap(protein, 80)
        else:
            display = _wrap(protein, 80)
        self._display.set_content(display)
        self._info_label.setText(f"DNA: {len(dna)} bp  ·  Protein: {len(protein)} aa")

    def _copy(self) -> None:
        """Copy the displayed text to the clipboard."""
        from PySide6.QtWidgets import QApplication

        clipboard = QApplication.clipboard()
        if clipboard is not None:
            clipboard.setText(self._display.get_content())


def _wrap(text: str, width: int) -> str:
    """
    Wrap a string to a fixed width.

    :param text: the text to wrap.
    :param width: the maximum line width.
    :return: the wrapped text.
    """
    return "\n".join(text[i : i + width] for i in range(0, len(text), width))
