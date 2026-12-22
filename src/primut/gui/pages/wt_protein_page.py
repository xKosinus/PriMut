"""Variant bases page: display base protein sequences loaded from plans or uploaded as protein FASTA."""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QComboBox, QHBoxLayout, QLabel, QPushButton, QWidget

from primut.gui.widgets import PlaceholderTextEdit, ScrollableFrame

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp

#: Amino-acid letters accepted in an uploaded protein FASTA (plus stop ``*`` and ``X``).
_PROTEIN_LETTERS = set("ACDEFGHIKLMNPQRSTVWYX*")


class WtProteinPage(ScrollableFrame):
    """Display the variant base protein sequences (from plans or uploaded protein FASTA)."""

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """
        Create the variant bases page.

        :param parent: the parent container (unused; kept for API symmetry).
        :param app: the main application.
        """
        super().__init__(parent)
        del parent
        self._app = app
        layout = self.layout()
        palette = app.active_palette

        self._heading = QLabel("Variant bases")
        self._heading.setProperty("role", "heading")
        self._heading.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(self._heading, alignment=Qt.AlignmentFlag.AlignLeft)

        controls = QWidget()
        ctrl = QHBoxLayout(controls)
        ctrl.setContentsMargins(0, 0, 0, 0)
        self._source_combo = QComboBox()
        self._source_combo.currentIndexChanged.connect(self._refresh)
        self._format_combo = QComboBox()
        self._format_combo.addItems(["1-letter", "3-letter", "Both", "FASTA"])
        self._format_combo.currentIndexChanged.connect(self._refresh)
        copy = QPushButton("Copy to clipboard")
        copy.clicked.connect(self._copy)
        refresh = QPushButton("Refresh")
        refresh.clicked.connect(self.refresh)
        self._upload_button = QPushButton("Add variant base protein sequence…")
        self._upload_button.setAccessibleName("Add variant base protein sequence")
        self._upload_button.clicked.connect(self._upload_protein_fasta)
        ctrl.addWidget(QLabel("Base"))
        ctrl.addWidget(self._source_combo, stretch=1)
        ctrl.addWidget(self._format_combo)
        ctrl.addWidget(copy)
        ctrl.addWidget(refresh)
        ctrl.addWidget(self._upload_button)
        layout.addWidget(controls)

        self._status_label = QLabel("")
        self._status_label.setWordWrap(True)
        self._status_label.setStyleSheet(f"color: {palette.error};")
        layout.addWidget(self._status_label, alignment=Qt.AlignmentFlag.AlignLeft)

        self._info_label = QLabel("")
        self._info_label.setStyleSheet(f"color: {palette.fg_secondary};")
        layout.addWidget(self._info_label, alignment=Qt.AlignmentFlag.AlignLeft)

        self._display = PlaceholderTextEdit(placeholder="No variant base protein sequence loaded.")
        layout.addWidget(self._display)

        self.refresh()

    # ------------------------------------------------------------- sources

    def _sources(self) -> list[tuple[str, str]]:
        """Return ``(label, protein)`` pairs: plan base proteins first, then uploaded variant bases."""
        from primut.core.sequence import reverse_complement, translate_dna_to_protein
        from primut.io import plan_io, plasmid_io, wt_io

        engine = self._app.engine
        sources: list[tuple[str, str]] = []
        for plan in plan_io.recent_plans(engine, limit=20):
            plasmid = plasmid_io.get_plasmid(engine, plan.base_plasmid_id)
            if plasmid is None:
                continue
            cds = next(
                (row for row in plasmid_io.list_cds(engine, plan.base_plasmid_id) if row.id == plan.target_cds_id),
                None,
            )
            if cds is None:
                continue
            if cds.protein:
                protein = cds.protein
            else:
                dna = plasmid.sequence[cds.start : cds.end]
                if cds.strand == -1:
                    dna = reverse_complement(dna)
                try:
                    protein = translate_dna_to_protein(dna) if dna else ""
                except ValueError:
                    protein = ""
            if protein:
                sources.append((f"Plan: {plan.name} — {plasmid.name} / {cds.name}", protein))
        for row in wt_io.load_wt_sequences(engine):
            if row.protein:
                sources.append((f"Variant base: {row.name}", row.protein))
        return sources

    def refresh(self) -> None:
        """Reload the source list (keeping the selection when possible) and redisplay."""
        sources = self._sources()
        current = self._source_combo.currentText()
        self._source_combo.blockSignals(True)
        self._source_combo.clear()
        for label, _protein in sources:
            self._source_combo.addItem(label)
        index = self._source_combo.findText(current)
        if index >= 0:
            self._source_combo.setCurrentIndex(index)
        elif self._source_combo.count():
            self._source_combo.setCurrentIndex(0)
        self._source_combo.blockSignals(False)
        self._refresh()

    def _current_protein(self) -> str:
        """Return the protein sequence of the selected source (empty when none)."""
        label = self._source_combo.currentText()
        for source_label, protein in self._sources():
            if source_label == label:
                return protein
        return ""

    # ------------------------------------------------------------- display

    def _refresh(self) -> None:
        """Render the selected variant base protein in the chosen display format."""
        from primut.core.sequence import AMINO_ACID_MAP

        protein = self._current_protein()
        if not protein:
            self._display.set_content("No variant base protein sequence loaded.")
            self._info_label.setText("")
            return
        fmt = self._format_combo.currentText()
        if fmt == "3-letter":
            display = " ".join(AMINO_ACID_MAP.get(aa, "X") for aa in protein)
        elif fmt == "Both":
            display = " ".join(f"{aa} ({AMINO_ACID_MAP.get(aa, 'X')})" for aa in protein)
        elif fmt == "FASTA":
            display = ">protein\n" + _wrap(protein, 80)
        else:
            display = _wrap(protein, 80)
        self._display.set_content(display)
        self._info_label.setText(f"Protein: {len(protein)} aa  ·  Source: {self._source_combo.currentText()}")

    def _copy(self) -> None:
        """Copy the displayed text to the clipboard."""
        from PySide6.QtWidgets import QApplication

        clipboard = QApplication.clipboard()
        if clipboard is not None:
            clipboard.setText(self._display.get_content())

    # -------------------------------------------------------------- upload

    def _upload_protein_fasta(self) -> None:
        """Upload a protein FASTA file and store its first record as a variant base protein."""
        from PySide6.QtWidgets import QFileDialog

        path, _selected = QFileDialog.getOpenFileName(
            self, "Add variant base protein sequence", "", "FASTA files (*.fa *.fasta *.faa *.txt);;All files (*)"
        )
        if not path:
            return
        from primut.io import wt_io
        from primut.io.fasta import read_fasta_first

        try:
            header, sequence = read_fasta_first(path)
        except (OSError, ValueError) as error:
            self._status_label.setText(f"Could not read {path}: {error}")
            return
        protein = "".join(sequence.split()).upper()
        if not protein or not set(protein) <= _PROTEIN_LETTERS:
            self._status_label.setText("Not a valid protein sequence (use amino-acid letters A-Z and *).")
            return
        try:
            wt_io.add_wt_sequence(self._app.engine, header, "", protein)
        except Exception as error:
            self._status_label.setText(f"Could not save variant base {header!r}: {error}")
            return
        self._status_label.setText(f"Saved variant base {header} ({len(protein)} aa).")
        self.refresh()
        index = self._source_combo.findText(f"Variant base: {header}")
        if index >= 0:
            self._source_combo.setCurrentIndex(index)


def _wrap(text: str, width: int) -> str:
    """
    Wrap a string to a fixed width.

    :param text: the text to wrap.
    :param width: the maximum line width.
    :return: the wrapped text.
    """
    return "\n".join(text[i : i + width] for i in range(0, len(text), width))
