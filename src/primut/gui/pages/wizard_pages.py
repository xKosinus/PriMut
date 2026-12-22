"""
Step widgets for the New Plan wizard.

Each step exposes ``is_valid()`` and ``summary()`` so the wizard can gate its
Next/Finish buttons and build a review page. Steps hold only UI state; the
wizard persists everything on Finish.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QComboBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from primut.planning.model import TargetVariant

if TYPE_CHECKING:
    from primut.gui.pages.review_widget import ReviewWidget

#: Characters accepted in a DNA sequence (IUPAC ambiguity codes included).
_DNA_BASES = set("ACGTUNRYSWKMBDHV")


class WizardStep(QWidget):
    """Base class for wizard steps: validation and review summary."""

    def is_valid(self) -> bool:
        """Return ``True`` when the step may be left."""
        raise NotImplementedError

    def summary(self) -> str:
        """Return a one-line summary for the review page."""
        raise NotImplementedError


def _clean_sequence(text: str) -> str:
    """Return ``text`` upper-cased, without whitespace or FASTA header lines."""
    lines = [line for line in text.splitlines() if not line.strip().startswith(">")]
    return "".join("".join(lines).split()).upper()


def _is_dna(text: str) -> bool:
    """Return ``True`` when ``text`` is a non-empty DNA sequence."""
    return bool(text) and set(text) <= _DNA_BASES


def _sequence_error(text: str) -> str:
    """Return the validation message for a sequence text (empty when valid)."""
    cleaned = _clean_sequence(text)
    if not cleaned:
        return "Enter a DNA sequence before continuing."
    bad = sorted(set(cleaned) - _DNA_BASES)
    if bad:
        return f"The sequence contains invalid characters: {', '.join(bad)}. Use only A, C, G, T (and IUPAC codes)."
    return ""


class BaseSequenceStep(WizardStep):
    """Collects the plan name, plasmid name, and base sequence (raw sequence, FASTA, or GenBank)."""

    documentLoaded = Signal(object)
    """Emitted with the editor :class:`PlasmidDocument` when a GenBank plasmid file is loaded."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the base-sequence step."""
        super().__init__(parent)
        self._document: Any = None
        self._plasmid_name = QLineEdit(self)
        self._plasmid_name.setPlaceholderText("e.g. pET28a-GFP")
        self._sequence = QPlainTextEdit(self)
        self._sequence.setPlaceholderText("Paste the wild-type DNA sequence")
        self._sequence.setMinimumHeight(140)

        layout = QVBoxLayout(self)
        form = QFormLayout()
        form.addRow("Plasmid name", self._plasmid_name)
        form.addRow(QLabel("Base sequence (FASTA header lines are ignored)"))
        layout.addLayout(form)
        layout.addWidget(self._sequence)
        self._hint = QLabel(
            "Paste the wild-type DNA sequence (letters A, C, G, T and IUPAC codes; whitespace/newlines allowed).",
            self,
        )
        self._hint.setWordWrap(True)
        layout.addWidget(self._hint)
        button_row = QHBoxLayout()
        self._fasta_button = QPushButton("Load FASTA file…", self)
        self._fasta_button.setAccessibleName("Load FASTA file")
        self._fasta_button.clicked.connect(self._load_fasta_file)
        button_row.addWidget(self._fasta_button)
        self._gb_button = QPushButton("Load GenBank plasmid…", self)
        self._gb_button.setAccessibleName("Load GenBank plasmid")
        self._gb_button.clicked.connect(self._load_genbank_file)
        button_row.addWidget(self._gb_button)
        button_row.addStretch(1)
        layout.addLayout(button_row)
        self._load_status = QLabel(self)
        self._load_status.setWordWrap(True)
        layout.addWidget(self._load_status)

    def _load_genbank_file(self) -> None:
        """Pick a GenBank/editor plasmid file, load it as the base plasmid, and show load status."""
        from primut_plasmid_editor.io import open_document

        path, _selected = QFileDialog.getOpenFileName(
            self,
            "Load GenBank plasmid",
            "",
            "GenBank/editor files (*.gb *.gbk *.genbank *.fasta *.fa *.fna *.dna *.json);;All files (*)",
        )
        if not path:
            return
        try:
            document = open_document(path)
        except Exception as error:
            self._load_status.setStyleSheet("color: crimson;")
            self._load_status.setText(f"Could not load {Path(path).name}: {error}")
            return
        self.set_loaded_document(document)
        self._load_status.setStyleSheet("")
        self._load_status.setText(
            f"Loaded {Path(path).name}: {document.name} ({len(document.sequence)} bp, {document.topology}), "
            f"{len(document.annotations)} annotation(s)"
        )

    def set_loaded_document(self, document: Any) -> None:
        """Set the sequence/plasmid name/topology from an editor document and notify listeners."""
        self._document = document
        self._plasmid_name.setText(document.name)
        self._sequence.setPlainText(document.sequence)
        self.documentLoaded.emit(document)

    def loaded_document(self) -> Any:
        """Return the editor document loaded from a GenBank file (or ``None``)."""
        return self._document

    def _load_fasta_file(self) -> None:
        """Pick a FASTA file, fill the sequence (and plasmid name when empty), and show load status."""
        from primut.io.fasta import read_fasta_first

        path, _selected = QFileDialog.getOpenFileName(
            self, "Load FASTA file", "", "FASTA files (*.fa *.fasta *.fna *.fas *.txt);;All files (*)"
        )
        if not path:
            return
        try:
            header, sequence = read_fasta_first(path)
        except (OSError, ValueError) as error:
            self._load_status.setStyleSheet("color: crimson;")
            self._load_status.setText(f"Could not load {Path(path).name}: {error}")
            return
        self._sequence.setPlainText(f">{header}\n{sequence}")
        if not self._plasmid_name.text().strip():
            self._plasmid_name.setText(header.strip())
        self._document = None
        self._load_status.setStyleSheet("")
        self._load_status.setText(f"Loaded {Path(path).name} ({len(sequence)} bp)")

    def set_plasmid_name(self, name: str) -> None:
        """Set the plasmid name field."""
        self._plasmid_name.setText(name)

    def plasmid_name(self) -> str:
        """Return the plasmid name (falling back to ``"plasmid"``)."""
        return self._plasmid_name.text().strip() or "plasmid"

    def set_sequence(self, sequence: str) -> None:
        """Set the base sequence text."""
        self._sequence.setPlainText(sequence)

    def sequence(self) -> str:
        """Return the cleaned (upper-case, whitespace-free) base sequence."""
        return _clean_sequence(self._sequence.toPlainText())

    def validation_errors(self) -> list[str]:
        """Return the list of validation problems with the entered sequence."""
        error = _sequence_error(self._sequence.toPlainText())
        return [error] if error else []

    def is_valid(self) -> bool:
        """Return ``True`` when the sequence is non-empty and valid DNA."""
        return not self.validation_errors()

    def summary(self) -> str:
        """Return a one-line summary for the review page."""
        return f"{self.plasmid_name()}: {len(self.sequence())} bp"


class PlasmidStep(WizardStep):
    """Collects the target CDS coordinates and topology."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the plasmid/CDS step."""
        super().__init__(parent)
        self._cds_name = QLineEdit(self)
        self._cds_name.setPlaceholderText("e.g. gfp")
        self._start = QSpinBox(self)
        self._start.setRange(0, 2**31 - 1)
        self._end = QSpinBox(self)
        self._end.setRange(0, 2**31 - 1)
        self._topology = QComboBox(self)
        self._topology.addItem("circular", "circular")
        self._topology.addItem("linear", "linear")

        layout = QVBoxLayout(self)
        form = QFormLayout()
        form.addRow("Target CDS name", self._cds_name)
        form.addRow("CDS start", self._start)
        form.addRow("CDS end", self._end)
        form.addRow("Topology", self._topology)
        layout.addLayout(form)
        self._hint = QLabel(
            "Set the target CDS coordinates as 0-based half-open start..end inside the base sequence "
            "(the end defaults to the sequence length), or click a gene/CDS in the plasmid editor below.",
            self,
        )
        self._hint.setWordWrap(True)
        layout.addWidget(self._hint)
        from primut_plasmid_editor import PlasmidEditorWidget

        self._document: Any = None
        self._editor = PlasmidEditorWidget()
        self._editor.setMinimumHeight(180)
        self._editor.annotationActivated.connect(self._on_editor_annotation)
        layout.addWidget(self._editor, stretch=1)
        self._selection_label = QLabel("", self)
        self._selection_label.setWordWrap(True)
        layout.addWidget(self._selection_label)

        self._sequence_length = 0

    def set_document(self, document: Any) -> None:
        """Show an editor document (GenBank plasmid or sequence) and preselect its target/first CDS."""
        self._document = document
        self._editor.set_document(document)
        self._sequence_length = len(document.sequence)
        if document.cds_annotations:
            cds = document.target_cds or document.cds_annotations[0]
            self.set_cds(name=cds.name, start=cds.start, end=cds.end)
            self._selection_label.setText(
                f"Selected from GenBank: {cds.name} ({cds.start}..{cds.end}) — click another gene to change"
            )
        else:
            self._selection_label.setText("No CDS annotation found: click a gene in the editor or set the coordinates.")

    def _on_editor_annotation(self, annotation: Any) -> None:
        """Use the gene/CDS annotation clicked in the editor as the target CDS."""
        if not annotation or not annotation.segments:
            return
        self.set_cds(name=annotation.name, start=annotation.start, end=annotation.end)
        self._selection_label.setText(f"Selected in editor: {annotation.name} ({annotation.start}..{annotation.end})")

    def set_sequence_length(self, length: int) -> None:
        """Record the base sequence length used for bounds validation."""
        self._sequence_length = length
        if length:
            self._end.setValue(length)

    def set_cds(self, *, name: str, start: int, end: int) -> None:
        """Set the CDS name and half-open coordinates."""
        self._cds_name.setText(name)
        self._start.setValue(start)
        self._end.setValue(end)

    def cds_name(self) -> str:
        """Return the CDS name (falling back to ``"target"``)."""
        return self._cds_name.text().strip() or "target"

    def start(self) -> int:
        """Return the CDS start coordinate."""
        return self._start.value()

    def end(self) -> int:
        """Return the CDS end coordinate (exclusive)."""
        return self._end.value()

    def set_topology(self, topology: str) -> None:
        """Select the plasmid topology (``"circular"`` or ``"linear"``)."""
        index = self._topology.findData(topology)
        if index >= 0:
            self._topology.setCurrentIndex(index)

    def topology(self) -> str:
        """Return the selected topology."""
        return str(self._topology.currentData())

    def validation_errors(self) -> list[str]:
        """Return the list of validation problems with the entered CDS bounds."""
        if self._sequence_length <= 0:
            return ["Enter a base sequence on step 1 first."]
        if self.start() >= self.end():
            return [f"CDS start ({self.start()}) must be smaller than CDS end ({self.end()})."]
        if self.end() > self._sequence_length:
            return [f"CDS end ({self.end()}) must not exceed the sequence length ({self._sequence_length})."]
        return []

    def is_valid(self) -> bool:
        """Return ``True`` when the half-open CDS lies inside the sequence."""
        return not self.validation_errors()

    def summary(self) -> str:
        """Return a one-line summary for the review page."""
        return f"{self.cds_name()} {self.start()}-{self.end()} ({self.topology()})"


class MutationsStep(WizardStep):
    """Collects the target variants: a graphical residue selector plus a manual target table."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the mutations step with the graphical selector and the target table."""
        super().__init__(parent)
        from PySide6.QtWidgets import QScrollArea

        from primut.gui.pages.target_table import TargetTableWidget
        from primut.gui.widgets import SequenceView

        layout = QVBoxLayout(self)
        self._selector_label = QLabel("Click a residue in the target protein to add a mutation", self)
        layout.addWidget(self._selector_label)
        self._selector_scroll = QScrollArea(self)
        self._selector_scroll.setWidgetResizable(True)
        self._selector_scroll.setMinimumHeight(140)
        self._selector = SequenceView(self._selector_scroll)
        self._selector.setAccessibleName("Mutation selector")
        self._selector.mutation_selected.connect(self._on_selector_mutation)
        self._selector_scroll.setWidget(self._selector)
        layout.addWidget(self._selector_scroll, stretch=1)
        self.target_table = TargetTableWidget(self)
        layout.addWidget(self.target_table, stretch=1)

    def set_cds_sequence(self, sequence: str, table: int = 11) -> None:
        """Translate the target CDS DNA and show it in the graphical residue selector."""
        from primut.core.sequence import translate_dna_to_protein

        dna = sequence.strip().upper()
        try:
            protein = translate_dna_to_protein(dna, table) if dna else ""
        except ValueError:
            protein = ""
        self._selector.set_sequence(protein.rstrip("*"), True)
        self._selector_scroll.setVisible(bool(protein))

    def set_residue_scheme(self, scheme: str) -> None:
        """Apply the configured residue colour scheme to the selector."""
        self._selector.set_scheme(scheme)

    def _on_selector_mutation(self, mutation: str) -> None:
        """Append a picked mutation to the target list (the last variant line, or a new line)."""
        lines = [line for line in self.target_table.text().splitlines() if line.strip()]
        if lines:
            if mutation not in lines[-1]:
                lines[-1] = f"{lines[-1].strip()}, {mutation}"
        else:
            lines = [mutation]
        self.target_table.set_text("\n".join(lines))

    def set_mutations(self, text: str) -> None:
        """Set the mutation text."""
        self.target_table.set_text(text)

    def targets(self) -> list[TargetVariant]:
        """Return the parsed target variants (empty when the text is invalid)."""
        return self.target_table.targets()

    def validation_errors(self) -> list[str]:
        """Return parse/validation error messages (empty when valid)."""
        return self.target_table.validation_errors()

    def mutations(self) -> list[str]:
        """Return the flattened mutation strings of all targets."""
        return [mutation for target in self.targets() for mutation in target.mutations]

    def is_valid(self) -> bool:
        """Return ``True`` when every non-blank line parses into targets."""
        return self.target_table.is_valid()

    def summary(self) -> str:
        """Return a one-line summary for the review page."""
        return f"{len(self.targets())} target(s)"


class ReviewStep(WizardStep):
    """Shows the collected choices, graph preview, and re-planning controls."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the review step with the shared review widget."""
        super().__init__(parent)
        from primut.gui.pages.review_widget import ReviewWidget

        self._review = ReviewWidget(self)
        self._label = QLabel(self)
        layout = QVBoxLayout(self)
        layout.addWidget(self._label)
        layout.addWidget(self._review, stretch=1)

    @property
    def review(self) -> ReviewWidget:
        """Return the embedded review widget."""
        return self._review

    def set_lines(self, lines: list[str]) -> None:
        """Set the plain-text summary lines (kept for compatibility)."""
        self._label.setText(" · ".join(lines))

    def text(self) -> str:
        """Return the shown summary text."""
        return self._label.text()

    def is_valid(self) -> bool:
        """The review step is always valid (saving validates the targets)."""
        return True

    def summary(self) -> str:
        """Return the summary text."""
        return self.text()
