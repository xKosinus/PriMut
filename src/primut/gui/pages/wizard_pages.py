"""
Step widgets for the New Plan wizard.

Each step exposes ``is_valid()`` and ``summary()`` so the wizard can gate its
Next/Finish buttons and build a review page. Steps hold only UI state; the
wizard persists everything on Finish.
"""

from __future__ import annotations

from PySide6.QtWidgets import (
    QComboBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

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
    """Return ``text`` upper-cased with whitespace removed."""
    return "".join(text.split()).upper()


def _is_dna(text: str) -> bool:
    """Return ``True`` when ``text`` is a non-empty DNA sequence."""
    return bool(text) and set(text) <= _DNA_BASES


class BaseSequenceStep(WizardStep):
    """Collects the plan name, plasmid name, and base sequence."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the base-sequence step."""
        super().__init__(parent)
        self._plasmid_name = QLineEdit(self)
        self._plasmid_name.setPlaceholderText("e.g. pET28a-GFP")
        self._sequence = QPlainTextEdit(self)
        self._sequence.setPlaceholderText("Paste the wild-type DNA sequence")
        self._sequence.setMinimumHeight(140)

        form = QFormLayout(self)
        form.addRow("Plasmid name", self._plasmid_name)
        form.addRow(QLabel("Base sequence"))
        layout = QVBoxLayout(self)
        layout.addLayout(form)
        layout.addWidget(self._sequence)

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

    def is_valid(self) -> bool:
        """Return ``True`` when the sequence is non-empty and valid DNA."""
        return _is_dna(self.sequence())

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

        form = QFormLayout(self)
        form.addRow("Target CDS name", self._cds_name)
        form.addRow("CDS start", self._start)
        form.addRow("CDS end", self._end)
        form.addRow("Topology", self._topology)
        layout = QVBoxLayout(self)
        layout.addLayout(form)

        self._sequence_length = 0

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

    def is_valid(self) -> bool:
        """Return ``True`` when the half-open CDS lies inside the sequence."""
        return self._sequence_length > 0 and 0 <= self.start() < self.end() <= self._sequence_length

    def summary(self) -> str:
        """Return a one-line summary for the review page."""
        return f"{self.cds_name()} {self.start()}-{self.end()} ({self.topology()})"


class MutationsStep(WizardStep):
    """Collects the desired mutations (optional at draft time)."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the mutations step."""
        super().__init__(parent)
        self._mutations = QPlainTextEdit(self)
        self._mutations.setPlaceholderText("One mutation per line, e.g. N123G")
        self._mutations.setMinimumHeight(120)
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("Target mutations (optional for a draft)"))
        layout.addWidget(self._mutations)

    def set_mutations(self, text: str) -> None:
        """Set the mutation text."""
        self._mutations.setPlainText(text)

    def mutations(self) -> list[str]:
        """Return the mutation lines, trimmed and without blanks."""
        return [line.strip() for line in self._mutations.toPlainText().splitlines() if line.strip()]

    def is_valid(self) -> bool:
        """Mutations are optional, so this step is always valid."""
        return True

    def summary(self) -> str:
        """Return a one-line summary for the review page."""
        return f"{len(self.mutations())} mutation(s)"


class ReviewStep(WizardStep):
    """Shows the collected choices before saving."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the review step with an empty label."""
        super().__init__(parent)
        self._label = QLabel(self)
        self._label.setWordWrap(True)
        layout = QVBoxLayout(self)
        layout.addWidget(self._label)

    def set_lines(self, lines: list[str]) -> None:
        """Set the summary lines shown on the page."""
        self._label.setText("\n".join(lines))

    def text(self) -> str:
        """Return the shown summary text."""
        return self._label.text()

    def is_valid(self) -> bool:
        """The review step is always valid."""
        return True

    def summary(self) -> str:
        """Return the summary text."""
        return self.text()
