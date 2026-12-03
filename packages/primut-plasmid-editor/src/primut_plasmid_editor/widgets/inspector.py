"""
The annotation inspector panel.

A read-mostly side panel that shows the selected annotation's name, kind,
coordinates, strand, and notes. Notes are editable and reported through
:attr:`InspectorPanel.noteChanged`; the Edit button reports a request through
:attr:`InspectorPanel.editRequested`. The panel never mutates a document
itself — the host routes edits through the editor's undo stack.
"""

from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QFormLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from primut_plasmid_editor.model.annotations import Annotation, CDSAnnotation, Segment


def _format_segments(segments: list[Segment]) -> str:
    """Return a human-readable coordinate list such as ``3-5, 10-12``."""
    return ", ".join(f"{segment.start}-{segment.end}" for segment in segments)


class InspectorPanel(QWidget):
    """A side panel that inspects the selected annotation."""

    editRequested = Signal(object)
    """Emitted with the current :class:`Annotation` when Edit is clicked."""

    noteChanged = Signal(str)
    """Emitted with the new note text when the notes field is edited."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the inspector with all fields disabled until an annotation is set."""
        super().__init__(parent)
        self._annotation: Annotation | None = None
        self._syncing = False

        self._name = QLineEdit(self)
        self._name.setReadOnly(True)
        self._kind = QLabel(self)
        self._coords = QLabel(self)
        self._strand = QLabel(self)
        self._protein = QLabel(self)
        self._notes = QPlainTextEdit(self)
        self._edit = QPushButton("Edit", self)

        form = QFormLayout()
        form.addRow("Name", self._name)
        form.addRow("Kind", self._kind)
        form.addRow("Coordinates", self._coords)
        form.addRow("Strand", self._strand)
        form.addRow("Protein", self._protein)
        form.addRow("Notes", self._notes)

        layout = QVBoxLayout(self)
        layout.addLayout(form)
        layout.addWidget(self._edit)
        layout.addStretch(1)

        self._notes.textChanged.connect(self._on_notes_changed)
        self._edit.clicked.connect(self.request_edit)
        self.set_annotation(None)

    # ------------------------------------------------------------- readback

    @property
    def current_annotation(self) -> Annotation | None:
        """Return the annotation currently shown, if any."""
        return self._annotation

    def name_text(self) -> str:
        """Return the name shown in the panel."""
        return self._name.text()

    def notes_text(self) -> str:
        """Return the notes shown in the panel."""
        return self._notes.toPlainText()

    def protein_text(self) -> str:
        """Return the protein shown for a CDS annotation (empty otherwise)."""
        return self._protein.text()

    # --------------------------------------------------------------- update

    def set_annotation(self, annotation: Annotation | None) -> None:
        """Show ``annotation``, or clear every field when it is ``None``."""
        self._syncing = True
        try:
            self._annotation = annotation
            if annotation is None:
                self._name.setText("")
                for label in (self._kind, self._coords, self._strand, self._protein):
                    label.setText("")
                self._notes.setPlainText("")
                self._notes.setEnabled(False)
                self._edit.setEnabled(False)
                return
            self._name.setText(annotation.name)
            self._kind.setText(annotation.kind)
            self._coords.setText(_format_segments(annotation.segments))
            self._strand.setText("+" if annotation.strand == 1 else "-")
            self._protein.setText(annotation.protein if isinstance(annotation, CDSAnnotation) else "")
            self._notes.setPlainText(annotation.notes)
            self._notes.setEnabled(True)
            self._edit.setEnabled(True)
        finally:
            self._syncing = False

    def set_notes(self, notes: str) -> None:
        """Replace the notes text as if the user typed it (emits ``noteChanged``)."""
        self._syncing = True
        try:
            self._notes.setPlainText(notes)
        finally:
            self._syncing = False
        if self._annotation is not None:
            self.noteChanged.emit(notes)

    def request_edit(self) -> None:
        """Emit ``editRequested`` with the current annotation (no-op when empty)."""
        if self._annotation is not None:
            self.editRequested.emit(self._annotation)

    # ------------------------------------------------------------- internals

    def _on_notes_changed(self) -> None:
        """Relay user edits of the notes field without echoing programmatic fills."""
        if not self._syncing and self._annotation is not None:
            self.noteChanged.emit(self._notes.toPlainText())
