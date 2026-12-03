"""
The annotation creation dialogs: features, primers, and CDS features.

Each dialog exposes :meth:`~_AnnotationDialog.set_values` to pre-fill its form
and :meth:`~_AnnotationDialog.annotation` to build the corresponding
annotation model. Building goes through the model constructors, so invalid
input raises ``ValueError`` instead of producing a malformed annotation. The
dialogs never call ``exec()`` themselves, which keeps them headless-testable.
"""

from __future__ import annotations

from typing import TypedDict

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QLineEdit,
    QPlainTextEdit,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from primut_plasmid_editor.model.annotations import (
    Annotation,
    CDSAnnotation,
    PrimerAnnotation,
    Segment,
)

_STRANDS: tuple[int, int] = (1, -1)


class _CommonFields(TypedDict):
    """The keyword fields shared by every annotation constructor."""

    name: str
    segments: list[Segment]
    strand: int
    color: str | None
    notes: str


class _AnnotationDialog(QDialog):
    """Base dialog with the fields shared by every annotation type."""

    def __init__(self, title: str, parent: QWidget | None = None) -> None:
        """Create the dialog with the common name/coordinates/strand fields."""
        super().__init__(parent)
        self.setWindowTitle(title)
        self._name = QLineEdit(self)
        self._start = QSpinBox(self)
        self._start.setRange(0, 2**31 - 1)
        self._start.setPrefix("")
        self._end = QSpinBox(self)
        self._end.setRange(0, 2**31 - 1)
        self._strand = QComboBox(self)
        self._strand.addItem("+", 1)
        self._strand.addItem("-", -1)
        self._color = QLineEdit(self)
        self._color.setPlaceholderText("#rrggbb (optional)")
        self._notes = QPlainTextEdit(self)

        form = QFormLayout()
        form.addRow("Name", self._name)
        form.addRow("Start", self._start)
        form.addRow("End", self._end)
        form.addRow("Strand", self._strand)
        form.addRow("Color", self._color)
        form.addRow("Notes", self._notes)
        self._form = form

        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel,
            Qt.Orientation.Horizontal,
            self,
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)

        layout = QVBoxLayout(self)
        layout.addLayout(form)
        layout.addWidget(buttons)

    def set_values(
        self,
        *,
        name: str = "",
        start: int = 0,
        end: int = 0,
        strand: int = 1,
        color: str | None = None,
        notes: str = "",
    ) -> None:
        """Pre-fill the common fields of the form."""
        self._name.setText(name)
        self._start.setValue(start)
        self._end.setValue(end)
        self._strand.setCurrentIndex(max(0, _STRANDS.index(strand) if strand in _STRANDS else 0))
        self._color.setText(color or "")
        self._notes.setPlainText(notes)

    # --------------------------------------------------------------- helpers

    def _common_fields(self) -> _CommonFields:
        """Return the common annotation field values as keyword arguments."""
        color = self._color.text().strip() or None
        return _CommonFields(
            name=self._name.text().strip(),
            segments=[Segment(self._start.value(), self._end.value())],
            strand=int(self._strand.currentData()),
            color=color,
            notes=self._notes.toPlainText(),
        )

    def _annotation_id(self, annotation_id: str | None) -> str:
        """Return ``annotation_id`` or a deterministic id derived from the name."""
        if annotation_id is not None:
            return annotation_id
        stem = self._name.text().strip().lower().replace(" ", "-") or "annotation"
        return f"{stem}-{self._start.value()}-{self._end.value()}"


class FeatureDialog(_AnnotationDialog):
    """Dialog for creating a generic feature annotation."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the feature dialog."""
        super().__init__("Add Feature", parent)

    def annotation(self, annotation_id: str | None = None) -> Annotation:
        """
        Return the feature annotation built from the form.

        ``annotation_id`` overrides the id derived from the name and
        coordinates; it must be unique in the target document.
        """
        return Annotation(id=self._annotation_id(annotation_id), kind="feature", **self._common_fields())


class PrimerDialog(_AnnotationDialog):
    """Dialog for creating a primer annotation."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the primer dialog with an extra sequence field."""
        super().__init__("Add Primer", parent)
        self._sequence = QLineEdit(self)
        self._sequence.setPlaceholderText("binding sequence (A/C/G/T)")
        self._form.insertRow(1, "Sequence", self._sequence)

    def set_values(  # type: ignore[override]
        self,
        *,
        name: str = "",
        sequence: str = "",
        start: int = 0,
        end: int = 0,
        strand: int = 1,
        color: str | None = None,
        notes: str = "",
        tm: float | None = None,
    ) -> None:
        """Pre-fill the form, including the primer sequence."""
        super().set_values(name=name, start=start, end=end, strand=strand, color=color, notes=notes)
        self._sequence.setText(sequence)
        self._tm = tm

    def annotation(self, annotation_id: str | None = None) -> PrimerAnnotation:
        """Return the primer annotation built from the form."""
        return PrimerAnnotation(
            id=self._annotation_id(annotation_id),
            kind="primer",
            sequence=self._sequence.text().strip(),
            binding_site=Segment(self._start.value(), self._end.value()),
            tm=getattr(self, "_tm", None),
            **self._common_fields(),
        )


class CDSDialog(_AnnotationDialog):
    """Dialog for creating a CDS annotation."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the CDS dialog with an extra frame field."""
        super().__init__("Add CDS", parent)
        self._frame = QSpinBox(self)
        self._frame.setRange(0, 2)
        self._protein = QLineEdit(self)
        self._protein.setPlaceholderText("optional protein")
        self._form.insertRow(1, "Frame", self._frame)
        self._form.insertRow(2, "Protein", self._protein)

    def set_values(  # type: ignore[override]
        self,
        *,
        name: str = "",
        start: int = 0,
        end: int = 0,
        strand: int = 1,
        frame: int = 0,
        protein: str = "",
        color: str | None = None,
        notes: str = "",
    ) -> None:
        """Pre-fill the form, including the reading frame and protein."""
        super().set_values(name=name, start=start, end=end, strand=strand, color=color, notes=notes)
        self._frame.setValue(frame)
        self._protein.setText(protein)

    def annotation(self, annotation_id: str | None = None) -> CDSAnnotation:
        """Return the CDS annotation built from the form."""
        return CDSAnnotation(
            id=self._annotation_id(annotation_id),
            kind="cds",
            frame=self._frame.value(),
            protein=self._protein.text().strip(),
            **self._common_fields(),
        )
