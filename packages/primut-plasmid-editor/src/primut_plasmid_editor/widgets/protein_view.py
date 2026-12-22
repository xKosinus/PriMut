"""
Read-only protein view of the document's CDS annotations.

A plain text panel showing the translated protein sequence of each CDS
annotation (the target CDS first, then the others in document order), with a
small FASTA-style header per CDS (name, coordinates, strand). No editing.
"""

from __future__ import annotations

from PySide6.QtWidgets import QLabel, QPlainTextEdit, QVBoxLayout, QWidget

from primut_plasmid_editor.model.annotations import CDSAnnotation
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.translation import translate_frame


def translate_cds(document: PlasmidDocument, annotation: CDSAnnotation) -> str:
    """Return the amino-acid translation of a CDS annotation (stop codon kept as ``*``)."""
    start, end = annotation.start, annotation.end
    if start < 0 or end > len(document.sequence) or end <= start:
        return ""
    dna = document.sequence[start:end]
    if annotation.strand == -1:
        from Bio.Seq import Seq

        dna = str(Seq(dna).reverse_complement())
    return translate_frame(dna, annotation.frame)


class ProteinView(QWidget):
    """Shows the translated protein sequence(s) of the document's CDS annotations."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create an empty protein view."""
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self._header = QLabel("Protein view (translated CDS)", self)
        layout.addWidget(self._header)
        self._edit = QPlainTextEdit(self)
        self._edit.setReadOnly(True)
        self._edit.setLineWrapMode(QPlainTextEdit.LineWrapMode.WidgetWidth)
        layout.addWidget(self._edit)

    @property
    def text(self) -> str:
        """Return the shown protein text (FASTA-style blocks)."""
        return self._edit.toPlainText()

    def set_document(self, document: PlasmidDocument | None) -> None:
        """Populate the view from the document's CDS annotations (target CDS first)."""
        if document is None:
            self._edit.setPlainText("No plasmid loaded.")
            return
        cds_list = list(document.cds_annotations)
        if not cds_list:
            self._edit.setPlainText("No CDS annotation in this plasmid. Add a CDS to see its protein.")
            return
        target = document.target_cds
        ordered = ([target] if target is not None else []) + [a for a in cds_list if a is not target]
        blocks: list[str] = []
        for annotation in ordered:
            header = f">{annotation.name} ({annotation.start}..{annotation.end}, strand {annotation.strand:+d})"
            protein = translate_cds(document, annotation) or "(no translation)"
            blocks.append(f"{header}\n{protein}")
        self._edit.setPlainText("\n\n".join(blocks))
