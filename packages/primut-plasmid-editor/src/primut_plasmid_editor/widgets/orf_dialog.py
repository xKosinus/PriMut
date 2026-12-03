"""
The open reading frame selection dialog.

A ``QDialog`` that lists the detected ORFs with a checkbox per ORF, plus
OK/Cancel buttons. The host reads the checked ORFs via
:meth:`ORFDialog.selected_orfs` and pre-seeds the selection with
:meth:`ORFDialog.set_selected`.
"""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QCheckBox, QDialog, QDialogButtonBox, QScrollArea, QVBoxLayout, QWidget

from primut_plasmid_editor.model.orfs import ORF


def _describe(orf: ORF) -> str:
    """Return a one-line description of ``orf`` for the checklist."""
    strand = "+" if orf.strand == 1 else "-"
    return f"{orf.start}-{orf.end}  {strand}  frame {orf.frame}  {len(orf.protein.rstrip('*'))} aa"


class ORFDialog(QDialog):
    """A checklist dialog for selecting which detected ORFs to annotate."""

    accepted = Signal()
    """Emitted when the user clicks OK."""

    rejected = Signal()
    """Emitted when the user clicks Cancel or closes the dialog."""

    def __init__(self, orf_list: list[ORF], parent: QWidget | None = None) -> None:
        """Create the dialog with one checkbox per ORF, all checked by default."""
        super().__init__(parent)
        self.setWindowTitle("Open Reading Frames")
        self._orfs: list[ORF] = list(orf_list)
        self._checks: list[QCheckBox] = []

        layout = QVBoxLayout(self)
        scroll = QScrollArea(self)
        scroll.setWidgetResizable(True)
        content = QWidget(scroll)
        content_layout = QVBoxLayout(content)
        for orf in self._orfs:
            check = QCheckBox(_describe(orf), content)
            check.setChecked(True)
            check.setToolTip(orf.protein)
            content_layout.addWidget(check)
            self._checks.append(check)
        scroll.setWidget(content)
        layout.addWidget(scroll)

        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel,
            Qt.Orientation.Horizontal,
            self,
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def selected_orfs(self) -> list[ORF]:
        """Return the checked ORFs, in detection order."""
        return [orf for orf, check in zip(self._orfs, self._checks, strict=True) if check.isChecked()]

    def set_selected(self, orfs: list[ORF]) -> None:
        """Check exactly the ORFs equal to items in ``orfs``."""
        wanted = set(orfs)
        for orf, check in zip(self._orfs, self._checks, strict=True):
            check.setChecked(orf in wanted)
