"""
The enzyme selection dialog.

A ``QDialog`` that shows a checklist of the curated common restriction enzymes
with OK/Cancel buttons. The host reads the selected names via
:meth:`EnzymeDialog.selected_enzymes` and pre-seeds a selection with
:meth:`EnzymeDialog.set_selected`.
"""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QCheckBox, QDialog, QDialogButtonBox, QVBoxLayout, QWidget

from primut_plasmid_editor.model.enzymes import available_enzymes


class EnzymeDialog(QDialog):
    """A checklist dialog for selecting which restriction enzymes to show."""

    accepted = Signal()
    """Emitted when the user clicks OK."""

    rejected = Signal()
    """Emitted when the user clicks Cancel or closes the dialog."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the dialog with one checkbox per curated enzyme."""
        super().__init__(parent)
        self.setWindowTitle("Restriction Enzymes")
        self._checks: dict[str, QCheckBox] = {}

        layout = QVBoxLayout(self)
        for name in available_enzymes():
            check = QCheckBox(name, self)
            layout.addWidget(check)
            self._checks[name] = check

        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel,
            Qt.Orientation.Horizontal,
            self,
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def selected_enzymes(self) -> list[str]:
        """Return the names of the checked enzymes, in curated order."""
        return [name for name in available_enzymes() if self._checks[name].isChecked()]

    def set_selected(self, names: list[str]) -> None:
        """Check exactly the enzymes in ``names`` (unknown names are ignored)."""
        for name, check in self._checks.items():
            check.setChecked(name in names)
