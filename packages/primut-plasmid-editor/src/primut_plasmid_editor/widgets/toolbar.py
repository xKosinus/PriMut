"""
The editor toolbar.

A ``QToolBar`` with file/edit actions (Open, Save, Undo, Redo) and annotation,
search, enzyme, ORF, and inspector actions. Undo/Redo are enabled or disabled
by the caller via :meth:`set_undo_state`; the rest emit a signal per action.
"""

from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtGui import QKeySequence
from PySide6.QtWidgets import QToolBar, QWidget


class EditorToolBar(QToolBar):
    """A toolbar carrying the editor's Open/Save/Undo/Redo actions."""

    openRequested = Signal()
    """Emitted when the Open action is triggered."""

    saveRequested = Signal()
    """Emitted when the Save action is triggered."""

    undoRequested = Signal()
    """Emitted when the Undo action is triggered."""

    redoRequested = Signal()
    """Emitted when the Redo action is triggered."""

    featureRequested = Signal()
    """Emitted when the Add Feature action is triggered."""

    primerRequested = Signal()
    """Emitted when the Add Primer action is triggered."""

    cdsRequested = Signal()
    """Emitted when the Add CDS action is triggered."""

    findRequested = Signal()
    """Emitted when the Find action is triggered."""

    enzymesRequested = Signal()
    """Emitted when the Enzymes action is triggered."""

    orfRequested = Signal()
    """Emitted when the ORFs action is triggered."""

    inspectorRequested = Signal()
    """Emitted when the Inspector toggle is triggered."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the toolbar with all actions wired to signals."""
        super().__init__(parent)
        self.setMovable(False)
        self.setFloatable(False)
        self.setObjectName("editorToolbar")

        self.open_action = self.addAction("Open")
        self.open_action.triggered.connect(self.openRequested)

        self.save_action = self.addAction("Save")
        self.save_action.triggered.connect(self.saveRequested)

        self.addSeparator()

        self.undo_action = self.addAction("Undo")
        self.undo_action.triggered.connect(self.undoRequested)
        self.undo_action.setEnabled(False)

        self.redo_action = self.addAction("Redo")
        self.redo_action.triggered.connect(self.redoRequested)
        self.redo_action.setEnabled(False)

        self.addSeparator()

        self.feature_action = self.addAction("Feature")
        self.feature_action.setShortcut(QKeySequence("Ctrl+Shift+F"))
        self.feature_action.triggered.connect(self.featureRequested)

        self.primer_action = self.addAction("Primer")
        self.primer_action.setShortcut(QKeySequence("Ctrl+Shift+P"))
        self.primer_action.triggered.connect(self.primerRequested)

        self.cds_action = self.addAction("CDS")
        self.cds_action.setShortcut(QKeySequence("Ctrl+Shift+C"))
        self.cds_action.triggered.connect(self.cdsRequested)

        self.addSeparator()

        self.find_action = self.addAction("Find")
        self.find_action.setShortcut(QKeySequence.StandardKey.Find)
        self.find_action.triggered.connect(self.findRequested)

        self.enzymes_action = self.addAction("Enzymes")
        self.enzymes_action.triggered.connect(self.enzymesRequested)

        self.orf_action = self.addAction("ORFs")
        self.orf_action.triggered.connect(self.orfRequested)

        self.inspector_action = self.addAction("Inspector")
        self.inspector_action.setCheckable(True)
        self.inspector_action.setChecked(True)
        self.inspector_action.triggered.connect(self.inspectorRequested)

    def set_undo_state(self, can_undo: bool, can_redo: bool) -> None:
        """Enable/disable the Undo and Redo actions to match the history."""
        self.undo_action.setEnabled(can_undo)
        self.redo_action.setEnabled(can_redo)
