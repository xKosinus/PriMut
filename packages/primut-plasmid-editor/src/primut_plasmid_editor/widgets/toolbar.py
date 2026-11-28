"""
The editor toolbar.

A ``QToolBar`` with Open, Save, Undo, and Redo actions. Undo/Redo are enabled
or disabled by the caller via :meth:`set_undo_state`.
"""

from __future__ import annotations

from PySide6.QtCore import Signal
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

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the toolbar with its four actions wired to signals."""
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

    def set_undo_state(self, can_undo: bool, can_redo: bool) -> None:
        """Enable/disable the Undo and Redo actions to match the history."""
        self.undo_action.setEnabled(can_undo)
        self.redo_action.setEnabled(can_redo)
