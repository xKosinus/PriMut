"""
Undo/redo support for the plasmid editor.

Phase 1 undo is snapshot-based: ``UndoStack`` stores ``(before, after)``
document pairs. A new edit clears the redo history, so the stack never
forks into multiple edit branches.
"""

from __future__ import annotations

from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.edits import EditCommand


class UndoStack:
    """
    A linear undo/redo history for documents.

    ``execute`` applies a command to the current document and records the
    transition. ``undo`` and ``redo`` move the cursor along the history; each
    returns the document now in effect. A new ``execute`` discards the redo
    tail.
    """

    def __init__(self, document: PlasmidDocument) -> None:
        """Create a stack whose current document is ``document``."""
        self._undo: list[tuple[PlasmidDocument, PlasmidDocument]] = []
        self._redo: list[tuple[PlasmidDocument, PlasmidDocument]] = []
        self._document = document

    @property
    def document(self) -> PlasmidDocument:
        """Return the document currently in effect."""
        return self._document

    @property
    def can_undo(self) -> bool:
        """Return ``True`` if there is an executed edit to undo."""
        return bool(self._undo)

    @property
    def can_redo(self) -> bool:
        """Return ``True`` if there is an undone edit to redo."""
        return bool(self._redo)

    def execute(self, command: EditCommand) -> PlasmidDocument:
        """
        Apply ``command`` to the current document and record the transition.

        Returns the new current document. Any redo history is discarded.
        """
        before = self._document
        after = command.apply(before)
        self._undo.append((before, after))
        self._redo.clear()
        self._document = after
        return after

    def undo(self) -> PlasmidDocument:
        """Undo the most recent edit and return the previous document."""
        if not self._undo:
            msg = "nothing to undo"
            raise RuntimeError(msg)
        before, _ = self._undo.pop()
        self._redo.append((before, self._document))
        self._document = before
        return before

    def redo(self) -> PlasmidDocument:
        """Redo the most recently undone edit and return the newer document."""
        if not self._redo:
            msg = "nothing to redo"
            raise RuntimeError(msg)
        _, after = self._redo.pop()
        self._undo.append((self._document, after))
        self._document = after
        return after

    def clear(self) -> None:
        """Discard all history, keeping the current document."""
        self._undo.clear()
        self._redo.clear()
