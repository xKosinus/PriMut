"""
The find bar.

A horizontal bar with a query field, previous/next buttons, and a match
counter. The host pushes matches via :meth:`FindBar.set_matches`; stepping
selects them cyclically and reports the chosen match through
:attr:`FindBar.matchSelected`.
"""

from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import QHBoxLayout, QLabel, QLineEdit, QPushButton, QWidget

from primut_plasmid_editor.model.search import SearchMatch


class FindBar(QWidget):
    """A search bar that steps through a list of matches."""

    queryChanged = Signal(str)
    """Emitted with the query text whenever the user edits it."""

    matchSelected = Signal(object)
    """Emitted with the :class:`SearchMatch` selected by Next/Previous."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the find bar with an empty query and no matches."""
        super().__init__(parent)
        self._matches: list[SearchMatch] = []
        self._index = -1

        self._query = QLineEdit(self)
        self._query.setPlaceholderText("Find sequence or annotation")
        self._previous = QPushButton("Previous", self)
        self._next = QPushButton("Next", self)
        self._count = QLabel("0 matches", self)

        layout = QHBoxLayout(self)
        layout.setContentsMargins(4, 2, 4, 2)
        layout.addWidget(self._query, stretch=1)
        layout.addWidget(self._count)
        layout.addWidget(self._previous)
        layout.addWidget(self._next)

        self._query.textChanged.connect(self.queryChanged)
        self._previous.clicked.connect(self.previous_match)
        self._next.clicked.connect(self.next_match)
        self._update_buttons()

    # ------------------------------------------------------------- readback

    @property
    def match_count(self) -> int:
        """Return the number of matches currently loaded."""
        return len(self._matches)

    def match_text(self) -> str:
        """Return the query text."""
        return self._query.text()

    def count_text(self) -> str:
        """Return the match counter label text."""
        return self._count.text()

    # --------------------------------------------------------------- update

    def set_query(self, query: str) -> None:
        """Set the query field and emit ``queryChanged``."""
        self._query.setText(query)

    def set_matches(self, matches: list[SearchMatch]) -> None:
        """Replace the loaded matches and reset the current index."""
        self._matches = list(matches)
        self._index = -1
        self._count.setText(f"{len(self._matches)} match{'es' if len(self._matches) != 1 else ''}")
        self._update_buttons()

    def next_match(self) -> None:
        """Select the next match cyclically (no-op when there are none)."""
        if not self._matches:
            return
        self._index = (self._index + 1) % len(self._matches)
        self.matchSelected.emit(self._matches[self._index])

    def previous_match(self) -> None:
        """Select the previous match cyclically (no-op when there are none)."""
        if not self._matches:
            return
        self._index = (self._index - 1) % len(self._matches)
        self.matchSelected.emit(self._matches[self._index])

    def clear(self) -> None:
        """Clear the query and the matches."""
        self._query.clear()
        self.set_matches([])

    # ------------------------------------------------------------- internals

    def _update_buttons(self) -> None:
        """Enable the step buttons only when at least one match is loaded."""
        enabled = bool(self._matches)
        self._next.setEnabled(enabled)
        self._previous.setEnabled(enabled)
