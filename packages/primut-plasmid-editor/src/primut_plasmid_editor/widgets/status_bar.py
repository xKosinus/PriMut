"""
The editor status bar.

A thin ``QLabel``-based strip that shows the latest status message, plus
document name, selection size, and read-only state.
"""

from __future__ import annotations

from PySide6.QtWidgets import QHBoxLayout, QLabel, QWidget


class StatusBar(QWidget):
    """A single-line status strip for the plasmid editor."""

    def __init__(self) -> None:
        """Create the status bar with an empty message."""
        super().__init__()
        layout = QHBoxLayout(self)
        layout.setContentsMargins(4, 2, 4, 2)
        layout.setSpacing(12)
        self._message = QLabel("")
        self._context = QLabel("")
        layout.addWidget(self._message, stretch=1)
        layout.addWidget(self._context)

    def set_message(self, message: str) -> None:
        """Set the status ``message`` (e.g. file open/save result)."""
        self._message.setText(message)

    def set_context(self, document_name: str, selection_length: int, read_only: bool) -> None:
        """Set the right-hand context: document name, selection size, and lock state."""
        parts = [document_name, f"{selection_length} bp selected"]
        if read_only:
            parts.append("read-only")
        self._context.setText("  |  ".join(parts))
