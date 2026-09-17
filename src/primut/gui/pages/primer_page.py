"""Primer List page: display designed primer sets with GC-status indicators (Qt)."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QHBoxLayout, QLabel, QPushButton, QWidget

from primut.gui.widgets import PlaceholderTextEdit, ScrollableFrame

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class PrimerPage(ScrollableFrame):
    """List the designed primer sets with GC-content status."""

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """
        Create the primer page.

        :param parent: the parent container (unused; kept for API symmetry).
        :param app: the main application.
        """
        super().__init__(parent)
        del parent
        self._app = app
        layout = self.layout()
        palette = app.active_palette

        heading = QLabel("Primer List")
        heading.setProperty("role", "heading")
        heading.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(heading, alignment=Qt.AlignmentFlag.AlignLeft)

        controls = QWidget()
        ctrl = QHBoxLayout(controls)
        ctrl.setContentsMargins(0, 0, 0, 0)
        refresh = QPushButton("Refresh")
        refresh.clicked.connect(self._refresh)
        copy = QPushButton("Copy Selection")
        copy.clicked.connect(self._copy)
        save = QPushButton("Save Changes")
        save.clicked.connect(self._save)
        ctrl.addWidget(refresh)
        ctrl.addWidget(copy)
        ctrl.addWidget(save)
        ctrl.addStretch(1)
        layout.addWidget(controls)

        self._list = PlaceholderTextEdit(placeholder="No primer sets yet.")
        layout.addWidget(self._list)

        self._refresh()

    def _refresh(self) -> None:
        """Rebuild the primer list from the last design (or placeholder)."""
        from primut.io.primer_io import PRIMER_JSON_FILENAME

        out_dir = self._app._output_dir()
        primer_path = Path(out_dir or ".") / PRIMER_JSON_FILENAME
        if not primer_path.exists():
            self._list.set_content("No primer sets yet. Run the workflow on the User Input page.")
            return
        from primut.io.primer_io import primer_sets_from_json

        primer_sets = primer_sets_from_json(primer_path)
        lines = [
            f"{'Set':20} {'Fwd Tm':>7} {'Rev Tm':>7} {'ΔTm':>6}  Fwd GC  Rev GC",
            "-" * 70,
        ]
        for ps in primer_sets:
            lines.append(
                f"{ps.set_id:20} {ps.forward_tm:7.1f} {ps.reverse_tm:7.1f} {ps.tm_difference:6.2f}  "
                f"{ps.forward_gc_content:5.1f}  {ps.reverse_gc_content:5.1f}"
            )
            lines.append(f"{'':20} Fwd: {ps.forward_primer}")
            lines.append(f"{'':20} Rev: {ps.reverse_primer}")
        self._list.set_content("\n".join(lines))

    def _copy(self) -> None:
        """Copy the displayed text to the clipboard."""
        from PySide6.QtWidgets import QApplication

        clipboard = QApplication.clipboard()
        if clipboard is not None:
            clipboard.setText(self._list.get_content())

    def _save(self) -> None:
        """No-op placeholder for saving primer edits."""
        return None
