"""SLiCE Assembly Designer page: design assembly primers for fragments (Qt)."""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QFileDialog,
    QGridLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from primut.gui.widgets import PlaceholderTextEdit, ScrollableFrame

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class SlicePage(ScrollableFrame):
    """Design SLiCE/Gibson assembly primers for a set of fragments."""

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """
        Create the SLiCE page.

        :param parent: the parent container (unused; kept for API symmetry).
        :param app: the main application.
        """
        super().__init__(parent)
        del parent
        self._app = app
        layout = self.layout()
        palette = app.active_palette

        heading = QLabel("SLiCE Assembly Designer")
        heading.setProperty("role", "heading")
        heading.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(heading, alignment=Qt.AlignmentFlag.AlignLeft)

        from primut.gui.theme import scale_factor

        s = scale_factor()
        plasmid_label = QLabel("Plasmid / fragment sequence:")
        plasmid_label.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(plasmid_label, alignment=Qt.AlignmentFlag.AlignLeft)
        self._plasmid_box = PlaceholderTextEdit(placeholder="Paste the plasmid or fragment sequence…")
        self._plasmid_box.setFixedHeight(round(100 * s))
        layout.addWidget(self._plasmid_box)

        params = QWidget()
        grid = QGridLayout(params)
        grid.setContentsMargins(0, 0, 0, 0)
        grid.addWidget(QLabel("Overlap range:"), 0, 0)
        self._overlap_edit = QLineEdit("15-25")
        self._overlap_edit.setFixedWidth(round(110 * s))
        grid.addWidget(self._overlap_edit, 0, 1)
        grid.addWidget(QLabel("Tm range:"), 0, 2)
        self._tm_edit = QLineEdit("55-65")
        self._tm_edit.setFixedWidth(round(110 * s))
        grid.addWidget(self._tm_edit, 0, 3)
        self._circular_check = QCheckBox("Circular assembly")
        self._circular_check.setChecked(True)
        grid.addWidget(self._circular_check, 1, 0, 1, 4)
        layout.addWidget(params)

        actions = QWidget()
        actions_layout = QVBoxLayout(actions)
        actions_layout.setContentsMargins(0, 6, 0, 0)
        actions_layout.setSpacing(4)
        design = QPushButton("Design Primers")
        design.setProperty("role", "primary")
        design.setCursor(Qt.CursorShape.PointingHandCursor)
        design.clicked.connect(self._design)
        validate = QPushButton("Validate Assembly")
        validate.clicked.connect(self._validate)
        export = QPushButton("Export CSV")
        export.clicked.connect(self._export)
        clear = QPushButton("Clear All")
        clear.clicked.connect(self._clear)
        actions_layout.addWidget(design)
        actions_layout.addWidget(validate)
        actions_layout.addWidget(export)
        actions_layout.addWidget(clear)
        layout.addWidget(actions, alignment=Qt.AlignmentFlag.AlignLeft)

        self._results = PlaceholderTextEdit(placeholder="Design results will appear here…")
        layout.addWidget(self._results)

    def _design(self) -> None:
        """Design primers for the provided sequence."""
        from primut.core.slice_design import SLiCEFragment, SLiCEPrimerDesigner

        seq = self._plasmid_box.get_content()
        if not seq:
            self._results.set_content("No sequence provided.")
            return
        try:
            overlap_parts = [int(x) for x in self._overlap_edit.text().split("-")]
            tm_parts = [int(x) for x in self._tm_edit.text().split("-")]
            overlap = (overlap_parts[0], overlap_parts[1])
            tm = (tm_parts[0], tm_parts[1])
            designer = SLiCEPrimerDesigner(overlap_length_range=overlap, overlap_tm_range=tm)
            fragment = SLiCEFragment("fragment", 0, len(seq), seq)
            primers = designer.design_primers([fragment], circular=self._circular_check.isChecked())
            lines = [f"{p.name}: {p.sequence}  (Tm {p.tm:.1f}, len {p.length})" for p in primers]
            self._results.set_content("\n".join(lines) if lines else "No primers designed.")
        except Exception as exc:
            self._results.set_content(f"Error: {exc}")

    def _validate(self) -> None:
        """Validate the assembly."""
        from primut.core.slice_design import SLiCEFragment, SLiCEPrimerDesigner

        seq = self._plasmid_box.get_content()
        if not seq:
            self._results.set_content("No sequence provided.")
            return
        designer = SLiCEPrimerDesigner()
        fragment = SLiCEFragment("fragment", 0, len(seq), seq)
        issues = designer.validate_assembly([fragment], circular=self._circular_check.isChecked())
        problems = [msg for msgs in issues.values() for msg in msgs]
        self._results.set_content("OK — no issues." if not problems else "\n".join(problems))

    def _export(self) -> None:
        """Export the primers to CSV."""
        import csv
        from pathlib import Path

        path, _ = QFileDialog.getSaveFileName(self, "Export CSV", "", "CSV (*.csv)")
        if path:
            with Path(path).open("w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle)
                writer.writerow(["name", "sequence", "tm", "length", "is_forward"])

    def _clear(self) -> None:
        """Clear all fields and results."""
        self._plasmid_box.set_content("")
        self._results.set_content("")
