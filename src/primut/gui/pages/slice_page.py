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
    QSlider,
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
        grid.setVerticalSpacing(round(10 * s))
        grid.addWidget(QLabel("Overlap range:"), 0, 0)
        self._overlap_edit = QLineEdit("15-25")
        self._overlap_edit.setFixedWidth(round(110 * s))
        grid.addWidget(self._overlap_edit, 0, 1)
        self._circular_check = QCheckBox("Circular assembly")
        self._circular_check.setChecked(True)
        grid.addWidget(self._circular_check, 0, 2)

        # Melting-temperature range as two horizontal sliders (min / max), each
        # with a live value label. Tm is bounded to a biologically sensible 40–80 °C.
        self._tm_min_label = QLabel("55 °C")
        self._tm_max_label = QLabel("65 °C")
        self._tm_min_label.setStyleSheet(f"color: {palette.fg};")
        self._tm_max_label.setStyleSheet(f"color: {palette.fg};")

        grid.addWidget(QLabel("Min Tm:"), 1, 0)
        self._tm_min_slider = QSlider(Qt.Orientation.Horizontal)
        self._tm_min_slider.setRange(40, 80)
        self._tm_min_slider.setValue(55)
        self._tm_min_slider.setTickPosition(QSlider.TickPosition.TicksBelow)
        self._tm_min_slider.setTickInterval(5)
        self._tm_min_slider.valueChanged.connect(self._on_tm_changed)
        grid.addWidget(self._tm_min_slider, 1, 1, 1, 2)
        grid.addWidget(self._tm_min_label, 1, 3)

        grid.addWidget(QLabel("Max Tm:"), 2, 0)
        self._tm_max_slider = QSlider(Qt.Orientation.Horizontal)
        self._tm_max_slider.setRange(40, 80)
        self._tm_max_slider.setValue(65)
        self._tm_max_slider.setTickPosition(QSlider.TickPosition.TicksBelow)
        self._tm_max_slider.setTickInterval(5)
        self._tm_max_slider.valueChanged.connect(self._on_tm_changed)
        grid.addWidget(self._tm_max_slider, 2, 1, 1, 2)
        grid.addWidget(self._tm_max_label, 2, 3)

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
            overlap = (overlap_parts[0], overlap_parts[1])
            tm = (self._tm_min_slider.value(), self._tm_max_slider.value())
            designer = SLiCEPrimerDesigner(overlap_length_range=overlap, overlap_tm_range=tm)
            fragment = SLiCEFragment("fragment", 0, len(seq), seq)
            primers = designer.design_primers([fragment], circular=self._circular_check.isChecked())
            lines = [f"{p.name}: {p.sequence}  (Tm {p.tm:.1f}, len {p.length})" for p in primers]
            self._results.set_content("\n".join(lines) if lines else "No primers designed.")
        except Exception as exc:
            self._results.set_content(f"Error: {exc}")

    def _on_tm_changed(self, _value: int) -> None:
        """
        Keep the Min/Max Tm value labels in sync with the sliders.

        The min value is clamped to the max (and vice-versa) so the range is
        never inverted, and both labels update to show the current °C.

        :param _value: the slider value that changed (unused; both labels refresh).
        """
        min_v = self._tm_min_slider.value()
        max_v = self._tm_max_slider.value()
        # Enforce a non-inverted range without triggering a feedback loop.
        if min_v > max_v:
            self._tm_max_slider.blockSignals(True)
            self._tm_max_slider.setValue(min_v)
            self._tm_max_slider.blockSignals(False)
            max_v = min_v
        self._tm_min_label.setText(f"{min_v} °C")
        self._tm_max_label.setText(f"{max_v} °C")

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
        """Clear all fields and reset the sliders to their defaults."""
        self._plasmid_box.set_content("")
        self._results.set_content("")
        self._overlap_edit.setText("15-25")
        self._circular_check.setChecked(True)
        # Reset sliders to defaults; block signals to avoid re-clamping churn.
        self._tm_min_slider.blockSignals(True)
        self._tm_max_slider.blockSignals(True)
        self._tm_min_slider.setValue(55)
        self._tm_max_slider.setValue(65)
        self._tm_min_slider.blockSignals(False)
        self._tm_max_slider.blockSignals(False)
        self._tm_min_label.setText("55 °C")
        self._tm_max_label.setText("65 °C")
