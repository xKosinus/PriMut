"""User Input page: DNA sequence, mutations, and workflow parameters (Qt)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QGridLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from primut.gui.widgets import PlaceholderTextEdit, ScrollableFrame

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class InputPage(ScrollableFrame):
    """
    User input page.

    Collects the WT DNA sequence, the target mutations (one variant per line,
    comma-separated), and the workflow parameters, then runs the complete
    primer + protocol workflow.
    """

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """
        Create the input page.

        :param parent: the parent container (unused; kept for API symmetry).
        :param app: the main application.
        """
        super().__init__(parent)
        del parent
        self._app = app
        self._status_label = QLabel("Ready.")
        self._status_label.setWordWrap(True)
        self._build()

    def _build(self) -> None:
        """Build the input widgets."""
        layout = self.layout()
        palette = self._app.active_palette

        title = QLabel("User Input")
        title.setProperty("role", "heading")
        title.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(title, alignment=Qt.AlignmentFlag.AlignLeft)

        from primut.gui.theme import scale_factor

        s = scale_factor()
        # WT DNA
        dna_label = QLabel("Wild-type DNA sequence (FASTA or raw sequence)")
        dna_label.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(dna_label, alignment=Qt.AlignmentFlag.AlignLeft)
        self._dna_box = PlaceholderTextEdit(placeholder=">wt\nATGCGT...")
        self._dna_box.setFixedHeight(round(150 * s))
        layout.addWidget(self._dna_box)

        # Mutations
        mut_label = QLabel("Target mutations (one variant per line, comma-separated within a variant)")
        mut_label.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(mut_label, alignment=Qt.AlignmentFlag.AlignLeft)
        self._mutations_box = PlaceholderTextEdit(placeholder="N123G,L58A\nK2N")
        self._mutations_box.setFixedHeight(round(120 * s))
        layout.addWidget(self._mutations_box)

        # Parameters
        params = QWidget()
        grid = QGridLayout(params)
        grid.setContentsMargins(0, 6, 0, 0)
        grid.setColumnStretch(1, 1)
        grid.setColumnStretch(3, 1)

        grid.addWidget(QLabel("Variant prefix"), 0, 0)
        self._prefix_edit = QLineEdit()
        self._prefix_edit.setPlaceholderText("e.g. 3FCR-4M-")
        grid.addWidget(self._prefix_edit, 0, 1)

        grid.addWidget(QLabel("Max mutations per step"), 1, 0)
        self._max_muts_spin = QSpinBox()
        self._max_muts_spin.setRange(1, 2)
        self._max_muts_spin.setValue(1)
        grid.addWidget(self._max_muts_spin, 1, 1)

        grid.addWidget(QLabel("Protocol mode"), 2, 0)
        self._mode_combo = QComboBox()
        self._mode_combo.addItems(["standard", "colony_based"])
        grid.addWidget(self._mode_combo, 2, 1)

        grid.addWidget(QLabel("Output directory"), 3, 0)
        self._output_edit = QLineEdit()
        self._output_edit.setPlaceholderText(".")
        grid.addWidget(self._output_edit, 3, 1)

        self._skip_databank_check = QCheckBox("Skip variant databank (build from WT)")
        grid.addWidget(self._skip_databank_check, 4, 0, 1, 2)
        layout.addWidget(params)

        # Actions
        actions = QWidget()
        actions_layout = QVBoxLayout(actions)
        actions_layout.setContentsMargins(0, 8, 0, 0)
        actions_layout.setSpacing(6)
        run_button = QPushButton("Run Complete Workflow")
        run_button.setProperty("role", "primary")
        run_button.setCursor(Qt.CursorShape.PointingHandCursor)
        run_button.clicked.connect(self._run_workflow)
        actions_layout.addWidget(run_button)
        undo_button = QPushButton("Undo last change")
        undo_button.setCursor(Qt.CursorShape.PointingHandCursor)
        undo_button.clicked.connect(self._undo_last)
        actions_layout.addWidget(undo_button)
        self._status_label.setStyleSheet(f"color: {palette.fg};")
        actions_layout.addWidget(self._status_label)
        layout.addWidget(actions)
        layout.addStretch(1)

    def _run_workflow(self) -> None:
        """Run the complete primer + protocol workflow (delegates to core)."""
        dna = self._dna_box.get_content()
        if not dna:
            self._status_label.setText("No DNA sequence provided.")
            return
        self._status_label.setText("Running workflow…")
        self.update()

        def _work() -> Any:
            from primut.core.build_order import BuildOrderPlanner
            from primut.core.primer_design import PrimerGenerator
            from primut.protocol import export_protocol

            generator = PrimerGenerator()
            lines = [line.strip() for line in self._mutations_box.get_content().splitlines() if line.strip()]
            variant_input = [[m.strip() for m in line.split(",") if m.strip()] for line in lines]
            all_mutations = [mut for v in variant_input for mut in v]
            primer_sets = generator.generate_primers(dna, all_mutations)
            planner = BuildOrderPlanner(
                variant_input=variant_input,
                max_mutations_per_step=self._max_muts_spin.value(),
                variant_prefix=self._prefix_edit.text().strip(),
                primer_sets=[ps.__dict__ for ps in primer_sets],
                skip_databank=self._skip_databank_check.isChecked(),
                mode=self._mode_combo.currentText(),
            )
            protocol = planner.plan()
            out_dir = self._output_edit.text().strip() or "."
            return export_protocol(protocol, out_dir, html=True, pdf=True, json=True)

        self._app._run_in_background(
            _work,
            lambda _r: self._status_label.setText("Workflow complete. See the output directory."),
            lambda exc: self._status_label.setText(f"Error: {exc}"),
        )

    def _undo_last(self) -> None:
        """Undo the last change (databank/WT undo)."""
        if self._app.undo_stack:
            self._app.undo_stack.pop()
            self._status_label.setText("Undone.")
        else:
            self._status_label.setText("Nothing to undo.")
