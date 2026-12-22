"""Primer List page: display designed primer sets of saved plans (with GC/Tm status)."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QComboBox, QHBoxLayout, QLabel, QPushButton, QWidget

from primut.gui.widgets import PlaceholderTextEdit, ScrollableFrame

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class PrimerPage(ScrollableFrame):
    """List the designed primer sets (from the selected plan's steps) with Tm and GC status."""

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """
        Create the primer page.

        :param parent: the parent container (unused; kept for API symmetry).
        :param app: the main application.
        """
        super().__init__(parent)
        del parent
        self._app = app
        self._primer_count_value = 0
        layout = self.layout()
        palette = app.active_palette

        heading = QLabel("Primer List")
        heading.setProperty("role", "heading")
        heading.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(heading, alignment=Qt.AlignmentFlag.AlignLeft)

        controls = QWidget()
        ctrl = QHBoxLayout(controls)
        ctrl.setContentsMargins(0, 0, 0, 0)
        self._plan_combo = QComboBox()
        self._plan_combo.currentIndexChanged.connect(self._refresh)
        refresh = QPushButton("Refresh")
        refresh.clicked.connect(self.refresh)
        copy = QPushButton("Copy Selection")
        copy.clicked.connect(self._copy)
        ctrl.addWidget(QLabel("Plan"))
        ctrl.addWidget(self._plan_combo, stretch=1)
        ctrl.addWidget(refresh)
        ctrl.addWidget(copy)
        ctrl.addStretch(1)
        layout.addWidget(controls)

        self._list = PlaceholderTextEdit(placeholder="No primer sets yet.")
        layout.addWidget(self._list)

        self.refresh()

    # ------------------------------------------------------------- readback

    def plan_choices(self) -> list[str]:
        """Return the plan names listed in the plan selector."""
        return [self._plan_combo.itemText(i) for i in range(self._plan_combo.count())]

    def _primer_count(self) -> int:
        """Return how many primer pairs are shown for the selected plan."""
        return self._primer_count_value

    def refresh(self) -> None:
        """Reload the plan selector (keeping the selection) and redisplay its primer sets."""
        from primut.io import plan_io

        plans = plan_io.list_plans(self._app.engine)
        current = self._plan_combo.currentText()
        self._plan_combo.blockSignals(True)
        self._plan_combo.clear()
        for plan in plans:
            if plan.id is not None:
                self._plan_combo.addItem(plan.name, plan.id)
        index = self._plan_combo.findText(current)
        if index < 0:
            index = self._plan_combo.findText("PrimerPage")
        if index >= 0:
            self._plan_combo.setCurrentIndex(index)
        elif self._plan_combo.count():
            self._plan_combo.setCurrentIndex(0)
        self._plan_combo.blockSignals(False)
        self._refresh()

    def _refresh(self) -> None:
        """Rebuild the primer list from the selected plan's steps (or the legacy JSON file)."""
        plan_id: Any = self._plan_combo.currentData()
        if plan_id is not None:
            from primut.io import plan_io

            graph = plan_io.load_plan_graph(self._app.engine, int(plan_id))
            if graph is not None:
                self._display_graph_primers(graph)
                return
        self._primer_count_value = 0
        from primut.io.primer_io import PRIMER_JSON_FILENAME

        out_dir = self._app._output_dir()
        primer_path = Path(out_dir or ".") / PRIMER_JSON_FILENAME
        if not primer_path.exists():
            self._list.set_content("No primer sets yet. Save a plan in the New Plan wizard.")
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
        self._primer_count_value = len(primer_sets)
        self._list.set_content("\n".join(lines))

    def _display_graph_primers(self, graph: Any) -> None:
        """Show the primer pairs designed for each step of a plan graph."""
        labels = {node.node_id: node.label for node in graph.nodes}
        lines: list[str] = []
        count = 0
        for step in graph.steps:
            child = labels.get(step.child_key, step.child_key)
            parent = labels.get(step.parent_key, step.parent_key) if step.parent_key is not None else graph.root.label
            mutations = ", ".join(step.mutations_added)
            if not step.primers:
                reason = "manual primer design needed" if step.needs_manual_design else "no primers designed"
                lines.append(f"Round {step.round_number} · {parent} → {child} ({mutations}): {reason}")
                continue
            lines.append(f"Round {step.round_number} · {parent} → {child} ({mutations}):")
            for pair in step.primers:
                count += 1
                lines.append(
                    f"  Fwd  {pair.forward}  Tm {pair.forward_tm:.1f} °C  GC {pair.forward_gc:.1f}%    "
                    f"Rev  {pair.reverse}  Tm {pair.reverse_tm:.1f} °C  GC {pair.reverse_gc:.1f}%    "
                    f"Mutations: {', '.join(pair.mutations)}"
                )
                if pair.warnings:
                    lines.append("    Warnings: " + "; ".join(pair.warnings))
        self._primer_count_value = count
        if not graph.steps:
            lines.append("This plan has no planned steps (no primers needed).")
        self._list.set_content("\n".join(lines))

    def _copy(self) -> None:
        """Copy the displayed text to the clipboard."""
        from PySide6.QtWidgets import QApplication

        clipboard = QApplication.clipboard()
        if clipboard is not None:
            clipboard.setText(self._list.get_content())
