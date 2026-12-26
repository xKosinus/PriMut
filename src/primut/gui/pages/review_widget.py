"""
Shared review widget: graph preview, rounds table, reuse summary, warnings, cost estimate, and re-planning controls.

Used inline as the wizard's final step and inside :class:`RePlanDialog` for
re-planning an existing draft. All planning logic lives in
:mod:`primut.planning`; this widget only collects inputs and displays the
result.
"""

from __future__ import annotations

from typing import Any

from PySide6.QtCore import QByteArray, QRectF, Signal
from PySide6.QtGui import QMouseEvent, QPainter
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from primut.gui.theme import ColorScheme, get_palette
from primut.planning.graph_svg import GraphLayout, hit_test, layout, render_svg
from primut.planning.model import (
    AvailableConstruct,
    CDSRef,
    PlanGraph,
    PlannerInput,
    PlasmidRef,
    PrimerSettings,
    ProtocolMode,
    TargetVariant,
    VariantRef,
)
from primut.planning.mutations import validate_targets
from primut.planning.planner import plan
from primut.planning.review import ReviewSummary, summarise


class GraphSvgWidget(QWidget):
    """A widget that paints a plan-graph SVG and reports node clicks."""

    nodeSelected = Signal(str)
    """Emitted with the node id when the user clicks a graph node."""

    def __init__(self, palette: Any, parent: QWidget | None = None) -> None:
        """Create an empty graph view for the given colour palette."""
        super().__init__(parent)
        self._palette = palette
        self._graph: PlanGraph | None = None
        self._layout: GraphLayout | None = None
        self._svg = ""
        self._renderer: QSvgRenderer | None = None
        self.selected_node: str | None = None
        self.setMinimumSize(320, 220)

    @property
    def svg(self) -> str:
        """Return the rendered SVG markup for the current graph."""
        return self._svg

    @property
    def layout_data(self) -> GraphLayout | None:
        """Return the current graph layout (for hit-testing)."""
        return self._layout

    def set_graph(self, graph: PlanGraph | None) -> None:
        """Render ``graph`` (or clear the view when ``None``)."""
        self._graph = graph
        if graph is None:
            self._layout = None
            self._svg = ""
            self._renderer = None
        else:
            self._layout = layout(graph)
            self._svg = render_svg(graph, self._layout, self._palette)
            self._renderer = QSvgRenderer(QByteArray(self._svg.encode("utf-8")))
            self.setMinimumSize(max(320, self._layout.width), max(220, self._layout.height))
        self.update()

    def _svg_origin_and_scale(self) -> tuple[float, float, float]:
        """Return ``(offset_x, offset_y, scale)`` mapping layout coords to widget coords."""
        layout_data = self._layout
        if layout_data is None or layout_data.width <= 0 or layout_data.height <= 0:
            return 0.0, 0.0, 1.0
        w = max(1, self.width())
        h = max(1, self.height())
        scale = min(w / layout_data.width, h / layout_data.height)
        offset_x = (w - layout_data.width * scale) / 2
        offset_y = (h - layout_data.height * scale) / 2
        return offset_x, offset_y, scale

    def paintEvent(self, _event: Any) -> None:
        """Paint the SVG scaled to fit the widget (aspect preserved, centred)."""
        painter = QPainter(self)
        if self._renderer is not None and self._renderer.isValid() and self._layout is not None:
            offset_x, offset_y, scale = self._svg_origin_and_scale()
            rect = QRectF(
                offset_x,
                offset_y,
                self._layout.width * scale,
                self._layout.height * scale,
            )
            self._renderer.render(painter, rect)
        painter.end()

    def mousePressEvent(self, event: QMouseEvent) -> None:
        """Emit ``nodeSelected`` when a node box is clicked."""
        if self._layout is not None:
            offset_x, offset_y, scale = self._svg_origin_and_scale()
            pos = event.position()
            x = (pos.x() - offset_x) / scale
            y = (pos.y() - offset_y) / scale
            node_id = hit_test(self._layout, x, y)
            if node_id is not None:
                self.selected_node = node_id
                self.nodeSelected.emit(node_id)
        super().mousePressEvent(event)


class ReviewWidget(QWidget):
    """Plan review: inputs summary, graph preview, rounds table, re-plan controls."""

    graphChanged = Signal()
    """Emitted after every re-plan attempt."""

    def __init__(self, parent: QWidget | None = None, *, palette: Any | None = None) -> None:
        """Create the empty review widget."""
        super().__init__(parent)
        self._palette = palette if palette is not None else get_palette(ColorScheme.DARK)
        self._plasmid: PlasmidRef | None = None
        self._cds: CDSRef | None = None
        self._targets: list[TargetVariant] = []
        self._available: tuple[AvailableConstruct, ...] = ()
        self._graph: PlanGraph | None = None
        self._summary: ReviewSummary | None = None
        self._reuse_checks: dict[str, QCheckBox] = {}
        #: List the steps that built every reused (achieved) construct, from WT (used by Re-plan).
        self.document_history = False
        self._build()

    # ---------------------------------------------------------------- layout

    def _build(self) -> None:
        """Build the graph view, controls, summary labels, and rounds table."""
        self.graph_widget = GraphSvgWidget(self._palette, self)
        self._inputs_label = QLabel(self)
        self._inputs_label.setWordWrap(True)
        self._cost_label = QLabel(self)
        self._cost_label.setWordWrap(True)
        self._reuse_label = QLabel(self)
        self._reuse_label.setWordWrap(True)
        self._reuse_box = QVBoxLayout()
        self._warnings_label = QLabel(self)
        self._warnings_label.setWordWrap(True)
        self._error_label = QLabel(self)
        self._error_label.setWordWrap(True)
        self._error_label.setStyleSheet(f"color: {self._palette.error};")

        self._pairs_spin = QSpinBox(self)
        self._pairs_spin.setAccessibleName("Primer pairs per reaction")
        self._pairs_spin.setRange(1, 2)
        self._pairs_spin.setValue(1)
        self._mode_combo = QComboBox(self)
        self._mode_combo.addItem("standard", "standard")
        self._mode_combo.addItem("colony-based", "colony_based")
        self._prefix_edit = QLineEdit(self)
        self._note_edit = QPlainTextEdit(self)
        self._note_edit.setMaximumHeight(70)
        self._replan_button = QPushButton("Re-plan", self)
        self._replan_button.setAccessibleName("Re-plan")
        self._replan_button.clicked.connect(self._on_replan_clicked)

        form = QFormLayout()
        form.addRow("Primer pairs per reaction", self._pairs_spin)
        form.addRow("Mode", self._mode_combo)
        form.addRow("Label prefix", self._prefix_edit)
        form.addRow("Plan note", self._note_edit)

        controls = QVBoxLayout()
        title = QLabel("Review", self)
        title.setProperty("role", "heading")
        controls.addWidget(title)
        controls.addWidget(self._inputs_label)
        controls.addWidget(self._cost_label)
        controls.addLayout(form)
        controls.addWidget(self._reuse_label)
        controls.addLayout(self._reuse_box)
        controls.addWidget(self._replan_button)
        controls.addWidget(self._error_label)
        controls.addStretch(1)

        top = QHBoxLayout()
        top.addWidget(self.graph_widget, stretch=2)
        top.addLayout(controls, stretch=1)

        self._table = QTableWidget(0, 6, self)
        self._table.setHorizontalHeaderLabels(["Round", "Parent", "Child", "Mutations", "Primers", "Status"])
        self._table.setMaximumHeight(180)

        layout_box = QVBoxLayout(self)
        layout_box.addLayout(top, stretch=1)
        layout_box.addWidget(self._warnings_label)
        layout_box.addWidget(self._table)

    # --------------------------------------------------------------- inputs

    def set_plan_inputs(
        self,
        plasmid: PlasmidRef,
        cds: CDSRef,
        targets: list[TargetVariant],
        available: tuple[AvailableConstruct, ...],
        settings: PrimerSettings,
        mode: ProtocolMode | str,
        label_prefix: str,
        excluded_reuse: tuple[str, ...] = (),
        root: VariantRef | None = None,
    ) -> None:
        """Set the planning inputs carried over from the wizard."""
        self._plasmid = plasmid
        self._cds = cds
        self._targets = list(targets)
        self._available = tuple(available)
        self._settings = settings
        self._root = root
        mode_value = mode.value if isinstance(mode, ProtocolMode) else str(mode)
        index = self._mode_combo.findData(mode_value)
        if index >= 0:
            self._mode_combo.setCurrentIndex(index)
        self._prefix_edit.setText(label_prefix)
        # Reset checkboxes; the previous ticks and the given exclusions stay checked.
        previously_excluded = self.excluded_reuse()
        for key, box in list(self._reuse_checks.items()):
            box.setParent(None)
            box.deleteLater()
            del self._reuse_checks[key]
        for key in dict.fromkeys(previously_excluded + tuple(excluded_reuse)):
            box = QCheckBox(key, self)
            box.setChecked(True)
            box.toggled.connect(self._on_control_changed)
            self._reuse_checks[key] = box
            self._reuse_box.addWidget(box)

    def targets(self) -> list[TargetVariant]:
        """Return the target variants the widget currently plans."""
        return list(self._targets)

    def set_targets(self, targets: list[TargetVariant]) -> None:
        """Replace the target variants (call :meth:`replan` afterwards to update the preview)."""
        self._targets = list(targets)

    def set_root(self, root: VariantRef | None) -> None:
        """Set (or clear) the fork root construct the planner plans from."""
        self._root = root

    def _current_settings(self) -> PrimerSettings:
        """Return the settings with the widget's primer-pairs-per-reaction value."""
        base = getattr(self, "_settings", None) or PrimerSettings()
        return PrimerSettings(
            min_length=base.min_length,
            min_extension=base.min_extension,
            max_length=base.max_length,
            target_tm=base.target_tm,
            min_tm=base.min_tm,
            max_tm_diff=base.max_tm_diff,
            merge_distance_nt=base.merge_distance_nt,
            max_nt_changes=base.max_nt_changes,
            gc_optimal=base.gc_optimal,
            gc_acceptable=base.gc_acceptable,
            primer_pairs_per_reaction=self._pairs_spin.value(),
            codon_table=base.codon_table,
        )

    def _on_control_changed(self, *_args: Any) -> None:
        """Re-plan when a reuse exclusion checkbox is toggled."""
        self.replan()

    def _on_replan_clicked(self) -> None:
        """Re-run the planner from the Re-plan button."""
        self.replan()

    # -------------------------------------------------------------- readback

    def graph(self) -> PlanGraph | None:
        """Return the current plan graph (``None`` before a successful re-plan)."""
        return self._graph

    def summary(self) -> ReviewSummary | None:
        """Return the current review summary."""
        return self._summary

    def excluded_reuse(self) -> tuple[str, ...]:
        """Return the reuse construct keys excluded via the checkboxes."""
        return tuple(key for key, box in self._reuse_checks.items() if box.isChecked())

    def max_primer_groups(self) -> int:
        """Return the selected number of primer pairs per reaction."""
        return int(self._pairs_spin.value())

    def mode(self) -> str:
        """Return the selected protocol mode value."""
        return str(self._mode_combo.currentData())

    def label_prefix(self) -> str:
        """Return the label prefix text."""
        return self._prefix_edit.text().strip()

    def plan_note(self) -> str:
        """Return the plan note text."""
        return self._note_edit.toPlainText().strip()

    # ----------------------------------------------------------------- plan

    def replan(self) -> PlanGraph | None:
        """
        Validate the targets and run the planner, updating the preview.

        :return: the new :class:`PlanGraph`, or ``None`` when validation fails
            (the error is shown in the error label).
        """
        if self._plasmid is None or self._cds is None:
            self._graph = None
            self._summary = None
            self.graph_widget.set_graph(None)
            self.graphChanged.emit()
            return None
        try:
            validated, _mutations, _warnings = validate_targets(self._targets, self._plasmid, self._cds)
            mode_value = self.mode()
            protocol_mode = (
                ProtocolMode(mode_value) if mode_value in ProtocolMode._value2member_map_ else ProtocolMode.STANDARD
            )
            inp = PlannerInput(
                base_plasmid=self._plasmid,
                target_cds=self._cds,
                targets=tuple(validated),
                available_constructs=self._available,
                primer_settings=self._current_settings(),
                max_primer_groups_per_step=self.max_primer_groups(),
                mode=protocol_mode,
                reuse=True,
                label_prefix=self.label_prefix(),
                excluded_reuse=self.excluded_reuse(),
                root=getattr(self, "_root", None),
                document_history=self.document_history,
            )
            graph = plan(inp)
        except ValueError as error:
            self._graph = None
            self._summary = None
            self._error_label.setText(str(error))
            self.graph_widget.set_graph(None)
            self._table.setRowCount(0)
            self.graphChanged.emit()
            return None
        self._error_label.setText("")
        self._graph = graph
        summary = summarise(graph)
        self._summary = summary
        self._sync_reuse_checks(graph)
        self._display(graph, summary)
        self.graphChanged.emit()
        return graph

    def _sync_reuse_checks(self, graph: PlanGraph) -> None:
        """Ensure a checkbox exists for every reused construct in ``graph``."""
        labels = {n.node_id: n.label for n in graph.nodes}
        for record in graph.reuse:
            if record.construct_key not in self._reuse_checks:
                box = QCheckBox(labels.get(record.construct_key, record.construct_key), self)
                box.toggled.connect(self._on_control_changed)
                self._reuse_checks[record.construct_key] = box
                self._reuse_box.addWidget(box)
            else:
                self._reuse_checks[record.construct_key].setText(labels.get(record.construct_key, record.construct_key))

    def _display(self, graph: PlanGraph, summary: ReviewSummary) -> None:
        """Update all displayed labels, table rows, and the graph view."""
        inputs = summary.inputs
        self._inputs_label.setText(
            f"Plasmid: {inputs['base_plasmid']}  ·  CDS: {inputs['target_cds']}  ·  "
            f"Targets: {inputs['targets']}  ·  Mode: {inputs['mode']}"
        )
        self._cost_label.setText(
            f"Estimated: {summary.estimated_reactions} reaction(s), {summary.estimated_rounds} round(s), "
            f"{summary.primer_count} primer pair(s), {summary.manual_steps} manual step(s)"
        )
        if summary.reuse:
            reuse_lines = [f"{r.label} ({r.source}): saves {r.reactions_saved}" for r in summary.reuse]
            self._reuse_label.setText("Reused constructs:\n" + "\n".join(reuse_lines))
        else:
            self._reuse_label.setText("Reused constructs: none")
        warnings = [f"{w.code}: {w.message}" for w in summary.warnings]
        self._warnings_label.setText("Warnings:\n" + "\n".join(warnings) if warnings else "")
        self._table.setRowCount(len(summary.rows))
        for row_index, row in enumerate(summary.rows):
            values = [str(row.round_number), row.parent, row.child, row.mutations, row.primers, row.status]
            for col, value in enumerate(values):
                self._table.setItem(row_index, col, QTableWidgetItem(value))
        self.graph_widget.set_graph(graph)


__all__: list[str] = ["GraphSvgWidget", "ReviewWidget"]
