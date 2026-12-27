"""
Plan detail page: six tabs (Overview, Graph, Rounds, Variants, History, Export).

The page shows an interactive graph and plan lifecycle / re-plan actions.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QLineEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from primut.core import config as config_module
from primut.gui.pages.review_widget import GraphSvgWidget
from primut.gui.widgets import ScrollableFrame
from primut.io import note_io, plan_io, plasmid_io, variant_io
from primut.planning.model import PlanGraph
from primut.planning.review import summarise

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp

_TAB_NAMES = ("Overview", "Graph", "Rounds", "Variants", "History", "Export")


def _descendants(graph: PlanGraph, child_key: str) -> set[str]:
    """Return the descendant keys produced below ``child_key`` (excluding it)."""
    result: set[str] = set()
    frontier = {child_key}
    while frontier:
        next_frontier: set[str] = set()
        for step in graph.steps:
            if step.parent_key in frontier and step.child_key not in result and step.child_key != child_key:
                result.add(step.child_key)
                next_frontier.add(step.child_key)
        frontier = next_frontier
    return result


class PlanDetailPage(ScrollableFrame):
    """Detail view for one plan: status, graph, rounds, variants, history, export."""

    planChanged = Signal(int)
    """Emitted with the plan id after the page reloads or changes plan state."""

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """Create an empty plan detail page."""
        super().__init__(parent)
        self._app = app
        self._plan_id: int | None = None
        self._graph: PlanGraph | None = None
        self._replan_dialog: Any = None
        self._outcome_dialog: Any = None
        self._amend_dialog: Any = None
        self._branch_dialog: Any = None
        self._round_step_ids: list[int] = []
        self._failed_nodes: dict[str, int] = {}
        self._selected_node_id: str | None = None
        self._build()
        self._show_empty()

    # ---------------------------------------------------------------- layout

    def _build(self) -> None:
        """Build the tab widget and the six tabs."""
        palette = self._app.active_palette
        self._tabs = QTabWidget(self)
        self.layout().addWidget(self._tabs)

        # Overview tab
        self._overview_tab = QWidget(self)
        overview = QVBoxLayout(self._overview_tab)
        self._overview_status = QLabel(self._overview_tab)
        self._overview_status.setProperty("role", "heading")
        self._overview_status.setStyleSheet(f"color: {palette.fg};")
        self._overview_progress = QLabel(self._overview_tab)
        self._overview_progress.setWordWrap(True)
        self._overview_inputs = QLabel(self._overview_tab)
        self._overview_inputs.setWordWrap(True)
        self._overview_inputs.setStyleSheet(f"color: {palette.fg_secondary};")
        self._overview_description = QLabel(self._overview_tab)
        self._overview_description.setWordWrap(True)
        self._warning_banner = QLabel(self._overview_tab)
        self._warning_banner.setWordWrap(True)
        self._warning_banner.setProperty("role", "warning")
        self._warning_banner.setStyleSheet(f"color: {palette.warning};")
        self._warning_banner.setVisible(False)
        self._notes_label = QLabel(self._overview_tab)
        self._notes_label.setWordWrap(True)
        overview.addWidget(self._overview_status)
        overview.addWidget(self._overview_progress)
        overview.addWidget(self._overview_inputs)
        overview.addWidget(self._overview_description)
        overview.addWidget(self._warning_banner)
        overview.addWidget(self._notes_label)
        note_row = QHBoxLayout()
        self._note_edit = QLineEdit(self._overview_tab)
        self._note_edit.setPlaceholderText("Add a plan note…")
        self._add_note_button = QPushButton("Add note", self._overview_tab)
        self._add_note_button.clicked.connect(self._on_add_note_clicked)
        note_row.addWidget(self._note_edit, 1)
        note_row.addWidget(self._add_note_button)
        overview.addLayout(note_row)

        actions = QHBoxLayout()
        self._replan_button = QPushButton("Re-plan", self._overview_tab)
        self._replan_button.setAccessibleName("Re-plan")
        self._replan_button.clicked.connect(self._open_replan)
        self._activate_button = QPushButton("Activate", self._overview_tab)
        self._activate_button.clicked.connect(lambda: self._set_status("active"))
        self._pause_button = QPushButton("Pause", self._overview_tab)
        self._pause_button.clicked.connect(lambda: self._set_status("paused"))
        self._resume_button = QPushButton("Resume", self._overview_tab)
        self._resume_button.clicked.connect(lambda: self._set_status("active"))
        self._abandon_button = QPushButton("Abandon", self._overview_tab)
        self._abandon_button.clicked.connect(lambda: self._set_status("abandoned"))
        self._archive_button = QPushButton("Archive", self._overview_tab)
        self._archive_button.clicked.connect(lambda: self._set_status("archived"))
        for button in (
            self._replan_button,
            self._activate_button,
            self._pause_button,
            self._resume_button,
            self._abandon_button,
            self._archive_button,
        ):
            actions.addWidget(button)
        actions.addStretch(1)
        overview.addLayout(actions)

        phase5 = QHBoxLayout()
        self._record_outcome_button = QPushButton("Record outcome…", self._overview_tab)
        self._record_outcome_button.setAccessibleName("Record outcome…")
        self._record_outcome_button.clicked.connect(self._on_record_outcome_clicked)
        self._branch_button = QPushButton("Branch…", self._overview_tab)
        self._branch_button.setAccessibleName("Branch…")
        self._branch_button.setEnabled(False)
        self._branch_button.clicked.connect(self._on_branch_clicked)
        self._amend_button = QPushButton("Amend…", self._overview_tab)
        self._amend_button.setAccessibleName("Amend…")
        self._amend_button.setEnabled(False)
        self._amend_button.clicked.connect(self._on_amend_clicked)
        for button in (self._record_outcome_button, self._branch_button, self._amend_button):
            phase5.addWidget(button)
        phase5.addStretch(1)
        overview.addLayout(phase5)
        overview.addStretch(1)
        self._tabs.addTab(self._overview_tab, "Overview")

        # Graph tab
        self._graph_tab = QWidget(self)
        graph_layout = QVBoxLayout(self._graph_tab)
        self.graph_widget = GraphSvgWidget(palette, self._graph_tab)
        self.graph_widget.nodeSelected.connect(self._on_node_selected)
        self._graph_placeholder = QLabel("Not planned yet — use Re-plan to design the build graph.", self._graph_tab)
        self._graph_placeholder.setWordWrap(True)
        self._node_details = QLabel(self._graph_tab)
        self._node_details.setWordWrap(True)
        self._amend_node_button = QPushButton("Amend from here", self._graph_tab)
        self._amend_node_button.setEnabled(False)
        self._amend_node_button.clicked.connect(self._on_amend_node_clicked)
        self._branch_node_button = QPushButton("Branch from here", self._graph_tab)
        self._branch_node_button.setEnabled(False)
        self._branch_node_button.clicked.connect(self._on_branch_node_clicked)
        graph_layout.addWidget(self._graph_placeholder)
        graph_layout.addWidget(self.graph_widget, stretch=1)
        graph_layout.addWidget(self._node_details)
        node_actions = QHBoxLayout()
        node_actions.addWidget(self._amend_node_button)
        node_actions.addWidget(self._branch_node_button)
        node_actions.addStretch(1)
        graph_layout.addLayout(node_actions)
        self._tabs.addTab(self._graph_tab, "Graph")

        # Rounds tab
        self._rounds_tab = QWidget(self)
        rounds_layout = QVBoxLayout(self._rounds_tab)
        rounds_header = QHBoxLayout()
        self._rounds_status_label = QLabel(self._rounds_tab)
        self._rounds_status_label.setProperty("role", "heading")
        rounds_header.addWidget(self._rounds_status_label)
        rounds_header.addStretch(1)
        self._rounds_outcome_button = QPushButton("Record outcome…", self._rounds_tab)
        self._rounds_outcome_button.setAccessibleName("Record outcome…")
        self._rounds_outcome_button.setEnabled(False)
        self._rounds_outcome_button.clicked.connect(self._on_rounds_outcome_clicked)
        rounds_header.addWidget(self._rounds_outcome_button)
        self._rounds_note_button = QPushButton("Add note", self._rounds_tab)
        self._rounds_note_button.setAccessibleName("Add note")
        self._rounds_note_button.setEnabled(False)
        self._rounds_note_button.clicked.connect(self._on_rounds_note_clicked)
        rounds_header.addWidget(self._rounds_note_button)
        rounds_layout.addLayout(rounds_header)
        self._rounds_table = QTableWidget(0, 7, self._rounds_tab)
        self._rounds_table.setHorizontalHeaderLabels(
            ["Round", "Parent", "Child", "Mutations", "Primers", "Status", "Notes"]
        )
        self._rounds_table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self._rounds_table.setSelectionMode(QTableWidget.SelectionMode.SingleSelection)
        self._rounds_table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self._rounds_table.itemSelectionChanged.connect(self._update_rounds_buttons)
        self._rounds_table.itemDoubleClicked.connect(self._on_rounds_item_double_clicked)
        rounds_layout.addWidget(self._rounds_table)
        self._tabs.addTab(self._rounds_tab, "Rounds")

        # Variants tab
        self._variants_table = QTableWidget(0, 6, self)
        self._variants_table.setHorizontalHeaderLabels(
            ["Label", "Mutations", "Status", "Verification", "Source", "Notes"]
        )
        self._tabs.addTab(self._variants_table, "Variants")

        # History tab
        self._history_tab = QWidget(self)
        history = QVBoxLayout(self._history_tab)
        self._history_label = QLabel(self._history_tab)
        self._history_label.setWordWrap(True)
        history.addWidget(self._history_label)
        history.addStretch(1)
        self._tabs.addTab(self._history_tab, "History")

        # Export tab
        self._export_tab = QWidget(self)
        export_layout = QVBoxLayout(self._export_tab)
        formats_row = QHBoxLayout()
        formats_row.addWidget(QLabel("Formats", self._export_tab))
        self._export_formats: dict[str, QCheckBox] = {}
        for fmt in ("html", "pdf", "json", "csv", "svg"):
            box = QCheckBox(fmt, self._export_tab)
            box.setChecked(True)
            self._export_formats[fmt] = box
            formats_row.addWidget(box)
        formats_row.addStretch(1)
        export_layout.addLayout(formats_row)
        dir_row = QHBoxLayout()
        dir_row.addWidget(QLabel("Output directory", self._export_tab))
        self._export_dir_edit = QLineEdit(self._export_tab)
        dir_row.addWidget(self._export_dir_edit, 1)
        self._export_button = QPushButton("Export", self._export_tab)
        self._export_button.clicked.connect(self._on_export_clicked)
        dir_row.addWidget(self._export_button)
        export_layout.addLayout(dir_row)
        self._export_results_label = QLabel(self._export_tab)
        self._export_results_label.setWordWrap(True)
        export_layout.addWidget(self._export_results_label)
        self._export_error_label = QLabel(self._export_tab)
        self._export_error_label.setWordWrap(True)
        self._export_error_label.setStyleSheet(f"color: {palette.error};")
        self._export_error_label.setVisible(False)
        export_layout.addWidget(self._export_error_label)
        export_layout.addStretch(1)
        self._tabs.addTab(self._export_tab, "Export")

    # -------------------------------------------------------------- readback

    @property
    def tabs(self) -> QTabWidget:
        """Return the tab widget."""
        return self._tabs

    @property
    def plan_id(self) -> int | None:
        """Return the plan currently shown (or ``None``)."""
        return self._plan_id

    def tab_names(self) -> list[str]:
        """Return the tab names in order."""
        return [self._tabs.tabText(i) for i in range(self._tabs.count())]

    def current_tab(self) -> int:
        """Return the index of the active tab."""
        return self._tabs.currentIndex()

    def set_tab(self, name: str) -> None:
        """Activate the tab with the given name."""
        for index in range(self._tabs.count()):
            if self._tabs.tabText(index) == name:
                self._tabs.setCurrentIndex(index)
                return

    def selected_node(self) -> str | None:
        """Return the id of the graph node the user last clicked."""
        return self.graph_widget.selected_node

    # ------------------------------------------------------------------ load

    def _show_empty(self) -> None:
        """Show the placeholder state when no plan is loaded."""
        self._overview_status.setText("No plan selected")
        self._overview_progress.setText("Open a plan from the Plans dashboard.")
        self._overview_inputs.setText("")
        self._overview_description.setText("")
        self._notes_label.setText("")
        self._warning_banner.setText("")
        self._warning_banner.setVisible(False)
        for button in (
            self._replan_button,
            self._activate_button,
            self._pause_button,
            self._resume_button,
            self._abandon_button,
            self._archive_button,
            self._record_outcome_button,
            self._amend_button,
            self._branch_button,
            self._amend_node_button,
            self._branch_node_button,
        ):
            button.setEnabled(False)
        self._failed_nodes = {}
        self._rounds_outcome_button.setEnabled(False)
        self._rounds_status_label.setText("")
        self._round_step_ids = []
        self._graph_placeholder.setVisible(True)
        self.graph_widget.setVisible(False)
        self._node_details.setText("")
        self._rounds_table.setRowCount(0)
        self._variants_table.setRowCount(0)
        self._history_label.setText("")

    def show_plan(self, plan_id: int) -> None:
        """
        Load and display a plan.

        :param plan_id: the plan id.
        """
        engine = self._app.engine
        plan = plan_io.get_plan(engine, plan_id)
        if plan is None:
            self._show_empty()
            return
        self._plan_id = plan_id
        graph = plan_io.load_plan_graph(engine, plan_id)
        self._graph = graph
        palette = self._app.active_palette

        self._overview_status.setText(f"{plan.name} · {plan.status} · v{plan.current_version}")
        self._overview_status.setStyleSheet(f"color: {palette.fg};")
        done, total = plan_io.plan_targets_progress(engine, plan_id)
        version = plan_io.get_version(engine, plan_id, plan.current_version)
        steps = plan_io.list_steps(engine, version.id) if version is not None and version.id is not None else []
        achieved_steps = sum(1 for step in steps if step.status == "achieved")
        if total > 0:
            progress_text = f"{done}/{total} targets · {achieved_steps}/{len(steps)} steps"
        else:
            progress_text = f"{achieved_steps}/{len(steps)} steps"
        self._overview_progress.setText(progress_text)
        plasmid = plasmid_io.get_plasmid(engine, plan.base_plasmid_id)
        cds_rows = plasmid_io.list_cds(engine, plan.base_plasmid_id)
        cds_row = next((row for row in cds_rows if row.id == plan.target_cds_id), None)
        plasmid_name = plasmid.name if plasmid is not None else f"#{plan.base_plasmid_id}"
        cds_name = cds_row.name if cds_row is not None else f"#{plan.target_cds_id}"
        inputs_text = f"Base plasmid: {plasmid_name} · Target CDS: {cds_name} · Targets: {total}"
        if graph is not None:
            inputs_text += f" · Mode: {graph.steps[0].mode if graph.steps else 'standard'}"
            if graph.label_prefix:
                inputs_text += f" · Prefix: {graph.label_prefix}"
        self._overview_inputs.setText(inputs_text)
        self._overview_description.setText(plan.description or "")
        if not self._export_dir_edit.text().strip():
            from primut.plan_export import protocol_slug

            output_root = self._app.config_manager.get_config().output_dir or "."
            self._export_dir_edit.setText(str(Path(output_root) / protocol_slug(plan.name)))
        notes = note_io.list_notes(engine, "plan", plan_id)
        self._notes_label.setText(
            "Notes:\n" + "\n".join(f"• {note.body}" for note in notes) if notes else "Notes: none"
        )

        # Lifecycle button visibility by status.
        self._replan_button.setEnabled(True)
        self._activate_button.setEnabled(plan.status == "draft")
        self._pause_button.setEnabled(plan.status == "active")
        self._resume_button.setEnabled(plan.status == "paused")
        self._abandon_button.setEnabled(plan.status in ("draft", "active", "paused"))
        self._archive_button.setEnabled(plan.status != "archived")

        # Graph tab
        if graph is None:
            self._warning_banner.setText("")
            self._warning_banner.setVisible(False)
            self._graph_placeholder.setText("Not planned yet — use Re-plan to design the build graph.")
            self._graph_placeholder.setVisible(True)
            self.graph_widget.setVisible(False)
            self.graph_widget.set_graph(None)
            self._node_details.setText("")
        else:
            self._graph_placeholder.setVisible(False)
            self.graph_widget.setVisible(True)
            self.graph_widget.set_graph(graph)
            self._node_details.setText("Click a node in the graph to see its details.")
            if graph.warnings:
                self._warning_banner.setText("Warnings: " + "; ".join(w.message for w in graph.warnings))
                self._warning_banner.setVisible(True)
            else:
                self._warning_banner.setText("")
                self._warning_banner.setVisible(False)

        # Record outcome availability.
        self._record_outcome_button.setEnabled(plan.status in ("active", "paused", "draft") and bool(steps))
        # Amend availability: a failed/partial current-version step on an active/paused plan.
        current_steps_all = plan_io.current_version_steps(engine, plan_id)
        self._failed_nodes = {}
        self._selected_node_id = None
        for failed_step in current_steps_all:
            if failed_step.status in ("failed", "partial") and failed_step.id is not None:
                child = variant_io.get_variant_by_id(engine, failed_step.child_variant_id)
                if child is not None:
                    from primut.core.mutation import variant_key

                    child_mutations = tuple(m.strip() for m in child.mutations.split(",") if m.strip())
                    self._failed_nodes[variant_key(list(child_mutations))] = failed_step.id
        self._amend_button.setEnabled(plan.status in ("active", "paused") and bool(self._failed_nodes))
        self._amend_node_button.setEnabled(False)
        self._branch_button.setEnabled(True)
        self._branch_node_button.setEnabled(False)
        self._add_note_button.setEnabled(True)

        # Rounds tab
        if graph is not None:
            rows = summarise(graph).rows
            current_steps = plan_io.current_version_steps(engine, plan_id)
            self._round_step_ids = [s.id or 0 for s in current_steps]
            self._rounds_table.setRowCount(len(rows))
            for row_index, row in enumerate(rows):
                step_notes = (
                    note_io.list_notes(engine, "step", str(current_steps[row_index].id))
                    if row_index < len(current_steps) and current_steps[row_index].id is not None
                    else []
                )
                notes_text = "" if not step_notes else step_notes[-1].body
                if len(step_notes) > 1:
                    notes_text += f" (+{len(step_notes) - 1} earlier)"
                values = [
                    str(row.round_number),
                    row.parent,
                    row.child,
                    row.mutations,
                    row.primers,
                    row.status,
                    notes_text,
                ]
                for col, value in enumerate(values):
                    self._rounds_table.setItem(row_index, col, QTableWidgetItem(value))
            from primut.planning.outcomes import round_status

            status = round_status([s.status for s in current_steps])
            self._rounds_status_label.setText(f"Round status: {status}")
            self._update_rounds_buttons()
        else:
            self._round_step_ids = []
            self._rounds_status_label.setText("")
            self._rounds_table.setRowCount(0)
            self._rounds_outcome_button.setEnabled(False)
            self._rounds_note_button.setEnabled(False)

        # Variants tab
        target_rows = plan_io.list_targets(engine, plan_id)
        existing_notes = plan_io.existing_variant_notes(engine, plan_id)
        self._variants_table.setRowCount(len(target_rows))
        for row_index, target in enumerate(target_rows):
            variant = variant_io.get_variant_by_id(engine, target.variant_id)
            if variant is None:
                values = [f"#{target.variant_id}", "", "", "", "", ""]
            else:
                variant_notes = note_io.list_notes(engine, "variant", str(variant.id))
                if variant_notes:
                    notes_text = (
                        variant_notes[0].body
                        if len(variant_notes) == 1
                        else f"{variant_notes[0].body} (+{len(variant_notes) - 1})"
                    )
                else:
                    notes_text = ""
                existing = existing_notes.get(target.variant_id, "")
                if existing:
                    notes_text = f"{existing}; {notes_text}" if notes_text else existing
                values = [
                    variant.label,
                    variant.mutations,
                    variant.status,
                    variant.verification,
                    variant.origin,
                    notes_text,
                ]
            for col, value in enumerate(values):
                self._variants_table.setItem(row_index, col, QTableWidgetItem(value))

        # History tab
        versions = plan_io.list_versions(engine, plan_id)
        version_lines = [f"v{v.version} ({v.reason}){' — ' + v.note if v.note else ''}" for v in versions]
        history_text = "Versions:\n" + "\n".join(version_lines)
        versions_by_id = {v.id: v for v in versions}
        amendments = plan_io.list_amendments(engine, plan_id)
        if amendments:
            amendment_lines: list[str] = []
            for amendment in amendments:
                base = versions_by_id.get(amendment.base_version_id)
                new = versions_by_id.get(amendment.new_version_id)
                restart_label = "WT"
                if amendment.restart_variant_id is not None:
                    restart_variant = variant_io.get_variant_by_id(engine, amendment.restart_variant_id)
                    if restart_variant is not None:
                        restart_label = restart_variant.label
                line = (
                    f"v{base.version if base else '?'} → v{new.version if new else '?'}: "
                    f"restart {restart_label}, retained {amendment.retained_mutations or '—'}, "
                    f"abandoned {amendment.abandoned_mutations or '—'}"
                )
                if amendment.reason:
                    line += f" — {amendment.reason}"
                amendment_lines.append(line)
            history_text += "\n\nAmendments:\n" + "\n".join(amendment_lines)
        else:
            history_text += "\n\nAmendments: none"
        branches = plan_io.list_branch_plans(engine, plan_id)
        if branches:
            history_text += "\n\nBranches:\n" + "\n".join(f"Branch: {b.name} ({b.status})" for b in branches)
        else:
            history_text += "\n\nBranches: none"
        outcomes_text = "Outcomes: none"
        current_version = plan_io.get_version(engine, plan_id, plan.current_version)
        if current_version is not None and current_version.id is not None:
            outcome_map = plan_io.list_step_outcomes(engine, current_version.id)
            if outcome_map:
                outcome_lines: list[str] = []
                version_steps = plan_io.current_version_steps(engine, plan_id)
                for step in version_steps:
                    outcome = outcome_map.get(step.id or 0)
                    if outcome is None:
                        continue
                    child = variant_io.get_variant_by_id(engine, step.child_variant_id)
                    child_label = child.label if child is not None else str(step.child_variant_id)
                    outcome_lines.append(
                        f"Step {child_label}: {outcome.outcome} "
                        f"(observed {outcome.observed_mutations or '—'}, clone {outcome.clone_label or '—'})"
                    )
                if outcome_lines:
                    outcomes_text = "Outcomes:\n" + "\n".join(outcome_lines)
        history_text += "\n\n" + outcomes_text
        self._history_label.setText(history_text)
        self.planChanged.emit(plan_id)

    # --------------------------------------------------------------- actions

    def _update_rounds_buttons(self) -> None:
        """Enable the Rounds row action buttons only when a row is selected."""
        has_row = self._rounds_table.currentRow() >= 0 and bool(self._round_step_ids)
        self._rounds_outcome_button.setEnabled(has_row)
        self._rounds_note_button.setEnabled(has_row)

    def _open_outcome_dialog(self, step_id: int) -> None:
        """Open the outcome dialog for ``step_id`` and reload on accept."""
        if self._plan_id is None:
            return
        from primut.gui.dialogs import OutcomeDialog

        dialog = OutcomeDialog(self._app, self._plan_id, step_id, self)
        self._outcome_dialog = dialog
        dialog.accepted.connect(lambda: self.show_plan(self._plan_id) if self._plan_id is not None else None)
        dialog.show()

    def _open_amend_dialog(self, step_id: int) -> None:
        """Open the amend dialog for ``step_id`` and reload on accept."""
        if self._plan_id is None:
            return
        from primut.gui.dialogs import AmendDialog

        dialog = AmendDialog(self._app, self._plan_id, step_id, self)
        self._amend_dialog = dialog
        dialog.accepted.connect(lambda: self.show_plan(self._plan_id) if self._plan_id is not None else None)
        dialog.show()

    def _on_amend_clicked(self) -> None:
        """Open the amend dialog for the first failed/partial current-version step."""
        if self._plan_id is None:
            return
        engine = self._app.engine
        steps = plan_io.current_version_steps(engine, self._plan_id)
        target = next((s for s in steps if s.status in ("failed", "partial") and s.id is not None), None)
        if target is not None and target.id is not None:
            self._open_amend_dialog(target.id)

    def _on_amend_node_clicked(self) -> None:
        """Open the amend dialog for the failed/partial step of the selected node."""
        node_id = self._selected_node_id or self.selected_node()
        if node_id is not None and node_id in self._failed_nodes:
            self._open_amend_dialog(self._failed_nodes[node_id])

    def _open_branch_dialog(self, fork_variant_key: str | None = None) -> None:
        """Open the branch dialog (optionally preselected on a fork node) and reload on accept."""
        if self._plan_id is None:
            return
        from primut.gui.dialogs import BranchDialog

        dialog = BranchDialog(self._app, self._plan_id, fork_variant_key=fork_variant_key, parent=self)
        self._branch_dialog = dialog
        dialog.accepted.connect(lambda: self.show_plan(self._plan_id) if self._plan_id is not None else None)
        dialog.show()

    def _on_branch_clicked(self) -> None:
        """Open the branch dialog for the current plan."""
        self._open_branch_dialog()

    def _on_branch_node_clicked(self) -> None:
        """Open the branch dialog preselected on the selected graph node."""
        node_id = self._selected_node_id or self.selected_node()
        self._open_branch_dialog(node_id)

    def _on_export_clicked(self) -> None:
        """Export the current plan in the ticked formats to the chosen directory."""
        if self._plan_id is None:
            return
        from primut.export import export_all

        formats = [fmt for fmt, box in self._export_formats.items() if box.isChecked()]
        if not formats:
            self._export_results_label.setText("")
            self._export_error_label.setText("Choose at least one format to export.")
            self._export_error_label.setVisible(True)
            return
        out_dir = self._export_dir_edit.text().strip() or "."
        try:
            results = export_all(self._app.engine, self._plan_id, out_dir, formats=tuple(formats))
        except (OSError, ValueError) as error:
            self._export_results_label.setText("")
            self._export_error_label.setText(str(error))
            self._export_error_label.setVisible(True)
            return
        self._export_error_label.setText("")
        self._export_error_label.setVisible(False)
        self._export_results_label.setText("Exported:\n" + "\n".join(str(r.path) for r in results))
        self.show_plan(self._plan_id)

    def _on_add_note_clicked(self) -> None:
        """Add a plan note from the Overview note field."""
        if self._plan_id is None:
            return
        body = self._note_edit.text().strip()
        if not body:
            return
        note_io.add_note(
            self._app.engine,
            subject_type="plan",
            subject_id=str(self._plan_id),
            body=body,
            author=config_module.default_author(self._app.config_manager),
        )
        self._note_edit.clear()
        self.show_plan(self._plan_id)

    def _add_rounds_note(self, row: int) -> None:
        """Prompt for and save a step note for the Rounds table's ``row``."""
        if not (0 <= row < len(self._round_step_ids) and self._round_step_ids[row]):
            return
        body, ok = QInputDialog.getText(self, "Add note", "Step note:")
        if not ok or not body.strip():
            return
        note_io.add_note(
            self._app.engine,
            subject_type="step",
            subject_id=str(self._round_step_ids[row]),
            body=body.strip(),
            author=config_module.default_author(self._app.config_manager),
        )
        if self._plan_id is not None:
            self.show_plan(self._plan_id)

    def _on_rounds_note_clicked(self) -> None:
        """Add a note to the Rounds tab's selected step."""
        self._add_rounds_note(self._rounds_table.currentRow())

    def _on_rounds_item_double_clicked(self, item: Any) -> None:
        """Adding a note by double-clicking the Notes cell of a Rounds row."""
        if item is None or item.column() != 6:
            return
        self._add_rounds_note(item.row())

    def _on_record_outcome_clicked(self) -> None:
        """Open the result dialog for the next open final variant (else the first open step)."""
        if self._plan_id is None:
            return
        engine = self._app.engine
        steps = plan_io.current_version_steps(engine, self._plan_id)
        if not steps:
            return
        open_steps = [s for s in steps if s.status in ("planned", "running", "failed", "partial")]
        # Only final variants are sequenced, so offer an open final variant first.
        final_ids = {t.variant_id for t in plan_io.list_targets(engine, self._plan_id)}
        target = next((s for s in open_steps if s.child_variant_id in final_ids), None)
        target = target or next(iter(open_steps), steps[0])
        if target.id is not None:
            self._open_outcome_dialog(target.id)

    def _on_rounds_outcome_clicked(self) -> None:
        """Open the outcome dialog for the Rounds tab's selected row."""
        row = self._rounds_table.currentRow()
        if 0 <= row < len(self._round_step_ids) and self._round_step_ids[row]:
            self._open_outcome_dialog(self._round_step_ids[row])

    def _on_node_selected(self, node_id: str) -> None:
        """Show details for the clicked graph node."""
        self._selected_node_id = node_id
        if self._graph is None:
            return
        node = next((n for n in self._graph.nodes if n.node_id == node_id), None)
        if node is None:
            return
        mutations = ", ".join(node.mutations) if node.mutations else "—"
        self._node_details.setText(
            f"{node.label}\nMutations: {mutations}\nRound: {node.round_number}\nStatus: {node.status}"
        )
        self._amend_node_button.setEnabled(node.node_id in self._failed_nodes)
        self._branch_node_button.setEnabled(True)

    def _set_status(self, status: str) -> None:
        """Change the plan's lifecycle status and reload."""
        if self._plan_id is None:
            return
        plan_io.update_plan_status(self._app.engine, self._plan_id, status)
        self.show_plan(self._plan_id)

    def _open_replan(self) -> None:
        """Open the re-plan dialog for the current plan and reload on accept."""
        if self._plan_id is None:
            return
        from primut.gui.dialogs import RePlanDialog

        dialog = RePlanDialog(self._app, self._plan_id, self)
        self._replan_dialog = dialog
        dialog.accepted.connect(lambda: self.show_plan(self._plan_id) if self._plan_id is not None else None)
        dialog.show()


__all__: list[str] = ["PlanDetailPage"]
