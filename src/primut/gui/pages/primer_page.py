"""Primer List page: display designed primer sets of saved plans (with GC/Tm status)."""

from __future__ import annotations

from dataclasses import dataclass, replace
from html import escape
from pathlib import Path
from typing import TYPE_CHECKING, Any

from PySide6.QtCore import Qt
from PySide6.QtGui import QAbstractTextDocumentLayout, QBrush, QColor, QFont, QPalette, QTextDocument
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPushButton,
    QStackedWidget,
    QStyle,
    QStyledItemDelegate,
    QStyleOptionViewItem,
    QTableWidget,
    QTableWidgetItem,
    QWidget,
)

from primut.gui.widgets import PlaceholderTextEdit, ScrollableFrame

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


#: Primer list views offered in the view selector (the first one is the default).
VIEW_TABLE = "Table"
VIEW_RAW = "Raw"
VIEW_CHOICES: tuple[str, ...] = (VIEW_TABLE, VIEW_RAW)

#: Column headers of the tabular primer overview.
TABLE_HEADERS: tuple[str, ...] = (
    "Round",
    "Step",
    "Primer Name",
    "Primer Sequence",
    "Length",
    "Tm (°C)",
    "Overlap Tm (°C)",
    "GC (%)",
    "Mutations",
    "Warnings",
)

_COL_SEQUENCE = 3
_COL_LENGTH = 4
_COL_TM = 5
_COL_OVERLAP_TM = 6
_COL_GC = 7

#: Row height (in pixels) of the tabular view.
_TABLE_MIN_HEIGHT = 320


#: Item data role holding the primer positions that differ from the parent construct.
MUTATED_ROLE = Qt.ItemDataRole.UserRole + 1


class MutationDelegate(QStyledItemDelegate):
    """Paint a primer sequence with the mutated bases in bold error red."""

    def __init__(self, parent: QWidget, error_colour: str) -> None:
        """
        Create the delegate.

        :param parent: the owning widget.
        :param error_colour: CSS colour used for mutated bases.
        """
        super().__init__(parent)
        self._error = error_colour

    def set_error_colour(self, colour: str) -> None:
        """Change the colour used for mutated bases (theme switch)."""
        self._error = colour

    def _document(self, option: QStyleOptionViewItem, text: str, mutated: set[int], colour: str) -> QTextDocument:
        spans = "".join(
            f'<span style="color:{self._error};font-weight:bold">{escape(c)}</span>' if i in mutated else escape(c)
            for i, c in enumerate(text)
        )
        document = QTextDocument()
        document.setDefaultFont(option.font)
        document.setDocumentMargin(0)
        document.setHtml(f'<span style="color:{colour};white-space:pre">{spans}</span>')
        return document

    def paint(self, painter: Any, option: QStyleOptionViewItem, index: Any) -> None:
        """Paint the cell; fall back to the default for rows without marks."""
        mutated = set(index.data(MUTATED_ROLE) or ())
        if not mutated:
            super().paint(painter, option, index)
            return
        opt = QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        text = opt.text
        opt.text = ""
        style = opt.widget.style() if opt.widget else None
        if style is not None:
            style.drawControl(QStyle.ControlElement.CE_ItemViewItem, opt, painter, opt.widget)
        selected = bool(opt.state & QStyle.StateFlag.State_Selected)
        group = QPalette.ColorRole.HighlightedText if selected else QPalette.ColorRole.Text
        document = self._document(opt, text, mutated, opt.palette.color(group).name())
        painter.save()
        painter.translate(opt.rect.left() + 4, opt.rect.top() + (opt.rect.height() - document.size().height()) / 2)
        document.documentLayout().draw(painter, QAbstractTextDocumentLayout.PaintContext())
        painter.restore()


@dataclass(frozen=True)
class PrimerRow:
    """One primer (forward or reverse) as shown in the tabular overview."""

    round_label: str
    step: str
    name: str
    sequence: str
    tm: float
    gc: float
    mutations: str
    warnings: str = ""
    step_id: int | None = None
    pair_index: int = 0
    side: str = ""
    mutated: tuple[int, ...] = ()
    overlap_tm: float = 0.0


def gc_band(gc: float) -> str:
    """
    Classify a GC percentage the way the primer generator does.

    :param gc: the GC content in percent.
    :return: ``"optimal"`` (40-60 %), ``"acceptable"`` (60-70 %) or ``"warning"``.
    """
    if 40 <= gc <= 60:
        return "optimal"
    if 60 < gc <= 70:
        return "acceptable"
    return "warning"


class PrimerPage(ScrollableFrame):
    """
    List the designed primer sets (from the selected plan's steps) with Tm and GC status.

    The list can be switched between a tabular overview (default) and the raw text view.
    """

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
        self._rows: list[PrimerRow] = []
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
        edit = QPushButton("Edit Primers")
        edit.setToolTip("Open the primer editor on the selected primer (or double-click a row)")
        edit.clicked.connect(lambda: self.open_editor())
        self._view_combo = QComboBox()
        self._view_combo.addItems(list(VIEW_CHOICES))
        self._view_combo.setCurrentText(VIEW_TABLE)
        self._view_combo.setAccessibleName("Primer list view")
        self._view_combo.currentIndexChanged.connect(self._on_view_changed)
        ctrl.addWidget(QLabel("Plan"))
        ctrl.addWidget(self._plan_combo, stretch=1)
        ctrl.addWidget(QLabel("View"))
        ctrl.addWidget(self._view_combo)
        ctrl.addWidget(refresh)
        ctrl.addWidget(copy)
        ctrl.addWidget(edit)
        ctrl.addStretch(1)
        layout.addWidget(controls)

        self._table = QTableWidget(0, len(TABLE_HEADERS), self)
        self._table.setHorizontalHeaderLabels(list(TABLE_HEADERS))
        self._table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self._table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self._table.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self._table.verticalHeader().setVisible(False)
        self._mutation_delegate = MutationDelegate(self._table, self._app.active_palette.error)
        self._table.setItemDelegateForColumn(_COL_SEQUENCE, self._mutation_delegate)
        self._table.cellDoubleClicked.connect(lambda row, _col: self.open_editor(row))
        self._table.setMinimumHeight(_TABLE_MIN_HEIGHT)
        header = self._table.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(_COL_SEQUENCE, QHeaderView.ResizeMode.Stretch)

        self._list = PlaceholderTextEdit(placeholder="No primer sets yet.")
        self._list.setReadOnly(True)
        self._list.setMinimumHeight(_TABLE_MIN_HEIGHT)

        self._stack = QStackedWidget(self)
        self._stack.addWidget(self._table)
        self._stack.addWidget(self._list)
        layout.addWidget(self._stack)

        self.refresh()

    # ------------------------------------------------------------- readback

    def plan_choices(self) -> list[str]:
        """Return the plan names listed in the plan selector."""
        return [self._plan_combo.itemText(i) for i in range(self._plan_combo.count())]

    def view_mode(self) -> str:
        """Return the currently selected view (``"Table"`` or ``"Raw"``)."""
        return self._view_combo.currentText()

    def set_view_mode(self, mode: str) -> None:
        """
        Switch between the tabular and the raw view.

        :param mode: one of :data:`VIEW_CHOICES`; unknown values are ignored.
        """
        if mode in VIEW_CHOICES:
            self._view_combo.setCurrentText(mode)

    def table_row_count(self) -> int:
        """Return how many primer rows the tabular view shows."""
        return self._table.rowCount()

    def _on_view_changed(self) -> None:
        """Show the table or the raw text depending on the view selector."""
        self._stack.setCurrentWidget(self._table if self.view_mode() == VIEW_TABLE else self._list)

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
        self._set_rows([])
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
        self._set_rows(
            [
                row
                for ps in primer_sets
                for row in (
                    PrimerRow(
                        "",
                        ps.set_id,
                        f"{ps.set_id}_Fwd",
                        ps.forward_primer,
                        ps.forward_tm,
                        ps.forward_gc_content,
                        "",
                        overlap_tm=ps.overlap_tm,
                    ),
                    PrimerRow(
                        "",
                        ps.set_id,
                        f"{ps.set_id}_Rev",
                        ps.reverse_primer,
                        ps.reverse_tm,
                        ps.reverse_gc_content,
                        "",
                        overlap_tm=ps.overlap_tm,
                    ),
                )
            ]
        )
        self._list.set_content("\n".join(lines))

    def _display_graph_primers(self, graph: Any) -> None:
        """Show the primer pairs designed for each step of a plan graph."""
        labels = {node.node_id: node.label for node in graph.nodes}
        lines: list[str] = []
        rows: list[PrimerRow] = []
        children: list[str] = []
        count = 0
        step_ids = self._step_ids(graph)
        for step_index, step in enumerate(graph.steps):
            child = labels.get(step.child_key, step.child_key)
            parent = labels.get(step.parent_key, step.parent_key) if step.parent_key is not None else graph.root.label
            mutations = ", ".join(step.mutations_added)
            if not step.primers:
                reason = "manual primer design needed" if step.needs_manual_design else "no primers designed"
                lines.append(f"Round {step.round_number} · {parent} → {child} ({mutations}): {reason}")
                continue
            lines.append(f"Round {step.round_number} · {parent} → {child} ({mutations}):")
            for pair_index, pair in enumerate(step.primers):
                count += 1
                pair_rows = self._rows_for_pair(
                    step.round_number, f"{parent} → {child}", child, pair, step_ids[step_index], pair_index
                )
                rows.extend(pair_rows)
                children.extend([child] * len(pair_rows))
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
        self._set_rows(self._mark_mutations(self._disambiguate_names(rows, children)))
        self._list.set_content("\n".join(lines))

    @staticmethod
    def _disambiguate_names(rows: list[PrimerRow], children: list[str]) -> list[PrimerRow]:
        """Prefix the construct name to primers whose name is shared by a different sequence."""
        sequences: dict[str, set[str]] = {}
        for row in rows:
            sequences.setdefault(row.name, set()).add(row.sequence)
        return [
            replace(row, name=f"{child}_{row.name}") if len(sequences[row.name]) > 1 else row
            for row, child in zip(rows, children, strict=True)
        ]

    def _mark_mutations(self, rows: list[PrimerRow]) -> list[PrimerRow]:
        """Return ``rows`` with the bases that differ from each step's parent construct marked."""
        from primut.io import plan_io
        from primut.planning.primer_edit import mutated_positions

        plan_id = self._plan_combo.currentData()
        try:
            templates, circular = plan_io.step_template_sequences(self._app.engine, int(plan_id))
        except Exception:
            return rows
        return [
            replace(
                row,
                mutated=tuple(
                    sorted(mutated_positions(row.sequence, templates.get(row.step_id, ""), circular=circular))
                ),
            )
            if row.step_id is not None
            else row
            for row in rows
        ]

    @staticmethod
    def _rows_for_pair(
        round_number: int,
        step: str,
        child: str,
        pair: Any,
        step_id: int | None = None,
        pair_index: int = 0,
    ) -> list[PrimerRow]:
        """Return the forward and reverse :class:`PrimerRow` of one designed primer pair."""
        warnings = "; ".join(pair.warnings)
        rows: list[PrimerRow] = []
        for side, suffix, tm, gc, sequence in (
            ("fwd", "Fwd", pair.forward_tm, pair.forward_gc, pair.forward),
            ("rev", "Rev", pair.reverse_tm, pair.reverse_gc, pair.reverse),
        ):
            covered = pair.covered_mutations(side)
            joined = "+".join(covered)
            base = joined or child
            rows.append(
                PrimerRow(
                    str(round_number),
                    step,
                    f"{base}_{suffix}",
                    sequence,
                    tm,
                    gc,
                    ", ".join(covered),
                    warnings,
                    step_id,
                    pair_index,
                    side,
                    overlap_tm=pair.overlap_tm,
                )
            )
        return rows

    def _step_ids(self, graph: Any) -> list[int | None]:
        """Return the database id of each graph step (same order), ``None`` if unavailable."""
        from primut.io import plan_io

        plan_id = self._plan_combo.currentData()
        try:
            steps = sorted(
                plan_io.current_version_steps(self._app.engine, int(plan_id)),
                key=lambda s: (s.round_number, s.order_in_round),
            )
        except Exception:
            steps = []
        if len(steps) != len(graph.steps):
            return [None] * len(graph.steps)
        return [step.id for step in steps]

    def open_editor(self, row: int | None = None) -> None:
        """
        Open the primer editor on ``row`` (default: the selected row, else the first).

        :param row: table row of the primer to start on.
        """
        from PySide6.QtWidgets import QMessageBox

        from primut.gui.pages.primer_editor import PrimerEditorDialog
        from primut.io import plan_io
        from primut.planning.primer_design import step_primers_from_json

        editable = [r for r in self._rows if r.step_id is not None]
        plan_id = self._plan_combo.currentData()
        if not editable or plan_id is None:
            QMessageBox.information(self, "Primer Editor", "There are no designed primers to edit in this plan.")
            return
        if row is None:
            selected = sorted({index.row() for index in self._table.selectedIndexes()})
            row = selected[0] if selected else 0
        start = self._rows[row] if 0 <= row < len(self._rows) else editable[0]
        initial = editable.index(start) if start in editable else 0
        templates, circular = plan_io.step_template_sequences(self._app.engine, int(plan_id))
        pairs = {
            step.id: step_primers_from_json(step.primer_set_json)[0]
            for step in plan_io.current_version_steps(self._app.engine, int(plan_id))
            if step.id is not None
        }
        dialog = PrimerEditorDialog(
            self,
            self._app,
            int(plan_id),
            editable,
            pairs,
            templates,
            circular=circular,
            initial=initial,
        )
        dialog.saved.connect(self.refresh)
        self._editor = dialog
        dialog.show()

    def _set_rows(self, rows: list[PrimerRow]) -> None:
        """Fill the tabular view; the GC cell is coloured by band and always shows its number."""
        self._rows = rows
        palette = self._app.active_palette
        self._mutation_delegate.set_error_colour(palette.error)
        band_colors = {"optimal": palette.success, "acceptable": palette.warning, "warning": palette.error}
        bold = QFont()
        bold.setBold(True)
        mono = QFont("Courier")
        mono.setStyleHint(QFont.StyleHint.Monospace)
        self._table.setRowCount(len(rows))
        for index, row in enumerate(rows):
            values = [
                row.round_label,
                row.step,
                row.name,
                row.sequence,
                str(len(row.sequence)),
                f"{row.tm:.1f}",
                f"{row.overlap_tm:.1f}" if row.overlap_tm else "",
                f"{row.gc:.1f}",
                row.mutations,
                row.warnings,
            ]
            for col, value in enumerate(values):
                item = QTableWidgetItem(value)
                if col == _COL_SEQUENCE:
                    item.setFont(mono)
                    item.setData(MUTATED_ROLE, list(row.mutated))
                    if row.mutated:
                        item.setToolTip(f"{len(row.mutated)} base(s) differ from the parent construct (red)")
                if col == _COL_GC:
                    band = gc_band(row.gc)
                    item.setBackground(QBrush(QColor(band_colors[band])))
                    item.setForeground(QBrush(QColor("#000000")))
                    item.setFont(bold)
                    item.setToolTip(f"GC content: {band}")
                if col in (_COL_TM, _COL_OVERLAP_TM, _COL_GC, _COL_LENGTH):
                    item.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                self._table.setItem(index, col, item)

    def table_text(self) -> str:
        """Return the selected table rows (all rows if none is selected) as tab-separated name + sequence."""
        selected = sorted({index.row() for index in self._table.selectedIndexes()})
        rows = [self._rows[i] for i in selected] if selected else self._rows
        return "\n".join(["Primer Name\tPrimer Sequence", *(f"{row.name}\t{row.sequence}" for row in rows)])

    def _copy(self) -> None:
        """Copy the selected table rows (table view) or the raw text (raw view) to the clipboard."""
        from PySide6.QtWidgets import QApplication

        clipboard = QApplication.clipboard()
        if clipboard is not None:
            as_table = self.view_mode() == VIEW_TABLE and bool(self._rows)
            clipboard.setText(self.table_text() if as_table else self._list.get_content())
