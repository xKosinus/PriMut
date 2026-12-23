"""
Primer editor window: edit designed primers one base at a time.

Left: a filterable list of every primer of the plan (edited ones are
highlighted). Right: the selected primer with ``+ Add`` / ``- Remove`` buttons
for each end; added bases are read from the plan's template plasmid.

Edits are a *draft*: nothing is written until **Save to plan** is pressed, and
closing the window with unsaved edits asks what to do. Saving replaces the
stored primer pairs of the affected steps (marked ``manual``).
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QBrush, QColor, QFont, QKeySequence, QShortcut, QTextCharFormat, QTextCursor
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QTextEdit,
    QVBoxLayout,
    QWidget,
)

from primut.planning.primer_edit import apply_primer_edit, mutated_positions, next_template_base

if TYPE_CHECKING:
    from primut.gui.pages.primer_page import PrimerRow
    from primut.planning.model import PrimerPair

_COLS = ("Edited", "Primer Name", "Len", "Tm (°C)", "GC (%)", "Warnings")
_COL_MARK, _COL_NAME, _COL_LEN, _COL_TM, _COL_GC, _COL_WARN = range(6)
_EDIT_ALPHA = 70


class PrimerEditorDialog(QDialog):
    """Edit the primers of one plan; changes stay a draft until saved."""

    saved = Signal()
    """Emitted after the edits were written to the plan."""

    def __init__(
        self,
        parent: QWidget | None,
        app: Any,
        plan_id: int,
        rows: list[PrimerRow],
        pairs: dict[int, tuple[PrimerPair, ...]],
        templates: dict[int, str],
        *,
        circular: bool = False,
        initial: int = 0,
    ) -> None:
        """
        Create the editor.

        :param parent: parent widget.
        :param app: the main application (engine, palette).
        :param plan_id: the plan whose steps are edited.
        :param rows: one :class:`PrimerRow` per primer (forward/reverse) with step ids.
        :param pairs: ``{step_id: stored primer pairs}``.
        :param templates: ``{step_id: parent construct sequence}``, used to look up next bases and mutations.
        :param circular: whether the template is circular.
        :param initial: index into ``rows`` to show first.
        """
        super().__init__(parent)
        self.setWindowTitle("Primer Editor")
        self.resize(1100, 640)
        self._app = app
        self._plan_id = plan_id
        self._rows = list(rows)
        self._original = dict(pairs)
        self._draft = dict(pairs)
        self._templates = dict(templates)
        self._circular = circular
        self._current = -1
        self._loading = False

        splitter = QSplitter(Qt.Orientation.Horizontal, self)
        splitter.addWidget(self._build_list())
        splitter.addWidget(self._build_editor())
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([480, 620])
        layout = QVBoxLayout(self)
        layout.addWidget(splitter)

        QShortcut(QKeySequence("Ctrl+Left"), self).activated.connect(self.previous_primer)
        QShortcut(QKeySequence("Ctrl+Right"), self).activated.connect(self.next_primer)
        QShortcut(QKeySequence("Ctrl+S"), self).activated.connect(self.save)

        self._fill_table()
        if self._rows:
            self.select_primer(min(max(initial, 0), len(self._rows) - 1))

    # ------------------------------------------------------------------ UI

    def _build_list(self) -> QWidget:
        box = QWidget(self)
        lay = QVBoxLayout(box)
        lay.setContentsMargins(0, 0, 0, 0)
        filters = QHBoxLayout()
        self._filter = QLineEdit()
        self._filter.setPlaceholderText("Filter by name, mutation, sequence…")
        self._filter.setClearButtonEnabled(True)
        self._filter.textChanged.connect(self._apply_filter)
        self._warn_only = QCheckBox("Warnings only")
        self._warn_only.toggled.connect(self._apply_filter)
        self._edited_only = QCheckBox("Edited only")
        self._edited_only.toggled.connect(self._apply_filter)
        filters.addWidget(self._filter, stretch=1)
        filters.addWidget(self._warn_only)
        filters.addWidget(self._edited_only)
        lay.addLayout(filters)
        self._table = QTableWidget(0, len(_COLS))
        self._table.setHorizontalHeaderLabels(list(_COLS))
        self._table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self._table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self._table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self._table.verticalHeader().setVisible(False)
        header = self._table.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(_COL_NAME, QHeaderView.ResizeMode.Stretch)
        self._table.itemSelectionChanged.connect(self._on_table_selection)
        lay.addWidget(self._table, stretch=1)
        self._count = QLabel()
        lay.addWidget(self._count)
        return box

    def _build_editor(self) -> QWidget:
        box = QWidget(self)
        lay = QVBoxLayout(box)

        nav = QHBoxLayout()
        self._prev_btn = QPushButton("◄ Previous")
        self._prev_btn.clicked.connect(self.previous_primer)
        self._position = QLabel()
        self._next_btn = QPushButton("Next ►")
        self._next_btn.clicked.connect(self.next_primer)
        self._next_edited_btn = QPushButton("Next edited")
        self._next_edited_btn.clicked.connect(self.next_edited)
        nav.addWidget(self._prev_btn)
        nav.addWidget(self._position, stretch=1, alignment=Qt.AlignmentFlag.AlignCenter)
        nav.addWidget(self._next_btn)
        nav.addWidget(self._next_edited_btn)
        lay.addLayout(nav)

        self._name = QLabel()
        name_font = QFont()
        name_font.setBold(True)
        self._name.setFont(name_font)
        self._info = QLabel()
        lay.addWidget(self._name)
        lay.addWidget(self._info)

        body = QHBoxLayout()
        self._left_next = QLabel("Next: —")
        self._right_next = QLabel("Next: —")
        body.addLayout(self._end_column("5' end", self._left_next, "5prime"))
        self._sequence = QPlainTextEdit()
        mono = QFont("Courier")
        mono.setStyleHint(QFont.StyleHint.Monospace)
        mono.setPointSize(13)
        self._sequence.setFont(mono)
        self._sequence.setAccessibleName("Primer sequence")
        self._sequence.textChanged.connect(self._on_sequence_typed)
        body.addWidget(self._sequence, stretch=1)
        body.addLayout(self._end_column("3' end", self._right_next, "3prime"))
        lay.addLayout(body, stretch=1)

        self._status = QLabel("Edits stay a draft until you save them to the plan.")
        self._status.setWordWrap(True)
        lay.addWidget(self._status)
        buttons = QHBoxLayout()
        self._reset_btn = QPushButton("Reset current")
        self._reset_btn.clicked.connect(self.reset_current)
        self._save_btn = QPushButton("Save to plan")
        self._save_btn.clicked.connect(self.save)
        close = QPushButton("Close")
        close.clicked.connect(self.close)
        buttons.addWidget(self._reset_btn)
        buttons.addStretch(1)
        buttons.addWidget(self._save_btn)
        buttons.addWidget(close)
        lay.addLayout(buttons)
        return box

    def _end_column(self, title: str, next_label: QLabel, end: str) -> QVBoxLayout:
        col = QVBoxLayout()
        col.addWidget(QLabel(title), alignment=Qt.AlignmentFlag.AlignHCenter)
        remove = QPushButton("− Remove")
        remove.clicked.connect(lambda: self.remove_base(end))
        add = QPushButton("+ Add")
        add.clicked.connect(lambda: self.add_base(end))
        remove.setAccessibleName(f"Remove base at {title}")
        add.setAccessibleName(f"Add base at {title}")
        col.addWidget(remove)
        col.addWidget(next_label, alignment=Qt.AlignmentFlag.AlignHCenter)
        col.addWidget(add)
        col.addStretch(1)
        return col

    # ------------------------------------------------------------ data access

    def _pair(self, index: int) -> PrimerPair:
        row = self._rows[index]
        return self._draft[row.step_id][row.pair_index]  # type: ignore[index]

    def _template_for(self, index: int) -> str:
        """Return the parent construct sequence of list row ``index`` (empty if unknown)."""
        return self._templates.get(self._rows[index].step_id, "")  # type: ignore[arg-type]

    def mutated_indices(self, index: int) -> set[int]:
        """Return the primer positions of row ``index`` that differ from its parent construct."""
        return mutated_positions(self.sequence_of(index), self._template_for(index), circular=self._circular)

    def sequence_of(self, index: int) -> str:
        """Return the draft sequence of list row ``index``."""
        pair = self._pair(index)
        return pair.forward if self._rows[index].side == "fwd" else pair.reverse

    def _original_sequence(self, index: int) -> str:
        row = self._rows[index]
        pair = self._original[row.step_id][row.pair_index]  # type: ignore[index]
        return pair.forward if row.side == "fwd" else pair.reverse

    def is_edited(self, index: int) -> bool:
        """Return whether row ``index`` differs from what is stored in the plan."""
        return self.sequence_of(index) != self._original_sequence(index)

    @property
    def dirty(self) -> bool:
        """Return whether any primer differs from the stored plan."""
        return any(self.is_edited(i) for i in range(len(self._rows)))

    def edited_count(self) -> int:
        """Return how many primers are edited."""
        return sum(self.is_edited(i) for i in range(len(self._rows)))

    @property
    def current_index(self) -> int:
        """Return the list row currently loaded in the editor."""
        return self._current

    # ------------------------------------------------------------------ table

    def _fill_table(self) -> None:
        self._table.setRowCount(len(self._rows))
        for index in range(len(self._rows)):
            self._update_row(index)
        self._apply_filter()

    def _update_row(self, index: int) -> None:
        row = self._rows[index]
        pair = self._pair(index)
        seq = self.sequence_of(index)
        fwd = row.side == "fwd"
        values = [
            "●" if self.is_edited(index) else "",
            row.name,
            str(len(seq)),
            f"{pair.forward_tm if fwd else pair.reverse_tm:.1f}",
            f"{pair.forward_gc if fwd else pair.reverse_gc:.1f}",
            "; ".join(pair.warnings),
        ]
        tint = QColor(self._app.active_palette.warning)
        tint.setAlpha(_EDIT_ALPHA)
        for col, value in enumerate(values):
            item = QTableWidgetItem(value)
            if col in (_COL_LEN, _COL_TM, _COL_GC):
                item.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
            if self.is_edited(index):
                item.setBackground(QBrush(tint))
            self._table.setItem(index, col, item)
        name_item = self._table.item(index, _COL_NAME)
        if name_item is not None:
            name_item.setToolTip(f"{row.step}\nMutations: {row.mutations}")

    def _apply_filter(self) -> None:
        text = self._filter.text().strip().lower()
        shown = 0
        for index, row in enumerate(self._rows):
            haystack = " ".join([row.name, row.mutations, row.step, self.sequence_of(index)]).lower()
            visible = text in haystack
            if self._warn_only.isChecked():
                visible = visible and bool(self._pair(index).warnings)
            if self._edited_only.isChecked():
                visible = visible and self.is_edited(index)
            self._table.setRowHidden(index, not visible)
            shown += visible
        self._count.setText(f"{shown} of {len(self._rows)} primers · {self.edited_count()} edited")

    def visible_rows(self) -> list[int]:
        """Return the list rows that pass the current filter."""
        return [i for i in range(len(self._rows)) if not self._table.isRowHidden(i)]

    def _on_table_selection(self) -> None:
        selected = self._table.selectedIndexes()
        if selected and selected[0].row() != self._current:
            self.select_primer(selected[0].row())

    # ------------------------------------------------------------- navigation

    def select_primer(self, index: int) -> None:
        """Load list row ``index`` into the editor."""
        if not 0 <= index < len(self._rows):
            return
        self._current = index
        self._table.blockSignals(True)
        self._table.selectRow(index)
        name_item = self._table.item(index, _COL_NAME)
        if name_item is not None:
            self._table.scrollToItem(name_item)
        self._table.blockSignals(False)
        row = self._rows[index]
        self._name.setText(row.name)
        direction = "Forward" if row.side == "fwd" else "Reverse"
        self._position.setText(f"Primer {index + 1} of {len(self._rows)} ({direction})")
        self._set_sequence_text(self.sequence_of(index))
        self._refresh_info()

    def _step(self, delta: int) -> None:
        candidates = self.visible_rows() or list(range(len(self._rows)))
        later = [i for i in candidates if (i - self._current) * delta > 0]
        if later:
            self.select_primer(min(later) if delta > 0 else max(later))

    def previous_primer(self) -> None:
        """Go to the previous visible primer."""
        self._step(-1)

    def next_primer(self) -> None:
        """Go to the next visible primer."""
        self._step(1)

    def next_edited(self) -> None:
        """Go to the next edited primer (wrapping around)."""
        order = list(range(self._current + 1, len(self._rows))) + list(range(0, self._current))
        for index in order:
            if self.is_edited(index):
                self.select_primer(index)
                return
        self._say("No other edited primer.", "warning")

    # ---------------------------------------------------------------- editing

    def _set_sequence_text(self, text: str) -> None:
        self._loading = True
        self._sequence.setPlainText(text)
        self._loading = False

    def _clean_text(self) -> str:
        return "".join(self._sequence.toPlainText().split()).upper()

    def _on_sequence_typed(self) -> None:
        if self._loading or self._current < 0:
            return
        text = self._clean_text()
        if text and set(text) <= set("ACGT"):
            self._commit(text)
        else:
            self._say("Only A, C, G and T are allowed (and the primer cannot be empty).", "error")

    def _commit(self, sequence: str) -> None:
        """Store ``sequence`` for the current row in the draft and refresh."""
        row = self._rows[self._current]
        pairs = list(self._draft[row.step_id])  # type: ignore[index]
        stored = self._original[row.step_id][row.pair_index]  # type: ignore[index]
        edited = apply_primer_edit(pairs[row.pair_index], row.side, sequence)  # type: ignore[arg-type]
        # Back to the stored sequences on both sides: keep the stored pair untouched (not "manual").
        same = (edited.forward, edited.reverse) == (stored.forward, stored.reverse)
        pairs[row.pair_index] = stored if same else edited
        self._draft[row.step_id] = tuple(pairs)  # type: ignore[index]
        # The pair's other primer shares the warnings/Tm-difference: refresh both rows.
        for index, other in enumerate(self._rows):
            if other.step_id == row.step_id and other.pair_index == row.pair_index:
                self._update_row(index)
        self._refresh_info()
        self._apply_filter()

    def _refresh_info(self) -> None:
        index = self._current
        seq = self.sequence_of(index)
        pair = self._pair(index)
        fwd = self._rows[index].side == "fwd"
        tm = pair.forward_tm if fwd else pair.reverse_tm
        gc = pair.forward_gc if fwd else pair.reverse_gc
        tm_text = f"{tm:.1f} °C" if tm > 0 else "0.0 °C (primer3 unavailable)"
        edited = "  ·  edited (not saved)" if self.is_edited(index) else ""
        mutated = self.mutated_indices(index)
        diff = f"  ·  {len(mutated)} base(s) differ from parent (red)" if mutated else ""
        self._info.setText(f"Tm {tm_text}  ·  GC {gc:.1f} %  ·  {len(seq)} bp{diff}{edited}")
        self._mark_mutations(mutated)
        left = next_template_base(seq, "5prime", self._template_for(index), circular=self._circular)
        right = next_template_base(seq, "3prime", self._template_for(index), circular=self._circular)
        self._left_next.setText(f"Next: {left}" if left else "Next: —")
        self._right_next.setText(f"Next: {right}" if right else "Next: —")
        self._save_btn.setEnabled(self.dirty)
        self._reset_btn.setEnabled(self.is_edited(index))

    def _mark_mutations(self, positions: set[int]) -> None:
        """Show the bases at ``positions`` (indices into the primer) in bold error red."""
        selections: list[QTextEdit.ExtraSelection] = []
        fmt = QTextCharFormat()
        fmt.setForeground(QColor(self._app.active_palette.error))
        fmt.setFontWeight(QFont.Weight.Bold)
        index = -1
        for offset, char in enumerate(self._sequence.toPlainText()):
            if char.isspace():
                continue
            index += 1
            if index in positions:
                cursor = self._sequence.textCursor()
                cursor.setPosition(offset)
                cursor.setPosition(offset + 1, QTextCursor.MoveMode.KeepAnchor)
                selection = QTextEdit.ExtraSelection()
                selection.cursor = cursor
                selection.format = fmt
                selections.append(selection)
        self._sequence.setExtraSelections(selections)

    def add_base(self, end: str) -> None:
        """Extend the current primer at ``end`` with the next template base."""
        seq = self.sequence_of(self._current)
        base = next_template_base(seq, end, self._template_for(self._current), circular=self._circular)  # type: ignore[arg-type]
        if not base:
            self._say("Cannot determine the next base from the template.", "error")
            return
        new = base + seq if end == "5prime" else seq + base
        self._apply(new, f"Added {base} to {_end_name(end)} end.", "ok")

    def remove_base(self, end: str) -> None:
        """Trim one base from the current primer at ``end``."""
        seq = self.sequence_of(self._current)
        if len(seq) <= 1:
            self._say("Cannot remove: the primer would be empty.", "error")
            return
        removed = seq[0] if end == "5prime" else seq[-1]
        new = seq[1:] if end == "5prime" else seq[:-1]
        self._apply(new, f"Removed {removed} from {_end_name(end)} end.", "warning")

    def _apply(self, sequence: str, message: str, level: str) -> None:
        self._commit(sequence)
        self._set_sequence_text(sequence)
        self._say(message, level)

    def reset_current(self) -> None:
        """Restore the current primer to what is stored in the plan."""
        original = self._original_sequence(self._current)
        self._commit(original)
        self._set_sequence_text(original)
        self._say("Primer reset to the saved version.", "ok")

    def _say(self, message: str, level: str) -> None:
        palette = self._app.active_palette
        colour = {"ok": palette.success, "warning": palette.warning, "error": palette.error}.get(level, palette.fg)
        self._status.setStyleSheet(f"color: {colour};")
        self._status.setText(message)

    # ----------------------------------------------------------------- saving

    def save(self) -> bool:
        """Write all edited pairs to the plan; return ``True`` on success."""
        if not self.dirty:
            self._say("No changes to save.", "warning")
            return True
        from primut.io import plan_io

        changed = [step_id for step_id, pairs in self._draft.items() if pairs != self._original[step_id]]
        try:
            for step_id in changed:
                plan_io.update_step_primers(self._app.engine, step_id, self._draft[step_id])
        except Exception as error:
            self._say(f"Could not save: {error}", "error")
            return False
        self._original = dict(self._draft)
        for index in range(len(self._rows)):
            self._update_row(index)
        self._refresh_info()
        self._apply_filter()
        self._say(f"Saved {len(changed)} step(s) to the plan.", "ok")
        self.saved.emit()
        return True

    def _ask_unsaved(self) -> QMessageBox.StandardButton:
        """Ask what to do with unsaved edits (overridable in tests)."""
        return QMessageBox.question(
            self,
            "Unsaved primer edits",
            f"{self.edited_count()} primer(s) were edited but not saved to the plan.",
            QMessageBox.StandardButton.Save | QMessageBox.StandardButton.Discard | QMessageBox.StandardButton.Cancel,
            QMessageBox.StandardButton.Save,
        )

    def closeEvent(self, event: Any) -> None:
        """Offer to save edits before closing."""
        if self.dirty:
            answer = self._ask_unsaved()
            if answer == QMessageBox.StandardButton.Cancel or (
                answer == QMessageBox.StandardButton.Save and not self.save()
            ):
                event.ignore()
                return
        event.accept()

    def reject(self) -> None:
        """Route Esc through :meth:`closeEvent` so unsaved edits are not lost."""
        self.close()


def _end_name(end: str) -> str:
    return "5'" if end == "5prime" else "3'"
