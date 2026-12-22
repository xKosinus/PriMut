"""Shared target table widget: paste text plus an editable label/mutations table."""

from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QHBoxLayout,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from primut.planning.model import TargetVariant
from primut.planning.mutations import parse_target_list


class TargetTableWidget(QWidget):
    """Paste a target list or edit rows; parses into :class:`TargetVariant`s."""

    targetsChanged = Signal()
    """Emitted whenever the target text or table changes."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the empty target table widget."""
        super().__init__(parent)
        self._targets: list[TargetVariant] = []
        self._errors: list[str] = []
        self._lines: list[str] = []
        self._pending_line: int | None = None
        self._updating = False
        self._text = QPlainTextEdit(self)
        self._text.setPlaceholderText(
            "One target variant per line, e.g. N123G,L58A or V2: N123G L58A\n# comments and blank lines are ignored"
        )
        self._text.setMinimumHeight(120)
        self._table = QTableWidget(0, 2, self)
        self._table.setHorizontalHeaderLabels(["Label", "Mutations"])
        self._add_button = QPushButton("Add row", self)
        self._remove_button = QPushButton("Remove row", self)
        self._add_button.clicked.connect(self._add_row)
        self._remove_button.clicked.connect(self._remove_row)
        buttons = QHBoxLayout()
        buttons.addWidget(self._add_button)
        buttons.addWidget(self._remove_button)
        buttons.addStretch(1)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(QLabel("Target mutations (optional for a draft)", self))
        layout.addWidget(self._text)
        layout.addLayout(buttons)
        layout.addWidget(self._table)
        self._text.textChanged.connect(self._on_text_changed)
        self._table.itemChanged.connect(self._on_item_changed)

    # --------------------------------------------------------------- parsing

    def _parse(self) -> None:
        """Re-parse the paste lines into targets or errors."""
        try:
            self._targets = parse_target_list(self._text.toPlainText())
            self._errors = []
        except ValueError as error:
            self._targets = []
            self._errors = [str(error)]

    def _on_text_changed(self) -> None:
        """Handle a paste-text edit."""
        if self._updating:
            return
        self._lines = self._text.toPlainText().splitlines()
        self._pending_line = None
        self._parse()
        self._fill_table()
        self.targetsChanged.emit()

    def _on_item_changed(self, _item: QTableWidgetItem) -> None:
        """Apply a table edit back to the paste text (blank rows are kept while empty)."""
        if self._updating:
            return
        rows: list[str] = []
        for row in range(self._table.rowCount()):
            label_item = self._table.item(row, 0)
            mutations_item = self._table.item(row, 1)
            label = label_item.text().strip() if label_item is not None else ""
            mutations = mutations_item.text().strip() if mutations_item is not None else ""
            if not mutations and not label:
                rows.append("")
                continue
            rows.append(f"{label}: {mutations}" if label else mutations)
        self._updating = True
        self._text.setPlainText("\n".join(rows))
        self._updating = False
        self._lines = list(rows)
        self._parse()
        self.targetsChanged.emit()

    def _fill_table(self) -> None:
        """Mirror the raw lines (including pending empty rows) into the editable table."""
        self._updating = True
        self._table.setRowCount(len(self._lines))
        for row, line in enumerate(self._lines):
            try:
                parsed = parse_target_list(line) if line.strip() else []
            except ValueError:
                parsed = []
            label = parsed[0].label if parsed else ""
            mutations = ",".join(parsed[0].mutations) if parsed else line.strip()
            self._table.setItem(row, 0, QTableWidgetItem(label))
            self._table.setItem(row, 1, QTableWidgetItem(mutations))
        self._updating = False

    def _add_row(self) -> None:
        """Append a new empty target row; mutations picked afterwards go into this row."""
        lines = list(self._lines) if self._lines else self._text.toPlainText().splitlines()
        lines.append("")
        self._lines = lines
        self._pending_line = len(lines) - 1
        self._updating = True
        self._text.setPlainText("\n".join(lines))
        self._updating = False
        self._parse()
        self._fill_table()
        self.targetsChanged.emit()

    def append_mutation(self, mutation: str) -> None:
        """Append a picked mutation to the pending (new) row, or the last variant line."""
        lines = list(self._lines) if self._lines else self._text.toPlainText().splitlines()
        index = self._pending_line if self._pending_line is not None and self._pending_line < len(lines) else None
        if index is None:
            non_empty = [i for i, line in enumerate(lines) if line.strip()]
            index = non_empty[-1] if non_empty else len(lines)
            if index == len(lines):
                lines.append("")
        current = lines[index].strip()
        if mutation not in [token.strip() for token in current.split(",") if token.strip()]:
            lines[index] = f"{current}, {mutation}" if current else mutation
        self._lines = lines
        self._updating = True
        self._text.setPlainText("\n".join(lines))
        self._updating = False
        self._parse()
        self._fill_table()
        self.targetsChanged.emit()

    def _remove_row(self) -> None:
        """Remove the selected row (or the last row) from the table and text."""
        row = self._table.currentRow()
        if row < 0 and self._table.rowCount():
            row = self._table.rowCount() - 1
        if row < 0:
            return
        lines = list(self._lines) if self._lines else self._text.toPlainText().splitlines()
        if 0 <= row < len(lines):
            del lines[row]
        self._lines = lines
        self._pending_line = None
        self._updating = True
        self._text.setPlainText("\n".join(lines))
        self._updating = False
        self._parse()
        self._fill_table()
        self.targetsChanged.emit()

    # -------------------------------------------------------------- readback

    def text(self) -> str:
        """Return the paste text."""
        return self._text.toPlainText()

    def set_text(self, text: str) -> None:
        """Set the paste text and re-parse."""
        self._lines = text.splitlines()
        self._pending_line = None
        self._updating = True
        self._text.setPlainText(text)
        self._updating = False
        self._parse()
        self._fill_table()
        self.targetsChanged.emit()

    def targets(self) -> list[TargetVariant]:
        """Return the parsed target variants (empty when invalid)."""
        return list(self._targets)

    def set_targets(self, targets: list[TargetVariant]) -> None:
        """Fill the paste text from ``targets`` (one line per target)."""
        lines = [f"{t.label}: {','.join(t.mutations)}" if t.label else ",".join(t.mutations) for t in targets]
        self.set_text("\n".join(lines))

    def validation_errors(self) -> list[str]:
        """Return parse error messages (empty when valid)."""
        return list(self._errors)

    def is_valid(self) -> bool:
        """Return ``True`` when the text parses cleanly."""
        return not self._errors


__all__: list[str] = ["TargetTableWidget"]
