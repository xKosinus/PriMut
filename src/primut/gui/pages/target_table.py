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
        self._updating = False
        self._text = QPlainTextEdit(self)
        self._text.setPlaceholderText(
            "One target variant per line, e.g. N123G,L58A or V2: N123G L58A\n# comments and blank lines are ignored"
        )
        self._text.setMinimumHeight(120)
        self._table = QTableWidget(0, 2, self)
        self._table.setHorizontalHeaderLabels(["Label", "Mutations"])
        add_button = QPushButton("Add row", self)
        remove_button = QPushButton("Remove row", self)
        add_button.clicked.connect(self._add_row)
        remove_button.clicked.connect(self._remove_row)
        buttons = QHBoxLayout()
        buttons.addWidget(add_button)
        buttons.addWidget(remove_button)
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
        """Re-parse the pasted text into targets or errors."""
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
        self._parse()
        self._fill_table()
        self.targetsChanged.emit()

    def _on_item_changed(self, _item: QTableWidgetItem) -> None:
        """Apply a table edit back to the paste text."""
        if self._updating:
            return
        rows: list[str] = []
        for row in range(self._table.rowCount()):
            label_item = self._table.item(row, 0)
            mutations_item = self._table.item(row, 1)
            label = label_item.text().strip() if label_item is not None else ""
            mutations = mutations_item.text().strip() if mutations_item is not None else ""
            if not mutations:
                continue
            rows.append(f"{label}: {mutations}" if label else mutations)
        self._updating = True
        self._text.setPlainText("\n".join(rows))
        self._updating = False
        self._parse()
        self.targetsChanged.emit()

    def _fill_table(self) -> None:
        """Mirror the parsed targets into the table."""
        self._updating = True
        self._table.setRowCount(len(self._targets))
        for row, target in enumerate(self._targets):
            self._table.setItem(row, 0, QTableWidgetItem(target.label))
            self._table.setItem(row, 1, QTableWidgetItem(",".join(target.mutations)))
        self._updating = False

    def _add_row(self) -> None:
        """Append an empty row to the table and text."""
        self._updating = True
        lines = [line for line in self._text.toPlainText().splitlines() if line.strip()]
        lines.append("")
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
        self._updating = True
        self._table.removeRow(row)
        self._updating = False
        self._on_item_changed(QTableWidgetItem())

    # -------------------------------------------------------------- readback

    def text(self) -> str:
        """Return the paste text."""
        return self._text.toPlainText()

    def set_text(self, text: str) -> None:
        """Set the paste text and re-parse."""
        self._text.setPlainText(text)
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
