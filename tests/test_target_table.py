"""Tests for the shared target table widget."""

from __future__ import annotations

from PySide6.QtWidgets import QApplication


def test_set_text_parses_targets(qapp: QApplication) -> None:
    from primut.gui.pages.target_table import TargetTableWidget
    from primut.planning.model import TargetVariant

    widget = TargetTableWidget()
    widget.set_text("K2N\nV2: K2N, M4G")
    assert widget.targets() == [TargetVariant("", ("K2N",)), TargetVariant("V2", ("K2N", "M4G"))]
    assert widget.is_valid() is True
    assert widget.validation_errors() == []


def test_set_targets_round_trips_through_text(qapp: QApplication) -> None:
    from primut.gui.pages.target_table import TargetTableWidget
    from primut.planning.model import TargetVariant

    widget = TargetTableWidget()
    widget.set_targets([TargetVariant("A", ("K2N",)), TargetVariant("", ("R5A",))])
    parsed = widget.targets()
    assert parsed == [TargetVariant("A", ("K2N",)), TargetVariant("", ("R5A",))]
    assert "A: K2N" in widget.text()
    assert "R5A" in widget.text()
    assert widget.is_valid() is True


def test_invalid_text_reports_errors(qapp: QApplication) -> None:
    from primut.gui.pages.target_table import TargetTableWidget

    widget = TargetTableWidget()
    widget.set_text("K2")
    assert widget.validation_errors()
    assert widget.is_valid() is False
    assert widget.targets() == []


def test_targets_changed_signal_emitted(qapp: QApplication) -> None:
    from primut.gui.pages.target_table import TargetTableWidget

    widget = TargetTableWidget()
    got: list[int] = []
    widget.targetsChanged.connect(lambda: got.append(1))
    widget.set_text("K2N")
    assert got


def test_add_row_then_append_mutation_fills_new_row(qapp: QApplication) -> None:
    from primut.gui.pages.target_table import TargetTableWidget
    from primut.planning.model import TargetVariant

    widget = TargetTableWidget()
    widget.set_text("K2N")
    widget._add_button.click()
    assert widget._table.rowCount() == 2
    assert widget.targets() == [TargetVariant("", ("K2N",))]
    widget.append_mutation("M4G")
    assert widget.targets() == [TargetVariant("", ("K2N",)), TargetVariant("", ("M4G",))]
    widget.append_mutation("R5A")
    assert widget.targets()[1].mutations == ("M4G", "R5A")
