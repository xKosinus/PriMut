"""Tests for the GUI dialog classes (constructed against an isolated engine)."""

from __future__ import annotations

from typing import Any

import pytest
from PySide6.QtWidgets import QApplication, QDialog


@pytest.fixture
def qapp() -> QApplication:
    """Create (or reuse) a single offscreen QApplication for the tests."""
    app = QApplication.instance() or QApplication([])
    return app


class _StubApp:
    """A minimal stand-in exposing an ``engine`` attribute for the dialogs."""

    def __init__(self, engine: Any) -> None:
        self.engine = engine


def test_sequence_management_dialog_loads_list(qapp: QApplication, engine) -> None:
    from primut.gui.dialogs import SequenceManagementDialog

    dlg = SequenceManagementDialog(None, _StubApp(engine))
    qapp.processEvents()
    assert isinstance(dlg, QDialog)
    # With an empty database the list shows the placeholder.
    assert "(none)" in dlg._list.toPlainText()
    dlg.close()


def test_add_variants_dialog_adds_to_databank(qapp: QApplication, engine) -> None:
    from primut.gui.dialogs import AddVariantsDialog
    from primut.io import databank_io

    dlg = AddVariantsDialog(None, _StubApp(engine))
    dlg._entry.setPlainText("V1, N3S,L5A\nV2, K10R\n")
    done = []
    dlg._on_done = lambda: done.append(True)  # type: ignore[method-assign]
    dlg._add()
    qapp.processEvents()
    assert done, "on_done callback was not invoked"
    bank = databank_io.load_databank(engine)
    assert "V1" in bank and "V2" in bank
    assert bank["V1"] == "N3S,L5A"


def test_variant_editor_dialog_saves(qapp: QApplication, engine) -> None:
    from primut.gui.dialogs import VariantEditorDialog
    from primut.io import databank_io

    databank_io.add_variant(engine, "VX", "N3S")
    dlg = VariantEditorDialog(None, _StubApp(engine), "VX")
    # The existing mutations are pre-loaded into the editor.
    assert "N3S" in dlg._entry.toPlainText()
    dlg._entry.setPlainText("L5A,K10R")
    done = []
    dlg._on_done = lambda: done.append(True)  # type: ignore[method-assign]
    dlg._save()
    qapp.processEvents()
    assert done, "on_done callback was not invoked"
    bank = databank_io.load_databank(engine)
    assert bank["VX"] == "L5A,K10R"


def test_variant_editor_dialog_missing_variant(qapp: QApplication, engine) -> None:
    from primut.gui.dialogs import VariantEditorDialog

    dlg = VariantEditorDialog(None, _StubApp(engine), "does-not-exist")
    assert dlg._entry.toPlainText() == ""
    dlg.close()


def test_primer_editor_dialog_lists_sets(qapp: QApplication, engine) -> None:
    from primut.gui.dialogs import PrimerEditorDialog

    class _PS:
        set_id = "FWD-1"
        forward_primer = "ATGCGTAA"

    dlg = PrimerEditorDialog(None, _StubApp(engine), primer_data=[_PS()])
    text = dlg._entry.toPlainText()
    assert "FWD-1" in text
    assert "ATGCGTAA" in text
    dlg.close()


def test_label_selection_dialog_ranges(qapp: QApplication, engine) -> None:
    from primut.gui.dialogs import LabelSelectionDialog

    dlg = LabelSelectionDialog(None, _StubApp(engine))
    assert dlg._row_spin.maximum() == 10
    assert dlg._col_spin.minimum() == 1
    dlg.close()


def test_validation_warning_dialog_lists_messages(qapp: QApplication, engine) -> None:
    from primut.gui.dialogs import ValidationWarningDialog

    dlg = ValidationWarningDialog(None, _StubApp(engine), warnings=["w1", "w2"])
    assert "w1" in dlg._list.toPlainText()
    assert "w2" in dlg._list.toPlainText()
    dlg.close()


def test_validation_warning_dialog_empty(qapp: QApplication, engine) -> None:
    from primut.gui.dialogs import ValidationWarningDialog

    dlg = ValidationWarningDialog(None, _StubApp(engine), warnings=[])
    assert "(none)" in dlg._list.toPlainText()
    dlg.close()
