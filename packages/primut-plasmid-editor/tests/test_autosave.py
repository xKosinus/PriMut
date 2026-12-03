from pathlib import Path

from primut_plasmid_editor.model.autosave import AutosaveManager
from primut_plasmid_editor.model.document import PlasmidDocument
from PySide6.QtWidgets import QApplication


def test_autosave_writes_and_recovers(qapp: QApplication, tmp_path: Path) -> None:
    manager = AutosaveManager(tmp_path)
    doc = PlasmidDocument.from_sequence("p", "ATGAAATAG")
    manager.schedule(doc)
    manager.save_now()
    assert manager.is_dirty is False
    recovered = manager.recover()
    assert recovered is not None
    assert recovered.sequence == doc.sequence


def test_autosave_clear_removes_recovery(qapp: QApplication, tmp_path: Path) -> None:
    manager = AutosaveManager(tmp_path)
    manager.schedule(PlasmidDocument.from_sequence("p", "ATGAAATAG"))
    manager.save_now()
    manager.clear()
    assert manager.recover() is None


def test_autosave_schedule_marks_dirty(qapp: QApplication, tmp_path: Path) -> None:
    manager = AutosaveManager(tmp_path)
    assert manager.is_dirty is False
    manager.schedule(PlasmidDocument.from_sequence("p", "ATGAAATAG"))
    assert manager.is_dirty is True


def test_autosave_recover_absent_is_none(qapp: QApplication, tmp_path: Path) -> None:
    assert AutosaveManager(tmp_path).recover() is None


def test_autosave_recover_invalid_is_none_and_kept(qapp: QApplication, tmp_path: Path) -> None:
    (tmp_path / "recovery.json").write_text("not json", encoding="utf-8")
    manager = AutosaveManager(tmp_path)
    assert manager.recover() is None
    # A corrupt file is never deleted automatically.
    assert (tmp_path / "recovery.json").exists()


def test_autosave_without_document_never_writes(qapp: QApplication, tmp_path: Path) -> None:
    manager = AutosaveManager(tmp_path)
    good = PlasmidDocument.from_sequence("p", "ATGAAATAG")
    manager.schedule(good)
    manager.save_now()
    # A manager with no pending document must not overwrite the good recovery.
    idle = AutosaveManager(tmp_path)
    assert idle.save_now() is False
    recovered = manager.recover()
    assert recovered is not None
    assert recovered.sequence == good.sequence


def test_autosave_recovery_path(qapp: QApplication, tmp_path: Path) -> None:
    manager = AutosaveManager(tmp_path)
    assert manager.recovery_path == tmp_path / "recovery.json"
