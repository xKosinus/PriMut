"""Tests for the primer editor window and its wiring into the Primer page."""

from __future__ import annotations

import json

from PySide6.QtWidgets import QMessageBox

from tests.test_primer_page import _planned


def _open(app_instance, row: int | None = None):
    plan = _planned(app_instance)
    page = app_instance._page("PrimerPage")
    page.refresh()
    page.open_editor(row)
    return plan, page, page._editor


def _stored_pairs(app_instance, plan):
    from primut.io import plan_io

    step = plan_io.current_version_steps(app_instance.engine, plan.id)[0]
    return json.loads(step.primer_set_json)["primers"]


def test_rows_know_their_step(app_instance, qapp) -> None:
    _planned(app_instance)
    page = app_instance._page("PrimerPage")
    page.refresh()
    assert all(r.step_id is not None for r in page._rows)
    assert [r.side for r in page._rows[:2]] == ["fwd", "rev"]


def test_double_click_opens_editor_on_that_primer(app_instance, qapp) -> None:
    _plan, page, editor = _open(app_instance, row=1)
    assert editor.current_index == 1
    assert editor._rows[1].side == "rev"
    assert editor.sequence_of(1) == editor._sequence.toPlainText()
    editor.close()


def test_list_filter_and_navigation(app_instance, qapp) -> None:
    _plan, _page, editor = _open(app_instance)
    assert editor.visible_rows() == list(range(len(editor._rows)))
    editor._filter.setText("_Rev")
    assert all(editor._rows[i].side == "rev" for i in editor.visible_rows())
    editor._filter.setText("")
    editor.select_primer(0)
    editor.next_primer()
    assert editor.current_index == 1
    editor.previous_primer()
    assert editor.current_index == 0
    editor.close()


def test_trim_edits_draft_only(app_instance, qapp) -> None:
    plan, _page, editor = _open(app_instance)
    before = editor.sequence_of(0)
    stored_before = _stored_pairs(app_instance, plan)
    editor.remove_base("3prime")
    assert editor.sequence_of(0) == before[:-1]
    assert editor.is_edited(0) and editor.dirty
    assert editor._table.item(0, 0).text() == "●"
    assert _stored_pairs(app_instance, plan) == stored_before  # nothing written yet
    editor.reset_current()
    editor.close()


def test_extend_restores_the_trimmed_base_on_both_strands(app_instance, qapp) -> None:
    _plan, _page, editor = _open(app_instance)
    for index in (0, 1):  # forward, reverse
        editor.select_primer(index)
        original = editor.sequence_of(index)
        for end in ("5prime", "3prime"):
            editor.remove_base(end)
            assert editor.is_edited(index)
            editor.add_base(end)
            assert editor.sequence_of(index) == original
            assert not editor.dirty  # back to the stored primer: the mark disappears
    editor.close()


def test_extend_without_known_template_reports_an_error(app_instance, qapp) -> None:
    _plan, _page, editor = _open(app_instance)
    editor._template = ""
    editor.add_base("5prime")
    assert "Cannot determine" in editor._status.text()
    assert not editor.dirty
    editor.close()


def test_reset_current_clears_the_mark(app_instance, qapp) -> None:
    _plan, _page, editor = _open(app_instance)
    original = editor.sequence_of(0)
    editor.remove_base("5prime")
    assert editor.is_edited(0)
    editor.reset_current()
    assert editor.sequence_of(0) == original
    assert not editor.dirty
    assert editor._table.item(0, 0).text() == ""


def test_typing_an_invalid_sequence_is_rejected(app_instance, qapp) -> None:
    _plan, _page, editor = _open(app_instance)
    original = editor.sequence_of(0)
    editor._sequence.setPlainText("ACGTXX")
    assert editor.sequence_of(0) == original
    assert "Only A, C, G and T" in editor._status.text()
    editor._sequence.setPlainText(original)
    editor.close()


def test_save_writes_manual_pair_to_plan(app_instance, qapp) -> None:
    plan, _page, editor = _open(app_instance)
    original = editor.sequence_of(0)
    editor.remove_base("3prime")
    assert editor.save() is True
    stored = _stored_pairs(app_instance, plan)[0]
    assert stored["forward"] == original[:-1]
    assert stored["manual"] is True
    assert not editor.dirty
    assert editor._table.item(0, 0).text() == ""
    editor.close()


def test_close_with_unsaved_edits_asks_and_can_cancel(app_instance, qapp, monkeypatch) -> None:
    plan, _page, editor = _open(app_instance)
    editor.remove_base("5prime")
    monkeypatch.setattr(editor, "_ask_unsaved", lambda: QMessageBox.StandardButton.Cancel)
    assert editor.close() is False
    assert editor.isVisible()
    monkeypatch.setattr(editor, "_ask_unsaved", lambda: QMessageBox.StandardButton.Discard)
    assert editor.close() is True
    assert _stored_pairs(app_instance, plan)[0]["manual"] is False


def test_close_with_save_persists(app_instance, qapp, monkeypatch) -> None:
    plan, _page, editor = _open(app_instance)
    original = editor.sequence_of(0)
    editor.remove_base("5prime")
    monkeypatch.setattr(editor, "_ask_unsaved", lambda: QMessageBox.StandardButton.Save)
    assert editor.close() is True
    assert _stored_pairs(app_instance, plan)[0]["forward"] == original[1:]


def test_saving_refreshes_the_primer_page(app_instance, qapp) -> None:
    _plan, page, editor = _open(app_instance)
    original = editor.sequence_of(0)
    editor.remove_base("3prime")
    editor.save()
    assert page._table.item(0, 3).text() == original[:-1]
    editor.close()
