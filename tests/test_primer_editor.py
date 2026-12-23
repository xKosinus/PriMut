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
    editor._templates = {}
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


def _planned_two_rounds(app_instance):
    """Plan K2N (round 1) and K2N+V4D (round 2, parent K2N)."""
    from primut.io import plan_io
    from primut.planning.model import CDSRef, PlannerInput, PlasmidRef, TargetVariant
    from primut.planning.planner import plan
    from tests.test_primer_page import PLASMID_SEQ

    graph = plan(
        PlannerInput(
            base_plasmid=PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, "hash"),
            target_cds=CDSRef("gfp", 30, 57, 1, 2),
            targets=(TargetVariant("a", ("K2N",)), TargetVariant("b", ("K2N", "V4D"))),
        )
    )
    return plan_io.create_planned_draft(
        app_instance.engine,
        name="P2",
        plasmid_name="pET",
        sequence=PLASMID_SEQ,
        topology="linear",
        cds_name="gfp",
        cds_start=30,
        cds_end=57,
        graph=graph,
    )


def _differences(primer: str, template: str) -> set[int]:
    from primut.planning.primer_edit import mutated_positions

    return mutated_positions(primer, template)


def test_templates_are_the_parent_constructs(app_instance, qapp) -> None:
    from primut.core.sequence import GENETIC_CODE
    from primut.io import plan_io
    from tests.test_primer_page import PLASMID_SEQ

    plan = _planned_two_rounds(app_instance)
    templates, circular = plan_io.step_template_sequences(app_instance.engine, plan.id)
    steps = sorted(plan_io.current_version_steps(app_instance.engine, plan.id), key=lambda s: s.round_number)
    assert circular is False
    assert templates[steps[0].id] == PLASMID_SEQ  # round 1: parent is the base plasmid
    parent = templates[steps[1].id]
    assert len(parent) == len(PLASMID_SEQ)
    # Round 2: the parent carries K2N inside the CDS (starts at 30, codon 2 = 33..36) and nowhere else.
    changed = [i for i, (a, b) in enumerate(zip(PLASMID_SEQ, parent, strict=True)) if a != b]
    assert changed
    assert all(33 <= i < 36 for i in changed)
    assert GENETIC_CODE[parent[33:36]] == "N"


def test_marks_are_the_differences_to_the_parent_construct(app_instance, qapp) -> None:
    from primut.io import plan_io

    plan = _planned_two_rounds(app_instance)
    page = app_instance._page("PrimerPage")
    page.refresh()
    templates, _ = plan_io.step_template_sequences(app_instance.engine, plan.id)
    assert page._rows
    for row in page._rows:
        assert row.mutated, row.name
        assert set(row.mutated) == _differences(row.sequence, templates[row.step_id])


def test_table_cell_carries_the_marks_and_paints_red(app_instance, qapp) -> None:
    from PySide6.QtGui import QColor

    from primut.gui.pages.primer_page import MUTATED_ROLE

    _planned_two_rounds(app_instance)
    page = app_instance._page("PrimerPage")
    page.resize(1300, 500)
    page.show()
    page.refresh()
    item = page._table.item(0, 3)
    assert tuple(item.data(MUTATED_ROLE)) == page._rows[0].mutated
    qapp.processEvents()
    image = page._table.viewport().grab().toImage()
    red = QColor(app_instance.active_palette.error).rgb()
    pixels = {image.pixel(x, y) for x in range(image.width()) for y in range(0, 60)}
    assert red in pixels
    page.hide()


def test_editor_marks_follow_the_edit(app_instance, qapp) -> None:
    _plan = _planned_two_rounds(app_instance)
    page = app_instance._page("PrimerPage")
    page.refresh()
    page.open_editor(0)
    editor = page._editor
    base = editor.mutated_indices(0)
    assert base
    assert len(editor._sequence.extraSelections()) == len(base)
    assert f"{len(base)} base(s) differ from parent" in editor._info.text()
    # Change one base that currently matches the parent: one more red letter.
    seq = editor.sequence_of(0)
    position = next(i for i in range(5, len(seq)) if i not in base)
    flipped = seq[:position] + ("A" if seq[position] != "A" else "C") + seq[position + 1 :]
    editor._sequence.setPlainText(flipped)
    assert len(editor._sequence.extraSelections()) == len(base) + 1
    editor.reset_current()
    assert len(editor._sequence.extraSelections()) == len(base)
    editor.close()


def test_editor_uses_the_parent_for_the_next_base(app_instance, qapp) -> None:
    from primut.io import plan_io
    from primut.planning.primer_edit import next_template_base

    plan = _planned_two_rounds(app_instance)
    page = app_instance._page("PrimerPage")
    page.refresh()
    templates, _ = plan_io.step_template_sequences(app_instance.engine, plan.id)
    page.open_editor(len(page._rows) - 1)  # a round-2 primer
    editor = page._editor
    index = editor.current_index
    seq = editor.sequence_of(index)
    expected = next_template_base(seq, "5prime", templates[editor._rows[index].step_id])
    assert editor._left_next.text() == f"Next: {expected}"
    editor.close()
