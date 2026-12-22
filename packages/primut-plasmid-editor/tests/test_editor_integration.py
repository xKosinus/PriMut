from pathlib import Path

import pytest
from primut_plasmid_editor.model.annotations import Annotation, CDSAnnotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.overlay import EditorOverlay, MutationMark
from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.widgets.editor import PlasmidEditorWidget
from PySide6.QtWidgets import QApplication

FIXTURE = Path(__file__).parent / "fixtures" / "example.gb"


def test_editor_annotate_find_overlay_autosave(qapp: QApplication, tmp_path: Path) -> None:
    editor = PlasmidEditorWidget()
    editor.set_autosave_dir(tmp_path)
    editor.open_file(FIXTURE)
    editor.add_annotations([Annotation(id="new", name="new feature", kind="feature", segments=[Segment(2, 5)])])
    document = editor.document()
    assert document is not None
    assert document.get_annotation("new") is not None

    editor.find_text("cds")
    assert editor.find_bar.match_count >= 1

    editor.set_overlay(
        EditorOverlay(
            mutations=[
                MutationMark(
                    mutation="M1G",
                    codon_start=0,
                    codon_end=3,
                    wt_codon="ATG",
                    mutant_codon="GGG",
                    wt_residue="M",
                    mutant_residue="G",
                )
            ]
        )
    )
    assert editor.overlay is not None

    editor.save_now()
    assert (tmp_path / "recovery.json").exists()


def test_editor_toolbar_actions_and_shortcuts(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.show()
    toolbar = editor._toolbar
    for name in ("feature_action", "primer_action", "cds_action", "find_action", "enzymes_action", "orf_action"):
        assert hasattr(toolbar, name), name
    shortcuts = {editor._feature_shortcut.key().toString(), editor._primer_shortcut.key().toString()}
    assert shortcuts == {"Ctrl+Shift+F", "Ctrl+Shift+P"}
    assert editor._find_shortcut.key().toString() == "Ctrl+F"


def test_editor_compute_cutsites_and_orfs(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.open_file(FIXTURE)
    cuts = editor.compute_cutsites(["EcoRI", "BamHI"])
    assert isinstance(cuts, list)
    orfs = editor.compute_orfs(min_aa=1)
    assert isinstance(orfs, list)


def test_editor_context_menu_for_annotation(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.set_document(
        PlasmidDocument.from_sequence("p", "A" * 100).add_annotation(
            Annotation(id="f", name="GFP", segments=[Segment(10, 30)])
        )
    )
    menu = editor.build_context_menu(15)
    texts = [action.text() for action in menu.actions()]
    assert texts == ["Edit", "Delete", "Copy sequence", "Add note"]


def test_editor_context_menu_for_empty_position(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.set_document(PlasmidDocument.from_sequence("p", "A" * 100))
    texts = [action.text() for action in editor.build_context_menu(50).actions()]
    assert "Select all" in texts
    assert "Find" in texts


def test_editor_select_all_and_clear(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.set_document(PlasmidDocument.from_sequence("p", "A" * 100))
    editor.select_all()
    assert editor._selection == Selection(0, 100)
    editor.clear_selection()
    assert editor._selection is None


def test_editor_cds_context_menu_offers_target(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.set_document(
        PlasmidDocument.from_sequence("p", "A" * 100).add_annotation(
            CDSAnnotation(id="c", name="cds", segments=[Segment(10, 40)], frame=0)
        )
    )
    texts = [action.text() for action in editor.build_context_menu(20).actions()]
    assert "Set as target CDS" in texts


def test_editor_zoom_slots_and_fit(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.resize(900, 600)
    editor.set_document(PlasmidDocument.from_sequence("p", "A" * 1000, topology="linear"))
    editor._tabs.setCurrentWidget(editor._linear_view)
    editor.zoom_in()
    assert editor._linear_view.viewport.zoom > 1.0
    editor.fit_view()
    assert editor._linear_view.viewport.is_fit
    editor._tabs.setCurrentWidget(editor._sequence_scroll)
    editor.zoom_out()
    assert editor._sequence_view.bases_per_row == 120


def test_editor_zoom_and_select_shortcuts_exist(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    keys = {
        editor._zoom_in_shortcut.key().toString(),
        editor._zoom_out_shortcut.key().toString(),
        editor._fit_shortcut.key().toString(),
        editor._select_all_shortcut.key().toString(),
        editor._escape_shortcut.key().toString(),
    }
    assert "+" in keys
    assert "-" in keys
    assert "Ctrl+0" in keys
    assert "Ctrl+A" in keys
    assert "Esc" in keys


def test_editor_delete_selection_confirms(qapp: QApplication, monkeypatch: pytest.MonkeyPatch) -> None:
    from PySide6.QtWidgets import QMessageBox

    editor = PlasmidEditorWidget()
    editor.set_document(PlasmidDocument.from_sequence("p", "A" * 100))
    editor.select_range(10, 20)
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: QMessageBox.StandardButton.Yes)
    editor.delete_selection()
    assert editor.document() is not None
    assert len(editor.document().sequence) == 90  # type: ignore[union-attr]


def test_clicking_an_annotation_selects_its_bases(qapp, tmp_path) -> None:
    """Activating an annotation selects it and tints it in the sequence view."""
    from primut_plasmid_editor import PlasmidEditorWidget
    from primut_plasmid_editor.model.annotations import Annotation, Segment
    from primut_plasmid_editor.model.document import PlasmidDocument

    feature = Annotation(id="f", name="ori", segments=[Segment(120, 180)])
    document = PlasmidDocument.from_sequence("p", "ACGT" * 100).model_copy(update={"annotations": [feature]})
    editor = PlasmidEditorWidget(tmp_path)
    editor.set_document(document)
    selections = []
    editor.selectionChanged.connect(selections.append)

    editor._circular_view.annotationActivated.emit(feature)

    assert (selections[-1].start, selections[-1].end) == (120, 180)
    assert editor._sequence_view._highlight == feature
    editor.clear_selection()
    assert editor._sequence_view._highlight is None
