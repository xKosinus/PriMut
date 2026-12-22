"""Tests that the editor page's linear view uses the configured residue colour scheme."""

from __future__ import annotations


def test_linear_view_residue_scheme_from_settings_page(app_instance, qapp) -> None:
    from primut_plasmid_editor.model.document import PlasmidDocument

    editor_page = app_instance._page("EditorPage")
    doc = PlasmidDocument.from_sequence("p", "ATGAAACTTATGCGAGTTGAGAGCTAA", topology="linear")
    editor_page.editor.set_document(doc)
    settings = app_instance._page("SettingsPage")
    assert editor_page.editor._linear_view.residue_scheme() == "classic"
    index = settings._residue_combo.findData("protanopia_safe")
    settings._residue_combo.setCurrentIndex(index)
    assert editor_page.editor._linear_view.residue_scheme() == "protanopia_safe"
    assert app_instance.config_manager.get_config().residue_color_scheme == "protanopia_safe"
