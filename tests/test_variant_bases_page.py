"""Tests for the Variant bases page (renamed WT protein page) and protein FASTA upload."""

from __future__ import annotations

from pathlib import Path

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def test_variant_bases_navigation_label(app_instance, qapp) -> None:
    from primut.gui.app import MutagenesisApp

    labels = {name: label for label, name in MutagenesisApp.NAVIGATION}
    assert labels["WtProteinPage"] == "Variant bases"
    page = app_instance._page("WtProteinPage")
    assert page._heading.text() == "Variant bases"


def test_variant_bases_shows_wizard_base_protein(app_instance, qapp) -> None:
    from primut.io import plan_io

    plan_io.create_draft_plan(
        app_instance.engine,
        name="Wizard plan",
        plasmid_name="pET",
        sequence=PLASMID_SEQ,
        topology="linear",
        cds_name="gfp",
        cds_start=30,
        cds_end=57,
    )
    page = app_instance._page("WtProteinPage")
    page.refresh()
    content = page._display.get_content()
    assert content.replace("\n", "").startswith("MKLMRVES*"), content
    assert "Wizard plan" in page._source_combo.currentText() or "gfp" in page._source_combo.currentText()


def test_variant_bases_upload_protein_fasta(app_instance, qapp, monkeypatch, tmp_path: Path) -> None:
    from PySide6.QtWidgets import QFileDialog

    from primut.io import wt_io

    page = app_instance._page("WtProteinPage")
    fasta = tmp_path / "my_protein.fasta"
    fasta.write_text(">MyBase\nMKLMRVES\n", encoding="utf-8")
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *_a, **_k: (str(fasta), ""))
    page._upload_button.click()
    saved = wt_io.get_wt_sequence(app_instance.engine, "MyBase")
    assert saved is not None
    assert saved.protein == "MKLMRVES"
    assert any("MyBase" in page._source_combo.itemText(i) for i in range(page._source_combo.count()))
    page.refresh()
    assert "MKLMRVES" in page._display.get_content()
    assert "MyBase" in page._source_combo.currentText()


def test_variant_bases_upload_invalid_fasta_shows_error(app_instance, qapp, monkeypatch, tmp_path: Path) -> None:
    from PySide6.QtWidgets import QFileDialog

    page = app_instance._page("WtProteinPage")
    bad = tmp_path / "bad.fasta"
    bad.write_text(">Bad\n12345\n", encoding="utf-8")
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *_a, **_k: (str(bad), ""))
    page._upload_button.click()
    assert page._status_label.text()
    assert "my_protein" not in page._status_label.text()
