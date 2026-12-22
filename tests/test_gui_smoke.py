"""
Headless GUI smoke tests.

These tests verify that the GUI modules import cleanly and that the non-widget
logic (theme, page instantiation guards) works. Actual widget instantiation is
skipped when a display is unavailable (headless CI).
"""

from __future__ import annotations

import importlib
from pathlib import Path


def _import_module(name: str) -> object:
    return importlib.import_module(name)


class TestImports:
    def test_theme_imports(self) -> None:
        _import_module("primut.gui.theme")

    def test_pages_import(self) -> None:
        _import_module("primut.gui.pages")

    def test_all_page_classes_exist(self) -> None:
        from primut.gui.pages import (
            DatabankPage,
            MutationExtractorPage,
            MutationFailurePage,
            PrimerPage,
            SettingsPage,
            SlicePage,
            VariantProteinPage,
            WtProteinPage,
        )

        for cls in (
            DatabankPage,
            WtProteinPage,
            VariantProteinPage,
            PrimerPage,
            MutationExtractorPage,
            MutationFailurePage,
            SlicePage,
            SettingsPage,
        ):
            assert hasattr(cls, "__init__")

    def test_retired_legacy_pages_and_modules_removed(self) -> None:
        import importlib

        import pytest

        import primut.gui.pages as pages

        for name in ("InputPage", "ProtocolPage", "SelectionPage"):
            assert not hasattr(pages, name)
        for module in (
            "primut.gui.pages.input_page",
            "primut.gui.pages.protocol_page",
            "primut.gui.pages.selection_page",
            "primut.protocol",
        ):
            with pytest.raises(ModuleNotFoundError):
                importlib.import_module(module)
        from primut.gui.app import MutagenesisApp

        page_names = {name for _label, name in MutagenesisApp.NAVIGATION}
        assert not ({"InputPage", "ProtocolPage", "SelectionPage"} & page_names)

    def test_labels_imports(self) -> None:
        _import_module("primut.labels")


class TestLabelPdf:
    def test_generate_labels_pdf(self, tmp_path: Path) -> None:
        from primut.labels import LabelPrintingSystem

        out = tmp_path / "labels.pdf"
        LabelPrintingSystem().generate_labels_pdf(["3FCR-4M-01", "3FCR-4M-02", "3FCR-4M-03"], 1, 1, out)
        assert out.exists()
        content = out.read_bytes()
        assert content.startswith(b"%PDF-1.4")
        assert content.rstrip().endswith(b"%%EOF")


class TestDialogsImport:
    def test_dialogs_module_imports(self) -> None:
        _import_module("primut.gui.dialogs")

    def test_app_module_imports(self) -> None:
        _import_module("primut.gui.app")
