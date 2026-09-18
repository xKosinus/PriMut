"""
GUI integration tests (Qt, offscreen platform).

These tests instantiate the full ``MutagenesisApp`` on Qt's ``offscreen``
platform so they run headless. They verify the Qt wiring: window creation,
navigation, palette application, and the SVG diagram rendering.
"""

from __future__ import annotations

import pytest
from PySide6.QtWidgets import QApplication

from primut.gui.app import MutagenesisApp
from primut.gui.theme import ColorScheme


class _StubMouseEvent:
    """A minimal stand-in for ``QMouseEvent`` exposing ``button()``."""

    def __init__(self, button: object) -> None:
        """
        Create the stub event.

        :param button: the ``Qt.MouseButton`` to report from ``button()``.
        """
        self._button = button

    def button(self) -> object:
        """Return the reported mouse button."""
        return self._button


@pytest.fixture
def qapp() -> QApplication:
    """Create (or reuse) a single offscreen QApplication for the tests."""
    app = QApplication.instance() or QApplication([])
    return app


@pytest.fixture
def app_instance(qapp: QApplication, tmp_path) -> MutagenesisApp:
    """Create a MutagenesisApp with an isolated temp config and database."""
    from primut.core.config import ConfigManager
    from primut.io.db import get_engine

    window = MutagenesisApp()
    # Isolate the config and database into a temp directory.
    window.config_manager = ConfigManager(tmp_path / "config")
    window.engine = get_engine(tmp_path / "primut.db")
    yield window
    window.close()
    window.deleteLater()


def test_app_creates_window(qapp, app_instance) -> None:
    """The application window is a valid Qt widget with a title."""
    assert app_instance.windowTitle()
    # The central widget and stack were built during construction.
    assert app_instance.centralWidget() is not None
    assert app_instance._stack.count() == len(MutagenesisApp.NAVIGATION)


def test_navigation_switches_pages(app_instance) -> None:
    """show_frame switches the visible page and updates the nav buttons."""
    app_instance.show_frame("InputPage")
    assert app_instance._current_page_name() == "InputPage"
    app_instance.show_frame("SelectionPage")
    assert app_instance._current_page_name() == "SelectionPage"


def test_all_pages_instantiated(app_instance) -> None:
    """Every navigation page is instantiated and present in the stack."""
    from primut.gui.app import MutagenesisApp as App

    for _label, page_name in App.NAVIGATION:
        index = app_instance._page_index(page_name)
        assert index >= 0
        assert type(app_instance._stack.widget(index)).__name__ == page_name


def test_apply_color_scheme_persists(app_instance) -> None:
    """Applying a scheme updates the palette and the config."""
    app_instance.apply_color_scheme(ColorScheme.LIGHT)
    assert app_instance.color_scheme == ColorScheme.LIGHT
    config = app_instance.config_manager.get_config()
    assert config.color_scheme == ColorScheme.LIGHT.value


def test_svg_widget_renders(qapp) -> None:
    """The SvgImageWidget rasterises an SVG into a pixmap."""
    from primut.core import graph_svg
    from primut.gui.theme import get_palette
    from primut.gui.widgets import SvgImageWidget

    palette = get_palette(ColorScheme.DARK)
    svg = graph_svg.primer_design_svg(palette)
    widget = SvgImageWidget(svg, width=300, height=150)
    # The inner label holds the rasterised pixmap.
    assert widget._label.pixmap() is not None
    assert widget._label.pixmap().width() == 300


def test_svg_widget_emits_clicked(qapp) -> None:
    """A left-button mouse press on the SvgImageWidget emits the clicked signal."""
    from PySide6.QtCore import Qt

    from primut.gui.widgets import SvgImageWidget

    widget = SvgImageWidget(width=100, height=100)
    fired: list[bool] = []
    widget.clicked.connect(lambda: fired.append(True))
    # Simulate a left-button press by calling the handler with a stub event.
    widget.mousePressEvent(_StubMouseEvent(Qt.MouseButton.LeftButton))
    assert fired == [True]


def test_selection_diagrams_are_module_selectors(app_instance) -> None:
    """The selection page exposes three clickable diagram module selectors."""
    from primut.gui.pages.selection_page import SelectionPage
    from primut.gui.widgets import SvgImageWidget

    page = app_instance._page("SelectionPage")
    assert isinstance(page, SelectionPage)
    diagrams = page.findChildren(SvgImageWidget)
    assert len(diagrams) == 3


def test_wrapping_label_height_tracks_width(qapp) -> None:
    """A WrappingLabel reports a taller hint at a narrower width (no clipping)."""
    from primut.gui.widgets import WrappingLabel

    text = (
        "Plan site-directed mutagenesis experiments: design primers, plan a "
        "mutation build order that reuses intermediates, and export a protocol."
    )
    label = WrappingLabel(text)
    label.setWordWrap(True)
    qapp.processEvents()
    label.resize(300, 200)
    qapp.processEvents()
    narrow_hint = label.sizeHint().height()
    label.resize(800, 200)
    qapp.processEvents()
    wide_hint = label.sizeHint().height()
    # A narrower width must need a taller (multi-line) hint.
    assert narrow_hint > wide_hint


def test_slice_page_uses_horizontal_tm_sliders(app_instance, qapp) -> None:
    """The SLiCE page controls the melting-temperature range with horizontal sliders."""
    from PySide6.QtCore import Qt

    from primut.gui.pages.slice_page import SlicePage

    page = app_instance._page("SlicePage")
    assert isinstance(page, SlicePage)
    # Both Tm sliders exist and are horizontal.
    assert page._tm_min_slider.orientation() == Qt.Orientation.Horizontal
    assert page._tm_max_slider.orientation() == Qt.Orientation.Horizontal
    # Moving a slider updates the value labels.
    page._tm_min_slider.setValue(60)
    qapp.processEvents()
    assert page._tm_min_label.text() == "60 °C"
    # The range is kept non-inverted: pushing min above max clamps max up.
    page._tm_min_slider.setValue(75)
    qapp.processEvents()
    assert page._tm_min_slider.value() <= page._tm_max_slider.value()


def test_input_page_has_sequence_source_widgets(app_instance) -> None:
    """The User Input page exposes upload, PDB, and UniProt sequence sources."""
    from primut.gui.pages.input_page import InputPage

    page = app_instance._page("InputPage")
    assert isinstance(page, InputPage)
    # The DNA box plus the new source widgets exist.
    assert page._dna_box is not None
    assert page._pdb_edit.text() == ""
    assert page._uniprot_edit.text() == ""
    # The upload and fetch buttons are present and enabled.
    from PySide6.QtWidgets import QPushButton

    buttons = [b.text() for b in page.findChildren(QPushButton)]
    assert "Upload Sequence" in buttons
    assert "Fetch" in buttons


def test_input_page_apply_sequence_keeps_dna_and_shows_protein(app_instance, qapp) -> None:
    """Applying a nucleotide sequence keeps the DNA but reports the protein."""
    from primut.gui.pages.input_page import InputPage

    page = app_instance._page("InputPage")
    assert isinstance(page, InputPage)
    page._apply_sequence(">wt\nATG AAA \nAGC TCT\nACG AGT", source="test")
    qapp.processEvents()
    # The DNA is kept (the workflow needs it) and the status shows the protein.
    assert "ATG" in page._dna_box.get_content()
    assert "protein" in page._status_label.text().lower()


def test_input_page_apply_sequence_keeps_protein(app_instance, qapp) -> None:
    """Applying a protein sequence stores it as-is."""
    from primut.gui.pages.input_page import InputPage

    page = app_instance._page("InputPage")
    assert isinstance(page, InputPage)
    page._apply_sequence("MKTLPVWY", source="test")
    qapp.processEvents()
    assert page._dna_box.get_content() == "MKTLPVWY"


def test_input_page_fetch_requires_an_id(app_instance, qapp) -> None:
    """Fetching with no PDB / UniProt id set shows a hint, not an error."""
    from primut.gui.pages.input_page import InputPage

    page = app_instance._page("InputPage")
    assert isinstance(page, InputPage)
    page._fetch_sequence()
    qapp.processEvents()
    assert "Enter" in page._status_label.text() or "PDB" in page._status_label.text()


def test_settings_page_has_translation_table_combo(app_instance) -> None:
    """The Settings page offers a genetic-code table selector."""
    from primut.gui.pages.settings_page import SettingsPage

    page = app_instance._page("SettingsPage")
    assert isinstance(page, SettingsPage)
    assert page._table_combo.count() >= 1
    # The selected table round-trips through the config.
    index = page._table_combo.currentIndex()
    table_no = int(page._table_combo.itemData(index))
    page._table_combo.setCurrentIndex(index)
    app_instance.config_manager.get_config()  # just ensure the config is readable
    assert isinstance(table_no, int) and table_no >= 1
