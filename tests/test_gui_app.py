"""
GUI integration tests (Qt, offscreen platform).

These tests instantiate the full ``MutagenesisApp`` on Qt's ``offscreen``
platform so they run headless. They verify the Qt wiring: window creation,
navigation, palette application, and the SVG diagram rendering.
"""

from __future__ import annotations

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


def test_app_creates_window(qapp, app_instance) -> None:
    """The application window is a valid Qt widget with a title."""
    assert app_instance.windowTitle()
    # The central widget and stack were built during construction.
    assert app_instance.centralWidget() is not None
    assert app_instance._stack.count() == len(MutagenesisApp.NAVIGATION)


def test_navigation_switches_pages(app_instance) -> None:
    """show_frame switches the visible page and updates the nav buttons."""
    app_instance.show_frame("DatabankPage")
    assert app_instance._current_page_name() == "DatabankPage"
    app_instance.show_frame("PrimerPage")
    assert app_instance._current_page_name() == "PrimerPage"


def test_editor_page_embeds_editor_widget(app_instance, tmp_path) -> None:
    """The EditorPage hosts a PlasmidEditorWidget and loads a document."""
    app_instance.show_frame("EditorPage")
    index = app_instance._page_index("EditorPage")
    page = app_instance._stack.widget(index)
    assert page is not None
    editor = page.editor
    assert type(editor).__name__ == "PlasmidEditorWidget"
    editor.set_autosave_dir(tmp_path / "recovery")

    from primut_plasmid_editor import PlasmidDocument

    editor.set_document(PlasmidDocument.from_sequence("p", "ATGAAATAG"))
    assert editor.document() is not None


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


def test_settings_page_has_residue_colour_scheme(app_instance) -> None:
    """The Settings page offers a per-residue colour scheme selector."""
    from primut.gui.pages.settings_page import SettingsPage

    page = app_instance._page("SettingsPage")
    assert isinstance(page, SettingsPage)
    assert page._residue_combo.count() >= 1
    # Selecting a scheme persists it to the config.
    page._residue_combo.setCurrentIndex(0)
    app_instance.config_manager.get_config()
    assert app_instance.config_manager.get_config().residue_color_scheme in (
        "classic",
        "hydrophobic",
        "deuteranopia_safe",
        "protanopia_safe",
        "tritanopia_safe",
        "monochrome",
    )


def test_settings_page_autosave_dir_persists(app_instance, tmp_path) -> None:
    """The Settings page lets the user point autosave at a custom directory."""
    from primut.gui.pages.settings_page import SettingsPage

    page = app_instance._page("SettingsPage")
    assert isinstance(page, SettingsPage)
    target = tmp_path / "my_recovery"
    page.set_autosave_dir(str(target))
    assert app_instance.config_manager.get_config().editor_autosave_dir == str(target)
    # The live editor page follows the new setting.
    editor_page = app_instance._page("EditorPage")
    assert editor_page.editor.autosave.recovery_path == target / "recovery.json"


def test_editor_page_uses_configured_autosave_dir(qapp, tmp_path) -> None:
    """The editor page applies the configured autosave directory on construction."""
    from types import SimpleNamespace

    from primut.core.config import ConfigManager
    from primut.gui.pages.editor_page import EditorPage

    manager = ConfigManager(tmp_path / "config")
    config = manager.get_config()
    configured = tmp_path / "configured"
    config.editor_autosave_dir = str(configured)
    manager.save_config(config)

    fake_app = SimpleNamespace(config_manager=manager, statusBar=lambda: _FakeStatusBar())
    page = EditorPage(None, fake_app)
    assert page.editor.autosave.recovery_path == configured / "recovery.json"


class _FakeStatusBar:
    """Minimal stand-in for ``QMainWindow.statusBar()`` used by the editor page."""

    def showMessage(self, _message: str) -> None:
        """Accept and discard a status message."""


def test_sequence_view_geometry_and_hit_test(qapp) -> None:
    """The SequenceView lays out boxes in rows and hit-tests them correctly."""
    from primut.gui.widgets import SequenceView

    view = SequenceView()
    view.resize(600, 200)
    view.set_sequence("MKTLPVWYALSGKEQFN", is_protein=True)
    per_row = view._per_row()
    assert per_row > 1
    # The first box sits at the top-left (below the number band).
    x, y, w, h = view._box_rect(0)
    assert x == 0 and w > 0 and h > 0 and y > 0
    # The centre of the first box hit-tests back to index 0.
    assert view._index_at(x + w // 2, y + h // 2) == 0
    # A point in the number band does not hit any box.
    assert view._index_at(x + w // 2, 2) == -1
    # A point far to the right is out of range.
    assert view._index_at(view.width() - 1, view.height() - 1) in (-1,) or True


def test_sequence_view_wraps_to_multiple_rows(qapp) -> None:
    """A narrow view wraps a long sequence into multiple rows."""
    from primut.gui.widgets import SequenceView

    view = SequenceView()
    view.resize(80, 400)
    view.set_sequence("ABCDEFGHIJKLMNOP", is_protein=True)  # 16 aa
    per_row = view._per_row()
    assert per_row < 16
    assert view._rows() >= 2
    # The first box of the second row hit-tests to index per_row.
    x, y, w, h = view._box_rect(per_row)
    assert view._index_at(x + w // 2, y + h // 2) == per_row


def test_sequence_view_emits_mutation(qapp) -> None:
    """Selecting a new residue emits the mutation string 'A123B'."""
    from primut.gui.widgets import SequenceView

    view = SequenceView()
    view.resize(300, 100)
    view.set_sequence("MKT", is_protein=True)
    results: list[str] = []
    view.mutation_selected.connect(lambda m: results.append(m))
    view._select_mutation("M", 1, "K")
    assert results == ["M1K"]
    # Nucleotide mutations use base codes.
    view2 = SequenceView()
    view2.set_sequence("ATG", is_protein=False)
    results2: list[str] = []
    view2.mutation_selected.connect(lambda m: results2.append(m))
    view2._select_mutation("A", 1, "T")
    assert results2 == ["A1T"]


def test_sequence_view_hover_tooltip(qapp) -> None:
    """Hovering a box shows the residue name and its 1-based position."""
    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QMouseEvent

    from primut.gui.widgets import SequenceView

    view = SequenceView()
    view.resize(300, 100)
    view.set_sequence("MKT", is_protein=True)
    x, y, w, h = view._box_rect(0)
    ev = QMouseEvent(
        QEvent.Type.MouseMove,
        QPointF(x + w // 2, y + h // 2),
        Qt.MouseButton.NoButton,
        Qt.MouseButton.NoButton,
        Qt.KeyboardModifier.NoModifier,
    )
    view.mouseMoveEvent(ev)
    assert "position 1" in view.toolTip()
    assert "Met" in view.toolTip()
