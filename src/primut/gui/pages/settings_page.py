"""Settings page: colour-scheme and appearance configuration (Qt)."""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QComboBox, QFrame, QGridLayout, QLabel, QVBoxLayout, QWidget

from primut.gui.theme import (
    ColorScheme,
    colorblind_safe,
    get_all_schemes,
    get_palette,
    scheme_display_name,
    validate_palette,
)
from primut.gui.widgets import ScrollableFrame

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class SettingsPage(ScrollableFrame):
    """
    Settings page.

    Lets the user switch between colour schemes at runtime and see a palette
    preview. Colourblind-safe schemes are flagged and validated.
    """

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """
        Create the settings page.

        :param parent: the parent container (unused; kept for API symmetry).
        :param app: the main application.
        """
        super().__init__(parent)
        del parent
        self._app = app
        self._build()

    def _build(self) -> None:
        """Build the settings widgets."""
        layout = self.layout()
        palette = self._app.active_palette

        title = QLabel("Settings")
        title.setProperty("role", "heading")
        title.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(title, alignment=Qt.AlignmentFlag.AlignLeft)

        # Colour scheme selector
        row = QWidget()
        row_layout = QVBoxLayout(row)
        row_layout.setContentsMargins(0, 0, 0, 0)
        scheme_label = QLabel("Colour scheme")
        scheme_label.setStyleSheet(f"color: {palette.fg};")
        row_layout.addWidget(scheme_label)

        self._scheme_combo = QComboBox()
        for scheme in get_all_schemes():
            suffix = "  (colourblind-safe)" if colorblind_safe(scheme) else ""
            self._scheme_combo.addItem(scheme_display_name(scheme) + suffix, scheme.value)
        current_index = self._scheme_combo.findData(self._app.color_scheme.value)
        self._scheme_combo.setCurrentIndex(current_index if current_index >= 0 else 0)
        self._scheme_combo.currentIndexChanged.connect(self._on_scheme_changed)
        row_layout.addWidget(self._scheme_combo)

        self._validation_label = QLabel("")
        self._validation_label.setWordWrap(True)
        self._validation_label.setStyleSheet(f"color: {palette.fg};")
        row_layout.addWidget(self._validation_label)

        # Palette preview: swatches with their role labels (not colour alone).
        preview_row = QWidget()
        preview_layout = QGridLayout(preview_row)
        preview_layout.setContentsMargins(0, 8, 0, 0)
        roles = [
            ("Accent", "accent"),
            ("Success", "success"),
            ("Warning", "warning"),
            ("Error", "error"),
            ("Modified", "modified"),
            ("Repair", "repair"),
        ]
        from primut.gui.theme import scale_factor

        s = scale_factor()
        for i, (role_name, attr) in enumerate(roles):
            swatch = QFrame()
            color = getattr(get_palette(self._app.color_scheme), attr)
            swatch.setFixedHeight(round(28 * s))
            swatch_style = f"QFrame {{ background: {color}; border: 1px solid {palette.border}; border-radius: 4px; }}"
            swatch.setStyleSheet(swatch_style)
            preview_layout.addWidget(swatch, 0, i)
            role_label = QLabel(role_name)
            role_label.setStyleSheet(f"color: {palette.fg_secondary}; font-size: {max(9, round(10 * s))}px;")
            role_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
            preview_layout.addWidget(role_label, 1, i)
        layout.addWidget(row)
        layout.addWidget(preview_row)
        layout.addStretch(1)

    def _on_scheme_changed(self, index: int) -> None:
        """
        Respond to a scheme selection.

        :param index: the combo-box index.
        """
        value = self._scheme_combo.itemData(index)
        scheme = ColorScheme(value)
        self._app.apply_color_scheme(scheme)
        issues = validate_palette(get_palette(scheme))
        if colorblind_safe(scheme):
            if issues:
                text = "Colourblind-safe palette. Issues: " + "; ".join(issues)
            else:
                text = "Colourblind-safe palette. Validated: colours remain distinguishable."
            self._validation_label.setText(text)
        else:
            self._validation_label.setText("General-purpose palette.")
