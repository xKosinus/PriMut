"""Settings page: colour-scheme and appearance configuration (Qt)."""

from __future__ import annotations

import contextlib
from pathlib import Path
from typing import TYPE_CHECKING, cast

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QFileDialog,
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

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
    from primut.gui.pages.editor_page import EditorPage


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

        # Translation (genetic-code) table selector
        table_row = QWidget()
        table_row_layout = QVBoxLayout(table_row)
        table_row_layout.setContentsMargins(0, 12, 0, 0)
        table_title = QLabel("DNA → protein translation table")
        table_title.setStyleSheet(f"color: {palette.fg};")
        table_row_layout.addWidget(table_title)
        table_hint = QLabel(
            "Used when a DNA/RNA sequence is uploaded, pasted, or fetched and is automatically converted to protein."
        )
        table_hint.setWordWrap(True)
        table_hint.setStyleSheet(f"color: {palette.fg_secondary};")
        table_row_layout.addWidget(table_hint)

        from primut.core.sequence import GENETIC_CODE_TABLES

        self._table_combo = QComboBox()
        for label, table_no in GENETIC_CODE_TABLES.items():
            self._table_combo.addItem(label, table_no)
        config = self._app.config_manager.get_config()
        table_index = self._table_combo.findData(int(config.translation_table))
        self._table_combo.setCurrentIndex(table_index if table_index >= 0 else 0)
        self._table_combo.currentIndexChanged.connect(self._on_table_changed)
        table_row_layout.addWidget(self._table_combo)
        layout.addWidget(table_row)

        # Per-residue colour scheme selector (for the sequence view)
        residue_row = QWidget()
        residue_row_layout = QVBoxLayout(residue_row)
        residue_row_layout.setContentsMargins(0, 12, 0, 0)
        residue_title = QLabel("Sequence residue colours")
        residue_title.setStyleSheet(f"color: {palette.fg};")
        residue_row_layout.addWidget(residue_title)
        residue_hint = QLabel(
            "Colours each amino acid / base in the sequence view. Colourblind-safe "
            "schemes keep residues distinguishable under CVD simulation; every box also "
            "shows its one-letter code, so no information relies on colour alone."
        )
        residue_hint.setWordWrap(True)
        residue_hint.setStyleSheet(f"color: {palette.fg_secondary};")
        residue_row_layout.addWidget(residue_hint)

        from primut.gui.residue_colors import (
            all_residue_schemes,
            residue_scheme_display_name,
            residue_scheme_is_cvd_safe,
        )

        self._residue_combo = QComboBox()
        for residue_scheme in all_residue_schemes():
            suffix = "  (colourblind-safe)" if residue_scheme_is_cvd_safe(residue_scheme) else ""
            self._residue_combo.addItem(residue_scheme_display_name(residue_scheme) + suffix, residue_scheme.value)
        config = self._app.config_manager.get_config()
        residue_index = self._residue_combo.findData(config.residue_color_scheme)
        self._residue_combo.setCurrentIndex(residue_index if residue_index >= 0 else 0)
        self._residue_combo.currentIndexChanged.connect(self._on_residue_scheme_changed)
        residue_row_layout.addWidget(self._residue_combo)
        layout.addWidget(residue_row)

        self._build_autosave_row(layout)
        self._build_author_row(layout)
        self._build_backup_row(layout)
        self._build_shortcuts_section(layout)

        layout.addStretch(1)

    def _build_author_row(self, layout: QVBoxLayout) -> None:
        """Build the note-author field."""
        palette = self._app.active_palette
        row = QWidget()
        row_layout = QVBoxLayout(row)
        row_layout.setContentsMargins(0, 12, 0, 0)
        title = QLabel("Author (note signature)")
        title.setStyleSheet(f"color: {palette.fg};")
        row_layout.addWidget(title)
        hint = QLabel("Recorded on notes you add; leave empty to use the OS user name.")
        hint.setWordWrap(True)
        hint.setStyleSheet(f"color: {palette.fg_secondary};")
        row_layout.addWidget(hint)
        self._author_edit = QLineEdit(self._app.config_manager.get_config().author)
        self._author_edit.setPlaceholderText("(OS user name)")
        self._author_edit.editingFinished.connect(self._on_author_changed)
        row_layout.addWidget(self._author_edit)
        layout.addWidget(row)

    def _on_author_changed(self) -> None:
        """Persist the note author to the configuration."""
        config = self._app.config_manager.get_config()
        config.author = self._author_edit.text().strip()
        self._app.config_manager.save_config(config)

    def _build_backup_row(self, layout: QVBoxLayout) -> None:
        """Build the database backup button and result label."""
        palette = self._app.active_palette
        row = QWidget()
        row_layout = QVBoxLayout(row)
        row_layout.setContentsMargins(0, 12, 0, 0)
        title = QLabel("Database backup")
        title.setStyleSheet(f"color: {palette.fg};")
        row_layout.addWidget(title)
        self._backup_button = QPushButton("Back up database")
        self._backup_button.clicked.connect(self._on_backup_clicked)
        row_layout.addWidget(self._backup_button)
        self._backup_label = QLabel("")
        self._backup_label.setWordWrap(True)
        self._backup_label.setStyleSheet(f"color: {palette.fg_secondary};")
        row_layout.addWidget(self._backup_label)
        layout.addWidget(row)

    def _on_backup_clicked(self) -> None:
        """Copy the SQLite database next to itself with a timestamped name."""
        from primut.io.migrations import backup_database

        database = self._app.engine.url.database
        if not database:
            self._backup_label.setText("No database file configured.")
            return
        try:
            backup_path = backup_database(Path(database))
        except OSError as error:
            self._backup_label.setText(f"Backup failed: {error}")
            return
        self._backup_label.setText(f"Backup created: {backup_path}")

    def _build_shortcuts_section(self, layout: QVBoxLayout) -> None:
        """Build the keyboard shortcuts cheat sheet."""
        palette = self._app.active_palette
        row = QWidget()
        row_layout = QVBoxLayout(row)
        row_layout.setContentsMargins(0, 12, 0, 0)
        title = QLabel("Keyboard shortcuts")
        title.setStyleSheet(f"color: {palette.fg};")
        row_layout.addWidget(title)
        self._shortcuts_label = QLabel(
            "Esc — close a dialog\n"
            "Ctrl+Enter — confirm the primary action (wizard Finish, dialog Save)\n"
            "Plasmid editor: Ctrl+F find · Ctrl+Z undo · Ctrl+Y redo · Ctrl+S save · Ctrl++/- zoom · "
            "Ctrl+A select all · Del delete selection"
        )
        self._shortcuts_label.setWordWrap(True)
        self._shortcuts_label.setStyleSheet(f"color: {palette.fg_secondary};")
        row_layout.addWidget(self._shortcuts_label)
        layout.addWidget(row)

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

    def _on_table_changed(self, index: int) -> None:
        """
        Persist the selected genetic-code table to the configuration.

        :param index: the combo-box index.
        """
        table_no = int(self._table_combo.itemData(index))
        config = self._app.config_manager.get_config()
        config.translation_table = table_no
        self._app.config_manager.save_config(config)

    def _on_residue_scheme_changed(self, index: int) -> None:
        """
        Persist the selected residue colour scheme to the configuration.

        :param index: the combo-box index.
        """
        value = self._residue_combo.itemData(index)
        config = self._app.config_manager.get_config()
        config.residue_color_scheme = str(value)
        self._app.config_manager.save_config(config)
        editor_page = self._app._page("EditorPage")
        editor = getattr(editor_page, "editor", None)
        if editor is not None:
            editor.set_residue_scheme(str(value))

    # ------------------------------------------------------------------
    # Plasmid editor autosave
    # ------------------------------------------------------------------

    def _build_autosave_row(self, layout: QVBoxLayout) -> None:
        """Build the autosave-directory row for the plasmid editor."""
        palette = self._app.active_palette
        row = QWidget()
        row_layout = QVBoxLayout(row)
        row_layout.setContentsMargins(0, 12, 0, 0)
        title = QLabel("Plasmid editor autosave folder")
        title.setStyleSheet(f"color: {palette.fg};")
        row_layout.addWidget(title)
        hint = QLabel(
            "The editor writes a recovery file here after every change. Leave it empty to use the "
            "default location (~/.primut/editor_recovery)."
        )
        hint.setWordWrap(True)
        hint.setStyleSheet(f"color: {palette.fg_secondary};")
        row_layout.addWidget(hint)

        edit_row = QHBoxLayout()
        self._autosave_dir_edit = QLineEdit(self._app.config_manager.get_config().editor_autosave_dir)
        self._autosave_dir_edit.setPlaceholderText("(default)")
        edit_row.addWidget(self._autosave_dir_edit, stretch=1)
        browse = QPushButton("Browse…")
        browse.clicked.connect(self._browse_autosave_dir)
        edit_row.addWidget(browse)
        apply_button = QPushButton("Apply")
        apply_button.clicked.connect(self._on_autosave_dir_changed)
        edit_row.addWidget(apply_button)
        row_layout.addLayout(edit_row)
        layout.addWidget(row)

    def _browse_autosave_dir(self) -> None:
        """Let the user pick an autosave directory, then apply it."""
        start = self._autosave_dir_edit.text() or str(Path.home())
        chosen = QFileDialog.getExistingDirectory(self, "Choose autosave folder", start)
        if chosen:
            self._autosave_dir_edit.setText(chosen)
            self._on_autosave_dir_changed()

    def _on_autosave_dir_changed(self) -> None:
        """Persist the autosave directory and apply it to the live editor."""
        with contextlib.suppress(AttributeError, ValueError):
            self.set_autosave_dir(self._autosave_dir_edit.text())

    def set_autosave_dir(self, path: str) -> None:
        """
        Persist ``path`` as the editor autosave directory and apply it to the editor page.

        An empty string restores the editor default.

        :param path: the absolute autosave directory, or ``""`` for the default.
        """
        config = self._app.config_manager.get_config()
        config.editor_autosave_dir = path.strip()
        self._app.config_manager.save_config(config)
        self._autosave_dir_edit.setText(config.editor_autosave_dir)
        with contextlib.suppress(AttributeError, KeyError, ValueError):
            editor_page = cast("EditorPage", self._app._page("EditorPage"))
            editor_page.set_autosave_dir(config.editor_autosave_dir or None)
