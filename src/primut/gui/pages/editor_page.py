"""
Plasmid editor page: the embeddable ``primut_plasmid_editor`` widget.

Hosts the standalone plasmid editor inside the PriMut main window. The page is
a thin wrapper: it embeds :class:`~primut_plasmid_editor.PlasmidEditorWidget`,
opens a plasmid file chosen by the user, and offers a one-click autosave
recovery if a previous session left a recovery file behind.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from primut_plasmid_editor import PlasmidEditorWidget
from primut_plasmid_editor.widgets.editor import OPEN_PLASMID_FILTER
from PySide6.QtWidgets import QFileDialog, QHBoxLayout, QLabel, QPushButton, QVBoxLayout, QWidget

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class EditorPage(QWidget):
    """The plasmid editor page."""

    PLASMID_FILTER = OPEN_PLASMID_FILTER

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """Create the page and embed the editor widget."""
        super().__init__(parent)
        self.app = app
        configured = self._configured_autosave_dir()
        self.editor = PlasmidEditorWidget(configured)
        residue_scheme = getattr(self.app.config_manager.get_config(), "residue_color_scheme", "classic")
        self.editor.set_residue_scheme(residue_scheme or "classic")

        header = QHBoxLayout()
        header.addWidget(QLabel("Plasmid Editor", self))
        header.addStretch(1)
        self._open_button = QPushButton("Open plasmid…", self)
        self._open_button.clicked.connect(self._open_dialog)
        header.addWidget(self._open_button)
        self._recover_button = QPushButton("Recover autosave", self)
        self._recover_button.clicked.connect(self._recover)
        header.addWidget(self._recover_button)

        layout = QVBoxLayout(self)
        layout.addLayout(header)
        layout.addWidget(self.editor, stretch=1)

        self.editor.statusMessage.connect(self._on_status)
        self._refresh_recover_button()

    def _configured_autosave_dir(self) -> str | None:
        """Return the configured autosave directory, or ``None`` for the editor default."""
        configured = getattr(self.app.config_manager.get_config(), "editor_autosave_dir", "")
        return configured or None

    def set_autosave_dir(self, path: str | None) -> None:
        """
        Re-point the editor's autosave to ``path`` (``None`` restores the default).

        Called by the Settings page when the user changes the autosave folder.

        :param path: the new recovery directory, or ``None`` for the default.
        """
        if path is None:
            self.editor.reset_autosave_dir()
        else:
            self.editor.set_autosave_dir(path)
        self._refresh_recover_button()

    def _open_dialog(self) -> None:
        """Open the file picker and load the chosen plasmid."""
        path, _ = QFileDialog.getOpenFileName(self, "Open plasmid", "", self.PLASMID_FILTER)
        if path:
            self.editor.open_file(path)

    def _recover(self) -> None:
        """Load an autosaved document if one is available."""
        document = self.editor.recover_autosave()
        if document is None:
            self.editor.statusMessage.emit("No autosave to recover")
            return
        self.editor.set_document(document)
        self.editor.statusMessage.emit(f"Recovered {document.name}")

    def _on_status(self, message: str) -> None:
        """Mirror the editor's status into the window status bar and refresh recovery state."""
        self.app.statusBar().showMessage(message)
        self._refresh_recover_button()

    def _refresh_recover_button(self) -> None:
        """Enable the recovery button only when a recovery file exists."""
        self._recover_button.setEnabled(self.editor.recover_autosave() is not None)
