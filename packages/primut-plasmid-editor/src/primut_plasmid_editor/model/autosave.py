"""
Autosave and crash recovery for the plasmid editor.

:class:`AutosaveManager` debounces document changes with a ``QTimer`` and
writes a single ``recovery.json`` file atomically via the native JSON writer.
Recovery is explicit: :meth:`AutosaveManager.recover` returns the saved
document and never deletes the file automatically. An empty document is never
written over an existing recovery file.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QObject, QTimer

from primut_plasmid_editor.io.native_json import read_native, write_native
from primut_plasmid_editor.model.document import PlasmidDocument

RECOVERY_FILENAME = "recovery.json"


class AutosaveManager(QObject):
    """Debounced, atomic autosave to a recovery file in ``recovery_dir``."""

    def __init__(self, recovery_dir: str | Path, delay_ms: int = 500, parent: QObject | None = None) -> None:
        """Create the manager; no file is written until :meth:`save_now`."""
        super().__init__(parent)
        self._path = Path(recovery_dir) / RECOVERY_FILENAME
        self._document: PlasmidDocument | None = None
        self._dirty = False
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(max(int(delay_ms), 0))
        self._timer.timeout.connect(self.save_now)

    # ------------------------------------------------------------- readback

    @property
    def recovery_path(self) -> Path:
        """Return the recovery file path."""
        return self._path

    @property
    def is_dirty(self) -> bool:
        """Return ``True`` when the document has unsaved changes."""
        return self._dirty

    # --------------------------------------------------------------- update

    def schedule(self, document: PlasmidDocument) -> None:
        """Record ``document`` as pending and (re)start the debounce timer."""
        self._document = document
        self._dirty = True
        self._timer.start()

    def save_now(self) -> bool:
        """
        Write the pending document to the recovery file.

        Returns ``True`` when the file was written. A missing or empty document
        is never written over an existing recovery file; a write failure leaves
        the previous file untouched (the native writer is atomic) and keeps the
        manager dirty.
        """
        self._timer.stop()
        document = self._document
        if document is None or not document.sequence:
            return False
        try:
            write_native(document, self._path)
        except Exception:
            return False
        self._dirty = False
        return True

    def recover(self) -> PlasmidDocument | None:
        """Return the recovered document, or ``None`` if absent or invalid; never deletes it."""
        if not self._path.exists():
            return None
        try:
            return read_native(self._path)
        except Exception:
            return None

    def clear(self) -> None:
        """Stop autosaving, delete the recovery file, and reset the dirty flag."""
        self._timer.stop()
        self._path.unlink(missing_ok=True)
        self._document = None
        self._dirty = False
