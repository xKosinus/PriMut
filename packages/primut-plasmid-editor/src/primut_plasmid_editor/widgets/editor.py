"""
The embeddable plasmid editor widget.

A ``QWidget`` composing the circular, linear, and sequence views in tabs, with
a toolbar (Open/Save/Undo/Redo) and a status bar. It owns the current
:class:`PlasmidDocument` and an :class:`UndoStack`: every edit checks the
read-only flag, is applied through the undo stack, and the views and signals
are kept in sync. Opening and saving go through the ``io`` dispatch helpers.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QKeySequence, QShortcut
from PySide6.QtWidgets import QFileDialog, QSplitter, QTabWidget, QVBoxLayout, QWidget

from primut_plasmid_editor.commands.undo import UndoStack
from primut_plasmid_editor.io import open_document, save_document
from primut_plasmid_editor.model.annotations import Annotation, CDSAnnotation, PrimerAnnotation
from primut_plasmid_editor.model.autosave import AutosaveManager
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.edits import (
    AddAnnotation,
    AddAnnotations,
    DeleteAnnotation,
    DeleteRange,
    EditCommand,
    InsertBases,
    ReplaceRange,
    UpdateAnnotation,
)
from primut_plasmid_editor.model.overlay import EditorOverlay
from primut_plasmid_editor.model.search import SearchMatch, find_annotations, find_sequence
from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.render.palette import EditorTheme
from primut_plasmid_editor.view.circular import CircularMapView
from primut_plasmid_editor.view.linear import LinearMapView
from primut_plasmid_editor.view.sequence import SequenceView
from primut_plasmid_editor.widgets.find_bar import FindBar
from primut_plasmid_editor.widgets.inspector import InspectorPanel
from primut_plasmid_editor.widgets.status_bar import StatusBar
from primut_plasmid_editor.widgets.toolbar import EditorToolBar

DEFAULT_AUTOSAVE_DIR = Path.home() / ".primut" / "editor_recovery"


class PlasmidEditorWidget(QWidget):
    """The embeddable plasmid editor: toolbar, tabbed views, and status bar."""

    documentChanged = Signal(object)
    """Emitted with the new :class:`PlasmidDocument` after any document change."""

    selectionChanged = Signal(object)
    """Emitted with the new :class:`Selection` when the selection changes."""

    annotationActivated = Signal(object)
    """Emitted with the :class:`Annotation` when an annotation is clicked in a view."""

    saveRequested = Signal(object)
    """Emitted with the saved :class:`Path` after a successful save."""

    statusMessage = Signal(str)
    """Emitted with a human-readable status string."""

    def __init__(self, autosave_dir: str | Path | None = None) -> None:
        """Create the editor with no document and the default dark theme."""
        super().__init__()
        self._autosave = AutosaveManager(autosave_dir or DEFAULT_AUTOSAVE_DIR, parent=self)
        self._document: PlasmidDocument | None = None
        self._stack: UndoStack | None = None
        self._theme: EditorTheme = EditorTheme()
        self._selection: Selection | None = None
        self._overlay: EditorOverlay | None = None
        self._read_only = False
        self._path: Path | None = None

        self._circular_view = CircularMapView()
        self._linear_view = LinearMapView()
        self._sequence_view = SequenceView()
        self._toolbar = EditorToolBar(self)
        self._status = StatusBar()
        self._inspector = InspectorPanel()
        self._find_bar = FindBar()
        self._find_bar.setVisible(False)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addWidget(self._toolbar)
        layout.addWidget(self._find_bar)

        self._tabs = QTabWidget()
        self._tabs.addTab(self._circular_view, "Circular")
        self._tabs.addTab(self._linear_view, "Linear")
        self._tabs.addTab(self._sequence_view, "Sequence")

        self._splitter = QSplitter(Qt.Orientation.Horizontal, self)
        self._splitter.addWidget(self._tabs)
        self._splitter.addWidget(self._inspector)
        self._splitter.setStretchFactor(0, 1)
        self._splitter.setStretchFactor(1, 0)
        self._splitter.setCollapsible(1, True)
        layout.addWidget(self._splitter, stretch=1)

        layout.addWidget(self._status)

        self._circular_view.selectionChanged.connect(self._on_view_selection)
        self._linear_view.selectionChanged.connect(self._on_view_selection)
        self._sequence_view.selectionChanged.connect(self._on_view_selection)
        self._circular_view.annotationActivated.connect(self._on_annotation_activated)
        self._linear_view.annotationActivated.connect(self._on_annotation_activated)
        self._inspector.noteChanged.connect(self._on_note_changed)
        self._inspector.editRequested.connect(self._on_edit_requested)
        self._find_bar.matchSelected.connect(self._on_match_selected)
        self._find_bar.queryChanged.connect(self.find_text)

        self._find_shortcut = QShortcut(QKeySequence.StandardKey.Find, self)
        self._find_shortcut.activated.connect(self._toggle_find_bar)

        self._toolbar.openRequested.connect(self._open_dialog)
        self._toolbar.saveRequested.connect(self._save_current)
        self._toolbar.undoRequested.connect(self.undo)
        self._toolbar.redoRequested.connect(self.redo)

        # Surface every status message (file open/save results, edit errors) in
        # the embedded status bar, not just on the signal.
        self.statusMessage.connect(self._status.set_message)

        self._refresh_views()
        self._refresh_toolbar()
        self._refresh_status()

    # ------------------------------------------------------------------ state

    def document(self) -> PlasmidDocument | None:
        """Return the current document, or ``None`` before one is set."""
        return self._document

    @property
    def can_undo(self) -> bool:
        """Return ``True`` if there is an executed edit to undo."""
        return bool(self._stack and self._stack.can_undo)

    @property
    def can_redo(self) -> bool:
        """Return ``True`` if there is an undone edit to redo."""
        return bool(self._stack and self._stack.can_redo)

    @property
    def read_only(self) -> bool:
        """Return ``True`` while edits are ignored."""
        return self._read_only

    @property
    def overlay(self) -> EditorOverlay | None:
        """Return the plan overlay currently pushed to the views, if any."""
        return self._overlay

    # -------------------------------------------------------------- document

    def set_document(self, document: PlasmidDocument, *, read_only: bool = False) -> None:
        """
        Replace the document and its undo history.

        ``read_only`` also sets the read-only flag. The previous selection is
        cleared and all views are refreshed with the new document and the
        empty selection. Emits ``documentChanged``.
        """
        self._document = document
        self._stack = UndoStack(document)
        self._selection = None
        self._read_only = read_only
        self._commit_document(document)

    def set_read_only(self, read_only: bool) -> None:
        """Set the read-only flag; edits are ignored while it is set."""
        self._read_only = read_only
        self._refresh_status()

    def set_theme(self, theme: EditorTheme) -> None:
        """Apply ``theme`` to all three views and repaint them."""
        self._theme = theme
        for view in (self._circular_view, self._linear_view, self._sequence_view):
            view.set_theme(theme)

    def set_overlay(self, overlay: EditorOverlay | None) -> None:
        """
        Set (or clear) the read-only plan overlay and push it to all views.

        The overlay is host-supplied and never persisted by this widget;
        replacing the document keeps the current overlay.
        """
        self._overlay = overlay
        for view in (self._circular_view, self._linear_view, self._sequence_view):
            view.set_overlay(overlay)

    # ------------------------------------------------------------ interaction

    def focus_position(self, position: int) -> None:
        """Move the selection and caret to the zero-length selection at ``position``."""
        length = len(self._document.sequence) if self._document is not None else 0
        position = min(max(position, 0), length)
        self._selection = Selection(position, position)
        self._refresh_views()
        self._refresh_status()
        self.selectionChanged.emit(self._selection)

    def select_range(self, start: int, end: int) -> None:
        """
        Set the selection to the half-open range ``start .. end - 1``.

        Both bounds are clamped into ``[0, len(sequence)]``. The drag order is
        kept (``start > end`` stays a wrapping selection for circular maps);
        fully out-of-range bounds collapse to a zero-length selection at the
        nearest sequence edge.
        """
        length = len(self._document.sequence) if self._document is not None else 0
        clamped_start = min(max(start, 0), length)
        clamped_end = min(max(end, 0), length)
        # A range entirely outside the sequence collapses to a zero-length
        # selection at the nearest edge (its two clamped bounds would otherwise
        # read as a full-length selection).
        if min(start, end) > length or max(start, end) < 0:
            clamped_start = clamped_end
        self._selection = Selection(clamped_start, clamped_end)
        self._refresh_views()
        self._refresh_status()
        self.selectionChanged.emit(self._selection)

    # ------------------------------------------------------------------ edits

    def insert_bases(self, position: int, bases: str) -> None:
        """Insert ``bases`` at ``position`` (a no-op while read-only)."""
        self._execute(InsertBases(position, bases))

    def delete_range(self, start: int, end: int) -> None:
        """Delete the half-open range ``start .. end - 1`` (a no-op while read-only)."""
        self._execute(DeleteRange(start, end))

    def replace_range(self, start: int, end: int, bases: str) -> None:
        """Replace the half-open range ``start .. end - 1`` with ``bases``."""
        self._execute(ReplaceRange(start, end, bases))

    def add_annotation(self, annotation: Annotation) -> None:
        """Append ``annotation`` to the document."""
        self._execute(AddAnnotation(annotation))

    def update_annotation(self, annotation_id: str, changes: dict[str, object]) -> None:
        """Update the fields of the annotation ``annotation_id`` given in ``changes``."""
        self._execute(UpdateAnnotation(annotation_id, changes))

    def delete_annotation(self, annotation_id: str) -> None:
        """Remove the annotation ``annotation_id`` from the document."""
        self._execute(DeleteAnnotation(annotation_id))

    def add_annotations(self, annotations: list[Annotation]) -> None:
        """Append ``annotations`` in one undoable step (a no-op while read-only)."""
        if not annotations:
            return
        self._execute(AddAnnotations(list(annotations)))

    def add_feature(self, annotation: Annotation) -> None:
        """Append a feature annotation."""
        self.add_annotation(annotation)

    def add_primer(self, annotation: PrimerAnnotation) -> None:
        """Append a primer annotation."""
        self.add_annotation(annotation)

    def add_cds(self, annotation: CDSAnnotation) -> None:
        """Append a CDS annotation."""
        self.add_annotation(annotation)

    def edit_annotation(self, annotation_id: str, changes: dict[str, object]) -> None:
        """Apply ``changes`` to ``annotation_id`` through the undo stack."""
        self.update_annotation(annotation_id, changes)

    def show_inspector(self, visible: bool) -> None:
        """Show or hide the inspector side panel."""
        self._inspector.setVisible(visible)

    # ----------------------------------------------------------------- search

    @property
    def find_bar(self) -> FindBar:
        """Return the find bar."""
        return self._find_bar

    def show_find_bar(self, visible: bool = True) -> None:
        """Show or hide the find bar, focusing the query field when shown."""
        self._find_bar.setVisible(visible)
        if visible:
            self._find_bar.setFocus()

    def find_text(self, query: str) -> int:
        """
        Search the document for ``query`` and load the matches into the find bar.

        An empty query clears the matches. Returns the number of matches. The
        first match is selected immediately.
        """
        self._find_bar.set_query(query)
        if self._document is None or not query:
            self._find_bar.set_matches([])
            return 0
        matches = find_sequence(
            self._document.sequence,
            query,
            circular=self._document.topology == "circular",
        )
        matches += find_annotations(self._document, query)
        self._find_bar.set_matches(matches)
        if matches:
            self._find_bar.next_match()
        return len(matches)

    def _on_match_selected(self, match: SearchMatch) -> None:
        """Select the matched range in all views."""
        self.select_range(match.start, min(match.end, len(self._document.sequence) if self._document else match.end))

    @property
    def inspector(self) -> InspectorPanel:
        """Return the annotation inspector panel."""
        return self._inspector

    # --------------------------------------------------------------- autosave

    @property
    def autosave(self) -> AutosaveManager:
        """Return the autosave manager."""
        return self._autosave

    @property
    def is_dirty(self) -> bool:
        """Return ``True`` when the document has unsaved recovery changes."""
        return self._autosave.is_dirty

    def set_autosave_dir(self, path: str | Path) -> None:
        """Point autosave at ``path`` (used by hosts to avoid the user home)."""
        self._autosave = AutosaveManager(path, parent=self)

    def save_now(self) -> bool:
        """Write the current document to the recovery file immediately."""
        return self._autosave.save_now()

    def recover_autosave(self) -> PlasmidDocument | None:
        """Return the autosaved document for the host to load, if any."""
        return self._autosave.recover()

    def undo(self) -> None:
        """Undo the most recent edit (a no-op when there is nothing to undo)."""
        if self._stack is None or not self._stack.can_undo:
            return
        document = self._stack.undo()
        self._selection = None
        self._document = document
        self._commit_document(document)

    def redo(self) -> None:
        """Redo the most recently undone edit (a no-op when there is nothing to redo)."""
        if self._stack is None or not self._stack.can_redo:
            return
        document = self._stack.redo()
        self._selection = None
        self._document = document
        self._commit_document(document)

    # ---------------------------------------------------------------- file I/O

    def open_file(self, path: str | Path) -> bool:
        """
        Open the document at ``path`` and replace the current one.

        SnapGene (``.dna``) imports are opened read-only: editing is disabled
        and the remembered save path is cleared so a subsequent Save opens the
        Save As dialog. On failure the current document is kept, a
        ``statusMessage`` is emitted, and ``False`` is returned. On success
        ``True`` is returned.
        """
        target = Path(path)
        try:
            document = open_document(target)
        except Exception as exc:
            self.statusMessage.emit(f"Failed to open {target}: {exc}")
            return False
        if target.suffix.lower() == ".dna":
            self._path = None
            self.set_document(document, read_only=True)
            self.statusMessage.emit(f"Opened {target.name} (read-only): SnapGene import is read-only; save as GenBank")
            return True
        self._path = target
        self.set_document(document)
        self.statusMessage.emit(f"Opened {target.name}")
        return True

    def save_file(self, path: str | Path, fmt: str | None = None) -> bool:
        """
        Save the current document to ``path`` (format by ``fmt`` or extension).

        Emits ``saveRequested`` with the written path on success. On failure a
        ``statusMessage`` is emitted and ``False`` is returned.
        """
        if self._document is None:
            self.statusMessage.emit("Nothing to save")
            return False
        target = Path(path)
        try:
            written = save_document(self._document, target, fmt)
        except Exception as exc:
            self.statusMessage.emit(f"Failed to save {target}: {exc}")
            return False
        self._path = target
        self._autosave.clear()
        self.statusMessage.emit(f"Saved {target.name}")
        self.saveRequested.emit(written)
        return True

    # --------------------------------------------------------------- internals

    def _commit_document(self, document: PlasmidDocument) -> None:
        """Sync views, toolbar, status, and autosave after the document changed; emit the signal."""
        self._refresh_views()
        self._refresh_toolbar()
        self._refresh_status()
        self._autosave.schedule(document)
        self.documentChanged.emit(document)

    def _execute(self, command: EditCommand) -> None:
        """Apply ``command`` through the undo stack, syncing views and signals."""
        if self._read_only:
            return
        if self._stack is None:
            return
        try:
            document = self._stack.execute(command)
        except Exception as exc:
            self.statusMessage.emit(str(exc))
            return
        self._document = document
        self._commit_document(document)

    def _on_view_selection(self, selection: Selection) -> None:
        """Forward a view selection change and mirror it into all views."""
        self._selection = selection
        self._refresh_views()
        self._refresh_status()
        self.selectionChanged.emit(selection)

    def _on_annotation_activated(self, annotation: Annotation) -> None:
        """Show the activated annotation in the inspector and relay the signal."""
        self._inspector.set_annotation(annotation)
        self.annotationActivated.emit(annotation)

    def _on_note_changed(self, notes: str) -> None:
        """Persist an inspector note edit through the undo stack."""
        annotation = self._inspector.current_annotation
        if annotation is None:
            return
        self.update_annotation(annotation.id, {"notes": notes})

    def _on_edit_requested(self, annotation: Annotation) -> None:
        """Route an inspector edit request through the undo stack (notes kept)."""
        current = self._document.get_annotation(annotation.id) if self._document is not None else None
        if current is not None:
            self._inspector.set_annotation(current)

    def _toggle_find_bar(self) -> None:
        """Toggle the find bar, or focus its query field when already visible."""
        if self._find_bar.isVisible():
            self._find_bar.setFocus()
        else:
            self.show_find_bar(True)

    def _open_dialog(self) -> None:
        """Open the file dialog and load the chosen file, if any."""
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Open plasmid",
            str(Path.cwd()),
            "Plasmid files (*.gb *.gbk *.genbank *.fa *.fasta *.json *.dna)",
        )
        if path:
            self.open_file(path)

    def _save_current(self) -> None:
        """Save to the last path, or open the save dialog first."""
        if self._path is not None:
            self.save_file(self._path)
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save plasmid", str(Path.cwd()), "GenBank (*.gb)")
        if path:
            self.save_file(path)

    def _refresh_views(self) -> None:
        """Push the current document, theme, and selection into all three views."""
        if self._document is None:
            return
        for view in (self._circular_view, self._linear_view, self._sequence_view):
            view.set_document(self._document)
            view.set_theme(self._theme)
            view.set_selection(self._selection)
            view.set_overlay(self._overlay)
        self._sequence_view.set_caret(self._selection.start if self._selection else -1)
        # Re-resolve the inspected annotation: edits and undo replace the document.
        inspected = self._inspector.current_annotation
        if inspected is not None:
            self._inspector.set_annotation(self._document.get_annotation(inspected.id))

    def _refresh_toolbar(self) -> None:
        """Sync the toolbar's Undo/Redo action state with the undo stack."""
        self._toolbar.set_undo_state(self.can_undo, self.can_redo)

    def _refresh_status(self) -> None:
        """Update the status bar's context label from the current state."""
        name = self._document.name if self._document is not None else ""
        length = self._selection.length if self._selection else 0
        self._status.set_context(name, length, self._read_only)
