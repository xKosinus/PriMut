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

from PySide6.QtCore import QPoint, Qt, QTimer, Signal
from PySide6.QtGui import QKeySequence, QShortcut
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QFileDialog,
    QMenu,
    QMessageBox,
    QScrollArea,
    QSplitter,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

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
from primut_plasmid_editor.model.enzymes import COMMON_ENZYMES, Cutsite, find_cutsites
from primut_plasmid_editor.model.orfs import ORF, find_orfs
from primut_plasmid_editor.model.overlay import EditorOverlay
from primut_plasmid_editor.model.search import SearchMatch, find_annotations, find_sequence
from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.render.palette import EditorTheme
from primut_plasmid_editor.render.viewport import Viewport
from primut_plasmid_editor.view.circular import CircularMapView
from primut_plasmid_editor.view.linear import LinearMapView
from primut_plasmid_editor.view.minimap import MinimapView
from primut_plasmid_editor.view.sequence import SequenceView
from primut_plasmid_editor.widgets.annotation_dialogs import CDSDialog, FeatureDialog, PrimerDialog
from primut_plasmid_editor.widgets.enzyme_dialog import EnzymeDialog
from primut_plasmid_editor.widgets.find_bar import FindBar
from primut_plasmid_editor.widgets.inspector import InspectorPanel
from primut_plasmid_editor.widgets.orf_dialog import ORFDialog
from primut_plasmid_editor.widgets.protein_view import ProteinView
from primut_plasmid_editor.widgets.status_bar import StatusBar
from primut_plasmid_editor.widgets.toolbar import EditorToolBar

DEFAULT_AUTOSAVE_DIR = Path.home() / ".primut" / "editor_recovery"

#: File-dialog filter for opening plasmids. Uppercase variants are listed
#: explicitly because Qt's native filters are case-sensitive on Linux, and an
#: ``All files`` entry lets users pick unusual extensions (the open path
#: dispatches by lowercased suffix).
OPEN_PLASMID_FILTER = (
    "Plasmid files (*.gb *.gbk *.genbank *.gbf *.gbff *.seq *.fa *.fasta *.json *.dna "
    "*.GB *.GBK *.GENBANK *.GBF *.GBFF *.SEQ *.FA *.FASTA *.JSON *.DNA);;All files (*)"
)


def _unique_id(prefix: str, existing: set[str]) -> str:
    """Return ``prefix-N`` for the first unused ``N`` in ``existing``."""
    index = 1
    while f"{prefix}-{index}" in existing:
        index += 1
    return f"{prefix}-{index}"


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
        self._highlight_id: str | None = None
        self._pending_scroll: int | None = None
        self._overlay: EditorOverlay | None = None
        self._read_only = False
        self._path: Path | None = None
        self._enzymes: list[str] = list(COMMON_ENZYMES)

        self._circular_view = CircularMapView()
        self._linear_view = LinearMapView()
        self._sequence_view = SequenceView()
        self._protein_view = ProteinView()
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
        self._sequence_scroll = QScrollArea(self)
        self._sequence_scroll.setWidgetResizable(True)
        self._sequence_scroll.setWidget(self._sequence_view)
        self._tabs.addTab(self._sequence_scroll, "Sequence")
        self._tabs.addTab(self._protein_view, "Protein")
        self._tabs.currentChanged.connect(self._on_tab_changed)

        self._minimap = MinimapView()
        self._minimap.setVisible(False)

        views = QWidget(self)
        views_layout = QVBoxLayout(views)
        views_layout.setContentsMargins(0, 0, 0, 0)
        views_layout.setSpacing(0)
        views_layout.addWidget(self._tabs, stretch=1)
        views_layout.addWidget(self._minimap)

        self._splitter = QSplitter(Qt.Orientation.Horizontal, self)
        self._splitter.addWidget(views)
        self._splitter.addWidget(self._inspector)
        self._splitter.setStretchFactor(0, 1)
        self._splitter.setStretchFactor(1, 0)
        self._splitter.setCollapsible(1, True)
        layout.addWidget(self._splitter, stretch=1)

        layout.addWidget(self._status)

        self._circular_view.selectionChanged.connect(self._on_view_selection)
        self._linear_view.selectionChanged.connect(self._on_view_selection)
        self._linear_view.viewportChanged.connect(self._on_linear_viewport_changed)
        self._minimap.viewportDragged.connect(self._on_minimap_dragged)
        self._sequence_view.scrollRequested.connect(self._sequence_scroll.verticalScrollBar().setValue)
        for view in (self._circular_view, self._linear_view, self._sequence_view):
            view.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
            view.contextRequested.connect(self._on_context_menu)
        self._escape_shortcut = QShortcut(QKeySequence(Qt.Key.Key_Escape), self)
        self._escape_shortcut.activated.connect(self.clear_selection)
        self._select_all_shortcut = QShortcut(QKeySequence.StandardKey.SelectAll, self)
        self._select_all_shortcut.activated.connect(self.select_all)
        self._zoom_in_shortcut = QShortcut(QKeySequence(Qt.Key.Key_Plus), self)
        self._zoom_in_shortcut.activated.connect(self.zoom_in)
        self._zoom_out_shortcut = QShortcut(QKeySequence(Qt.Key.Key_Minus), self)
        self._zoom_out_shortcut.activated.connect(self.zoom_out)
        self._fit_shortcut = QShortcut(QKeySequence("Ctrl+0"), self)
        self._fit_shortcut.activated.connect(self.fit_view)
        self._delete_shortcut = QShortcut(QKeySequence.StandardKey.Delete, self)
        self._delete_shortcut.activated.connect(self.delete_selection)
        self._sequence_view.selectionChanged.connect(self._on_view_selection)
        self._circular_view.annotationActivated.connect(self._on_annotation_activated)
        self._linear_view.annotationActivated.connect(self._on_annotation_activated)
        self._inspector.noteChanged.connect(self._on_note_changed)
        self._inspector.editRequested.connect(self._on_edit_requested)
        self._find_bar.matchSelected.connect(self._on_match_selected)
        self._find_bar.queryChanged.connect(self.find_text)

        self._find_shortcut = QShortcut(QKeySequence.StandardKey.Find, self)
        self._find_shortcut.activated.connect(self._toggle_find_bar)
        self._feature_shortcut = QShortcut(QKeySequence("Ctrl+Shift+F"), self)
        self._feature_shortcut.activated.connect(self._add_feature_dialog)
        self._primer_shortcut = QShortcut(QKeySequence("Ctrl+Shift+P"), self)
        self._primer_shortcut.activated.connect(self._add_primer_dialog)
        self._cds_shortcut = QShortcut(QKeySequence("Ctrl+Shift+C"), self)
        self._cds_shortcut.activated.connect(self._add_cds_dialog)

        self._toolbar.featureRequested.connect(self._add_feature_dialog)
        self._toolbar.primerRequested.connect(self._add_primer_dialog)
        self._toolbar.cdsRequested.connect(self._add_cds_dialog)
        self._toolbar.findRequested.connect(self._toggle_find_bar)
        self._toolbar.enzymesRequested.connect(self._choose_enzymes)
        self._toolbar.orfRequested.connect(self._find_orfs_dialog)
        self._toolbar.inspectorRequested.connect(self.show_inspector)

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
        self._highlight_id = None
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
        self._highlight_id = None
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

    # ---------------------------------------------------------- analysis

    def compute_cutsites(self, enzymes: list[str] | None = None) -> list[Cutsite]:
        """Return the cutsites of ``enzymes`` (default: current selection) on the document."""
        if self._document is None:
            return []
        names = enzymes if enzymes is not None else self._enzymes
        return find_cutsites(
            self._document.sequence,
            enzymes=names,
            circular=self._document.topology == "circular",
        )

    def set_enzymes(self, enzymes: list[str]) -> None:
        """Set the enzymes used for cutsites and recompute them in the views."""
        self._enzymes = list(enzymes)
        self._refresh_cutsites()

    def compute_orfs(self, min_aa: int = 30) -> list[ORF]:
        """Return the ORFs of the current document."""
        if self._document is None:
            return []
        return find_orfs(
            self._document.sequence,
            min_aa=min_aa,
            circular=self._document.topology == "circular",
        )

    # --------------------------------------------------------- dialog actions

    def _add_feature_dialog(self) -> None:
        """Show the feature dialog and add the result (no-op on cancel)."""
        if self._blocked():
            return
        dialog = FeatureDialog(self)
        if self._selection is not None:
            dialog.set_values(start=self._selection.start, end=self._selection.end)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            self._add_from_builder(dialog.annotation, "feature")

    def _add_primer_dialog(self) -> None:
        """Show the primer dialog and add the result (no-op on cancel)."""
        if self._blocked():
            return
        dialog = PrimerDialog(self)
        if self._selection is not None:
            sequence = self._document.sequence[self._selection.start : self._selection.end] if self._document else ""
            dialog.set_values(start=self._selection.start, end=self._selection.end, sequence=sequence)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            self._add_from_builder(dialog.annotation, "primer")

    def _add_cds_dialog(self) -> None:
        """Show the CDS dialog and add the result (no-op on cancel)."""
        if self._blocked():
            return
        dialog = CDSDialog(self)
        if self._selection is not None:
            dialog.set_values(start=self._selection.start, end=self._selection.end)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            self._add_from_builder(dialog.annotation, "cds")

    def _choose_enzymes(self) -> None:
        """Let the user pick enzymes, then recompute and show cutsites."""
        dialog = EnzymeDialog(self)
        dialog.set_selected(self._enzymes)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            self.set_enzymes(dialog.selected_enzymes())

    def _find_orfs_dialog(self) -> None:
        """Detect ORFs, let the user pick some, and add them as annotations."""
        orfs = self.compute_orfs()
        if not orfs:
            self.statusMessage.emit("No ORFs found")
            return
        dialog = ORFDialog(orfs, self)
        if dialog.exec() != QDialog.DialogCode.Accepted:
            return
        existing = {annotation.id for annotation in self._document.annotations} if self._document else set()
        annotations = []
        for orf in dialog.selected_orfs():
            annotation_id = _unique_id("orf", existing)
            existing.add(annotation_id)
            annotations.append(orf.to_annotation(annotation_id))
        self.add_annotations(annotations)

    def _add_from_builder(self, builder: object, kind: str) -> None:
        """Build an annotation with a unique id and add it via the undo stack."""
        existing = {annotation.id for annotation in self._document.annotations} if self._document else set()
        try:
            annotation = builder(_unique_id(kind, existing))  # type: ignore[operator]
        except Exception as exc:
            self.statusMessage.emit(str(exc))
            return
        self.add_annotation(annotation)

    def _blocked(self) -> bool:
        """Return True (and report why) when no editable document is loaded."""
        if self._document is None:
            self.statusMessage.emit("Open a plasmid first")
            return True
        if self._read_only:
            self.statusMessage.emit("Document is read-only")
            return True
        return False

    def _refresh_cutsites(self) -> None:
        """Recompute cutsites for the configured enzymes and push them to the map views."""
        cutsites = self.compute_cutsites()
        for view in (self._circular_view, self._linear_view):
            view.set_cutsites(cutsites)
            view.set_show_cutsites(bool(cutsites))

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

    def reset_autosave_dir(self) -> None:
        """Restore the default autosave directory (:data:`DEFAULT_AUTOSAVE_DIR`)."""
        self._autosave = AutosaveManager(DEFAULT_AUTOSAVE_DIR, parent=self)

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
        self._refresh_cutsites()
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
        self._highlight_id = None
        self._selection = selection
        self._refresh_views()
        self._refresh_status()
        self.selectionChanged.emit(selection)

    # ------------------------------------------------------------- view zoom

    def set_residue_scheme(self, scheme: str) -> None:
        """Set the residue colour scheme used by the linear view's base/protein lanes."""
        self._linear_view.set_residue_scheme(scheme)

    def residue_scheme(self) -> str:
        """Return the residue colour scheme used by the linear view."""
        return self._linear_view.residue_scheme()

    @property
    def protein_view(self) -> ProteinView:
        """Return the read-only protein view of the CDS translations."""
        return self._protein_view

    def _active_view(self) -> object:
        """Return the view widget shown in the current tab."""
        widget = self._tabs.currentWidget()
        if widget is self._sequence_scroll:
            return self._sequence_view
        return widget

    def zoom_in(self) -> None:
        """Zoom the active view in by one step."""
        view = self._active_view()
        if view is self._linear_view:
            self._linear_view.zoom(self._linear_view.width() / 2, 1.25)
        elif view is self._circular_view:
            self._circular_view.zoom_at_pixel(self._circular_view.width() / 2, self._circular_view.height() / 2, 1.25)
        elif view is self._sequence_view:
            self._sequence_view.zoom_in()

    def zoom_out(self) -> None:
        """Zoom the active view out by one step."""
        view = self._active_view()
        if view is self._linear_view:
            self._linear_view.zoom(self._linear_view.width() / 2, 1 / 1.25)
        elif view is self._circular_view:
            self._circular_view.zoom_at_pixel(
                self._circular_view.width() / 2, self._circular_view.height() / 2, 1 / 1.25
            )
        elif view is self._sequence_view:
            self._sequence_view.zoom_out()

    def fit_view(self) -> None:
        """Reset the active view to show the whole sequence."""
        view = self._active_view()
        if view is self._linear_view:
            self._linear_view.fit()
        elif view is self._circular_view:
            self._circular_view.fit()

    def delete_selection(self) -> None:
        """Delete the selected range after confirmation (no-op when empty)."""
        selection = self._selection
        if selection is None or selection.length == 0 or self._document is None:
            return
        start, end = selection.normalized(len(self._document.sequence), circular=False)
        answer = QMessageBox.question(
            self,
            "Delete bases",
            f"Delete {end - start} bases at {start}-{end}?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
        )
        if answer == QMessageBox.StandardButton.Yes:
            self.delete_range(start, end)

    def select_all(self) -> None:
        """Select the whole sequence."""
        if self._document is None:
            return
        self.select_range(0, len(self._document.sequence))

    def clear_selection(self) -> None:
        """Clear the current selection in every view."""
        self._highlight_id = None
        self._selection = None
        self._refresh_views()
        self._refresh_status()
        self.selectionChanged.emit(None)

    def _annotation_at(self, position: int | None) -> Annotation | None:
        """Return the first annotation containing ``position``, if any."""
        if self._document is None or position is None:
            return None
        for annotation in self._document.annotations:
            if any(segment.contains(position) for segment in annotation.segments):
                return annotation
        return None

    def build_context_menu(self, position: int | None) -> QMenu:
        """Return the context menu for ``position`` (Edit/Delete/Copy/Note)."""
        menu = QMenu(self)
        annotation = self._annotation_at(position)
        if annotation is not None:
            menu.addAction("Edit", lambda: self.edit_annotation(annotation.id, {}))
            menu.addAction("Delete", lambda: self.delete_annotation(annotation.id))
            menu.addAction(
                "Copy sequence",
                lambda: QApplication.clipboard().setText(
                    self._document.sequence[annotation.start : annotation.end] if self._document else ""
                ),
            )
            menu.addAction("Add note", lambda: self._inspector.set_annotation(annotation))
            if annotation.kind == "cds":
                menu.addAction(
                    "Set as target CDS",
                    lambda: self.update_annotation(annotation.id, {"is_target": True}),
                )
        else:
            menu.addAction("Select all", self.select_all)
            menu.addAction("Find", lambda: self.show_find_bar(True))
        return menu

    def _on_context_menu(self, position: int | None, point: object) -> None:
        """Show the context menu at ``point``."""
        menu = self.build_context_menu(position)
        if isinstance(point, (tuple, list)):
            menu.exec(QPoint(int(point[0]), int(point[1])))
        elif isinstance(point, QPoint):
            menu.exec(point)

    def _on_linear_viewport_changed(self, viewport: Viewport) -> None:
        """Keep the minimap in sync and show it only while the linear view is zoomed."""
        self._minimap.set_viewport(viewport)
        self._minimap.setVisible(self._tabs.currentWidget() is self._linear_view and not viewport.is_fit)

    def _on_minimap_dragged(self, start: float) -> None:
        """Scroll the linear view to the window dragged in the minimap."""
        viewport = self._linear_view.viewport
        self._linear_view.set_viewport(Viewport(start=start, span=viewport.span, length=viewport.length))

    def _on_tab_changed(self, _index: int) -> None:
        """Show the minimap only on the zoomed linear tab; refresh the sequence viewport."""
        self._minimap.setVisible(
            self._tabs.currentWidget() is self._linear_view and not self._linear_view.viewport.is_fit
        )
        if self._tabs.currentIndex() == 2:
            QTimer.singleShot(0, self._refresh_sequence_viewport)
            QTimer.singleShot(0, self._apply_pending_scroll)

    def _refresh_sequence_viewport(self) -> None:
        """Tell the sequence view how tall its visible window is (for caret scrolling)."""
        self._sequence_view.set_viewport_height(self._sequence_scroll.viewport().height())

    def _apply_pending_scroll(self) -> None:
        """Scroll the sequence view to the last clicked annotation, once."""
        if self._pending_scroll is None:
            return
        self._sequence_view.scroll_to(self._pending_scroll)
        self._pending_scroll = None

    def _on_annotation_activated(self, annotation: Annotation) -> None:
        """Select the clicked annotation's bases, show it in the inspector, and relay the signal."""
        first = annotation.segments[0]
        self.select_range(first.start, first.end)
        self._highlight_id = annotation.id
        self._refresh_views()
        self._inspector.set_annotation(annotation)
        # Scroll now if the sequence is visible, otherwise when its tab opens.
        self._pending_scroll = first.start
        if self._tabs.currentWidget() is self._sequence_scroll:
            self._apply_pending_scroll()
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
            OPEN_PLASMID_FILTER,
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
        self._minimap.set_document(self._document)
        self._minimap.set_viewport(self._linear_view.viewport)
        self._sequence_view.set_viewport_height(self._sequence_scroll.viewport().height())
        self._sequence_view.set_caret(self._selection.start if self._selection else -1)
        highlight = self._document.get_annotation(self._highlight_id) if self._highlight_id else None
        self._sequence_view.set_highlight(highlight)
        self._protein_view.set_document(self._document)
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
        self._status.set_autosave_state(self._autosave.is_dirty)
