# primut-plasmid-editor

A standalone Qt6 (PySide6) plasmid editor for PriMut. It models a plasmid as
an immutable document (IUPAC DNA sequence + named annotations), renders it in
circular, linear, and sequence views, and supports selection, sequence edits,
annotation edits, undo/redo, and file I/O — all testable headlessly.

## Design constraints

- **Standalone package.** This is a member of the PriMut `uv` workspace, but it
  must not import the `primut` package or SQLModel. All of its domain types and
  persistence stay inside this package so it can be built and tested in
  isolation. The dependency direction is `primut` → `primut-plasmid-editor`,
  never the reverse.
- **No PriMut/SQLModel imports.** The editor does not depend on the main PriMut
  application or its database layer.
- **OVE inspiration.** The map drawing and interaction model are inspired by
  the Open Vector Editor (OVE, <https://ove.org>), which is distributed under
  the MIT license. This project is an independent implementation; no OVE code
  is copied.
- **Immutable documents.** `PlasmidDocument` is frozen: every edit method
  returns a *new* document. Coordinates are 0-based half-open everywhere.

## Installation

The package is a member of the PriMut workspace. From the repository root:

```bash
uv sync
```

This resolves the workspace (root `primut` plus `packages/primut-plasmid-editor`)
and installs the editor into the shared venv. On a headless machine, the Qt
runtime libraries (`libGL`, X11) must also be installed (e.g. `libgl1`,
`libegl1`, `libxkbcommon-x11-0`, `libxcb-cursor0` on Debian/Ubuntu).

## Standalone import

The editor imports without any PriMut dependency:

```python
from primut_plasmid_editor import (
    EditorTheme,
    PlasmidDocument,
    PlasmidEditorWidget,
    open_document,
    save_document,
)
```

The public API is re-exported from the package root (`primut_plasmid_editor`);
`PlasmidEditorWidget` is the only widget in the public surface.

## `PlasmidEditorWidget`

`PlasmidEditorWidget` is a `QWidget` composing the circular, linear, and
sequence views in tabs, an annotation inspector in a splitter, a find bar, and
a toolbar (Open/Save/Undo/Redo, Add Feature/Primer/CDS, Find, Enzymes, ORFs,
Inspector) with a status bar (message, autosave state, document context). It
owns the current `PlasmidDocument` and an undo stack; every edit checks the
read-only flag and is applied through the undo stack.

### Signals

| Signal                | Payload              | Emitted                                        |
|-----------------------|----------------------|------------------------------------------------|
| `documentChanged`     | `PlasmidDocument`    | after any document change                      |
| `selectionChanged`    | `Selection`          | when the selection changes                     |
| `annotationActivated` | `Annotation`         | when an annotation is clicked in a view        |
| `saveRequested`       | `Path`               | after a successful save                        |
| `statusMessage`       | `str`                | human-readable status updates                  |

### Document and state

- `document() -> PlasmidDocument | None` — the current document, or `None`.
- `set_document(document, *, read_only=False)` — replace the document and its
  undo history (clearing the selection); emits `documentChanged`.
- `set_read_only(read_only: bool)` — while set, edits are ignored.
- `read_only: bool`, `can_undo: bool`, `can_redo: bool` — state properties.
- `set_theme(theme: EditorTheme)` — apply a theme to all three views.

### Selection and interaction

- `focus_position(position: int)` — move the caret to a zero-length selection.
- `select_range(start: int, end: int)` — select the half-open range
  `start .. end - 1`, clamped into `[0, len(sequence)]` (drag order kept).

### Edits (all no-ops while read-only)

- `insert_bases(position: int, bases: str)`
- `delete_range(start: int, end: int)`
- `replace_range(start: int, end: int, bases: str)`
- `add_annotation(annotation: Annotation)`
- `add_annotations(annotations: list[Annotation])` — bulk add as one undo step
- `add_feature(annotation)` / `add_primer(annotation)` / `add_cds(annotation)`
- `update_annotation(annotation_id: str, changes: dict[str, object])`
- `edit_annotation(annotation_id: str, changes: dict[str, object])`
- `delete_annotation(annotation_id: str)`
- `undo()` / `redo()`

### Dialogs, inspector, and plan overlays

- `add_feature_dialog`/`add_primer_dialog`/`add_cds_dialog` are triggered by the
  toolbar and the shortcuts `Ctrl+Shift+F` (feature), `Ctrl+Shift+P` (primer),
  and `Ctrl+Shift+C` (CDS). The dialogs build annotations through the model
  constructors (`FeatureDialog`, `PrimerDialog`, `CDSDialog`), so invalid input
  is rejected rather than added.
- `inspector: InspectorPanel` shows the selected annotation (name, kind,
  coordinates, strand, protein, notes). Note edits go through the undo stack;
  `show_inspector(visible: bool)` toggles the panel (toolbar *Inspector*).
- `set_overlay(overlay: EditorOverlay | None)` / `overlay` render read-only plan
  marks: mutations (codon highlight), primers, and notes.

### Zoom, pan, and navigation

- **Linear map:** wheel zooms around the cursor; middle-button drag pans; a
  minimap appears under the map while zoomed and can be dragged to scroll.
- **Circular map:** wheel performs eccentric (angular) zoom - the visible span
  shrinks while the ring widens to fit the widget. Zoomed, the ring is drawn as
  an open arc with end caps and an `xN` badge, and the centre shows the visible
  range. `Shift`+drag rotates; double-click on empty space resets to the closed
  ring. Below `DETAIL_BAND_SPAN_BP` visible bases (100 by default, a tunable
  constant in `render/arc_viewport.py`) the view switches to a straight detail
  band with base letters and annotation lanes.
- **Sequence view:** virtualized (only visible rows are painted) and scrollable;
  `zoom_in()`/`zoom_out()` switch between 60/120/240 bases per row. The caret
  scrolls into view automatically.
- Annotation labels are collision-aware and appear only when zoomed in
  enough to have room.

### Find, enzymes, ORFs

- `find_bar: FindBar`, `find_text(query) -> int`, `show_find_bar(visible)`.
  `Ctrl+F` toggles the find bar. Search is case-insensitive and overlapping; on
  circular documents it also matches across the origin. Annotation names,
  notes, and qualifier values are searched too. Selecting a match sets the
  selection in every view.
- `compute_cutsites(enzymes=None) -> list[Cutsite]` and `set_enzymes(list[str])`.
  The curated palindromic enzyme set (`COMMON_ENZYMES`) is used; the *Enzymes*
  action opens the selection dialog and repaints the cutsite ticks.
- `compute_orfs(min_aa=30) -> list[ORF]`. The *ORFs* action detects ORFs (both
  strands) and adds the selected ones as `orf` annotations via one undo step.

### Autosave and recovery

- `PlasmidEditorWidget(autosave_dir=None)` / `set_autosave_dir(path)` choose the
  recovery directory (default `~/.primut/editor_recovery`).
- Every document change schedules a debounced write of `recovery.json`
  (atomic). An empty or absent document is never written over an existing
  recovery file.
- `is_dirty`, `save_now() -> bool`, `recover_autosave() -> PlasmidDocument | None`.
  Recovery is explicit: the host loads the returned document if it wants to.
  A successful `save_file` clears the recovery file.
- The status bar shows `saved`/`unsaved`.

### File I/O

- `open_file(path) -> bool` — open and replace the current document.
  SnapGene (`.dna`) imports open read-only with the save path cleared.
- `save_file(path, fmt=None) -> bool` — save to `path` (format by `fmt` or
  file extension).

## Supported formats

| Format     | Extensions                  | Read | Write |
|------------|-----------------------------|------|-------|
| GenBank    | `.gb`, `.gbk`, `.genbank`   | yes  | yes   |
| FASTA      | `.fa`, `.fasta`             | yes  | yes (sequence only) |
| Native JSON| `.json`                     | yes  | yes (lossless) |
| SnapGene   | `.dna`                      | yes (read-only) | no |

`open_document(path)` dispatches by extension; `save_document(document, path,
fmt=None)` dispatches by extension or explicit `fmt` (`"genbank"`, `"fasta"`,
`"json"`). Saving to a `.dna` path raises `ValueError` (SnapGene export is not
supported).

Opening a file with more than one record raises `ValueError` ("file contains
more than one record; multi-record import is not yet supported"); the
multi-record chooser is Phase 2 scope.

Writers derive a whitespace-free record id from the document name
(whitespace runs become `_`, truncated to at most 16 characters, and the
literal `plasmid` if nothing is left) and keep the full name as the record
description. Saves are atomic: the target is replaced only after a complete
write, so a failed save leaves an existing file untouched.

**Join order limitation.** A multi-segment annotation stores its segments
sorted by start position, and compound GenBank locations are read as sorted
segments. A feature whose join crosses the origin (`join(240..300,1..60)`)
therefore re-exports as a join of sorted segments: the biological join order
(where the first part is not the leftmost one) is not preserved in Phase 1.
Order-preserving joins are Phase 2 model work.

## Phase 1 scope

Phase 1 delivers the editor foundation:

- the package scaffold and workspace wiring;
- the immutable `PlasmidDocument` model with `Segment`-based annotations
  (generic, CDS, primer) and 0-based half-open coordinates;
- selection, sequence edits (insert/delete/replace), annotation edits, and
  snapshot-based undo/redo;
- GenBank, FASTA, native-JSON, and SnapGene (read-only) file I/O;
- circular, linear, and sequence views with hit-testing and selection;
- the embeddable `PlasmidEditorWidget` with toolbar and status bar;
- a headless test suite (the editor test suite) that runs without a display.

Phase 2A (interaction completion) adds:

- plan overlays (mutations, primers, notes) rendered in all views;
- translation tracks (frames 0/1/2 and reverse-complement -1/-2/-3);
- restriction cutsites with an enzyme selection dialog (`COMMON_ENZYMES`);
- ORF detection and an ORF dialog that adds chosen ORFs as annotations;
- annotation creation dialogs and the annotation inspector;
- the find bar and sequence/annotation search;
- debounced autosave with explicit recovery;
- toolbar actions, keyboard shortcuts, and autosave status.

## Phase 2B (implemented)

- zoom/pan on the linear map (with minimap) and eccentric angular zoom plus
  open-arc / detail-band rendering on the circular map;
- virtualized, scrollable sequence view with 60/120/240 densities;
- collision-aware labels, selection gestures (shift-click, drag, double-click,
  Escape), and context menus;
- keyboard shortcuts: `+`/`-` zoom, `Ctrl+0` fit, `Ctrl+A` select all,
  `Esc` clear, `Delete` delete selection, `F2` edit, plus the Phase 2A set;
- measured performance on a 50 kb plasmid with 500 annotations: linear paint
  p95 ~1.3 ms, sequence paint p95 ~2.0 ms, caret move < 1 ms (budgets 40/40/16).

Still deferred: worker-thread parsing, a GC-content track, persisted track
visibility, and custom enzyme managers/digest gels/PCR.

## Headless testing

Tests run headlessly via the `qapp` fixture in `tests/conftest.py`, which sets
`QT_QPA_PLATFORM=offscreen`. The `libGL`/X11 runtime libraries must be
installed (they are on the development machine).

Headless test command (from the repository root):

```bash
uv run pytest packages/primut-plasmid-editor/tests -q
```

The package tests and source never import `primut` or SQLModel; they are
collected by the root `pytest` run as well (`testpaths` includes both trees).
