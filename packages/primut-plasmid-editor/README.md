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
sequence views in tabs, with a toolbar (Open/Save/Undo/Redo) and a status bar.
It owns the current `PlasmidDocument` and an undo stack; every edit checks the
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
- `update_annotation(annotation_id: str, changes: dict[str, object])`
- `delete_annotation(annotation_id: str)`
- `undo()` / `redo()`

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

## Phase 2 (out of scope here)

The following are explicitly out of scope for Phase 1 and are deferred to
Phase 2:

- dialogs, an annotation inspector, and find/search;
- restriction enzymes and ORF finding;
- plan overlays (mutations, primers, notes) shared with PriMut;
- autosave and version history of the document;
- zoom/pan and virtualization of the sequence view;
- worker-thread parsing (the 50 kb < 300 ms performance target).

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
