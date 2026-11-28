# PriMut Workflow v2 — Phase 1 Plasmid Editor Foundation Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Create the standalone `primut-plasmid-editor` package: a validated plasmid document model, GenBank/FASTA/SnapGene/native-JSON I/O, and Qt6 circular/linear/sequence views plus an embeddable editor widget that can open, view, edit, undo, and save a GenBank plasmid headlessly.

**Architecture:** A new `uv` workspace package with a pure pydantic document model and pure-Python layout/hit-testing, Biopython-backed file I/O, and PySide6/QPainter views. The package imports neither `primut` nor SQLModel. The editor widget composes the three views and owns a snapshot-based undo stack; dialogs, inspector, find, enzymes, ORFs, overlays, and autosave are Phase 2.

**Tech Stack:** Python 3.13, PySide6 6.11, pydantic 2, Biopython ≥ 1.88, pytest, ruff, zuban.

**Spec:** `docs/development/PriMut_software_specification.md` v2.0, especially §5.3–§5.8, §5.11–§5.13.

## Global Constraints

- Python **3.13**; type hints on every function; docstrings on public APIs; ruff line length **120**.
- Internal coordinates are **0-based, half-open** `[start, end)`; GenBank conversion happens only in `io/genbank.py`.
- Annotations with joins/origin crossings use an ordered `segments` list; never `start > end`.
- The editor package must not import `primut`, SQLModel, or any database module.
- No QtWebEngine, no JavaScript, no browser engine.
- No SnapGene export in Phase 1 (import only); GenBank/FASTA/native JSON export are required.
- No alignment, AB1/chromatogram, digest, PCR, custom enzymes, protein editing, or version-history views.
- All edits produce a new `PlasmidDocument`; the previous document is never mutated.
- All GUI tests run headless with `QT_QPA_PLATFORM=offscreen`.
- Phase 1 views render the full document; virtualization/performance work belongs to Phase 2.
- Existing PriMut imports and tests must keep working; the package is additive.

## Review Focus

1. A GenBank feature with a join or an origin crossing must round-trip without shifting a base.
2. A sequence edit must move/trim/drop overlapping annotations correctly, including a CDS that loses its start or stop.
3. Undo after a delete-then-save flow must restore the exact sequence and annotations.
4. A malformed/empty SnapGene or GenBank file must fail with a clear error and leave the current document unchanged.
5. A click in each view must select the expected position/annotation under HiDPI/offscreen rendering.

---

### Task 1: Create the workspace package and test wiring

**Files:**
- Create: `packages/primut-plasmid-editor/pyproject.toml`
- Create: `packages/primut-plasmid-editor/README.md`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/__init__.py`
- Create: `packages/primut-plasmid-editor/tests/__init__.py`
- Create: `packages/primut-plasmid-editor/tests/conftest.py`
- Create: `packages/primut-plasmid-editor/tests/test_package.py`
- Modify: `pyproject.toml` (workspace, source, dependency, pytest testpaths, zuban command docs)
- Modify: `.github/workflows/ci.yml` (zuban paths, tests already run via testpaths)

**Interfaces:**
- Produces: importable `primut_plasmid_editor` with `__version__ = "0.1.0"`.
- Produces: `packages/primut-plasmid-editor/tests/conftest.py::qapp` fixture (session-scoped `QApplication`).
- Produces: root `uv` workspace membership `packages/*` and source mapping for `primut-plasmid-editor`.

- [ ] **Step 1: Write the failing package test**

Create `tests/test_package.py`:

```python
"""Smoke tests for the standalone plasmid-editor package."""

from __future__ import annotations

import primut_plasmid_editor


def test_package_version() -> None:
    assert primut_plasmid_editor.__version__ == "0.1.0"
```

Create `tests/conftest.py`:

```python
"""Headless Qt setup for editor tests."""

from __future__ import annotations

import os
from collections.abc import Iterator

import pytest
from PySide6.QtWidgets import QApplication


@pytest.fixture(scope="session")
def qapp() -> Iterator[QApplication]:
    """Return the one QApplication for the test session."""
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    app = QApplication.instance() or QApplication([])
    yield app
```

Create an empty `tests/__init__.py`.

- [ ] **Step 2: Run the test to verify it fails**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_package.py -q`
Expected: FAIL with `ModuleNotFoundError: No module named 'primut_plasmid_editor'`.

- [ ] **Step 3: Create the package metadata and workspace wiring**

`packages/primut-plasmid-editor/pyproject.toml`:

```toml
[build-system]
requires = ["uv_build>=0.10.0,<=0.12.0"]
build-backend = "uv_build"

[project]
name = "primut-plasmid-editor"
version = "0.1.0"
description = "Standalone Qt6 plasmid editor for PriMut"
readme = "README.md"
license = { text = "GNU General Public License v3" }
requires-python = "==3.13.*"
dependencies = [
  "biopython>=1.88",
  "pydantic>=2.5",
  "PySide6>=6.6",
]
```

`src/primut_plasmid_editor/__init__.py`:

```python
"""Standalone Qt6 plasmid editor for PriMut."""

__version__ = "0.1.0"
```

`README.md` must state: standalone package, no PriMut/SQLModel imports, OVE inspiration/attribution (MIT), Phase 1 scope, and the headless test command.

Root `pyproject.toml` changes:

```toml
dependencies = [
  # existing entries...
  "primut-plasmid-editor",
]

[tool.uv.workspace]
members = ["packages/*"]

[tool.uv.sources]
primut-plasmid-editor = { workspace = true }
```

Add the package tests to pytest and switch to importlib collection so two `tests` directories cannot collide:

```toml
testpaths = ["tests", "packages/primut-plasmid-editor/tests"]
```

Add `--import-mode=importlib` to the existing `[tool.pytest.ini_options] addopts` string; keep the existing coverage flags and test paths unchanged.

Update `.github/workflows/ci.yml` type-check command to:

```bash
uv run --frozen zuban check src/primut packages/primut-plasmid-editor/src packages/primut-plasmid-editor/tests
```

Run `uv lock` to update the workspace lock file.

- [ ] **Step 4: Run the package test and the existing suite**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_package.py -q`
Expected: PASS.
Run: `uv run pytest tests/test_db.py tests/test_variant_io.py -q`
Expected: PASS; the workspace addition does not disturb existing imports.

- [ ] **Step 5: Commit**

```bash
git add pyproject.toml uv.lock .github/workflows/ci.yml packages/primut-plasmid-editor
git commit -m "feat(editor): scaffold standalone plasmid editor package"
```

---

### Task 2: Annotation model

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/model/__init__.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/model/annotations.py`
- Test: `packages/primut-plasmid-editor/tests/test_annotations.py`

**Interfaces:**
- Produces: `Segment(start: int, end: int)` with `length()`, `overlaps(other)`, `shift(delta)`, `contains(position)`.
- Produces: `Annotation(id, name, kind, segments, strand=1, color=None, notes="", qualifiers={})` with `start`, `end`, `length`, `is_multi_segment`.
- Produces: `PrimerAnnotation(..., sequence, binding_site, tm=None, gc=None)` and `CDSAnnotation(..., frame=0, protein="", start_codon="", stop_codon="")`.
- Produces: `AnnotationKind = Literal["feature","primer","cds","orf","part"]`.
- Consumes: pydantic.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_annotations.py`:

```python
"""Tests for the annotation value objects."""

from __future__ import annotations

import pytest
from pydantic import ValidationError

from primut_plasmid_editor.model.annotations import (
    Annotation,
    CDSAnnotation,
    PrimerAnnotation,
    Segment,
)


def test_segment_geometry_and_shift() -> None:
    segment = Segment(start=10, end=20)
    assert segment.length() == 10
    assert segment.contains(10) is True
    assert segment.contains(20) is False
    assert segment.overlaps(Segment(start=19, end=25)) is True
    assert segment.shift(5) == Segment(start=15, end=25)


def test_segment_rejects_empty_or_negative() -> None:
    with pytest.raises(ValidationError):
        Segment(start=5, end=5)
    with pytest.raises(ValidationError):
        Segment(start=-1, end=5)


def test_annotation_derives_start_and_end() -> None:
    annotation = Annotation(
        id="f1",
        name="GFP",
        kind="feature",
        segments=[Segment(start=10, end=20), Segment(start=30, end=35)],
        strand=-1,
    )
    assert annotation.start == 10
    assert annotation.end == 35
    assert annotation.length == 15
    assert annotation.is_multi_segment is True


def test_annotation_requires_ordered_non_overlapping_segments() -> None:
    with pytest.raises(ValidationError):
        Annotation(id="bad", name="bad", kind="feature", segments=[Segment(10, 20), Segment(5, 8)])


def test_primer_requires_matching_binding_site_length() -> None:
    with pytest.raises(ValidationError):
        PrimerAnnotation(
            id="p1",
            name="fwd",
            sequence="ATGC",
            binding_site=Segment(start=0, end=6),
        )
    primer = PrimerAnnotation(
        id="p1",
        name="fwd",
        sequence="ATGC",
        binding_site=Segment(start=0, end=4),
    )
    assert primer.kind == "primer"


def test_cds_fields() -> None:
    cds = CDSAnnotation(
        id="c1",
        name="3FCR",
        segments=[Segment(start=0, end=9)],
        frame=0,
        protein="MK*",
        start_codon="ATG",
        stop_codon="TAA",
    )
    assert cds.kind == "cds"
    assert cds.protein == "MK*"
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_annotations.py -q`
Expected: FAIL with `ModuleNotFoundError` / missing names.

- [ ] **Step 3: Implement `annotations.py`**

Use pydantic `BaseModel`. Rules:

- `Segment` validates `0 <= start < end`; `shift` returns a new `Segment`; `overlaps` is half-open interval intersection.
- `Annotation` validates `segments` is non-empty, ordered by start, and non-overlapping. `start=segments[0].start`, `end=segments[-1].end`, `length=sum(s.length())`.
- `PrimerAnnotation` validates `len(sequence) == binding_site.length()`; sequence is uppercased.
- `CDSAnnotation` validates `frame in {0,1,2}`; no sequence validation here (document knows the sequence).
- `id` must be a non-empty string.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_annotations.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/model packages/primut-plasmid-editor/tests/test_annotations.py
git commit -m "feat(editor): add annotation model"
```

---

### Task 3: Document model

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/model/document.py`
- Test: `packages/primut-plasmid-editor/tests/test_document.py`

**Interfaces:**
- Produces: `PlasmidDocument(id, name, sequence, topology="circular", annotations=[], description="", source="", revision=1, sequence_hash="")`.
- Produces: `PlasmidDocument.from_sequence(name, sequence, topology="circular", **kwargs) -> PlasmidDocument`.
- Produces: `add_annotation(annotation) -> PlasmidDocument`, `update_annotation(annotation_id, changes) -> PlasmidDocument`, `delete_annotation(annotation_id) -> PlasmidDocument`, `get_annotation(annotation_id) -> Annotation | None`.
- Produces: `features`, `primers`, `cds_annotations`, `target_cds` properties.
- Produces: `sequence_slice(start, end, circular=False) -> str`, `validate_annotations() -> None`, `recompute_hash() -> str`.
- Consumes: `annotations` from Task 2.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_document.py`:

```python
"""Tests for the plasmid document model."""

from __future__ import annotations

import pytest
from pydantic import ValidationError

from primut_plasmid_editor.model.annotations import Annotation, CDSAnnotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument


def _doc() -> PlasmidDocument:
    return PlasmidDocument.from_sequence("pET", "ATGAAATAG", topology="circular")


def test_from_sequence_normalizes_and_hashes() -> None:
    doc = _doc()
    assert doc.sequence == "ATGAAATAG"
    assert doc.sequence_hash
    assert doc.sequence_hash == _doc().sequence_hash
    assert doc.topology == "circular"


def test_invalid_sequence_is_rejected() -> None:
    with pytest.raises(ValidationError):
        PlasmidDocument.from_sequence("bad", "ATG-XX")


def test_add_update_delete_annotation_returns_new_document() -> None:
    doc = _doc()
    annotation = Annotation(id="f1", name="GFP", kind="feature", segments=[Segment(0, 9)])
    updated = doc.add_annotation(annotation)
    assert doc.annotations == []
    assert updated.get_annotation("f1") is not None
    renamed = updated.update_annotation("f1", {"name": "GFP2"})
    assert renamed.get_annotation("f1").name == "GFP2"  # type: ignore[union-attr]
    removed = renamed.delete_annotation("f1")
    assert removed.get_annotation("f1") is None


def test_annotations_must_fit_the_sequence() -> None:
    with pytest.raises(ValidationError):
        _doc().add_annotation(
            Annotation(id="bad", name="bad", kind="feature", segments=[Segment(0, 20)])
        )


def test_properties_and_target_cds() -> None:
    doc = _doc().add_annotation(
        CDSAnnotation(
            id="c1",
            name="cds",
            segments=[Segment(0, 9)],
            protein="MK*",
            is_target=True,  # type: ignore[call-arg]
        )
    )
    assert len(doc.cds_annotations) == 1
    assert doc.target_cds is not None
    assert doc.target_cds.id == "c1"


def test_sequence_slice_circular_wraps() -> None:
    doc = _doc()
    assert doc.sequence_slice(7, 2, circular=True) == "AGAT"
    assert doc.sequence_slice(0, 3) == "ATG"
```

Note: `CDSAnnotation` does not define `is_target` in Task 2. Add `is_target: bool = False` to `CDSAnnotation` as part of this task; it is the plan's target-CDS marker. Keep it out of the base annotation.

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_document.py -q`
Expected: FAIL with missing `document.py`.

- [ ] **Step 3: Implement `document.py`**

Rules:

- Uppercase the sequence; allow only IUPAC DNA characters (`ACGTRYSWKMBDHVN`); reject empty sequence for a new document (`from_sequence`); a migration/placeholder document may be constructed with `sequence=""` only through `PlasmidDocument(...)` and is marked by empty hash.
- `sequence_hash = sha256(sequence.upper()).hexdigest()`.
- `add_annotation` validates the annotation fits the sequence (`segments[-1].end <= len(sequence)`) and IDs are unique. Return a new document via `PlasmidDocument(**{**self.model_dump(), "annotations": [...]})`.
- `update_annotation` applies only supplied fields, re-validates; `delete_annotation` removes.
- `target_cds` returns the first CDS with `is_target=True`.
- `sequence_slice` handles circular wrap by concatenating the tail and head; linear indices must be in range.
- `CDSAnnotation` gains `is_target: bool = False` now (update `annotations.py` and its tests).

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_annotations.py packages/primut-plasmid-editor/tests/test_document.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/model packages/primut-plasmid-editor/tests/test_document.py
git commit -m "feat(editor): add plasmid document model"
```

---

### Task 4: Selection, edit commands, and undo

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/model/selection.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/model/edits.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/commands/__init__.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/commands/undo.py`
- Test: `packages/primut-plasmid-editor/tests/test_edits.py`

**Interfaces:**
- Produces: `Selection(start, end)` with `normalized(length, circular=False)`, `length`, `contains(position)`.
- Produces: `Caret(position)`.
- Produces: commands `InsertBases(position, bases)`, `DeleteRange(start, end)`, `ReplaceRange(start, end, bases)`, `AddAnnotation(annotation)`, `UpdateAnnotation(annotation_id, changes)`, `DeleteAnnotation(annotation_id)`, `SetTopology(topology)`, `Rename(name)`; each implements `apply(document) -> PlasmidDocument`.
- Produces: `UndoStack(document)` with `document`, `execute(command)`, `undo()`, `redo()`, `can_undo`, `can_redo`, `clear()`.
- Consumes: `PlasmidDocument` from Task 3.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_edits.py`:

```python
"""Tests for edits and undo."""

from __future__ import annotations

from primut_plasmid_editor.commands.undo import UndoStack
from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.edits import (
    AddAnnotation,
    DeleteRange,
    InsertBases,
    ReplaceRange,
)
from primut_plasmid_editor.model.selection import Selection


def _doc() -> PlasmidDocument:
    return PlasmidDocument.from_sequence("p", "ATGAAATAG")


def test_selection_normalizes() -> None:
    assert Selection(5, 2).normalized(10) == (2, 5)
    assert Selection(8, 2).normalized(10, circular=True) == (8, 12)


def test_insert_shifts_annotations() -> None:
    doc = _doc().add_annotation(Annotation(id="f", name="f", kind="feature", segments=[Segment(5, 9)]))
    result = InsertBases(2, "CCC").apply(doc)
    assert result.sequence == "ATCCCGAAATAG"
    assert result.get_annotation("f").segments[0].start == 8  # type: ignore[union-attr]


def test_delete_trims_and_drops_annotations() -> None:
    doc = _doc().add_annotation(Annotation(id="f", name="f", kind="feature", segments=[Segment(2, 6)]))
    result = DeleteRange(4, 8).apply(doc)
    assert result.sequence == "ATGAG"
    assert result.get_annotation("f").segments[0].end == 4  # type: ignore[union-attr]
    dropped = DeleteRange(0, 9).apply(result)
    assert dropped.get_annotation("f") is None


def test_replace_is_delete_plus_insert() -> None:
    doc = _doc()
    result = ReplaceRange(3, 6, "CCC").apply(doc)
    assert result.sequence == "ATGCCCTAG"


def test_undo_redo_round_trip() -> None:
    stack = UndoStack(_doc())
    original = stack.document
    stack.execute(InsertBases(1, "G"))
    assert stack.document.sequence != original.sequence
    assert stack.can_undo is True
    assert stack.undo().sequence == original.sequence
    assert stack.can_redo is True
    assert stack.redo().sequence != original.sequence
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_edits.py -q`
Expected: FAIL with missing modules.

- [ ] **Step 3: Implement selection, edits, and undo**

Rules:

- `Selection.normalized` returns `(start, end)`; for circular selections where start > end, return `(start, end + length)`.
- Sequence edits validate positions; `InsertBases` shifts annotation segments after the insertion and extends segments spanning it. `DeleteRange` shifts/trims/drops segments; drops annotations with no segments. `ReplaceRange` composes delete then insert and returns one new document.
- `AddAnnotation`/`UpdateAnnotation`/`DeleteAnnotation` delegate to document methods.
- `SetTopology`/`Rename` return new documents.
- `UndoStack` stores `(before, after)` snapshots; `execute` applies and pushes; undo/redo swap snapshots; a new edit clears redo.
- Do not implement `revert` on commands; snapshots are the undo mechanism in Phase 1.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_edits.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/model packages/primut-plasmid-editor/src/primut_plasmid_editor/commands packages/primut-plasmid-editor/tests/test_edits.py
git commit -m "feat(editor): add edits and undo stack"
```

---

### Task 5: GenBank I/O

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/io/__init__.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/io/genbank.py`
- Create: `packages/primut-plasmid-editor/tests/fixtures/example.gb`
- Test: `packages/primut-plasmid-editor/tests/test_genbank_io.py`

**Interfaces:**
- Produces: `read_genbank(path: str | Path) -> PlasmidDocument`
- Produces: `write_genbank(document: PlasmidDocument, path: str | Path) -> Path`
- Produces: `io.open_document(path)` / `io.save_document(document, path, fmt=None)` dispatch (GenBank/FASTA/native JSON; SnapGene read only).
- Consumes: Biopython `Bio.SeqIO`.

- [ ] **Step 1: Create the GenBank fixture**

`tests/fixtures/example.gb` must contain a 27 bp circular sequence, one `CDS` (0-based 0..9, `/label="cds"`, `/translation="MK*"`), one `misc_feature` (0-based 3..8), and one `primer_bind` (`/label="fwd"`, `/sequence="ATGAAA"`) on the plus strand. Use a valid GenBank header (`LOCUS`, `ORIGIN`, `//`). Keep the DNA sequence `ATGAAATAGATGAAATAGATGAAATAG` (27 bp, includes a stop in the CDS).

- [ ] **Step 2: Write the failing tests**

Create `tests/test_genbank_io.py`:

```python
"""GenBank round-trip tests."""

from __future__ import annotations

from pathlib import Path

from primut_plasmid_editor.io.genbank import read_genbank, write_genbank
from primut_plasmid_editor.model.annotations import CDSAnnotation, PrimerAnnotation


FIXTURE = Path(__file__).parent / "fixtures" / "example.gb"


def test_read_genbank_maps_coordinates_and_features() -> None:
    doc = read_genbank(FIXTURE)
    assert doc.sequence == "ATGAAATAGATGAAATAGATGAAATAG"
    assert doc.topology == "circular"
    cds = doc.cds_annotations[0]
    assert (cds.segments[0].start, cds.segments[0].end) == (0, 9)
    assert cds.protein == "MK*"
    primer = next(a for a in doc.annotations if isinstance(a, PrimerAnnotation))
    assert primer.sequence == "ATGAAA"
    assert (primer.binding_site.start, primer.binding_site.end) == (0, 6)


def test_genbank_round_trip(tmp_path: Path) -> None:
    original = read_genbank(FIXTURE)
    out = write_genbank(original, tmp_path / "out.gb")
    reopened = read_genbank(out)
    assert reopened.sequence == original.sequence
    assert reopened.topology == original.topology
    assert {(a.name, a.kind, a.start, a.end) for a in reopened.annotations} == {
        (a.name, a.kind, a.start, a.end) for a in original.annotations
    }
```

- [ ] **Step 3: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_genbank_io.py -q`
Expected: FAIL with missing `io/genbank.py`.

- [ ] **Step 4: Implement GenBank I/O**

Rules:

- `read_genbank` uses `Bio.SeqIO.read`.
- Convert GenBank 1-based inclusive locations to 0-based half-open; `CompoundLocation` parts become ordered segments; strand from `location.strand` (`-1`, `0`, `1`).
- Map feature types: `CDS` → `CDSAnnotation` (frame from `/codon_start` minus 1; translation from `/translation`; start/stop codons from the sequence); `primer_bind` → `PrimerAnnotation` (sequence from `/sequence` or the feature bases; binding site from the location); all others → `Annotation(kind="feature")`.
- Keep qualifiers except the ones consumed above; keep `/note` in `notes`; `/color` in `color`; `is_target` is `False` on import (the app marks it later).
- `write_genbank` writes a `SeqRecord` with `molecule_type="DNA"`, `topology`, name/description, features in annotation order; convert segments back to 1-based inclusive; use `SimpleLocation`/`CompoundLocation`; write `primer_bind` features with `/sequence`.
- `io.open_document` dispatches `.gb/.gbk/.genbank`, `.fa/.fasta`, `.json` (native), and `.dna` (SnapGene; Task 7); unknown extensions raise `ValueError` naming the extension.
- `io.save_document` dispatches GenBank/FASTA/native JSON; `.dna` raises `ValueError("SnapGene export is not supported")`.

- [ ] **Step 5: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_genbank_io.py -q`
Expected: PASS.

- [ ] **Step 6: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/io packages/primut-plasmid-editor/tests/fixtures/example.gb packages/primut-plasmid-editor/tests/test_genbank_io.py
git commit -m "feat(editor): add GenBank I/O"
```

---

### Task 6: FASTA and native JSON I/O

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/io/fasta.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/io/native_json.py`
- Test: `packages/primut-plasmid-editor/tests/test_fasta_io.py`
- Test: `packages/primut-plasmid-editor/tests/test_native_json.py`

**Interfaces:**
- Produces: `read_fasta(path) -> PlasmidDocument`, `write_fasta(document, path) -> Path`.
- Produces: `document_to_json(document) -> str`, `document_from_json(text) -> PlasmidDocument`, `write_native(document, path) -> Path`, `read_native(path) -> PlasmidDocument`.
- Consumes: `PlasmidDocument`.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_fasta_io.py`:

```python
from pathlib import Path

from primut_plasmid_editor.io.fasta import read_fasta, write_fasta
from primut_plasmid_editor.model.document import PlasmidDocument


def test_fasta_round_trip(tmp_path: Path) -> None:
    doc = PlasmidDocument.from_sequence("p", "ATGAAATAG", topology="linear")
    out = write_fasta(doc, tmp_path / "p.fa")
    reopened = read_fasta(out)
    assert reopened.sequence == "ATGAAATAG"
    assert reopened.name == "p"
    assert reopened.annotations == []
    assert reopened.topology == "linear"
```

Create `tests/test_native_json.py`:

```python
from pathlib import Path

from primut_plasmid_editor.io.native_json import read_native, write_native
from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument


def test_native_json_is_lossless(tmp_path: Path) -> None:
    doc = PlasmidDocument.from_sequence("p", "ATGAAATAG").add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(1, 4)], strand=-1)
    )
    out = write_native(doc, tmp_path / "p.primut.json")
    reopened = read_native(out)
    assert reopened == doc
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_fasta_io.py packages/primut-plasmid-editor/tests/test_native_json.py -q`
Expected: FAIL with missing modules.

- [ ] **Step 3: Implement FASTA and native JSON**

Rules:

- FASTA read uses `Bio.SeqIO.read`, uppercases sequence, uses record id/description for `name`, topology `linear`, no annotations.
- FASTA write uses `SeqRecord` with `molecule_type="DNA"` and description.
- Native JSON uses `model_dump_json(indent=2)` / `model_validate_json`; `write_native` creates parent directories.
- Round-trip must preserve `sequence_hash`, annotations, qualifiers, and topology.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_fasta_io.py packages/primut-plasmid-editor/tests/test_native_json.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/io packages/primut-plasmid-editor/tests/test_fasta_io.py packages/primut-plasmid-editor/tests/test_native_json.py
git commit -m "feat(editor): add FASTA and native JSON I/O"
```

---

### Task 7: SnapGene import

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/io/snapgene.py`
- Test: `packages/primut-plasmid-editor/tests/test_snapgene_io.py`

**Interfaces:**
- Produces: `read_snapgene(path: str | Path) -> PlasmidDocument`.
- Consumes: Biopython `Bio.SeqIO` SnapGene support (≥ 1.88).

- [ ] **Step 1: Write the failing test with a synthetic minimal SnapGene file**

Create `tests/test_snapgene_io.py`:

```python
"""SnapGene import tests using a minimal synthetic file."""

from __future__ import annotations

import struct
from pathlib import Path

from primut_plasmid_editor.io.snapgene import read_snapgene


def _packet(packet_type: int, payload: bytes) -> bytes:
    return bytes([packet_type]) + struct.pack(">I", len(payload)) + payload


def _snapgene_bytes(sequence: str, circular: bool = True) -> bytes:
    cookie = struct.pack(">8sHHH", b"SnapGene", 1, 15, 19)
    flags = 0x01 if circular else 0x00
    dna = bytes([flags]) + sequence.encode("ascii")
    return _packet(0x09, cookie) + _packet(0x00, dna)


def test_read_minimal_snapgene(tmp_path: Path) -> None:
    path = tmp_path / "p.dna"
    path.write_bytes(_snapgene_bytes("ATGAAATAG", circular=True))
    doc = read_snapgene(path)
    assert doc.sequence == "ATGAAATAG"
    assert doc.topology == "circular"
    assert doc.name == "p"
```

- [ ] **Step 2: Run the test to verify it fails**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_snapgene_io.py -q`
Expected: FAIL with missing `io/snapgene.py`.

- [ ] **Step 3: Implement SnapGene import**

Use `Bio.SeqIO.read(path, "snapgene")`; map sequence, topology (`record.annotations.get("topology", "linear")`), name from `record.id` or path stem. Map any `SeqFeature` to `Annotation`/`CDSAnnotation`/`PrimerAnnotation` using the same coordinate conversion helper as GenBank (extract a shared helper in `io/_biopython.py` if needed). Export is not implemented; `io.save_document` raises for `.dna`.

- [ ] **Step 4: Run the test**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_snapgene_io.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/io packages/primut-plasmid-editor/tests/test_snapgene_io.py
git commit -m "feat(editor): add SnapGene import"
```

---

### Task 8: Layout and hit-testing

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/render/__init__.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/render/layout.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/__init__.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/tracks.py`
- Test: `packages/primut-plasmid-editor/tests/test_layout.py`

**Interfaces:**
- Produces: `CircularGeometry(center_x, center_y, radius)` with `angle_for(position, length)`, `point_for(position, length, radius)`, `arc_for(segment, length)`.
- Produces: `LinearGeometry(left, width, length)` with `x_for(position)`, `position_for(x)`, `range_for(start, end)`.
- Produces: `TrackVisibility(features=True, primers=True, cds=True, cutsites=False, orfs=False, translations=False, notes=False)`.
- Produces: `hit_test_circular(document, x, y, geometry) -> Annotation | None`, `hit_test_linear(document, x, geometry) -> Annotation | None`.
- Consumes: `PlasmidDocument`.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_layout.py`:

```python
"""Pure layout and hit-testing tests."""

from __future__ import annotations

import math

from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.render.layout import CircularGeometry, LinearGeometry
from primut_plasmid_editor.view.tracks import hit_test_circular, hit_test_linear


def test_circular_angles_start_at_top_and_run_clockwise() -> None:
    geometry = CircularGeometry(100, 100, 80)
    assert geometry.angle_for(0, 100) == 0.0
    assert geometry.angle_for(25, 100) == 90.0
    assert geometry.angle_for(50, 100) == 180.0


def test_linear_geometry_maps_both_directions() -> None:
    geometry = LinearGeometry(left=10, width=100, length=50)
    assert geometry.x_for(0) == 10
    assert geometry.x_for(50) == 110
    assert geometry.position_for(60) == 25


def test_hit_test_linear_selects_feature() -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 50).add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(10, 20)])
    )
    assert hit_test_linear(doc, 30, LinearGeometry(0, 100, 50)).id == "f"  # type: ignore[union-attr]
    assert hit_test_linear(doc, 90, LinearGeometry(0, 100, 50)) is None


def test_hit_test_circular_selects_feature_by_angle() -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 100).add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(0, 25)])
    )
    geometry = CircularGeometry(100, 100, 80)
    point = geometry.point_for(5, 100, 80)
    assert hit_test_circular(doc, *point, geometry) is not None
    assert hit_test_circular(doc, 100, 100, geometry) is None
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_layout.py -q`
Expected: FAIL with missing modules.

- [ ] **Step 3: Implement layout and hit-testing**

Rules:

- Angles are degrees, 0 at 12 o'clock, clockwise; `arc_for` returns `(start_angle, span_angle)`.
- `LinearGeometry` maps `[0, length]` to `[left, left+width]`; `position_for` clamps to `[0, length]`.
- Hit testing filters by `TrackVisibility` and returns the first annotation whose rendered range contains the point; circular hit testing uses the point's angle and radial band (default outer radius ± 8 px); center returns `None`.
- Keep this module free of Qt imports.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_layout.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/render packages/primut-plasmid-editor/src/primut_plasmid_editor/view packages/primut-plasmid-editor/tests/test_layout.py
git commit -m "feat(editor): add layout and hit-testing"
```

---

### Task 9: Circular map view

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/render/palette.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/circular.py`
- Test: `packages/primut-plasmid-editor/tests/test_circular_view.py`

**Interfaces:**
- Produces: `EditorTheme` dataclass with `background`, `foreground`, `axis`, `feature`, `primer`, `cds`, `selection`, `mutation` colors.
- Produces: `CircularMapView(QWidget)` with `set_document(document)`, `set_theme(theme)`, signals `selectionChanged(object)`, `annotationActivated(object)`.
- Consumes: `CircularGeometry`, `hit_test_circular`.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_circular_view.py`:

```python
from __future__ import annotations

from PySide6.QtGui import QImage
from PySide6.QtWidgets import QApplication

from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.view.circular import CircularMapView


def test_circular_view_renders(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 100).add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(0, 25)])
    )
    view = CircularMapView()
    view.resize(400, 400)
    view.set_document(doc)
    image = QImage(400, 400, QImage.Format.Format_ARGB32)
    image.fill(0)
    view.render(image)
    assert any(image.pixelColor(x, y).alpha() for x in range(0, 400, 20) for y in range(0, 400, 20))


def test_circular_view_click_activates_feature(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 100).add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(0, 25)])
    )
    view = CircularMapView()
    view.resize(400, 400)
    view.set_document(doc)
    activated = []
    view.annotationActivated.connect(activated.append)
    # geometry center is (200,200), outer radius ~160; position 5/100 is near the top-right
    view._activate_at(200 + 0.31 * 160, 200 - 0.95 * 160)
    assert activated and activated[0].id == "f"
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_circular_view.py -q`
Expected: FAIL with missing modules.

- [ ] **Step 3: Implement `EditorTheme` and `CircularMapView`**

- `EditorTheme` defaults to a dark palette matching PriMut.
- `CircularMapView.paintEvent` draws background, backbone circle, feature arcs with arrowheads for strand, primer arcs inside, CDS emphasis, axis ticks, selection arc, center label (name/length).
- `_activate_at(x, y)` computes the geometry from the current widget size and calls `hit_test_circular`; emit `annotationActivated` for a hit, `selectionChanged(Selection(...))` for a position.
- `mousePressEvent` delegates to `_activate_at`; `wheelEvent`/rotation may be a no-op in Phase 1.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_circular_view.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/render/palette.py packages/primut-plasmid-editor/src/primut_plasmid_editor/view/circular.py packages/primut-plasmid-editor/tests/test_circular_view.py
git commit -m "feat(editor): add circular map view"
```

---

### Task 10: Linear map view

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/linear.py`
- Test: `packages/primut-plasmid-editor/tests/test_linear_view.py`

**Interfaces:**
- Produces: `LinearMapView(QWidget)` with `set_document`, `set_theme`, signals `selectionChanged(object)`, `annotationActivated(object)`.
- Consumes: `LinearGeometry`, `hit_test_linear`.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_linear_view.py`:

```python
from __future__ import annotations

from PySide6.QtGui import QImage
from PySide6.QtWidgets import QApplication

from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.view.linear import LinearMapView


def test_linear_view_renders(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 100).add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(10, 30)])
    )
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(doc)
    image = QImage(600, 200, QImage.Format.Format_ARGB32)
    image.fill(0)
    view.render(image)
    assert any(image.pixelColor(x, y).alpha() for x in range(0, 600, 10) for y in range(0, 200, 10))


def test_linear_view_click_activates_feature(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 100).add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(10, 30)])
    )
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(doc)
    activated = []
    view.annotationActivated.connect(activated.append)
    view._activate_at(120, 40)
    assert activated and activated[0].id == "f"
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_linear_view.py -q`
Expected: FAIL with missing module.

- [ ] **Step 3: Implement `LinearMapView`**

Draw a ruler with adaptive ticks, a feature track, a primer track, and a CDS track. Use `LinearGeometry` with the widget's content width. Click hit-testing uses the same geometry. Phase 1 fits the whole sequence; no pan/zoom yet.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_linear_view.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/view/linear.py packages/primut-plasmid-editor/tests/test_linear_view.py
git commit -m "feat(editor): add linear map view"
```

---

### Task 11: Sequence view

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/sequence.py`
- Test: `packages/primut-plasmid-editor/tests/test_sequence_view.py`

**Interfaces:**
- Produces: `SequenceView(QWidget)` with `set_document`, `set_theme`, `set_caret`, signals `selectionChanged(object)`, `caretMoved(int)`.
- Consumes: `PlasmidDocument`.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_sequence_view.py`:

```python
from __future__ import annotations

from PySide6.QtGui import QImage
from PySide6.QtWidgets import QApplication

from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.view.sequence import SequenceView


def test_sequence_view_renders_rows(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "ATGC" * 45)
    view = SequenceView()
    view.resize(800, 300)
    view.set_document(doc)
    assert view.minimumHeight() >= 3 * view.ROW_HEIGHT
    image = QImage(800, 300, QImage.Format.Format_ARGB32)
    image.fill(0)
    view.render(image)
    assert any(image.pixelColor(x, y).alpha() for x in range(0, 800, 10) for y in range(0, 300, 10))


def test_sequence_view_click_maps_to_position(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 120)
    view = SequenceView()
    view.resize(800, 300)
    view.set_document(doc)
    positions = []
    view.caretMoved.connect(positions.append)
    view._move_caret_to(200, 30)
    assert positions and 0 <= positions[0] < 120
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_sequence_view.py -q`
Expected: FAIL with missing module.

- [ ] **Step 3: Implement `SequenceView`**

Draw 60 bases per row in a monospace font; row height 18 px; background feature/primer/CDS bands; base letters; selection highlight; caret line. `minimumHeight` is `ceil(len(sequence)/60)*ROW_HEIGHT` (at least one row). `_move_caret_to(x, y)` maps to a base index and emits `caretMoved`. Phase 1 paints all rows; scrolling/virtualization is Phase 2.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_sequence_view.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/view/sequence.py packages/primut-plasmid-editor/tests/test_sequence_view.py
git commit -m "feat(editor): add sequence view"
```

---

### Task 12: Editor widget and integration

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/__init__.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/editor.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/toolbar.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/status_bar.py`
- Test: `packages/primut-plasmid-editor/tests/test_editor_widget.py`

**Interfaces:**
- Produces: `PlasmidEditorWidget(QWidget)` with signals `documentChanged(object)`, `selectionChanged(object)`, `annotationActivated(object)`, `saveRequested(object)`, `statusMessage(str)`.
- Produces: `set_document(document, read_only=False)`, `document()`, `set_read_only(bool)`, `set_theme(theme)`, `focus_position(int)`, `select_range(start, end)`, `open_file(path)`, `save_file(path, fmt=None)`.
- Produces: edit methods `insert_bases`, `delete_range`, `replace_range`, `add_annotation`, `update_annotation`, `delete_annotation`, `undo`, `redo`, `can_undo`, `can_redo`.
- Produces: `__init__.py` re-exports the public API.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_editor_widget.py`:

```python
from __future__ import annotations

from pathlib import Path

from PySide6.QtWidgets import QApplication

from primut_plasmid_editor.io.genbank import read_genbank, write_genbank
from primut_plasmid_editor.widgets.editor import PlasmidEditorWidget


FIXTURE = Path(__file__).parent / "fixtures" / "example.gb"


def test_editor_opens_selects_edits_undoes_saves(qapp: QApplication, tmp_path: Path) -> None:
    editor = PlasmidEditorWidget()
    editor.resize(900, 600)
    editor.open_file(FIXTURE)
    original = editor.document()
    assert original is not None
    assert len(original.sequence) == 27

    editor.select_range(3, 6)
    editor.delete_range(3, 6)
    assert len(editor.document().sequence) == 24
    assert editor.can_undo is True

    editor.undo()
    assert editor.document().sequence == original.sequence
    assert editor.document().annotations == original.annotations

    out = tmp_path / "edited.gb"
    editor.save_file(out, fmt="genbank")
    assert read_genbank(out).sequence == original.sequence


def test_editor_read_only_blocks_edits(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.open_file(FIXTURE)
    editor.set_read_only(True)
    editor.delete_range(0, 3)
    assert len(editor.document().sequence) == 27
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_editor_widget.py -q`
Expected: FAIL with missing widget.

- [ ] **Step 3: Implement the widget**

- Use a vertical layout: a `QToolBar` with Open, Save, Undo, Redo actions; a `QTabWidget` with CircularMapView, LinearMapView, SequenceView; a status label.
- `open_file` uses `io.open_document`; on failure emit `statusMessage` and keep the current document.
- `save_file` uses `io.save_document`; emit `saveRequested` after a successful save.
- All edit methods check `read_only`, apply through `UndoStack`, update the three views, and emit `documentChanged`.
- View selection/annotation signals are forwarded.
- `undo`/`redo` update the views and emit `documentChanged`.
- `__init__.py` re-exports `PlasmidDocument`, `Annotation`, `PrimerAnnotation`, `CDSAnnotation`, `Segment`, `PlasmidEditorWidget`, `read_genbank`, `write_genbank`, `open_document`, `save_document`.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_editor_widget.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets packages/primut-plasmid-editor/src/primut_plasmid_editor/__init__.py packages/primut-plasmid-editor/tests/test_editor_widget.py
git commit -m "feat(editor): add embeddable editor widget"
```

---

### Task 13: Quality gate and package documentation

**Files:**
- Modify: `packages/primut-plasmid-editor/README.md`
- Modify: `pyproject.toml` (coverage paths if needed)
- Modify: `.github/workflows/ci.yml` (if Task 1 did not fully cover it)
- No production behavior changes.

- [ ] **Step 1: Run the editor test suite**

Run: `uv run pytest packages/primut-plasmid-editor/tests -q`
Expected: PASS.

- [ ] **Step 2: Run the root suite**

Run: `uv run pytest -q`
Expected: PASS (GUI modules now collect because `libGL` is installed; if a GUI test still fails, report the exact module and error).

- [ ] **Step 3: Run ruff and zuban**

Run: `uv run ruff check src/primut tests packages/primut-plasmid-editor`
Run: `uv run ruff format --check src/primut tests packages/primut-plasmid-editor`
Run: `uv run zuban check src/primut packages/primut-plasmid-editor/src packages/primut-plasmid-editor/tests`
Expected: clean.

- [ ] **Step 4: Update the README**

Document: install (`uv sync`), standalone import, `PlasmidEditorWidget` API, supported formats, Phase 1 scope, headless test command, and OVE attribution. Add a short Phase 2 out-of-scope list.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/README.md pyproject.toml .github/workflows/ci.yml
git commit -m "docs(editor): document phase 1 editor package"
```

---

## Self-review notes

- **Spec coverage:** §5.3 package/layering (Task 1), §5.4 model (Tasks 2–3), §5.5 views/tracks (Tasks 8–11), §5.6 interaction basics (Tasks 9–12), §5.7 sequence/annotation edits (Task 4), §5.8 GenBank/FASTA/SnapGene/native JSON (Tasks 5–7), §5.12 public API (Task 12), §5.13 headless performance baseline (Task 13). Phase 2 owns dialogs, inspector, find, enzymes, ORFs, overlays, autosave, zoom/pan, and virtualization.
- **Type consistency:** coordinates are 0-based half-open everywhere; `PlasmidDocument` methods return new documents; `Segment` is the only interval type; `PlasmidEditorWidget` signals carry the document/selection/annotation objects.
- **Review focus tests:** join/origin round-trip (Task 5), annotation adjustments (Task 4), undo after delete/save (Task 12), malformed input (Task 5/7), hit-testing (Tasks 8–11).
- **No PriMut imports:** package tests and source never import `primut` or SQLModel; the workspace dependency direction is `primut` → editor, never the reverse.
