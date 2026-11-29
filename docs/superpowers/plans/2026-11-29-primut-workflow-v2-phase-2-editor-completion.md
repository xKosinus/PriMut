# PriMut Workflow v2 — Phase 2A Editor Completion Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Complete the standalone plasmid editor’s interaction layer: plan overlays, translation tracks, restriction cutsites, ORF detection, annotation dialogs, inspector, find bar, autosave/recovery, and editor integration.

**Architecture:** Extend the existing `primut-plasmid-editor` package without changing the document/edit/undo core. Pure analysis modules (`overlay`, `translation`, `enzymes`, `orfs`, `search`, `autosave`) are Qt-free and unit-tested; Qt widgets (`dialogs`, `inspector`, `find_bar`, view rendering) consume them. `PlasmidEditorWidget` composes the three views, inspector, toolbar/menu, and autosave.

**Tech Stack:** Python 3.13, PySide6 6.11, pydantic 2, Biopython ≥ 1.88, pytest, ruff, zuban.

**Spec:** `docs/development/PriMut_software_specification.md` v2.0, especially §5.5–§5.13.

**Scope note:** This is Phase 2A (interaction completion). Zoom/pan, sequence virtualization, and the 50 kb performance targets are Phase 2B and are explicitly out of scope here.

## Global Constraints

- Python **3.13**; type hints; docstrings; ruff line width **120**; zuban clean.
- Editor coordinates are **0-based half-open**; GenBank conversion stays in I/O.
- The editor package must not import `primut` or SQLModel.
- No QtWebEngine/JavaScript.
- No SnapGene export; no alignment/AB1/digest/PCR.
- All Qt tests run headless with `QT_QPA_PLATFORM=offscreen` and the `qapp` fixture.
- Existing Phase 1 APIs stay compatible unless this plan explicitly changes them.
- Analysis modules are pure: no Qt imports in `model/` or `core/`-style analysis modules.
- Phase 2A does not add persistence/database code; autosave writes native JSON recovery files only.

## Review Focus

1. Overlay marks must render at the same coordinates as the underlying sequence (no off-by-one).
2. Enzyme cutsites and ORFs must be correct on circular plasmids, including origin-spanning cases.
3. Find must handle overlapping matches and circular wrap without looping.
4. Autosave must never overwrite a good recovery file with a corrupt/empty document; recovery must be explicit.
5. Inspector edits must go through the existing immutable document/undo path, not mutate a document in place.

---

### Task 1: Overlay model and view overlays

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/model/overlay.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/circular.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/linear.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/sequence.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/editor.py`
- Test: `packages/primut-plasmid-editor/tests/test_overlay.py`
- Test: extend `tests/test_circular_view.py`, `test_linear_view.py`, `test_sequence_view.py`

**Interfaces:**
- Produces: `MutationMark(mutation, codon_start, codon_end, wt_codon, mutant_codon, wt_residue, mutant_residue, status="planned")`.
- Produces: `PrimerMark(name, sequence, binding_start, binding_end, strand=1, tm=None)`.
- Produces: `NoteMark(note_id, position, excerpt, pinned=False)`.
- Produces: `EditorOverlay(cds_id=None, mutations=[], primers=[], notes=[])`.
- Produces: each view `set_overlay(overlay: EditorOverlay | None)`, `overlay` property.
- Produces: `PlasmidEditorWidget.set_overlay(overlay: EditorOverlay | None)`.
- Consumes: `PlasmidDocument`, `Selection`.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_overlay.py`:

```python
"""Overlay value-object tests."""

from __future__ import annotations

import pytest
from pydantic import ValidationError

from primut_plasmid_editor.model.overlay import EditorOverlay, MutationMark, NoteMark, PrimerMark


def test_mutation_mark_validates_codon_and_status() -> None:
    mark = MutationMark(
        mutation="N123G",
        codon_start=0,
        codon_end=3,
        wt_codon="AAT",
        mutant_codon="GGT",
        wt_residue="N",
        mutant_residue="G",
    )
    assert mark.status == "planned"
    assert mark.codon_end - mark.codon_start == 3
    with pytest.raises(ValidationError):
        MutationMark(
            mutation="N123G",
            codon_start=0,
            codon_end=2,
            wt_codon="AA",
            mutant_codon="GGT",
            wt_residue="N",
            mutant_residue="G",
        )


def test_overlay_groups_marks() -> None:
    overlay = EditorOverlay(
        cds_id="c1",
        mutations=[MutationMark(mutation="N1G", codon_start=0, codon_end=3, wt_codon="AAT", mutant_codon="GGT", wt_residue="N", mutant_residue="G")],
        primers=[PrimerMark(name="fwd", sequence="ATGC", binding_start=0, binding_end=4)],
        notes=[NoteMark(note_id="7", position=2, excerpt="clone 5")],
    )
    assert overlay.cds_id == "c1"
    assert len(overlay.mutations) == 1
    assert overlay.primers[0].binding_end == 4
```

Extend a view test:

```python
def test_circular_view_accepts_overlay(qapp: QApplication) -> None:
    from primut_plasmid_editor.model.overlay import EditorOverlay, MutationMark
    view = CircularMapView()
    view.resize(400, 400)
    view.set_document(PlasmidDocument.from_sequence("p", "ATGAAATAG"))
    overlay = EditorOverlay(mutations=[MutationMark(mutation="N1G", codon_start=0, codon_end=3, wt_codon="ATG", mutant_codon="GGG", wt_residue="M", mutant_residue="G")])
    view.set_overlay(overlay)
    assert view.overlay == overlay
```

Add analogous `overlay` property tests for linear/sequence views.

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_overlay.py -q`
Expected: FAIL with missing `model/overlay.py`.

- [ ] **Step 3: Implement overlay model and view hooks**

Rules:

- All marks are pydantic `BaseModel`, frozen where practical.
- `MutationMark.codon_end - codon_start == 3`; codons are 3 characters; residues 1 character; `mutation` matches `^[A-Z]\d+[A-Z]$`; status in `planned|achieved|verified|failed|salvage`.
- `PrimerMark.sequence` is uppercased; `len(sequence) == binding_end - binding_start`; strand `-1|1`.
- Views store `_overlay`, expose `overlay` property, call `update()`.
- Render:
  - Circular: mutation marks as radial ticks at `codon_start`; primer marks as arcs on the primer band; note marks as pins.
  - Linear: mutation marks as vertical markers in a mutation lane; primer marks in the primer lane; notes as small pins.
  - Sequence: codon background highlight for mutations; note markers.
- `PlasmidEditorWidget.set_overlay` forwards to all views and stores the overlay.
- No `primut` imports.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_overlay.py packages/primut-plasmid-editor/tests/test_circular_view.py packages/primut-plasmid-editor/tests/test_linear_view.py packages/primut-plasmid-editor/tests/test_sequence_view.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/model/overlay.py packages/primut-plasmid-editor/src/primut_plasmid_editor/view packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/editor.py packages/primut-plasmid-editor/tests/test_overlay.py packages/primut-plasmid-editor/tests/test_circular_view.py packages/primut-plasmid-editor/tests/test_linear_view.py packages/primut-plasmid-editor/tests/test_sequence_view.py
git commit -m "feat(editor): add plan overlays to the views"
```

---

### Task 2: Translation tracks

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/model/translation.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/sequence.py`
- Test: `packages/primut-plasmid-editor/tests/test_translation.py`
- Test: extend `tests/test_sequence_view.py`

**Interfaces:**
- Produces: `translate_frame(sequence, frame: int) -> str` (frame 0/1/2, codon `X` for incomplete/unknown).
- Produces: `six_frame_translation(sequence) -> dict[int, str]` with keys `0,1,2,-1,-2,-3` (negative frames are reverse-complement translations).
- Produces: `SequenceView.set_translation_visible(bool)`, `translation_visible` property, `set_translation_frames(frames: list[int])`.
- Consumes: `PlasmidDocument`.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_translation.py`:

```python
from primut_plasmid_editor.model.translation import six_frame_translation, translate_frame


def test_translate_frame() -> None:
    assert translate_frame("ATGAAATAG", 0) == "MK*"
    assert translate_frame("ATGAAATAG", 1) == "*N"
    assert translate_frame("ATGAAATAG", 2) == "EI"


def test_six_frame_translation() -> None:
    frames = six_frame_translation("ATGAAATAG")
    assert frames[0] == "MK*"
    assert frames[-1] == "LFH"
    assert set(frames) == {0, 1, 2, -1, -2, -3}
```

Extend `tests/test_sequence_view.py`:

```python
def test_sequence_view_translation_visibility_changes_height(qapp: QApplication) -> None:
    view = SequenceView()
    view.set_document(PlasmidDocument.from_sequence("p", "ATGAAATAG"))
    base = view.minimumHeight()
    view.set_translation_visible(True)
    assert view.minimumHeight() > base
    assert view.translation_visible is True
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_translation.py -q`
Expected: FAIL with missing module.

- [ ] **Step 3: Implement translation and sequence rows**

Rules:

- `translate_frame` uses `Bio.Seq.translate` with `table=1`, `to_stop=False`; the first `frame` bases are skipped; trailing partial codon is dropped; unknown codon -> `X`.
- Negative frames reverse-complement the sequence, then translate frame 0/1/2 and map keys `-1,-2,-3`.
- `SequenceView` adds optional translation rows below each 60-base row. Height grows accordingly. Draw translation characters in a muted theme color. Default off.
- `set_translation_frames` selects which frames render; default `[0]` when enabled.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_translation.py packages/primut-plasmid-editor/tests/test_sequence_view.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/model/translation.py packages/primut-plasmid-editor/src/primut_plasmid_editor/view/sequence.py packages/primut-plasmid-editor/tests/test_translation.py packages/primut-plasmid-editor/tests/test_sequence_view.py
git commit -m "feat(editor): add translation tracks"
```

---

### Task 3: Restriction cutsites and enzyme filter

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/model/enzymes.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/enzyme_dialog.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/circular.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/linear.py`
- Test: `packages/primut-plasmid-editor/tests/test_enzymes.py`

**Interfaces:**
- Produces: `Cutsite(enzyme: str, position: int, strand: int, recognition: str)`.
- Produces: `available_enzymes() -> list[str]` (a curated common set; no custom enzymes).
- Produces: `find_cutsites(sequence: str, enzymes: list[str] | None = None, circular: bool = True) -> list[Cutsite]`.
- Produces: `EnzymeDialog` with `selected_enzymes() -> list[str]` and `set_selected(list[str])`.
- Produces: views `set_cutsites(cutsites: list[Cutsite])`, `cutsites` property, `set_show_cutsites(bool)`.
- Consumes: Biopython `Bio.Restriction`.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_enzymes.py`:

```python
from primut_plasmid_editor.model.enzymes import Cutsite, find_cutsites


def test_find_ecori_cutsite() -> None:
    cuts = find_cutsites("AAAGAATTCAAA", enzymes=["EcoRI"], circular=False)
    # Biopython reports the 1-based cut coordinate; Cutsite.position is 0-based.
    assert cuts == [Cutsite(enzyme="EcoRI", position=4, strand=1, recognition="GAATTC")]


def test_circular_cutsite_near_origin() -> None:
    cuts = find_cutsites("GAATTCAAAAA", enzymes=["EcoRI"], circular=True)
    assert any(c.position == 1 for c in cuts)


def test_unknown_enzyme_raises() -> None:
    import pytest
    with pytest.raises(ValueError, match="enzyme"):
        find_cutsites("GAATTC", enzymes=["NotAnEnzyme"])
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_enzymes.py -q`
Expected: FAIL with missing module.

- [ ] **Step 3: Implement cutsites and dialogs**

Rules:

- Use `Bio.Restriction` with a curated `COMMON_ENZYMES` set (EcoRI, BamHI, HindIII, XhoI, SalI, PstI, NotI, NcoI, NdeI, XbaI, SpeI, KpnI, SacI, SmaI, BsaI, BsmBI).
- `find_cutsites` returns 0-based cut positions on the plus strand; `strand=-1` for enzymes that cut the reverse strand (e.g. `BsaI` if represented); recognition site from the enzyme.
- Circular search must find sites wrapping the origin; avoid duplicate positions.
- `EnzymeDialog` is a checklist of common enzymes with OK/Cancel; tests instantiate, select, assert.
- Views draw cutsites as radial/linear ticks; `set_show_cutsites` toggles.
- No custom enzyme manager.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_enzymes.py packages/primut-plasmid-editor/tests/test_circular_view.py packages/primut-plasmid-editor/tests/test_linear_view.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/model/enzymes.py packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/enzyme_dialog.py packages/primut-plasmid-editor/src/primut_plasmid_editor/view packages/primut-plasmid-editor/tests/test_enzymes.py packages/primut-plasmid-editor/tests/test_circular_view.py packages/primut-plasmid-editor/tests/test_linear_view.py
git commit -m "feat(editor): add restriction cutsites"
```

---

### Task 4: ORF detection and dialog

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/model/orfs.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/orf_dialog.py`
- Test: `packages/primut-plasmid-editor/tests/test_orfs.py`

**Interfaces:**
- Produces: `ORF(start, end, strand, frame, protein)`.
- Produces: `find_orfs(sequence: str, min_aa: int = 30, circular: bool = False, both_strands: bool = True) -> list[ORF]`.
- Produces: `ORFDialog(orf_list)` with `selected_orfs() -> list[ORF]`.
- Consumes: `Bio.Seq`.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_orfs.py`:

```python
from primut_plasmid_editor.model.orfs import ORF, find_orfs


def test_find_simple_orf() -> None:
    orfs = find_orfs("ATGAAATAG", min_aa=1, circular=False, both_strands=False)
    assert ORF(start=0, end=9, strand=1, frame=0, protein="MK*") in orfs


def test_min_length_filters() -> None:
    assert find_orfs("ATGAAATAG", min_aa=10, both_strands=False) == []


def test_reverse_strand_orf() -> None:
    orfs = find_orfs("CTATTTCAT", min_aa=1, both_strands=True)
    assert any(o.strand == -1 for o in orfs)
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_orfs.py -q`
Expected: FAIL with missing module.

- [ ] **Step 3: Implement ORF detection and dialog**

Rules:

- Scan all three frames on the plus strand and, when requested, the reverse complement (negative strand). An ORF starts at `ATG` and ends at the first in-frame stop (`TAA/TAG/TGA`); include the stop in `end`. `min_aa` counts residues excluding the stop.
- Circular ORFs wrap the origin; represent as two segments? For Phase 2A, return `start`/`end` as linear coordinates and do not wrap beyond the sequence; add a comment that circular wrap ORFs are reported linearly (Phase 2B can refine).
- `ORFDialog` lists ORFs with checkboxes; `selected_orfs` returns checked items.
- Add selected ORFs as `Annotation(kind="orf", segments=[Segment(start,end)], strand=...)` via the editor’s bulk-add API.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_orfs.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/model/orfs.py packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/orf_dialog.py packages/primut-plasmid-editor/tests/test_orfs.py
git commit -m "feat(editor): add ORF detection"
```

---

### Task 5: Annotation dialogs and inspector

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/annotation_dialogs.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/inspector.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/editor.py`
- Test: `packages/primut-plasmid-editor/tests/test_annotation_dialogs.py`
- Test: `packages/primut-plasmid-editor/tests/test_inspector.py`

**Interfaces:**
- Produces: `FeatureDialog`, `PrimerDialog`, `CDSDialog` with `annotation() -> Annotation | PrimerAnnotation | CDSAnnotation`.
- Produces: `InspectorPanel` with `set_document(document)`, `set_annotation(annotation | None)`, signal `editRequested(object)`, `noteChanged(str)`.
- Produces: `PlasmidEditorWidget.add_feature()`, `add_primer()`, `add_cds()`, `add_annotations(list)`, `edit_annotation(annotation)`, `show_inspector(bool)`.
- Consumes: document/undo, views, selection.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_annotation_dialogs.py`:

```python
from primut_plasmid_editor.model.annotations import CDSAnnotation, PrimerAnnotation
from primut_plasmid_editor.widgets.annotation_dialogs import CDSDialog, PrimerDialog


def test_primer_dialog_builds_annotation(qapp) -> None:
    dialog = PrimerDialog()
    dialog.set_values(name="fwd", sequence="ATGC", start=0, end=4, strand=1)
    primer = dialog.annotation()
    assert isinstance(primer, PrimerAnnotation)
    assert primer.name == "fwd"
    assert primer.sequence == "ATGC"


def test_cds_dialog_builds_annotation(qapp) -> None:
    dialog = CDSDialog()
    dialog.set_values(name="cds", start=0, end=9, strand=1, frame=0)
    cds = dialog.annotation()
    assert isinstance(cds, CDSAnnotation)
    assert cds.frame == 0
```

Create `tests/test_inspector.py`:

```python
from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.widgets.inspector import InspectorPanel


def test_inspector_shows_annotation(qapp) -> None:
    panel = InspectorPanel()
    annotation = Annotation(id="f", name="GFP", kind="feature", segments=[Segment(1, 4)], notes="old")
    panel.set_annotation(annotation)
    assert panel.current_annotation == annotation
    assert panel.name_text() == "GFP"
    assert panel.notes_text() == "old"
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_annotation_dialogs.py packages/primut-plasmid-editor/tests/test_inspector.py -q`
Expected: FAIL with missing modules.

- [ ] **Step 3: Implement dialogs and inspector**

Rules:

- Dialogs expose `set_values(...)` and `annotation()`; use `QLineEdit`, `QSpinBox`, `QComboBox`, `QPlainTextEdit`, `QDialogButtonBox`; no modal `exec()` in tests.
- Feature dialog fields: name, start, end, strand, color, notes. Primer dialog adds sequence; CDS adds frame; validate via model constructors and show `QMessageBox`/inline error on invalid.
- Inspector displays name, kind, coordinates, strand, notes; notes are editable and emit `noteChanged`; an Edit button emits `editRequested(annotation)`. CDS shows the protein translation if available.
- Editor adds a right-side inspector in a `QSplitter`, updates it on selection, and connects edit requests to dialogs.
- All additions go through `add_annotation`/`update_annotation` (undo stack).

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_annotation_dialogs.py packages/primut-plasmid-editor/tests/test_inspector.py packages/primut-plasmid-editor/tests/test_editor_widget.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets packages/primut-plasmid-editor/tests/test_annotation_dialogs.py packages/primut-plasmid-editor/tests/test_inspector.py packages/primut-plasmid-editor/tests/test_editor_widget.py
git commit -m "feat(editor): add annotation dialogs and inspector"
```

---

### Task 6: Find bar and search model

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/model/search.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/find_bar.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/editor.py`
- Test: `packages/primut-plasmid-editor/tests/test_search.py`
- Test: `packages/primut-plasmid-editor/tests/test_find_bar.py`

**Interfaces:**
- Produces: `SearchMatch(start, end, kind, label)`.
- Produces: `find_sequence(sequence, query, circular=False) -> list[SearchMatch]` (case-insensitive, overlapping matches).
- Produces: `find_annotations(document, query) -> list[SearchMatch]`.
- Produces: `FindBar` with `set_query`, `next_match`, `previous_match`, signal `matchSelected(object)`.
- Consumes: views/selection.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_search.py`:

```python
from primut_plasmid_editor.model.search import SearchMatch, find_annotations, find_sequence
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.annotations import Annotation, Segment


def test_find_sequence_overlapping_and_circular() -> None:
    assert [m.start for m in find_sequence("AAAA", "AA")] == [0, 1, 2]
    assert SearchMatch(start=3, end=5, kind="sequence", label="AA") in find_sequence("AAAA", "AA", circular=True)


def test_find_annotations() -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 20).add_annotation(
        Annotation(id="f", name="GFP", kind="feature", segments=[Segment(2, 8)])
    )
    matches = find_annotations(doc, "gfp")
    assert matches[0].start == 2
    assert matches[0].label == "GFP"
```

Create `tests/test_find_bar.py`:

```python
from primut_plasmid_editor.model.search import SearchMatch
from primut_plasmid_editor.widgets.find_bar import FindBar


def test_find_bar_next_previous(qapp) -> None:
    bar = FindBar()
    matches = [
        SearchMatch(0, 2, "sequence", "AA"),
        SearchMatch(4, 6, "sequence", "AA"),
    ]
    selected = []
    bar.matchSelected.connect(selected.append)
    bar.set_matches(matches)
    bar.next_match()
    bar.next_match()
    bar.previous_match()
    assert selected == [matches[0], matches[1], matches[0]]
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_search.py packages/primut-plasmid-editor/tests/test_find_bar.py -q`
Expected: FAIL with missing modules.

- [ ] **Step 3: Implement search and find bar**

Rules:

- Sequence search is case-insensitive; overlapping matches advance by 1; circular search wraps but never returns a match longer than the sequence or duplicates.
- Annotation search matches name, notes, and qualifier values case-insensitively.
- Find bar: query line edit, next/previous buttons, match count label; emits selected match.
- Editor shows/hides the find bar with `Ctrl+F`; selecting a match sets selection and focuses the position in views.
- Empty query clears matches and selections (does not scan the whole document).

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_search.py packages/primut-plasmid-editor/tests/test_find_bar.py packages/primut-plasmid-editor/tests/test_editor_widget.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/model/search.py packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/find_bar.py packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/editor.py packages/primut-plasmid-editor/tests/test_search.py packages/primut-plasmid-editor/tests/test_find_bar.py
git commit -m "feat(editor): add find bar and search"
```

---

### Task 7: Autosave and recovery

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/model/autosave.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/editor.py`
- Test: `packages/primut-plasmid-editor/tests/test_autosave.py`

**Interfaces:**
- Produces: `AutosaveManager(recovery_dir: Path, delay_ms: int = 500)` with `schedule(document)`, `save_now()`, `recover() -> PlasmidDocument | None`, `clear()`, `is_dirty` property.
- Produces: editor `autosave` property, `save_now()`, `recover_autosave()`, `is_dirty` property.
- Consumes: `write_native`/`read_native` (atomic).

- [ ] **Step 1: Write the failing tests**

Create `tests/test_autosave.py`:

```python
from pathlib import Path

from primut_plasmid_editor.model.autosave import AutosaveManager
from primut_plasmid_editor.model.document import PlasmidDocument


def test_autosave_writes_and_recovers(qapp, tmp_path: Path) -> None:
    manager = AutosaveManager(tmp_path)
    doc = PlasmidDocument.from_sequence("p", "ATGAAATAG")
    manager.schedule(doc)
    manager.save_now()
    assert manager.is_dirty is False
    recovered = manager.recover()
    assert recovered is not None
    assert recovered.sequence == doc.sequence


def test_autosave_clear_removes_recovery(qapp, tmp_path: Path) -> None:
    manager = AutosaveManager(tmp_path)
    manager.schedule(PlasmidDocument.from_sequence("p", "ATGAAATAG"))
    manager.save_now()
    manager.clear()
    assert manager.recover() is None
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_autosave.py -q`
Expected: FAIL with missing module.

- [ ] **Step 3: Implement autosave**

Rules:

- `schedule` marks dirty and starts/restarts a `QTimer` with `delay_ms`; `save_now` writes `recovery.json` atomically via `write_native`, then marks clean.
- `recover` reads `recovery.json`; returns `None` if absent/invalid; never deletes it automatically.
- `clear` removes the recovery file and resets dirty.
- Editor: create `AutosaveManager` under a caller-provided path (default `~/.primut/editor_recovery`), wire `documentChanged` to `schedule`, and `save_file` to `clear`.
- Add a host-injectable `set_autosave_dir(path)` or constructor parameter so tests avoid the user home.
- Recovery is explicit: `recover_autosave()` returns the document; the host decides whether to load it.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_autosave.py packages/primut-plasmid-editor/tests/test_editor_widget.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/model/autosave.py packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/editor.py packages/primut-plasmid-editor/tests/test_autosave.py packages/primut-plasmid-editor/tests/test_editor_widget.py
git commit -m "feat(editor): add autosave and recovery"
```

---

### Task 8: Editor integration, README, and quality gate

**Files:**
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/editor.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/toolbar.py`
- Modify: `packages/primut-plasmid-editor/README.md`
- Test: `packages/primut-plasmid-editor/tests/test_editor_integration.py`

**Interfaces:**
- Produces: toolbar/menu actions for Add Feature, Add Primer, Add CDS, Find, Enzymes, ORFs, Inspector, Autosave status.
- Produces: keyboard shortcuts `Ctrl+F` (find), `Ctrl+Shift+F` (feature), `Ctrl+Shift+P` (primer), `Ctrl+Shift+C` (CDS).
- Produces: context-menu actions on views for edit/add note/find.
- Consumes: all previous tasks.

- [ ] **Step 1: Write the failing integration test**

Create `tests/test_editor_integration.py`:

```python
from pathlib import Path

from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.overlay import EditorOverlay, MutationMark
from primut_plasmid_editor.widgets.editor import PlasmidEditorWidget


FIXTURE = Path(__file__).parent / "fixtures" / "example.gb"


def test_editor_annotate_find_overlay_autosave(qapp, tmp_path: Path) -> None:
    editor = PlasmidEditorWidget()
    editor.set_autosave_dir(tmp_path)
    editor.open_file(FIXTURE)
    editor.add_annotations([Annotation(id="new", name="new feature", kind="feature", segments=[Segment(2, 5)])])
    document = editor.document()
    assert document is not None
    assert document.get_annotation("new") is not None

    editor.find_text("cds")
    assert editor.find_bar.match_count >= 1

    editor.set_overlay(EditorOverlay(mutations=[MutationMark(mutation="M1G", codon_start=0, codon_end=3, wt_codon="ATG", mutant_codon="GGG", wt_residue="M", mutant_residue="G")]))
    assert editor.overlay is not None

    editor.save_now()
    assert (tmp_path / "recovery.json").exists()
```

- [ ] **Step 2: Run the test to verify it fails**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_editor_integration.py -q`
Expected: FAIL with missing integration API.

- [ ] **Step 3: Wire the editor**

Rules:

- Toolbar: add actions and shortcuts; call dialogs and analysis; show/hide inspector; enzyme filter updates cutsites; ORF dialog adds selected ORFs; find bar toggles.
- Context menus: create on view widgets; actions for Edit, Add Note, Copy sequence, Find. Phase 2A may use simple `QMenu` with the same operations.
- `add_annotations` bulk method; `find_text(query)` updates find bar and selects first match; `overlay` property.
- Autosave status in the status bar (`saved`/`unsaved`), and `save_now()` writes recovery.
- README: document new actions, overlay API, inspector, find, enzymes, ORFs, autosave/recovery, shortcuts; keep Phase 2B out-of-scope list.
- No `primut`/SQLModel imports.

- [ ] **Step 4: Run all package tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests -q`
Expected: PASS.

- [ ] **Step 5: Run the full gate**

Run: `uv run pytest -q`
Run: `uv run ruff check src/primut tests packages/primut-plasmid-editor`
Run: `uv run ruff format --check src/primut tests packages/primut-plasmid-editor`
Run: `uv run zuban check src/primut packages/primut-plasmid-editor/src packages/primut-plasmid-editor/tests`
Expected: all clean; report any pre-existing malformed notebook separately.

- [ ] **Step 6: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets packages/primut-plasmid-editor/src/primut_plasmid_editor/__init__.py packages/primut-plasmid-editor/README.md packages/primut-plasmid-editor/tests/test_editor_integration.py
git commit -m "feat(editor): complete phase 2 editor interaction"
```

---

## Self-review notes

- **Spec coverage:** §5.5 overlays/tracks (Tasks 1–3), §5.6 interaction/dialogs/context menus (Tasks 5, 8), §5.7 annotation editing (Task 5), §5.9 enzymes/ORFs/translation (Tasks 2–4), §5.10 overlays (Task 1), §5.11 autosave (Task 7), §5.12 API (Task 8), §5.13 headless tests (all). Phase 2B owns zoom/pan, virtualization, and the 50 kb/30 fps targets.
- **Type consistency:** all coordinates 0-based half-open; overlays are read-only data; editor edits still go through `UndoStack`; analysis modules are Qt-free.
- **Review focus tests:** overlay coordinates (Task 1), circular enzyme/ORF edges (Tasks 3–4), overlapping/circular find (Task 6), recovery safety (Task 7), immutable inspector edits (Task 5).
- **Out of scope:** custom enzymes, digest gels, PCR, alignment, AB1, SnapGene export, persistence/DB, zoom/pan, sequence virtualization.
