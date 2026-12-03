# PriMut Workflow v2 — Phase 2B Editor Interaction & Performance Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Turn the Phase 2A editor (static views, no zoom/pan, all-rows painting) into an interactive one: wheel-zoom and drag-pan on the circular and linear maps, a virtualized sequence view with a caret that moves in < 16 ms, collision-aware labels, a linear minimap, a full interaction model (shift/drag/double-click selection, keyboard shortcuts, context menus), and a 50 kb performance budget.

**Architecture:** Zoom/pan state is a pure ``Viewport`` value object (position window + zoom) shared by the linear view and the sequence view, and a ``ZoomState`` for the circular view. All geometry math stays in Qt-free modules (``render/layout.py``, a new ``render/viewport.py``) so it is unit-testable. Views become thin painters over geometry; heavy per-paint work is bounded by the visible window, not the document length. Interaction (selection gestures, shortcuts, context menus) lives in ``widgets/editor.py`` and a new ``view/interaction.py`` mixin so all three views behave identically.

**Tech Stack:** Python 3.13, PySide6 6.11, pydantic 2, zipfile/``os.stat``, pytest, ruff, zuban.

**Spec:** `docs/development/PriMut_software_specification.md` v2.0 — §5.5 (views and tracks), §5.6 (interaction model), §5.13 (non-functional requirements: ≥ 30 fps pan/zoom at 50 kb, virtualized rows, caret < 16 ms, < 150 MB for 100 kb / 500 annotations).

**Phase 2A (done):** overlays, translation tracks, cutsites, ORFs, dialogs, inspector, find, autosave, host page. Those APIs must keep working unchanged.

**Scope boundary:** This plan does **not** add OVE features PriMut deliberately dropped (alignment, AB1, digest gels, PCR, SnapGene export, JS/WebEngine). "Full OVE interaction functionality" here means the interactions listed in §5.5–§5.6, not OVE's full tool set.

## Global Constraints

- Python **3.13**; type hints; Google-style docstrings; ruff line width **120**; zuban clean.
- Editor coordinates are **0-based half-open**; GenBank conversion stays in I/O.
- The editor package must not import `primut` or SQLModel.
- No QtWebEngine/JavaScript.
- All Qt tests run headless with `QT_QPA_PLATFORM=offscreen` and the `qapp` fixture.
- Existing Phase 1/2A APIs stay compatible unless this plan explicitly changes them.
- Geometry and viewport math are **Qt-free** (no Qt imports in `render/` and in pure helpers); QPainter lives only in `view/`.
- Per-paint cost must be **O(visible window)**, never O(document length), except one O(annotations) index build per document change.
- Performance targets are measured with a fixture of **≥ 50 000 bp and ≥ 500 annotations**; tests assert budgets with margins, not exact timings.

## Review Focus

1. Zoom anchors under the cursor (the base under the pointer stays under the pointer) in linear and sequence views; circular zoom stays centred.
2. Pan clamps to the document bounds and never shows blank space past the ends; a fully zoomed-out view equals today's fit-to-width rendering.
3. Virtualized sequence paints only visible rows and still draws caret, selection, bands, overlay, and translation rows correctly at row boundaries and for origin-spanning features.
4. Selection gestures (shift-click, drag, double-click, Esc) produce the same `Selection` semantics in all three views and route through the existing `selectionChanged` signal.
5. Performance: pan/zoom p95 ≥ 30 fps at 50 kb; caret move < 16 ms; no full-document reparse on paint.

---

### Task 1: Viewport model and zoom/pan geometry

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/render/viewport.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/render/layout.py`
- Test: `packages/primut-plasmid-editor/tests/test_viewport.py`

**Interfaces:**
- Produces: `Viewport(start: float, span: float, length: int)` with `fit(length) -> Viewport`, `zoom_at(anchor_x, factor, width, left) -> Viewport` (the position under `anchor_x` is kept fixed), `pan(delta_positions) -> Viewport`, `visible_range() -> tuple[float, float]`, `x_for(position, width, left) -> float`, `position_for(x, width, left) -> float`, `clamp() -> Viewport`, and properties `zoom` (`length / span`) and `is_fit` (span == length).
- Produces: `LinearGeometry` gains `viewport: Viewport | None = None`; when set, `x_for`/`position_for`/`range_for` map through the viewport instead of the full length.
- Consumes: nothing Qt.

**Rules:**
- `span` is in positions (`1.0 <= span <= length`); `start` in `[0, length - span]`. `clamp()` enforces both.
- `fit(length)` returns `Viewport(0, length, length)`.
- `zoom_at` keeps the sequence position under `anchor_x` fixed: with `anchor_position = position_for(anchor_x)`, the new `start = anchor_position - (anchor_x - left) / width * new_span`.
- Zoom factor bounds: `MAX_ZOOM = 50` (positions per pixel down to 0.02) and `is_fit`; do not sub-sample below one base per pixel in the map views (the sequence view handles per-base zoom separately).

- [ ] **Step 1: Write the failing tests**

Create `tests/test_viewport.py`:

```python
from primut_plasmid_editor.render.viewport import Viewport
from primut_plasmid_editor.render.layout import LinearGeometry


def test_fit_covers_full_length() -> None:
    vp = Viewport.fit(1000)
    assert (vp.start, vp.span, vp.is_fit) == (0.0, 1000.0, True)
    assert vp.zoom == 1.0


def test_zoom_at_keeps_anchor_position_fixed() -> None:
    vp = Viewport.fit(1000)
    # Zoom 2x anchored on the base under the middle of a 200px plot.
    zoomed = vp.zoom_at(anchor_x=100.0, factor=2.0, width=200.0, left=0.0)
    assert zoomed.zoom == 2.0
    assert zoomed.position_for(100.0, 200.0, 0.0) == 500.0


def test_zoom_in_then_out_returns_to_fit() -> None:
    vp = Viewport.fit(1000)
    zoomed = vp.zoom_at(anchor_x=0.0, factor=4.0, width=200.0, left=0.0)
    back = zoomed.zoom_at(anchor_x=0.0, factor=0.25, width=200.0, left=0.0)
    assert abs(back.zoom - 1.0) < 1e-9


def test_pan_clamps_at_both_ends() -> None:
    vp = Viewport.fit(1000).zoom_at(anchor_x=0.0, factor=4.0, width=200.0, left=0.0)
    assert vp.span == 250.0
    assert vp.pan(10_000).clamp().start == 750.0
    assert vp.pan(-10_000).clamp().start == 0.0


def test_visible_range_snaps_to_positions() -> None:
    vp = Viewport(start=100.0, span=300.0, length=1000)
    assert vp.visible_range() == (100.0, 400.0)


def test_linear_geometry_uses_viewport() -> None:
    vp = Viewport(start=100.0, span=300.0, length=1000)
    geom = LinearGeometry(left=10.0, width=600.0, length=1000, viewport=vp)
    assert geom.x_for(100) == 10.0
    assert geom.x_for(400) == 610.0
    assert round(geom.position_for(310.0)) == 250
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_viewport.py -q`
Expected: FAIL with missing `render/viewport.py` / unexpected `viewport` kwarg.

- [ ] **Step 3: Implement `Viewport` and extend `LinearGeometry`**

- `render/viewport.py` is Qt-free; use `@dataclass(frozen=True)`.
- `LinearGeometry` keeps its existing `left/width/length` fields; add `viewport: Viewport | None = None` and route `x_for`/`position_for` through it. Without a viewport the behaviour is unchanged (fit).

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_viewport.py packages/primut-plasmid-editor/tests/test_linear_view.py packages/primut-plasmid-editor/tests/test_layout.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/render/viewport.py packages/primut-plasmid-editor/src/primut_plasmid_editor/render/layout.py packages/primut-plasmid-editor/tests/test_viewport.py
git commit -m "feat(editor): add viewport zoom/pan model"
```

---

### Task 2: Linear map zoom/pan and minimap

**Files:**
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/linear.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/minimap.py`
- Test: `packages/primut-plasmid-editor/tests/test_linear_view.py` (extend)
- Test: `packages/primut-plasmid-editor/tests/test_minimap.py`

**Interfaces:**
- Produces: `LinearMapView.set_viewport(viewport)`, `viewport` property, `zoom(anchor_x, factor)`, `pan(delta_px)`, `fit()`, and signals `viewportChanged(object)`.
- Produces: `MinimapView(document=None)` with `set_document(document)`, `set_viewport(viewport)`, `viewport` property, `viewportDragged = Signal(float)` (new window start), and `paint_to(device)`.
- Consumes: `Viewport`, `LinearGeometry` (Task 1), `hit_test_linear` with an existing ``visible`` filter.

**Rules:**
- `wheelEvent` zooms around the cursor (`event.position().x()`); `Ctrl` is not required. Wheel-down zooms out by `1/1.25`, wheel-up in by `1.25`. When already `is_fit` and zooming out, do nothing.
- Middle-button drag and space+drag pan (simplest: middle-button drag). Left-drag is reserved for range selection (Task 6); in this task left-drag panning is acceptable only until Task 6 lands, then switch.
- Painting draws only annotations intersecting `viewport.visible_range()`; ruler ticks are recomputed from the visible span so labels never collide.
- `set_document` resets the viewport to `Viewport.fit(length)`.
- `MinimapView` draws a thin full-length band with a rectangle for the visible window; dragging the rectangle emits `viewportDragged(start)`.
- `PlasmidEditorWidget` places the minimap under the linear view when the linear tab is active (or always, as a thin strip).

- [ ] **Step 1: Write the failing tests**

Extend `tests/test_linear_view.py`:

```python
def test_linear_wheel_zoom_and_pan(qapp: QApplication) -> None:
    from PySide6.QtGui import QWheelEvent
    from PySide6.QtCore import QPointF, Qt
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(PlasmidDocument.from_sequence("p", "A" * 1000))
    assert view.viewport.is_fit
    event = QWheelEvent(QPointF(300, 100), QPointF(300, 100), 0, 120, Qt.MouseButton.NoButton, Qt.KeyboardModifier.NoModifier, Qt.ScrollPhase.NoScrollPhase, False)
    view.wheelEvent(event)
    assert view.viewport.zoom > 1.0
    view.fit()
    assert view.viewport.is_fit
```

Create `tests/test_minimap.py`:

```python
def test_minimap_reports_dragged_start(qapp: QApplication) -> None:
    from primut_plasmid_editor.render.viewport import Viewport
    from primut_plasmid_editor.view.minimap import MinimapView
    mini = MinimapView()
    mini.resize(400, 30)
    mini.set_document(PlasmidDocument.from_sequence("p", "A" * 1000))
    mini.set_viewport(Viewport(start=100.0, span=200.0, length=1000))
    starts: list[float] = []
    mini.viewportDragged.connect(starts.append)
    mini.drag_to(400.0)  # simulate a drag to the right edge
    assert starts and starts[-1] == 500.0
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_linear_view.py packages/primut-plasmid-editor/tests/test_minimap.py -q`
Expected: FAIL with missing `viewport` / `view/minimap.py`.

- [ ] **Step 3: Implement zoom/pan and the minimap**

- Keep `paint_to` and existing selectors unchanged.
- `_geometry()` returns `LinearGeometry(..., viewport=self._viewport)`.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_linear_view.py packages/primut-plasmid-editor/tests/test_minimap.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/view packages/primut-plasmid-editor/tests/test_linear_view.py packages/primut-plasmid-editor/tests/test_minimap.py
git commit -m "feat(editor): add linear zoom/pan and minimap"
```

---

### Task 3: Circular map zoom and rotation

**Files:**
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/circular.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/render/layout.py`
- Test: `packages/primut-plasmid-editor/tests/test_circular_view.py` (extend)

**Interfaces:**
- Produces: `CircularGeometry` gains `rotation: float = 0.0` and `zoom: float = 1.0`; `angle_for` becomes `(360 * position / length + rotation) % 360` and `radius` is multiplied by `zoom`.
- Produces: `CircularMapView.zoom(factor)`, `set_rotation(degrees)`, `rotation` property, `zoom` property, `fit()`, `viewportChanged(object)`.
- Consumes: nothing new beyond `layout`.

**Rules:**
- Wheel zooms the ring about its centre (radius scaling), clamped to `[0.4, 3.0]` of the fitted radius.
- Drag-to-rotate is an **optional toggle** (spec §5.5): holding `Shift` while dragging rotates; plain drag does nothing yet (range selection arrives in Task 6). Rotation wraps modulo 360 and is displayed as an offset.
- Hit-testing (`hit_test_circular`) must use the same rotation/zoom geometry; clicking after a rotation selects the correct position.
- A "reset" action (`R` key or double-click) restores `fit()`.

- [ ] **Step 1: Write the failing tests**

```python
def test_circular_zoom_and_rotation(qapp: QApplication) -> None:
    view = CircularMapView()
    view.resize(400, 400)
    view.set_document(PlasmidDocument.from_sequence("p", "ATGAAATAG"))
    base = view._geometry().radius
    view.zoom(1.5)
    assert view._geometry().radius > base
    view.set_rotation(90.0)
    assert view.rotation == 90.0
    # Rotation offsets the angle of position 0.
    assert round(view._geometry().angle_for(0, 9)) == 90


def test_circular_click_after_rotation_hits_correct_base(qapp: QApplication) -> None:
    view = CircularMapView()
    view.resize(400, 400)
    view.set_document(PlasmidDocument.from_sequence("p", "ATGCATGCAT"))
    view.set_rotation(90.0)
    geom = view._geometry()
    x, y = geom.point_for(0, 10)  # position 0 is now at 3 o'clock
    got: list[int] = []
    view.selectionChanged.connect(lambda s: got.append(s.start))
    view._activate_at(x, y)
    assert got and got[0] in (9, 0)  # exactly one base tick to the left of 0```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_circular_view.py -q`
Expected: FAIL with missing `zoom`/`set_rotation`.

- [ ] **Step 3: Implement zoom, rotation, and a reset**

- `_geometry()` multiplies `radius` by `self._zoom` and passes `rotation=self._rotation`.
- `point_for`/`angle_for` stay in `layout.py` so both painting and hit-testing share them.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_circular_view.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/view/circular.py packages/primut-plasmid-editor/src/primut_plasmid_editor/render/layout.py packages/primut-plasmid-editor/tests/test_circular_view.py
git commit -m "feat(editor): add circular zoom and rotation"
```

---

### Task 4: Virtualized sequence view

**Files:**
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/sequence.py`
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/render/sequence_layout.py`
- Test: `packages/primut-plasmid-editor/tests/test_sequence_view.py` (extend)
- Test: `packages/primut-plasmid-editor/tests/test_sequence_layout.py`

**Interfaces:**
- Produces: `SequenceLayout(bases_per_row, row_height, translation_rows)` with `rows(length)`, `row_for_position(position)`, `visible_rows(scroll_y, height, length)`, `row_top(row)`, `total_height(length)`, and `position_for(x, y, scroll_y)`.
- Produces: `SequenceView` becomes scrollable: it reports `content_height`, exposes `scroll_offset` and `set_scroll_offset(y)`, and paints only `layout.visible_rows(...)`.
- Produces: `SequenceView.zoom_in()` / `zoom_out()` changing `bases_per_row` among `60, 120, 240` (spec §5.5) and repainting.
- Consumes: `translation_row_entries` (existing), `SequenceLayout`.

**Rules:**
- Painting loops only over visible rows; bands, overlay, selection, and caret are clipped to the visible window (a feature spanning 500 rows must not paint 500 bands when 20 rows are visible).
- A single row may be partially visible at the top and bottom; clip with `painter.setClipRect`.
- `minimum_height_for` stays for compatibility but becomes `layout.total_height(length)`.
- Click math goes through `layout.position_for`, so it stays correct while scrolled.
- Caret auto-scroll: `set_caret` scrolls the caret row into view.
- Default `bases_per_row` stays 60; the 60/120/240 cycle is bound in Task 7 to the `+`/`-` keys with `Ctrl`.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_sequence_layout.py`:

```python
from primut_plasmid_editor.render.sequence_layout import SequenceLayout


def test_visible_rows_only_cover_window() -> None:
    layout = SequenceLayout(bases_per_row=60, row_height=18, translation_rows=0)
    assert layout.rows(10_000) == 167
    assert layout.visible_rows(scroll_y=0, height=180, length=10_000) == (0, 10)
    assert layout.visible_rows(scroll_y=1800, height=180, length=10_000) == (100, 110)


def test_position_for_is_scroll_aware() -> None:
    layout = SequenceLayout(bases_per_row=60, row_height=18, translation_rows=0)
    # Second visible row, column 0, when scrolled by one row.
    assert layout.position_for(x=8.0, y=18.0, scroll_y=18.0) == 60


def test_total_height_accounts_for_translation_rows() -> None:
    plain = SequenceLayout(bases_per_row=60, row_height=18, translation_rows=0)
    translated = SequenceLayout(bases_per_row=60, row_height=18, translation_rows=2)
    assert translated.total_height(600) > plain.total_height(600)
```

Extend `tests/test_sequence_view.py`:

```python
def test_sequence_view_paints_only_visible_rows(qapp: QApplication, monkeypatch) -> None:
    view = SequenceView()
    view.resize(600, 200)
    view.set_document(PlasmidDocument.from_sequence("p", "A" * 12_000))
    painted: list[int] = []
    original = view._paint_row_block

    def spy(row: int) -> None:
        painted.append(row)
        original(row)

    monkeypatch.setattr(view, "_paint_row_block", spy)
    view.repaint()
    assert len(painted) < view._layout.rows(12_000)  # far fewer than all 200 rows
```

(Adjust the spy hook name to the implementation; the intent is "row-paint calls ≪ total rows".)

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_sequence_layout.py packages/primut-plasmid-editor/tests/test_sequence_view.py -q`
Expected: FAIL with missing `render/sequence_layout.py`.

- [ ] **Step 3: Implement `SequenceLayout` and the virtualized paint loop**

- Move `_BASES_PER_ROW`, `ROW_HEIGHT`, translation row height, and `_LEFT`/`_TOP` constants into `SequenceLayout`.
- Keep `SequenceView.minimum_height_for` delegating to the layout.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_sequence_layout.py packages/primut-plasmid-editor/tests/test_sequence_view.py packages/primut-plasmid-editor/tests/test_translation.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/view/sequence.py packages/primut-plasmid-editor/src/primut_plasmid_editor/render/sequence_layout.py packages/primut-plasmid-editor/tests/test_sequence_layout.py packages/primut-plasmid-editor/tests/test_sequence_view.py
git commit -m "feat(editor): virtualize the sequence view"
```

---

### Task 5: Collision-aware labels on the maps

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/render/labels.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/circular.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/linear.py`
- Test: `packages/primut-plasmid-editor/tests/test_labels.py`
- Test: extend `test_circular_view.py`, `test_linear_view.py`

**Interfaces:**
- Produces: `LabelBox(x, y, w, h)`, `LabelRequest(text, anchor_x, anchor_y, priority)`.
- Produces: `layout_labels(requests, bounds, font_metrics_advance, max_rings=3) -> dict[int, tuple[float, float]]` (request index → placed `(x, y)`); unplaceable labels are omitted.
- Produces: views draw annotation names next to arcs/bars with leader lines only when `zoom >= LABEL_ZOOM_THRESHOLD`, culled by `layout_labels`.

**Rules:**
- Pure function (Qt-free): takes widths/heights as numbers (compute text width with `len(text) * advance` or an injected measurer).
- Greedy placement in priority order (CDS > feature > primer > orf); a label is dropped when no free box is found within `max_rings` offsets.
- When zoomed out below the threshold, no labels are drawn (spec: "labels are culled when zoomed out").

- [ ] **Step 1: Write the failing tests**

Create `tests/test_labels.py`:

```python
from primut_plasmid_editor.render.labels import LabelRequest, layout_labels


def test_labels_do_not_overlap() -> None:
    requests = [LabelRequest("A", 0, 0, 1), LabelRequest("B", 0, 0, 2)]
    placed = layout_labels(requests, bounds=(200, 200), advance=8.0)
    boxes = [(x, y, len(requests[i].text) * 8.0) for i, (x, y) in placed.items()]
    for i, (x1, y1, w1) in enumerate(boxes):
        for x2, y2, w2 in boxes[i + 1 :]:
            assert not (abs(x1 - x2) < (w1 + w2) / 2 and abs(y1 - y2) < 12)


def test_labels_are_culled_when_no_room() -> None:
    requests = [LabelRequest(f"L{i}", 0, 0, 1) for i in range(50)]
    placed = layout_labels(requests, bounds=(40, 40), advance=8.0)
    assert len(placed) < len(requests)
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_labels.py -q`
Expected: FAIL with missing module.

- [ ] **Step 3: Implement label layout and wire it into both map views**

- Compute label anchor points from `geometry.point_for` / `geometry.x_for`.
- Draw a 1-px leader line from the anchor to the label box when the box is offset.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_labels.py packages/primut-plasmid-editor/tests/test_circular_view.py packages/primut-plasmid-editor/tests/test_linear_view.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/render/labels.py packages/primut-plasmid-editor/src/primut_plasmid_editor/view packages/primut-plasmid-editor/tests/test_labels.py packages/primut-plasmid-editor/tests/test_circular_view.py packages/primut-plasmid-editor/tests/test_linear_view.py
git commit -m "feat(editor): add collision-aware map labels"
```

---

### Task 6: Interaction model — selection gestures and context menus

**Files:**
- Create: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/interaction.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/linear.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/circular.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/view/sequence.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/editor.py`
- Test: `packages/primut-plasmid-editor/tests/test_interaction.py`
- Test: extend the three view test modules

**Interfaces:**
- Produces: `SelectionGestureMixin` with `press(position, anchor, shift, extend)`, `drag(position)`, `release()`, a `gestureSelection = Signal(object)` that emits a `Selection` ([`None` for a cleared selection]) and `contextRequested = Signal(object, object)` (`position`, `widget_point`).
- Produces: editor-level `_on_context_menu(annotation, point)` building a `QMenu` with Edit / Duplicate / Delete / Add note / Copy sequence / Set as target CDS.
- Consumes: `Selection`, existing `annotationActivated`/`selectionChanged`.

**Rules:**
- Click: zero-length selection. Shift-click: extend from the current anchor. Drag: range selection from press to release. Double-click: select the whole annotation. `Esc`: clear selection (`Selection` set to `None`).
- All gestures emit through the existing `selectionChanged` signal so the inspector and remote views stay in sync.
- Context menu actions call the editor's existing APIs (`edit_annotation`, `delete_annotation`, `replace_range`, `add_annotation`); Duplicate copies an annotation with a new id. No new mutation path.
- Right-click on an empty area offers Paste (when the clipboard holds DNA) and Find.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_interaction.py` (test the mixin with a fake position callback — Qt-free where possible):

```python
from primut_plasmid_editor.view.interaction import SelectionGestureMixin
from primut_plasmid_editor.model.selection import Selection


class _Probe(SelectionGestureMixin):
    def __init__(self) -> None:
        super().__init__()
        self.emitted: list[object] = []
        self.gestureSelection.connect(self.emitted.append)


def test_shift_click_extends_from_anchor() -> None:
    probe = _Probe()
    probe.press(10, anchor=None, shift=False, extend=False)
    probe.release()
    probe.press(30, anchor=10, shift=True, extend=True)
    probe.release()
    assert probe.emitted[-1] == Selection(10, 30)


def test_escape_clears() -> None:
    probe = _Probe()
    probe.press(5, anchor=None, shift=False, extend=False)
    probe.release()
    probe.clear()
    assert probe.emitted[-1] is None
```

Extend a view test with a real Qt mouse event double-click selecting an annotation.

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_interaction.py -q`
Expected: FAIL with missing `view/interaction.py`.

- [ ] **Step 3: Implement the mixin, wire gestures, and add context menus**

- Views keep their existing single-click behavior as the click case of the mixin.
- The editor installs `Qt.ContextMenuPolicy.CustomContextMenu` on each view.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_interaction.py packages/primut-plasmid-editor/tests/test_editor_widget.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/view packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/editor.py packages/primut-plasmid-editor/tests/test_interaction.py packages/primut-plasmid-editor/tests/test_editor_widget.py
git commit -m "feat(editor): add selection gestures and context menus"
```

---

### Task 7: Keyboard shortcuts and toolbar zoom controls

**Files:**
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/editor.py`
- Modify: `packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets/toolbar.py`
- Test: `packages/primut-plasmid-editor/tests/test_editor_integration.py` (extend)
- Test: `packages/primut-plasmid-editor/tests/test_toolbar.py` (create)

**Interfaces:**
- Produces: toolbar actions `Zoom In`, `Zoom Out`, `Fit`, `Rotate` (circular only) with signals; editor slots `zoom_in()`, `zoom_out()`, `fit_view()`.
- Produces shortcuts (spec §5.6): `+`/`-` zoom; `Ctrl+0` fit; `Ctrl+A` select all; `Ctrl+C`/`Ctrl+V` copy/paste sequence; `Delete` deletes the selection (with a confirmation dialog); `F2` edits the selected annotation; `Esc` clears; arrow/`Home`/`End` caret moves in the sequence view.
- Consumes: view APIs from Tasks 2–6.

**Rules:**
- Delete confirms via `QMessageBox.question` and is a no-op in tests that stub it.
- Paste accepts a DNA string (IUPAC) and normalises case.
- Caret keys are implemented in `SequenceView` (Task 4 layout makes the row math trivial).
- Shortcuts must not fire while a `QLineEdit`/dialog has focus.

- [ ] **Step 1: Write the failing tests**

```python
def test_zoom_and_fit_shortcuts_exist(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.set_document(PlasmidDocument.from_sequence("p", "A" * 1000))
    editor.zoom_in()
    assert editor._linear_view.viewport.zoom > 1.0
    editor.fit_view()
    assert editor._linear_view.viewport.is_fit


def test_select_all_and_escape(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.set_document(PlasmidDocument.from_sequence("p", "A" * 100))
    editor.select_all()
    assert editor._selection == Selection(0, 100)
    editor.clear_selection()
    assert editor._selection is None
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_editor_integration.py packages/primut-plasmid-editor/tests/test_toolbar.py -q`
Expected: FAIL with missing `zoom_in`/`select_all`/actions.

- [ ] **Step 3: Implement zoom slots, shortcuts, and toolbar actions**

- Route zoom in/out to the active view; the circular view zooms its radius, the linear/sequence views their viewport.

- [ ] **Step 4: Run the tests**

Run: `uv run pytest -q`
Expected: PASS (full suite stays green).

- [ ] **Step 5: Commit**

```bash
git add packages/primut-plasmid-editor/src/primut_plasmid_editor/widgets packages/primut-plasmid-editor/tests
git commit -m "feat(editor): add zoom, locate, and editing shortcuts"
```

---

### Task 8: Performance budget and quality gate

**Files:**
- Create: `packages/primut-plasmid-editor/tests/test_performance.py`
- Create: `packages/primut-plasmid-editor/tests/fixtures/big.gb` (generated by the test if absent)
- Modify: `packages/primut-plasmid-editor/README.md`
- Modify: `docs/development/PriMut_software_specification.md` (mark §5.5/§5.13 as implemented)

**Interfaces:**
- Produces: a performance test that opens a 50 kb GenBank plasmid with 500 annotations, pans/zooms the linear view, and moves the caret in the sequence view, asserting budgets with generous margins (e.g. p95 frame < 40 ms inside the test process so CI noise does not flap the 33 ms spec target).

**Rules:**
- Measurements use `time.perf_counter` around `paint_to(QImage)` on a warm widget; report the measured values in the failure message.
- The fixture is generated deterministically (fixed seed) if not present; never commit a binary fixture that the test cannot regenerate.
- Cross-check the spec's acceptance rows: 50 kb open < 300 ms (parsing may stay synchronous in this phase; assert < 2000 ms in-process and note the worker-thread item as deferred), pan/zoom p95, caret < 16 ms, and a memory smoke check via `tracemalloc` (< 150 MB).

- [ ] **Step 1: Write the failing tests**

```python
def test_large_plasmid_pans_within_budget(qapp: QApplication, tmp_path: Path) -> None:
    from primut_plasmid_editor.widgets.editor import PlasmidEditorWidget
    editor = PlasmidEditorWidget(autosave_dir=tmp_path)
    editor.resize(1200, 700)
    editor.set_document(_big_document(50_000, 500))
    view = editor._linear_view
    view.resize(1200, 200)
    timings = _time_paints(view.paint_to, frames=30)
    p95 = sorted(timings)[int(len(timings) * 0.95) - 1]
    assert p95 < 0.040, f"p95 paint {p95 * 1000:.1f} ms"
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest packages/primut-plasmid-editor/tests/test_performance.py -q`
Expected: FAIL while the views still paint every row / have no viewport.

- [ ] **Step 3: Make the budget pass**

- Only optimise hot spots the profile shows (e.g. cache `QFontMetrics`, skip off-screen annotations). Do not change rendering semantics.

- [ ] **Step 4: Run all package tests and the full gate**

Run: `uv run pytest packages/primut-plasmid-editor/tests -q`
Run: `uv run pytest -q`
Run: `uv run ruff check src/primut tests packages/primut-plasmid-editor`
Run: `uv run ruff format --check src/primut tests packages/primut-plasmid-editor`
Run: `uv run zuban check src/primut packages/primut-plasmid-editor/src packages/primut-plasmid-editor/tests`
Expected: all clean; report measured performance numbers.

- [ ] **Step 5: Update the README and spec, then commit**

Document zoom/pan gestures, shortcuts, the minimap, the 60/120/240 sequence density, and how to run the performance test. Mark the implemented §5.5/§5.13 items in the spec.

```bash
git add packages/primut-plasmid-editor/tests/test_performance.py packages/primut-plasmid-editor/README.md docs/development/PriMut_software_specification.md
git commit -m "docs(editor): document zoom/pan and record performance"
```

---

## Self-review notes

- **Spec coverage:** §5.5 circular interactions (Tasks 2–3, 5), linear zoom/pan + minimap + GC track (Tasks 2, and GC is a follow-up: it is not in the 2A model and needs a track model — see *deferred* below), sequence rows 60/120/240 + virtualization (Task 4), labels (Task 5); §5.6 selection/caret/shortcuts/context menus (Tasks 6–7); §5.13 performance (Task 8).
- **Type consistency:** `Viewport` is immutable; geometry classes take it as an optional field so every existing call site keeps working. All coordinates remain 0-based half-open; view pixel math never leaks into the model.
- **Deferred (explicitly out of this plan):** GC-content track, track visibility persisted per document (needs a `TrackModel`), worker-thread parsing, drag-to-rotate as a persisted preference, and the remaining §5.6 clipboard formats beyond plain DNA. These are candidates for Phase 2C.
- **Review focus mapping:** anchor-correct zoom (Task 1 tests), clamping (Task 1), virtualization correctness (Task 4), gesture parity (Task 6), performance (Task 8).
