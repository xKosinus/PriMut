"""
Performance budgets for large plasmids (spec section 5.13).

Budgets are deliberately generous in-process so CI noise does not flap the
30 fps target; the measured values are reported on failure.
"""

from __future__ import annotations

import time
from collections.abc import Callable

from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.render.viewport import Viewport
from primut_plasmid_editor.view.linear import LinearMapView
from primut_plasmid_editor.view.sequence import SequenceView
from PySide6.QtGui import QImage
from PySide6.QtWidgets import QApplication

LENGTH = 50_000
ANNOTATIONS = 500


def _big_document() -> PlasmidDocument:
    document = PlasmidDocument.from_sequence("big", "ATGAAATAG" * (LENGTH // 9) + "ATGAAAT"[: LENGTH % 9])
    annotations = []
    for index in range(ANNOTATIONS):
        start = index * (LENGTH // ANNOTATIONS)
        annotations.append(
            Annotation(
                id=f"a{index}",
                name=f"feature {index}",
                segments=[Segment(start, min(start + 80, LENGTH))],
            )
        )
    for annotation in annotations:
        document = document.add_annotation(annotation)
    return document


def _paint_times(paint: Callable[[], None], frames: int = 25) -> list[float]:
    times = []
    for _ in range(frames):
        started = time.perf_counter()
        paint()
        times.append(time.perf_counter() - started)
    return times


def test_large_plasmid_pan_paint_budget(qapp: QApplication) -> None:
    view = LinearMapView()
    view.resize(1200, 200)
    view.set_document(_big_document())
    view.set_viewport(Viewport(start=10_000.0, span=5_000.0, length=LENGTH))
    image = QImage(1200, 200, QImage.Format.Format_ARGB32)
    image.fill(0)
    timings = _paint_times(lambda: view.paint_to(image))
    p95 = sorted(timings)[int(len(timings) * 0.95) - 1]
    assert p95 < 0.040, f"linear paint p95 {p95 * 1000:.1f} ms (budget 40 ms)"


def test_large_plasmid_sequence_virtualized_budget(qapp: QApplication) -> None:
    view = SequenceView()
    view.resize(1200, 600)
    view.set_viewport_height(600)
    view.set_document(_big_document())
    image = QImage(1200, 600, QImage.Format.Format_ARGB32)
    image.fill(0)
    timings = _paint_times(lambda: view.paint_to(image))
    p95 = sorted(timings)[int(len(timings) * 0.95) - 1]
    assert p95 < 0.040, f"sequence paint p95 {p95 * 1000:.1f} ms (budget 40 ms)"


def test_caret_move_budget(qapp: QApplication) -> None:
    view = SequenceView()
    view.resize(1200, 600)
    view.set_viewport_height(600)
    view.set_document(_big_document())
    timings = _paint_times(lambda: view.set_caret(25_000), frames=10)
    p95 = sorted(timings)[int(len(timings) * 0.95) - 1]
    assert p95 < 0.016, f"caret move p95 {p95 * 1000:.1f} ms (budget 16 ms)"


def test_only_window_annotations_are_considered(qapp: QApplication) -> None:
    view = LinearMapView()
    view.resize(1200, 200)
    view.set_document(_big_document())
    view.set_viewport(Viewport(start=10_000.0, span=1_000.0, length=LENGTH))
    visible = view._visible_annotations()
    assert 0 < len(visible) < ANNOTATIONS / 10
    view.set_selection(Selection(10_000, 11_000))
    assert view.viewport.span == 1_000.0
