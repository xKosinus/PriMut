"""
The circular plasmid map view.

A ``QWidget`` that draws a plasmid as a ring: a backbone circle, per-segment
feature arcs (gaps preserved), primer arcs just inside the backbone, CDS
emphasis, axis ticks, and a center label. Angles are 0 at 12 o'clock,
increasing clockwise. Clicking emits ``annotationActivated`` for a hit on an
annotation, or ``selectionChanged`` with a zero-length selection for a bare
position on the backbone.
"""

from __future__ import annotations

import math

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QBrush, QColor, QMouseEvent, QPaintDevice, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import QWidget

from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.enzymes import Cutsite
from primut_plasmid_editor.model.overlay import EditorOverlay, PrimerMark
from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.render.layout import CircularGeometry
from primut_plasmid_editor.render.palette import EditorTheme
from primut_plasmid_editor.view.tracks import CIRCULAR_HIT_BAND, hit_test_circular

#: Fraction of the smaller widget dimension used as the outer (backbone) radius.
OUTER_RADIUS_FRACTION = 0.4

#: Alignment flags: horizontally and vertically centered (Qt.AlignmentFlag).
_ALIGN_CENTER = Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignVCenter

#: Band widths (and the primer's inward offset) in pixels; CDS is drawn wider
#: than a plain feature so it stands out on the backbone.
_PRIMER_INSET = 12.0
_PRIMER_WIDTH = 6.0
_FEATURE_WIDTH = 12.0
_CDS_WIDTH = 16.0
_SELECTION_WIDTH = 14.0

#: Overlay mark sizes in pixels: mutation tick length, note pin radius.
_MUTATION_TICK = 10.0
_NOTE_PIN = 4.0

#: Radial length (pixels) of a cutsite tick drawn just inside the backbone.
_CUTSITE_TICK = 8.0


def qt_arc_angles(start_angle: float, span_angle: float) -> tuple[int, int]:
    """
    Convert editor angles (0 at top, clockwise) to ``QPainter.drawArc`` units.

    ``drawArc`` takes 1/16-degree angles measured counter-clockwise from 3
    o'clock. Editor angles are measured clockwise from 12 o'clock, so the start
    is rotated by +90 degrees and the (clockwise-positive) span is negated.
    """
    return (round((90.0 - start_angle) * 16), round(-span_angle * 16))


def _overlay_primer_annotation(mark: PrimerMark) -> Annotation:
    """Wrap a ``PrimerMark`` as a single-segment primer annotation for arc drawing."""
    return Annotation(
        id=mark.name,
        name=mark.name,
        kind="primer",
        segments=[Segment(mark.binding_start, mark.binding_end)],
        strand=mark.strand,
    )


def selection_arc_span(start: int, end: int, length: int) -> float:
    """
    Return the clockwise span (degrees) a circular ``Selection`` covers.

    A wrapping selection (``start > end``) covers the remainder past the end of
    the sequence. A full-length selection covers the whole ring (360 degrees);
    a zero-length selection (``start == end``) covers nothing.
    """
    if length <= 0:
        return 0.0
    if end - start == length:
        return 360.0
    start_angle = 360.0 * start / length
    end_angle = 360.0 * end / length
    return (end_angle - start_angle) % 360.0


class CircularMapView(QWidget):
    """A read-only circular map of a :class:`PlasmidDocument`."""

    selectionChanged = Signal(object)
    """Emitted with the new :class:`Selection` when a bare position is clicked."""

    annotationActivated = Signal(object)
    """Emitted with the :class:`Annotation` when an annotation arc is clicked."""

    def __init__(self) -> None:
        super().__init__()
        self._document: PlasmidDocument | None = None
        self._theme: EditorTheme = EditorTheme()
        self._selection: Selection | None = None
        self._overlay: EditorOverlay | None = None
        self._cutsites: list[Cutsite] = []
        self._show_cutsites = False

    @property
    def overlay(self) -> EditorOverlay | None:
        """Return the plan overlay currently drawn over the map, if any."""
        return self._overlay

    @property
    def cutsites(self) -> list[Cutsite]:
        """Return the cutsite positions currently drawn over the map."""
        return list(self._cutsites)

    def set_cutsites(self, cutsites: list[Cutsite]) -> None:
        """Set (or clear) the restriction cutsite ticks drawn over the map, and repaint."""
        self._cutsites = list(cutsites)
        self.update()

    def set_show_cutsites(self, show: bool) -> None:
        """Toggle whether the cutsite ticks are drawn, and repaint."""
        self._show_cutsites = show
        self.update()

    def set_document(self, document: PlasmidDocument) -> None:
        """Replace the displayed document, clear the selection, and repaint."""
        self._document = document
        self._selection = None
        self.update()

    def set_overlay(self, overlay: EditorOverlay | None) -> None:
        """Set (or clear) the read-only plan overlay drawn over the map, and repaint."""
        self._overlay = overlay
        self.update()

    def set_theme(self, theme: EditorTheme) -> None:
        """Replace the color theme and repaint."""
        self._theme = theme
        self.update()

    def set_selection(self, selection: Selection | None) -> None:
        """Set (or clear) the selection arc drawn over the map, and repaint."""
        self._selection = selection
        self.update()

    def paint_to(self, device: QPaintDevice) -> None:
        """Paint the map onto ``device`` at the current widget size."""
        painter = QPainter()
        painter.begin(device)
        self._paint(painter)
        painter.end()

    def paintEvent(self, _event: object) -> None:
        """Paint the map into the widget."""
        painter = QPainter(self)
        self._paint(painter)
        painter.end()

    def mousePressEvent(self, event: QMouseEvent) -> None:
        """Handle a press: activate the annotation under the cursor, or select a position."""
        self._activate_at(event.position().x(), event.position().y())

    def wheelEvent(self, _event: object) -> None:
        """Rotation/zoom is not supported in Phase 1; ignore the event."""

    def _geometry(self) -> CircularGeometry:
        """Return the circle geometry derived from the current widget size."""
        side = min(self.width(), self.height())
        return CircularGeometry(
            center_x=self.width() / 2,
            center_y=self.height() / 2,
            radius=side * OUTER_RADIUS_FRACTION,
        )

    def _activate_at(self, x: float, y: float) -> None:
        """
        Activate whatever lies under ``(x, y)``.

        A visible annotation there emits ``annotationActivated``; otherwise a
        point on the backbone (within the hit band) emits ``selectionChanged``
        with a zero-length selection at the position. The center and anything
        outside the band is ignored.
        """
        document = self._document
        if document is None or not document.sequence:
            return
        geometry = self._geometry()
        annotation = hit_test_circular(document, x, y, geometry)
        if annotation is not None:
            self.annotationActivated.emit(annotation)
            return
        # No annotation: select the position if the point lies on the backbone.
        dx = x - geometry.center_x
        dy = y - geometry.center_y
        distance = math.hypot(dx, dy)
        if geometry.radius - CIRCULAR_HIT_BAND <= distance <= geometry.radius + CIRCULAR_HIT_BAND:
            angle = math.degrees(math.atan2(dx, -dy)) % 360.0
            position = int(angle * len(document.sequence) / 360.0)
            self._selection = Selection(position, position)
            self.selectionChanged.emit(self._selection)
            self.update()

    def _paint(self, painter: QPainter) -> None:
        """Draw the full map: background, backbone, arcs, ticks, and the center label."""
        theme = self._theme
        width, height = self.width(), self.height()
        painter.fillRect(QRectF(0, 0, width, height), theme.background)

        document = self._document
        if document is None or not document.sequence:
            return
        geometry = self._geometry()
        length = len(document.sequence)
        radius = geometry.radius

        # Backbone circle.
        painter.setPen(QPen(theme.foreground, 2.0))
        painter.setBrush(QBrush(QColor(0, 0, 0, 0)))
        painter.drawEllipse(QRectF(geometry.center_x - radius, geometry.center_y - radius, 2 * radius, 2 * radius))

        # Axis ticks and labels at every 1/12 of the map.
        self._paint_ticks(painter, geometry, length, theme)

        # Annotation arcs: features on the backbone, primers just inside, CDS emphasized.
        for annotation in document.annotations:
            color = QColor(annotation.color) if annotation.color else theme.color_for(annotation.kind)
            if annotation.kind == "primer":
                band_radius, band_width = radius - _PRIMER_INSET, _PRIMER_WIDTH
            elif annotation.kind == "cds":
                band_radius, band_width = radius, _CDS_WIDTH
            else:
                band_radius, band_width = radius, _FEATURE_WIDTH
            for start_angle, span in geometry.arcs_for(annotation, length):
                self._paint_arc(painter, geometry, start_angle, span, band_radius, band_width, color, annotation)

        # Selection arc, if any, drawn on top of the feature arcs.
        if self._selection is not None:
            self._paint_selection(painter, geometry, length, theme)

        # Overlay marks (plan mutations, primers, notes), if any.
        if self._overlay is not None:
            self._paint_overlay(painter, geometry, length, theme)

        # Restriction cutsite ticks, if any.
        if self._show_cutsites:
            self._paint_cutsites(painter, geometry, length, theme)

        # Center label: name and length.
        painter.setPen(theme.foreground)
        painter.drawText(QRectF(0, 0, width, height), _ALIGN_CENTER, f"{document.name}\n{length} bp")

    def _paint_arc(
        self,
        painter: QPainter,
        geometry: CircularGeometry,
        start_angle: float,
        span: float,
        band_radius: float,
        width: float,
        color: QColor,
        annotation: Annotation | None,
    ) -> None:
        """Draw one feature arc with an arrowhead for the strand direction."""
        if span <= 0:
            return
        painter.setPen(QPen(color, width))
        painter.setBrush(QBrush(QColor(0, 0, 0, 0)))
        arc_start, arc_span = qt_arc_angles(start_angle, span)
        painter.drawArc(
            QRectF(geometry.center_x - band_radius, geometry.center_y - band_radius, 2 * band_radius, 2 * band_radius),
            arc_start,
            arc_span,
        )
        if annotation is not None and span >= 4.0:
            self._paint_arrowhead(painter, geometry, start_angle, span, band_radius, color, annotation.strand)

    def _paint_arrowhead(
        self,
        painter: QPainter,
        geometry: CircularGeometry,
        start_angle: float,
        span: float,
        band_radius: float,
        color: QColor,
        strand: int,
    ) -> None:
        """Draw the arrowhead at the arc's 3-prime end, pointing along the strand, on the band."""
        end_angle = start_angle + span if strand > 0 else start_angle
        angle = math.radians(end_angle % 360.0)
        cx, cy = geometry.center_x, geometry.center_y
        size = max(4.0, band_radius * 0.06)
        tip_x = cx + band_radius * math.sin(angle)
        tip_y = cy - band_radius * math.cos(angle)
        # Tangent (clockwise-positive) and outward radial unit vectors at the tip.
        tx, ty = math.cos(angle), math.sin(angle)
        rx, ry = math.sin(angle), -math.cos(angle)
        direction = 1 if strand > 0 else -1
        back_x = tip_x - direction * size * tx
        back_y = tip_y - direction * size * ty
        wing1 = QPointF(back_x + size * 0.6 * rx, back_y + size * 0.6 * ry)
        wing2 = QPointF(back_x - size * 0.6 * rx, back_y - size * 0.6 * ry)
        painter.setBrush(QBrush(color))
        painter.setPen(Qt.PenStyle.NoPen)
        painter.drawPolygon(QPolygonF([QPointF(tip_x, tip_y), wing1, wing2]))

    def _paint_selection(self, painter: QPainter, geometry: CircularGeometry, length: int, theme: EditorTheme) -> None:
        """Draw the current selection as an arc on the backbone."""
        selection = self._selection
        if selection is None or selection.length == 0:
            return
        start_angle = geometry.angle_for(selection.start, length)
        span = selection_arc_span(selection.start, selection.end, length)
        if span <= 0:
            return
        self._paint_arc(painter, geometry, start_angle, span, geometry.radius, _SELECTION_WIDTH, theme.selection, None)

    def _paint_overlay(self, painter: QPainter, geometry: CircularGeometry, length: int, theme: EditorTheme) -> None:
        """
        Draw the overlay marks: mutation ticks, primer arcs, and note pins.

        Mutation marks are radial ticks at their ``codon_start`` on the
        backbone; primer marks are arcs on the primer band (strand-colored);
        note marks are small filled pins just inside the backbone.
        """
        overlay = self._overlay
        if overlay is None:
            return
        radius = geometry.radius
        for mutation in overlay.mutations:
            if not 0 <= mutation.codon_start < length:
                continue
            angle = math.radians(geometry.angle_for(mutation.codon_start, length))
            sin_a, cos_a = math.sin(angle), math.cos(angle)
            x1 = geometry.center_x + radius * sin_a
            y1 = geometry.center_y - radius * cos_a
            x2 = geometry.center_x + (radius + _MUTATION_TICK) * sin_a
            y2 = geometry.center_y - (radius + _MUTATION_TICK) * cos_a
            painter.setPen(QPen(theme.mutation, 2.0))
            painter.drawLine(QPointF(x1, y1), QPointF(x2, y2))
        for primer in overlay.primers:
            color = theme.primer if primer.strand > 0 else theme.feature
            for start_angle, span in geometry.arcs_for(_overlay_primer_annotation(primer), length):
                self._paint_arc(
                    painter, geometry, start_angle, span, radius - _PRIMER_INSET, _PRIMER_WIDTH, color, None
                )
        for note in overlay.notes:
            if not 0 <= note.position < length:
                continue
            x, y = geometry.point_for(note.position, length, radius - _PRIMER_INSET - _NOTE_PIN)
            painter.setBrush(QBrush(theme.foreground))
            painter.setPen(Qt.PenStyle.NoPen)
            painter.drawEllipse(QPointF(x, y), _NOTE_PIN, _NOTE_PIN)

    def _paint_cutsites(self, painter: QPainter, geometry: CircularGeometry, length: int, theme: EditorTheme) -> None:
        """Draw a radial tick just inside the backbone at each cutsite position."""
        radius = geometry.radius
        for cutsite in self._cutsites:
            if not 0 <= cutsite.position < length:
                continue
            angle = math.radians(geometry.angle_for(cutsite.position, length))
            sin_a, cos_a = math.sin(angle), math.cos(angle)
            x1 = geometry.center_x + radius * sin_a
            y1 = geometry.center_y - radius * cos_a
            x2 = geometry.center_x + (radius - _CUTSITE_TICK) * sin_a
            y2 = geometry.center_y - (radius - _CUTSITE_TICK) * cos_a
            painter.setPen(QPen(theme.axis, 2.0))
            painter.drawLine(QPointF(x1, y1), QPointF(x2, y2))

    def _paint_ticks(self, painter: QPainter, geometry: CircularGeometry, length: int, theme: EditorTheme) -> None:
        """Draw 12 axis ticks, labelled with their position for 12-divisible lengths."""
        painter.setPen(QPen(theme.axis, 1.0))
        outer = geometry.radius + 6
        inner = geometry.radius - 4
        for i in range(12):
            angle = math.radians(i * 30.0)
            sin_a, cos_a = math.sin(angle), math.cos(angle)
            x1 = geometry.center_x + inner * sin_a
            y1 = geometry.center_y - inner * cos_a
            x2 = geometry.center_x + outer * sin_a
            y2 = geometry.center_y - outer * cos_a
            painter.drawLine(QPointF(x1, y1), QPointF(x2, y2))
            if length % 12 == 0:
                label_x = geometry.center_x + (outer + 10) * sin_a
                label_y = geometry.center_y - (outer + 10) * cos_a
                painter.drawText(QRectF(label_x - 20, label_y - 8, 40, 16), _ALIGN_CENTER, str(i * length // 12))
