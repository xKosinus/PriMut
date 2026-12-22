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
from PySide6.QtGui import QBrush, QColor, QFont, QMouseEvent, QPaintDevice, QPainter, QPen, QPolygonF, QWheelEvent
from PySide6.QtWidgets import QWidget

from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.enzymes import Cutsite
from primut_plasmid_editor.model.overlay import EditorOverlay, PrimerMark
from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.render import arc_viewport as arc_viewport_module
from primut_plasmid_editor.render.annotation_colors import annotation_colour_map
from primut_plasmid_editor.render.arc_viewport import AngularViewport
from primut_plasmid_editor.render.labels import LabelRequest, layout_labels
from primut_plasmid_editor.render.layout import (
    CircularGeometry,
    widened_radius,
)
from primut_plasmid_editor.render.palette import EditorTheme
from primut_plasmid_editor.view.tracks import CIRCULAR_HIT_BAND, hit_test_circular

#: Fraction of the smaller widget dimension used as the outer (backbone) radius.
OUTER_RADIUS_FRACTION = 0.4

#: Alignment flags: horizontally and vertically centered (Qt.AlignmentFlag).
_ALIGN_CENTER = Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignVCenter

#: Alignment flags: left-aligned and vertically centered.
_ALIGN_LEFT_CENTER = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter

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

#: Zoom factor applied per wheel notch.
_ZOOM_STEP = 1.25

#: Radius multiplier limits for the manual (Ctrl+wheel) radius zoom.
_MIN_RADIUS_ZOOM = 0.4
_MAX_RADIUS_ZOOM = 3.0

#: Band-mode lane geometry (pixels): left inset, top, lane height, gap.
_BAND_LEFT = 30.0
_BAND_TOP = 36.0
_BAND_LANE = 16.0
_BAND_GAP = 6.0

#: Angular gap (degrees) left at the seam of the open arc when zoomed.
_SEAM_GAP = 12.0

#: Minimum angular zoom before annotation labels are drawn.
LABEL_ANGULAR_ZOOM_THRESHOLD = 2.0


def qt_arc_angles(start_angle: float, span_angle: float) -> tuple[int, int]:
    """
    Convert editor angles (0 at top, clockwise) to ``QPainter.drawArc`` units.

    ``drawArc`` takes 1/16-degree angles measured counter-clockwise from 3
    o'clock. Editor angles are measured clockwise from 12 o'clock, so the start
    is rotated by +90 degrees and the (clockwise-positive) span is negated.
    """
    return (round((90.0 - start_angle) * 16), round(-span_angle * 16))


def _arrow_notch_points(
    geometry: CircularGeometry,
    start_angle: float,
    span: float,
    band_radius: float,
    strand: int,
    size: float,
    band_width: float = 12.0,
) -> tuple[tuple[float, float], tuple[tuple[float, float], tuple[float, float]]]:
    """
    Return ``(tip, (wing1, wing2))`` of the notch triangle cut from a band's 3-prime end.

    The notch's tip sits exactly at the arc's 3-prime end point (on the band
    centre line) and its base lies inside the arc, so the remaining band
    visually ends in a point at the gene end.
    """
    end_angle = start_angle + span if strand > 0 else start_angle
    angle = math.radians(end_angle % 360.0)
    tip_x = geometry.center_x + band_radius * math.sin(angle)
    tip_y = geometry.center_y - band_radius * math.cos(angle)
    # Tangent (clockwise-positive) and outward radial unit vectors at the tip.
    tx, ty = math.cos(angle), math.sin(angle)
    rx, ry = math.sin(angle), -math.cos(angle)
    direction = 1 if strand > 0 else -1
    back_x = tip_x - direction * size * tx
    back_y = tip_y - direction * size * ty
    half = band_width / 2.0
    wing1 = (back_x + half * rx, back_y + half * ry)
    wing2 = (back_x - half * rx, back_y - half * ry)
    return (tip_x, tip_y), (wing1, wing2)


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

    contextRequested = Signal(object, object)
    """Emitted with ``(position, point)`` when a context menu is requested."""

    viewportChanged = Signal(object)
    """Emitted with the new :class:`AngularViewport` after zooming or rotating."""

    def __init__(self) -> None:
        super().__init__()
        self._document: PlasmidDocument | None = None
        self._theme: EditorTheme = EditorTheme()
        self._selection: Selection | None = None
        self._overlay: EditorOverlay | None = None
        self._cutsites: list[Cutsite] = []
        self._show_cutsites = False
        self._arc_viewport = AngularViewport.fit(1)
        self._rotation = 0.0
        self._radius_zoom = 1.0
        self._rotate_origin_x: float | None = None

    @property
    def overlay(self) -> EditorOverlay | None:
        """Return the plan overlay currently drawn over the map, if any."""
        return self._overlay

    @property
    def cutsites(self) -> list[Cutsite]:
        """Return the cutsite positions currently drawn over the map."""
        return list(self._cutsites)

    def label_requests(self) -> list[LabelRequest]:
        """
        Return the labels that should be drawn for the current window.

        Nothing is returned when fitted or below :data:`LABEL_ANGULAR_ZOOM_THRESHOLD`,
        and annotations outside the angular window are skipped.
        """
        document = self._document
        if document is None or self._arc_viewport.zoom < LABEL_ANGULAR_ZOOM_THRESHOLD:
            return []
        geometry = self._geometry()
        length = len(document.sequence)
        requests: list[LabelRequest] = []
        for annotation in document.annotations:
            for segment in annotation.segments:
                middle = (segment.start + segment.end) / 2
                point = geometry.point_for(middle, length, geometry.radius + 14.0)
                if point is None:
                    continue
                requests.append(LabelRequest(annotation.name, point[0], point[1], priority=0))
        return requests

    def set_cutsites(self, cutsites: list[Cutsite]) -> None:
        """Set (or clear) the restriction cutsite ticks drawn over the map, and repaint."""
        self._cutsites = list(cutsites)
        self.update()

    # --------------------------------------------------------------- viewport

    @property
    def arc_viewport(self) -> AngularViewport:
        """Return the visible angular window."""
        return self._arc_viewport

    @property
    def rotation(self) -> float:
        """Return the ring rotation in degrees."""
        return self._rotation

    @property
    def zoom(self) -> float:
        """Return the manual radius zoom multiplier."""
        return self._radius_zoom

    @property
    def render_mode(self) -> str:
        """Return ``"ring"``, ``"arc"``, or ``"band"`` for the current zoom."""
        if self._arc_viewport.is_fit:
            return "ring"
        if self._arc_viewport.span < arc_viewport_module.DETAIL_BAND_SPAN_BP:
            return "band"
        return "arc"

    def set_arc_viewport(self, viewport: AngularViewport) -> None:
        """Set the angular window, repaint, and emit ``viewportChanged``."""
        self._arc_viewport = viewport
        self.update()
        self.viewportChanged.emit(viewport)

    def set_rotation(self, degrees: float) -> None:
        """Rotate the ring by ``degrees`` (wrapped modulo 360)."""
        self._rotation = degrees % 360.0
        self.update()
        self.viewportChanged.emit(self._arc_viewport)

    def set_zoom(self, factor: float) -> None:
        """Set the manual radius zoom multiplier (clamped), and repaint."""
        self._radius_zoom = min(max(factor, _MIN_RADIUS_ZOOM), _MAX_RADIUS_ZOOM)
        self.update()

    def zoom_at_pixel(self, x: float, y: float, factor: float) -> None:
        """Zoom the angular window around the ring point under ``(x, y)``."""
        geometry = self._geometry()
        angle = self._angle_at(x, y)
        if angle is None:
            self.set_arc_viewport(self._arc_viewport.zoom_at(0.0, factor))
        else:
            self.set_arc_viewport(self._arc_viewport.zoom_at(angle, factor))
        del geometry

    def pan_arc(self, delta_degrees: float) -> None:
        """Rotate the angular window by ``delta_degrees`` of sweep."""
        self.set_arc_viewport(self._arc_viewport.pan_degrees(delta_degrees))

    def fit(self) -> None:
        """Reset to the closed, unrotated ring showing the whole sequence."""
        self._rotation = 0.0
        self._radius_zoom = 1.0
        length = max(len(self._document.sequence), 1) if self._document else 1
        self.set_arc_viewport(AngularViewport.fit(length))

    def _angle_at(self, x: float, y: float) -> float | None:
        """Return the on-screen angle under ``(x, y)`` when it is near the ring."""
        geometry = self._geometry()
        dx = x - geometry.center_x
        dy = y - geometry.center_y
        if math.hypot(dx, dy) < geometry.radius - CIRCULAR_HIT_BAND:
            return None
        return math.degrees(math.atan2(dx, -dy)) % 360.0

    def set_show_cutsites(self, show: bool) -> None:
        """Toggle whether the cutsite ticks are drawn, and repaint."""
        self._show_cutsites = show
        self.update()

    def set_document(self, document: PlasmidDocument) -> None:
        """Replace the displayed document, reset the window to fit, clear the selection, and repaint."""
        self._document = document
        self._selection = None
        self._rotation = 0.0
        self._radius_zoom = 1.0
        self._arc_viewport = AngularViewport.fit(max(len(document.sequence), 1))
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
        """Handle a press: shift starts a rotation drag, otherwise activate or select."""
        if event.button() == Qt.MouseButton.LeftButton and event.modifiers() & Qt.KeyboardModifier.ShiftModifier:
            self._rotate_origin_x = event.position().x()
            return
        self._activate_at(event.position().x(), event.position().y())

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        """Rotate the ring while a shift-drag is in progress."""
        if self._rotate_origin_x is None:
            return
        delta = event.position().x() - self._rotate_origin_x
        if abs(delta) >= 1.0:
            geometry = self._geometry()
            degrees = delta * 360.0 / max(2 * math.pi * geometry.radius, 1.0)
            self.set_rotation(self._rotation + degrees)
            self._rotate_origin_x = event.position().x()

    def mouseReleaseEvent(self, _event: QMouseEvent) -> None:
        """End a rotation drag."""
        self._rotate_origin_x = None

    def contextMenuEvent(self, event: object) -> None:
        """Request a context menu for the position under the cursor."""
        point = event.pos()  # type: ignore[attr-defined]
        position = (
            self._geometry().position_for_point(point.x(), point.y(), len(self._document.sequence))
            if self._document
            else None
        )
        self.contextRequested.emit(None if position is None else int(position), point)

    def mouseDoubleClickEvent(self, event: QMouseEvent) -> None:
        """Double-clicking empty space resets the view."""
        if self._document is None:
            return
        if hit_test_circular(self._document, event.position().x(), event.position().y(), self._geometry()) is None:
            self.fit()

    def wheelEvent(self, event: QWheelEvent) -> None:
        """Zoom the angular window in or out around the cursor."""
        delta = event.angleDelta().y()
        if not delta:
            return
        factor = _ZOOM_STEP if delta > 0 else 1.0 / _ZOOM_STEP
        self.zoom_at_pixel(event.position().x(), event.position().y(), factor)

    def _geometry(self) -> CircularGeometry:
        """Return the circle geometry derived from the widget size, zoom, and window."""
        side = min(self.width(), self.height())
        base_radius = side * OUTER_RADIUS_FRACTION
        if self._arc_viewport.is_fit:
            radius = base_radius
        else:
            radius = widened_radius(
                base_radius,
                self._arc_viewport.span,
                len(self._document.sequence) if self._document else 1,
                float(self.width()),
                float(self.height()),
            )
        return CircularGeometry(
            center_x=self.width() / 2,
            center_y=self.height() / 2,
            radius=radius * self._radius_zoom,
            rotation=self._rotation,
            arc_viewport=self._arc_viewport,
        )

    def _activate_at(self, x: float, y: float) -> None:
        """
        Activate whatever lies under ``(x, y)``.

        A visible annotation there emits ``annotationActivated``; otherwise a
        valid position emits ``selectionChanged`` with a zero-length selection.
        In band mode positions map linearly across the widget width.
        """
        document = self._document
        if document is None or not document.sequence:
            return
        length = len(document.sequence)
        if self.render_mode == "band":
            self._activate_band(x, length)
            return
        geometry = self._geometry()
        annotation = hit_test_circular(document, x, y, geometry)
        if annotation is not None:
            self.annotationActivated.emit(annotation)
            return
        position = geometry.position_for_point(x, y, length)
        if position is not None:
            index = int(position) % length
            self._selection = Selection(index, index)
            self.selectionChanged.emit(self._selection)
            self.update()

    def _activate_band(self, x: float, length: int) -> None:
        """Select a position in band mode (linear mapping across the widget width)."""
        left, width = _BAND_LEFT, max(self.width() - 2 * _BAND_LEFT, 1.0)
        if x < left or x > left + width:
            return
        fraction = (x - left) / width
        position = int(self._arc_viewport.start + fraction * self._arc_viewport.span) % length
        self._selection = Selection(position, position)
        self.selectionChanged.emit(self._selection)
        self.update()

    def _paint(self, painter: QPainter) -> None:
        """Draw the full map: background, backbone, arcs, ticks, and the center label."""
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        theme = self._theme
        width, height = self.width(), self.height()
        painter.fillRect(QRectF(0, 0, width, height), theme.background)

        document = self._document
        if document is None or not document.sequence:
            return
        if self.render_mode == "band":
            self._paint_band(painter)
            return
        geometry = self._geometry()
        length = len(document.sequence)
        radius = geometry.radius

        # Backbone circle (open arc with end caps when zoomed).
        painter.setPen(QPen(theme.foreground, 2.0))
        painter.setBrush(QBrush(QColor(0, 0, 0, 0)))
        if self._arc_viewport.is_fit:
            painter.drawEllipse(QRectF(geometry.center_x - radius, geometry.center_y - radius, 2 * radius, 2 * radius))
        else:
            self._paint_ring_arc(painter, geometry, theme)

        # Axis ticks and labels at every 1/12 of the map.
        self._paint_ticks(painter, geometry, length, theme)

        # Annotation arcs: features on the backbone, primers just inside, CDS emphasized.
        colour_map = annotation_colour_map(document.annotations)
        for annotation in document.annotations:
            color = self._annotation_color(annotation, colour_map, theme)
            if annotation.kind == "primer":
                band_radius, band_width = radius - _PRIMER_INSET, _PRIMER_WIDTH
            elif annotation.kind == "cds":
                band_radius, band_width = radius, _CDS_WIDTH
            else:
                band_radius, band_width = radius, _FEATURE_WIDTH
            for start_angle, span in geometry.arcs_for(annotation, length):
                for piece_start, piece_span in self._clip_sweep(start_angle, span):
                    self._paint_arc(
                        painter, geometry, piece_start, piece_span, band_radius, band_width, color, annotation
                    )

        # Selection arc, if any, drawn on top of the feature arcs.
        if self._selection is not None:
            self._paint_selection(painter, geometry, length, theme)

        # Overlay marks (plan mutations, primers, notes), if any.
        if self._overlay is not None:
            self._paint_overlay(painter, geometry, length, theme)

        # Restriction cutsite ticks, if any.
        if self._show_cutsites:
            self._paint_cutsites(painter, geometry, length, theme)

        # Center label: name and length when fitted, visible range when zoomed.
        painter.setPen(theme.foreground)
        if self._arc_viewport.is_fit:
            painter.drawText(QRectF(0, 0, width, height), _ALIGN_CENTER, f"{document.name}\n{length} bp")
        else:
            first = int(self._arc_viewport.start)
            last = int(self._arc_viewport.start + self._arc_viewport.span)
            painter.drawText(QRectF(0, 0, width, height), _ALIGN_CENTER, f"{first + 1}-{last} bp")
        self._paint_labels(painter, theme)

    @staticmethod
    def _annotation_color(annotation: Annotation, colour_map: dict[str, str | None], theme: EditorTheme) -> QColor:
        """Return the annotation colour (explicit colour, per-gene palette, or theme fallback)."""
        colour_hex = colour_map.get(annotation.name, annotation.color)
        if colour_hex is None:
            return QColor(theme.primer if annotation.strand > 0 else theme.feature)
        return QColor(colour_hex)

    def _label_position(self, request: LabelRequest, index: int, advance: float) -> tuple[float, float]:
        """Return the label box top-left, placed outside the ring (left of it on the left half)."""
        geometry = self._geometry()
        label_width = len(request.text) * advance + 4.0
        if request.anchor_x >= geometry.center_x:
            x = request.anchor_x + 4.0
        else:
            x = request.anchor_x - label_width - 4.0
        y = request.anchor_y - 7.0 - index * 16.0
        return x, y

    def _paint_labels(self, painter: QPainter, theme: EditorTheme) -> None:
        """Draw annotation names outside the ring with leader lines, dropping off-widget labels."""
        if self._arc_viewport.is_fit:
            self._paint_fitted_labels(painter, theme)
            return
        requests = self.label_requests()
        if not requests:
            return
        advance = max(self.fontMetrics().horizontalAdvance("A"), 1)
        painter.setPen(theme.foreground)
        for request in requests:
            x, y = self._label_position(request, 0, float(advance))
            label_width = len(request.text) * advance + 4.0
            if x < 0 or y < 0 or x + label_width > self.width() or y + 14 > self.height():
                continue
            if request.anchor_x >= self._geometry().center_x:
                line_end_x = x
            else:
                line_end_x = x + label_width
            painter.drawLine(QPointF(request.anchor_x, request.anchor_y), QPointF(line_end_x, y + 7))
            painter.drawText(QRectF(x, y, label_width, 14), _ALIGN_LEFT_CENTER, request.text)

    def _paint_fitted_labels(self, painter: QPainter, theme: EditorTheme) -> None:
        """Name every annotation on the fitted map, skipping labels that would collide."""
        document = self._document
        if document is None or not document.sequence:
            return
        geometry = self._geometry()
        length = len(document.sequence)
        requests = []
        for annotation in document.annotations:
            first = annotation.segments[0]
            point = geometry.point_for((first.start + first.end) / 2, length, geometry.radius + 34.0)
            if point is not None:
                requests.append(LabelRequest(annotation.name, point[0], point[1], priority=-annotation.length))
        metrics = self.fontMetrics()
        advance = max(metrics.averageCharWidth(), 1) + 1
        # Labels on the left half grow leftwards, away from the ring.
        shifted = [
            r
            if r.anchor_x >= geometry.center_x
            else LabelRequest(r.text, r.anchor_x - len(r.text) * advance, r.anchor_y, r.priority)
            for r in requests
        ]
        placed = layout_labels(shifted, (self.width(), self.height()), float(advance))
        for index, (x, y) in placed.items():
            anchor = requests[index]
            width = len(anchor.text) * advance + 4.0
            on_right = anchor.anchor_x >= geometry.center_x
            angle = math.atan2(anchor.anchor_x - geometry.center_x, geometry.center_y - anchor.anchor_y)
            ring = geometry.radius + 10.0
            painter.setPen(theme.axis)
            painter.drawLine(
                QPointF(geometry.center_x + ring * math.sin(angle), geometry.center_y - ring * math.cos(angle)),
                QPointF(x if on_right else x + width, y + 7),
            )
            painter.setPen(theme.foreground)
            side = Qt.AlignmentFlag.AlignLeft if on_right else Qt.AlignmentFlag.AlignRight
            painter.drawText(QRectF(x, y, width, 14), side | Qt.AlignmentFlag.AlignVCenter, anchor.text)

    def _clip_sweep(self, start_angle: float, span: float) -> list[tuple[float, float]]:
        """Clip an arc to the drawn sweep, leaving a seam gap at the window ends."""
        if self._arc_viewport.is_fit:
            return [(start_angle, span)] if span > 0 else []
        low, high = _SEAM_GAP / 2.0, 360.0 - _SEAM_GAP / 2.0
        pieces: list[tuple[float, float]] = []
        for shift in (0.0, 360.0):
            first = max(start_angle + shift, low)
            last = min(start_angle + span + shift, high)
            if last > first:
                pieces.append((first, last - first))
        return pieces

    def _paint_ring_arc(self, painter: QPainter, geometry: CircularGeometry, theme: EditorTheme) -> None:
        """Draw the zoomed ring as an open arc with radial end caps and a zoom badge."""
        low, high = _SEAM_GAP / 2.0, 360.0 - _SEAM_GAP / 2.0
        arc_start, arc_span = qt_arc_angles(low, high - low)
        painter.setPen(QPen(theme.foreground, 2.0))
        painter.drawArc(
            QRectF(
                geometry.center_x - geometry.radius,
                geometry.center_y - geometry.radius,
                2 * geometry.radius,
                2 * geometry.radius,
            ),
            arc_start,
            arc_span,
        )
        # Radial end caps.
        for angle in (low, high):
            inner = geometry.point_for_angle(angle, geometry.radius - 14.0)
            outer = geometry.point_for_angle(angle, geometry.radius)
            painter.drawLine(QPointF(*inner), QPointF(*outer))
        # Zoom badge near the start cap.
        badge = geometry.point_for_angle(low + 6.0, geometry.radius + 18.0)
        painter.setPen(theme.foreground)
        painter.drawText(
            QRectF(badge[0] - 24, badge[1] - 8, 48, 16),
            _ALIGN_CENTER,
            f"x{self._arc_viewport.zoom:.0f}",
        )

    def _paint_band(self, painter: QPainter) -> None:
        """Draw the deep-zoom view as a straight horizontal detail band with base letters."""
        document = self._document
        if document is None:
            return
        theme = self._theme
        sequence = document.sequence
        length = len(sequence)
        viewport = self._arc_viewport
        start, span = viewport.start, viewport.span
        left = _BAND_LEFT
        width = max(self.width() - 2 * _BAND_LEFT, 1.0)

        def x_for(position: float) -> float:
            return left + width * ((position - start) / span)

        # Range label and ruler line.
        painter.setPen(theme.foreground)
        painter.drawText(
            QRectF(left, 6, width, 16),
            _ALIGN_CENTER,
            f"{int(start) + 1}-{int(start + span)} bp  (x{viewport.zoom:.0f})",
        )
        painter.setPen(QPen(theme.axis, 1.0))
        painter.drawLine(QPointF(left, 28), QPointF(left + width, 28))

        # Base letters: one per base while there is room, else every Nth base.
        advance = width / span if span else width
        step = max(1, math.ceil(7.0 / advance)) if advance > 0 else 1
        font = QFont()
        font.setFamily("monospace")
        font.setPointSize(9)
        painter.setFont(font)
        painter.setPen(theme.foreground)
        first = int(start)
        last = min(length, int(start + span) + 1)
        for position in range(first, last, step):
            x = x_for(position)
            if x < left or x > left + width - 4:
                continue
            painter.drawText(QRectF(x, 32, max(advance * step, 6.0), 14), _ALIGN_LEFT_CENTER, sequence[position])

        # Annotation lanes: features, primers, CDS.
        lanes = {"feature": 0, "primer": 1, "cds": 2}
        lane_base = 54.0
        colour_map = annotation_colour_map(document.annotations)
        for annotation in document.annotations:
            color = self._annotation_color(annotation, colour_map, theme)
            lane = lanes.get(annotation.kind, 0)
            lane_top = lane_base + lane * (_BAND_LANE + _BAND_GAP)
            for segment in annotation.segments:
                for piece_start, piece_end in viewport.clip_positions(segment.start, segment.end, length):
                    x0 = x_for(piece_start)
                    x1 = x_for(piece_end)
                    if x1 <= x0:
                        continue
                    mid = lane_top + _BAND_LANE / 2
                    bar_width = _CDS_WIDTH / 2 if annotation.kind == "cds" else _FEATURE_WIDTH / 2
                    painter.setPen(Qt.PenStyle.NoPen)
                    painter.setBrush(QBrush(color))
                    painter.drawRoundedRect(QRectF(x0, mid - bar_width / 2, x1 - x0, bar_width), 2.0, 2.0)

        # Cutsite ticks below the lanes.
        if self._show_cutsites:
            tick_top = lane_base + 3 * (_BAND_LANE + _BAND_GAP)
            painter.setPen(QPen(theme.axis, 2.0))
            for cutsite in self._cutsites:
                if not start <= cutsite.position < start + span:
                    continue
                x = x_for(cutsite.position)
                painter.drawLine(QPointF(x, tick_top), QPointF(x, tick_top + _CUTSITE_TICK))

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
            self._paint_arrowhead(
                painter,
                geometry,
                start_angle,
                span,
                band_radius,
                color,
                annotation.strand,
                width,
                self._theme.background,
            )

    def _paint_arrowhead(
        self,
        painter: QPainter,
        geometry: CircularGeometry,
        start_angle: float,
        span: float,
        band_radius: float,
        color: QColor,
        strand: int,
        band_width: float,
        background: QColor,
    ) -> None:
        """Cut a background-coloured notch out of the band so the gene tip points at the arc end."""
        size = max(4.0, min(band_radius * 0.06, band_width * 1.2))
        tip, wings = _arrow_notch_points(geometry, start_angle, span, band_radius, strand, size, band_width)
        painter.setBrush(QBrush(background))
        painter.setPen(Qt.PenStyle.NoPen)
        painter.drawPolygon(QPolygonF([QPointF(*tip), QPointF(*wings[0]), QPointF(*wings[1])]))

    def _paint_selection(self, painter: QPainter, geometry: CircularGeometry, length: int, theme: EditorTheme) -> None:
        """Draw the current selection as an arc on the backbone."""
        selection = self._selection
        if selection is None or selection.length == 0:
            return
        start_angle = geometry.angle_for(selection.start, length)
        span = selection_arc_span(selection.start, selection.end, length)
        if start_angle is None or span <= 0:
            return
        tint = QColor(theme.selection)
        tint.setAlpha(90)
        self._paint_arc(painter, geometry, start_angle, span, geometry.radius, _SELECTION_WIDTH, tint, None)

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
            screen_angle = geometry.angle_for(mutation.codon_start, length)
            if screen_angle is None:
                continue
            angle = math.radians(screen_angle)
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
            point = geometry.point_for(note.position, length, radius - _PRIMER_INSET - _NOTE_PIN)
            if point is None:
                continue
            x, y = point
            painter.setBrush(QBrush(theme.foreground))
            painter.setPen(Qt.PenStyle.NoPen)
            painter.drawEllipse(QPointF(x, y), _NOTE_PIN, _NOTE_PIN)

    def _paint_cutsites(self, painter: QPainter, geometry: CircularGeometry, length: int, theme: EditorTheme) -> None:
        """Draw a radial tick just inside the backbone at each cutsite position."""
        radius = geometry.radius
        for cutsite in self._cutsites:
            if not 0 <= cutsite.position < length:
                continue
            screen_angle = geometry.angle_for(cutsite.position, length)
            if screen_angle is None:
                continue
            angle = math.radians(screen_angle)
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
            screen_angle = geometry.angle_for(i * length / 12.0, length)
            if screen_angle is None:
                continue
            angle = math.radians(screen_angle)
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
