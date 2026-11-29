"""
The linear sequence map view.

A ``QWidget`` that draws a plasmid (or any sequence) as horizontal tracks: a
ruler with adaptive ticks, a feature track, a primer track, and a CDS track.
Phase 1 fits the whole sequence into the widget width; no pan or zoom yet.
Clicking emits ``annotationActivated`` for a hit on an annotation, or
``selectionChanged`` with a zero-length selection for a bare position.
"""

from __future__ import annotations

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QBrush, QColor, QMouseEvent, QPaintDevice, QPainter, QPen
from PySide6.QtWidgets import QWidget

from primut_plasmid_editor.model.annotations import Annotation
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.enzymes import Cutsite
from primut_plasmid_editor.model.overlay import EditorOverlay
from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.render.layout import LinearGeometry
from primut_plasmid_editor.render.palette import EditorTheme
from primut_plasmid_editor.view.tracks import TrackVisibility, hit_test_linear

#: Horizontal padding (pixels) left of ``x = 0`` and right of ``x = length``.
_MARGIN = 30.0

#: Top padding (pixels) above the ruler, and its height in pixels.
_TOP = 8.0
_RULER_TOP = _TOP + 12.0
_RULER_BOTTOM = _RULER_TOP + 14.0

#: Track layout (pixels): each track's top, bottom, and bar center.
_FEATURE_TOP, _FEATURE_BOTTOM = _RULER_BOTTOM + 8.0, _RULER_BOTTOM + 28.0
_PRIMER_TOP, _PRIMER_BOTTOM = _FEATURE_BOTTOM + 10.0, _FEATURE_BOTTOM + 30.0
_CDS_TOP, _CDS_BOTTOM = _PRIMER_BOTTOM + 10.0, _PRIMER_BOTTOM + 30.0

#: Bar and arrow sizes in pixels; CDS bars are thicker than plain features.
_BAR_WIDTH = 10.0
_CDS_WIDTH = 16.0
_ARROW_SIZE = 6.0

#: Overlay lane layout (pixels) and mark sizes.
_MUTATION_TOP, _MUTATION_BOTTOM = _CDS_BOTTOM + 10.0, _CDS_BOTTOM + 22.0
_NOTE_TOP, _NOTE_BOTTOM = _MUTATION_BOTTOM + 8.0, _MUTATION_BOTTOM + 20.0
_NOTE_PIN = 3.0

#: Vertical length (pixels) of a cutsite tick drawn just above the ruler.
_CUTSITE_TICK = 8.0

#: Alignment flags: left-center and center (Qt.AlignmentFlag).
_ALIGN_LEFT_CENTER = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter
_ALIGN_CENTER = Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignVCenter

#: Minimum pixels per major tick, so labels never collide as the map shrinks.
_MIN_TICK_SPACING = 60.0

#: Powers-of-ten candidates for the major tick step, in positions.
_TICK_STEPS = (1, 2, 5)


def _bar_arrow_points(x0: float, x1: float, mid_y: float, strand: int, size: float = 6.0) -> list[tuple[float, float]]:
    """
    Return the notch-triangle points for a bar's strand arrowhead.

    The triangle is cut out of the bar's 3' end: the tip sits at ``x1`` for the
    plus strand and at ``x0`` for the minus strand, with the base ``size``
    pixels inside the bar, so every point stays within the bar's x-range.
    """
    if strand > 0:
        tip_x, base_x = x1, x1 - size
    else:
        tip_x, base_x = x0, x0 + size
    return [(tip_x, mid_y), (base_x, mid_y - _BAR_WIDTH / 2), (base_x, mid_y + _BAR_WIDTH / 2)]


def _track_for_y(y: float) -> str | None:
    """
    Return the annotation kind whose track band contains ``y``.

    Returns ``"feature"``, ``"primer"``, or ``"cds"``, or ``None`` when ``y``
    lies in the ruler, in a gap between tracks, or below the last track.
    """
    match y:
        case _ if _FEATURE_TOP <= y <= _FEATURE_BOTTOM:
            return "feature"
        case _ if _PRIMER_TOP <= y <= _PRIMER_BOTTOM:
            return "primer"
        case _ if _CDS_TOP <= y <= _CDS_BOTTOM:
            return "cds"
        case _:
            return None


class LinearMapView(QWidget):
    """A read-only linear map of a :class:`PlasmidDocument`."""

    selectionChanged = Signal(object)
    """Emitted with the new :class:`Selection` when a bare position is clicked."""

    annotationActivated = Signal(object)
    """Emitted with the :class:`Annotation` when an annotation bar is clicked."""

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
        """Set (or clear) the selection marker drawn on the map, and repaint."""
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
        """Pan/zoom is not supported in Phase 1; ignore the event."""

    def _geometry(self) -> LinearGeometry:
        """Return the linear geometry derived from the current widget size."""
        width = max(self.width() - 2 * _MARGIN, 1.0)
        length = len(self._document.sequence) if self._document else 1.0
        return LinearGeometry(left=_MARGIN, width=width, length=length)

    def _activate_at(self, x: float, y: float) -> None:
        """
        Activate whatever lies under ``(x, y)``.

        An annotation on the track band containing ``y`` emits
        ``annotationActivated`` (annotations on other tracks are ignored, so a
        feature and a primer at the same position never collide); otherwise a
        position within the sequence (``y`` anywhere between the ruler and the
        last track) emits ``selectionChanged`` with a zero-length selection at
        the position. Out-of-range points are ignored.
        """
        document = self._document
        if document is None or not document.sequence:
            return
        if not _RULER_TOP <= y <= _CDS_BOTTOM:
            return
        geometry = self._geometry()
        if x < geometry.left or x > geometry.left + geometry.width:
            return
        kind = _track_for_y(y)
        visibility = TrackVisibility(features=kind == "feature", primers=kind == "primer", cds=kind == "cds")
        annotation = hit_test_linear(document, x, geometry, visibility=visibility)
        if annotation is not None:
            self.annotationActivated.emit(annotation)
            return
        position = round(geometry.position_for(x))
        self._selection = Selection(position, position)
        self.selectionChanged.emit(self._selection)
        self.update()

    def _paint(self, painter: QPainter) -> None:
        """Draw the full map: background, ruler, tracks, and the selection marker."""
        theme = self._theme
        width, height = self.width(), self.height()
        painter.fillRect(QRectF(0, 0, width, height), theme.background)

        document = self._document
        if document is None or not document.sequence:
            return
        geometry = self._geometry()
        length = len(document.sequence)

        # Ruler: baseline and adaptive ticks.
        self._paint_ruler(painter, geometry, length, theme)

        # Annotation tracks: features, primers, CDS.
        for annotation in document.annotations:
            color = QColor(annotation.color) if annotation.color else theme.color_for(annotation.kind)
            if annotation.kind == "primer":
                top, bottom = _PRIMER_TOP, _PRIMER_BOTTOM
            elif annotation.kind == "cds":
                top, bottom = _CDS_TOP, _CDS_BOTTOM
            else:
                top, bottom = _FEATURE_TOP, _FEATURE_BOTTOM
            for segment in annotation.segments:
                self._paint_bar(painter, geometry, segment.start, segment.end, top, bottom, color, annotation)

        # Selection marker, if any, drawn on top of the tracks.
        if self._selection is not None:
            self._paint_selection(painter, geometry, theme)

        # Overlay marks (plan mutations, primers, notes), if any.
        if self._overlay is not None:
            self._paint_overlay(painter, geometry, length, theme)

        # Restriction cutsite ticks, if any.
        if self._show_cutsites:
            self._paint_cutsites(painter, geometry, length, theme)

    def _paint_ruler(self, painter: QPainter, geometry: LinearGeometry, length: int, theme: EditorTheme) -> None:
        """Draw the ruler baseline, adaptive ticks, and their labels."""
        x0 = geometry.left
        x1 = geometry.left + geometry.width
        painter.setPen(QPen(theme.axis, 1.0))
        painter.drawLine(QPointF(x0, _RULER_BOTTOM), QPointF(x1, _RULER_BOTTOM))

        step = self._tick_step(length)
        for position in range(0, length + 1, step):
            x = geometry.x_for(position)
            painter.setPen(QPen(theme.axis, 1.0))
            painter.drawLine(QPointF(x, _RULER_TOP), QPointF(x, _RULER_BOTTOM))
            # Label only when the label box fits between the ruler ends, so an
            # edge label never runs past the plot.
            if x - x0 >= 25 and x1 - x >= 25:
                painter.setPen(theme.foreground)
                label = f"{position}"
                if length >= 1000:
                    label = f"{position // 1000}k"
                painter.drawText(QRectF(x - 25, _RULER_TOP - 12, 50, 12), _ALIGN_CENTER, label)

    @staticmethod
    def _tick_step(length: int) -> int:
        """Return the major tick step (positions) so labels stay readable."""
        for magnitude in range(0, 10):
            for factor in _TICK_STEPS:
                step = factor * 10**magnitude
                if length / step <= _MIN_TICK_SPACING:
                    return max(step, 1)
        return max(length, 1)

    def _paint_bar(
        self,
        painter: QPainter,
        geometry: LinearGeometry,
        start: float,
        end: float,
        top: float,
        bottom: float,
        color: QColor,
        annotation: Annotation,
    ) -> None:
        """
        Draw one segment as a bar with a notch arrowhead for the strand direction.

        The arrowhead is cut out of the bar's 3' end: a background-colored
        triangle with its tip at the end and its base ``_ARROW_SIZE`` pixels
        inside, so the plus and minus strands read differently even on short
        bars.
        """
        x0, x1 = geometry.range_for(start, end)
        if x1 <= x0:
            return
        mid = (top + bottom) / 2
        bar_width = _CDS_WIDTH if annotation.kind == "cds" else _BAR_WIDTH
        bar = QRectF(x0, mid - bar_width / 2, x1 - x0, bar_width)
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(QBrush(color))
        painter.drawRoundedRect(bar, 2.0, 2.0)
        if x1 - x0 >= 10.0:
            points = [QPointF(px, py) for px, py in _bar_arrow_points(x0, x1, mid, annotation.strand, _ARROW_SIZE)]
            painter.setBrush(QBrush(self._theme.background))
            painter.drawPolygon(points)

    def _paint_overlay(self, painter: QPainter, geometry: LinearGeometry, length: int, theme: EditorTheme) -> None:
        """
        Draw the overlay marks: mutation markers, primer bars, and note pins.

        Mutation marks are vertical lines in the mutation lane at
        ``codon_start``; primer marks are bars in the primer lane (strand
        colored); note marks are small filled pins in the note lane.
        """
        overlay = self._overlay
        if overlay is None:
            return
        for mutation in overlay.mutations:
            if not 0 <= mutation.codon_start < length:
                continue
            x = geometry.x_for(mutation.codon_start)
            painter.setPen(QPen(theme.mutation, 2.0))
            painter.drawLine(QPointF(x, _MUTATION_TOP), QPointF(x, _MUTATION_BOTTOM))
        for primer in overlay.primers:
            x0, x1 = geometry.range_for(primer.binding_start, primer.binding_end)
            if x1 <= x0:
                continue
            mid = (_PRIMER_TOP + _PRIMER_BOTTOM) / 2
            color = theme.primer if primer.strand > 0 else theme.feature
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(QBrush(color))
            painter.drawRoundedRect(QRectF(x0, mid - _BAR_WIDTH / 2, x1 - x0, _BAR_WIDTH), 2.0, 2.0)
        for note in overlay.notes:
            if not 0 <= note.position < length:
                continue
            x = geometry.x_for(note.position)
            mid = (_NOTE_TOP + _NOTE_BOTTOM) / 2
            painter.setBrush(QBrush(theme.foreground))
            painter.setPen(Qt.PenStyle.NoPen)
            painter.drawEllipse(QPointF(x, mid), _NOTE_PIN, _NOTE_PIN)

    def _paint_cutsites(self, painter: QPainter, geometry: LinearGeometry, length: int, theme: EditorTheme) -> None:
        """Draw a vertical tick just above the ruler at each cutsite position."""
        for cutsite in self._cutsites:
            if not 0 <= cutsite.position < length:
                continue
            x = geometry.x_for(cutsite.position)
            painter.setPen(QPen(theme.axis, 2.0))
            painter.drawLine(QPointF(x, _RULER_TOP), QPointF(x, _RULER_TOP + _CUTSITE_TICK))

    def _paint_selection(self, painter: QPainter, geometry: LinearGeometry, theme: EditorTheme) -> None:
        """Draw the current selection as a marker line spanning all tracks."""
        selection = self._selection
        document = self._document
        if selection is None or document is None or not document.sequence:
            return
        start, end = selection.normalized(length=len(document.sequence), circular=False)
        x0 = geometry.x_for(start)
        x1 = geometry.x_for(end)
        right = geometry.left + geometry.width
        x0 = min(max(x0, geometry.left), right)
        x1 = min(max(x1, geometry.left), right)
        painter.setPen(QPen(theme.selection, 2.0))
        painter.setBrush(QBrush(QColor(0, 0, 0, 0)))
        painter.drawLine(QPointF(x0, _RULER_TOP), QPointF(x0, _CDS_BOTTOM))
        if x1 > x0:
            translucent = QColor(theme.selection)
            translucent.setAlpha(64)
            painter.fillRect(QRectF(x0, _RULER_TOP, x1 - x0, _CDS_BOTTOM - _RULER_TOP), QBrush(translucent))
