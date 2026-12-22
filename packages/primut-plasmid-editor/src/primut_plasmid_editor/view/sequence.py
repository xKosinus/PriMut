"""
The sequence text view.

A ``QWidget`` that draws the sequence as monospace text: 60 bases per row by
default (60/120/240 selectable), one line of base letters per row, with
translucent background bands marking feature, primer, and CDS annotations, a
selection highlight, and a caret line.

Only the rows intersecting the painted region are drawn (virtualized), so a
100 kb plasmid stays responsive. ``scroll_offset`` lets a host keep the widget
at viewport height and scroll by offset instead of by widget geometry; when the
caret moves off-screen the view emits ``scrollRequested`` with the offset that
would bring it into view.
"""

from __future__ import annotations

import math

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QBrush, QColor, QFont, QFontMetrics, QMouseEvent, QPaintDevice, QPainter, QPen
from PySide6.QtWidgets import QWidget

from primut_plasmid_editor.model.annotations import Annotation
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.overlay import EditorOverlay
from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.model.translation import translation_row_entries
from primut_plasmid_editor.render.annotation_colors import annotation_colour_map
from primut_plasmid_editor.render.palette import EditorTheme
from primut_plasmid_editor.render.sequence_layout import BASES_PER_ROW_CHOICES, SequenceLayout

#: Number of bases drawn on each text row (the default density).
_BASES_PER_ROW = BASES_PER_ROW_CHOICES[0]

#: Width (pixels) of the position-number gutter before the first base letter.
_LEFT = 64.0

#: Top padding (pixels) above the first row.
_TOP = 4.0

#: Alignment flag for the row text (left, vertically centered).
_ALIGN_LEFT_CENTER = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter

#: Per-kind annotation band opacity (0-255) for the full-row background bands.
_BAND_ALPHA: dict[str, int] = {"feature": 30, "primer": 60, "cds": 40}

#: Opacity (0-255) of the selection highlight, plain and annotation-coloured.
_SELECTION_ALPHA = 64
_HIGHLIGHT_ALPHA = 95

#: Opacity (0-255) of the mutation codon background highlight.
_MUTATION_ALPHA = 110

#: Width (pixels) of the note marker column drawn at the row's right edge.
_NOTE_WIDTH = 8.0

#: Height (pixels) of one translation row drawn below a base row.
_TRANSLATION_ROW_HEIGHT = 14

#: Frames rendered by default when translation rows are enabled.
_DEFAULT_TRANSLATION_FRAMES = (0,)


class SequenceView(QWidget):
    """A read-only monospace text view of a :class:`PlasmidDocument`."""

    #: Height of one text row, in pixels.
    ROW_HEIGHT = 18

    selectionChanged = Signal(object)
    """Emitted with the new :class:`Selection` when a bare position is clicked."""

    caretMoved = Signal(int)
    """Emitted with the new caret position (a base index) when the cursor moves."""

    contextRequested = Signal(object, object)
    """Emitted with ``(position, point)`` when a context menu is requested."""

    scrollRequested = Signal(int)
    """Emitted with the vertical offset needed to bring the caret into view."""

    def __init__(self) -> None:
        """Create the view with no document and the default dark theme."""
        super().__init__()
        self._document: PlasmidDocument | None = None
        self._theme: EditorTheme = EditorTheme()
        self._selection: Selection | None = None
        self._caret: int = -1
        self._highlight: Annotation | None = None
        self._overlay: EditorOverlay | None = None
        self._translation_visible: bool = False
        self._translation_frames: list[int] = list(_DEFAULT_TRANSLATION_FRAMES)
        self._bases_per_row: int = _BASES_PER_ROW
        self._scroll_offset: float = 0.0
        self._viewport_height: int | None = None
        self._layout = self._make_layout()
        self.setMinimumHeight(self.ROW_HEIGHT)

    # ---------------------------------------------------------------- layout

    def _make_layout(self) -> SequenceLayout:
        """Return the row layout for the current density and translation settings."""
        return SequenceLayout(
            bases_per_row=self._bases_per_row,
            row_height=self.ROW_HEIGHT,
            translation_rows=self._translation_row_count(),
            translation_height=_TRANSLATION_ROW_HEIGHT,
            left=_LEFT,
            top=_TOP,
        )

    @property
    def row_layout(self) -> SequenceLayout:
        """Return the row layout in use (named to avoid shadowing ``QWidget.layout``)."""
        return self._layout

    @property
    def bases_per_row(self) -> int:
        """Return how many bases are drawn on each row."""
        return self._bases_per_row

    def zoom_in(self) -> None:
        """Denser rows: fewer bases per row (60 -> 120 -> 240 is zoom-out)."""
        index = BASES_PER_ROW_CHOICES.index(self._bases_per_row) if self._bases_per_row in BASES_PER_ROW_CHOICES else 0
        if index > 0:
            self._set_bases_per_row(BASES_PER_ROW_CHOICES[index - 1])

    def zoom_out(self) -> None:
        """Wider rows: more bases per row."""
        index = BASES_PER_ROW_CHOICES.index(self._bases_per_row) if self._bases_per_row in BASES_PER_ROW_CHOICES else 0
        if index < len(BASES_PER_ROW_CHOICES) - 1:
            self._set_bases_per_row(BASES_PER_ROW_CHOICES[index + 1])

    def _set_bases_per_row(self, bases: int) -> None:
        """Set the density, recompute the layout and height, and repaint."""
        self._bases_per_row = bases
        self._layout = self._make_layout()
        self._refresh_height()
        self.update()

    @property
    def scroll_offset(self) -> float:
        """Return the vertical scroll offset in pixels."""
        return self._scroll_offset

    def set_scroll_offset(self, offset: float) -> None:
        """Set the vertical scroll offset (pixels) and repaint."""
        self._scroll_offset = max(offset, 0.0)
        self.update()

    @property
    def viewport_height(self) -> float:
        """Return the height of the visible window used for scrolling decisions."""
        return float(self._viewport_height if self._viewport_height is not None else self.height())

    def set_viewport_height(self, height: float) -> None:
        """Set the visible window height for hosts that scroll by offset."""
        self._viewport_height = max(int(height), 1)

    @property
    def content_height(self) -> int:
        """Return the full content height for the current document."""
        length = len(self._document.sequence) if self._document is not None else 0
        return self._layout.total_height(length)

    # ------------------------------------------------------------- readback

    @property
    def overlay(self) -> EditorOverlay | None:
        """Return the plan overlay currently drawn over the text, if any."""
        return self._overlay

    def set_document(self, document: PlasmidDocument) -> None:
        """Replace the displayed document, clear the selection and caret, and repaint."""
        self._document = document
        self._selection = None
        self._caret = -1
        self._scroll_offset = 0.0
        self._refresh_height()
        self.update()

    def set_theme(self, theme: EditorTheme) -> None:
        """Replace the color theme and repaint."""
        self._theme = theme
        self.update()

    def cds_highlighted(self) -> bool:
        """Return ``True`` when the document has a CDS annotation (drawn highlighted)."""
        return self._document is not None and bool(self._document.cds_annotations)

    def set_selection(self, selection: Selection | None) -> None:
        """Set (or clear) the selection highlight, and repaint."""
        self._selection = selection
        self.update()

    def set_highlight(self, annotation: Annotation | None) -> None:
        """Tint every segment of ``annotation`` in its map colour (``None`` clears it)."""
        self._highlight = annotation
        self.update()

    def scroll_to(self, position: int) -> None:
        """Ask the host to scroll so the row of ``position`` sits near the top."""
        row = max(self._layout.row_for_position(position) - 2, 0)
        self.scrollRequested.emit(row * self._layout.row_pitch)

    def _colour_for(self, annotation: Annotation, colour_map: dict[str, str | None]) -> QColor:
        """Return the same colour the map views use for ``annotation``."""
        colour = annotation.color or colour_map.get(annotation.name)
        return QColor(colour) if colour else self._theme.color_for(annotation.kind)

    def set_caret(self, position: int) -> None:
        """Move the caret to ``position``, scroll it into view, and repaint."""
        self._caret = position
        self._ensure_caret_visible()
        self.update()

    def set_overlay(self, overlay: EditorOverlay | None) -> None:
        """Set (or clear) the read-only plan overlay drawn over the text, and repaint."""
        self._overlay = overlay
        self.update()

    @property
    def translation_visible(self) -> bool:
        """Return whether translation rows are drawn below the base rows."""
        return self._translation_visible

    def set_translation_visible(self, visible: bool) -> None:
        """
        Show or hide the translation rows below the base rows.

        When enabled, the minimum height grows by one translation row per base
        row (or one per enabled frame, whichever is larger), and the view repaints.
        """
        self._translation_visible = visible
        self._layout = self._make_layout()
        self._refresh_height()
        self.update()

    def set_translation_frames(self, frames: list[int]) -> None:
        """
        Select which reading frames render as translation rows.

        Valid frames are ``0``, ``1``, ``2``, ``-1``, ``-2``, ``-3``. The
        minimum height is recomputed and the view repaints.
        """
        self._translation_frames = list(frames)
        self._layout = self._make_layout()
        self._refresh_height()
        self.update()

    def _refresh_height(self) -> None:
        """Recompute the minimum height from the document and translation rows."""
        length = len(self._document.sequence) if self._document is not None else 0
        self.setMinimumHeight(self.minimum_height_for(length, self._translation_row_count()))

    def _translation_row_count(self) -> int:
        """Return the number of translation rows per base row (0 when hidden)."""
        if not self._translation_visible:
            return 0
        return max(1, len(self._translation_frames))

    def _row_pitch(self) -> int:
        """Return the vertical distance between the tops of consecutive base rows."""
        return self._layout.row_pitch

    @staticmethod
    def minimum_height_for(length: int, translation_rows: int = 0) -> int:
        """
        Return the widget height needed to show ``length`` bases.

        ``ceil(length / 60)`` base rows of :attr:`ROW_HEIGHT` each, plus
        ``translation_rows`` rows of ``_TRANSLATION_ROW_HEIGHT`` per base row.
        """
        return SequenceLayout(
            bases_per_row=_BASES_PER_ROW,
            row_height=SequenceView.ROW_HEIGHT,
            translation_rows=translation_rows,
            translation_height=_TRANSLATION_ROW_HEIGHT,
        ).total_height(length)

    def paint_to(self, device: QPaintDevice) -> None:
        """Paint the visible window onto ``device`` (its size defines the viewport)."""
        painter = QPainter()
        painter.begin(device)
        self._paint(painter, QRectF(0, 0, device.width(), device.height()))
        painter.end()

    def paintEvent(self, event: object) -> None:
        """Paint the text into the widget, limited to the exposed region."""
        painter = QPainter(self)
        rect = getattr(event, "rect", lambda: QRectF(0, 0, self.width(), self.height()))()
        self._paint(painter, QRectF(rect))
        painter.end()

    def mousePressEvent(self, event: QMouseEvent) -> None:
        """
        Handle a press: move the caret and select a zero-length selection.

        Emits ``selectionChanged`` with the zero-length selection at the base
        under the cursor (matching the other views), then ``caretMoved``.
        """
        document = self._document
        if document is None or not document.sequence:
            return
        self._move_caret_to(event.position().x(), event.position().y())
        if 0 <= self._caret < len(document.sequence):
            self._selection = Selection(self._caret, self._caret)
            self.selectionChanged.emit(self._selection)
            self.update()

    def contextMenuEvent(self, event: object) -> None:
        """Request a context menu for the base under the cursor."""
        point = event.pos()  # type: ignore[attr-defined]
        position = self._layout.position_for(
            point.x(),
            point.y(),
            self._scroll_offset,
            len(self._document.sequence) if self._document else 0,
            self._font_metrics().horizontalAdvance("A"),
        )
        self.contextRequested.emit(position, point)

    def _move_caret_to(self, x: float, y: float) -> None:
        """
        Move the caret to the base index under ``(x, y)``.

        The point's row and column select the index; the index is clamped to a
        valid position. Emits ``caretMoved`` and repaints. Points outside the
        sequence are clamped.
        """
        document = self._document
        if document is None or not document.sequence:
            return
        length = len(document.sequence)
        position = self._layout.position_for(
            x, y, self._scroll_offset, length, self._font_metrics().horizontalAdvance("A")
        )
        self._caret = position
        self.caretMoved.emit(position)
        self.update()

    def _column_for_x(self, x: float) -> int:
        """
        Return the base column (0-based) whose cell contains ``x`` on a row.

        Floor-mapped from the first letter at ``_LEFT``: clicks left of the
        first letter map to column 0, and clicks past the last cell clamp to
        the last column.
        """
        metrics = self._font_metrics()
        column = int((x - _LEFT) // metrics.horizontalAdvance("A"))
        return min(max(column, 0), self._bases_per_row - 1)

    def _font_metrics(self) -> QFontMetrics:
        """Return metrics for the monospace font used by this view."""
        return QFontMetrics(self._font())

    def _font(self) -> QFont:
        """Return the view's monospace font (re-derived when the row height changes)."""
        font = QFont()
        font.setFamily("monospace")
        font.setPointSize(max(1, int(self.ROW_HEIGHT * 0.65)))
        return font

    def _ensure_caret_visible(self) -> None:
        """Emit the scroll offset needed to show the caret row."""
        document = self._document
        if document is None or not document.sequence or self._caret < 0:
            return
        first, last = self._layout.visible_rows(self._scroll_offset, self.viewport_height, len(document.sequence))
        row = self._layout.row_for_position(self._caret)
        if first <= row < last:
            return
        if row < first:
            target = float(row * self._layout.row_pitch)
        else:
            target = (row + 1) * self._layout.row_pitch - self.viewport_height
        self.scrollRequested.emit(max(int(target), 0))

    def _paint(self, painter: QPainter, clip: QRectF) -> None:
        """Draw the visible text: background, bands, base letters, selection, caret."""
        theme = self._theme
        width, height = self.width(), self.height()
        painter.fillRect(QRectF(0, 0, width, height), theme.background)

        document = self._document
        if document is None or not document.sequence:
            return
        sequence = document.sequence
        length = len(sequence)
        font = self._font()
        metrics = QFontMetrics(font)
        painter.setFont(font)

        first_row, last_row = self._layout.visible_rows(self._scroll_offset + clip.top(), clip.height(), length)

        # Annotation bands behind the text.
        colour_map = annotation_colour_map(document.annotations)
        for annotation in document.annotations:
            color = self._colour_for(annotation, colour_map)
            alpha = _BAND_ALPHA.get(annotation.kind, _BAND_ALPHA["feature"])
            for segment in annotation.segments:
                self._paint_band(painter, segment.start, segment.end, alpha, color, first_row, last_row)

        # Mutation codon highlights and note markers, if any.
        if self._overlay is not None:
            self._paint_overlay(painter, metrics, length, theme, width, first_row, last_row)

        # Clicked annotation (all segments), else the plain selection.
        if self._highlight is not None:
            color = self._colour_for(self._highlight, colour_map)
            for segment in self._highlight.segments:
                self._paint_band(painter, segment.start, segment.end, _HIGHLIGHT_ALPHA, color, first_row, last_row)
        elif self._selection is not None:
            self._paint_selection(painter, metrics, length, theme, first_row, last_row)

        # CDS spans (drawn in a distinct font colour over the stronger CDS band).
        cds_spans: list[tuple[int, int]] = []
        for annotation in document.cds_annotations:
            for segment in annotation.segments:
                cds_spans.append((segment.start, segment.end))

        # Base letters, row by row (translation rows follow each base row).
        painter.setClipRect(clip)
        for row in range(first_row, last_row):
            self._paint_row_block(painter, row, sequence, metrics, theme, width, cds_spans)
        painter.setClipping(False)

        # Caret line on top of everything.
        if 0 <= self._caret < length:
            self._paint_caret(painter, metrics, theme)

    def _paint_row_block(
        self,
        painter: QPainter,
        row: int,
        sequence: str,
        metrics: QFontMetrics,
        theme: EditorTheme,
        width: float,
        cds_spans: list[tuple[int, int]] | None = None,
    ) -> None:
        """Draw one base row (CDS bases in a distinct colour) and, when enabled, its translation rows."""
        row_top = self._layout.row_top(row) - self._scroll_offset
        row_start = row * self._bases_per_row
        row_text = sequence[row_start : (row + 1) * self._bases_per_row]
        advance = metrics.horizontalAdvance("A")
        painter.setPen(theme.axis)
        painter.drawText(
            QRectF(0, row_top, _LEFT - 10, self.ROW_HEIGHT),
            Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
            str(row_start + 1),
        )
        spans = cds_spans or []
        if spans:
            cursor = 0
            painter.save()
            painter.setClipRect(QRectF(_LEFT, row_top, width - _LEFT, self.ROW_HEIGHT))
            for span_start, span_end in sorted(spans):
                first = max(span_start, row_start)
                last = min(span_end, row_start + len(row_text))
                if first >= last:
                    continue
                col_start = first - row_start
                col_end = last - row_start
                if col_start > cursor:
                    self._draw_row_span(painter, row_text[cursor:col_start], cursor, row_top, advance, theme.foreground)
                cursor = max(cursor, col_end)
            if cursor < len(row_text):
                self._draw_row_span(painter, row_text[cursor:], cursor, row_top, advance, theme.foreground)
            for span_start, span_end in sorted(spans):
                first = max(span_start, row_start)
                last = min(span_end, row_start + len(row_text))
                if first >= last:
                    continue
                col_start = first - row_start
                col_end = last - row_start
                painter.setPen(theme.cds.lighter(140))
                painter.drawText(
                    QRectF(_LEFT + col_start * advance, row_top, (col_end - col_start) * advance, self.ROW_HEIGHT),
                    _ALIGN_LEFT_CENTER,
                    row_text[col_start:col_end],
                )
            painter.restore()
        else:
            self._draw_row_span(painter, row_text, 0, row_top, advance, theme.foreground)
        if self._translation_visible:
            self._paint_translation_rows(painter, sequence, row, row_top, theme, width)

    def _draw_row_span(
        self, painter: QPainter, text: str, column: int, row_top: float, advance: float, colour: QColor
    ) -> None:
        """Draw ``text`` at ``column`` in ``colour`` (monospace, one text run)."""
        if not text:
            return
        painter.setPen(colour)
        painter.drawText(
            QRectF(_LEFT + column * advance, row_top, len(text) * advance, self.ROW_HEIGHT),
            _ALIGN_LEFT_CENTER,
            text,
        )

    def _paint_band(
        self,
        painter: QPainter,
        start: int,
        end: int,
        alpha: int,
        color: QColor,
        first_row: int = 0,
        last_row: int | None = None,
    ) -> None:
        """Draw a full-row translucent ``color`` band over ``[start, end)`` on visible rows."""
        band_color = QColor(color)
        band_color.setAlpha(alpha)
        metrics = self._font_metrics()
        advance = metrics.horizontalAdvance("A")
        last = math.ceil(end / self._bases_per_row)
        if last_row is not None:
            last = min(last, last_row)
        for row in range(max(0, start // self._bases_per_row), last):
            if row < first_row:
                continue
            row_start = row * self._bases_per_row
            first = max(start, row_start)
            last_base = min(end, row_start + self._bases_per_row)
            if first >= last_base:
                continue
            row_top = self._layout.row_top(row) - self._scroll_offset
            x0 = _LEFT + (first - row_start) * advance
            x1 = _LEFT + (last_base - row_start) * advance
            painter.fillRect(QRectF(x0, row_top, x1 - x0, self.ROW_HEIGHT), QBrush(band_color))

    def _paint_overlay(
        self,
        painter: QPainter,
        metrics: QFontMetrics,
        length: int,
        theme: EditorTheme,
        width: float,
        first_row: int = 0,
        last_row: int | None = None,
    ) -> None:
        """
        Draw the overlay marks: mutation codon highlights and note markers.

        Mutation marks get a translucent ``theme.mutation`` background over
        their codon bases; note marks get a small filled pin in the marker
        column at the right edge of the row containing their position.
        """
        overlay = self._overlay
        if overlay is None:
            return
        advance = metrics.horizontalAdvance("A")
        for mutation in overlay.mutations:
            if mutation.codon_start < 0 or mutation.codon_end > length:
                continue
            highlight = QColor(theme.mutation)
            highlight.setAlpha(_MUTATION_ALPHA)
            last = math.ceil(mutation.codon_end / self._bases_per_row)
            if last_row is not None:
                last = min(last, last_row)
            for row in range(mutation.codon_start // self._bases_per_row, last):
                if row < first_row:
                    continue
                row_start = row * self._bases_per_row
                first = max(mutation.codon_start, row_start)
                last_base = min(mutation.codon_end, row_start + self._bases_per_row)
                if first >= last_base:
                    continue
                row_top = self._layout.row_top(row) - self._scroll_offset
                x0 = _LEFT + (first - row_start) * advance
                x1 = _LEFT + (last_base - row_start) * advance
                painter.fillRect(QRectF(x0, row_top, x1 - x0, self.ROW_HEIGHT), QBrush(highlight))
        for note in overlay.notes:
            if not 0 <= note.position < length:
                continue
            row = note.position // self._bases_per_row
            if row < first_row or (last_row is not None and row >= last_row):
                continue
            row_top = self._layout.row_top(row) - self._scroll_offset
            painter.setBrush(QBrush(theme.foreground))
            painter.setPen(Qt.PenStyle.NoPen)
            painter.drawRoundedRect(
                QRectF(width - _NOTE_WIDTH, row_top + 2, _NOTE_WIDTH - 2, self.ROW_HEIGHT - 4), 2.0, 2.0
            )

    def _paint_selection(
        self,
        painter: QPainter,
        metrics: QFontMetrics,
        length: int,
        theme: EditorTheme,
        first_row: int = 0,
        last_row: int | None = None,
    ) -> None:
        """Draw the current selection as a translucent block behind the base letters."""
        selection = self._selection
        if selection is None:
            return
        start, end = selection.normalized(length=length, circular=False)
        highlight = QColor(theme.selection)
        highlight.setAlpha(_SELECTION_ALPHA)
        last = math.ceil(end / self._bases_per_row)
        if last_row is not None:
            last = min(last, last_row)
        for row in range(start // self._bases_per_row, last):
            if row < first_row:
                continue
            row_start = row * self._bases_per_row
            first = max(start, row_start)
            last_base = min(end, row_start + self._bases_per_row)
            if first >= last_base:
                continue
            row_top = self._layout.row_top(row) - self._scroll_offset
            x0 = _LEFT + (first - row_start) * metrics.horizontalAdvance("A")
            x1 = _LEFT + (last_base - row_start) * metrics.horizontalAdvance("A")
            painter.fillRect(QRectF(x0, row_top, x1 - x0, self.ROW_HEIGHT), QBrush(highlight))

    def _paint_translation_rows(
        self, painter: QPainter, sequence: str, row: int, base_row_top: float, theme: EditorTheme, width: float
    ) -> None:
        """
        Draw the translation rows below the base row starting at ``base_row_top``.

        Each enabled frame is drawn on its own line in a muted (axis) color;
        every residue is drawn at the column of its codon's first base and
        spans the width of its three bases, so it sits under its codon.
        """
        metrics = self._font_metrics()
        advance = metrics.horizontalAdvance("A")
        row_start = row * self._bases_per_row
        muted = QColor(theme.axis)
        painter.setPen(muted)
        for i, frame in enumerate(self._translation_frames):
            top = base_row_top + self.ROW_HEIGHT + i * _TRANSLATION_ROW_HEIGHT
            for column, residue in translation_row_entries(sequence, frame, row_start, self._bases_per_row):
                x = _LEFT + column * advance
                painter.drawText(QRectF(x, top, 3 * advance, _TRANSLATION_ROW_HEIGHT), _ALIGN_LEFT_CENTER, residue)

    def _paint_caret(self, painter: QPainter, metrics: QFontMetrics, theme: EditorTheme) -> None:
        """Draw the caret as a vertical line at the base index ``self._caret``."""
        caret = self._caret
        row = caret // self._bases_per_row
        column = caret % self._bases_per_row
        row_top = self._layout.row_top(row) - self._scroll_offset
        x = _LEFT + column * metrics.horizontalAdvance("A")
        painter.setPen(QPen(theme.foreground, 1.0))
        painter.setBrush(QBrush(QColor(0, 0, 0, 0)))
        painter.drawLine(QPointF(x, row_top + 1), QPointF(x, row_top + self.ROW_HEIGHT - 1))
