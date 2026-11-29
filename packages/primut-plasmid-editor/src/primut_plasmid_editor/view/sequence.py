"""
The sequence text view.

A ``QWidget`` that draws the sequence as monospace text: 60 bases per row,
one line of base letters per row, with translucent background bands marking
feature, primer, and CDS annotations, a selection highlight, and a caret line.
Phase 1 paints every row; scrolling and row virtualization arrive in Phase 2.
Clicking maps the cursor to a base index and emits ``caretMoved``.
"""

from __future__ import annotations

import math

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QBrush, QColor, QFont, QFontMetrics, QMouseEvent, QPaintDevice, QPainter, QPen
from PySide6.QtWidgets import QWidget

from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.overlay import EditorOverlay
from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.model.translation import six_frame_translation
from primut_plasmid_editor.render.palette import EditorTheme

#: Number of bases drawn on each text row.
_BASES_PER_ROW = 60

#: Left padding (pixels) before the first base letter.
_LEFT = 8.0

#: Top padding (pixels) above the first row.
_TOP = 4.0

#: Alignment flag for the row text (left, vertically centered).
_ALIGN_LEFT_CENTER = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter

#: Per-kind annotation band opacity (0-255) for the full-row background bands.
_BAND_ALPHA: dict[str, int] = {"feature": 40, "primer": 80, "cds": 60}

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

    def __init__(self) -> None:
        """Create the view with no document and the default dark theme."""
        super().__init__()
        self._document: PlasmidDocument | None = None
        self._theme: EditorTheme = EditorTheme()
        self._selection: Selection | None = None
        self._caret: int = -1
        self._overlay: EditorOverlay | None = None
        self._translation_visible: bool = False
        self._translation_frames: list[int] = list(_DEFAULT_TRANSLATION_FRAMES)
        self._translations: dict[int, str] | None = None
        self._translations_sequence: str = ""
        self.setMinimumHeight(self.ROW_HEIGHT)

    @property
    def overlay(self) -> EditorOverlay | None:
        """Return the plan overlay currently drawn over the text, if any."""
        return self._overlay

    def set_document(self, document: PlasmidDocument) -> None:
        """Replace the displayed document, clear the selection and caret, and repaint."""
        self._document = document
        self._selection = None
        self._caret = -1
        self._translations = None
        self._translations_sequence = ""
        self.setMinimumHeight(self.minimum_height_for(len(document.sequence), self._translation_row_count()))
        self.update()

    def set_theme(self, theme: EditorTheme) -> None:
        """Replace the color theme and repaint."""
        self._theme = theme
        self.update()

    def set_selection(self, selection: Selection | None) -> None:
        """Set (or clear) the selection highlight, and repaint."""
        self._selection = selection
        self.update()

    def set_caret(self, position: int) -> None:
        """Move the caret to ``position`` and repaint."""
        self._caret = position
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
        self._refresh_height()
        self.update()

    def set_translation_frames(self, frames: list[int]) -> None:
        """
        Select which reading frames render as translation rows.

        Valid frames are ``0``, ``1``, ``2``, ``-1``, ``-2``, ``-3``. The
        minimum height is recomputed and the view repaints.
        """
        self._translation_frames = list(frames)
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
        return self.ROW_HEIGHT + self._translation_row_count() * _TRANSLATION_ROW_HEIGHT

    def _translations_for(self, sequence: str) -> dict[int, str]:
        """Return (and cache) the six-frame translations for ``sequence``."""
        if self._translations is None or self._translations_sequence != sequence:
            self._translations = six_frame_translation(sequence)
            self._translations_sequence = sequence
        return self._translations

    @staticmethod
    def minimum_height_for(length: int, translation_rows: int = 0) -> int:
        """
        Return the widget height needed to show ``length`` bases.

        ``ceil(length / 60)`` base rows of :attr:`ROW_HEIGHT` each, plus
        ``translation_rows`` rows of ``_TRANSLATION_ROW_HEIGHT`` per base row.
        """
        rows = max(1, math.ceil(length / _BASES_PER_ROW))
        return rows * (SequenceView.ROW_HEIGHT + translation_rows * _TRANSLATION_ROW_HEIGHT)

    def paint_to(self, device: QPaintDevice) -> None:
        """Paint the text onto ``device`` at the current widget size."""
        painter = QPainter()
        painter.begin(device)
        self._paint(painter)
        painter.end()

    def paintEvent(self, _event: object) -> None:
        """Paint the text into the widget."""
        painter = QPainter(self)
        self._paint(painter)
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

    def _move_caret_to(self, x: float, y: float) -> None:
        """
        Move the caret to the base index under ``(x, y)``.

        The point's row and column select the index (the column is the base
        whose cell ``x`` falls in, floor-mapped); the index is clamped to a
        valid position. Emits ``caretMoved`` and repaints. Points outside the
        sequence are ignored.
        """
        document = self._document
        if document is None or not document.sequence:
            return
        length = len(document.sequence)
        row = (y - _TOP) // self._row_pitch()
        column = self._column_for_x(x)
        position = int(row * _BASES_PER_ROW + column)
        position = min(max(position, 0), length - 1)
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
        return min(max(column, 0), _BASES_PER_ROW - 1)

    def _font_metrics(self) -> QFontMetrics:
        """Return metrics for the monospace font used by this view."""
        return QFontMetrics(self._font())

    def _font(self) -> QFont:
        """Return the view's monospace font (re-derived when the row height changes)."""
        font = QFont()
        font.setFamily("monospace")
        font.setPointSize(max(1, int(self.ROW_HEIGHT * 0.65)))
        return font

    def _paint(self, painter: QPainter) -> None:
        """Draw the full text: background, annotation bands, base letters, selection, caret."""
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

        # Annotation bands behind the text.
        for annotation in document.annotations:
            color = QColor(annotation.color) if annotation.color else theme.color_for(annotation.kind)
            alpha = _BAND_ALPHA.get(annotation.kind, _BAND_ALPHA["feature"])
            for segment in annotation.segments:
                self._paint_band(painter, segment.start, segment.end, alpha, color)

        # Mutation codon highlights and note markers, if any.
        if self._overlay is not None:
            self._paint_overlay(painter, metrics, length, theme, width)

        # Selection highlight, if any.
        if self._selection is not None:
            self._paint_selection(painter, metrics, length, theme)

        # Base letters, row by row (translation rows follow each base row).
        pitch = self._row_pitch()
        for row in range(math.ceil(length / _BASES_PER_ROW)):
            row_top = _TOP + row * pitch
            painter.setPen(theme.foreground)
            painter.drawText(
                QRectF(_LEFT, row_top, width - _LEFT, self.ROW_HEIGHT),
                _ALIGN_LEFT_CENTER,
                sequence[row * _BASES_PER_ROW : (row + 1) * _BASES_PER_ROW],
            )
            if self._translation_visible:
                self._paint_translation_rows(painter, sequence, row, row_top, theme, width)

        # Caret line on top of everything.
        if 0 <= self._caret < length:
            self._paint_caret(painter, metrics, theme)

    def _paint_band(self, painter: QPainter, start: int, end: int, alpha: int, color: QColor) -> None:
        """Draw a full-row translucent ``color`` band over ``[start, end)``, on every row it spans."""
        band_color = QColor(color)
        band_color.setAlpha(alpha)
        metrics = self._font_metrics()
        advance = metrics.horizontalAdvance("A")
        for row in range(math.ceil(end / _BASES_PER_ROW)):
            row_start = row * _BASES_PER_ROW
            first = max(start, row_start)
            last = min(end, row_start + _BASES_PER_ROW)
            if first >= last:
                continue
            row_top = _TOP + row * self._row_pitch()
            x0 = _LEFT + (first - row_start) * advance
            x1 = _LEFT + (last - row_start) * advance
            painter.fillRect(QRectF(x0, row_top, x1 - x0, self.ROW_HEIGHT), QBrush(band_color))

    def _paint_overlay(
        self, painter: QPainter, metrics: QFontMetrics, length: int, theme: EditorTheme, width: float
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
            for row in range(math.ceil(mutation.codon_end / _BASES_PER_ROW)):
                row_start = row * _BASES_PER_ROW
                first = max(mutation.codon_start, row_start)
                last = min(mutation.codon_end, row_start + _BASES_PER_ROW)
                if first >= last:
                    continue
                row_top = _TOP + row * self._row_pitch()
                x0 = _LEFT + (first - row_start) * advance
                x1 = _LEFT + (last - row_start) * advance
                painter.fillRect(QRectF(x0, row_top, x1 - x0, self.ROW_HEIGHT), QBrush(highlight))
        for note in overlay.notes:
            if not 0 <= note.position < length:
                continue
            row = note.position // _BASES_PER_ROW
            row_top = _TOP + row * self._row_pitch()
            painter.setBrush(QBrush(theme.foreground))
            painter.setPen(Qt.PenStyle.NoPen)
            painter.drawRoundedRect(
                QRectF(width - _NOTE_WIDTH, row_top + 2, _NOTE_WIDTH - 2, self.ROW_HEIGHT - 4), 2.0, 2.0
            )

    def _paint_selection(self, painter: QPainter, metrics: QFontMetrics, length: int, theme: EditorTheme) -> None:
        """Draw the current selection as a translucent block behind the base letters."""
        selection = self._selection
        if selection is None:
            return
        start, end = selection.normalized(length=length, circular=False)
        highlight = QColor(theme.selection)
        highlight.setAlpha(64)
        for row in range(math.ceil(end / _BASES_PER_ROW)):
            row_start = row * _BASES_PER_ROW
            first = max(start, row_start)
            last = min(end, row_start + _BASES_PER_ROW)
            if first >= last:
                continue
            row_top = _TOP + row * self._row_pitch()
            x0 = _LEFT + (first - row_start) * metrics.horizontalAdvance("A")
            x1 = _LEFT + (last - row_start) * metrics.horizontalAdvance("A")
            painter.fillRect(QRectF(x0, row_top, x1 - x0, self.ROW_HEIGHT), QBrush(highlight))

    def _paint_translation_rows(
        self, painter: QPainter, sequence: str, row: int, base_row_top: float, theme: EditorTheme, width: float
    ) -> None:
        """
        Draw the translation rows below the base row starting at ``base_row_top``.

        Each enabled frame is drawn on its own line in a muted (axis) color,
        one amino-acid letter per base column.
        """
        translations = self._translations_for(sequence)
        muted = QColor(theme.axis)
        row_start = row * _BASES_PER_ROW
        painter.setPen(muted)
        for i, frame in enumerate(self._translation_frames):
            protein = translations.get(frame, "")
            line = protein[row_start // 3 : (row_start + _BASES_PER_ROW) // 3]
            top = base_row_top + self.ROW_HEIGHT + i * _TRANSLATION_ROW_HEIGHT
            painter.drawText(QRectF(_LEFT, top, width - _LEFT, _TRANSLATION_ROW_HEIGHT), _ALIGN_LEFT_CENTER, line)

    def _paint_caret(self, painter: QPainter, metrics: QFontMetrics, theme: EditorTheme) -> None:
        """Draw the caret as a vertical line at the base index ``self._caret``."""
        caret = self._caret
        row = caret // _BASES_PER_ROW
        column = caret % _BASES_PER_ROW
        row_top = _TOP + row * self._row_pitch()
        x = _LEFT + column * metrics.horizontalAdvance("A")
        painter.setPen(QPen(theme.foreground, 1.0))
        painter.setBrush(QBrush(QColor(0, 0, 0, 0)))
        painter.drawLine(QPointF(x, row_top + 1), QPointF(x, row_top + self.ROW_HEIGHT - 1))
