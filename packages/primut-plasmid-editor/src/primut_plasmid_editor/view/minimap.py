"""
The linear-map minimap.

A thin full-length strip that shows the whole sequence with a rectangle for the
linear view's visible window. Dragging the rectangle scrolls the main view:
:meth:`MinimapView.drag_to` centres the window under a pixel and reports the
new (clamped) window start through :attr:`MinimapView.viewportDragged`.
"""

from __future__ import annotations

from PySide6.QtCore import QRectF, Qt, Signal
from PySide6.QtGui import QBrush, QColor, QMouseEvent, QPaintDevice, QPainter, QPen
from PySide6.QtWidgets import QWidget

from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.render.palette import EditorTheme
from primut_plasmid_editor.render.viewport import Viewport

#: Horizontal inset (pixels) so the window rectangle is never clipped at the edges.
_INSET = 2.0

#: Height (pixels) of the window rectangle inside the strip.
_WINDOW_HEIGHT = 0.55


def _position_for_x(x: float, width: float, length: int) -> float:
    """Return the sequence position at pixel ``x``, clamped to ``[0, length]``."""
    if width <= 0 or length <= 0:
        return 0.0
    return min(max(x / width, 0.0), 1.0) * length


class MinimapView(QWidget):
    """A full-length strip showing the linear view's visible window."""

    viewportDragged = Signal(float)
    """Emitted with the new (clamped) window start when the user drags the window."""

    def __init__(self, parent: QWidget | None = None) -> None:
        """Create the minimap with no document and no window."""
        super().__init__(parent)
        self._document: PlasmidDocument | None = None
        self._viewport: Viewport | None = None
        self._theme: EditorTheme = EditorTheme()
        self.setMinimumHeight(24)

    # ------------------------------------------------------------- readback

    @property
    def viewport(self) -> Viewport:
        """Return the window shown on the strip (fitted when no window is set)."""
        if self._viewport is not None:
            return self._viewport
        length = len(self._document.sequence) if self._document is not None else 0
        return Viewport.fit(max(length, 1))

    # --------------------------------------------------------------- update

    def set_document(self, document: PlasmidDocument) -> None:
        """Replace the displayed document and reset the window to fit."""
        self._document = document
        self._viewport = Viewport.fit(max(len(document.sequence), 1))
        self.update()

    def set_viewport(self, viewport: Viewport) -> None:
        """Show ``viewport`` as the highlighted window, and repaint."""
        self._viewport = viewport
        self.update()

    def set_theme(self, theme: EditorTheme) -> None:
        """Replace the color theme and repaint."""
        self._theme = theme
        self.update()

    # ---------------------------------------------------------- interaction

    def drag_to(self, x: float) -> None:
        """
        Centre the visible window under pixel ``x`` and emit the clamped start.

        No signal is emitted without a document or when the window already
        covers the whole sequence.
        """
        document = self._document
        if document is None or not document.sequence:
            return
        viewport = self.viewport
        length = len(document.sequence)
        if viewport.is_fit:
            return
        centre = _position_for_x(x, self.width(), length)
        start = min(max(centre - viewport.span / 2, 0.0), max(length - viewport.span, 0.0))
        self.viewportDragged.emit(start)

    def mousePressEvent(self, event: QMouseEvent) -> None:
        """Start a drag: centre the window under the cursor."""
        self.drag_to(event.position().x())

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        """Continue a drag while the button is held."""
        if event.buttons() & event.button():
            self.drag_to(event.position().x())

    # ------------------------------------------------------------- painting

    def paint_to(self, device: QPaintDevice) -> None:
        """Paint the strip onto ``device`` at the current widget size."""
        painter = QPainter()
        painter.begin(device)
        self._paint(painter)
        painter.end()

    def paintEvent(self, _event: object) -> None:
        """Paint the strip into the widget."""
        painter = QPainter(self)
        self._paint(painter)
        painter.end()

    def _paint(self, painter: QPainter) -> None:
        """Draw the backbone strip and the visible-window rectangle."""
        theme = self._theme
        width, height = self.width(), self.height()
        painter.fillRect(QRectF(0, 0, width, height), theme.background)

        document = self._document
        if document is None or not document.sequence:
            return
        length = len(document.sequence)
        inner = QRectF(_INSET, _INSET, max(width - 2 * _INSET, 1.0), max(height - 2 * _INSET, 1.0))
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(QBrush(QColor(theme.axis)))
        painter.drawRoundedRect(inner, 2.0, 2.0)

        viewport = self.viewport
        if viewport.is_fit:
            return
        span = inner.width() * viewport.span / length
        x0 = inner.left() + inner.width() * viewport.start / length
        window = QRectF(
            x0, inner.top() + inner.height() * (1 - _WINDOW_HEIGHT) / 2, span, inner.height() * _WINDOW_HEIGHT
        )
        painter.setBrush(QBrush(QColor(theme.selection)))
        painter.setPen(QPen(theme.foreground, 1.0))
        painter.drawRoundedRect(window, 2.0, 2.0)
