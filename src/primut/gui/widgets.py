"""
Shared Qt widgets and helpers for the PriMut GUI.

All widgets are ``PySide6`` (Qt 6) based. Every widget that conveys status
information pairs colour with a text label, badge, or border/pattern cue, so no
information is ever carried by colour alone (see the specification §5A.3).
Background work runs in a ``QThread`` and posts results back to the GUI thread
via Qt signals, so the main thread never blocks and is always safe.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING, Any

from PySide6.QtCore import QObject, QRectF, Qt, QThread, Signal
from PySide6.QtGui import QColor, QPainter, QPixmap
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtWidgets import (
    QFrame,
    QLabel,
    QPlainTextEdit,
    QScrollArea,
    QVBoxLayout,
    QWidget,
)

if TYPE_CHECKING:
    from primut.gui.theme import ColorPalette


class Worker(QObject):
    """
    A Qt worker that runs a callable on a ``QThread``.

    It exposes three signals: ``started``, ``finished(object)``, and
    ``failed(object)``. The callable is executed in the worker thread; any
    exception is captured and delivered via ``failed``.
    """

    started = Signal()
    finished = Signal(object)
    failed = Signal(object)

    def __init__(self, func: Callable[..., Any], *args: Any, **kwargs: Any) -> None:
        """
        Create a worker.

        :param func: the callable to run in the worker thread.
        :param args: positional arguments for ``func``.
        :param kwargs: keyword arguments for ``func``.
        """
        super().__init__()
        self._func = func
        self._args = args
        self._kwargs = kwargs

    def run(self) -> None:
        """Run the callable (invoked by the ``QThread``)."""
        self.started.emit()
        try:
            result = self._func(*self._args, **self._kwargs)
        except Exception as error:
            self.failed.emit(error)
        else:
            self.finished.emit(result)


def run_in_background(
    parent: Any,
    func: Callable[..., Any],
    on_done: Callable[[Any], None],
    on_error: Callable[[Exception], None],
    *args: Any,
    **kwargs: Any,
) -> tuple[Worker, QThread]:
    """
    Run ``func`` in a background ``QThread``.

    Results are dispatched back to the GUI thread through Qt signals, so the
    callbacks are always safe to call Qt from. The thread is started
    immediately; the caller should keep the returned ``Worker`` and ``QThread``
    alive (e.g. store them) until completion.

    :param parent: the parent widget (unused; kept for API symmetry).
    :param func: the callable to run in the worker thread.
    :param on_done: callback receiving the result.
    :param on_error: callback receiving the exception.
    :param args: positional arguments for ``func``.
    :param kwargs: keyword arguments for ``func``.
    :return: the ``(worker, thread)`` pair (both kept alive by the caller).
    """
    del parent
    worker = Worker(func, *args, **kwargs)
    thread = QThread()
    worker.moveToThread(thread)
    thread.started.connect(worker.run)
    worker.finished.connect(on_done)
    worker.failed.connect(on_error)
    worker.finished.connect(thread.quit)
    worker.failed.connect(thread.quit)
    thread.start()
    return worker, thread


class ScrollableFrame(QScrollArea):
    """A scroll area with a single child widget that expands to fit."""

    def __init__(self, parent: Any = None) -> None:
        """
        Create the scroll area.

        :param parent: the parent widget.
        """
        super().__init__(parent)
        self.setWidgetResizable(True)
        self.setFrameShape(QFrame.Shape.NoFrame)
        self._inner = QFrame()
        # Breathable, resolution-scaled padding so page content isn't flush to
        # the edges.
        from primut.gui.theme import scale_factor

        s = scale_factor()
        pad = round(24 * s)
        self._inner_layout = QVBoxLayout(self._inner)
        self._inner_layout.setContentsMargins(pad, pad, pad, pad)
        self._inner_layout.setSpacing(round(14 * s))
        self.setWidget(self._inner)

    def layout(self) -> QVBoxLayout:
        """Return the inner vertical layout to add widgets to."""
        return self._inner_layout


class PlaceholderTextEdit(QPlainTextEdit):
    """A plain-text edit that shows placeholder text when empty."""

    def __init__(self, placeholder: str = "", parent: Any = None) -> None:
        """
        Create the text edit.

        :param placeholder: the placeholder text shown when empty.
        :param parent: the parent widget.
        """
        super().__init__(parent)
        self._placeholder = placeholder
        self.setPlaceholderText(placeholder)

    def get_content(self) -> str:
        """Return the text content (empty string for placeholder)."""
        return self.toPlainText().strip()

    def set_content(self, text: str) -> None:
        """
        Set the text content.

        :param text: the text to set.
        """
        self.setPlainText(text)


class StatusBadge(QLabel):
    """
    A badge for modified ("MOD") or repair ("REPAIR") variants.

    Uses border style + text label, not colour alone.
    """

    def __init__(self, palette: ColorPalette, parent: Any = None) -> None:
        """
        Create the badge.

        :param palette: the active colour palette.
        :param parent: the parent widget.
        """
        super().__init__(parent)
        self._palette = palette
        self.set_kind("")

    def set_kind(self, kind: str) -> None:
        """
        Set the badge kind.

        :param kind: one of ``modified``, ``repair``, or ``""`` for none.
        """
        if kind == "modified":
            self.setText("MOD")
            self.setStyleSheet(
                f"QLabel {{ background: {self._palette.modified}; color: {self._palette.fg}; "
                f"border-radius: 4px; padding: 1px 6px; border: 1px solid {self._palette.modified}; }}"
            )
        elif kind == "repair":
            self.setText("REPAIR")
            self.setStyleSheet(
                f"QLabel {{ background: {self._palette.repair}; color: {self._palette.fg}; "
                f"border-radius: 4px; padding: 1px 6px; border: 1px dashed {self._palette.repair}; }}"
            )
        else:
            self.setText("")
            self.setStyleSheet("QLabel { background: transparent; }")


class SvgImageWidget(QWidget):
    """
    A clickable widget that renders an SVG document as an embedded image.

    Uses Qt's native SVG support (``QtSvg``/``QSvgRenderer``) to rasterise the
    SVG into a ``QPixmap``. A ``clicked`` signal is emitted when the user
    presses a mouse button over the image, which lets the selection page use
    the strategy diagrams as module selectors. A ``hovered`` visual cue
    (border highlight) signals that the image is interactive.
    """

    clicked = Signal()

    def __init__(self, svg: str = "", width: int = 460, height: int = 250, parent: Any = None) -> None:
        """
        Create the SVG image widget.

        :param svg: the initial SVG document (may be empty).
        :param width: the display width in pixels.
        :param height: the display height in pixels.
        :param parent: the parent widget.
        """
        super().__init__(parent)
        self._width = width
        self._height = height
        self._pixmap = QPixmap()
        self._hover = False
        self.setFixedSize(self._width, self._height)
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self._label = QLabel(self)
        self._label.setGeometry(0, 0, self._width, self._height)
        self._label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self._label.setStyleSheet("background: transparent;")
        if svg:
            self.set_svg(svg)

    def set_svg(self, svg: str) -> None:
        """
        Rasterise and display the given SVG document.

        :param svg: the complete SVG document as a string.
        """
        renderer = QSvgRenderer(svg.encode("utf-8"))
        pixmap = QPixmap(self._width, self._height)
        pixmap.fill(Qt.GlobalColor.transparent)
        painter = QPainter(pixmap)
        renderer.render(painter, QRectF(0, 0, self._width, self._height))
        painter.end()
        self._pixmap = pixmap
        self._label.setPixmap(pixmap)
        self.update()

    def mousePressEvent(self, event: Any) -> None:
        """Emit ``clicked`` on a left-button mouse press."""
        if event.button() == Qt.MouseButton.LeftButton:
            self.clicked.emit()
        # Forward only genuine Qt mouse events to the base implementation.
        from PySide6.QtGui import QMouseEvent

        if isinstance(event, QMouseEvent):
            super().mousePressEvent(event)

    def enterEvent(self, event: Any) -> None:
        """Enter hover state."""
        self._hover = True
        self.update()
        super().enterEvent(event)

    def leaveEvent(self, event: Any) -> None:
        """Leave hover state."""
        self._hover = False
        self.update()
        super().leaveEvent(event)

    def paintEvent(self, event: Any) -> None:
        """Paint a hover-highlight border when the mouse is over the image."""
        from PySide6.QtGui import QPen

        painter = QPainter(self)
        if self._hover:
            pen = QPen()
            pen.setWidth(2)
            pen.setColor(QColor(255, 255, 255, 90))
            painter.setPen(pen)
            painter.drawRect(1, 1, self._width - 2, self._height - 2)
        super().paintEvent(event)
