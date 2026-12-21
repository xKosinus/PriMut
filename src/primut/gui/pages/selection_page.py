"""
Selection page: the legacy task-selection home page.

Explains the application's tasks with text cards and embedded SVG diagrams of
the design and assembly strategies, and lets the user jump straight to the page
for a given task. Since workflow v2 Phase 3 the Plans dashboard is the startup
page; this page remains reachable from the sidebar until later phases replace it.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, cast

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QFrame,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSizePolicy,
    QVBoxLayout,
    QWidget,
)

from primut.core import graph_svg
from primut.gui.widgets import ScrollableFrame, SvgImageWidget, WrappingLabel

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class SelectionPage(ScrollableFrame):
    """The home / task-selection page shown at application start."""

    #: (title, description, target page class name).
    TASKS: tuple[tuple[str, str, str], ...] = (
        (
            "User Input",
            "Paste the wild-type DNA sequence and your target mutations, then run the "
            "complete workflow: primers are designed and a stepwise mutagenesis protocol "
            "is planned automatically.",
            "InputPage",
        ),
        (
            "Primer Design",
            "PriMut designs an overlap-extension (Q5 site-directed mutagenesis) primer "
            "pair for each mutation. Primers flank the mutation with a short overlapping "
            "region, balanced Tm, and validated GC content.",
            "PrimerPage",
        ),
        (
            "Build Order",
            "When you have many targets, PriMut plans a build order that reuses "
            "intermediate variants so every target is reached with the fewest possible "
            "reactions instead of synthesising each one from scratch.",
            "InputPage",
        ),
        (
            "SLiCE Assembly",
            "Design overlapping fragments that join end-to-end by SLiCE / In-Fusion, for "
            "linear or circular (plasmid) assemblies.",
            "SlicePage",
        ),
        (
            "Variant Databank",
            "Browse, search, add, edit and delete previously built variants. Existing "
            "variants are reused automatically in future protocols.",
            "DatabankPage",
        ),
        (
            "Protocol Results",
            "Load a saved protocol and export it as self-contained HTML, a print-ready PDF, and JSON.",
            "ProtocolPage",
        ),
    )

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """
        Create the selection page.

        :param parent: the parent container (unused; kept for API symmetry).
        :param app: the main application.
        """
        super().__init__(parent)
        del parent
        self._app = app
        layout = self.layout()
        palette = app.active_palette
        # A structurally-typed view of the palette for the SVG diagram functions.
        svg_palette = cast("graph_svg.PaletteProtocol", palette)
        from primut.gui.theme import scale_factor

        s = scale_factor()

        heading = QLabel("Welcome to PriMut")
        heading.setStyleSheet(f"color: {palette.fg}; font-size: {round(22 * s)}px; font-weight: bold;")
        layout.addWidget(heading, alignment=Qt.AlignmentFlag.AlignLeft)

        # Body text uses the full-contrast foreground colour and a size with a
        # readable floor so it stays legible on small screens.
        body_size = max(13, round(14 * s))
        intro = WrappingLabel(
            "Plan site-directed mutagenesis experiments: design primers, plan a "
            "mutation build order that reuses intermediates, and export a printable protocol. "
            "Pick a task below to get started."
        )
        intro.setWordWrap(True)
        intro.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        intro.setStyleSheet(f"color: {palette.fg}; font-size: {body_size}px;")
        # No alignment argument: lets the label stretch to the full available
        # width so the text wraps instead of being clipped on small screens.
        layout.addWidget(intro)

        # Three diagram cards in a row (primer design, build order, SLiCE).
        # Each diagram is clickable and acts as a module selector: clicking it
        # opens the matching page.
        hint_size = max(11, round(12 * s))
        diagram_hint = QLabel("Click a diagram to open that module")
        # Full-contrast colour (not the dim secondary) so it reads on any screen.
        diagram_hint.setStyleSheet(f"color: {palette.fg}; font-size: {hint_size}px; font-style: italic;")
        layout.addWidget(diagram_hint, alignment=Qt.AlignmentFlag.AlignLeft)

        diagram_row = QWidget()
        row_layout = QHBoxLayout(diagram_row)
        row_layout.setContentsMargins(0, 0, 0, 0)
        row_layout.setSpacing(round(14 * s))
        diagram_specs: tuple[tuple[str, Any, str], ...] = (
            ("Primer design", graph_svg.primer_design_svg, "PrimerPage"),
            ("Build order", graph_svg.build_order_svg, "InputPage"),
            ("SLiCE assembly", graph_svg.slice_svg, "SlicePage"),
        )
        diagram_w = round(400 * s)
        diagram_h = round(280 * s)
        for caption, fn, target in diagram_specs:
            card = QFrame()
            # Let each card shrink on small screens so the row never overflows.
            card.setMinimumWidth(0)
            card_layout = QVBoxLayout(card)
            card_layout.setContentsMargins(round(10 * s), round(10 * s), round(10 * s), round(10 * s))
            card_layout.setSpacing(round(8 * s))
            cap_label = QLabel(caption)
            cap_label.setStyleSheet(f"color: {palette.fg}; font-size: {round(14 * s)}px; font-weight: bold;")
            card_layout.addWidget(cap_label)
            widget = SvgImageWidget(fn(svg_palette), width=diagram_w, height=diagram_h)
            widget.clicked.connect(lambda _=False, t=target: self._go(t))
            card_layout.addWidget(widget, alignment=Qt.AlignmentFlag.AlignHCenter)
            row_layout.addWidget(card, 1)
        # Allow the row to shrink horizontally so it fits a narrow viewport.
        diagram_row.setMinimumWidth(0)
        layout.addWidget(diagram_row)

        # Task cards.
        for title, description, target in self.TASKS:
            card = QFrame()
            card_layout = QVBoxLayout(card)
            card_layout.setContentsMargins(round(16 * s), round(12 * s), round(16 * s), round(12 * s))
            card_layout.setSpacing(round(8 * s))
            title_label = QLabel(title)
            title_label.setStyleSheet(f"color: {palette.fg}; font-size: {round(15 * s)}px; font-weight: bold;")
            card_layout.addWidget(title_label)
            desc_label = WrappingLabel(description)
            desc_label.setWordWrap(True)
            desc_label.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
            desc_label.setStyleSheet(f"color: {palette.fg}; font-size: {body_size}px;")
            card_layout.addWidget(desc_label)
            button = QPushButton(f"Open {title}  →")
            button.setCursor(Qt.CursorShape.PointingHandCursor)
            button.clicked.connect(lambda _checked=False, t=target: self._go(t))
            card_layout.addWidget(button, alignment=Qt.AlignmentFlag.AlignLeft)
            layout.addWidget(card)

        footer = WrappingLabel(
            "Colourblind-safe colour schemes are available under Settings. No information "
            "in the diagrams or the interface is conveyed by colour alone."
        )
        footer.setWordWrap(True)
        footer.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        # Full-contrast colour + a readable floor so the footer stays legible.
        footer.setStyleSheet(f"color: {palette.fg}; font-size: {max(11, round(12 * s))}px;")
        # No alignment argument so the footer stretches to full width and wraps.
        layout.addWidget(footer)

    def _go(self, page_name: str) -> None:
        """
        Navigate to the given page.

        :param page_name: the page class name to show.
        """
        self._app.show_frame(page_name)
