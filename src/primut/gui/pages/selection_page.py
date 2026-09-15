"""
Selection page: the home screen shown when PriMut starts.

Explains the application's tasks with text cards and embedded SVG diagrams of
the design and assembly strategies, and lets the user jump straight to the page
for a given task. It is the first page shown on startup.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import customtkinter as ctk

from primut.core import graph_svg
from primut.gui.widgets import ScrollableFrameWithWheel, SvgImageWidget

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class SelectionPage(ScrollableFrameWithWheel):
    """The home / task-selection page shown at application start."""

    #: (title, description, target page class name, diagram function or ``None``).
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

    def __init__(self, master: ctk.CTk, app: MutagenesisApp) -> None:
        """
        Create the selection page.

        :param master: the parent container.
        :param app: the main application.
        """
        super().__init__(master, fg_color="transparent")
        self._app = app
        self.grid_columnconfigure(0, weight=1)
        palette = getattr(app, "palette", None)

        heading = ctk.CTkLabel(self, text="Welcome to PriMut", font=ctk.CTkFont(size=22, weight="bold"))
        heading.grid(row=0, column=0, sticky="w", pady=(4, 4))
        intro = ctk.CTkLabel(
            self,
            text="Plan site-directed mutagenesis experiments: design primers, plan a "
            "mutation build order that reuses intermediates, and export a printable protocol. "
            "Pick a task below to get started.",
            wraplength=720,
            anchor="w",
            justify="left",
        )
        intro.grid(row=1, column=0, sticky="ew", pady=(0, 12))

        # Three diagram cards in a row (primer design, build order, SLiCE).
        self._diagram_row = ctk.CTkFrame(self, fg_color="transparent")
        self._diagram_row.grid(row=2, column=0, sticky="ew", pady=(4, 8))
        for i in range(3):
            self._diagram_row.grid_columnconfigure(i, weight=1)
        diagram_specs = [
            ("Primer design", graph_svg.primer_design_svg),
            ("Build order", graph_svg.build_order_svg),
            ("SLiCE assembly", graph_svg.slice_svg),
        ]
        self._diagram_widgets: list[SvgImageWidget] = []
        for i, (caption, fn) in enumerate(diagram_specs):
            card = ctk.CTkFrame(self._diagram_row)
            card.grid(row=0, column=i, sticky="nsew", padx=6, pady=4)
            cap_label = ctk.CTkLabel(card, text=caption, font=ctk.CTkFont(size=12, weight="bold"))
            cap_label.grid(row=0, column=0, sticky="w", padx=8, pady=(6, 2))
            widget = SvgImageWidget(card, width=440, height=240)
            widget.grid(row=1, column=0, sticky="nsew", padx=6, pady=4)
            self._diagram_widgets.append(widget)
            # Rasterise the diagram eagerly (falls back to a caption if no
            # rasteriser is installed).
            if palette is not None:
                widget.refresh(fn(palette))

        # Task cards.
        row = 3
        for title, description, target in self.TASKS:
            card = ctk.CTkFrame(self)
            card.grid(row=row, column=0, sticky="ew", padx=4, pady=4)
            card.grid_columnconfigure(0, weight=1)
            ctk.CTkLabel(card, text=title, font=ctk.CTkFont(size=15, weight="bold")).grid(
                row=0, column=0, sticky="w", padx=12, pady=(8, 0)
            )
            ctk.CTkLabel(card, text=description, wraplength=860, anchor="w", justify="left").grid(
                row=1, column=0, sticky="ew", padx=12, pady=(0, 6)
            )
            ctk.CTkButton(card, text=f"Open {title}  →", width=160, command=lambda t=target: self._go(t)).grid(
                row=2, column=0, sticky="w", padx=12, pady=(0, 10)
            )
            row += 1

        footer = ctk.CTkLabel(
            self,
            text="Colourblind-safe colour schemes are available under Settings. No information "
            "in the diagrams or the interface is conveyed by colour alone.",
            anchor="w",
        )
        footer.grid(row=row, column=0, sticky="ew", padx=12, pady=(8, 12))

    def _go(self, page_name: str) -> None:
        """
        Navigate to the given page.

        :param page_name: the page class name to show.
        """
        show = getattr(self._app, "show_frame", None)
        if show is not None:
            show(page_name)
