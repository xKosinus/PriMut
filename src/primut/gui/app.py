"""
Main PriMut application window.

A customtkinter application with a left navigation sidebar, a stacked page
container, a bottom status bar, and a SQLModel-backed databank shared across
pages. Colour schemes are applied at runtime and persisted in the config.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import customtkinter as ctk
from sqlalchemy.engine import Engine

from primut.core.config import ConfigManager
from primut.gui.theme import (
    ColorScheme,
    apply_palette,
    get_palette,
    scheme_display_name,
)
from primut.gui.widgets import StatusBar
from primut.io import databank_io
from primut.io.db import get_engine


class MutagenesisApp(ctk.CTk):
    """The main PriMut application window."""

    #: (display name, page class name) for the sidebar navigation.
    NAVIGATION: tuple[tuple[str, str], ...] = (
        ("Home", "SelectionPage"),
        ("User Input", "InputPage"),
        ("Variant Databank", "DatabankPage"),
        ("Wildtype Protein", "WtProteinPage"),
        ("Variant Proteins", "VariantProteinPage"),
        ("Protocol Results", "ProtocolPage"),
        ("Primer", "PrimerPage"),
        ("Mutation Extractor", "MutationExtractorPage"),
        ("Mutation Eraser", "MutationFailurePage"),
        ("SLiCE Designer", "SlicePage"),
        ("Settings", "SettingsPage"),
    )

    def __init__(self) -> None:
        """Create and build the application window."""
        super().__init__()
        self.title("PriMut — Site-Directed Mutagenesis Planner")
        self.geometry("1100x720")
        self.minsize(900, 600)

        self.config_manager = ConfigManager()
        self.engine: Engine = get_engine()
        self.undo_stack: list[Any] = []
        self.modified_variants: set[str] = set()
        self.repair_variants: set[str] = set()
        self.output_dir = ctk.StringVar(self, value=self.config_manager.get_config().output_dir)

        config = self.config_manager.get_config()
        scheme_name = config.color_scheme or ColorScheme.DARK.value
        self.color_scheme: ColorScheme = ColorScheme(scheme_name)
        self.palette = get_palette(self.color_scheme)
        apply_palette(self.color_scheme)
        self.configure(fg_color=self.palette.bg)

        self._build_layout()
        self._show_initial_page()

    def _build_layout(self) -> None:
        """Build the sidebar, page container, and status bar."""
        self.grid_columnconfigure(1, weight=1)
        self.grid_rowconfigure(0, weight=1)

        # Sidebar
        self._sidebar = ctk.CTkFrame(self, fg_color=self.palette.bg_secondary, width=200)
        self._sidebar.grid(row=0, column=0, sticky="nsw")
        self._sidebar.grid_propagate(False)
        title = ctk.CTkLabel(
            self._sidebar, text="PriMut", font=ctk.CTkFont(size=20, weight="bold"), text_color=self.palette.fg
        )
        title.pack(pady=(14, 4))
        subtitle = ctk.CTkLabel(
            self._sidebar, text="SDM Planner", font=ctk.CTkFont(size=11), text_color=self.palette.fg_secondary
        )
        subtitle.pack(pady=(0, 16))

        self._nav_buttons: dict[str, ctk.CTkButton] = {}
        for label, page_name in self.NAVIGATION:
            button = ctk.CTkButton(
                self._sidebar,
                text=label,
                anchor="w",
                fg_color="transparent",
                hover_color=self.palette.accent,
                text_color=self.palette.fg,
                command=lambda name=page_name: self.show_frame(name),
            )
            button.pack(fill="x", padx=10, pady=2)
            self._nav_buttons[page_name] = button

        # Page container
        self._container = ctk.CTkFrame(self, fg_color="transparent")
        self._container.grid(row=0, column=1, sticky="nsew")
        self._container.grid_columnconfigure(0, weight=1)
        self._container.grid_rowconfigure(0, weight=1)

        # Status bar
        self._status_bar = StatusBar(self, self.palette)
        self._status_bar.grid(row=1, column=0, columnspan=2, sticky="ew")

    def _show_initial_page(self) -> None:
        """Show the selection (home) page on startup."""
        self.show_frame("SelectionPage")

    def show_frame(self, page_class_name: str) -> None:
        """
        Show the given page by its class name.

        :param page_class_name: the page class name (e.g. ``"InputPage"``).
        """
        page = self._get_or_create_page(page_class_name)
        page.tkraise()
        for name, button in self._nav_buttons.items():
            if name == page_class_name:
                button.configure(fg_color=self.palette.accent)
            else:
                button.configure(fg_color="transparent")
        self._status_bar.set(f"{page_class_name}")

    def _get_or_create_page(self, page_class_name: str) -> ctk.CTkFrame:
        """Lazily create and cache a page widget."""
        if not hasattr(self, "_pages"):
            self._pages: dict[str, ctk.CTkFrame] = {}
        if page_class_name in self._pages:
            return self._pages[page_class_name]
        page = self._instantiate_page(page_class_name)
        page.grid(row=0, column=0, sticky="nsew", padx=8, pady=8)
        self._pages[page_class_name] = page
        return page

    def _instantiate_page(self, page_class_name: str) -> ctk.CTkFrame:
        """Import and instantiate a page class."""
        import importlib

        module = importlib.import_module("primut.gui.pages")
        page_class = getattr(module, page_class_name)
        return page_class(self._container, self)

    # ------------------------------------------------------------------
    # Databank access (shared SQLModel engine)
    # ------------------------------------------------------------------

    def get_databank(self) -> dict[str, str]:
        """Return the current databank as a label → mutations mapping."""
        return databank_io.load_databank(self.engine)

    def save_databank(self, databank: dict[str, str]) -> None:
        """
        Persist a databank mapping to the SQLModel database.

        :param databank: the label → mutations mapping to save.
        """
        databank_io.delete_variants(self.engine, list(self.get_databank()))
        for label, mutations in databank.items():
            databank_io.add_variant(self.engine, label, mutations)

    # ------------------------------------------------------------------
    # Variant highlighting (border style + badge, not colour alone)
    # ------------------------------------------------------------------

    def mark_variants_modified(self, updated_ids: set[str], new_repair_ids: set[str]) -> None:
        """
        Record modified and repair variant ids for highlighting.

        :param updated_ids: the set of modified variant labels.
        :param new_repair_ids: the set of repair variant labels.
        """
        self.modified_variants |= updated_ids
        self.repair_variants |= new_repair_ids

    def is_variant_modified(self, variant_id: str) -> bool:
        """
        Return whether a variant is modified.

        :param variant_id: the variant label.
        :return: whether the variant is in the modified set.
        """
        return variant_id in self.modified_variants

    def is_variant_repair(self, variant_id: str) -> bool:
        """
        Return whether a variant is a repair variant.

        :param variant_id: the variant label.
        :return: whether the variant is in the repair set.
        """
        return variant_id in self.repair_variants

    # ------------------------------------------------------------------
    # Colour scheme
    # ------------------------------------------------------------------

    def apply_color_scheme(self, scheme: ColorScheme) -> None:
        """
        Apply a colour scheme at runtime and persist it.

        :param scheme: the colour scheme to apply.
        """
        self.color_scheme = scheme
        self.palette = get_palette(scheme)
        apply_palette(scheme)
        self.configure(fg_color=self.palette.bg)
        # Persist to the config.
        config = self.config_manager.get_config()
        config.color_scheme = scheme.value
        self.config_manager.save_config(config)

    def get_scheme_display_name(self) -> str:
        """Return the display name of the current scheme."""
        return scheme_display_name(self.color_scheme)

    # ------------------------------------------------------------------
    # Background task execution
    # ------------------------------------------------------------------

    def _run_in_background(
        self,
        func: Callable[..., Any],
        on_done: Callable[[Any], None],
        on_error: Callable[[Exception], None],
        *args: Any,
        **kwargs: Any,
    ) -> None:
        """
        Run ``func`` in a background thread, updating the status bar.

        :param func: the callable to run.
        :param on_done: callback receiving the result.
        :param on_error: callback receiving the exception.
        :param args: positional arguments for ``func``.
        :param kwargs: keyword arguments for ``func``.
        """
        from primut.gui.widgets import run_in_background

        self._status_bar.set("Working…")
        self.update_idletasks()
        run_in_background(self, func, on_done, on_error, *args, **kwargs)

    def _on_task_done(self, result: Any) -> None:
        """Handle a successful background task."""
        self._status_bar.set("Done")

    def _on_task_error(self, error: Exception) -> None:
        """Handle a failed background task."""
        self._status_bar.set(f"Error: {error}")
