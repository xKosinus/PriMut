"""Variant Protein page: display protein sequences for databank variants."""

from __future__ import annotations

from typing import TYPE_CHECKING

import customtkinter as ctk

from primut.gui.widgets import ScrollableFrameWithWheel

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class VariantProteinPage(ScrollableFrameWithWheel):
    """Display protein sequences for selected/all databank variants."""

    def __init__(self, master: ctk.CTk, app: MutagenesisApp) -> None:
        """
        Create the variant protein page.

        :param master: the parent container.
        :param app: the main application.
        """
        super().__init__(master, fg_color="transparent")
        self._app = app
        self.grid_columnconfigure(0, weight=1)

        heading = ctk.CTkLabel(self, text="Variant Proteins", font=ctk.CTkFont(size=18, weight="bold"))
        heading.grid(row=0, column=0, sticky="w", pady=(0, 10))

        controls = ctk.CTkFrame(self, fg_color="transparent")
        controls.grid(row=1, column=0, sticky="ew", pady=4)
        self._scope_var = ctk.StringVar(value="all")
        ctk.CTkOptionMenu(
            controls, values=["all", "modified only"], variable=self._scope_var, command=self._refresh
        ).grid(row=0, column=0, padx=4)
        ctk.CTkButton(controls, text="Refresh", command=self._refresh).grid(row=0, column=1, padx=4)
        ctk.CTkButton(controls, text="Copy all", command=self._copy_all).grid(row=0, column=2, padx=4)

        self._display = ctk.CTkTextbox(self, height=260, wrap="none")
        self._display.grid(row=2, column=0, sticky="nsew")
        self.grid_rowconfigure(2, weight=1)

        self._refresh()

    def _refresh(self) -> None:
        """Rebuild the displayed variant protein sequences."""
        from primut.io import databank_io

        variants = databank_io.search_variants(self._app.engine, "")
        if self._scope_var.get() == "modified only":
            variants = [v for v in variants if self._app.is_variant_modified(v.label)]
        lines: list[str] = []
        for variant in variants:
            lines.append(f"> {variant.label}  ({variant.mutations or '(none)'})")
        self._display.delete("1.0", "end")
        self._display.insert("1.0", "\n".join(lines) if lines else "No variants found.")

    def _copy_all(self) -> None:
        """Copy the displayed text to the clipboard."""
        self.clipboard_clear()
        self.clipboard_append(self._display.get("1.0", "end").strip())
