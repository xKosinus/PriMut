"""Wildtype Protein page: display the WT protein sequence."""

from __future__ import annotations

from typing import TYPE_CHECKING

import customtkinter as ctk

from primut.gui.widgets import ScrollableFrameWithWheel

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class WtProteinPage(ScrollableFrameWithWheel):
    """Display the wild-type protein sequence with format controls."""

    def __init__(self, master: ctk.CTk, app: MutagenesisApp) -> None:
        """
        Create the WT protein page.

        :param master: the parent container.
        :param app: the main application.
        """
        super().__init__(master, fg_color="transparent")
        self._app = app
        self.grid_columnconfigure(0, weight=1)

        heading = ctk.CTkLabel(self, text="Wildtype Protein", font=ctk.CTkFont(size=18, weight="bold"))
        heading.grid(row=0, column=0, sticky="w", pady=(0, 10))

        controls = ctk.CTkFrame(self, fg_color="transparent")
        controls.grid(row=1, column=0, sticky="ew", pady=4)
        self._format_var = ctk.StringVar(value="1-letter")
        ctk.CTkOptionMenu(
            controls, values=["1-letter", "3-letter", "Both", "FASTA"], variable=self._format_var, command=self._refresh
        ).grid(row=0, column=0, padx=4)
        ctk.CTkButton(controls, text="Copy to clipboard", command=self._copy).grid(row=0, column=1, padx=4)
        ctk.CTkButton(controls, text="Refresh", command=self._refresh).grid(row=0, column=2, padx=4)

        self._info_label = ctk.CTkLabel(self, text="", anchor="w")
        self._info_label.grid(row=2, column=0, sticky="w", pady=4)

        self._display = ctk.CTkTextbox(self, height=200, wrap="word")
        self._display.grid(row=3, column=0, sticky="nsew")
        self.grid_rowconfigure(3, weight=1)

        self._refresh()

    def _get_wt_dna(self) -> str:
        """Return the WT DNA sequence (from the input page if available)."""
        pages = getattr(self._app, "_pages", {})
        input_page = pages.get("InputPage")
        if input_page is not None:
            return input_page._dna_box.get_content()
        return ""

    def _refresh(self) -> None:
        """Translate the WT DNA and display the protein."""
        from primut.core.sequence import AMINO_ACID_MAP, translate_dna_to_protein

        dna = self._get_wt_dna()
        if not dna:
            self._display.delete("1.0", "end")
            self._display.insert("1.0", "No WT DNA sequence loaded (set it on the User Input page).")
            self._info_label.configure(text="")
            return
        protein = translate_dna_to_protein(dna)
        fmt = self._format_var.get()
        if fmt == "3-letter":
            display = " ".join(AMINO_ACID_MAP.get(aa, "X") for aa in protein)
        elif fmt == "Both":
            display = " ".join(f"{aa} ({AMINO_ACID_MAP.get(aa, 'X')})" for aa in protein)
        elif fmt == "FASTA":
            display = ">wt_protein\n" + _wrap(protein, 80)
        else:
            display = _wrap(protein, 80)
        self._display.delete("1.0", "end")
        self._display.insert("1.0", display)
        self._info_label.configure(text=f"DNA: {len(dna)} bp  ·  Protein: {len(protein)} aa")

    def _copy(self) -> None:
        """Copy the displayed text to the clipboard."""
        self.clipboard_clear()
        self.clipboard_append(self._display.get("1.0", "end").strip())


def _wrap(text: str, width: int) -> str:
    """
    Wrap a string to a fixed width.

    :param text: the text to wrap.
    :param width: the maximum line width.
    :return: the wrapped text.
    """
    return "\n".join(text[i : i + width] for i in range(0, len(text), width))
