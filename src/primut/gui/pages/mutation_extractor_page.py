"""Mutation Extractor page: extract mutations from a FASTA variant alignment."""

from __future__ import annotations

import tkinter.filedialog as filedialog
from typing import TYPE_CHECKING

import customtkinter as ctk

from primut.gui.widgets import PlaceholderTextbox, ScrollableFrameWithWheel

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class MutationExtractorPage(ScrollableFrameWithWheel):
    """Align a variant protein against the reference and extract mutations."""

    def __init__(self, master: ctk.CTk, app: MutagenesisApp) -> None:
        """
        Create the mutation extractor page.

        :param master: the parent container.
        :param app: the main application.
        """
        super().__init__(master, fg_color="transparent")
        self._app = app
        self.grid_columnconfigure(0, weight=1)

        heading = ctk.CTkLabel(self, text="Mutation Extractor", font=ctk.CTkFont(size=18, weight="bold"))
        heading.grid(row=0, column=0, sticky="w", pady=(0, 10))

        controls = ctk.CTkFrame(self, fg_color="transparent")
        controls.grid(row=1, column=0, sticky="ew", pady=4)
        controls.grid_columnconfigure(1, weight=1)
        ctk.CTkLabel(controls, text="Reference:").grid(row=0, column=0, sticky="w")
        self._ref_var = ctk.StringVar(value="")
        ctk.CTkEntry(controls, textvariable=self._ref_var, placeholder_text="WT protein or FASTA").grid(
            row=0, column=1, sticky="ew", padx=4
        )
        ctk.CTkButton(controls, text="Choose FASTA", command=self._choose_fasta).grid(row=0, column=2, padx=4)

        ctk.CTkLabel(self, text="Variant FASTA:").grid(row=2, column=0, sticky="w", pady=(8, 2))
        self._fasta_var = ctk.StringVar(value="")
        ctk.CTkEntry(self, textvariable=self._fasta_var, placeholder_text="Path to variant FASTA").grid(
            row=3, column=0, sticky="ew"
        )

        ctk.CTkButton(self, text="Extract Mutations", command=self._extract, fg_color="#16a34a").grid(
            row=4, column=0, sticky="w", pady=10
        )

        self._preview = PlaceholderTextbox(self, placeholder="Extracted mutations will appear here…", height=120)
        self._preview.grid(row=5, column=0, sticky="ew")

    def _choose_fasta(self) -> None:
        """Choose a variant FASTA file."""
        path = filedialog.askopenfilename(filetypes=[("FASTA", "*.fasta *.fa")])
        if path:
            self._fasta_var.set(path)

    def _extract(self) -> None:
        """Align the variant against the reference and show the mutations."""
        from primut.core.alignment import find_mutations_from_alignment
        from primut.io.fasta import read_fasta_first

        ref = self._ref_var.get().strip()
        fasta_path = self._fasta_var.get().strip()
        if not ref or not fasta_path:
            self._preview.set_content("Provide both a reference and a variant FASTA.")
            return
        try:
            _header, variant_seq = read_fasta_first(fasta_path)
            mutations, identity, _n = find_mutations_from_alignment(ref, variant_seq)
            self._preview.set_content(
                f"Identity: {identity * 100:.1f}%\nMutations:\n"
                + (", ".join(mutations) if mutations else "(none detected)")
            )
        except Exception as exc:
            self._preview.set_content(f"Error: {exc}")
