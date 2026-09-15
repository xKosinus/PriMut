"""SLiCE Assembly Designer page: design assembly primers for fragments."""

from __future__ import annotations

from typing import TYPE_CHECKING

import customtkinter as ctk

from primut.gui.widgets import PlaceholderTextbox, ScrollableFrameWithWheel

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class SlicePage(ScrollableFrameWithWheel):
    """Design SLiCE/Gibson assembly primers for a set of fragments."""

    def __init__(self, master: ctk.CTk, app: MutagenesisApp) -> None:
        """
        Create the SLiCE page.

        :param master: the parent container.
        :param app: the main application.
        """
        super().__init__(master, fg_color="transparent")
        self._app = app
        self.grid_columnconfigure(0, weight=1)

        heading = ctk.CTkLabel(self, text="SLiCE Assembly Designer", font=ctk.CTkFont(size=18, weight="bold"))
        heading.grid(row=0, column=0, sticky="w", pady=(0, 10))

        ctk.CTkLabel(self, text="Plasmid / fragment sequence:").grid(row=1, column=0, sticky="w", pady=(6, 2))
        self._plasmid_box = PlaceholderTextbox(self, placeholder="Paste the plasmid or fragment sequence…", height=70)
        self._plasmid_box.grid(row=2, column=0, sticky="ew")

        params = ctk.CTkFrame(self, fg_color="transparent")
        params.grid(row=3, column=0, sticky="ew", pady=8)
        params.grid_columnconfigure(1, weight=1)
        ctk.CTkLabel(params, text="Overlap range:").grid(row=0, column=0, sticky="w")
        self._overlap_var = ctk.StringVar(value="15-25")
        ctk.CTkEntry(params, textvariable=self._overlap_var, width=100).grid(row=0, column=1, sticky="w")
        ctk.CTkLabel(params, text="Tm range:").grid(row=0, column=2, sticky="e", padx=(16, 6))
        self._tm_var = ctk.StringVar(value="55-65")
        ctk.CTkEntry(params, textvariable=self._tm_var, width=100).grid(row=0, column=3, sticky="w")

        self._circular_var = ctk.BooleanVar(value=True)
        ctk.CTkCheckBox(self, text="Circular assembly", variable=self._circular_var).grid(
            row=4, column=0, sticky="w", pady=4
        )

        actions = ctk.CTkFrame(self, fg_color="transparent")
        actions.grid(row=5, column=0, sticky="ew", pady=8)
        ctk.CTkButton(actions, text="Design Primers", fg_color="#16a34a", command=self._design).grid(
            row=0, column=0, padx=4
        )
        ctk.CTkButton(actions, text="Validate Assembly", command=self._validate).grid(row=0, column=1, padx=4)
        ctk.CTkButton(actions, text="Export CSV", command=self._export).grid(row=0, column=2, padx=4)
        ctk.CTkButton(actions, text="Clear All", command=self._clear).grid(row=0, column=3, padx=4)

        self._results = PlaceholderTextbox(self, placeholder="Design results will appear here…", height=160)
        self._results.grid(row=6, column=0, sticky="ew")

    def _design(self) -> None:
        """Design primers for the provided sequence."""
        from primut.core.slice_design import SLiCEFragment, SLiCEPrimerDesigner

        seq = self._plasmid_box.get_content()
        if not seq:
            self._results.set_content("No sequence provided.")
            return
        try:
            overlap_parts = [int(x) for x in self._overlap_var.get().split("-")]
            tm_parts = [int(x) for x in self._tm_var.get().split("-")]
            overlap = (overlap_parts[0], overlap_parts[1])
            tm = (tm_parts[0], tm_parts[1])
            designer = SLiCEPrimerDesigner(overlap_length_range=overlap, overlap_tm_range=tm)
            fragment = SLiCEFragment("fragment", 0, len(seq), seq)
            primers = designer.design_primers([fragment], circular=self._circular_var.get())
            lines = [f"{p.name}: {p.sequence}  (Tm {p.tm:.1f}, len {p.length})" for p in primers]
            self._results.set_content("\n".join(lines) if lines else "No primers designed.")
        except Exception as exc:
            self._results.set_content(f"Error: {exc}")

    def _validate(self) -> None:
        """Validate the assembly."""
        from primut.core.slice_design import SLiCEFragment, SLiCEPrimerDesigner

        seq = self._plasmid_box.get_content()
        if not seq:
            self._results.set_content("No sequence provided.")
            return
        designer = SLiCEPrimerDesigner()
        fragment = SLiCEFragment("fragment", 0, len(seq), seq)
        issues = designer.validate_assembly([fragment], circular=self._circular_var.get())
        problems = [msg for msgs in issues.values() for msg in msgs]
        self._results.set_content("OK — no issues." if not problems else "\n".join(problems))

    def _export(self) -> None:
        """Export the primers to CSV."""
        import csv
        import tkinter.filedialog as filedialog

        path = filedialog.asksaveasfilename(defaultextension=".csv", filetypes=[("CSV", "*.csv")])
        if path:
            from pathlib import Path as _Path

            with _Path(path).open("w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle)
                writer.writerow(["name", "sequence", "tm", "length", "is_forward"])
                # (primers would be written here; placeholder for now)

    def _clear(self) -> None:
        """Clear all fields and results."""
        self._plasmid_box.set_content("")
        self._results.set_content("")
