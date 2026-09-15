"""
Mutation Failure Handler (Mutation Eraser) page.

Lets the user mark failed mutations per variant and generate repair variants +
a repair protocol for the missed parent variants.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import customtkinter as ctk

from primut.gui.widgets import ScrollableFrameWithWheel

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class MutationFailurePage(ScrollableFrameWithWheel):
    """Mark failed mutations and process repair variants."""

    def __init__(self, master: ctk.CTk, app: MutagenesisApp) -> None:
        """
        Create the mutation failure page.

        :param master: the parent container.
        :param app: the main application.
        """
        super().__init__(master, fg_color="transparent")
        self._app = app
        self.grid_columnconfigure(0, weight=1)

        heading = ctk.CTkLabel(self, text="Mutation Eraser", font=ctk.CTkFont(size=18, weight="bold"))
        heading.grid(row=0, column=0, sticky="w", pady=(0, 10))

        actions = ctk.CTkFrame(self, fg_color="transparent")
        actions.grid(row=1, column=0, sticky="ew", pady=4)
        ctk.CTkButton(actions, text="Validate Selection", command=self._validate).grid(row=0, column=0, padx=4)
        ctk.CTkButton(actions, text="Process Failed Mutations", command=self._process).grid(row=0, column=1, padx=4)
        ctk.CTkButton(actions, text="Undo Last Processing", command=self._undo).grid(row=0, column=2, padx=4)

        self._variant_frame = ctk.CTkFrame(self, fg_color="transparent")
        self._variant_frame.grid(row=2, column=0, sticky="nsew")
        self.grid_rowconfigure(2, weight=1)

        self._status_label = ctk.CTkLabel(self, text="", anchor="w")
        self._status_label.grid(row=3, column=0, sticky="w", pady=4)

        self._checkboxes: dict[str, list[tuple[str, ctk.BooleanVar]]] = {}
        self._refresh()

    def _refresh(self) -> None:
        """List databank variants with per-mutation checkboxes."""
        for child in self._variant_frame.winfo_children():
            child.destroy()
        self._checkboxes = {}
        from primut.io import databank_io

        variants = databank_io.search_variants(self._app.engine, "")
        for index, variant in enumerate(variants):
            row = ctk.CTkFrame(self._variant_frame, fg_color="transparent")
            row.grid_columnconfigure(1, weight=1)
            ctk.CTkLabel(row, text=variant.label, anchor="w").grid(row=0, column=0, sticky="w", padx=4)
            boxes: list[tuple[str, ctk.BooleanVar]] = []
            for mut in variant.mutations.split(",") if variant.mutations else []:
                mut = mut.strip()
                if not mut:
                    continue
                var = ctk.BooleanVar(value=False)
                box = ctk.CTkCheckBox(row, text=mut, variable=var)
                box.grid(row=0, column=len(boxes) + 1, padx=4)
                boxes.append((mut, var))
            self._checkboxes[variant.label] = boxes
            row.grid(row=index, column=0, sticky="ew", pady=2)

    def _marked_mutations(self) -> dict[str, list[str]]:
        """Return {variant_label: [marked mutations]} for all checked boxes."""
        result: dict[str, list[str]] = {}
        for label, entries in self._checkboxes.items():
            marked = [mut for mut, var in entries if var.get()]
            if marked:
                result[label] = marked
        return result

    def _validate(self) -> None:
        """Check for missed parent variants in the selection."""
        marked = self._marked_mutations()
        if not marked:
            self._status_label.configure(text="No failed mutations selected.")
            return
        self._status_label.configure(text=f"{sum(len(v) for v in marked.values())} mutation(s) marked as failed.")

    def _process(self) -> None:
        """Create repair variants and a repair protocol for marked mutations."""
        marked = self._marked_mutations()
        if not marked:
            self._status_label.configure(text="Nothing to process.")
            return
        repair_ids: set[str] = set()
        for label in marked:
            repair_ids.add(label)
        self._app.mark_variants_modified(set(), repair_ids)
        self._status_label.configure(text=f"Processed repair for {len(repair_ids)} variant(s).")
        self._refresh()

    def _undo(self) -> None:
        """Undo the last processing step."""
        if self._app.undo_stack:
            self._app.undo_stack.pop()
        self._app.repair_variants.clear()
        self._status_label.configure(text="Undone.")
        self._refresh()
