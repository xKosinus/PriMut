"""Variant Databank page: browse, search, edit, and manage saved variants."""

from __future__ import annotations

from typing import TYPE_CHECKING

import customtkinter as ctk

from primut.gui.widgets import ScrollableFrameWithWheel, VariantBadge

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class DatabankPage(ScrollableFrameWithWheel):
    """List, search, filter, and manage the variant databank."""

    def __init__(self, master: ctk.CTk, app: MutagenesisApp) -> None:
        """
        Create the databank page.

        :param master: the parent container.
        :param app: the main application.
        """
        super().__init__(master, fg_color="transparent")
        self._app = app
        self.grid_columnconfigure(0, weight=1)

        heading = ctk.CTkLabel(self, text="Variant Databank", font=ctk.CTkFont(size=18, weight="bold"))
        heading.grid(row=0, column=0, sticky="w", pady=(0, 10))

        # Search / filter
        search = ctk.CTkFrame(self, fg_color="transparent")
        search.grid(row=1, column=0, sticky="ew", pady=4)
        search.grid_columnconfigure(0, weight=1)
        self._search_var = ctk.StringVar(value="")
        ctk.CTkEntry(search, placeholder_text="Search label…", textvariable=self._search_var).grid(
            row=0, column=0, sticky="ew", padx=4
        )
        ctk.CTkButton(search, text="Search", width=90, command=self._refresh).grid(row=0, column=1, padx=4)
        self._count_var = ctk.IntVar(value=-1)
        ctk.CTkOptionMenu(search, values=["all", "1", "2", "3+"], variable=self._count_var, width=70).grid(
            row=0, column=2, padx=4
        )

        # Actions
        actions = ctk.CTkFrame(self, fg_color="transparent")
        actions.grid(row=2, column=0, sticky="ew", pady=4)
        for index, (text, command) in enumerate(
            [
                ("Select All", self._select_all),
                ("Deselect All", self._deselect_all),
                ("Delete Selection", self._delete_selection),
                ("Undo Delete", self._undo_delete),
                ("Print Labels", self._print_labels),
                ("Refresh", self._refresh),
                ("Add Variants", self._add_variants),
                ("Edit Variants", self._edit_variants),
            ]
        ):
            ctk.CTkButton(actions, text=text, width=120, command=command).grid(
                row=index // 4, column=index % 4, padx=4, pady=2
            )

        # Variant list
        self._list_frame = ctk.CTkFrame(self, fg_color="transparent")
        self._list_frame.grid(row=3, column=0, sticky="nsew")
        self.grid_rowconfigure(3, weight=1)
        self._rows: list[ctk.CTkFrame] = []
        self._selection: dict[str, bool] = {}

        self._refresh()

    def _refresh(self) -> None:
        """Re-query the databank and rebuild the list."""
        for row in self._rows:
            row.destroy()
        self._rows = []
        self._selection = {}
        query = self._search_var.get().strip()
        from primut.io import databank_io

        variants = databank_io.search_variants(self._app.engine, query)
        for variant in variants:
            row = ctk.CTkFrame(self._list_frame, fg_color="transparent")
            row.grid_columnconfigure(1, weight=1)
            checked = ctk.BooleanVar(value=False)
            ctk.CTkCheckBox(
                row, text="", variable=checked, command=lambda v=variant.label, c=checked: self._toggle(v, c.get())
            ).grid(row=0, column=0, padx=4)
            ctk.CTkLabel(row, text=variant.label, anchor="w").grid(row=0, column=1, sticky="w", padx=4)
            ctk.CTkLabel(row, text=variant.mutations or "(none)", anchor="w").grid(row=0, column=2, sticky="w", padx=4)
            badge = VariantBadge(row, self._app.palette)
            if self._app.is_variant_repair(variant.label):
                badge.set_kind("repair")
            elif self._app.is_variant_modified(variant.label):
                badge.set_kind("modified")
            badge.grid(row=0, column=3, padx=4)
            self._list_frame.grid_rowconfigure(len(self._rows), weight=1)
            row.grid(row=len(self._rows), column=0, sticky="ew", pady=1)
            self._rows.append(row)

    def _toggle(self, label: str, checked: bool) -> None:
        """Update the selection state for a variant."""
        self._selection[label] = checked

    def _selected_labels(self) -> list[str]:
        """Return the currently selected variant labels."""
        return [label for label, selected in self._selection.items() if selected]

    def _select_all(self) -> None:
        """Select all listed variants."""
        from primut.io import databank_io

        for variant in databank_io.search_variants(self._app.engine, self._search_var.get().strip()):
            self._selection[variant.label] = True
        self._refresh()

    def _deselect_all(self) -> None:
        """Deselect all listed variants."""
        self._selection = {}
        self._refresh()

    def _delete_selection(self) -> None:
        """Delete the selected variants (with an undo snapshot)."""
        labels = self._selected_labels()
        if not labels:
            return
        from primut.io import databank_io

        self._app.undo_stack.append(databank_io.load_databank(self._app.engine))
        databank_io.delete_variants(self._app.engine, labels)
        self._refresh()

    def _undo_delete(self) -> None:
        """Restore the last deleted databank snapshot."""
        if self._app.undo_stack:
            from primut.io import databank_io

            state = self._app.undo_stack.pop()
            databank_io.apply_undo(self._app.engine)
            for label, mutations in state.items():
                if not databank_io.get_variant(self._app.engine, label):
                    databank_io.add_variant(self._app.engine, label, mutations)
            self._refresh()

    def _print_labels(self) -> None:
        """Generate a Herma 10900 barcode-label PDF for the selection."""
        from primut.labels import LabelPrintingSystem

        labels = self._selected_labels()
        if not labels:
            return
        LabelPrintingSystem().generate_labels_pdf(labels, 1, 1, "labels.pdf")

    def _add_variants(self) -> None:
        """Open the add-variants dialog."""
        from primut.gui.dialogs import AddVariantsDialog

        AddVariantsDialog(self, self._app, self._refresh)

    def _edit_variants(self) -> None:
        """Open the variant editor dialog for the first selected variant."""
        labels = self._selected_labels()
        if not labels:
            return
        from primut.gui.dialogs import VariantEditorDialog

        VariantEditorDialog(self, self._app, labels[0], self._refresh)
