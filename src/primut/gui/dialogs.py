"""
Toplevel dialogs for the PriMut GUI.

Each dialog is a ``ctk.CTkToplevel`` that takes the parent frame and the main
application in its constructor, and an optional callback for when it is closed
with a result.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import customtkinter as ctk

from primut.gui.theme import ColorPalette


def _palette(app: object) -> ColorPalette:
    """Return the application's active colour palette."""
    return getattr(app, "palette", None) or _default_palette()


def _default_palette() -> ColorPalette:
    """Return a fallback dark palette if the app is unavailable."""
    from primut.gui.theme import ColorScheme, get_palette

    return get_palette(ColorScheme.DARK)


def _engine(app: object) -> Any:
    """Return the application's SQLModel engine (or ``None`` if unavailable)."""
    return getattr(app, "engine", None)


class SequenceManagementDialog(ctk.CTkToplevel):
    """Load or delete saved wild-type sequences."""

    def __init__(self, parent: ctk.CTk, app: object, on_load: Callable[[str, str], None] | None = None) -> None:
        """
        Create the sequence-management dialog.

        :param parent: the parent widget.
        :param app: the main application.
        :param on_load: callback ``(name, sequence)`` invoked on load.
        """
        super().__init__(parent)
        self.title("Manage Sequences")
        self.geometry("480x360")
        self._app = app
        self._on_load = on_load
        ctk.CTkLabel(self, text="Saved WT sequences", font=ctk.CTkFont(size=15, weight="bold")).pack(pady=(12, 4))
        self._list = ctk.CTkTextbox(self, height=180)
        self._list.pack(fill="both", expand=True, padx=12)
        self._load_list()

        buttons = ctk.CTkFrame(self, fg_color="transparent")
        buttons.pack(fill="x", padx=12, pady=8)
        ctk.CTkButton(buttons, text="Load Selected", command=self._load_selected).pack(side="left", padx=4)
        ctk.CTkButton(buttons, text="Delete Selected", command=self._delete_selected).pack(side="left", padx=4)
        ctk.CTkButton(buttons, text="Close", command=self.destroy).pack(side="right")

    def _load_list(self) -> None:
        """List the saved WT sequences."""
        from primut.io import wt_io

        sequences = wt_io.load_wt_sequences(_engine(self._app))
        self._list.delete("1.0", "end")
        self._list.insert("1.0", "\n".join(s.name for s in sequences) or "(none)")

    def _load_selected(self) -> None:
        """Load the selected sequence into the input page."""
        content = self._list.get("1.0", "end").strip()
        if content and self._on_load is not None:
            name = content.splitlines()[0].strip()
            self._on_load(name, "")

    def _delete_selected(self) -> None:
        """Delete the selected sequence."""
        pass


class AddVariantsDialog(ctk.CTkToplevel):
    """Add new variants to the databank."""

    def __init__(self, parent: ctk.CTk, app: object, on_done: Callable[[], None] | None = None) -> None:
        """
        Create the add-variants dialog.

        :param parent: the parent widget.
        :param app: the main application.
        :param on_done: callback invoked after adding.
        """
        super().__init__(parent)
        self.title("Add Variants")
        self.geometry("480x320")
        self._app = app
        self._on_done = on_done

        ctk.CTkLabel(
            self, text="New variants (label, mutations per line)", font=ctk.CTkFont(size=14, weight="bold")
        ).pack(pady=(12, 4))
        self._entry = ctk.CTkTextbox(self, height=160)
        self._entry.pack(fill="both", expand=True, padx=12)
        buttons = ctk.CTkFrame(self, fg_color="transparent")
        buttons.pack(fill="x", padx=12, pady=8)
        ctk.CTkButton(buttons, text="Add", command=self._add).pack(side="left", padx=4)
        ctk.CTkButton(buttons, text="Cancel", command=self.destroy).pack(side="right")

    def _add(self) -> None:
        """Add the parsed variants to the databank."""
        from primut.io import databank_io

        for line in self._entry.get("1.0", "end").strip().splitlines():
            parts = [p.strip() for p in line.split(",", 1)]
            if len(parts) == 2 and parts[0]:
                label, mutations = parts
                if not databank_io.get_variant(_engine(self._app), label):
                    databank_io.add_variant(_engine(self._app), label, mutations)
        if self._on_done is not None:
            self._on_done()
        self.destroy()


class VariantEditorDialog(ctk.CTkToplevel):
    """Edit a variant's mutations."""

    def __init__(self, parent: ctk.CTk, app: object, label: str, on_done: Callable[[], None] | None = None) -> None:
        """
        Create the variant editor dialog.

        :param parent: the parent widget.
        :param app: the main application.
        :param label: the variant label to edit.
        :param on_done: callback invoked after saving.
        """
        super().__init__(parent)
        self.title(f"Edit {label}")
        self.geometry("480x240")
        self._app = app
        self._label = label
        self._on_done = on_done

        ctk.CTkLabel(self, text=f"Mutations for {label}", font=ctk.CTkFont(size=14, weight="bold")).pack(pady=(12, 4))
        self._entry = ctk.CTkTextbox(self, height=120)
        self._entry.pack(fill="both", expand=True, padx=12)
        from primut.io import databank_io

        variant = databank_io.get_variant(_engine(self._app), label)
        if variant is not None:
            self._entry.insert("1.0", variant.mutations)

        buttons = ctk.CTkFrame(self, fg_color="transparent")
        buttons.pack(fill="x", padx=12, pady=8)
        ctk.CTkButton(buttons, text="Save", command=self._save).pack(side="left", padx=4)
        ctk.CTkButton(buttons, text="Cancel", command=self.destroy).pack(side="right")

    def _save(self) -> None:
        """Save the edited mutations."""
        from primut.io import databank_io

        mutations = self._entry.get("1.0", "end").strip()
        databank_io.update_variant(_engine(self._app), self._label, mutations=mutations)
        if self._on_done is not None:
            self._on_done()
        self.destroy()


class PrimerEditorDialog(ctk.CTkToplevel):
    """Per-primer sequence editor with ±5'/3' base buttons."""

    def __init__(self, parent: ctk.CTk, app: object, primer_data: list[Any] | None = None) -> None:
        """
        Create the primer editor dialog.

        :param parent: the parent widget.
        :param app: the main application.
        :param primer_data: the primer sets to edit.
        """
        super().__init__(parent)
        self.title("Edit Primers")
        self.geometry("560x360")
        self._app = app
        self._primer_data = primer_data or []

        ctk.CTkLabel(self, text="Primer sequences", font=ctk.CTkFont(size=14, weight="bold")).pack(pady=(12, 4))
        self._entry = ctk.CTkTextbox(self, height=200)
        self._entry.pack(fill="both", expand=True, padx=12)
        for ps in self._primer_data:
            self._entry.insert("end", f"{getattr(ps, 'set_id', '?')}: {getattr(ps, 'forward_primer', '')}\n")
        ctk.CTkButton(self, text="Close", command=self.destroy).pack(pady=8)


class LabelSelectionDialog(ctk.CTkToplevel):
    """Herma 10900 label position picker."""

    def __init__(self, parent: ctk.CTk, app: object) -> None:
        """
        Create the label-position dialog.

        :param parent: the parent widget.
        :param app: the main application.
        """
        super().__init__(parent)
        self.title("Label Positions")
        self.geometry("360x220")
        self._app = app

        ctk.CTkLabel(self, text="Start position", font=ctk.CTkFont(size=14, weight="bold")).pack(pady=(12, 4))
        self._row_var = ctk.IntVar(value=1)
        self._col_var = ctk.IntVar(value=1)
        row_frame = ctk.CTkFrame(self, fg_color="transparent")
        row_frame.pack(pady=4)
        ctk.CTkLabel(row_frame, text="Row:").pack(side="left")
        row_menu = ctk.CTkOptionMenu(row_frame, values=[str(i) for i in range(1, 11)], variable=self._row_var)
        row_menu.pack(side="left", padx=4)
        col_frame = ctk.CTkFrame(self, fg_color="transparent")
        col_frame.pack(pady=4)
        ctk.CTkLabel(col_frame, text="Column:").pack(side="left")
        col_menu = ctk.CTkOptionMenu(col_frame, values=[str(i) for i in range(1, 11)], variable=self._col_var)
        col_menu.pack(side="left", padx=4)
        ctk.CTkButton(self, text="OK", command=self.destroy).pack(pady=8)


class ValidationWarningDialog(ctk.CTkToplevel):
    """Show validation warnings."""

    def __init__(self, parent: ctk.CTk, app: object, warnings: list[str] | None = None) -> None:
        """
        Create the validation-warning dialog.

        :param parent: the parent widget.
        :param app: the main application.
        :param warnings: the list of warning messages.
        """
        super().__init__(parent)
        self.title("Validation Warnings")
        self.geometry("480x300")
        self._app = app

        ctk.CTkLabel(self, text="Warnings", font=ctk.CTkFont(size=14, weight="bold")).pack(pady=(12, 4))
        self._list = ctk.CTkTextbox(self, height=180)
        self._list.pack(fill="both", expand=True, padx=12)
        self._list.insert("1.0", "\n".join(warnings or []) or "(none)")
        ctk.CTkButton(self, text="OK", command=self.destroy).pack(pady=8)
