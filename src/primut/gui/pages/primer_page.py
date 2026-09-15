"""Primer List page: display designed primer sets with GC-status indicators."""

from __future__ import annotations

from typing import TYPE_CHECKING

import customtkinter as ctk

from primut.gui.widgets import ScrollableFrameWithWheel

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class PrimerPage(ScrollableFrameWithWheel):
    """List the designed primer sets with GC-content status."""

    def __init__(self, master: ctk.CTk, app: MutagenesisApp) -> None:
        """
        Create the primer page.

        :param master: the parent container.
        :param app: the main application.
        """
        super().__init__(master, fg_color="transparent")
        self._app = app
        self.grid_columnconfigure(0, weight=1)

        heading = ctk.CTkLabel(self, text="Primer List", font=ctk.CTkFont(size=18, weight="bold"))
        heading.grid(row=0, column=0, sticky="w", pady=(0, 10))

        controls = ctk.CTkFrame(self, fg_color="transparent")
        controls.grid(row=1, column=0, sticky="ew", pady=4)
        ctk.CTkButton(controls, text="Refresh", command=self._refresh).grid(row=0, column=0, padx=4)
        ctk.CTkButton(controls, text="Copy Selection", command=self._copy).grid(row=0, column=1, padx=4)
        ctk.CTkButton(controls, text="Save Changes", command=self._save).grid(row=0, column=2, padx=4)

        self._list = ctk.CTkTextbox(self, height=320, wrap="none")
        self._list.grid(row=2, column=0, sticky="nsew")
        self.grid_rowconfigure(2, weight=1)

        self._refresh()

    def _refresh(self) -> None:
        """Rebuild the primer list from the last design (or placeholder)."""
        from pathlib import Path

        from primut.io.primer_io import PRIMER_JSON_FILENAME

        primer_path = Path(self._app.output_dir.get() or ".") / PRIMER_JSON_FILENAME
        if not primer_path.exists():
            self._list.delete("1.0", "end")
            self._list.insert("1.0", "No primer sets yet. Run the workflow on the User Input page.")
            return
        from primut.io.primer_io import primer_sets_from_json

        primer_sets = primer_sets_from_json(primer_path)
        lines = [
            f"{'Set':20} {'Fwd Tm':>7} {'Rev Tm':>7} {'ΔTm':>6}  Fwd GC  Rev GC",
            "-" * 70,
        ]
        for ps in primer_sets:
            lines.append(
                f"{ps.set_id:20} {ps.forward_tm:7.1f} {ps.reverse_tm:7.1f} {ps.tm_difference:6.2f}  "
                f"{ps.forward_gc_content:5.1f}  {ps.reverse_gc_content:5.1f}"
            )
            lines.append(f"{'':20} Fwd: {ps.forward_primer}")
            lines.append(f"{'':20} Rev: {ps.reverse_primer}")
        self._list.delete("1.0", "end")
        self._list.insert("1.0", "\n".join(lines))

    def _copy(self) -> None:
        """Copy the displayed text to the clipboard."""
        self.clipboard_clear()
        self.clipboard_append(self._list.get("1.0", "end").strip())

    def _save(self) -> None:
        """No-op placeholder for saving primer edits."""
        pass
