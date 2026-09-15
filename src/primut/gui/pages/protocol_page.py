"""Protocol Results page: display the planned mutagenesis protocol."""

from __future__ import annotations

from typing import TYPE_CHECKING

import customtkinter as ctk

from primut.gui.widgets import ScrollableFrameWithWheel

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class ProtocolPage(ScrollableFrameWithWheel):
    """Display the step-by-step protocol from the last run."""

    def __init__(self, master: ctk.CTk, app: MutagenesisApp) -> None:
        """
        Create the protocol page.

        :param master: the parent container.
        :param app: the main application.
        """
        super().__init__(master, fg_color="transparent")
        self._app = app
        self.grid_columnconfigure(0, weight=1)

        heading = ctk.CTkLabel(self, text="Protocol Results", font=ctk.CTkFont(size=18, weight="bold"))
        heading.grid(row=0, column=0, sticky="w", pady=(0, 10))

        controls = ctk.CTkFrame(self, fg_color="transparent")
        controls.grid(row=1, column=0, sticky="ew", pady=4)
        ctk.CTkButton(controls, text="Load from JSON", command=self._load_json).grid(row=0, column=0, padx=4)
        ctk.CTkButton(controls, text="Refresh", command=self._refresh).grid(row=0, column=1, padx=4)
        ctk.CTkButton(controls, text="Open HTML", command=self._open_html).grid(row=0, column=2, padx=4)

        self._display = ctk.CTkTextbox(self, height=300, wrap="word")
        self._display.grid(row=2, column=0, sticky="nsew")
        self.grid_rowconfigure(2, weight=1)

        self._refresh()

    def _load_json(self) -> None:
        """Load a protocol from a JSON file."""
        import tkinter.filedialog as filedialog

        from primut.protocol_model import from_dict

        path = filedialog.askopenfilename(filetypes=[("JSON", "*.json")])
        if path:
            import json
            from pathlib import Path as _Path

            data = json.loads(_Path(path).read_text(encoding="utf-8"))
            self._protocol = from_dict(data)
            self._render()

    def _open_html(self) -> None:
        """Open the last exported HTML protocol in the default browser."""
        import webbrowser
        from pathlib import Path

        html_path = Path(self._app.output_dir.get() or ".") / "mutagenesis_protocol.html"
        if html_path.exists():
            webbrowser.open(f"file://{html_path}")

    def _refresh(self) -> None:
        """Render the current protocol (or a placeholder)."""
        protocol = getattr(self, "_protocol", None)
        if protocol is None:
            self._display.delete("1.0", "end")
            self._display.insert("1.0", "Run the workflow on the User Input page to generate a protocol.")
            return
        self._render()

    def _render(self) -> None:
        """Render the protocol as text."""
        from primut.protocol_model import Protocol

        protocol: Protocol = self._protocol
        lines: list[str] = [protocol.title, "=" * len(protocol.title), ""]
        if protocol.existing_variants:
            lines.append("Pre-existing variants:")
            for ev in protocol.existing_variants:
                lines.append(f"  {ev.existing_label}  →  {ev.target_mutations}")
            lines.append("")
        for rnd in sorted(protocol.rounds, key=lambda r: r.round_number):
            lines.append(f"Round {rnd.round_number} ({rnd.round_number} mutation(s))")
            for step in rnd.steps:
                lines.append(f"  {step.new_variant}  ←  {step.parent_variant}  +  {', '.join(step.mutations_added)}")
            lines.append("")
        if protocol.final_variants:
            lines.append("Final variants:")
            for variant in sorted(protocol.final_variants, key=lambda v: v.label):
                lines.append(f"  {variant.label}  →  {variant.mutations_str()}")
        self._display.delete("1.0", "end")
        self._display.insert("1.0", "\n".join(lines))
