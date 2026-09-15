"""User Input page: DNA sequence, mutations, and workflow parameters."""

from __future__ import annotations

import tkinter.filedialog as filedialog
from typing import TYPE_CHECKING

import customtkinter as ctk

from primut.gui.widgets import PlaceholderTextbox, ScrollableFrameWithWheel

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class InputPage(ScrollableFrameWithWheel):
    """Collect the WT DNA sequence, target mutations, and run the workflow."""

    def __init__(self, master: ctk.CTk, app: MutagenesisApp) -> None:
        """
        Create the input page.

        :param master: the parent container.
        :param app: the main application.
        """
        super().__init__(master, fg_color="transparent")
        self._app = app
        self.grid_columnconfigure(0, weight=1)

        heading = ctk.CTkLabel(self, text="User Input", font=ctk.CTkFont(size=18, weight="bold"))
        heading.grid(row=0, column=0, sticky="w", pady=(0, 10))

        # Output directory
        self._output_row = ctk.CTkFrame(self, fg_color="transparent")
        self._output_row.grid(row=1, column=0, sticky="ew", pady=4)
        self._output_row.grid_columnconfigure(1, weight=1)
        ctk.CTkLabel(self._output_row, text="Output dir:").grid(row=0, column=0, sticky="w")
        self._output_label = ctk.CTkLabel(self._output_row, text="", anchor="w")
        self._output_label.grid(row=0, column=1, sticky="ew", padx=6)
        ctk.CTkButton(self._output_row, text="Browse…", width=90, command=self._choose_output_dir).grid(row=0, column=2)

        # DNA sequence
        ctk.CTkLabel(self, text="WT DNA sequence (flanks + CDS + stop):").grid(
            row=2, column=0, sticky="w", pady=(10, 2)
        )
        self._dna_box = PlaceholderTextbox(self, placeholder="Paste the wild-type DNA sequence…", height=90)
        self._dna_box.grid(row=3, column=0, sticky="ew")

        # Sequence management
        self._seq_row = ctk.CTkFrame(self, fg_color="transparent")
        self._seq_row.grid(row=4, column=0, sticky="ew", pady=4)
        ctk.CTkButton(self._seq_row, text="Save Sequence", width=130, command=self._save_sequence).grid(
            row=0, column=0, padx=4
        )
        ctk.CTkButton(self._seq_row, text="Load / Manage", width=130, command=self._manage_sequences).grid(
            row=0, column=1, padx=4
        )
        ctk.CTkButton(self._seq_row, text="Undo Sequence", width=130, command=self._undo_sequence).grid(
            row=0, column=2, padx=4
        )

        # Mutations
        ctk.CTkLabel(self, text="Target mutations (one variant per line):").grid(
            row=5, column=0, sticky="w", pady=(10, 2)
        )
        self._mutations_box = PlaceholderTextbox(self, placeholder="e.g.\nN123G\nN123G, L58A\nL58A", height=90)
        self._mutations_box.grid(row=6, column=0, sticky="ew")

        # Parameters
        params = ctk.CTkFrame(self, fg_color="transparent")
        params.grid(row=7, column=0, sticky="ew", pady=8)
        params.grid_columnconfigure(1, weight=1)
        ctk.CTkLabel(params, text="Max muts/step:").grid(row=0, column=0, sticky="w")
        self._max_muts_var = ctk.StringVar(value="1")
        ctk.CTkOptionMenu(params, values=["1", "2"], variable=self._max_muts_var).grid(row=0, column=1, sticky="w")
        ctk.CTkLabel(params, text="Variant prefix:").grid(row=0, column=2, sticky="e", padx=(16, 6))
        self._prefix_var = ctk.StringVar(value="")
        ctk.CTkEntry(params, textvariable=self._prefix_var, width=180).grid(row=0, column=3, sticky="w")

        self._skip_databank_var = ctk.BooleanVar(value=False)
        ctk.CTkCheckBox(self, text="Skip databank (build from WT)", variable=self._skip_databank_var).grid(
            row=8, column=0, sticky="w", pady=4
        )

        # Actions
        self._action_row = ctk.CTkFrame(self, fg_color="transparent")
        self._action_row.grid(row=9, column=0, sticky="ew", pady=10)
        ctk.CTkButton(
            self._action_row, text="Run Complete Workflow", fg_color="#16a34a", command=self._run_workflow
        ).grid(row=0, column=0, padx=4)
        ctk.CTkButton(self._action_row, text="Undo Last Change", command=self._undo_last).grid(row=0, column=1, padx=4)

        self._status_label = ctk.CTkLabel(self, text="", anchor="w")
        self._status_label.grid(row=10, column=0, sticky="w", pady=(4, 10))

    def _choose_output_dir(self) -> None:
        """Open a directory chooser for the output directory."""
        path = filedialog.askdirectory(title="Choose output directory")
        if path:
            self._app.output_dir.set(path)
            self._output_label.configure(text=path)

    def _save_sequence(self) -> None:
        """Save the current DNA sequence to a FASTA file."""
        path = filedialog.asksaveasfilename(defaultextension=".fasta", filetypes=[("FASTA", "*.fasta")])
        if path and self._dna_box.get_content():
            from primut.io.fasta import write_fasta

            write_fasta([("wt", self._dna_box.get_content())], path)

    def _manage_sequences(self) -> None:
        """Open the sequence-management dialog."""
        from primut.gui.dialogs import SequenceManagementDialog

        SequenceManagementDialog(self, self._app, self._on_sequence_loaded)

    def _on_sequence_loaded(self, name: str, sequence: str) -> None:
        """Populate the DNA box with a loaded sequence."""
        self._dna_box.set_content(sequence)

    def _undo_sequence(self) -> None:
        """Undo the last DNA-sequence edit."""
        self._dna_box.set_content("")

    def _run_workflow(self) -> None:
        """Run the complete primer + protocol workflow (delegates to core)."""
        dna = self._dna_box.get_content()
        if not dna:
            self._status_label.configure(text="No DNA sequence provided.")
            return
        self._status_label.configure(text="Running workflow…")

        def _work() -> object:
            from primut.core.build_order import BuildOrderPlanner
            from primut.core.primer_design import PrimerGenerator
            from primut.protocol import export_protocol

            generator = PrimerGenerator()
            lines = [line.strip() for line in self._mutations_box.get_content().splitlines() if line.strip()]
            variant_input = [[m.strip() for m in line.split(",") if m.strip()] for line in lines]
            all_mutations = [mut for v in variant_input for mut in v]
            primer_sets = generator.generate_primers(dna, all_mutations)
            planner = BuildOrderPlanner(
                variant_input=variant_input,
                max_mutations_per_step=int(self._max_muts_var.get()),
                variant_prefix=self._prefix_var.get(),
                primer_sets=[ps.__dict__ for ps in primer_sets],
                skip_databank=self._skip_databank_var.get(),
            )
            protocol = planner.plan()
            out_dir = self._app.output_dir.get() or "."
            return export_protocol(protocol, out_dir, html=True, pdf=True, json=True)

        self._app._run_in_background(
            _work,
            self._on_workflow_done,
            lambda exc: self._status_label.configure(text=f"Error: {exc}"),
        )

    def _on_workflow_done(self, result: object) -> None:
        """Show the workflow result."""
        self._status_label.configure(text="Workflow complete.")

    def _undo_last(self) -> None:
        """Undo the last change (databank/WT undo)."""
        if self._app.undo_stack:
            self._app.undo_stack.pop()
            self._status_label.configure(text="Undone.")
