"""User Input page: DNA sequence, mutations, and workflow parameters (Qt)."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QFileDialog,
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from primut.gui.widgets import PlaceholderTextEdit, ScrollableFrame, SequenceView

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class InputPage(ScrollableFrame):
    """
    User input page.

    Collects the WT DNA sequence, the target mutations (one variant per line,
    comma-separated), and the workflow parameters, then runs the complete
    primer + protocol workflow.
    """

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """
        Create the input page.

        :param parent: the parent container (unused; kept for API symmetry).
        :param app: the main application.
        """
        super().__init__(parent)
        del parent
        self._app = app
        self._status_label = QLabel("Ready.")
        self._status_label.setWordWrap(True)
        self._build()

    def _build(self) -> None:
        """Build the input widgets."""
        layout = self.layout()
        palette = self._app.active_palette

        title = QLabel("User Input")
        title.setProperty("role", "heading")
        title.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(title, alignment=Qt.AlignmentFlag.AlignLeft)

        from primut.gui.theme import scale_factor

        s = scale_factor()
        # WT sequence (DNA/RNA or protein). DNA/RNA is auto-converted to protein
        # using the genetic-code table chosen in Settings.
        seq_label = QLabel("Wild-type sequence (DNA, RNA, or protein — FASTA or raw)")
        seq_label.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(seq_label, alignment=Qt.AlignmentFlag.AlignLeft)
        self._dna_box = PlaceholderTextEdit(placeholder=">wt\nATGCGT…  (or paste raw DNA/RNA/protein)")
        self._dna_box.setFixedHeight(round(150 * s))
        layout.addWidget(self._dna_box)

        # Sequence source controls: upload file + PDB / UniProt retrieval.
        source = QWidget()
        source_layout = QHBoxLayout(source)
        source_layout.setContentsMargins(0, 4, 0, 0)
        source_layout.setSpacing(8)

        upload_btn = QPushButton("Upload Sequence")
        upload_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        upload_btn.setToolTip("Load a FASTA or plain sequence file into the box above")
        upload_btn.clicked.connect(self._upload_sequence)
        source_layout.addWidget(upload_btn)

        pdb_label = QLabel("PDB code")
        pdb_label.setStyleSheet(f"color: {palette.fg};")
        source_layout.addWidget(pdb_label)
        self._pdb_edit = QLineEdit()
        self._pdb_edit.setPlaceholderText("e.g. 4HHB")
        self._pdb_edit.setFixedWidth(round(90 * s))
        source_layout.addWidget(self._pdb_edit)

        uniprot_label = QLabel("UniProt")
        uniprot_label.setStyleSheet(f"color: {palette.fg};")
        source_layout.addWidget(uniprot_label)
        self._uniprot_edit = QLineEdit()
        self._uniprot_edit.setPlaceholderText("e.g. P68871")
        self._uniprot_edit.setFixedWidth(round(90 * s))
        source_layout.addWidget(self._uniprot_edit)

        fetch_btn = QPushButton("Fetch")
        fetch_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        fetch_btn.setToolTip("Retrieve the sequence from the RCSB (PDB) or UniProt")
        fetch_btn.clicked.connect(self._fetch_sequence)
        source_layout.addWidget(fetch_btn)
        source_layout.addStretch(1)
        layout.addWidget(source)

        # Sequence view: coloured, clickable boxes. Hidden until a sequence is
        # loaded / fetched, then shown automatically.
        self._sequence_view = SequenceView()
        self._sequence_view.set_scheme(str(self._app.config_manager.get_config().residue_color_scheme))
        self._sequence_view.mutation_selected.connect(self._on_mutation_selected)
        self._sequence_view.hide()
        layout.addWidget(self._sequence_view)

        # Mutations
        mut_label = QLabel("Target mutations (one variant per line, comma-separated within a variant)")
        mut_label.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(mut_label, alignment=Qt.AlignmentFlag.AlignLeft)
        self._mutations_box = PlaceholderTextEdit(placeholder="N123G,L58A\nK2N")
        self._mutations_box.setFixedHeight(round(120 * s))
        layout.addWidget(self._mutations_box)

        # Parameters
        params = QWidget()
        grid = QGridLayout(params)
        grid.setContentsMargins(0, 6, 0, 0)
        grid.setColumnStretch(1, 1)
        grid.setColumnStretch(3, 1)

        grid.addWidget(QLabel("Variant prefix"), 0, 0)
        self._prefix_edit = QLineEdit()
        self._prefix_edit.setPlaceholderText("e.g. 3FCR-4M-")
        grid.addWidget(self._prefix_edit, 0, 1)

        grid.addWidget(QLabel("Max mutations per step"), 1, 0)
        self._max_muts_spin = QSpinBox()
        self._max_muts_spin.setRange(1, 2)
        self._max_muts_spin.setValue(1)
        grid.addWidget(self._max_muts_spin, 1, 1)

        grid.addWidget(QLabel("Protocol mode"), 2, 0)
        self._mode_combo = QComboBox()
        self._mode_combo.addItems(["standard", "colony_based"])
        grid.addWidget(self._mode_combo, 2, 1)

        grid.addWidget(QLabel("Output directory"), 3, 0)
        self._output_edit = QLineEdit()
        self._output_edit.setPlaceholderText(".")
        grid.addWidget(self._output_edit, 3, 1)

        self._skip_databank_check = QCheckBox("Skip variant databank (build from WT)")
        grid.addWidget(self._skip_databank_check, 4, 0, 1, 2)
        layout.addWidget(params)

        # Actions
        actions = QWidget()
        actions_layout = QVBoxLayout(actions)
        actions_layout.setContentsMargins(0, 8, 0, 0)
        actions_layout.setSpacing(6)
        run_button = QPushButton("Run Complete Workflow")
        run_button.setProperty("role", "primary")
        run_button.setCursor(Qt.CursorShape.PointingHandCursor)
        run_button.clicked.connect(self._run_workflow)
        actions_layout.addWidget(run_button)
        undo_button = QPushButton("Undo last change")
        undo_button.setCursor(Qt.CursorShape.PointingHandCursor)
        undo_button.clicked.connect(self._undo_last)
        actions_layout.addWidget(undo_button)
        self._status_label.setStyleSheet(f"color: {palette.fg};")
        actions_layout.addWidget(self._status_label)
        layout.addWidget(actions)
        layout.addStretch(1)

    # ------------------------------------------------------------------
    # Sequence sourcing: upload, fetch (PDB / UniProt), and auto-conversion
    # ------------------------------------------------------------------

    def _upload_sequence(self) -> None:
        """Open a file picker and load a FASTA / plain sequence into the box."""
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Upload Sequence",
            "",
            "Sequence files (*.fasta *.fa *.fastq *.txt *.seq);;All files (*)",
        )
        if not path:
            return
        try:
            from pathlib import Path

            raw = Path(path).read_text(encoding="utf-8", errors="replace")
        except OSError as exc:
            self._status_label.setText(f"Could not read file: {exc}")
            return
        self._apply_sequence(raw, source=f"file {Path(path).name}")

    def _fetch_sequence(self) -> None:
        """Fetch a sequence from the PDB code or UniProt accession (background)."""
        from primut.core.fetch import fetch_pdb_sequences, fetch_uniprot_sequence

        pdb_code = self._pdb_edit.text().strip()
        accession = self._uniprot_edit.text().strip()
        if not pdb_code and not accession:
            self._status_label.setText("Enter a PDB code or a UniProt accession first.")
            return
        self._status_label.setText("Fetching sequence…")
        self.update()

        def _work() -> str:
            if pdb_code:
                sequences = fetch_pdb_sequences(pdb_code)
                if not sequences:
                    raise RuntimeError(f"No polypeptide chains found for PDB {pdb_code!r}.")
                # Return the longest chain (the main polypeptide).
                return max(sequences, key=len)
            return fetch_uniprot_sequence(accession)

        self._app._run_in_background(
            _work,
            lambda seq: self._apply_sequence(str(seq), source=f"{pdb_code or accession}"),
            lambda exc: self._status_label.setText(f"Fetch failed: {exc}"),
        )

    def _apply_sequence(self, raw: str, source: str) -> None:
        """
        Load a raw sequence into the box, auto-converting DNA/RNA to protein.

        The sequence type is detected:

        - a **nucleotide** sequence is kept in the box (the workflow needs the
          DNA to design primers) and is translated to protein using the
          genetic-code table chosen in Settings; the protein is shown in the
          status line so the conversion is visible.
        - a **protein** sequence is sanitised and stored as-is (the workflow
          requires DNA, so a protein-only input is stored for reference).

        :param raw: the raw sequence text (may include a FASTA header / whitespace).
        :param source: a short label describing where the sequence came from.
        """
        from primut.core.sequence import (
            NUCLEOTIDE_ALPHABET,
            PROTEIN_ALPHABET,
            detect_sequence_type,
            sanitize_sequence,
            translate_dna_to_protein,
        )

        seq_type = detect_sequence_type(raw)
        try:
            if seq_type == "nucleotide":
                table = int(self._app.config_manager.get_config().translation_table)
                dna = sanitize_sequence(raw, alphabet="".join(sorted(NUCLEOTIDE_ALPHABET)))
                if not dna:
                    self._status_label.setText(f"Sequence from {source} is empty after cleaning.")
                    return
                # Translate with the configured table to confirm it is valid and
                # to display the protein the user will work with.
                protein = translate_dna_to_protein(raw, table=table)
                self._dna_box.set_content(dna)
                self._status_label.setText(
                    f"Loaded DNA from {source}: {len(dna)} bp → protein {len(protein)} aa "
                    f"(table {table}). First 10 aa: {protein[:10]}"
                )
                # Mutations are protein-coordinate, so show the translated protein.
                self._show_sequence_view(protein, is_protein=True)
            elif seq_type == "protein":
                cleaned = sanitize_sequence(raw, alphabet="".join(sorted(PROTEIN_ALPHABET)))
                self._dna_box.set_content(cleaned)
                self._status_label.setText(
                    f"Loaded protein from {source}: {len(cleaned)} aa (note: the workflow needs a DNA template)."
                )
                self._show_sequence_view(cleaned, is_protein=True)
            else:
                self._dna_box.set_content(raw.strip())
                self._status_label.setText(f"Loaded sequence from {source} (type could not be detected).")
                self._show_sequence_view(raw.strip(), is_protein=False)
        except Exception as exc:
            self._status_label.setText(f"Could not load sequence from {source}: {exc}")

    def _show_sequence_view(self, sequence: str, is_protein: bool) -> None:
        """
        Populate and show the sequence view for a newly loaded sequence.

        :param sequence: the one-letter sequence to display.
        :param is_protein: whether the sequence is a protein.
        """
        # Pick up the current residue colour scheme (may have changed in Settings).
        self._sequence_view.set_scheme(str(self._app.config_manager.get_config().residue_color_scheme))
        if sequence:
            self._sequence_view.set_sequence(sequence, is_protein)
            self._sequence_view.show()
        else:
            self._sequence_view.hide()

    def _on_mutation_selected(self, mutation: str) -> None:
        """
        Append a mutation picked in the sequence view to the mutations box.

        :param mutation: the mutation string (e.g. ``"A123B"``).
        """
        existing = self._mutations_box.get_content().strip()
        if existing:
            self._mutations_box.set_content(existing + "\n" + mutation)
        else:
            self._mutations_box.set_content(mutation)
        self._status_label.setText(f"Added mutation {mutation}.")

    def _run_workflow(self) -> None:
        """Run the complete primer + protocol workflow (delegates to core)."""
        # Sanitise the raw box content (strips a FASTA header, whitespace, and
        # upper-cases) so a pasted plain DNA sequence cannot crash the workflow.
        from primut.core.sequence import sanitize_sequence

        dna = sanitize_sequence(self._dna_box.get_content(), alphabet="ACGT")
        if not dna:
            self._status_label.setText("No DNA sequence provided.")
            return
        self._status_label.setText("Running workflow…")
        self.update()

        def _work() -> Any:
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
                max_mutations_per_step=self._max_muts_spin.value(),
                variant_prefix=self._prefix_edit.text().strip(),
                primer_sets=[ps.__dict__ for ps in primer_sets],
                skip_databank=self._skip_databank_check.isChecked(),
                mode=self._mode_combo.currentText(),
            )
            protocol = planner.plan()
            out_dir = self._output_edit.text().strip() or "."
            return export_protocol(protocol, out_dir, html=True, pdf=True, json=True)

        self._app._run_in_background(
            _work,
            lambda _r: self._status_label.setText("Workflow complete. See the output directory."),
            lambda exc: self._status_label.setText(f"Error: {exc}"),
        )

    def _undo_last(self) -> None:
        """Undo the last change (databank/WT undo)."""
        if self._app.undo_stack:
            self._app.undo_stack.pop()
            self._status_label.setText("Undone.")
        else:
            self._status_label.setText("Nothing to undo.")
