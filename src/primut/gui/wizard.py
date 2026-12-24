"""
The New Plan wizard.

A modal dialog that walks the user through the base sequence, the target CDS,
the desired mutations, and a review, then creates a draft plan in one
transaction. Steps are plain widgets with ``is_valid()`` so the flow can be
tested without showing the dialog.
"""

from __future__ import annotations

import json
from collections.abc import Callable
from typing import TYPE_CHECKING, Any, Literal, cast

from PySide6.QtCore import Signal
from PySide6.QtGui import QKeySequence, QShortcut
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QLabel,
    QLineEdit,
    QPushButton,
    QStackedWidget,
    QVBoxLayout,
    QWidget,
)

from primut.gui.pages.wizard_pages import (
    BaseSequenceStep,
    MutationsStep,
    PlasmidStep,
    ReviewStep,
    WizardStep,
)
from primut.io import plan_io, plasmid_io
from primut.planning.model import AvailableConstruct, CDSRef, PlasmidRef, PrimerSettings, ProtocolMode

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


def _make_shortcut(parent: Any, slot: Callable[[], Any]) -> QShortcut:
    """Create ``Ctrl+Return`` and keypad ``Ctrl+Enter`` shortcuts on ``parent`` wired to ``slot``."""
    shortcut = QShortcut(QKeySequence("Ctrl+Return"), parent)
    shortcut.activated.connect(slot)
    keypad = QShortcut(QKeySequence("Ctrl+Enter"), parent)
    keypad.activated.connect(slot)
    return shortcut


class NewPlanWizard(QDialog):
    """Create a draft plan: base sequence, target CDS, mutations, review."""

    planSaved = Signal(int)
    """Emitted with the new plan id after a successful save."""

    def __init__(self, app: MutagenesisApp, parent: QWidget | None = None) -> None:
        """Create the wizard and its four steps."""
        super().__init__(parent)
        self._app = app
        self.setWindowTitle("New Plan")
        self.resize(960, 680)

        self._name = QLineEdit(self)
        self._name.setPlaceholderText("Plan name")
        self.base_sequence_step = BaseSequenceStep(self)
        self.plasmid_step = PlasmidStep(self)
        self.mutations_step = MutationsStep(self)
        self.review_step = ReviewStep(self)
        self._steps: list[WizardStep] = [
            self.base_sequence_step,
            self.plasmid_step,
            self.mutations_step,
            self.review_step,
        ]
        self._stack = QStackedWidget(self)
        for step in self._steps:
            self._stack.addWidget(step)

        self._title = QLabel(self)
        self._back = QPushButton("Back", self)
        self._next = QPushButton("Next", self)
        self._finish = QPushButton("Finish", self)
        self._help_button = QPushButton("Help…", self)
        self._help_button.setAccessibleName("Help")
        self._help_button.clicked.connect(self._on_help_clicked)
        buttons = QDialogButtonBox(self)
        buttons.addButton(self._back, QDialogButtonBox.ButtonRole.ActionRole)
        buttons.addButton(self._next, QDialogButtonBox.ButtonRole.ActionRole)
        buttons.addButton(self._finish, QDialogButtonBox.ButtonRole.AcceptRole)
        buttons.addButton(self._help_button, QDialogButtonBox.ButtonRole.HelpRole)
        buttons.addButton(QDialogButtonBox.StandardButton.Cancel)

        self._feedback_label = QLabel(self)
        self._feedback_label.setWordWrap(True)
        palette = getattr(app, "active_palette", None)
        self._feedback_label.setStyleSheet(f"color: {getattr(palette, 'error', '#ef4444')};")

        layout = QVBoxLayout(self)
        layout.addWidget(self._title)
        layout.addWidget(self._name)
        layout.addWidget(self._stack, stretch=1)
        layout.addWidget(self._feedback_label)
        layout.addWidget(buttons)

        self._back.clicked.connect(self.back)
        self._next.clicked.connect(self.next)
        self._finish.clicked.connect(self.finish)
        self._finish.setAccessibleName("Finish")
        (_make_shortcut(self, self.finish))
        buttons.rejected.connect(self.reject)

        self.base_sequence_step.documentLoaded.connect(self._on_document_loaded)
        self.base_sequence_step._sequence.textChanged.connect(self._on_sequence_changed)
        self.base_sequence_step._plasmid_name.textChanged.connect(self._refresh)
        self.plasmid_step._cds_name.textChanged.connect(self._refresh)
        self.plasmid_step._start.valueChanged.connect(self._refresh)
        self.plasmid_step._end.valueChanged.connect(self._refresh)
        self.mutations_step.target_table.targetsChanged.connect(self._refresh)
        self._name.textChanged.connect(self._refresh)

        self._go_to(0)

    # ------------------------------------------------------------- readback

    @property
    def steps(self) -> list[WizardStep]:
        """Return a copy of the wizard's step widgets in order."""
        return list(self._steps)

    @property
    def current_step(self) -> int:
        """Return the index of the step currently shown."""
        return self._stack.currentIndex()

    @property
    def last_index(self) -> int:
        """Return the index of the final (review) step."""
        return len(self._steps) - 1

    def set_name(self, name: str) -> None:
        """Set the plan name."""
        self._name.setText(name)

    def name(self) -> str:
        """Return the plan name (falling back to the plasmid name)."""
        return self._name.text().strip() or self.base_sequence_step.plasmid_name()

    @property
    def draft_name(self) -> str:
        """Return the plan name that will be saved as the draft."""
        return self.name()

    # ----------------------------------------------------------- navigation

    def can_go_next(self) -> bool:
        """Return ``True`` when the current step is valid and not the last."""
        return self.current_step < self.last_index and self._steps[self.current_step].is_valid()

    def feedback_text(self) -> str:
        """Return the current validation feedback shown below the steps."""
        return self._feedback_label.text()

    def _step_problems(self, step: WizardStep) -> list[str]:
        """Return the validation problems for ``step`` (empty when valid)."""
        errors = getattr(step, "validation_errors", None)
        if callable(errors):
            return list(errors())
        return [] if step.is_valid() else ["This step is incomplete."]

    def next(self) -> None:
        """Advance one step; on the last step Next saves the draft plan (like Finish)."""
        if self.current_step == self.last_index:
            self.finish()
            return
        if self.can_go_next():
            self._go_to(self.current_step + 1)
            return
        problems = self._step_problems(self._steps[self.current_step])
        if problems:
            self._feedback_label.setText(problems[0] if len(problems) == 1 else " · ".join(problems))
        else:
            self._feedback_label.setText("")
        self._refresh()

    def _on_help_clicked(self) -> None:
        """Show the help dialog for the current step (and the current error, if any)."""
        from primut.gui.dialogs import ErrorHelpDialog

        hints = (
            "Enter the plasmid name and paste the wild-type DNA sequence. Whitespace, newlines and "
            "FASTA header lines (>name) are ignored; only A, C, G, T and IUPAC codes are accepted.",
            "Set the target CDS name and its 0-based half-open start..end coordinates inside the base "
            "sequence; the end is pre-filled with the sequence length. Choose circular or linear topology.",
            "Optionally paste target variants (one per line, e.g. N123G,L58A). Leave empty to save a draft "
            "without planned steps.",
            "Review the inputs, graph preview, rounds table, reuse summary, and warnings; adjust primer "
            "pairs, mode, prefix, or reuse exclusions as needed, then press Finish to save the draft plan.",
        )
        title = f"Help — Step {self.current_step + 1} of {len(self._steps)}"
        message = (
            self._feedback_label.text() or f"Step {self.current_step + 1}: {self._steps[self.current_step].summary()}"
        )
        dialog = ErrorHelpDialog(
            self, title, message, hints[self.current_step] if self.current_step < len(hints) else ""
        )
        dialog.exec()

    def back(self) -> None:
        """Go back one step when possible."""
        if self.current_step > 0:
            self._go_to(self.current_step - 1)

    def go_to_step(self, index: int) -> None:
        """Jump to a step index (used by tests and the review action)."""
        self._go_to(index)

    def _go_to(self, index: int) -> None:
        """Show step ``index`` and refresh the buttons and title."""
        index = min(max(index, 0), self.last_index)
        self._stack.setCurrentIndex(index)
        if index == 1:
            self._update_plasmid_editor()
        if index == 2:
            self._update_mutation_selector()
        if index == self.last_index:
            self.review_step.set_lines(
                [
                    f"Name: {self.name()}",
                    f"Base: {self.base_sequence_step.summary()}",
                    f"CDS: {self.plasmid_step.summary()}",
                    f"Mutations: {self.mutations_step.summary()}",
                ]
            )
            self._refresh_review_inputs()
            self.review_step.review.replan()
        self._title.setText(f"Step {index + 1} of {len(self._steps)}")
        self._refresh()

    def _on_sequence_changed(self) -> None:
        """Keep the CDS bounds in sync with the sequence length."""
        self.plasmid_step.set_sequence_length(len(self.base_sequence_step.sequence()))
        self._refresh()

    def _on_document_loaded(self, document: Any) -> None:
        """Push a GenBank plasmid document into the plasmid step and apply its topology."""
        self.plasmid_step.set_topology(document.topology)
        self.plasmid_step.set_document(document)
        self._refresh()

    def _update_plasmid_editor(self) -> None:
        """Show the GenBank plasmid (or the typed sequence) in the plasmid step's editor."""
        document = self.base_sequence_step.loaded_document()
        if document is None:
            sequence = self.base_sequence_step.sequence()
            if sequence and self.base_sequence_step.is_valid():
                from primut_plasmid_editor import PlasmidDocument

                topology = cast(
                    "Literal['circular', 'linear']",
                    "linear" if self.plasmid_step.topology() == "linear" else "circular",
                )
                document = PlasmidDocument.from_sequence(
                    self.base_sequence_step.plasmid_name(), sequence, topology=topology
                )
            else:
                return
        if self.plasmid_step._document is not document:
            if self.plasmid_step._document is None or self.plasmid_step._document.sequence != document.sequence:
                self.plasmid_step.set_document(document)

    def _update_mutation_selector(self) -> None:
        """Feed the target CDS protein into the mutations step's graphical selector."""
        sequence = self.base_sequence_step.sequence()
        start = self.plasmid_step.start()
        end = self.plasmid_step.end()
        if sequence and 0 <= start < end <= len(sequence):
            cds_dna = sequence[start:end]
        else:
            cds_dna = sequence
        self.mutations_step.set_cds_sequence(cds_dna)
        scheme = getattr(self._app.config_manager.get_config(), "residue_color_scheme", "classic")
        self.mutations_step.set_residue_scheme(str(scheme or "classic"))

    def _plasmid_ref(self) -> PlasmidRef:
        """Return the planning reference for the base sequence entered so far."""
        sequence = self.base_sequence_step.sequence()
        return PlasmidRef(
            key="",
            name=self.base_sequence_step.plasmid_name(),
            sequence=sequence,
            topology=self.plasmid_step.topology(),
            plasmid_id=None,
            sequence_hash=plasmid_io.sequence_hash(sequence) if sequence else "",
        )

    def _cds_ref(self) -> CDSRef:
        """Return the planning reference for the target CDS entered so far."""
        return CDSRef(
            name=self.plasmid_step.cds_name(),
            start=self.plasmid_step.start(),
            end=self.plasmid_step.end(),
            strand=1,
            cds_id=None,
        )

    def _existing_constructs(self) -> tuple[AvailableConstruct, ...]:
        """Return achieved variants of other projects on the same plasmid and CDS (reused instead of rebuilt)."""
        sequence = self.base_sequence_step.sequence()
        start, end = self.plasmid_step.start(), self.plasmid_step.end()
        if not sequence or not 0 <= start < end <= len(sequence):
            return ()
        try:
            return tuple(
                plan_io.list_available_constructs_for_sequence(
                    self._app.engine,
                    sequence_digest=plasmid_io.sequence_hash(sequence),
                    cds_start=start,
                    cds_end=end,
                )
            )
        except Exception:
            return ()

    def _refresh_review_inputs(self) -> None:
        """Push the current wizard inputs into the review widget."""
        self.review_step.review.set_plan_inputs(
            self._plasmid_ref(),
            self._cds_ref(),
            self.mutations_step.targets(),
            self._existing_constructs(),
            PrimerSettings(),
            ProtocolMode.STANDARD,
            "",
            (),
        )

    def _refresh(self) -> None:
        """Enable/disable the navigation buttons for the current step."""
        step = self._steps[self.current_step]
        self._back.setEnabled(self.current_step > 0)
        self._next.setEnabled(True)
        self._finish.setEnabled(self.current_step == self.last_index and step.is_valid())
        if step.is_valid():
            self._feedback_label.setText("")

    # --------------------------------------------------------------- finish

    def finish(self) -> None:
        """
        Create the plasmid, CDS, and draft plan in one transaction.

        Every step must be valid. The save is atomic: a failure leaves no
        partial plasmid, CDS, or plan behind, and ``planSaved`` is emitted
        only after the transaction commits.
        """
        if not all(step.is_valid() for step in self._steps):
            for step in self._steps:
                problems = self._step_problems(step)
                if problems:
                    self._feedback_label.setText(problems[0] if len(problems) == 1 else " · ".join(problems))
                    break
            return
        targets = self.mutations_step.targets()
        if not targets:
            plan = plan_io.create_draft_plan(
                self._app.engine,
                name=self.name(),
                plasmid_name=self.base_sequence_step.plasmid_name(),
                sequence=self.base_sequence_step.sequence(),
                topology=self.plasmid_step.topology(),
                cds_name=self.plasmid_step.cds_name(),
                cds_start=self.plasmid_step.start(),
                cds_end=self.plasmid_step.end(),
                description="",
            )
        else:
            review = self.review_step.review
            self._refresh_review_inputs()
            graph = review.replan()
            if graph is None:
                self._feedback_label.setText(
                    review._error_label.text() or "Fix the target errors shown in the review step before saving."
                )
                return
            settings = {
                "max_primer_groups_per_step": review.max_primer_groups(),
                "mode": review.mode(),
                "label_prefix": review.label_prefix(),
                "primer_settings": review._current_settings().to_dict(),
                "excluded_reuse": list(review.excluded_reuse()),
            }
            plan = plan_io.create_planned_draft(
                self._app.engine,
                name=self.name(),
                plasmid_name=self.base_sequence_step.plasmid_name(),
                sequence=self.base_sequence_step.sequence(),
                topology=self.plasmid_step.topology(),
                cds_name=self.plasmid_step.cds_name(),
                cds_start=self.plasmid_step.start(),
                cds_end=self.plasmid_step.end(),
                graph=graph,
                settings_json=json.dumps(settings),
                description="",
                plan_note=review.plan_note(),
            )
        if plan.id is None:
            return
        self.planSaved.emit(plan.id)
        self.accept()
